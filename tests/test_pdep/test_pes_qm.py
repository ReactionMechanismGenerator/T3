"""Tests for t3.pdep.pes_qm."""

import ast
import glob
import logging
import os
import re
import shutil

import arc.statmech.arkane as arc_arkane
import pytest

from arc.level import Level, assign_frequency_scale_factor
from arc.reaction.reaction import ARCReaction
from arc.species.species import ARCSpecies
from arc.statmech.arkane import get_arkane_model_chemistry

from t3.pdep.capture import (CAPTURE_MANIFEST_FILE_NAME, CaptureResult, VerifyResult,
                             capture_ts_artifacts, captured_qm_artifact_path)
from t3.pdep.discovery import ARTIFACT_STATUS_UNVERIFIED, ARTIFACT_STATUS_USABLE, TSArtifactRecord
from t3.pdep.hashing import hash_file
from t3.pdep.hybrid import HybridNetworkResult
from t3.pdep.hybrid import write_hybrid_network_input_file as real_write_hybrid_network_input_file
from t3.pdep.join import JOIN_STATUS_QUEUED, TSJoinRecord, arc_ts_label, expected_ts_artifact_path
from t3.pdep.parser import PDepPathReaction, parse_pdep_network_file
from t3.pdep.pes_qm import (ARC_INPUT_FILE_NAME, _admissible_model_chemistries, _adopted_energy_settings,
                            _normalized_model_chemistries, _normalized_model_chemistry,
                            adopt_prior_qm, arc_qm_runner, build_arc_input)
from t3.pdep.pes_rounds import (QMCandidate, adoption_channel_keys_by_ts_label,
                                hybrid_network_path, round_paths)
from t3.schema import PESLoopConfig


def _config(**qm) -> PESLoopConfig:
    return PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}, **({'qm': qm} if qm else {}))


def _candidate(ts_label='TS1', family='1,2_Insertion_CO', reactants=('A',), products=('B',),
              label='reaction1', coefficient=0.05, delta_ln_k=0.02) -> QMCandidate:
    path_reaction = PDepPathReaction(
        label=label, reactants=reactants, products=products,
        transition_state=ts_label, kinetics_type='Arrhenius', kinetics_comment='',
    )
    return QMCandidate(path_reaction=path_reaction, ts_label=ts_label, family=family,
                       coefficient=coefficient, delta_ln_k=delta_ln_k)


# Adjacency-list text is opaque to build_arc_input -- any non-empty string exercises the
# species_structures plumbing without needing a chemically valid structure.
_STRUCTURES = {'A': '1 A u0 p0 c0\n', 'B': '1 B u0 p0 c0\n'}

# A real, atom-balanced RMG adjacency list (ethyl radical) used for the one test (N1) that must
# construct a genuine ARCReaction/ARCSpecies rather than merely assert on dict shape -- ARC's own
# atom-balance check (check_atom_balance) requires both wells to carry the same molecular formula.
_ETHYL_ADJLIST = ('1 C u0 p0 c0 {2,S} {3,S} {4,S} {5,S}\n'
                  '2 C u1 p0 c0 {1,S} {6,S} {7,S}\n'
                  '3 H u0 p0 c0 {1,S}\n'
                  '4 H u0 p0 c0 {1,S}\n'
                  '5 H u0 p0 c0 {1,S}\n'
                  '6 H u0 p0 c0 {2,S}\n'
                  '7 H u0 p0 c0 {2,S}')
_BALANCED_STRUCTURES = {'A': _ETHYL_ADJLIST, 'B': _ETHYL_ADJLIST}


class TestBuildARCInput(object):

    def test_levels_reach_arc_undashed(self):
        arc_input = build_arc_input((), round_paths('/proj', 0), _config(), 'network1_1', {})
        assert arc_input['opt_level'] == 'wb97xd/def2tzvp'
        assert '-' not in arc_input['opt_level'].split('/')[1]

    def test_rotors_and_irc_off_by_default(self):
        arc_input = build_arc_input((), round_paths('/proj', 0), _config(), 'network1_1', {})
        assert arc_input['job_types']['rotors'] is False
        assert arc_input['job_types']['irc'] is False

    def test_rotors_and_irc_can_be_turned_on(self):
        arc_input = build_arc_input((), round_paths('/proj', 0),
                                    _config(rotors=True, irc=True), 'network1_1', {})
        assert arc_input['job_types']['rotors'] is True
        assert arc_input['job_types']['irc'] is True

    def test_ts_adapters_are_passed_through(self):
        arc_input = build_arc_input((), round_paths('/proj', 0),
                                    _config(ts_adapters=['linear', 'rits']), 'network1_1', {})
        assert arc_input['ts_adapters'] == ['linear', 'rits']

    def test_project_directory_is_the_rounds_own_arc_project(self):
        paths = round_paths('/proj', 2)
        arc_input = build_arc_input((), paths, _config(), 'network1_1', {})
        assert arc_input['project_directory'] == paths.arc_project

    def test_ts_labels_are_namespaced_not_network_local(self):
        """A network-local 'TS1' collides across networks; join.arc_ts_label namespaces it so a
        network can never be joined to another network's quantum chemistry."""
        candidate = _candidate(ts_label='TS1')
        arc_input = build_arc_input((candidate,), round_paths('/proj', 0), _config(), 'network1_1',
                                    _STRUCTURES)
        assert arc_input['reactions'][0]['ts_label'] == 'T3PDep_network1_1_TS1'

    def test_sp_scan_irc_level_and_family_reach_arc_input(self):
        candidate = _candidate(family='1,2_Insertion_CO')
        arc_input = build_arc_input(
            (candidate,), round_paths('/proj', 0),
            _config(sp_level='ccsd(t)-f12/cc-pvtz-f12', scan_level='wb97xd/def2tzvp',
                   irc_level='wb97xd/def2tzvp'),
            'network1_1', _STRUCTURES)
        assert arc_input['sp_level'] == 'ccsd(t)-f12/cc-pvtz-f12'
        assert arc_input['scan_level'] == 'wb97xd/def2tzvp'
        assert arc_input['irc_level'] == 'wb97xd/def2tzvp'
        assert arc_input['reactions'][0]['family'] == '1,2_Insertion_CO'

    def test_reaction_and_species_dicts_construct_a_real_arc_reaction(self):
        """N1: build_arc_input must not set a 'label' key on the reaction dict it emits.
        ARCReaction.from_dict only synthesizes a label from reactants/products when self.label
        starts empty (arc/reaction/reaction.py, set_label_reactants_products) -- a raw network
        label like 'reaction1' passed through as 'label' short-circuits that fallback, and
        check_atom_balance then crashes with IndexError on self.label.split('<=>')[well] because
        'reaction1' has no '<=>' in it. This constructs a REAL ARCReaction (mirroring ARC.__init__'s
        own order: ARCSpecies built first, then ARCReaction(reaction_dict=..., species_list=...))
        to prove the emitted dict actually survives ARC's construction path, not just that it has
        the right shape."""
        candidate = _candidate(ts_label='TS1', reactants=('A',), products=('B',), label='reaction1')
        arc_input = build_arc_input((candidate,), round_paths('/proj', 0), _config(), 'network1_1',
                                    _BALANCED_STRUCTURES)
        reaction = arc_input['reactions'][0]
        assert 'label' not in reaction

        species_list = [ARCSpecies(**spc) for spc in arc_input['species']]
        rxn = ARCReaction(reaction_dict=reaction, species_list=species_list)

        assert rxn.ts_label == reaction['ts_label']
        assert [spc.label for spc in rxn.r_species] == ['A']
        assert [spc.label for spc in rxn.p_species] == ['B']

    def test_compute_thermo_is_explicitly_disabled_on_every_species(self):
        """ARC defaults a bare species dict's compute_thermo to True, which would queue full
        thermo for every reactant/product reaching ARC through this path -- unbounded by
        config.qm.max_transition_states_per_round. This loop only ever needs the TS itself."""
        candidate = _candidate()
        arc_input = build_arc_input((candidate,), round_paths('/proj', 0), _config(), 'network1_1',
                                    _STRUCTURES)
        assert arc_input['species']
        assert all(spc['compute_thermo'] is False for spc in arc_input['species'])

    def test_candidate_with_no_structure_is_dropped_not_crashed(self, caplog):
        """The warning IS the evidence that the candidate was dropped rather than crashed on, so
        this must not select records on ``levelname``: ``arc.common.initialize_log`` (and
        ``arc.species.conformers``) call ``logging.addLevelName(logging.WARNING, 'Warning: ')``,
        a PROCESS-GLOBAL rename that outlives the test that triggered it. Every WARNING record
        emitted afterwards carries ``levelname == 'Warning: '``, so a levelname filter silently
        selects nothing -- passing whenever this file runs alone and failing in CI's whole-suite
        run purely on which test ran first. ``levelno`` is the numeric level, which no ARC entry
        point can move."""
        candidate = _candidate(reactants=('A',), products=('unknown_species',))
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_qm'):
            arc_input = build_arc_input((candidate,), round_paths('/proj', 0), _config(),
                                        'network1_1', _STRUCTURES)
        assert arc_input['reactions'] == []
        assert arc_input['species'] == []
        warnings = [record.getMessage() for record in caplog.records
                    if record.levelno == logging.WARNING]
        assert any('unknown_species' in message for message in warnings), \
            f'expected a WARNING naming the missing species, got: {warnings}'

    def test_the_missing_structure_warning_survives_an_arc_level_name_rename(self, caplog):
        """The regression guard for the test above: with ARC's global level rename in force, the
        drop-not-crash evidence must still be visible. Without this, that whole assertion can
        evaporate into an empty list that proves nothing, and only CI's test ORDER decides
        whether it does."""
        logging.addLevelName(logging.WARNING, 'Warning: ')
        try:
            candidate = _candidate(reactants=('A',), products=('unknown_species',))
            with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_qm'):
                build_arc_input((candidate,), round_paths('/proj', 0), _config(),
                                'network1_1', _STRUCTURES)
            warnings = [record.getMessage() for record in caplog.records
                        if record.levelno == logging.WARNING]
            assert any('unknown_species' in message for message in warnings), \
                f'expected a WARNING naming the missing species, got: {warnings}'
        finally:
            logging.addLevelName(logging.WARNING, 'WARNING')

    def test_dead_network_ts_label_key_is_not_emitted(self):
        candidate = _candidate()
        arc_input = build_arc_input((candidate,), round_paths('/proj', 0), _config(), 'network1_1',
                                    _STRUCTURES)
        assert 'network_ts_label' not in arc_input['reactions'][0]


# --- arc_qm_runner ------------------------------------------------------------------------------
#
# Real fixture network (tests/data/pdep_real_networks/network799_1/network799_1.py): 3 reactions
# (TS1/TS2/TS3), matching real adjacency-list species. arc_qm_runner is exercised against argument-
# recording doubles for every impure boundary it crosses (ARC, capture_ts_artifacts,
# write_hybrid_network_input_file, save_yaml_file) rather than canned-return stubs, so each test
# asserts on what arc_qm_runner actually HANDED those boundaries, not merely that it called them.

_NETWORK_ID = 'network799_1'
_FIXTURE_NETWORK_PATH = os.path.join(
    os.path.dirname(__file__), '..', 'data', 'pdep_real_networks', 'network799_1', 'network799_1.py')

# A real, completed Gaussian freq log for a genuine transition state (the nC3H7 -> iC3H7
# intramolecular H-migration TS: C3H7, doublet, exactly one imaginary frequency), vendored from
# ARC's test data (arc/testing/freq/TS_nC3H7-iC3H7.out). The DOF-conformer extraction step
# (t3.pdep.dof_conformers) shells into rmg_env and drives Arkane over the fabricated artifact's
# Log(...) reference, so the referenced log must be one Arkane's ess_factory can actually identify
# and parse -- a placeholder text file no longer suffices. See tests/data/pdep_qm_logs/PROVENANCE.md.
_FIXTURE_QM_FREQ_LOG_PATH = os.path.join(
    os.path.dirname(__file__), '..', 'data', 'pdep_qm_logs', 'TS_nC3H7-iC3H7_freq.out')

_FROZEN_ENERGY_SETTINGS = {
    'model_chemistry': 'wb97xd/def2tzvp',
    'frequency_scale_factor': None,
    'use_hindered_rotors': True,
    'use_bond_corrections': False,
    'bond_correction_type': None,
    'atom_energies': None,
    'use_atom_corrections': True,
    'bond_additivity_corrections': None,
}


def _write_prior_adopted_artifact(tmp_path, ts_label: str, subdir: str = 'prior_capture') -> str:
    """
    Write an adopted artifact where a real one lives: ``<capture_dir>/qm/<label>.py``, with the
    log file its ``Log(...)`` argument references beside it.

    The layout is not cosmetic. ``arc_qm_runner`` derives the artifact's originating capture
    directory as two levels up from the artifact path -- that is a documented layout invariant of
    ``t3.pdep.capture`` -- both to confine the vendoring and to read the energy settings the
    artifact was computed under.

    Returns:
        str: The artifact path.
    """
    qm_dir = os.path.join(str(tmp_path), subdir, 'qm')
    os.makedirs(qm_dir, exist_ok=True)
    artifact_path = os.path.join(qm_dir, f'{ts_label}.py')
    with open(artifact_path, 'w') as f:
        f.write("geometry = Log('output.out')\n")
    with open(os.path.join(qm_dir, 'output.out'), 'w') as f:
        f.write('# stub ARC log output\n')
    return artifact_path


def _prior_verify_result(capture_dir: str, energy_settings: dict) -> VerifyResult:
    """A verified prior capture carrying exactly ``energy_settings`` -- what ``verify_capture``
    returns for the capture an adopted artifact came out of."""
    return VerifyResult(capture_dir=capture_dir,
                        manifest_path=os.path.join(capture_dir, CAPTURE_MANIFEST_FILE_NAME),
                        record_count=1, captured_artifact_count=1, networks=dict(),
                        energy_settings=energy_settings, ts_records=())


class _FakeARC(object):
    """Records every construction's kwargs and every .execute()/.as_dict() call, class-wide."""

    constructions = []
    execute_calls = 0

    def __init__(self, **kwargs):
        self.kwargs = kwargs
        _FakeARC.constructions.append(kwargs)

    def execute(self):
        _FakeARC.execute_calls += 1

    def as_dict(self):
        # N5 (round 3): must be DERIVED from self.kwargs but not equal to it, or a test
        # asserting content == _FakeARC.constructions[0] can no longer tell 'the persisted
        # content came from arc.as_dict()' apart from 'the persisted content is just
        # arc_kwargs verbatim' -- which is exactly the I2 defect (persisting arc_kwargs
        # instead of calling as_dict()) that round 2's tightening silently stopped catching.
        return dict(self.kwargs) | {'_from_as_dict': True}


class _FakeCalls(object):
    """Argument recorder shared by the capture_ts_artifacts/write_hybrid_network_input_file/
    save_yaml_file doubles below -- each call's kwargs are appended verbatim."""

    def __init__(self):
        self.capture_ts_artifacts_calls = []
        self.write_hybrid_calls = []
        self.save_yaml_file_calls = []
        self.extract_dof_calls = []
        self.capture_result = None
        self.hybrid_result = None

    def fake_capture_ts_artifacts(self, **kwargs):
        self.capture_ts_artifacts_calls.append(kwargs)
        return self.capture_result

    def fake_extract_dof_conformers(self, transition_states, wells, energy_settings, **kwargs):
        # Records the (label -> artifact path) maps arc_qm_runner hands the real extractor, and
        # returns DOF-normalized conformer-data dicts keyed by the same labels -- exactly the shape
        # write_hybrid_network_input_file now consumes -- so tests can assert on WHICH labels were
        # extracted (the usable/adopted set) without running Arkane.
        self.extract_dof_calls.append(
            {'transition_states': transition_states, 'wells': wells, 'energy_settings': energy_settings})
        ts = {label: {'label': label, 'is_ts': True, 'E0_kJ_mol': -38.0, 'frequencies_cm_1': [500.0],
                      'imaginary_frequency_cm_1': -1800.0, 'spin_multiplicity': 1, 'optical_isomers': 1,
                      'hindered_rotors': []} for label in transition_states}
        wl = {label: {'label': label, 'is_ts': False, 'E0_kJ_mol': -170.0, 'frequencies_cm_1': [500.0],
                      'spin_multiplicity': 2, 'optical_isomers': 1, 'hindered_rotors': []} for label in wells}
        return ts, wl

    def fake_write_hybrid_network_input_file(self, **kwargs):
        self.write_hybrid_calls.append(kwargs)
        return self.hybrid_result

    def fake_save_yaml_file(self, **kwargs):
        self.save_yaml_file_calls.append(kwargs)


def _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result):
    """Build real RoundPaths/candidates against the real network799_1 fixture, monkeypatch every
    impure boundary arc_qm_runner crosses with argument-recording doubles, and return the recorder
    plus the RoundPaths used, so a test can drive arc_qm_runner and then inspect exactly what it
    handed each boundary."""
    project_directory = str(tmp_path)
    paths = round_paths(project_directory, 0)
    final_dir = os.path.join(paths.explorer_output, 'pdep', 'final')
    os.makedirs(final_dir)
    dest_network_path = os.path.join(final_dir, f'{_NETWORK_ID}.py')
    shutil.copyfile(_FIXTURE_NETWORK_PATH, dest_network_path)

    candidate = _candidate(ts_label='TS1', family='1+2_Cycloaddition',
                           reactants=('O-2(13598)', 'CO2(11)'), products=('O=C1OO1(21648)',),
                           label='reaction1')

    _FakeARC.constructions = []
    _FakeARC.execute_calls = 0
    monkeypatch.setattr('t3.pdep.pes_qm.ARC', _FakeARC)

    recorder = _FakeCalls()
    recorder.capture_result = capture_result
    monkeypatch.setattr('t3.pdep.pes_qm.capture_ts_artifacts', recorder.fake_capture_ts_artifacts)
    monkeypatch.setattr('t3.pdep.pes_qm.extract_dof_conformers', recorder.fake_extract_dof_conformers)
    monkeypatch.setattr('t3.pdep.pes_qm.write_hybrid_network_input_file',
                        recorder.fake_write_hybrid_network_input_file)
    monkeypatch.setattr('t3.pdep.pes_qm.save_yaml_file', recorder.fake_save_yaml_file)

    return paths, (candidate,), recorder, dest_network_path


def _usable_capture_result(paths, capture_dir, network_path):
    return CaptureResult(
        capture_dir=capture_dir,
        manifest_path=os.path.join(capture_dir, 'manifest.yml'),
        records=(
            TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS1',
                             arc_ts_label='T3PDep_network799_1_TS1', status=ARTIFACT_STATUS_USABLE,
                             artifact_path=os.path.join(capture_dir, 'qm', 'TS1.py'), converged=True),
        ),
        energy_settings=_FROZEN_ENERGY_SETTINGS,
        networks={
            _NETWORK_ID: {
                'source_path': network_path,
                'source_sha256': 'deadbeef',
                'captured_path': os.path.join('networks', f'{_NETWORK_ID}.py'),
                'method': 'MSC',
            },
        },
    )


def _empty_capture_result(capture_dir):
    return CaptureResult(
        capture_dir=capture_dir,
        manifest_path=os.path.join(capture_dir, 'manifest.yml'),
        records=(
            TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS1', arc_ts_label=None,
                             status=ARTIFACT_STATUS_UNVERIFIED,
                             artifact_path=os.path.join(capture_dir, 'qm', 'TS1.py')),
        ),
        energy_settings=None,
        networks=None,
    )


class TestArcQmRunner(object):

    def test_arc_is_constructed_with_the_reactions_and_species_build_arc_input_built(self, tmp_path, monkeypatch):
        """Regression for C1: reactions/species must reach ARC(**arc_kwargs), not be dropped."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert len(_FakeARC.constructions) == 1
        kwargs = _FakeARC.constructions[0]
        assert kwargs['reactions'], 'ARC received zero reactions'
        assert kwargs['species'], 'ARC received zero species'
        assert kwargs['reactions'][0]['ts_label'] == 'T3PDep_network799_1_TS1'

    def test_arc_is_constructed_with_this_rounds_own_project_and_project_directory(self, tmp_path, monkeypatch):
        """#9: project/project_directory must be asserted on the recorded ARC(**kwargs) call
        itself, not merely inferred from build_arc_input's own output."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        kwargs = _FakeARC.constructions[0]
        assert kwargs['project'] == _NETWORK_ID
        assert kwargs['project_directory'] == paths.arc_project

    def test_arc_execute_is_called_exactly_once(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert _FakeARC.execute_calls == 1

    def test_arc_input_yml_is_persisted_from_arc_as_dict_after_construction(self, tmp_path, monkeypatch):
        """I2: persisted only after ARC(**arc_kwargs) exists, from arc.as_dict() -- not from
        arc_kwargs itself. _FakeARC.as_dict() returns arc_kwargs PLUS a '_from_as_dict' marker
        (N5, round 3) specifically so this assertion can tell the two apart: content must carry
        the marker (proving it came from as_dict()) AND match arc_kwargs on every other key
        (proving as_dict() wasn't just handed something unrelated)."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert len(recorder.save_yaml_file_calls) == 1
        call = recorder.save_yaml_file_calls[0]
        assert call['path'] == os.path.join(paths.arc_project, ARC_INPUT_FILE_NAME)
        assert call['content'].get('_from_as_dict') is True
        assert call['content'] == dict(_FakeARC.constructions[0]) | {'_from_as_dict': True}

    def test_arc_input_yml_is_not_rewritten_when_it_already_exists(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        os.makedirs(paths.arc_project)
        with open(os.path.join(paths.arc_project, ARC_INPUT_FILE_NAME), 'w') as f:
            f.write('already here')
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert recorder.save_yaml_file_calls == []

    def test_capture_ts_artifacts_is_called_with_this_rounds_own_project_and_capture_dirs(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert len(recorder.capture_ts_artifacts_calls) == 1
        call = recorder.capture_ts_artifacts_calls[0]
        assert call['arc_project_directory'] == paths.arc_project
        assert call['capture_dir'] == paths.capture
        assert call['networks'][_NETWORK_ID]['source_path'] == network_path
        assert call['networks'][_NETWORK_ID]['method'] == 'MSC'
        assert len(call['join_records']) == 1
        join_record = call['join_records'][0]
        assert join_record.network_ts_label == 'TS1'
        assert join_record.arc_ts_label == arc_ts_label(_NETWORK_ID, 'TS1')
        assert join_record.network_id == _NETWORK_ID
        assert join_record.status == JOIN_STATUS_QUEUED

    def test_no_usable_artifact_returns_empty_and_skips_hybrid_write(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        converged, queued = arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert converged == frozenset()
        assert queued == frozenset({'TS1'})
        assert recorder.write_hybrid_calls == []

    def test_dropped_candidate_is_not_reported_as_queued(self, tmp_path, monkeypatch):
        """N3: build_arc_input silently drops a candidate with no adjacency list for a
        reactant/product (a warning, not a crash) -- arc_qm_runner's own queued_ts_labels must not
        claim that dropped candidate was ever sent to ARC, even though it was among the candidates
        this function was handed."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _empty_capture_result(capture_dir))
        dropped = _candidate(ts_label='TS_missing', family='1,2_Insertion_CO',
                             reactants=('no_such_species',), products=('also_missing',),
                             label='reaction_missing')
        candidates = candidates + (dropped,)
        converged, queued = arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert queued == frozenset({'TS1'})
        assert 'TS_missing' not in queued
        # The dropped candidate must not have reached ARC either.
        assert len(_FakeARC.constructions) == 1
        ts_labels_sent_to_arc = {r['ts_label'] for r in _FakeARC.constructions[0]['reactions']}
        assert 'TS_missing' not in {label.rsplit('_', 1)[-1] for label in ts_labels_sent_to_arc}
        # And the join record capture_ts_artifacts was handed must not claim it was queued either.
        assert len(recorder.capture_ts_artifacts_calls) == 1
        join_ts_labels = {jr.network_ts_label
                          for jr in recorder.capture_ts_artifacts_calls[0]['join_records']}
        assert join_ts_labels == {'TS1'}

    def test_usable_artifact_triggers_hybrid_write_from_the_captures_own_network_copy(self, tmp_path, monkeypatch):
        """I1: source_path/method must come from CaptureResult.networks, never the live network."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = _usable_capture_result(None, capture_dir, None)
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert len(recorder.write_hybrid_calls) == 1
        call = recorder.write_hybrid_calls[0]
        assert call['source_path'] == os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py')
        assert call['method'] == 'MSC'

    def test_hybrid_write_dest_path_is_the_loops_own_hybrid_network_path(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = _usable_capture_result(None, capture_dir, None)
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert recorder.write_hybrid_calls[0]['dest_path'] == hybrid_network_path(paths, _NETWORK_ID)

    def test_missing_network_entry_in_capture_result_raises_keyerror(self, tmp_path, monkeypatch):
        """Round 2's guard: ARC converged transition states for network_id, but
        CaptureResult.networks has no entry for it (e.g. a concurrent/prior capture vendored a
        different network under this id, or capture_ts_artifacts's own bookkeeping is stale).
        Writing the hybrid network file from a nonexistent captured source would either crash
        confusingly deep inside write_hybrid_network_input_file or -- worse -- silently read the
        wrong file; the guard must fail loudly and immediately instead."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        capture_result = CaptureResult(
            capture_dir=capture_dir,
            manifest_path=os.path.join(capture_dir, 'manifest.yml'),
            records=(
                TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS1',
                                 arc_ts_label='T3PDep_network799_1_TS1', status=ARTIFACT_STATUS_USABLE,
                                 artifact_path=os.path.join(capture_dir, 'qm', 'TS1.py'), converged=True),
            ),
            energy_settings=_FROZEN_ENERGY_SETTINGS,
            networks={},  # no entry for _NETWORK_ID even though TS1 converged for it
        )
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        try:
            arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
            assert False, 'expected a KeyError'
        except KeyError as err:
            assert _NETWORK_ID in str(err)
        assert len(recorder.write_hybrid_calls) == 0

    def test_qm_transition_states_dict_only_carries_usable_records(self, tmp_path, monkeypatch):
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = CaptureResult(
            capture_dir=capture_dir, manifest_path=os.path.join(capture_dir, 'manifest.yml'),
            records=(
                TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS1',
                                 arc_ts_label='T3PDep_network799_1_TS1', status=ARTIFACT_STATUS_USABLE,
                                 artifact_path=os.path.join(capture_dir, 'qm', 'TS1.py'), converged=True),
                TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS2', arc_ts_label=None,
                                 status=ARTIFACT_STATUS_UNVERIFIED,
                                 artifact_path=os.path.join(capture_dir, 'qm', 'TS2.py')),
            ),
            energy_settings=_FROZEN_ENERGY_SETTINGS,
            networks={_NETWORK_ID: {'source_path': '', 'source_sha256': '', 'method': 'MSC',
                                    'captured_path': os.path.join('networks', f'{_NETWORK_ID}.py')}},
        )
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        # The usable record's artifact path is handed to the DOF-conformer extractor (which turns it
        # into the vibration-only inline data the writer then splices), keyed by its network TS label.
        transition_states = recorder.extract_dof_calls[0]['transition_states']
        assert transition_states == {'TS1': os.path.join(capture_dir, 'qm', 'TS1.py')}

    def test_return_value_is_converged_and_queued_ts_labels_as_a_tuple(self, tmp_path, monkeypatch):
        """arc_qm_runner returns (converged_ts_labels, queued_ts_labels) -- N3."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = _usable_capture_result(None, capture_dir, None)
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())
        converged, queued = arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert converged == frozenset({'TS1'})
        assert queued == frozenset({'TS1'})

    def test_adopted_artifact_is_vendored_and_folded_into_hybrid_write(self, tmp_path, monkeypatch):
        """C2: an adopted prior-round artifact must be copied into this round's own
        paths.capture/adopted/ subdir and merged into qm_transition_states -- even when ARC itself
        converges nothing new this round -- so the hybrid write still fires and the adopted TS
        does not silently revert to an ILT estimate."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = CaptureResult(
            capture_dir=capture_dir, manifest_path=os.path.join(capture_dir, 'manifest.yml'),
            records=(
                TSArtifactRecord(network_id=_NETWORK_ID, network_ts_label='TS1', arc_ts_label=None,
                                 status=ARTIFACT_STATUS_UNVERIFIED,
                                 artifact_path=os.path.join(capture_dir, 'qm', 'TS1.py')),
            ),
            energy_settings=_FROZEN_ENERGY_SETTINGS,
            networks={_NETWORK_ID: {'source_path': '', 'source_sha256': '', 'method': 'MSC',
                                    'captured_path': os.path.join('networks', f'{_NETWORK_ID}.py')}},
        )
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())

        # Critical 1 (fix round 2): the adopted artifact's own Log(...) argument is relative to
        # its OWN directory (SPs/), the same way a real captured artifact's is (see
        # t3.pdep.hybrid.write_hybrid_network_input_file's docstring) -- so the referenced log file
        # actually has to exist next to it for a real (non-mocked) vendoring pass to succeed.
        #
        # The adopted artifact is placed at <prior capture>/qm/TS1.py, exactly where
        # capture_ts_artifacts puts one, because arc_qm_runner now reads the prior capture's own
        # manifest for the settings it was computed under (C4) and derives that capture directory
        # as two levels up from the artifact.
        prior_artifact_path = _write_prior_adopted_artifact(tmp_path, 'TS1')
        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture',
                            lambda root: _prior_verify_result(root, _FROZEN_ENERGY_SETTINGS))

        converged, queued = arc_qm_runner(candidates, paths, _config(), _NETWORK_ID,
                                          adopted={'TS1': prior_artifact_path})
        assert converged == frozenset()
        assert queued == frozenset({'TS1'})
        assert len(recorder.write_hybrid_calls) == 1
        # The adopted artifact is vendored into this round's capture/adopted/ subtree, and it is that
        # vendored copy's path -- not the prior project's -- that is handed to the DOF-conformer
        # extractor for this round's hybrid.
        vendored_path = recorder.extract_dof_calls[0]['transition_states']['TS1']
        assert vendored_path != prior_artifact_path
        assert os.path.dirname(vendored_path) == os.path.join(capture_dir, 'adopted')
        assert os.path.isfile(vendored_path)
        with open(vendored_path) as f:
            vendored_content = f.read()
        # C1: the artifact's Log(...) reference must be rewritten to point at the log file that was
        # ALSO vendored alongside it (t3.pdep.hybrid._vendor_qm_artifacts), not left pointing at
        # 'output.out' relative to a directory that no longer exists next to the vendored copy.
        assert "geometry = Log('output.out')" not in vendored_content
        assert "geometry = Log('logs/TS1/output.out')" in vendored_content
        vendored_log_path = os.path.join(capture_dir, 'adopted', 'logs', 'TS1', 'output.out')
        assert os.path.isfile(vendored_log_path)

    def test_adopted_settings_are_consulted_even_when_this_round_captured_new_qm(self, tmp_path,
                                                                                  monkeypatch):
        """C4: a hybrid network carries ONE energy_settings header, and Arkane applies it to every
        artifact the file references -- adopted ones included. When a round both captures new QM
        and folds in adopted artifacts, letting this round's capture settings win unexamined
        renders the adopted barriers against an energy reference they were never computed under.
        The adopted settings must therefore be loaded every time, not only as a fallback for a
        round that captured nothing."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _usable_capture_result(None, capture_dir, network_path=''))
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1', 'TS2'),
            ilt_ts_labels=(), qm_well_labels=(), warnings=())
        prior_artifact_path = _write_prior_adopted_artifact(tmp_path, 'TS2')
        verified = []

        def _fake_verify_capture(root):
            verified.append(root)
            return _prior_verify_result(root, _FROZEN_ENERGY_SETTINGS)

        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture', _fake_verify_capture)
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID,
                      adopted={'TS2': prior_artifact_path})
        assert verified == [os.path.join(str(tmp_path), 'prior_capture')], \
            "the adopted artifact's own prior capture must be read for its energy settings"

    def test_adopted_settings_that_disagree_on_the_energy_reference_are_refused(self, tmp_path,
                                                                               monkeypatch):
        """Fail closed: there is no correct combined header, so a mismatch must refuse the round
        rather than silently shift the adopted barriers."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _usable_capture_result(None, capture_dir, network_path=''))
        prior_artifact_path = _write_prior_adopted_artifact(tmp_path, 'TS2')
        # Same level of theory, DIFFERENT atom energies: an artifact rendered under the wrong one
        # comes out with a wrong, silently plausible barrier.
        other_settings = dict(_FROZEN_ENERGY_SETTINGS,
                              atom_energies={'C': -37.8, 'H': -0.5, 'O': -75.0})
        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture',
                            lambda root: _prior_verify_result(root, other_settings))
        with pytest.raises(ValueError, match='energy reference'):
            arc_qm_runner(candidates, paths, _config(), _NETWORK_ID,
                          adopted={'TS2': prior_artifact_path})
        assert recorder.write_hybrid_calls == [], \
            'the hybrid must not be written under a settings header the adopted artifacts refuse'

    def test_settings_differing_only_in_provenance_are_not_a_conflict(self, tmp_path, monkeypatch):
        """Every round has its own ARC project directory by construction, so source_paths ALWAYS
        differs between this round's capture and any adopted artifact's. Comparing raw dicts would
        refuse every legitimate adoption while catching no real energy-reference conflict."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, _usable_capture_result(None, capture_dir, network_path=''))
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1', 'TS2'),
            ilt_ts_labels=(), qm_well_labels=(), warnings=())
        prior_artifact_path = _write_prior_adopted_artifact(tmp_path, 'TS2')
        prior_settings = dict(_FROZEN_ENERGY_SETTINGS,
                              source_paths={'input_py': '/round_0/ARC/input.py'})
        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture',
                            lambda root: _prior_verify_result(root, prior_settings))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID,
                      adopted={'TS2': prior_artifact_path})
        assert len(recorder.write_hybrid_calls) == 1

    def test_mutant_adopted_artifact_path_is_not_silently_accepted(self, tmp_path, monkeypatch):
        """Deliverable mutation: substituting an adopted artifact's path with a nonexistent path
        must fail loudly at the hybrid-write boundary, not silently reach
        write_hybrid_network_input_file's qm_transition_states."""
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        capture_result = _empty_capture_result(capture_dir)
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(tmp_path, monkeypatch, capture_result)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',), ilt_ts_labels=(),
            qm_well_labels=(), warnings=())

        try:
            arc_qm_runner(candidates, paths, _config(), _NETWORK_ID,
                          adopted={'TS1': 'MUTANT-NOT-A-PATH'})
            assert False, 'expected a FileNotFoundError'
        except FileNotFoundError:
            pass
        assert recorder.write_hybrid_calls == []


# The exact modelChemistry source text a real ARC project wrote, keyed by the T3 level that names
# its year. Each literal is copied verbatim from real ARC output, never recomputed through the
# chain under test: the wb97xd2023 entry from
# tests/data/pdep_energy_settings/xl1001_project/calcs/statmech/kinetics/input.py:9, the b3lyp2023
# entry from real ARC output inspected once out-of-band, and the composite entry from
# tests/data/pdep_energy_settings/composite_level_project/calcs/statmech/thermo/input.py:9-12
# (keyed by its sp/freq pair; the plain dlpno entry is that capture's energy level). A key that
# names the literal's year resolves to that exact entry under ARC's tie-break, whatever no-year
# keys the corrections database gains later.
_ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL = {
    'wb97xd2023/def2tzvp': "LevelOfTheory(method='wb97xd2023',basis='def2tzvp',software='gaussian')",
    'b3lyp2023/def2tzvp': "LevelOfTheory(method='b3lyp2023',basis='def2tzvp',software='gaussian')",
    'dlpno-ccsd(t)-f122023/cc-pvtz-f12':
        "LevelOfTheory(method='dlpnoccsd(t)f122023',basis='ccpvtzf12',software='orca')",
    ('dlpno-ccsd(t)-f122023/cc-pvtz-f12', 'wb97xd/def2tzvp'): (
        "CompositeLevelOfTheory(\n"
        "    freq=LevelOfTheory(method='wb97xd',basis='def2tzvp',software='gaussian'),\n"
        "    energy=LevelOfTheory(method='dlpnoccsd(t)f122023',basis='ccpvtzf12',software='orca')\n"
        ")"
    ),
}
# The levels the frozen captures above were computed at, spelled with their year.
_CAPTURED_LEVEL = 'wb97xd2023/def2tzvp'
_CAPTURED_COMPOSITE_SP_LEVEL = 'dlpno-ccsd(t)-f122023/cc-pvtz-f12'
_CAPTURED_B3LYP_LEVEL = 'b3lyp2023/def2tzvp'


def _arc_model_chemistry_text(sp_level: str, freq_level: str | None = None) -> str:
    """The exact ``modelChemistry`` source text a real ARC project writes for this level (or
    sp/freq pair) -- a fixed, pre-captured literal (see ``_ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL``
    above), not one recomputed via the same normalization chain the code under test uses."""
    if freq_level is not None and (sp_level, freq_level) in _ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL:
        return _ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL[(sp_level, freq_level)]
    return _ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL[sp_level]


def _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL, freq_level=None,
                            network_id='network1_1', network_source_text=None) -> None:
    """Build a real capture manifest under ``tmp_path`` by calling ``capture_ts_artifacts`` itself
    (mirrors ``tests/test_pdep/test_capture.py``'s own fixture-building style), so
    ``adopt_prior_qm`` is exercised against the exact format ``t3.pdep.capture`` writes rather than
    a hand-rolled shape. The manifest ends up at ``tmp_path/capture/capture_manifest.yml``, nested
    the same way a real T3 project's ``PDep_capture`` directory is nested under an iteration
    subdirectory -- ``adopt_prior_qm`` must find it by walking ``tmp_path``, not by assuming a
    fixed relative path. The vendored network source defaults to the REAL ``network799_1``
    fixture, because adoption resolves each record's transition state to its structural channel
    in the capture's own vendored network copy -- a capture vendored over an unparseable stub
    offers nothing adoptable (a case one test pins deliberately, via ``network_source_text``).
    """
    arc_dir = str(tmp_path / 'arc_project')
    os.makedirs(arc_dir, exist_ok=True)
    arc_label = arc_ts_label(network_id, ts_label)
    expected_path = expected_ts_artifact_path(arc_dir, arc_label)
    record = TSJoinRecord(network_id=network_id, network_ts_label=ts_label, status=JOIN_STATUS_QUEUED,
                          arc_ts_label=arc_label, expected_artifact_path=expected_path,
                          reason='Queued to ARC.', coefficient=0.05, delta_ln_k=0.02,
                          path_reaction_labels=(f'reaction{ts_label[2:]}',))

    os.makedirs(os.path.dirname(expected_path), exist_ok=True)
    log_path = os.path.join(os.path.dirname(expected_path), 'output.out')
    with open(log_path, 'w') as f:
        f.write('stub quantum chemistry log\n')
    with open(expected_path, 'w') as f:
        f.write("linear = False\n\nspinMultiplicity = 2\n\nenergy = Log('output.out')\n\n"
                "geometry = Log('output.out')\n\nfrequencies = Log('output.out')\n")

    output_dir = os.path.join(arc_dir, 'output')
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, 'status.yml'), 'a') as f:
        f.write(f"{arc_label}:\n  convergence: true\n  job_types: {{}}\n  paths: {{}}\n  info: ''\n"
                "  errors: ''\n")
    with open(os.path.join(output_dir, 'output.yml'), 'w') as f:
        f.write('{}\n')

    statmech_dir = os.path.join(arc_dir, 'calcs', 'statmech', 'kinetics')
    os.makedirs(statmech_dir, exist_ok=True)
    with open(os.path.join(statmech_dir, 'input.py'), 'w') as f:
        f.write(f"modelChemistry = {_arc_model_chemistry_text(level, freq_level)}\n\nuseHinderedRotors = True\n\n"
                "useAtomCorrections = True\n\n"
                "atomEnergies = {'C': -37.844411, 'H': -0.499818, 'N': -54.581501, 'O': -75.062219}\n\n"
                "useBondCorrections = False\n")

    networks_dir = str(tmp_path / 'networks')
    os.makedirs(networks_dir, exist_ok=True)
    source_path = os.path.join(networks_dir, f'{network_id}.py')
    if network_source_text is None:
        shutil.copyfile(_FIXTURE_NETWORK_PATH, source_path)
    else:
        with open(source_path, 'w') as f:
            f.write(network_source_text)
    networks = {network_id: {'source_path': source_path, 'source_sha256': hash_file(source_path),
                             'method': 'MSC'}}

    capture_dir = str(tmp_path / 'capture')
    capture_ts_artifacts([record], arc_dir, capture_dir, networks=networks,
                         sensitivity_by_ts={record.key: (record.coefficient, record.delta_ln_k)})


# THIS run's own ADOPTION channel-key map, computed over the same real fixture the prior captures
# vendor -- what run_pes_loop itself hands adopt_prior_qm. Family-qualified, not endpoints-only:
# adoption compares two unrelated files, where a different pathway between the same endpoints
# would key identically. Of network799_1's three path reactions only reaction1 (TS1) names a
# family, so this map holds TS1 alone -- TS2 and TS3 are refused rather than matched on their
# endpoints, which is the point.
_FIXTURE_CHANNEL_KEYS = adoption_channel_keys_by_ts_label(
    parse_pdep_network_file(path=_FIXTURE_NETWORK_PATH))


class TestAdoptPriorQM(object):

    def test_no_projects_adopts_nothing(self):
        assert adopt_prior_qm([], 'network1_1', _CAPTURED_LEVEL, _FIXTURE_CHANNEL_KEYS) == {}

    def test_a_missing_project_is_skipped_not_fatal(self, tmp_path):
        """A stale path in a config must not kill a run that would otherwise work."""
        assert adopt_prior_qm([str(tmp_path / 'gone')], 'network1_1', _CAPTURED_LEVEL,
                              _FIXTURE_CHANNEL_KEYS) == {}

    def test_matching_level_of_theory_is_adopted(self, tmp_path):
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS)
        assert 'TS1' in adopted

    def test_adopted_artifact_path_points_at_the_real_captured_file(self, tmp_path):
        """Regression for mutation (f): a prior round asserted only key membership, so a mutant
        that returns the wrong path (or a constant) still passed. Assert the value itself."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS)
        assert os.path.isfile(adopted['TS1'])
        with open(adopted['TS1']) as f:
            content = f.read()
        assert "geometry = Log(" in content and 'output.out' in content
        assert adopted['TS1'] != 'MUTANT-NOT-A-PATH'

    def test_mismatched_level_of_theory_is_refused(self, tmp_path):
        """Mixing levels inside one barrier makes the rate inconsistent, so a non-matching prior
        result is not adopted even though it exists and converged. b3lyp/def2tzvp normalizes to a
        genuinely different LevelOfTheory(...) string, not merely a different raw string."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_B3LYP_LEVEL)
        assert adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                              _FIXTURE_CHANNEL_KEYS) == {}

    def test_a_different_network_id_is_still_adopted_on_structural_match(self, tmp_path):
        """Important (fix round 2): network_id is NEVER a gate -- this function's own docstring
        states Arkane's network_id never matches across independent PES-loop runs by construction,
        so gating on it would refuse the exact case adoption exists to serve. A manifest recorded
        under a completely different network_id is still adopted when its path_reaction_labels
        structurally match THIS run's own candidates."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL,
                                network_id='network9_9')
        adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS)
        assert 'TS1' in adopted

    def test_no_structural_match_is_not_adopted(self, tmp_path):
        """C3/I1: network_id alone is not enough -- a record whose structural channel key matches
        none of THIS run's own transition states is refused, even with a matching network_id and
        level of theory."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL)
        other_channels_only = {ts: key for ts, key in _FIXTURE_CHANNEL_KEYS.items() if ts != 'TS1'}
        assert adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                              other_channels_only) == {}

    def test_status_gate_refuses_non_usable_artifacts(self, tmp_path, monkeypatch):
        """Regression for mutation (d): dropping the ARTIFACT_STATUS_USABLE check must not let a
        non-usable (e.g. UNVERIFIED) record be adopted."""
        manifest_dir = tmp_path / 'proj' / 'capture'
        manifest_dir.mkdir(parents=True)
        (manifest_dir / CAPTURE_MANIFEST_FILE_NAME).write_text('stub')
        networks_dir = manifest_dir / 'networks'
        networks_dir.mkdir()
        shutil.copyfile(_FIXTURE_NETWORK_PATH, str(networks_dir / 'network1_1.py'))
        record = TSArtifactRecord(network_id='network1_1', network_ts_label='TS1', arc_ts_label='X',
                                  status=ARTIFACT_STATUS_UNVERIFIED,
                                  artifact_path=str(tmp_path / 'qm' / 'TS1.py'),
                                  path_reaction_labels=('reaction1',))
        verify_result = VerifyResult(
            capture_dir=str(manifest_dir),
            manifest_path=str(manifest_dir / CAPTURE_MANIFEST_FILE_NAME),
            record_count=1, captured_artifact_count=1,
            networks={'network1_1': {'captured_path': os.path.join('networks', 'network1_1.py')}},
            energy_settings={'model_chemistry': _arc_model_chemistry_text(_CAPTURED_LEVEL)},
            ts_records=(record,))
        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture', lambda root: verify_result)
        adopted = adopt_prior_qm([str(tmp_path / 'proj')], 'network1_1', _CAPTURED_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS)
        assert adopted == {}

    def test_conflicting_prior_captures_are_refused_not_last_write_wins(self, tmp_path, monkeypatch):
        """I5: two manifests offering different artifacts for the same structurally-matched local
        TS label must not silently pick one by os.walk order -- reuse for that label is refused."""
        record_a = TSArtifactRecord(network_id='network1_1', network_ts_label='TS1', arc_ts_label='A',
                                    status=ARTIFACT_STATUS_USABLE, artifact_path='/a/TS1.py',
                                    path_reaction_labels=('reaction1',))
        record_b = TSArtifactRecord(network_id='network1_1', network_ts_label='TS1', arc_ts_label='B',
                                    status=ARTIFACT_STATUS_USABLE, artifact_path='/b/TS1.py',
                                    path_reaction_labels=('reaction1',))
        energy_settings = {'model_chemistry': _arc_model_chemistry_text(_CAPTURED_LEVEL)}
        results_by_root = {}

        def _fake_verify_capture(root):
            return results_by_root[root]

        for name, record in (('proj_a', record_a), ('proj_b', record_b)):
            manifest_dir = tmp_path / name / 'capture'
            manifest_dir.mkdir(parents=True)
            (manifest_dir / CAPTURE_MANIFEST_FILE_NAME).write_text('stub')
            # Each fake capture must vendor a REAL, parseable network copy: adoption resolves the
            # record's transition state to its structural channel in that copy, and a capture
            # without one offers nothing adoptable (so the conflict logic under test would never
            # even be reached).
            networks_dir = manifest_dir / 'networks'
            networks_dir.mkdir()
            shutil.copyfile(_FIXTURE_NETWORK_PATH, str(networks_dir / 'network1_1.py'))
            results_by_root[str(manifest_dir)] = VerifyResult(
                capture_dir=str(manifest_dir),
                manifest_path=str(manifest_dir / CAPTURE_MANIFEST_FILE_NAME),
                record_count=1, captured_artifact_count=1,
                networks={'network1_1': {'captured_path': os.path.join('networks', 'network1_1.py')}},
                energy_settings=energy_settings, ts_records=(record,))

        monkeypatch.setattr('t3.pdep.pes_qm.verify_capture', _fake_verify_capture)
        adopted = adopt_prior_qm([str(tmp_path / 'proj_a'), str(tmp_path / 'proj_b')],
                                 'network1_1', _CAPTURED_LEVEL, _FIXTURE_CHANNEL_KEYS)
        assert adopted == {}


class TestNormalizedModelChemistry(object):
    """Direct coverage for _normalized_model_chemistry. Its job is to reproduce, byte for byte,
    the model_chemistry string ARC itself wrote into the capture manifest -- anything less and
    every prior capture is refused on a mismatch that does not exist."""

    def test_resolvable_level_returns_arcs_own_literal(self):
        """T3 returns the plain spelling ARC's own resolver gives once a frequency scale factor is settled."""
        level = Level(repr='wb97xd/def2tzvp')
        arcs_own = get_arkane_model_chemistry(level, freq_level=level, freq_scale_factor=1)
        assert arcs_own is not None
        assert _normalized_model_chemistry('wb97xd/def2tzvp') == arcs_own

    def test_a_composite_sp_freq_pair_resolves_instead_of_going_dead(self):
        """The schema permits sp_level != freq_level. ARC settles its frequency scale factor from
        the FREQUENCY level (ARC.check_freq_scaling_factor) before the Arkane adapter runs, so the
        manifest carries the plain LevelOfTheory repr of the SP level. Deriving the factor from the
        SP level instead yields None for an SP level with no tabulated factor of its own,
        get_arkane_model_chemistry then raises, this function reported 'unresolvable', and reuse
        was silently dead for the entire composite configuration."""
        normalized = _normalized_model_chemistry(_CAPTURED_COMPOSITE_SP_LEVEL, 'wb97xd/def2tzvp')
        assert normalized is not None, 'reuse is dead for every composite sp/freq configuration'
        # ARC writes the SP level's plain repr once its own freq scale factor is settled.
        assert normalized == _arc_model_chemistry_text(_CAPTURED_COMPOSITE_SP_LEVEL)
        # The OTHER spelling -- what an ARC that had not settled a scale factor wrote, vendored
        # verbatim in this repository -- must be accepted too: it is the same pair of levels, and
        # refusing it would refuse reuse from every capture written on that side of the change.
        assert _arc_model_chemistry_text(_CAPTURED_COMPOSITE_SP_LEVEL, 'wb97xd/def2tzvp') \
            in _normalized_model_chemistries(_CAPTURED_COMPOSITE_SP_LEVEL, 'wb97xd/def2tzvp')

    def test_an_explicit_year_selects_that_year_and_both_spellings_are_one_level_for_reuse(
            self, tmp_path, monkeypatch):
        """The year spelling resolves to its own entry and no-year prefers a no-year entry, yet a capture under either is admitted for the other."""
        _use_synthetic_corrections_database(tmp_path / 'db_a', monkeypatch, with_no_year_key=False)
        assert _normalized_model_chemistry('wb97xd/def2tzvp') == _YEAR_KEY
        assert _normalized_model_chemistry(_CAPTURED_LEVEL) == _YEAR_KEY

        _use_synthetic_corrections_database(tmp_path / 'db_b', monkeypatch, with_no_year_key=True)
        assert _normalized_model_chemistry('wb97xd/def2tzvp') == _NO_YEAR_KEY
        assert _normalized_model_chemistry(_CAPTURED_LEVEL) == _YEAR_KEY
        assert _YEAR_KEY in _admissible_model_chemistries('wb97xd/def2tzvp', 'wb97xd/def2tzvp',
                                                          _YEAR_KEY)
        assert _NO_YEAR_KEY in _admissible_model_chemistries(_CAPTURED_LEVEL, 'wb97xd/def2tzvp',
                                                             _NO_YEAR_KEY)

    def test_a_level_arc_cannot_resolve_at_all_returns_none_not_raise(self, caplog):
        """The documented degradation: a level with no AEC entry anywhere yields None with a
        warning, so adopt_prior_qm reports 'nothing will be adopted' rather than the run dying
        before round 0."""
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_qm'):
            assert _normalized_model_chemistry('notamethod/notabasis') is None

    def test_adopt_prior_qm_survives_an_unresolvable_level(self, tmp_path, caplog):
        """End to end through adopt_prior_qm: an unresolvable requested level must degrade to
        'nothing adopted' with a warning, never to a crash before round 0."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL)
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_qm'):
            adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', 'notamethod/notabasis',
                                     _FIXTURE_CHANNEL_KEYS)
        assert adopted == {}
        assert 'nothing will be adopted' in caplog.text

    def test_adopt_prior_qm_reuses_a_composite_level_capture(self, tmp_path):
        """The end-to-end shape of the dead-reuse defect: a prior capture made under a composite
        sp/freq pair must actually be adopted when this run asks for the same pair."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_COMPOSITE_SP_LEVEL,
                                freq_level='wb97xd/def2tzvp')
        adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_COMPOSITE_SP_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS, freq_level='wb97xd/def2tzvp')
        assert 'TS1' in adopted

    def test_a_composite_capture_is_refused_without_the_frequency_level(self, tmp_path):
        """The negative half, and the reason freq_level had to be threaded through the API at all:
        a caller that does not supply it cannot reconstruct the spelling ARC wrote, so the same
        capture is refused. This is what the fix moves -- not a match that was loosened."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_COMPOSITE_SP_LEVEL,
                                freq_level='wb97xd/def2tzvp')
        assert adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_COMPOSITE_SP_LEVEL,
                              _FIXTURE_CHANNEL_KEYS) == {}


class TestAdoptPriorQMRefusesRecordsWithoutStructuralEvidence(object):

    def test_record_whose_vendored_network_offers_no_structural_identity_is_refused(self, tmp_path,
                                                                                    caplog):
        """A usable record whose transition state cannot be resolved to a channel in the
        capture's own vendored network copy (here: a stub network with no reactions at all) cannot
        be structurally matched -- it must be refused with a log line saying exactly that, never
        matched by any label."""
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL,
                                network_source_text="# stub RMG network file\n"
                                                    "network(label='network1_1')\n")
        with caplog.at_level(logging.INFO, logger='t3.pdep.pes_qm'):
            adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                                     _FIXTURE_CHANNEL_KEYS)
        assert adopted == {}
        assert 'no unambiguous structural channel identity' in caplog.text
        assert 'matches none of' not in caplog.text


class TestAdoptedEnergySettings(object):
    """Direct coverage for _adopted_energy_settings, which previously had none at all -- deleting
    its whole fallback left the suite green."""

    def test_empty_adopted_returns_none(self):
        assert _adopted_energy_settings(dict()) is None

    def test_settings_come_from_the_adopted_artifacts_own_prior_manifest(self, tmp_path):
        _write_capture_manifest(tmp_path, ts_label='TS1', level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path)], 'network1_1', _CAPTURED_LEVEL,
                                 _FIXTURE_CHANNEL_KEYS)
        settings = _adopted_energy_settings(adopted)
        assert settings['model_chemistry'] == _arc_model_chemistry_text(_CAPTURED_LEVEL)
        assert settings['use_hindered_rotors'] is True

    def test_conflicting_prior_manifests_raise_rather_than_guess(self, tmp_path):
        _write_capture_manifest(tmp_path / 'proj_a', ts_label='TS1', level=_CAPTURED_LEVEL)
        _write_capture_manifest(tmp_path / 'proj_b', ts_label='TS2', level=_CAPTURED_B3LYP_LEVEL)
        adopted_a = adopt_prior_qm([str(tmp_path / 'proj_a')], 'network1_1', _CAPTURED_LEVEL,
                                   _FIXTURE_CHANNEL_KEYS)
        # proj_b's TS2 is deliberately NOT reached through adopt_prior_qm: reaction2 of the
        # fixture network names no RMG family, so its channel is identified by its endpoints
        # alone and adoption now refuses it outright (see adoption_channel_keys_by_ts_label).
        # _adopted_energy_settings is the unit under test here, and it takes a label -> artifact
        # map, so proj_b's captured artifact is taken straight off disk.
        adopted_b = {'TS2': glob.glob(os.path.join(str(tmp_path), 'proj_b', '**', 'qm', '*TS2.py'),
                                      recursive=True)[0]}
        with pytest.raises(ValueError, match='conflicting'):
            _adopted_energy_settings(adopted_a | adopted_b)


class TestArcQmRunnerSensitivityEvidence(object):
    """Defect 1: arc_qm_runner must freeze real sensitivity evidence onto its join records and
    hand it to capture_ts_artifacts -- and must refuse, BEFORE any QM is spent, a candidate that
    carries none, rather than let capture (rightly) refuse the artifact after ARC already ran."""

    def test_capture_receives_the_candidates_own_evidence_keyed_by_record(self, tmp_path, monkeypatch):
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        recorder.capture_result = _empty_capture_result(os.path.join(str(tmp_path), 'capture'))
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert len(recorder.capture_ts_artifacts_calls) == 1
        sensitivity_by_ts = recorder.capture_ts_artifacts_calls[0]['sensitivity_by_ts']
        assert sensitivity_by_ts == {(_NETWORK_ID, 'TS1'): (0.05, 0.02)}

    def test_a_candidate_without_evidence_is_refused_before_arc_ever_runs(self, tmp_path, monkeypatch):
        paths, _candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        naked = (_candidate(ts_label='TS1', reactants=('O-2(13598)', 'CO2(11)'),
                            products=('O=C1OO1(21648)',), coefficient=None, delta_ln_k=None),)
        with pytest.raises(ValueError, match='no sensitivity evidence'):
            arc_qm_runner(naked, paths, _config(), _NETWORK_ID)
        assert _FakeARC.constructions == []
        assert _FakeARC.execute_calls == 0
        assert recorder.capture_ts_artifacts_calls == []

    def test_a_requested_candidate_needs_no_evidence_and_its_capture_says_so(self, tmp_path, monkeypatch):
        """Under a ``selection`` the request is the reason, so there may be no coefficient."""
        paths, candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        recorder.capture_result = _empty_capture_result(os.path.join(str(tmp_path), 'capture'))
        naked = (_candidate(ts_label='TS1', reactants=('O-2(13598)', 'CO2(11)'),
                            products=('O=C1OO1(21648)',), coefficient=None, delta_ln_k=None),)
        requested = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                                  selection={'transition_states': ['TS1']})
        arc_qm_runner(naked, paths, requested, _NETWORK_ID)
        assert _FakeARC.execute_calls == 1
        (call,) = recorder.capture_ts_artifacts_calls
        assert call['selection_basis'] == 'requested'
        assert call['sensitivity_by_ts'] == {(_NETWORK_ID, 'TS1'): (None, None)}
        arc_qm_runner(candidates, paths, _config(), _NETWORK_ID)
        assert 'selection_basis' not in recorder.capture_ts_artifacts_calls[1]

    @pytest.mark.parametrize('half', [{'coefficient': None}, {'delta_ln_k': None}])
    def test_a_requested_candidate_with_half_of_its_evidence_is_refused_before_arc(self, tmp_path, monkeypatch,
                                                                                   half):
        """The capture would refuse it, but only after the QM is spent."""
        paths, _candidates, recorder, _network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        candidate = _candidate(ts_label='TS1', reactants=('O-2(13598)', 'CO2(11)'),
                               products=('O=C1OO1(21648)',), **{'coefficient': 1e-4, 'delta_ln_k': 0.8, **half})
        requested = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                                  selection='all')
        with pytest.raises(ValueError, match='sensitivity evidence'):
            arc_qm_runner((candidate,), paths, requested, _NETWORK_ID)
        assert _FakeARC.execute_calls == 0
        assert recorder.capture_ts_artifacts_calls == []


class TestArcQmRunnerWithNothingQueued(object):
    """Defect 2: a round with nothing to queue (every candidate satisfied by adoption) must skip
    ARC and capture ENTIRELY -- capture_ts_artifacts refuses an empty join_records by design, and
    the previous behaviour crashed a fully-adopted round 0 out of run_pes_loop -- and go straight
    to vendoring the adopted artifacts and writing the hybrid."""

    def test_all_adopted_round_skips_arc_and_capture_and_still_calls_the_hybrid_writer(
            self, tmp_path, monkeypatch):
        # A REAL prior capture (built by capture_ts_artifacts itself), adopted through the real
        # adopt_prior_qm, so the vendoring below and _adopted_energy_settings both run against the
        # exact artifact and manifest formats production writes -- no hand-rolled shapes.
        _write_capture_manifest(tmp_path / 'prior_project', ts_label='TS1',
                                level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path / 'prior_project')], _NETWORK_ID,
                                 _CAPTURED_LEVEL, _FIXTURE_CHANNEL_KEYS)
        assert adopted, 'fixture must adopt TS1 for this test to mean anything'

        paths, _candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        recorder.hybrid_result = HybridNetworkResult(
            dest_path=hybrid_network_path(paths, _NETWORK_ID), qm_ts_labels=('TS1',),
            ilt_ts_labels=(), qm_well_labels=(), warnings=())

        converged, queued = arc_qm_runner((), paths, _config(), _NETWORK_ID, adopted=adopted)

        assert converged == frozenset()
        assert queued == frozenset()
        # Nothing was queued, so ARC must never have been constructed or executed, and
        # capture_ts_artifacts must never have been called at all.
        assert _FakeARC.constructions == []
        assert _FakeARC.execute_calls == 0
        assert recorder.capture_ts_artifacts_calls == []
        # The hybrid still fires: the adopted artifact is vendored under THIS round's own capture
        # directory, the source is the round's explored network (no captured copy exists), the
        # method is the configured one, the frozen numbers come from the adopted artifact's own
        # prior manifest, and the level is this run's own resolved one.
        assert len(recorder.write_hybrid_calls) == 1
        call = recorder.write_hybrid_calls[0]
        vendored_path = recorder.extract_dof_calls[0]['transition_states']['TS1']
        assert os.path.dirname(vendored_path) == os.path.join(paths.capture, 'adopted')
        assert os.path.isfile(vendored_path)
        assert call['source_path'] == network_path
        assert call['method'] == 'MSC'
        assert call['dest_path'] == hybrid_network_path(paths, _NETWORK_ID)
        assert call['energy_settings'].model_chemistry == _normalized_model_chemistry(
            _config().qm.sp_level, _config().qm.freq_level)
        assert call['energy_settings'].atom_energies == _adopted_energy_settings(adopted)['atom_energies']

    def test_nothing_queued_and_nothing_adopted_returns_empty_without_touching_arc(self, tmp_path,
                                                                                   monkeypatch):
        paths, _candidates, recorder, network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        converged, queued = arc_qm_runner((), paths, _config(), _NETWORK_ID)
        assert converged == frozenset()
        assert queued == frozenset()
        assert _FakeARC.constructions == []
        assert _FakeARC.execute_calls == 0
        assert recorder.capture_ts_artifacts_calls == []
        assert recorder.write_hybrid_calls == []


# --- Real capture + real hybrid write: the pilot's own post-submission path --------------------
#
# TestArcQmRunner above mocks BOTH capture_ts_artifacts and write_hybrid_network_input_file, so the
# real capture-to-hybrid path -- the half of arc_qm_runner that has never run against a real ARC
# project -- was left entirely un-driven, exactly the fully-mocked seam this project's standing rule
# forbids. These tests drive it for real, stubbing ONLY ARC's cluster gateway (construction and
# .execute()), against a fabricated *completed* ARC project shaped from what ARC actually writes.
#
# They specifically cover the atom-energy path the PILOT's own level (wb97xd/def2tzvp) takes: a real
# ARC input.py sets useAtomCorrections=True with NO inline atomEnergies (verified against a real ARC
# project on disk, /home/alon/Projects/linear/xl1001), and the numeric corrections are sourced from
# output.yml's atom_energy_corrections block. The inline-atomEnergies fixtures elsewhere in this
# file never exercise that path -- and write_hybrid_network_input_file refuses use_atom_corrections
# with atom_energies=None, so a break in the output.yml sourcing turns the pilot's first captured
# round into a post-QM-spend crash.

# The real wb97xd2023/def2tzvp atom-energy corrections, as an ARC output.yml records them (copied
# from /home/alon/Projects/linear/xl1001/output/output.yml, restricted to CHONS).
_OUTPUT_YML_ATOM_ENERGY_CORRECTIONS = {
    'C': -37.84706210301937, 'H': -0.5006557872395249,
    'N': -54.584995947182875, 'O': -75.07252406126821,
}


def _fabricate_completed_arc_project(arc_project, network_id, network_ts_label,
                                     level=_CAPTURED_LEVEL):
    """Populate ``arc_project`` as a completed ARC run that converged ``network_ts_label``.

    Shaped from what ARC actually writes for the pilot's level: ``useAtomCorrections = True`` with
    NO inline ``atomEnergies`` in ``calcs/statmech/kinetics/input.py``, the numeric corrections in
    ``output/output.yml``'s ``atom_energy_corrections`` block. Returns the ARC TS label.
    """
    arc_label = arc_ts_label(network_id, network_ts_label)
    artifact_path = expected_ts_artifact_path(arc_project, arc_label)
    os.makedirs(os.path.dirname(artifact_path), exist_ok=True)
    # Log(...) argument is resolved against the artifact's own directory and confined to the ARC
    # project, so the referenced log sits beside the artifact. It must be a REAL electronic-structure
    # log: the DOF-conformer extraction (t3.pdep.dof_conformers) now drives Arkane over this artifact,
    # and Arkane's ess_factory rejects anything it cannot identify as a supported QM log. A vendored
    # nC3H7 -> iC3H7 TS freq log (C3H7, doublet, one imaginary frequency) matches the artifact's
    # linear=False / spinMultiplicity=2 header below.
    shutil.copyfile(_FIXTURE_QM_FREQ_LOG_PATH, os.path.join(os.path.dirname(artifact_path), 'output.out'))
    with open(artifact_path, 'w') as f:
        f.write("linear = False\n\nspinMultiplicity = 2\n\nenergy = Log('output.out')\n\n"
                "geometry = Log('output.out')\n\nfrequencies = Log('output.out')\n")
    statmech_dir = os.path.join(arc_project, 'calcs', 'statmech', 'kinetics')
    os.makedirs(statmech_dir, exist_ok=True)
    with open(os.path.join(statmech_dir, 'input.py'), 'w') as f:
        # No atomEnergies line -- exactly what ARC writes for a level whose AEC live in its own
        # database (the pilot's wb97xd/def2tzvp), which ARC reports as "AEC matched".
        f.write(f"modelChemistry = {_arc_model_chemistry_text(level)}\n\n"
                "frequencyScaleFactor = 0.988\n\nuseHinderedRotors = True\n\n"
                "useAtomCorrections = True\n\nuseBondCorrections = False\n")
    output_dir = os.path.join(arc_project, 'output')
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, 'status.yml'), 'w') as f:
        f.write(f"{arc_label}:\n  convergence: true\n  errors: ''\n  info: ''\n")
    with open(os.path.join(output_dir, 'output.yml'), 'w') as f:
        f.write(f"{arc_label}:\n  converged: true\n")
        f.write("atom_energy_corrections:\n")
        for element, value in _OUTPUT_YML_ATOM_ENERGY_CORRECTIONS.items():
            f.write(f"  {element}: {value!r}\n")
        f.write("freq_scale_factor: 0.988\n")
    return arc_label


def _real_drive_setup(tmp_path, monkeypatch, round_index=0):
    """Drive arc_qm_runner with the REAL capture + REAL hybrid write, stubbing only ARC.

    Returns ``(paths, candidate, arc_label, project_directory)``. The explored network is the real
    network799_1 fixture; the ARC project is a fabricated *completed* run that converged TS1.
    """
    project_directory = str(tmp_path)
    paths = round_paths(project_directory, round_index)
    final_dir = os.path.join(paths.explorer_output, 'pdep', 'final')
    os.makedirs(final_dir)
    shutil.copyfile(_FIXTURE_NETWORK_PATH, os.path.join(final_dir, f'{_NETWORK_ID}.py'))
    os.makedirs(paths.arc_project)
    arc_label = _fabricate_completed_arc_project(paths.arc_project, _NETWORK_ID, 'TS1')

    candidate = _candidate(ts_label='TS1', family='1+2_Cycloaddition',
                           reactants=('O-2(13598)', 'CO2(11)'), products=('O=C1OO1(21648)',),
                           label='reaction1', coefficient=0.05, delta_ln_k=0.02)

    _FakeARC.constructions = []
    _FakeARC.execute_calls = 0
    monkeypatch.setattr('t3.pdep.pes_qm.ARC', _FakeARC)  # the ONLY cluster-touching seam stubbed
    return paths, candidate, arc_label, project_directory


def _hybrid_atom_energies(hybrid_path):
    """Recover the ``atomEnergies`` dict the hybrid network file carries (ast, no exec)."""
    import ast
    with open(hybrid_path) as f:
        tree = ast.parse(f.read())
    for node in ast.walk(tree):
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == 'atomEnergies'):
            return ast.literal_eval(node.value)
    return None


def _hybrid_transition_state_block(hybrid_path, label):
    """Return the source text of the ``transitionState(...)`` call for ``label`` (ast, no exec).

    The DOF-consistent hybrid writer splices a QM'd TS in inline -- ``label``, ``E0``,
    ``HarmonicOscillator`` modes and the single imaginary ``frequency`` -- rather than by-reference
    into a vendored ``qm/`` file, so a test asserts a TS is QM (not an RMG/ILT estimate) by looking
    at that TS's own inline block."""
    with open(hybrid_path) as f:
        source = f.read()
    for node in ast.walk(ast.parse(source)):
        if (isinstance(node, ast.Expr) and isinstance(node.value, ast.Call)
                and isinstance(node.value.func, ast.Name) and node.value.func.id == 'transitionState'):
            for kw in node.value.keywords:
                if (kw.arg == 'label' and isinstance(kw.value, ast.Constant)
                        and kw.value.value == label):
                    return ast.get_source_segment(source, node.value)
    return None


class TestArcQmRunnerRealCaptureHybrid(object):
    """arc_qm_runner's post-submission path (capture + hybrid write) driven for real, with only
    ARC stubbed -- the seam TestArcQmRunner mocks and the pilot has never run."""

    def test_converged_ts_is_captured_and_folded_into_a_self_contained_hybrid(self, tmp_path, monkeypatch):
        paths, candidate, arc_label, _ = _real_drive_setup(tmp_path, monkeypatch)
        converged, queued = arc_qm_runner((candidate,), paths, _config(), _NETWORK_ID)
        assert converged == frozenset({'TS1'})
        assert queued == frozenset({'TS1'})
        # The artifact was really vendored into this round's capture directory.
        assert os.path.isfile(captured_qm_artifact_path(paths.capture, arc_label))
        # A real hybrid network was written where the loop looks for it next round.
        hybrid_path = hybrid_network_path(paths, _NETWORK_ID)
        assert os.path.isfile(hybrid_path)
        with open(hybrid_path) as f:
            hybrid_text = f.read()
        # The converged TS is folded in as a QM statmech reference, not an RMG/ILT estimate: the
        # DOF-normalized (vibration-only) conformer is spliced INLINE into TS1's own block -- its
        # HarmonicOscillator vibrational modes and the single imaginary frequency of a TS.
        ts1_block = _hybrid_transition_state_block(hybrid_path, 'TS1')
        assert ts1_block is not None, "TS1 was not folded into the hybrid at all"
        assert 'HarmonicOscillator(' in ts1_block
        assert "frequency = (" in ts1_block and "'cm^-1')" in ts1_block
        # ...and the hybrid is self-contained: the whole conformer lives in the file, so it points
        # at no external qm/ statmech artifact and no Log() -- nothing escapes the round.
        assert 'qm/' not in hybrid_text
        assert 'Log(' not in hybrid_text
        assert not os.path.isdir(os.path.join(os.path.dirname(hybrid_path), 'qm'))

    def test_the_real_arc_class_accepts_the_kwargs_and_serializes_them(self, tmp_path, monkeypatch):
        """Drive the REAL ``arc.main.ARC``, stubbing only ``execute`` -- the one cluster-touching call.

        Every other test here replaces the whole class with ``_FakeARC``, which accepts any kwargs
        and returns whatever ``as_dict`` is written to return. That validates this module's WIRING
        but asserts nothing about the real constructor: a kwarg ARC has renamed, dropped, or made
        stricter would sail through all of them and only fail in a pilot run, after the quantum
        chemistry has been paid for. Constructing ARC is inert -- it resolves levels of theory and
        builds a dict, touching no cluster -- so the real seam is cheap to exercise exactly once.
        """
        from arc.common import read_yaml_file
        from arc.main import ARC

        executed = []
        monkeypatch.setattr(ARC, 'execute', lambda self: executed.append(True), raising=True)
        monkeypatch.setattr('t3.pdep.pes_qm.ARC', ARC)

        paths, candidate, _arc_label, _ = _real_drive_setup(tmp_path, monkeypatch)
        # _real_drive_setup installs the fake; put the real class back after it.
        monkeypatch.setattr('t3.pdep.pes_qm.ARC', ARC)

        arc_qm_runner((candidate,), paths, _config(), _NETWORK_ID)

        assert executed == [True], 'the real ARC.execute seam was not reached'
        arc_input_path = os.path.join(paths.arc_project, ARC_INPUT_FILE_NAME)
        assert os.path.isfile(arc_input_path), 'the real ARC.as_dict() output was never persisted'
        persisted = read_yaml_file(arc_input_path)
        # The real as_dict() round-trips the project name this module sets, which is the one field
        # pes_qm itself injects (arc_kwargs.setdefault('project', network_id)).
        assert persisted['project'] == _NETWORK_ID

    def test_atom_energies_sourced_from_output_yml_reach_the_hybrid(self, tmp_path, monkeypatch):
        """The pilot's own atom-energy path: input.py sets useAtomCorrections=True with NO inline
        atomEnergies, so the numeric corrections must be sourced from output.yml and written into
        the hybrid's atomEnergies. If that sourcing breaks, write_hybrid refuses (atom_energies is
        None with use_atom_corrections True) and the pilot's first captured round crashes AFTER the
        QM spend -- this test is the guard for that."""
        paths, candidate, _arc_label, _ = _real_drive_setup(tmp_path, monkeypatch)
        arc_qm_runner((candidate,), paths, _config(), _NETWORK_ID)
        hybrid_path = hybrid_network_path(paths, _NETWORK_ID)
        atom_energies = _hybrid_atom_energies(hybrid_path)
        assert atom_energies == _OUTPUT_YML_ATOM_ENERGY_CORRECTIONS

    def test_round_two_read_back_adopts_the_prior_capture(self, tmp_path, monkeypatch):
        """The round-two read-back: a later run (or round) pointed at this project rediscovers the
        captured artifact by structural channel key + model-chemistry match -- the config.reuse
        path run_pes_loop drives before round 0."""
        paths, candidate, _arc_label, project_directory = _real_drive_setup(tmp_path, monkeypatch)
        arc_qm_runner((candidate,), paths, _config(), _NETWORK_ID)
        network = parse_pdep_network_file(_FIXTURE_NETWORK_PATH)
        adopted = adopt_prior_qm([project_directory], _NETWORK_ID, _CAPTURED_LEVEL,
                                 adoption_channel_keys_by_ts_label(network),
                                 freq_level='wb97xd/def2tzvp')
        assert set(adopted) == {'TS1'}
        assert os.path.isfile(adopted['TS1'])

    def test_cross_round_adopted_artifact_is_re_folded_into_a_self_contained_hybrid(self, tmp_path, monkeypatch):
        """The other read-back facet: run_pes_loop re-offers every prior artifact as ``adopted``
        each subsequent round. A round with no NEW candidates but an adopted artifact must still
        write a hybrid that carries it (never letting a computed TS revert to an RMG/ILT line)."""
        paths, candidate, arc_label, _ = _real_drive_setup(tmp_path, monkeypatch)
        arc_qm_runner((candidate,), paths, _config(), _NETWORK_ID)
        adopted_artifact = captured_qm_artifact_path(paths.capture, arc_label)

        # A fresh round: no new candidates, but the prior artifact folded back in.
        paths1 = round_paths(str(tmp_path), 1)
        final_dir = os.path.join(paths1.explorer_output, 'pdep', 'final')
        os.makedirs(final_dir)
        shutil.copyfile(_FIXTURE_NETWORK_PATH, os.path.join(final_dir, f'{_NETWORK_ID}.py'))
        converged, queued = arc_qm_runner((), paths1, _config(), _NETWORK_ID,
                                          adopted={'TS1': adopted_artifact})
        # No new convergence (nothing queued), but the hybrid still carries the adopted TS --
        # re-folded inline (QM statmech), never reverted to an RMG/ILT line.
        assert converged == frozenset()
        hybrid_path = hybrid_network_path(paths1, _NETWORK_ID)
        assert os.path.isfile(hybrid_path)
        ts1_block = _hybrid_transition_state_block(hybrid_path, 'TS1')
        assert ts1_block is not None, "the adopted TS1 was not re-folded into the round-1 hybrid"
        assert 'HarmonicOscillator(' in ts1_block
        assert "frequency = (" in ts1_block and "'cm^-1')" in ts1_block
        # Self-contained inline conformer: no external qm/ statmech file is written beside it.
        assert not os.path.isdir(os.path.join(os.path.dirname(hybrid_path), 'qm'))


# The literals ARC's corrections-database parser looks for, by the name ARC gives each one.
_ARC_CORRECTIONS_SECTION_MARKERS = {
    'AEC_SECTION_START': 'atom_energies = {',
    'AEC_SECTION_END': 'pbac = {',
    'PBAC_SECTION_START': 'pbac = {',
    'PBAC_SECTION_END': 'mbac = {',
    'MBAC_SECTION_START': 'mbac = {',
    'MBAC_SECTION_END': 'freq_dict =',
    'FREQ_SECTION_START': 'freq_dict = {',
}
_NO_YEAR_KEY = "LevelOfTheory(method='wb97xd',basis='def2tzvp',software='gaussian')"
_YEAR_KEY = "LevelOfTheory(method='wb97xd2023',basis='def2tzvp',software='gaussian')"


def _use_synthetic_corrections_database(root, monkeypatch, with_no_year_key: bool) -> None:
    """
    Point ARC at a minimal corrections database holding a ``wb97xd2023`` atom-energy key, and a
    no-year ``wb97xd`` key beside it when ``with_no_year_key`` is set.

    The file is written to match the section markers ARC parses. If ARC no longer uses one of
    those markers, the test skips and names it, since no valid synthetic input can be built.

    Args:
        root: The directory to hold ``input/quantum_corrections/data.py``.
        monkeypatch: The pytest ``monkeypatch`` fixture.
        with_no_year_key (bool): Whether to add the no-year key.
    """
    for name, literal in _ARC_CORRECTIONS_SECTION_MARKERS.items():
        if getattr(arc_arkane, name, None) != literal:
            pytest.skip(f'ARC no longer parses the corrections section marker {name} = {literal!r} '
                        f'(found {getattr(arc_arkane, name, None)!r}); cannot build a synthetic '
                        f'corrections database ARC would read.')
    keys = ([_NO_YEAR_KEY] if with_no_year_key else []) + [_YEAR_KEY]
    aec = ''.join(f'    "{key}": {{"H": -0.5, "C": -37.8, "O": -75.0}},\n' for key in keys)
    data_dir = os.path.join(str(root), 'input', 'quantum_corrections')
    os.makedirs(data_dir)
    with open(os.path.join(data_dir, 'data.py'), 'w') as f:
        f.write(f'atom_energies = {{\n{aec}}}\n\npbac = {{\n}}\n\nmbac = {{\n}}\n\n'
                f'freq_dict = {{\n    "{_NO_YEAR_KEY}": 0.988,\n}}\n')
    monkeypatch.setattr(arc_arkane, 'RMG_DB_PATH', str(root))


class TestOneRawLevelUnderTwoSpellings(object):
    """wb97xd and wb97xd2023 are one raw computation with two fitted corrections: one level for
    reuse admission, and the run's own resolved level for what a hybrid network emits.

    Every test here requests the no-year spelling against a capture frozen under the year
    spelling, with a corrections database that resolves the two to different keys, so each fails
    when admission compares spellings literally.
    """

    def test_a_capture_frozen_under_the_year_spelling_is_admitted_for_the_no_year_request(
            self, tmp_path, monkeypatch):
        """A capture frozen as wb97xd2023 is adopted for a wb97xd/def2tzvp request that resolves to the no-year key."""
        _use_synthetic_corrections_database(tmp_path / 'db', monkeypatch, with_no_year_key=True)
        assert _normalized_model_chemistry('wb97xd/def2tzvp') == _NO_YEAR_KEY
        assert _YEAR_KEY not in _normalized_model_chemistries('wb97xd/def2tzvp', 'wb97xd/def2tzvp')
        _write_capture_manifest(tmp_path / 'proj', ts_label='TS1', level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path / 'proj')], 'network1_1', 'wb97xd/def2tzvp',
                                 _FIXTURE_CHANNEL_KEYS, freq_level='wb97xd/def2tzvp')
        assert set(adopted) == {'TS1'}

    def test_an_old_spelling_capture_plus_a_new_well_emits_one_resolved_level_and_a_scale_factor(
            self, tmp_path, monkeypatch):
        """A year-spelling capture adopted for a no-year run yields a hybrid carrying the run's own resolved level and a frequencyScaleFactor."""
        _use_synthetic_corrections_database(tmp_path / 'db', monkeypatch, with_no_year_key=True)
        config = _config()
        _write_capture_manifest(tmp_path / 'prior_project', ts_label='TS1',
                                level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path / 'prior_project')], _NETWORK_ID,
                                 config.qm.sp_level, _FIXTURE_CHANNEL_KEYS,
                                 freq_level=config.qm.freq_level)
        assert set(adopted) == {'TS1'}
        paths, _candidates, recorder, _network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, capture_result=None)
        monkeypatch.setattr('t3.pdep.pes_qm.write_hybrid_network_input_file',
                            real_write_hybrid_network_input_file)
        well_label = parse_pdep_network_file(_FIXTURE_NETWORK_PATH).isomers[0]
        species_dir = os.path.join(paths.arc_project, 'calcs', 'statmech', 'kinetics', 'species')
        os.makedirs(species_dir)
        with open(os.path.join(species_dir, well_label.replace('(', '[').replace(')', ']') + '.py'),
                  'w') as f:
            f.write("energy = Log('output.out')\n")

        arc_qm_runner((), paths, config, _NETWORK_ID, adopted=adopted)

        assert set(recorder.extract_dof_calls[0]['wells']) == {well_label}
        with open(hybrid_network_path(paths, _NETWORK_ID)) as f:
            header = [line for line in f.read().splitlines()
                      if line.startswith(('modelChemistry', 'frequencyScaleFactor'))]
        expected_level = _normalized_model_chemistry(config.qm.sp_level, config.qm.freq_level)
        assert expected_level == _NO_YEAR_KEY
        expected_factor = assign_frequency_scale_factor(Level(repr=config.qm.freq_level))
        assert header == [f'modelChemistry = {expected_level}',
                          f'frequencyScaleFactor = {expected_factor}']

    def test_guard_c4_still_refuses_a_capture_and_an_adopted_artifact_on_different_numbers(
            self, tmp_path, monkeypatch):
        """A year-spelling capture admitted for a no-year run still meets C4: a new no-year capture with different atom energies is refused."""
        _use_synthetic_corrections_database(tmp_path / 'db', monkeypatch, with_no_year_key=True)
        _write_capture_manifest(tmp_path / 'prior_project', ts_label='TS1',
                                level=_CAPTURED_LEVEL)
        adopted = adopt_prior_qm([str(tmp_path / 'prior_project')], _NETWORK_ID,
                                 'wb97xd/def2tzvp', _FIXTURE_CHANNEL_KEYS,
                                 freq_level='wb97xd/def2tzvp')
        assert set(adopted) == {'TS1'}
        adopted_settings = _adopted_energy_settings(adopted)
        assert adopted_settings['model_chemistry'] == _YEAR_KEY
        capture_dir = os.path.join(str(tmp_path), 'capture')
        os.makedirs(os.path.join(capture_dir, 'networks'))
        shutil.copyfile(_FIXTURE_NETWORK_PATH,
                        os.path.join(capture_dir, 'networks', f'{_NETWORK_ID}.py'))
        captured = _usable_capture_result(None, capture_dir, network_path='')
        captured_settings = dict(adopted_settings, model_chemistry=_NO_YEAR_KEY,
                                 atom_energies=dict(adopted_settings['atom_energies'], C=-37.84))
        captured = CaptureResult(capture_dir=captured.capture_dir,
                                 manifest_path=captured.manifest_path, records=captured.records,
                                 energy_settings=captured_settings, networks=captured.networks)
        paths, candidates, recorder, _network_path = _arc_qm_runner_fixture(
            tmp_path, monkeypatch, captured)
        with pytest.raises(ValueError, match='energy reference') as raised:
            arc_qm_runner(candidates, paths, _config(), _NETWORK_ID, adopted=adopted)
        print(f'C4 raised: {raised.value}')
        assert recorder.write_hybrid_calls == []


# Assignments whose string constants may spell a year: the frozen ARC output, the yeared requests
# naming it, and the synthetic corrections-database keys.
_YEAR_SPELLING_ALLOWED_ASSIGNMENTS = frozenset({
    '_ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL', '_CAPTURED_LEVEL', '_CAPTURED_COMPOSITE_SP_LEVEL',
    '_CAPTURED_B3LYP_LEVEL', '_NO_YEAR_KEY', '_YEAR_KEY',
})
_LEVEL_EXPECTATION_TEST_MODULES = (
    __file__, os.path.join(os.path.dirname(__file__), 'test_pes_loop_integration.py'))
# ARC model-chemistry text whose method carries a year, and a T3 level spelled with a year.
_YEARED_METHOD_TEXT = re.compile(r"method='[^']*\d{4}'")
_YEARED_LEVEL_SPELLING = re.compile(r"\b[a-z][a-z0-9()\-]*(?:19|20)\d{2}/")


def _years_named_by_level_key(key) -> set:
    """The four-digit years the single-point and frequency methods of a table key carry."""
    levels = key if isinstance(key, tuple) else (key,)
    return {match.group(1) for level in levels
            for match in [re.search(r'(\d{4})$', level.split('/')[0].replace('-', ''))] if match}


def _stray_year_spellings(path: str) -> tuple[list, set]:
    """
    Find string constants in a test module that spell a level with a year outside the allowed
    assignments.

    Args:
        path (str): The test module to scan.

    Returns:
        tuple[list, set]: ``(line, text)`` for every stray constant, and the allowed assignment
        names found in the module.
    """
    with open(path) as f:
        tree = ast.parse(f.read())
    allowed_ids, found = set(), set()
    for node in tree.body:
        targets = node.targets if isinstance(node, ast.Assign) else []
        names = {target.id for target in targets if isinstance(target, ast.Name)}
        if names & _YEAR_SPELLING_ALLOWED_ASSIGNMENTS:
            found |= names & _YEAR_SPELLING_ALLOWED_ASSIGNMENTS
            allowed_ids |= {id(child) for child in ast.walk(node)}
    stray = [(node.lineno, node.value) for node in ast.walk(tree)
             if isinstance(node, ast.Constant) and isinstance(node.value, str)
             and id(node) not in allowed_ids
             and (_YEARED_METHOD_TEXT.search(node.value) or _YEARED_LEVEL_SPELLING.search(node.value))]
    return stray, found


class TestLevelExpectationsNameTheirYear(object):
    """A frozen yeared ARC literal is only ever requested by a level that names its year."""

    def test_every_frozen_literal_is_keyed_by_a_level_naming_its_year(self):
        """Each table key names every year its frozen literal's methods carry."""
        for key, literal in _ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL.items():
            literal_years = set(re.findall(r"method='[^']*?(\d{4})'", literal))
            assert literal_years <= _years_named_by_level_key(key), \
                f'{key!r} requests {literal!r} without naming its year(s) {sorted(literal_years)}'

    def test_no_yeared_level_expectation_is_hard_coded_outside_the_frozen_table(self):
        """No string constant in these test modules spells a yeared level outside the allowed assignments."""
        found_anywhere = set()
        for path in _LEVEL_EXPECTATION_TEST_MODULES:
            stray, found = _stray_year_spellings(path)
            found_anywhere |= found
            assert stray == [], f'{path} hard-codes a yeared level expectation: {stray}'
        assert '_ARC_MODEL_CHEMISTRY_TEXT_BY_LEVEL' in found_anywhere
