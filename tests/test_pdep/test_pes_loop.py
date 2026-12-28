"""Tests for t3.pdep.pes_loop."""

import dataclasses
import logging
import os
import re
import shutil

import pytest
import yaml

from arc.molecule.molecule import Molecule

from t3.common import TEST_DATA_BASE_PATH
from t3.pdep.capture import captured_qm_artifact_path
from t3.pdep.explorer.result import (EXPLORATION_STATUS_FAILED, EXPLORATION_STATUS_SUCCEEDED,
                                     PDepExplorationResult)
from t3.pdep.join import arc_ts_label
from t3.pdep.parser import PDepNetwork, PDepPathReaction
from t3.pdep.pes_loop import (PES_LOOP_CONVERGED, PES_LOOP_DIAGRAM_ONLY, PES_LOOP_FAILED,
                              PES_LOOP_INCOMPLETE, PES_LOOP_MAX_ROUNDS, PES_LOOP_NO_CANDIDATES,
                              PES_LOOP_STALLED, PES_LOOP_UNMEASURABLE,
                              _build_explorer_config,
                              hybrid_network_path, run_pes_loop)
from t3.pdep.pes_rounds import round_paths
from t3.pdep.pes_sa import run_round_me_sensitivity
from t3.schema import PESLoopConfig


@pytest.fixture(autouse=True)
def stub_me_sensitivity(monkeypatch):
    """Stand in for the round's Arkane ME sensitivity analysis (t3.pdep.pes_sa), which this
    module's loop-sequencing tests cannot run (Arkane stays out of scope here, exactly as the
    explorer does). Returns finite evidence for every TS label the stub networks below can
    declare, with strictly decreasing |coefficient| in file order so the default scope='sensitive'
    ranking preserves the file order these tests were written against. Tests about the SA step
    itself re-monkeypatch over this."""
    def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
        return {f'TS{i}': (0.05 - 0.001 * i, (0.05 - 0.001 * i) * 8368.0) for i in range(10)}

    monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)


@pytest.fixture
def config():
    """A minimal config pointing at a network fixture.

    ``bath_gas`` is required by ``PDepExplorerConfig`` (a config without one is a guaranteed
    ``__post_init__`` failure -- see t3/pdep/explorer/config.py, issue #183), so it must be
    non-empty here. Every test below stubs ``explore_pdep_network`` itself, but ``run_pes_loop``
    still builds a real ``PDepExplorerConfig`` from this fixture before handing it to the stub, so
    that construction IS reached and validated -- only the actual exploration is faked out.
    """
    return PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                              'bath_gas': {'He': 1.0}},
                         termination={'max_rounds': 3})


def _alkane_adjlist(n_carbons: int) -> str:
    """A real RMG adjacency list for the linear alkane with ``n_carbons`` carbons, rendered by
    ARC's own Molecule so the stub networks below carry genuinely parseable, mutually distinct
    structures."""
    return Molecule().from_smiles('C' * n_carbons).to_adjacency_list()


def _stub_explorer(monkeypatch, tmp_path, families, fail=False, fail_from=None, isomers=(),
                   without=None):
    """
    Patch ``explore_pdep_network``, ``parse_pdep_network_file``, and ``draw_pes_diagram`` at the
    names bound in ``t3.pdep.pes_loop``, so ``run_pes_loop`` can be tested without Arkane.

    Unlike a stub that discards its arguments, this one is faithful on two points that matter for
    catching a real "loop that never actually loops" bug:

    - The exploration stub records the ``network_path`` it was called with (in ``calls``, in call
      order), so a test can pin that round 1 explores round 0's hybrid output rather than
      re-exploring round 0's original input.
    - Each call returns a DISTINCT, real (on-disk, in a scratch temp dir) output path named
      ``explored_round{N}.py``, and the parse stub derives ``network_id`` from that path's stem
      exactly as the real ``parse_pdep_network_file`` does (``Path(path).stem`` --
      ``t3/pdep/parser.py:729``). The file must actually exist because ``run_pes_loop`` checks for
      it at the top of every round after the first (Important 4). This means a loop that ever passes
      the wrong network id to ``qm_runner`` or draws from the wrong path is directly observable,
      not masked by every round looking identical.

    Args:
        monkeypatch: pytest's monkeypatch fixture.
        tmp_path: pytest's per-test scratch directory fixture, used instead of tempfile.mkdtemp
            so this helper leaves nothing behind for pytest to clean up itself.
        families (list): One path reaction is fabricated per entry, carrying that family in its
            kinetics comment (recognized by ``t3.pdep.barrierless.classify_barrierless``).
        fail (bool): If True, every call to the stubbed explorer reports a failed exploration
            instead of a succeeded one.
        isomers (tuple): The species labels the network declares as wells.
        without (dict): Network id -> the TS labels whose path reaction that network lacks.

    Returns:
        tuple: ``(calls, drawn)`` -- the ``network_path`` each ``explore_pdep_network`` call
        received, and the ``network_path`` each ``draw_pes_diagram`` call received, both in call
        order.
    """
    path_reactions = tuple(
        PDepPathReaction(label=f'reaction{i}', reactants=(f'A{i}',), products=(f'B{i}',),
                         transition_state=f'TS{i}', kinetics_type='Arrhenius',
                         kinetics_comment=f'family: {family}')
        for i, family in enumerate(families))
    # Every channel gets its own pair of REAL, distinct molecules (linear alkanes of increasing
    # length): the loop carries QM across rounds by STRUCTURAL channel identity
    # (t3.pdep.pes_rounds.channel_keys_by_ts_label), so a stub whose species had no parseable
    # structures -- or whose every reaction connected the same pair -- would silently disable the
    # cross-round memory these tests exist to exercise.
    species_structures = {}
    for i in range(len(families)):
        species_structures[f'A{i}'] = _alkane_adjlist(2 * i + 1)
        species_structures[f'B{i}'] = _alkane_adjlist(2 * i + 2)
    base_network = PDepNetwork(network_id='network1_1', path='/abs/network1_1.py', label=None,
                               species_labels=tuple(species_structures),
                               transition_state_labels=tuple(f'TS{i}' for i in
                                                              range(len(families))),
                               path_reactions=path_reactions, isomers=isomers, reactant_channels=(),
                               product_channels=(), species_structures=species_structures)

    calls = []
    drawn = []
    explore_dir = os.path.join(str(tmp_path), 'explored')
    os.makedirs(explore_dir, exist_ok=True)

    def _fake_explore(*, network_path, config, logger=None):
        calls.append(network_path)
        # ``fail_from`` fails a LATER round rather than round 0, so a failure with good prior
        # rounds behind it can be exercised at all.
        if fail or (fail_from is not None and len(calls) - 1 >= fail_from):
            return PDepExplorationResult(network_id=base_network.network_id,
                                         status=EXPLORATION_STATUS_FAILED,
                                         reasons=('the explorer adapter crashed',))
        # A real explore_pdep_network writes a real file to disk; the file-existence guard at the
        # top of every round after the first (t3.pdep.pes_loop.run_pes_loop) depends on that, so
        # this stub must too -- a bare fabricated path string is not enough once a round is
        # allowed to re-explore its own prior output (Important 4) rather than always advancing to
        # a hybrid file a separate helper (_touch_hybrid_file) creates.
        output_path = os.path.join(explore_dir, f'explored_round{len(calls) - 1}.py')
        open(output_path, 'w').close()
        return PDepExplorationResult(network_id=base_network.network_id,
                                     status=EXPLORATION_STATUS_SUCCEEDED,
                                     network_paths=(output_path,))

    def _fake_parse(path, require_reactions=True):
        network_id = os.path.splitext(os.path.basename(path))[0]
        lacking = (without or {}).get(network_id, ())
        return dataclasses.replace(
            base_network, network_id=network_id, path=path,
            path_reactions=tuple(r for r in path_reactions if r.transition_state not in lacking))

    def _fake_draw(network_path, output_path):
        drawn.append(network_path)
        open(output_path, 'w').close()

    monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
    monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file', _fake_parse)
    monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', _fake_draw)

    return calls, drawn


def _touch_hybrid_file(paths, network_id):
    """
    Create the round's hybrid network file, standing in for what a real ``qm_runner`` (Task 6)
    must write there. ``run_pes_loop`` checks for exactly this file at the top of every round after
    the first, so any test whose loop is meant to continue past round 0 must call this from its
    ``qm_runner`` stub.
    """
    path = hybrid_network_path(paths, network_id)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').close()
    return path


class TestRunPESLoop(object):

    def test_no_candidates_terminates_immediately(self, tmp_path, monkeypatch, config):
        """A network whose every channel is barrierless has nothing to compute: one explore, one
        diagram, done -- not three empty rounds."""
        _stub_explorer(monkeypatch, tmp_path, families=['R_Recombination', 'R_Recombination'])
        result = run_pes_loop(config, project_directory=str(tmp_path))
        assert result.status == PES_LOOP_NO_CANDIDATES
        assert len(result.rounds) == 1
        assert result.rounds[0].queued_ts_labels == ()
        assert len(result.rounds[0].skipped) == 2

    def test_max_rounds_is_honoured(self, tmp_path, monkeypatch, config):
        """A runner that never converges anything must not loop forever."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 3, 'stop_when_no_new_ts': False})
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_MAX_ROUNDS
        assert len(result.rounds) == 3

    def test_a_round_that_stalls_stops_early(self, tmp_path, monkeypatch, config):
        """With the default stop_when_no_new_ts=True, a runner that converges nothing must stop
        after round 1 rather than spend the rest of the round budget -- this is what distinguishes
        'stalled' from 'max_rounds' (ruling C3)."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=lambda candidates, paths, cfg, network_id, adopted=None:
                              (frozenset(), frozenset(c.ts_label for c in candidates)))
        assert result.status == PES_LOOP_STALLED
        assert len(result.rounds) == 1

    def test_converges_when_every_candidate_is_computed(self, tmp_path, monkeypatch, config):
        """Once QM exists for every barriered channel, the loop stops on its own."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_CONVERGED
        assert len(result.rounds) == 2

    def test_a_diagram_is_drawn_every_round(self, tmp_path, monkeypatch, config):
        """The whole point: a picture per round, each from that round's own FRESHLY EXPLORED
        network -- not the pre-explore input, and not another round's output. Drawing from the
        input instead of the explored network is exactly the bug this feature exists to remove
        (byte-identical diagrams across runs even when a saddle point converged)."""
        calls, drawn = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(result.rounds) == 2
        for record in result.rounds:
            assert record.diagram_path is not None
            assert os.path.basename(record.diagram_path) == 'pes_diagram.png'
        assert [os.path.basename(path) for path in drawn] == \
            ['explored_round0.py', 'explored_round1.py']
        assert drawn != calls

    def test_barrierless_channels_are_never_queued(self, tmp_path, monkeypatch, config):
        """The F21 gate, asserted end to end rather than only at the unit level."""
        queued = []
        _stub_explorer(monkeypatch, tmp_path, families=['R_Recombination', '1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.family for c in candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert 'R_Recombination' not in queued
        assert '1,2_Insertion_CO' in queued

    def test_no_qm_runner_explores_and_draws_only(self, tmp_path, monkeypatch, config):
        """The honest behaviour without a configured runner: one round, a diagram, no crash -- and
        a status distinct from an operational stall, per the ruling on concern 4."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        result = run_pes_loop(config, project_directory=str(tmp_path))
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        assert len(result.rounds) == 1
        assert result.rounds[0].diagram_path is not None

    def test_diagram_only_branch_reports_every_offered_candidate_as_queued(self, tmp_path,
                                                                           monkeypatch, config):
        """N3 (round 3): qm_runner=None never runs a runner at all, so nothing CAN be dropped --
        the diagram-only branch's queued_ts_labels must report every candidate that was offered.
        Mutation M6 (reverting this branch to queued_ts_labels=()) must fail this test."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        result = run_pes_loop(config, project_directory=str(tmp_path))
        assert result.rounds[0].queued_ts_labels == ('TS0', 'TS1')

    def test_queued_ts_labels_reflects_what_the_runner_actually_queued_not_what_was_offered(
            self, tmp_path, monkeypatch, config):
        """N3 (round 3): every qm_runner double elsewhere in this file returns the offered set
        verbatim as its queued half, which cannot distinguish RoundRecord.queued_ts_labels from
        the offered set the loop built before the runner ran. This runner drops one offered
        candidate from what it reports as queued (as build_arc_input legitimately can, for a
        candidate missing structure) -- proving the loop records the runner's OWN report, not what
        it offered. Mutation M5 (queued_ts_labels = tuple(offered_ts_labels) at pes_loop.py:348)
        must fail this test."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            offered = tuple(c.ts_label for c in candidates)
            assert offered == ('TS0', 'TS1')
            _touch_hybrid_file(paths, network_id)
            # Converge nothing, and report only TS0 as queued -- TS1 is dropped, as build_arc_input
            # legitimately drops a candidate missing structure.
            return frozenset(), frozenset({'TS0'})

        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=_runner)
        assert result.rounds[0].queued_ts_labels == ('TS0',)
        assert 'TS1' not in result.rounds[0].queued_ts_labels

    def test_a_failed_explore_stops_the_loop_and_says_why(self, tmp_path, monkeypatch, config):
        """A round that cannot explore must not be papered over as convergence."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'], fail=True)
        result = run_pes_loop(config, project_directory=str(tmp_path))
        assert result.status == 'failed'
        assert result.reason

    def test_round_1_explores_the_hybrid_path_not_the_original_network(self, tmp_path, monkeypatch,
                                                                        config):
        """Round 1 must explore the QM-informed hybrid network qm_runner wrote, not re-explore
        round 0's original input -- otherwise this is N re-explorations of one file, never a loop
        (Critical 1)."""
        calls, _ = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert calls[0] == '/abs/network1_1.py'
        expected_round1_path = hybrid_network_path(
            round_paths(str(tmp_path), 0, network_id='network1_1'),
                                                    'explored_round0')
        assert calls[1] == expected_round1_path
        assert calls[1] != calls[0]

    def test_qm_runner_receives_the_explored_networks_id(self, tmp_path, monkeypatch, config):
        """qm_runner must be handed the id of the network THIS round explored, not the loop's
        static input path's id -- ruling C4 exists precisely so a wrong id cannot misnamespace ARC
        jobs (Critical 1)."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        received = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            received.append(network_id)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert received[0] == 'explored_round0'
        assert received[0] != 'network1_1'

    def test_adopted_ts_labels_seed_removes_that_ts_from_round_0_candidates(self, tmp_path,
                                                                             monkeypatch, config):
        """C1: TS labels adopted from an earlier T3 project must be treated as already computed
        before round 0 ever runs, not just before some later round -- there was previously zero
        coverage of this ruling at all. The artifact comes with the label: without one there is
        nothing to fold into any hybrid, so the claim cannot be honoured (see below)."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        artifact_path = str(tmp_path / 'prior' / 'capture' / 'qm' / 'TS0.py')
        os.makedirs(os.path.dirname(artifact_path))
        open(artifact_path, 'w').close()
        queued, adopted_per_round = [], []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            adopted_per_round.append(dict(adopted))
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner,
                    adopted_ts_labels={'TS0': artifact_path})
        assert 'TS0' not in queued
        assert 'TS1' in queued
        # The artifact actually reaches the runner, so the hybrid can carry it. A label marked
        # computed with nothing behind it is the defect this asserts against.
        assert adopted_per_round[0] == {'TS0': artifact_path}

    def test_a_bare_adopted_label_with_no_artifact_is_not_claimed_as_computed(self, tmp_path,
                                                                             monkeypatch, config,
                                                                             caplog):
        """Fail closed: a label with no artifact cannot be folded into any hybrid, so the channel
        would keep its RMG/ILT rate line and the final diagram would show an ESTIMATED barrier
        while the run reported quantum chemistry for it. It must be queued normally instead."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        queued, adopted_per_round = [], []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            adopted_per_round.append(dict(adopted))
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner,
                         adopted_ts_labels=frozenset({'TS0'}))
        assert 'TS0' in queued, 'a channel with no artifact must be computed, not claimed'
        assert adopted_per_round[0] == {}
        assert 'no artifact path' in caplog.text

    def test_a_lone_artifactless_adopted_label_does_not_short_circuit_the_round(self, tmp_path,
                                                                               monkeypatch):
        """The sharp edge of the same defect: when the artifactless label is the ONLY candidate,
        marking it computed made round 0 return 'no_candidates' before qm_runner was ever called,
        leaving the final network and diagram on the RMG estimate while reporting the channel as
        having QM."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 1, 'stop_when_no_new_ts': False})
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        runner_calls = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            runner_calls.append(tuple(c.ts_label for c in candidates))
            _touch_hybrid_file(paths, network_id)
            return (frozenset(c.ts_label for c in candidates),
                    frozenset(c.ts_label for c in candidates))

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner,
                              adopted_ts_labels=frozenset({'TS0'}))
        assert result.status != PES_LOOP_NO_CANDIDATES
        assert runner_calls == [('TS0',)]

    def test_an_adopted_label_whose_artifact_is_missing_is_not_claimed_either(self, tmp_path,
                                                                             monkeypatch, config,
                                                                             caplog):
        """A path that does not exist is the same claim as no path at all."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        queued = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner,
                         adopted_ts_labels={'TS0': str(tmp_path / 'gone' / 'TS0.py')})
        assert 'TS0' in queued
        assert 'does not exist' in caplog.text

    def test_reuse_config_calls_adopt_prior_qm_and_seeds_round_0(self, tmp_path, monkeypatch,
                                                                  config):
        """Ruling 1: ``config.reuse.from_t3_projects`` being non-empty must actually call
        ``adopt_prior_qm`` and remove what it returns from round 0's candidates -- a config knob
        that has no reachable call site is exactly the "ships dead" failure this test exists to
        catch."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        adopt_calls = []

        def _fake_adopt(from_t3_projects, network_id, level_of_theory,
                        path_reaction_labels_by_ts_label, freq_level=None):
            adopt_calls.append((tuple(from_t3_projects), network_id, level_of_theory,
                                path_reaction_labels_by_ts_label, freq_level))
            return {'TS0': '/fake/prior/TS0.py'}

        monkeypatch.setattr('t3.pdep.pes_loop.adopt_prior_qm', _fake_adopt)
        # Distinct sp_level from the default opt_level (mutation (e)): a fix that accidentally
        # compared against opt_level rather than sp_level must fail this test.
        reuse_config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                          'bath_gas': {'He': 1.0}},
                                     qm={'sp_level': 'ccsd(t)-f12/cc-pvtz-f12'},
                                     termination={'max_rounds': 3},
                                     reuse={'from_t3_projects': ['/prior/project']})
        queued = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(reuse_config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(adopt_calls) == 1
        call_projects, call_network_id, call_level, call_labels, call_freq = adopt_calls[0]
        assert call_projects == ('/prior/project',)
        assert call_network_id == 'network1_1'
        assert call_level == reuse_config.qm.sp_level == 'ccsd(t)-f12/cc-pvtz-f12'
        # The 4th argument is the seed network's ADOPTION channel-key map: the structural channel
        # key (canonical species structures, direction-insensitive) QUALIFIED BY THE RMG FAMILY,
        # never a positional-label map -- reaction and TS labels are both positional in
        # Arkane-written files and cannot identify a channel, and the endpoints alone cannot
        # identify a PATHWAY across two unrelated files.
        assert call_labels == {'TS0': ((('CC|m1',), ('C|m1',)), '1,2_Insertion_CO'),
                               'TS1': ((('CCCC|m1',), ('CCC|m1',)), '1,2_Insertion_CO')}
        # The frequency level must reach adoption too: ARC settles its model_chemistry string
        # from the FREQUENCY level's scale factor, so without it every prior capture made under a
        # composite sp/freq pair is refused on a mismatch that does not exist.
        assert call_freq == reuse_config.qm.freq_level
        assert 'TS0' not in queued
        assert 'TS1' in queued

    def test_empty_reuse_config_does_not_call_adopt_prior_qm(self, tmp_path, monkeypatch, config):
        """The default (empty) ``reuse.from_t3_projects`` must not pay for a filesystem walk that
        can never find anything to adopt."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        adopt_calls = []
        monkeypatch.setattr('t3.pdep.pes_loop.adopt_prior_qm',
                            lambda *a, **kw: adopt_calls.append((a, kw)) or {})

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert adopt_calls == []

    def test_a_missing_hybrid_file_fails_loudly_instead_of_a_bare_traceback(self, tmp_path,
                                                                             monkeypatch, config):
        """qm_runner's contract is to write the round's hybrid network file; if it doesn't, that
        must surface as a PES_LOOP_FAILED round with a stated reason, not a FileNotFoundError
        escaping from round N after round N-1 already spent real ARC time (Important 3)."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            # Deliberately does NOT write the hybrid file, breaking its contract.
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_FAILED
        assert len(result.rounds) == 2
        assert result.rounds[-1].status == PES_LOOP_FAILED
        assert 'hybrid' in result.reason.lower()
        # The failed round produced nothing, but round 0's explored network and drawn diagram are
        # real and remain this run's best result: a failure must not throw them away.
        assert result.final_network_path == result.rounds[0].network_path
        assert result.final_diagram_path == result.rounds[0].diagram_path
        assert result.final_diagram_path is not None

    def test_a_failed_explore_at_round_1_keeps_round_0s_network_and_diagram(self, tmp_path,
                                                                            monkeypatch, config):
        """The exploration-failed branch must be as careful with prior rounds' artifacts as the
        missing-hybrid branch above. Reporting ``None`` for both would make ``PES.py`` log
        'Final network: None' for a run that in fact explored and drew a perfectly good round 0."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'], fail_from=1)

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_FAILED
        assert len(result.rounds) == 2
        assert result.rounds[1].status == PES_LOOP_FAILED
        assert result.final_network_path == result.rounds[0].network_path
        assert result.final_network_path is not None
        assert result.final_diagram_path == result.rounds[0].diagram_path
        assert result.final_diagram_path is not None

    def test_a_round_that_converges_nothing_does_not_advance_to_a_hybrid_file_never_written(
            self, tmp_path, monkeypatch, config):
        """A round whose qm_runner converges nothing correctly writes no hybrid file (its
        empty-convergence contract -- see t3.pdep.pes_qm.arc_qm_runner). The loop must re-explore
        that round's own explored network next round rather than advance current_network_path to
        a hybrid file that was never written -- otherwise the next round's file-existence guard
        blames qm_runner for breaking a contract it never had, turning an honest stall into a
        bogus PES_LOOP_FAILED (Important 4)."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 2, 'stop_when_no_new_ts': False})

        path_reactions = (PDepPathReaction(label='reaction0', reactants=('A',), products=('B',),
                                           transition_state='TS0', kinetics_type='Arrhenius',
                                           kinetics_comment='family: 1,2_Insertion_CO'),)
        base_network = PDepNetwork(network_id='network1_1', path='/abs/network1_1.py', label=None,
                                   species_labels=('A', 'B'), transition_state_labels=('TS0',),
                                   path_reactions=path_reactions, isomers=(), reactant_channels=(),
                                   product_channels=(),
                                   species_structures={'A': _alkane_adjlist(1),
                                                       'B': _alkane_adjlist(2)})

        calls = []
        explored_paths = []

        def _fake_explore(*, network_path, config, logger=None):
            calls.append(network_path)
            output_path = os.path.join(str(tmp_path), f'explored_round{len(calls) - 1}.py')
            open(output_path, 'w').close()
            explored_paths.append(output_path)
            return PDepExplorationResult(network_id=base_network.network_id,
                                         status=EXPLORATION_STATUS_SUCCEEDED,
                                         network_paths=(output_path,))

        def _fake_parse(path, require_reactions=True):
            network_id = os.path.splitext(os.path.basename(path))[0]
            return dataclasses.replace(base_network, network_id=network_id, path=path)

        def _fake_draw(network_path, output_path):
            open(output_path, 'w').close()

        monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
        monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file', _fake_parse)
        monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', _fake_draw)

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            # Deliberately does NOT write the hybrid file -- this is the correct, contractual
            # behaviour when nothing converged, not a bug being simulated.
            return frozenset(), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_MAX_ROUNDS
        assert len(result.rounds) == 2
        assert all(round_record.status != PES_LOOP_FAILED for round_record in result.rounds)
        # Round 1 must re-explore round 0's own explored output, not a hybrid file round 0's
        # qm_runner never wrote.
        assert calls[1] == explored_paths[0]
        never_written_hybrid = hybrid_network_path(
            round_paths(str(tmp_path), 0, network_id='network1_1'),
                                                    'explored_round0')
        assert calls[1] != never_written_hybrid
        assert not os.path.isfile(never_written_hybrid)

    def test_round_0_full_adoption_does_not_early_return_no_candidates(self, tmp_path, monkeypatch,
                                                                        config):
        """C2 (fix round 2): when EVERY round-0 candidate was satisfied by reuse,
        split.candidates is empty -- but that must not be read as "nothing to do" and short-circuit
        to PES_LOOP_NO_CANDIDATES carrying the raw, all-ILT explored network. The headline reuse
        scenario (reuse everything -> get nothing back) was silently reported as a benign status
        before this fix; qm_runner must still be called (with an empty candidates tuple) so it can
        fold the adopted artifact into a hybrid network."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _fake_adopt(from_t3_projects, network_id, level_of_theory,
                        path_reaction_labels_by_ts_label, freq_level=None):
            return {'TS0': '/fake/prior/TS0.py'}

        monkeypatch.setattr('t3.pdep.pes_loop.adopt_prior_qm', _fake_adopt)
        reuse_config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                          'bath_gas': {'He': 1.0}},
                                     termination={'max_rounds': 3},
                                     reuse={'from_t3_projects': ['/prior/project']})
        runner_calls = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            runner_calls.append((tuple(candidates), adopted))
            _touch_hybrid_file(paths, network_id)
            return frozenset(), frozenset()

        result = run_pes_loop(reuse_config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(runner_calls) == 1
        called_candidates, called_adopted = runner_calls[0]
        assert called_candidates == ()
        assert called_adopted == {'TS0': '/fake/prior/TS0.py'}
        assert result.status != PES_LOOP_NO_CANDIDATES

    def test_round_0_full_adoption_advances_to_the_hybrid_file_it_wrote(self, tmp_path, monkeypatch,
                                                                        config):
        """Important (fix round 2): a round-0-only-adoption round's hybrid file, once written, must
        actually be what the NEXT round explores -- qm_runner's returned newly_computed excludes
        adopted labels by contract, so advancing current_network_path on newly_computed alone would
        ignore the hybrid this round demonstrably wrote."""
        calls, _drawn = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _fake_adopt(from_t3_projects, network_id, level_of_theory,
                        path_reaction_labels_by_ts_label, freq_level=None):
            return {'TS0': '/fake/prior/TS0.py'}

        monkeypatch.setattr('t3.pdep.pes_loop.adopt_prior_qm', _fake_adopt)
        reuse_config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                          'bath_gas': {'He': 1.0}},
                                     termination={'max_rounds': 2, 'stop_when_no_new_ts': False},
                                     reuse={'from_t3_projects': ['/prior/project']})
        written_hybrid_paths = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            written_hybrid_paths.append(_touch_hybrid_file(paths, network_id))
            return frozenset(), frozenset()

        result = run_pes_loop(reuse_config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(written_hybrid_paths) == 1
        # TS0 was folded into computed_ts_labels by adoption before round 0 even ran, so round 1
        # (having nothing left to queue) correctly converges rather than exhausting max_rounds --
        # that convergence, not a particular status, is the honest outcome here. What this test
        # pins is that round 1 reached that conclusion by exploring the hybrid round 0 actually
        # wrote, not the raw pre-adoption network (the fix-round-2 regression).
        assert result.status == PES_LOOP_CONVERGED
        assert len(result.rounds) == 2
        assert result.rounds[0].status != PES_LOOP_FAILED
        assert calls[1] == written_hybrid_paths[0]


class TestRoundMeSensitivityWiring(object):
    """Defect 1: the loop's own ME SA is the source of the real sensitivity evidence every queued
    transition state must carry. These tests re-monkeypatch over this module's autouse SA stub."""

    def test_candidates_reach_the_runner_stamped_with_the_sas_own_evidence(self, tmp_path,
                                                                           monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        sa_calls = []

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            sa_calls.append({'network_path': network_path, 'sa_dir': sa_dir, 'method': method,
                             'timeout': timeout})
            return {'TS0': (-3.0e-5, 0.25)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        received = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            received.extend(candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(sa_calls) == 1
        # The SA runs on THIS round's freshly explored network, into this round's own SA dir,
        # with the configured ME method and the explorer's own timeout budget.
        assert os.path.basename(sa_calls[0]['network_path']) == 'explored_round0.py'
        assert sa_calls[0]['sa_dir'] == round_paths(str(tmp_path), 0,
                                                    network_id='network1_1').sa
        assert sa_calls[0]['method'] == config.pes.method
        assert sa_calls[0]['timeout'] == config.pes.timeout
        assert received[0].coefficient == -3.0e-5
        assert received[0].delta_ln_k == 0.25

    def test_the_explorer_config_carries_the_configured_timeout(self, tmp_path):
        """The other half of the same budget: explorer runtime is unbounded, so without this a
        single pathological network parks the loop forever. Asserted against a value that is
        neither the schema default nor the explorer's own, so a dropped ``timeout=`` cannot pass
        by coincidence."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}, 'timeout': 137.0})
        explorer_config = _build_explorer_config(config, str(tmp_path),
                                                 round_paths(str(tmp_path), 0))
        assert explorer_config.timeout == 137.0

    def test_a_failed_sa_fails_the_round_rather_than_inventing_evidence(self, tmp_path,
                                                                        monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            raise ValueError('the master-equation sensitivity analysis failed')

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        runner_calls = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            runner_calls.append(candidates)
            return frozenset(), frozenset()

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_FAILED
        assert 'sensitivity' in result.reason
        assert runner_calls == []

    def test_a_candidate_without_evidence_is_skipped_not_queued(self, tmp_path, monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS1': (-3.0e-5, 0.25)}  # nothing for TS0

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        queued = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert 'TS0' not in queued
        assert 'TS1' in queued
        skipped_labels = {s.label: s.reason for record in result.rounds for s in record.skipped}
        assert 'reaction0' in skipped_labels
        assert 'no finite sensitivity evidence' in skipped_labels['reaction0']

    def test_no_candidate_with_evidence_fails_the_round(self, tmp_path, monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity',
                            lambda **kwargs: dict())
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=lambda candidates, paths, cfg, network_id, adopted=None:
                              (frozenset(), frozenset()))
        assert result.status == PES_LOOP_FAILED
        assert 'no finite sensitivity evidence' in result.reason

    def test_scope_sensitive_ranks_by_the_sas_own_evidence_not_file_order(self, tmp_path,
                                                                          monkeypatch):
        """Before this fix, scope='sensitive' degraded to file order with a warning because the
        standalone loop had no SA to rank by. It has one now: with four candidates and a budget
        of two, the runner must receive the two largest-|coefficient| ones, ordered by descending
        |coefficient| -- a full ranking, not a two-candidate argmax, and nothing like file order
        (which would have offered TS0 then TS1)."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               qm={'scope': 'sensitive', 'max_transition_states_per_round': 2},
                               termination={'max_rounds': 1, 'stop_when_no_new_ts': False})
        _stub_explorer(monkeypatch, tmp_path,
                       families=['1,2_Insertion_CO'] * 4)

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            # Signs deliberately mixed: the ranking is by |coefficient|, not by signed value.
            return {'TS0': (1.0e-6, 0.008), 'TS1': (-9.0e-5, 0.75),
                    'TS2': (5.0e-5, 0.42), 'TS3': (-2.0e-6, 0.017)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        offered = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            offered.append(tuple(c.ts_label for c in candidates))
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert offered == [('TS1', 'TS2')]

    def test_diagram_only_runs_no_sa_at_all(self, tmp_path, monkeypatch, config):
        """qm_runner=None spends no QM and captures nothing, so there is no evidence to justify
        and no Arkane SA to pay for."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        sa_calls = []

        def _fake_sa(**kwargs):
            sa_calls.append(kwargs)
            return {}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        result = run_pes_loop(config, project_directory=str(tmp_path))
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        assert sa_calls == []


class TestCumulativeAdoptedPlumbing(object):
    """Defect 3's LOOP-SIDE plumbing, pinned against runner doubles: what run_pes_loop passes as
    `adopted` each round, and that a runner cannot corrupt the loop's own record. Whether the
    artifacts actually survive into a later round's hybrid is deliberately NOT claimed here --
    that end-to-end fact is pinned against the real capture and hybrid writer in
    test_pes_loop_integration.py."""

    def test_every_round_receives_the_cumulative_artifacts_as_adopted(self, tmp_path, monkeypatch):
        """Three TSs: TS0 adopted from a prior project, TS1 converges in round 0, TS2 in round 1.
        Round 0's runner must see the prior-project artifact; round 1's runner must ALSO see round
        0's converged TS1, pointing at round 0's own capture (the originating capture, whose
        verified manifest still exists), alongside the prior-project TS0."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 3},
                               reuse={'from_t3_projects': ['/prior/project']})
        _stub_explorer(monkeypatch, tmp_path,
                       families=['1,2_Insertion_CO', '1,2_Insertion_CO', '1,2_Insertion_CO'])
        monkeypatch.setattr('t3.pdep.pes_loop.adopt_prior_qm',
                            lambda *args, **kwargs: {'TS0': '/prior/capture/qm/TS0.py'})
        adopted_per_round = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            adopted_per_round.append(dict(adopted))
            _touch_hybrid_file(paths, network_id)
            converged = frozenset({candidates[0].ts_label}) if candidates else frozenset()
            return converged, frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_CONVERGED
        assert len(adopted_per_round) == 2
        assert adopted_per_round[0] == {'TS0': '/prior/capture/qm/TS0.py'}
        round0_ts1_path = captured_qm_artifact_path(
            round_paths(str(tmp_path), 0, network_id='network1_1').capture,
            arc_ts_label('explored_round0', 'TS1'))
        assert adopted_per_round[1] == {'TS0': '/prior/capture/qm/TS0.py',
                                        'TS1': round0_ts1_path}
        assert result.computed_channels
        assert set(result.qm_artifacts_by_channel) == set(result.computed_channels)
        assert set(result.qm_artifacts_by_channel.values()) == {
            '/prior/capture/qm/TS0.py',
            round0_ts1_path,
            captured_qm_artifact_path(
                round_paths(str(tmp_path), 1, network_id='network1_1').capture,
                arc_ts_label('explored_round1', 'TS2')),
        }

    def test_a_runner_mutating_its_adopted_dict_cannot_corrupt_the_loops_own_record(
            self, tmp_path, monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])
        adopted_per_round = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            adopted_per_round.append(dict(adopted))
            adopted['INJECTED'] = '/nowhere.py'  # a hostile/buggy runner
            _touch_hybrid_file(paths, network_id)
            converged = frozenset({candidates[0].ts_label}) if candidates else frozenset()
            return converged, frozenset(c.ts_label for c in candidates)

        run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert len(adopted_per_round) >= 2
        assert 'INJECTED' not in adopted_per_round[1]


class TestSensitivityFloor(object):
    """qm.min_delta_ln_k mirrors T3's in-run pdep_min_delta_ln_k: a below-floor (e.g. measured
    zero) response never buys QM, and 'every remaining channel below the floor' is a measured
    terminal outcome, not a fault."""

    def test_a_below_floor_candidate_is_never_queued(self, tmp_path, monkeypatch, config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS0': (0.0, 0.0), 'TS1': (-3.0e-5, 0.25)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        queued = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            queued.extend(c.ts_label for c in candidates)
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert 'TS0' not in queued
        assert 'TS1' in queued
        reasons = {s.label: s.reason for record in result.rounds for s in record.skipped}
        assert 'below the min_delta_ln_k floor' in reasons['reaction0']

    def test_all_below_floor_at_round_0_is_no_candidates_not_failed(self, tmp_path, monkeypatch,
                                                                    config):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity',
                            lambda **kwargs: {'TS0': (0.0, 0.0)})
        runner_calls = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            runner_calls.append(candidates)
            return frozenset(), frozenset()

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_NO_CANDIDATES
        assert runner_calls == []
        assert 'below the min_delta_ln_k floor' in result.rounds[0].skipped[0].reason

    def test_all_below_floor_after_progress_is_converged(self, tmp_path, monkeypatch, config):
        """Round 0 converges the above-floor channel; round 1's only remaining channel measures
        below the floor -- a measured 'done', reported as convergence with the skip recorded."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS0': (-3.0e-5, 0.25), 'TS1': (0.0, 0.0)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_CONVERGED
        assert [record.status for record in result.rounds] == ['continuing', PES_LOOP_CONVERGED]
        assert sorted(result.rounds[0].queued_ts_labels) == ['TS0']


class TestRenumberedNetworksKeepQMOnTheRightChannel(object):
    """THE wrong-saddle-point pin: every TS label Arkane writes is positional
    (rmgpy/rmg/pdep.py:854), so a re-exploration can relabel channels between rounds. A
    label-keyed carry would then skip the WRONG channel as 'already has QM' and fold round 0's
    barrier onto a different reaction; the structural carry must keep the barrier on its own
    channel regardless of what the labels do."""

    def test_round_1_relabeling_does_not_misattribute_round_0s_artifact(self, tmp_path,
                                                                        monkeypatch, config):
        adj = {name: _alkane_adjlist(n)
               for name, n in (('A0', 1), ('B0', 2), ('A1', 3), ('B1', 4))}

        def _reaction(label, ts, reactants, products):
            return PDepPathReaction(label=label, reactants=reactants, products=products,
                                    transition_state=ts, kinetics_type='Arrhenius',
                                    kinetics_comment='family: 1,2_Insertion_CO')

        # Round 0's file: TS0 is the (A0, B0) channel. Round 1's re-exploration writes the SAME
        # two channels with the positions -- and therefore the labels -- swapped: 'TS0' now names
        # the (A1, B1) channel and 'TS1' names (A0, B0).
        round0_network = PDepNetwork(
            network_id='explored_round0', path='/x0.py', label=None,
            species_labels=tuple(adj), transition_state_labels=('TS0', 'TS1'),
            path_reactions=(_reaction('reaction0', 'TS0', ('A0',), ('B0',)),
                            _reaction('reaction1', 'TS1', ('A1',), ('B1',))),
            isomers=(), reactant_channels=(), product_channels=(), species_structures=adj)
        round1_network = dataclasses.replace(
            round0_network, network_id='explored_round1',
            path_reactions=(_reaction('reaction0', 'TS0', ('A1',), ('B1',)),
                            _reaction('reaction1', 'TS1', ('A0',), ('B0',))))
        networks = [round0_network, round1_network, round1_network]

        calls = []

        def _fake_explore(*, network_path, config, logger=None):
            calls.append(network_path)
            output_path = os.path.join(str(tmp_path), f'explored_round{len(calls) - 1}.py')
            open(output_path, 'w').close()
            return PDepExplorationResult(network_id='network1_1',
                                         status=EXPLORATION_STATUS_SUCCEEDED,
                                         network_paths=(output_path,))

        def _fake_parse(path, require_reactions=True):
            # The loop parses each round's freshly explored network right after exploring it, so
            # the round currently being parsed is simply the latest explore call.
            network = networks[min(len(calls) - 1, 2)] if calls else networks[0]
            return dataclasses.replace(network, path=path)

        def _fake_draw(network_path, output_path):
            open(output_path, 'w').close()

        monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
        monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file', _fake_parse)
        monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', _fake_draw)

        offered_channels_per_round = []
        adopted_per_round = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            offered_channels_per_round.append(
                tuple((c.ts_label, c.path_reaction.reactants) for c in candidates))
            adopted_per_round.append(dict(adopted))
            _touch_hybrid_file(paths, network_id)
            # Round 0 converges only its first offered channel; round 1 converges the rest.
            converged = frozenset({candidates[0].ts_label}) if candidates else frozenset()
            return converged, frozenset(c.ts_label for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)

        assert result.status == PES_LOOP_CONVERGED
        # Round 0: both channels offered; (A0, B0) converged under its round-0 label 'TS0'.
        assert offered_channels_per_round[0] == (('TS0', ('A0',)), ('TS1', ('A1',)))
        # Round 1 (relabeled): the computed (A0, B0) channel now carries label 'TS1' and must be
        # SKIPPED under that new label; the still-uncomputed (A1, B1) channel -- now labeled
        # 'TS0', which a label-keyed carry would have wrongly skipped as computed -- must be the
        # one offered.
        assert offered_channels_per_round[1] == (('TS0', ('A1',)),)
        # And round 0's artifact reaches round 1 as an adopted artifact under the channel's NEW
        # label 'TS1', still pointing at the ORIGINATING (round 0) capture, where it was vendored
        # under round 0's arc label for 'TS0' -- the right barrier, on the right channel.
        round0_artifact = captured_qm_artifact_path(
            round_paths(str(tmp_path), 0, network_id='network1_1').capture,
            arc_ts_label('explored_round0', 'TS0'))
        assert adopted_per_round[1] == {'TS1': round0_artifact}


class TestUnkeyableNetworks(object):
    """A network whose declared transition states cannot be structurally keyed AT ALL would
    otherwise re-submit the same transition states to ARC every round until max_rounds -- up to a
    full budget of duplicate QM spend -- with only a log line to explain it. That is a diagnosable
    fault of the network, so the round fails with the unkeyable labels in its reason."""

    def test_a_fully_unkeyable_network_fails_the_round_with_the_labels_in_the_reason(
            self, tmp_path, monkeypatch, config):
        path_reactions = (PDepPathReaction(label='reaction0', reactants=('A',), products=('B',),
                                           transition_state='TS0', kinetics_type='Arrhenius',
                                           kinetics_comment='family: 1,2_Insertion_CO'),)
        # No species_structures at all: nothing can be keyed.
        base_network = PDepNetwork(network_id='network1_1', path='/abs/network1_1.py', label=None,
                                   species_labels=('A', 'B'), transition_state_labels=('TS0',),
                                   path_reactions=path_reactions, isomers=(), reactant_channels=(),
                                   product_channels=())

        def _fake_explore(*, network_path, config, logger=None):
            output_path = os.path.join(str(tmp_path), 'explored_round0.py')
            open(output_path, 'w').close()
            return PDepExplorationResult(network_id='network1_1',
                                         status=EXPLORATION_STATUS_SUCCEEDED,
                                         network_paths=(output_path,))

        monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
        monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file',
                            lambda path, require_reactions=True: dataclasses.replace(base_network, path=path))
        monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram',
                            lambda network_path, output_path: open(output_path, 'w').close())
        runner_calls = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            runner_calls.append(candidates)
            return frozenset(), frozenset()

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_FAILED
        assert len(result.rounds) == 1
        assert "'TS0'" in result.reason
        assert 'structural channel identity' in result.reason
        assert 're-submit the same transition states' in result.reason
        # Not a single ARC submission was bought with the doomed carry.
        assert runner_calls == []

    def test_a_partially_unkeyable_converged_ts_is_not_carried_and_says_so(self, tmp_path,
                                                                           monkeypatch, config,
                                                                           caplog):
        """One keyable channel and one unkeyable one: the round proceeds (partial keying is not a
        fault), but a CONVERGED unkeyable transition state is loudly not carried -- it will be
        re-decided next round rather than risk a wrong-saddle-point attribution."""
        adj = {'A0': _alkane_adjlist(1), 'B0': _alkane_adjlist(2)}
        path_reactions = (
            PDepPathReaction(label='reaction0', reactants=('A0',), products=('B0',),
                             transition_state='TS0', kinetics_type='Arrhenius',
                             kinetics_comment='family: 1,2_Insertion_CO'),
            PDepPathReaction(label='reaction1', reactants=('A1',), products=('B1',),
                             transition_state='TS1', kinetics_type='Arrhenius',
                             kinetics_comment='family: 1,2_Insertion_CO'),
        )
        base_network = PDepNetwork(network_id='network1_1', path='/abs/network1_1.py', label=None,
                                   species_labels=('A0', 'B0', 'A1', 'B1'),
                                   transition_state_labels=('TS0', 'TS1'),
                                   path_reactions=path_reactions, isomers=(), reactant_channels=(),
                                   product_channels=(), species_structures=adj)

        calls = []

        def _fake_explore(*, network_path, config, logger=None):
            calls.append(network_path)
            output_path = os.path.join(str(tmp_path), f'explored_round{len(calls) - 1}.py')
            open(output_path, 'w').close()
            return PDepExplorationResult(network_id='network1_1',
                                         status=EXPLORATION_STATUS_SUCCEEDED,
                                         network_paths=(output_path,))

        monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
        monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file',
                            lambda path, require_reactions=True: dataclasses.replace(base_network, path=path))
        monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram',
                            lambda network_path, output_path: open(output_path, 'w').close())
        adopted_per_round = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            adopted_per_round.append(dict(adopted))
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label for c in candidates)

        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        # TS1 (unkeyable) converged in round 0 but must not be carried: round 1's adopted holds
        # only the keyable TS0's artifact, and the refusal was loud.
        assert len(adopted_per_round) >= 2
        assert set(adopted_per_round[1]) == {'TS0'}
        assert "'TS1'" in caplog.text
        assert 'cannot be carried across rounds' in caplog.text


class TestTheFinalRoundsQMReachesTheOutput(object):
    """The whole branch exists to make the emitted PES diagram carry barriers that were actually
    computed. The last permitted round's hybrid network -- the one carrying that round's QM -- is
    written AFTER that round's own diagram was drawn from its pre-QM explored network, so
    returning the last RoundRecord's paths silently reverts the headline output to RMG estimates
    whenever the final round is productive. With max_rounds: 1 -- the first thing a user runs --
    that is EVERY run."""

    def test_max_rounds_1_returns_the_qm_informed_network_not_the_pre_qm_one(self, tmp_path,
                                                                            monkeypatch):
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 1, 'stop_when_no_new_ts': False})
        calls, drawn = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        hybrid_paths = []

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            hybrid_paths.append(_touch_hybrid_file(paths, network_id))
            return (frozenset(c.ts_label for c in candidates),
                    frozenset(c.ts_label for c in candidates))

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)

        assert result.status == PES_LOOP_MAX_ROUNDS
        # One QM round only -- the final pass must not charge another.
        assert len(result.rounds) == 1
        assert len(hybrid_paths) == 1
        # The final pass explored the hybrid the single round wrote...
        assert calls == ['/abs/network1_1.py', hybrid_paths[0]]
        # ...and the returned network/diagram are that re-exploration's, not the round's own.
        assert result.final_network_path != result.rounds[0].network_path
        assert result.final_diagram_path != result.rounds[0].diagram_path
        assert drawn[-1] == result.final_network_path
        assert os.path.isfile(result.final_diagram_path)

    def test_the_final_draw_pass_launches_no_further_quantum_chemistry(self, tmp_path,
                                                                       monkeypatch):
        """The final exploration is a draw, not a round: no ME SA, no qm_runner call, and no ARC
        project directory for the pass's own round index."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 2, 'stop_when_no_new_ts': False})
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'] * 3)
        sa_calls, runner_calls = [], []
        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity',
                            lambda **kwargs: sa_calls.append(kwargs['network_path'])
                            or {f'TS{i}': (0.05 - 0.001 * i, 400.0) for i in range(10)})

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            # Converges one TS per round, so neither round exhausts the candidates and the loop
            # really does stop on the budget rather than on convergence.
            runner_calls.append(network_id)
            _touch_hybrid_file(paths, network_id)
            return (frozenset(c.ts_label for c in candidates[:1]),
                    frozenset(c.ts_label for c in candidates))

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)

        assert result.status == PES_LOOP_MAX_ROUNDS
        assert len(runner_calls) == 2, 'the final draw pass must not call the QM runner'
        assert len(sa_calls) == 2, 'the final draw pass must not run a master-equation SA'
        assert not os.path.isdir(round_paths(str(tmp_path), 2, network_id='network1_1').arc_project)

    def test_a_final_round_that_converged_nothing_is_not_re_explored(self, tmp_path, monkeypatch):
        """No hybrid was written, so there is nothing QM-informed to draw from and the extra
        exploration would be pure waste (and would blame qm_runner for a file it correctly never
        wrote)."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 2, 'stop_when_no_new_ts': False})
        calls, _ = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        result = run_pes_loop(
            config, project_directory=str(tmp_path),
            qm_runner=lambda candidates, paths, cfg, network_id, adopted=None:
            (frozenset(), frozenset(c.ts_label for c in candidates)))
        assert result.status == PES_LOOP_MAX_ROUNDS
        assert len(calls) == 2, 'no final draw pass without a hybrid network to draw from'
        assert result.final_network_path == result.rounds[-1].network_path

    def test_a_failed_final_re_exploration_keeps_the_last_rounds_own_result(self, tmp_path,
                                                                           monkeypatch):
        """Fail open, loudly: the bonus pass must never turn a run whose rounds all worked into a
        run that reports nothing."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 1, 'stop_when_no_new_ts': False})
        # fail_from=1: round 0 explores fine, the final draw pass (the 2nd explore call) fails.
        calls, _ = _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'],
                                  fail_from=1)

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return (frozenset(c.ts_label for c in candidates),
                    frozenset(c.ts_label for c in candidates))

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)

        assert result.status == PES_LOOP_MAX_ROUNDS
        assert len(calls) == 2
        assert result.final_network_path == result.rounds[-1].network_path
        assert result.final_diagram_path == result.rounds[-1].diagram_path
        assert 'predate' in result.reason


class TestDiagramFailuresAreNeverFatal(object):
    """t3.pdep.explorer.arkane._draw_pes_diagram treats diagram generation as strictly
    best-effort: the diagram describes the result, it is not part of it. The loop must hold the
    same contract -- a matplotlib backend fault or a read-only output directory has nothing to do
    with whether the exploration succeeded."""

    @pytest.mark.parametrize('error', [RuntimeError('no matplotlib backend'),
                                       OSError('read-only file system'),
                                       ValueError('a species carries no E0')])
    def test_a_non_valueerror_diagram_failure_does_not_abort_the_loop(self, tmp_path, monkeypatch,
                                                                     config, error):
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _explode(network_path, output_path):
            raise error

        monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', _explode)
        result = run_pes_loop(config, project_directory=str(tmp_path))

        assert result.status == PES_LOOP_DIAGRAM_ONLY
        assert result.rounds[0].diagram_path is None
        assert result.final_diagram_path is None
        assert result.final_network_path is not None, \
            'the exploration succeeded; only the drawing failed'


def _stub_network(monkeypatch, tmp_path, path_reactions, species_structures,
                  ts_labels_with_statmech=frozenset()):
    """Patch the explorer seams with one fixed, caller-built network -- the bimolecular /
    statmech-bearing shapes ``_stub_explorer``'s fabricated unimolecular channels cannot
    express (I-031)."""
    network = PDepNetwork(network_id='network1_1', path='/abs/network1_1.py', label=None,
                          species_labels=tuple(species_structures),
                          transition_state_labels=tuple(r.transition_state
                                                        for r in path_reactions
                                                        if r.transition_state),
                          path_reactions=tuple(path_reactions), isomers=(), reactant_channels=(),
                          product_channels=(), species_structures=species_structures,
                          ts_labels_with_statmech=ts_labels_with_statmech)
    calls = []

    def _fake_explore(*, network_path, config, logger=None):
        calls.append(network_path)
        output_path = os.path.join(str(tmp_path), f'explored_round{len(calls) - 1}.py')
        open(output_path, 'w').close()
        return PDepExplorationResult(network_id='network1_1',
                                     status=EXPLORATION_STATUS_SUCCEEDED,
                                     network_paths=(output_path,))

    def _fake_parse(path, require_reactions=True):
        return dataclasses.replace(network, path=path)

    def _fake_draw(network_path, output_path):
        open(output_path, 'w').close()

    monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
    monkeypatch.setattr('t3.pdep.pes_loop.parse_pdep_network_file', _fake_parse)
    monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', _fake_draw)


def _entrance_channel_fixture():
    """Two bimolecular association channels plus one unimolecular isomerization, no TS declaring
    statmech -- the r002 round-1 shape."""
    adj = {'H': _alkane_adjlist(1), 'CO2': _alkane_adjlist(2),
           'HOCO': _alkane_adjlist(3), 'HCO2': _alkane_adjlist(4)}

    def _reaction(label, ts, reactants, products):
        return PDepPathReaction(label=label, reactants=reactants, products=products,
                                transition_state=ts, kinetics_type='Arrhenius',
                                kinetics_comment='family: R_Addition_MultipleBond')

    return (_reaction('reaction1', 'TS1', ('HOCO',), ('HCO2',)),
            _reaction('reaction2', 'TS2', ('H', 'CO2'), ('HOCO',)),
            _reaction('reaction3', 'TS3', ('H', 'CO2'), ('HCO2',))), adj


class TestUnmeasurableTermination(object):
    """I-031: a stop where the remaining candidates could not MEASURE their E0 sensitivity is
    reported as 'unmeasurable', never as convergence; the message names which criterion fired
    and how many candidates were blind; queueing is untouched."""

    @staticmethod
    def _never_called_runner(candidates, paths, cfg, network_id, adopted=None):
        raise AssertionError('qm_runner must not be called when nothing survives the screen.')

    def test_all_remaining_unmeasurable_is_not_convergence(self, tmp_path, monkeypatch, config):
        reactions, adj = _entrance_channel_fixture()
        _stub_network(monkeypatch, tmp_path, reactions, adj)

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS1': (0.0, 0.0), 'TS2': (1.66e-18, 1.39e-14), 'TS3': (0.0, 0.0)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=self._never_called_runner)
        assert result.status == PES_LOOP_UNMEASURABLE
        assert result.status != PES_LOOP_CONVERGED and result.status != PES_LOOP_NO_CANDIDATES
        assert '2 (TS2, TS3) are structurally UNMEASURABLE' in result.reason
        assert 'NOT a demonstrated convergence' in result.reason
        assert '1 (TS1) measured a ln(k) response below the min_delta_ln_k floor' in result.reason
        assert 'round_record.yml' in result.reason
        classes = {s.ts_label: s.classification for s in result.rounds[0].skipped}
        assert classes == {'TS1': 'below_floor', 'TS2': 'unmeasurable', 'TS3': 'unmeasurable'}

    def test_statmech_bearing_channels_keep_the_converged_claim(self, tmp_path, monkeypatch,
                                                                config):
        """Mutation control at the loop level: the SAME network with statmech declared for the
        bimolecular TSs is measurable, so the same all-below-floor stop IS a measured 'done'."""
        reactions, adj = _entrance_channel_fixture()
        _stub_network(monkeypatch, tmp_path, reactions, adj,
                      ts_labels_with_statmech=frozenset({'TS2', 'TS3'}))

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS1': (0.0, 0.0), 'TS2': (1.66e-18, 1.39e-14), 'TS3': (0.0, 0.0)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=self._never_called_runner)
        assert result.status == PES_LOOP_NO_CANDIDATES
        assert 'Criterion: the min_delta_ln_k floor' in result.reason

    def test_the_floor_stop_names_its_criterion_and_the_exhausted_budget(self, tmp_path,
                                                                         monkeypatch):
        """When the floor fires on the LAST budgeted round, 'converged' and 'ran out of rounds'
        were previously indistinguishable from outside; the message now says which fired."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                    'bath_gas': {'He': 1.0}},
                               termination={'max_rounds': 1})
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])
        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity',
                            lambda **kwargs: {'TS0': (0.0, 0.0)})
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=self._never_called_runner)
        assert result.status == PES_LOOP_NO_CANDIDATES
        assert 'Criterion: the min_delta_ln_k floor' in result.reason
        assert 'last budgeted round (max_rounds: 1)' in result.reason
        assert 'not the exhausted budget' in result.reason


_BARRIERED = '1,2_Insertion_CO'
_LIMIT = ('The QM of a computed transition state reaches the next network as a fitted high-pressure '
          'rate, and the QM of a well is not computed yet.')
_ASKS_FOR = ' asks for '


def _selected_run(monkeypatch, tmp_path, selection='all', families=(_BARRIERED,) * 5, cap=2, max_rounds=5,
                  never=(), evidence=None, stop_when_no_new_ts=True, runner=True, qm=None, adopted=None,
                  **explorer):
    """Run the real loop with a ``selection`` on the stub network: one TS per family, ``TS0`` on.

    Args:
        never (tuple): The TS labels whose QM never converges.
        evidence: What the sensitivity run returns, the exception it raises, or a function to call
            in its place. By default every TS has the same finite row.
        explorer: Passed to ``_stub_explorer``.

    Returns:
        tuple: The ``PESLoopResult``, the candidates offered in each round, and what each
        exploration was given.
    """
    calls, _ = _stub_explorer(monkeypatch, tmp_path, families=families, **explorer)

    def _fake_sa(**kwargs):
        if isinstance(evidence, Exception):
            raise evidence
        if callable(evidence):
            return evidence(**kwargs)
        return {f'TS{i}': (0.05, 418.4) for i in range(10)} if evidence is None else evidence

    monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
    offered = []

    def _runner(candidates, paths, cfg, network_id, adopted=None):
        offered.append(tuple(candidates))
        labels = tuple(c.ts_label for c in candidates)
        converged = frozenset(label for label in labels if label not in never)
        if converged or adopted:
            _touch_hybrid_file(paths, network_id)
        return converged, labels

    config = PESLoopConfig(
        pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'], 'bath_gas': {'He': 1.0}},
        qm={'max_transition_states_per_round': cap, **(qm or {})},
        termination={'max_rounds': max_rounds, 'stop_when_no_new_ts': stop_when_no_new_ts},
        **({'selection': selection} if selection else {}))
    result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner if runner else None,
                          adopted_ts_labels=adopted)
    return result, offered, calls


def _labels(offered):
    return [tuple(candidate.ts_label for candidate in candidates) for candidates in offered]


def _skips(record):
    return {skip.ts_label: skip.classification for skip in record.skipped}


def _saved(tmp_path, record):
    """The status and the reason in the file of this round's record."""
    root = round_paths(str(tmp_path), record.index, network_id='network1_1').root
    with open(os.path.join(root, 'round_record.yml')) as f:
        payload = yaml.safe_load(f)
    return payload['status'], payload['reason']


class TestSelectionAll(object):
    """``selection: all`` computes the network whole, or names what it did not compute."""

    @pytest.mark.parametrize('how', [{'selection': 'all'}, {'selection': None, 'qm': {'scope': 'all'}}])
    def test_all_computes_a_network_larger_than_the_cap_whole(self, tmp_path, monkeypatch, how):
        """The cap puts off, and the next round offers what it put off."""
        result, offered, _ = _selected_run(monkeypatch, tmp_path, **how)
        assert _labels(offered) == [('TS0', 'TS1'), ('TS2', 'TS3'), ('TS4',)]
        assert [record.deferred_ts_labels for record in result.rounds] == \
            [('TS2', 'TS3', 'TS4'), ('TS4',), (), ()]
        assert result.status == PES_LOOP_CONVERGED
        assert result.not_computed == ()
        assert '5 of 5 selected entries computed' in result.reason
        assert _LIMIT in result.reason

    def test_all_is_not_starved_by_transition_states_that_fail(self, tmp_path, monkeypatch):
        """A failed transition state is offered once, and does not stop the others."""
        result, offered, _ = _selected_run(monkeypatch, tmp_path, never=('TS0', 'TS1'))
        assert _labels(offered) == [('TS0', 'TS1'), ('TS2', 'TS3'), ('TS4',)]
        assert len(result.computed_channels) == 3
        assert result.status == PES_LOOP_INCOMPLETE
        assert [tuple(entry) for entry in result.not_computed] == [
            ('TS0', 'transition_state', 'A0 <=> B0', 'its QM did not converge'),
            ('TS1', 'transition_state', 'A1 <=> B1', 'its QM did not converge')]
        assert 'TS0 (A0 <=> B0): its QM did not converge' in result.reason
        assert 'TS1 (A1 <=> B1): its QM did not converge' in result.reason

    def test_the_last_offer_failing_ends_the_run_without_one_more_exploration(self, tmp_path, monkeypatch):
        result, offered, calls = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED], never=('TS0',))
        assert len(offered) == len(calls) == 1
        assert result.status == result.rounds[-1].status == PES_LOOP_INCOMPLETE
        assert result.rounds[-1].queued_ts_labels == ('TS0',)

    def test_a_failed_ts_is_offered_again_only_behind_those_offered_less(self, tmp_path, monkeypatch):
        """``stop_when_no_new_ts: false`` asks for another try, which must not starve the rest."""
        _result, offered, _ = _selected_run(monkeypatch, tmp_path, never=('TS0', 'TS1', 'TS2'),
                                            stop_when_no_new_ts=False, max_rounds=4)
        assert _labels(offered) == [('TS0', 'TS1'), ('TS2', 'TS3'), ('TS4', 'TS0'), ('TS1', 'TS2')]

    def test_all_computes_an_entry_under_the_floor(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED] * 2,
                                           evidence={'TS0': (0.05, 418.4), 'TS1': (0.0, 0.0)})
        assert _labels(offered) == [('TS0', 'TS1')]
        assert offered[0][1].coefficient == 0.0
        assert 'below_floor' not in _skips(result.rounds[0]).values()

    @pytest.mark.parametrize('evidence', [{'TS0': (0.05, 418.4)}, ValueError('the SA job failed')])
    def test_all_computes_an_entry_with_no_sensitivity_row(self, tmp_path, monkeypatch, caplog, evidence):
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result, offered, _ = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED] * 2,
                                               evidence=evidence)
        assert _labels(offered) == [('TS0', 'TS1')]
        assert offered[0][1].coefficient is None and offered[0][1].delta_ln_k is None
        assert 'no sensitivity coefficient' in caplog.text and 'TS1' in caplog.text
        assert result.status == PES_LOOP_CONVERGED

    def test_a_malformed_sensitivity_file_does_not_end_the_run(self, tmp_path, monkeypatch, caplog):
        """The real sensitivity step reads the real file; only the Arkane job, which writes a
        malformed one here, and the writer of its input are stand-ins."""
        def _arkane_writes_malformed_yaml(*, input_file, output_directory, logger=None, timeout=None):
            os.makedirs(os.path.join(output_directory, 'sensitivity'))
            with open(os.path.join(output_directory, 'sensitivity', 'sa_coefficients.yml'), 'w') as f:
                f.write('A0 <=> B0: {TS0: [0.05\n')
            return True

        monkeypatch.setattr('t3.pdep.pes_sa.write_arkane_network_input_file', lambda **kwargs: None)
        monkeypatch.setattr('t3.pdep.pes_sa.run_arkane_job', _arkane_writes_malformed_yaml)
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result, offered, _ = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED] * 2,
                                               evidence=run_round_me_sensitivity)
        assert _labels(offered) == [('TS0', 'TS1')]
        assert [(c.coefficient, c.delta_ln_k) for c in offered[0]] == [(None, None)] * 2
        assert 'computing TS0, TS1 as requested, with no sensitivity coefficient' in caplog.text
        assert 'the sensitivity analysis failed: while parsing' in caplog.text
        assert result.status == PES_LOOP_CONVERGED

    def test_max_rounds_names_every_entry_not_computed(self, tmp_path, monkeypatch, caplog):
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result, _, _ = _selected_run(monkeypatch, tmp_path, max_rounds=2)
        assert result.status == PES_LOOP_MAX_ROUNDS
        assert [tuple(entry) for entry in result.not_computed] == [
            ('TS4', 'transition_state', 'A4 <=> B4', 'not offered: max_rounds (2) x cap (2)')]
        assert 'TS4 (A4 <=> B4): not offered: max_rounds (2) x cap (2)' in result.reason
        assert result.rounds[1].deferred_ts_labels == ('TS4',)
        assert 'needs 3 rounds' in caplog.text, 'the caller is warned at round 0'

    def test_all_computed_in_the_last_allowed_round_is_converged(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, max_rounds=3)
        assert sum(len(candidates) for candidates in offered) == 5
        assert result.status == PES_LOOP_CONVERGED
        assert result.not_computed == ()
        assert 'without converging' not in result.reason

    @pytest.mark.parametrize('max_rounds, never, status', [
        (3, (), PES_LOOP_CONVERGED),
        (3, ('TS0',), PES_LOOP_INCOMPLETE),
        (2, (), PES_LOOP_MAX_ROUNDS)])
    def test_the_record_of_the_last_allowed_round_tells_how_the_run_ended(self, tmp_path, monkeypatch,
                                                                          max_rounds, never, status):
        """In memory and in its file. The rounds before it did continue, and still say so."""
        result, _, _ = _selected_run(monkeypatch, tmp_path, max_rounds=max_rounds, never=never)
        assert result.status == status
        assert [record.index for record in result.rounds] == list(range(max_rounds))
        *earlier, last = result.rounds
        assert (last.status, last.reason) == (result.status, result.reason)
        assert _saved(tmp_path, last) == (result.status, result.reason)
        assert [record.status for record in earlier] == ['continuing'] * (max_rounds - 1)
        assert [_saved(tmp_path, record)[0] for record in earlier] == ['continuing'] * (max_rounds - 1)

    def test_an_entry_that_first_appears_in_the_final_exploration_is_named(self, tmp_path, monkeypatch):
        result, _, _ = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED] * 2, max_rounds=1,
                                     without={'explored_round0': ('TS1',)})
        assert result.status == PES_LOOP_MAX_ROUNDS
        assert [entry.label for entry in result.not_computed] == ['TS1']

    def test_all_names_the_barrierless_channels_and_is_complete_without_them(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, families=['R_Recombination', _BARRIERED])
        assert _labels(offered) == [('TS1',)]
        assert result.status == PES_LOOP_CONVERGED
        assert 'no saddle point to compute: TS0 (A0 <=> B0)' in result.reason

    def test_all_names_every_well_as_not_built_yet(self, tmp_path, monkeypatch):
        """The fallback until wells are sent to ARC: the TSs are computed, the run is incomplete."""
        result, offered, _ = _selected_run(monkeypatch, tmp_path, families=[_BARRIERED] * 2,
                                           isomers=('A0', 'B1'))
        assert _labels(offered) == [('TS0', 'TS1')]
        assert result.status == PES_LOOP_INCOMPLETE
        assert [(entry.label, entry.kind, entry.reason) for entry in result.not_computed] == [
            (label, 'well', 'QM of a well by itself is not built yet') for label in ('A0', 'B1')]
        assert _LIMIT in result.reason

    def test_all_does_not_send_a_ts_with_no_unique_key(self, tmp_path, monkeypatch):
        """Also where no transition state of the network has one: named, not a failed round."""
        reactions, adj = _entrance_channel_fixture()
        twin = dataclasses.replace(reactions[0], label='reaction4', transition_state='TS4')
        _stub_network(monkeypatch, tmp_path, (reactions[0], twin), adj)
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCO'],
                                    'bath_gas': {'He': 1.0}}, selection='all')
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=TestUnmeasurableTermination._never_called_runner)
        assert result.status == PES_LOOP_INCOMPLETE
        assert [entry.label for entry in result.not_computed] == ['TS1', 'TS4']
        assert all('no unique structural key' in entry.reason for entry in result.not_computed)

    def test_a_failed_exploration_still_names_what_was_not_computed(self, tmp_path, monkeypatch):
        result, _, _ = _selected_run(monkeypatch, tmp_path, fail_from=1)
        assert result.status == PES_LOOP_FAILED
        assert [entry.label for entry in result.not_computed] == ['TS2', 'TS3', 'TS4']
        assert {entry.reason for entry in result.not_computed} == {'not offered: the run failed first'}

    @pytest.mark.parametrize('how', [{'selection': 'all'}, {'selection': None, 'qm': {'scope': 'all'}}])
    def test_all_warns_once_per_run_how_much_it_asks_for(self, tmp_path, monkeypatch, caplog, how):
        """The counts are those of the explored network: the barrierless channel is not in them."""
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result, _, _ = _selected_run(monkeypatch, tmp_path, isomers=('A0', 'B1'),
                                         families=[_BARRIERED] * 3 + ['R_Recombination'], **how)
        assert len(result.rounds) >= 2
        lines = [record for record in caplog.records if _ASKS_FOR in record.getMessage()]
        assert len(lines) == 1
        assert lines[0].levelno == logging.WARNING
        assert 'asks for 3 transition state(s) and 2 well(s) of the explored network' in lines[0].getMessage()
        assert 'sensitivity floor (qm.min_delta_ln_k) does not apply' in lines[0].getMessage()

    @pytest.mark.parametrize('selection', [None, {'transition_states': ['TS0', 'TS1', 'TS2'], 'wells': ['A0']}])
    def test_only_all_warns_how_much_it_asks_for(self, tmp_path, monkeypatch, caplog, selection):
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result, _, _ = _selected_run(monkeypatch, tmp_path, selection, isomers=('A0', 'B1'))
        assert len(result.rounds) >= 2
        assert _ASKS_FOR not in caplog.text and 'does not apply' not in caplog.text

    def test_a_dry_run_lists_every_entry_that_would_be_sent(self, tmp_path, monkeypatch):
        result, _, _ = _selected_run(monkeypatch, tmp_path, runner=False)
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        assert result.rounds[0].queued_ts_labels == ('TS0', 'TS1', 'TS2', 'TS3', 'TS4')
        assert result.rounds[0].deferred_ts_labels == ()


class TestSelectionList(object):
    """A list computes only what it names."""

    def test_a_list_computes_only_its_entries(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS3', 'TS1']})
        assert _labels(offered) == [('TS1', 'TS3')], "in the order of the round's file"
        assert _skips(result.rounds[0]) == dict.fromkeys(('TS0', 'TS2', 'TS4'), 'not_selected')
        assert result.status == PES_LOOP_CONVERGED
        assert '2 of 2 selected entries computed' in result.reason

    def test_an_unknown_label_stops_before_anything_is_explored(self, tmp_path, monkeypatch):
        with pytest.raises(ValueError, match="'TS99'.*/abs/network1_1.py|/abs/network1_1.py.*'TS99'"):
            _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS1', 'TS99']})
        assert os.listdir(tmp_path / 'explored') == []
        assert not (tmp_path / 'network1_1').exists()

    @pytest.mark.parametrize('parts', [
        ('network1_1', 'round_0', 'explorer', 'network0_reduced.py'),
        ('network1_1', 'round_12', 'explorer', 'network0_reduced.py'),
        ('network1_1', 'round_0', 'network0_reduced.py'),
        ('network1_1', 'round_0_copy', '..', 'round_0', 'network0_reduced.py'),
        ('network1_1', '.', 'round_0', 'explorer', 'network0_reduced.py'),
    ])
    def test_labels_from_this_runs_own_rounds_are_refused(self, tmp_path, monkeypatch, parts):
        """A new run overwrites files in ``round_<number>/``, and may number them anew."""
        own = os.path.join(str(tmp_path), *parts)
        with pytest.raises(ValueError, match='[Cc]opy'):
            _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS1'], 'network': own})
        assert os.listdir(tmp_path / 'explored') == []
        assert not (tmp_path / 'network1_1').exists()

    def test_labels_from_this_runs_own_rounds_with_posix_separators_are_refused(self, tmp_path, monkeypatch):
        """Forward slashes and normalized paths into ``round_<number>/`` are refused on every OS."""
        own = (tmp_path / 'network1_1' / 'round_0' / 'explorer' / 'network0_reduced.py').as_posix()
        with pytest.raises(ValueError, match='[Cc]opy'):
            _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS1'], 'network': own})

    @pytest.mark.parametrize('parts', [
        ('network1_1', 'round_0_copy', 'explorer', 'network0_reduced.py'),
        ('network1_1', 'round_backup', 'network0_reduced.py'),
        ('network1_1', 'round_', 'network0_reduced.py'),
        ('network1_1', 'round_abc', 'network0_reduced.py'),
        ('network1_1', 'round_-1', 'network0_reduced.py'),
        ('network1_1', 'round_\u0660', 'network0_reduced.py'),
        ('network1_1', 'round_0.py'),
        ('network1_1', 'backup', 'round_0', 'network0_reduced.py'),
        ('network1_1', 'round_0', '..', 'round_0_copy', 'network0_reduced.py'),
        ('network1_1_copy', 'round_0', 'explorer', 'network0_reduced.py'),
        ('other_network', 'round_0', 'explorer', 'network0_reduced.py'),
    ])
    def test_labels_outside_numbered_round_folders_are_allowed(self, tmp_path, monkeypatch, parts):
        """Folders that merely share the ``round_`` prefix (or sit elsewhere) are never written."""
        labels_file = os.path.join(str(tmp_path), *parts)
        result, offered, _ = _selected_run(
            monkeypatch, tmp_path, {'transition_states': ['TS1'], 'network': labels_file})
        assert _labels(offered) == [('TS1',)]
        assert result.status == PES_LOOP_CONVERGED

    def test_labels_in_round_copy_with_posix_separators_are_allowed(self, tmp_path, monkeypatch):
        labels_file = (tmp_path / 'network1_1' / 'round_0_copy' / 'network0_reduced.py').as_posix()
        result, offered, _ = _selected_run(
            monkeypatch, tmp_path, {'transition_states': ['TS1'], 'network': labels_file})
        assert _labels(offered) == [('TS1',)]
        assert result.status == PES_LOOP_CONVERGED

    def test_symlink_into_own_round_folder_is_refused(self, tmp_path, monkeypatch):
        target = tmp_path / 'network1_1' / 'round_0' / 'explorer' / 'network0_reduced.py'
        target.parent.mkdir(parents=True)
        target.write_text('# stub\n')
        link = tmp_path / 'saved_labels.py'
        try:
            os.symlink(str(target), str(link))
        except (OSError, NotImplementedError) as error:
            pytest.skip(f'Symbolic links are unavailable: {error}')
        with pytest.raises(ValueError, match='[Cc]opy'):
            _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS1'], 'network': str(link)})

    def test_a_selected_entry_the_exploration_does_not_hold_fails_before_qm(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS1', 'TS4']},
                                           without={'explored_round0': ('TS4',)})
        assert offered == []
        assert result.status == PES_LOOP_FAILED
        assert 'TS4 (A4 <=> B4)' in result.reason and 'explored_round0.py' in result.reason
        assert 'TS1' not in result.reason
        assert [entry.label for entry in result.not_computed] == ['TS1', 'TS4']

    def test_an_entry_pruned_later_is_named(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS0', 'TS4']}, cap=1,
                                           without={'explored_round1': ('TS4',)})
        assert _labels(offered) == [('TS0',)]
        assert result.status == PES_LOOP_INCOMPLETE
        assert [(entry.label, entry.reason) for entry in result.not_computed] == [
            ('TS4', 'the last explored network does not hold it')]

    def test_a_selected_barrierless_ts_is_named_not_silent(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS0', 'TS1']},
                                           families=['R_Recombination', _BARRIERED])
        assert _labels(offered) == [('TS1',)]
        assert result.status == PES_LOOP_INCOMPLETE
        (missing,) = result.not_computed
        assert missing.label == 'TS0' and 'barrierless' in missing.reason

    def test_a_listed_well_is_named_and_the_listed_ts_is_computed(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path,
                                           {'transition_states': ['TS1'], 'wells': ['A0']}, isomers=('A0', 'B1'))
        assert _labels(offered) == [('TS1',)]
        assert result.status == PES_LOOP_INCOMPLETE
        assert [(entry.label, entry.kind, entry.reason) for entry in result.not_computed] == [
            ('A0', 'well', 'QM of a well by itself is not built yet')]

    def test_a_dry_run_of_wells_only_is_a_dry_run_and_lists_them(self, tmp_path, monkeypatch):
        result, _, calls = _selected_run(monkeypatch, tmp_path, {'wells': ['A0', 'B1']},
                                         isomers=('A0', 'B1', 'A2'), runner=False)
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        assert 'nothing was computed' in result.reason
        for label in ('A0', 'B1'):
            assert re.search(rf'\b{label} \([^)]+\): QM of a well by itself is not built yet', result.reason)
        assert 'A2' not in result.reason, 'it was not asked for'
        (record,) = result.rounds
        assert len(calls) == 1
        assert (record.status, record.reason) == (PES_LOOP_DIAGRAM_ONLY, result.reason)
        assert record.queued_ts_labels == ()

    def test_a_dry_run_names_what_it_does_not_offer_beside_what_it_does(self, tmp_path, monkeypatch):
        result, _, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS0', 'TS1'], 'wells': ['A0']},
                                     families=['R_Recombination', _BARRIERED], isomers=('A0', 'B1'), runner=False)
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        (record,) = result.rounds
        assert record.queued_ts_labels == ('TS1',)
        assert 'nothing was computed' in result.reason
        assert 'TS0 (A0 <=> B0): it is barrierless' in result.reason
        assert re.search(r'\bA0 \([^)]+\): QM of a well by itself is not built yet', result.reason)
        assert 'TS1' not in result.reason, 'it is offered'
        assert 'B1' not in result.reason, 'it was not asked for'
        assert (record.status, record.reason) == (result.status, result.reason)
        assert _saved(tmp_path, record) == (result.status, result.reason)

    @pytest.mark.parametrize('isomers', [('A0', 'B1'), ()])
    def test_a_dry_run_of_all_names_the_channels_with_no_saddle_point(self, tmp_path, monkeypatch, isomers):
        """Beside what it offers, and whether or not a selected entry is held back."""
        result, _, _ = _selected_run(monkeypatch, tmp_path, selection='all',
                                     families=['R_Recombination', _BARRIERED], isomers=isomers, runner=False)
        assert result.status == PES_LOOP_DIAGRAM_ONLY
        (record,) = result.rounds
        assert record.queued_ts_labels == ('TS1',)
        assert 'TS1' not in result.reason, 'it is offered'
        assert ('Selected and not offered: ' in result.reason) == bool(isomers)
        for label in isomers:
            assert re.search(rf'\b{label} \([^)]+\): QM of a well by itself is not built yet', result.reason)
        assert (record.status, record.reason) == (result.status, result.reason)
        assert _saved(tmp_path, record) == (result.status, result.reason)
        assert 'Channels with no saddle point to compute: TS0 (A0 <=> B0).' in result.reason

    def test_wells_only_with_a_runner_is_incomplete_and_names_them(self, tmp_path, monkeypatch):
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'wells': ['A0', 'B1']},
                                           isomers=('A0', 'B1', 'A2'))
        assert offered == []
        assert result.status == result.rounds[0].status == PES_LOOP_INCOMPLETE
        assert [(entry.label, entry.reason) for entry in result.not_computed] == [
            (label, 'QM of a well by itself is not built yet') for label in ('A0', 'B1')]

    def test_an_adopted_entry_is_not_sent_again_and_counts_as_computed(self, tmp_path, monkeypatch):
        artifact = tmp_path / 'TS0.py'
        artifact.write_text('')
        result, offered, _ = _selected_run(monkeypatch, tmp_path, {'transition_states': ['TS0']},
                                           adopted={'TS0': str(artifact)})
        assert offered == [()], 'the runner still folds the adopted artifact into a hybrid'
        assert result.status == PES_LOOP_CONVERGED
        assert result.not_computed == ()

    def test_sensitive_scope_calls_the_runner_as_today(self, tmp_path, monkeypatch):
        """Green before ``selection`` existed: the same offers, and no new keyword (``_runner``
        takes none)."""
        result, offered, _ = _selected_run(monkeypatch, tmp_path, selection=None, qm={'scope': 'sensitive'},
                                           evidence={f'TS{i}': (0.01 * (i + 1), 80.0) for i in range(5)})
        assert _labels(offered) == [('TS4', 'TS3'), ('TS2', 'TS1'), ('TS0',)]
        assert result.status == PES_LOOP_CONVERGED
        assert result.reason == ''


_PIN_DIR = os.path.join(TEST_DATA_BASE_PATH, 'pes_loop_pin')
_PIN_NETWORK = os.path.join(TEST_DATA_BASE_PATH, 'pdep_barrierless_real', 'network0_full_cho2.py')


def _pinned_run(monkeypatch, project_directory, scope, cap):
    """Two rounds of the real loop on a vendored network (5 barriered and 4 barrierless
    transition states) without a selection. Only the explorer, the sensitivity run and the runner
    are stubs; the network is parsed for real.

    Returns:
        tuple: What the runner was offered in each round, and the text of each round record with
        the project directory replaced by ``<project>``.
    """
    explored = []

    def _fake_explore(*, network_path, config, logger=None):
        output_path = os.path.join(project_directory, f'explored_round{len(explored)}.py')
        shutil.copyfile(_PIN_NETWORK, output_path)
        explored.append(output_path)
        return PDepExplorationResult(network_id='network0_full_cho2', network_paths=(output_path,),
                                     status=EXPLORATION_STATUS_SUCCEEDED)

    monkeypatch.setattr('t3.pdep.pes_loop.explore_pdep_network', _fake_explore)
    monkeypatch.setattr('t3.pdep.pes_loop.draw_pes_diagram', lambda network_path, output_path: None)
    # TS6 is under the floor, and the strongest is not the first in the file.
    monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', lambda **kwargs: {
        'TS1': (1.0e-5, 0.08368), 'TS2': (-4.0e-5, 0.33472), 'TS4': (3.0e-5, 0.25104),
        'TS6': (1.0e-9, 8.368e-06), 'TS7': (2.0e-5, 0.16736)})
    offered = []

    def _runner(candidates, paths, cfg, network_id, adopted=None):
        labels = tuple(c.ts_label for c in candidates)
        offered.append(labels)
        _touch_hybrid_file(paths, network_id)
        return frozenset(labels), labels  # a tuple, so that the order in the record is fixed

    config = PESLoopConfig(pes={'network': _PIN_NETWORK, 'source': ['[O]C=O(4)'],
                                'bath_gas': {'Ar': 1.0}},
                           qm={'scope': scope, 'max_transition_states_per_round': cap},
                           termination={'max_rounds': 2})
    result = run_pes_loop(config, project_directory=project_directory, qm_runner=_runner)
    records = []
    for record in result.rounds:
        root = round_paths(project_directory, record.index, network_id='network0_full_cho2').root
        with open(os.path.join(root, 'round_record.yml')) as f:
            records.append(f.read().replace(project_directory, '<project>'))
    return offered, records


class TestARunWithoutASelectionIsAsBefore(object):
    """The records in tests/data/pes_loop_pin were written by ``_pinned_run`` on the commit before
    ``selection`` existed. Such a run queues the same transition states, and its records are equal
    byte for byte."""

    @pytest.mark.parametrize('scope, cap, expected_offers', [
        ('sensitive', 2, [('TS2', 'TS4'), ('TS7', 'TS1')]),
        ('distrust', 1, [('TS7',), ('TS1',)])])
    def test_the_same_transition_states_and_the_same_records(self, tmp_path, monkeypatch, scope,
                                                             cap, expected_offers):
        offered, records = _pinned_run(monkeypatch, str(tmp_path), scope, cap)
        assert offered == expected_offers
        assert len(records) == 2
        for index, text in enumerate(records):
            with open(os.path.join(_PIN_DIR, f'{scope}_round_{index}.yml')) as f:
                expected = f.read()
            assert text == expected


class TestRoundRecordPersistence(object):
    """I-031: the round record is WRITTEN, not just returned -- one YAML per round, in the
    round's own directory, with numeric fields a script reads without regexing prose."""

    def test_terminal_round_record_is_persisted_with_numeric_fields(self, tmp_path, monkeypatch,
                                                                    config):
        reactions, adj = _entrance_channel_fixture()
        _stub_network(monkeypatch, tmp_path, reactions, adj)

        def _fake_sa(*, network_path, sa_dir, method, timeout=None, logger=None):
            return {'TS1': (0.0, 0.0), 'TS2': (1.66e-18, 1.39e-14), 'TS3': (0.0, 0.0)}

        monkeypatch.setattr('t3.pdep.pes_loop.run_round_me_sensitivity', _fake_sa)
        result = run_pes_loop(config, project_directory=str(tmp_path),
                              qm_runner=TestUnmeasurableTermination._never_called_runner)
        record_path = os.path.join(
            round_paths(str(tmp_path), 0, network_id='network1_1').root, 'round_record.yml')
        assert os.path.isfile(record_path)
        with open(record_path) as f:
            payload = yaml.safe_load(f)
        assert payload['index'] == 0
        assert payload['status'] == PES_LOOP_UNMEASURABLE
        assert payload['reason'] == result.reason
        assert payload['queued_ts_labels'] == []
        by_ts = {entry['ts_label']: entry for entry in payload['skipped']}
        assert by_ts['TS2']['classification'] == 'unmeasurable'
        assert by_ts['TS2']['coefficient'] == 1.66e-18
        assert by_ts['TS2']['delta_ln_k'] == 1.39e-14
        assert by_ts['TS1']['classification'] == 'below_floor'
        assert by_ts['TS1']['coefficient'] == 0.0

    def test_every_round_gets_its_own_record_file(self, tmp_path, monkeypatch, config):
        """A converging two-round loop writes round_0 and round_1 records matching the returned
        RoundRecords -- the 'continuing' round is persisted too, not only the terminal one."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO', '1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label
                                                                        for c in candidates)

        result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_CONVERGED
        for record in result.rounds:
            record_path = os.path.join(
                round_paths(str(tmp_path), record.index, network_id='network1_1').root,
                                       'round_record.yml')
            assert os.path.isfile(record_path)
            with open(record_path) as f:
                payload = yaml.safe_load(f)
            assert payload['index'] == record.index
            assert payload['status'] == record.status
            assert payload['queued_ts_labels'] == list(record.queued_ts_labels)
            assert [entry['label'] for entry in payload['skipped']] == \
                   [skip.label for skip in record.skipped]

    @pytest.mark.parametrize('kwargs, deferred', [
        ({}, [['TS2', 'TS3', 'TS4'], ['TS4'], [], []]),
        ({'fail_from': 1}, [['TS2', 'TS3', 'TS4'], []]),
        ({'runner': False}, [[]])])
    def test_under_a_selection_every_record_file_has_the_deferred_field(self, tmp_path, monkeypatch,
                                                                        kwargs, deferred):
        """Also when it is empty, and also in a failed round and in a dry run."""
        result, _, _ = _selected_run(monkeypatch, tmp_path, **kwargs)
        payloads = []
        for record in result.rounds:
            root = round_paths(str(tmp_path), record.index, network_id='network1_1').root
            with open(os.path.join(root, 'round_record.yml')) as f:
                payloads.append(yaml.safe_load(f))
        assert [payload['deferred_ts_labels'] for payload in payloads] == deferred

    def test_a_failed_record_write_never_fails_the_round(self, tmp_path, monkeypatch, config,
                                                         caplog):
        """Best-effort exactly as the diagram: the record describes the result, it is not part
        of it."""
        _stub_explorer(monkeypatch, tmp_path, families=['1,2_Insertion_CO'])

        def _runner(candidates, paths, cfg, network_id, adopted=None):
            _touch_hybrid_file(paths, network_id)
            return frozenset(c.ts_label for c in candidates), frozenset(c.ts_label
                                                                        for c in candidates)

        def _refuse_dump(*args, **kwargs):
            raise OSError('disk full')

        monkeypatch.setattr('t3.pdep.pes_loop.yaml.safe_dump', _refuse_dump)
        with caplog.at_level(logging.WARNING, logger='t3.pdep.pes_loop'):
            result = run_pes_loop(config, project_directory=str(tmp_path), qm_runner=_runner)
        assert result.status == PES_LOOP_CONVERGED
        assert len(result.rounds) == 2
        assert 'could not write the round 0 record' in caplog.text
