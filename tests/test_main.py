#!/usr/bin/env python3

"""
t3 tests test_main module
"""

import copy
import datetime
import os
import shutil
import re
import subprocess
from types import SimpleNamespace
from unittest import mock

import cantera as ct
import numpy as np
import pytest
import yaml

from arc import scheduler as arc_scheduler
from arc.common import initialize_job_types, read_yaml_file, save_yaml_file
from arc.level import Level
from arc.molecule.molecule import Molecule
from arc.reaction import ARCReaction
from arc.species.converter import str_to_xyz
from arc.species.species import ARCSpecies

from t3.chem import T3_SPECIES_METADATA_KEYS, T3Reaction, T3Species, T3Status, ThermoMethod
from t3.common import TEST_DATA_BASE_PATH, EXAMPLES_BASE_PATH
from t3.pdep.cache import write_sa_cache_metadata
from t3.pdep.join import JOIN_STATUS_NOT_QUEUED, JOIN_STATUS_QUEUED
from tests.common import pass_as_arcs_scheduler, run_minimal
from tests.test_pdep._wiring_helpers import (NETWORK_NAME,
                                             build_pdep_rxns_to_explore,
                                             build_sa_dict,
                                             build_t3,
                                             candidate_sa_path,
                                             network_path,
                                             )
from tests.test_simulate.test_sensitivity_accuracy import CrawlingNetwork, StandingNetwork
import t3.main as t3_main
from t3.main import (T3,
                     RMGRunStatus,
                     RMGWalltimeStop,
                     T3WalltimeExceeded,
                     auto_complete_rmg_libraries,
                     legalize_species_label,
                     get_reaction_by_index,
                     get_species_label_by_structure)
from t3.runners import rmg_runner as rmg_runner_module
from t3.simulate import sa_check
from t3.simulate.factory import simulate_factory
from t3.utils.arc_status import NOTHING_RECORDED
from t3.utils.cantera_network import SolverStalledError
from t3.utils.rmg_shim import (Arrhenius,
                               Entry,
                               Library,
                               PDepNetwork,
                               PDepReaction,
                               ThermoData,
                               parse_rmg_library,
                               write_library_to_string)
from t3.utils.writer import write_rmg_input_file


t3_minimal = {'options': {'all_core_reactions': False,
                          'all_core_species': False,
                          'collision_violators_thermo': False,
                          'collision_violators_rates': False,
                          'external_library_path': None,
                          'fit_missing_GAV': False,
                          'flux_adapter': 'RMG',
                          'flux_diagram_reactors': None,
                          'flux_diagrams_with_images': True,
                          'generate_flux_diagrams': True,
                          'library_name': 'T3lib',
                          'max_RMG_exceptions_allowed': 10,
                          'max_RMG_walltime': '00:00:05:00',
                          'max_T3_iterations': 2,
                          'max_T3_walltime': None,
                          'max_rmg_iterations': None,
                          'max_rmg_processes': None,
                          'modify_concentration_ranges_in_reverse': False,
                          'modify_concentration_ranges_together': True,
                          'num_sa_per_concentration_range': 3,
                          'num_sa_per_pressure_range': 3,
                          'num_sa_per_temperature_range': 3,
                          'num_sa_per_volume_range': 3,
                          'profiles_adapter': 'RMG',
                          'shared_library_name': None,
                          },
              'sensitivity': {'ME_methods': ['CSE', 'MSC'],
                              'SA_threshold': 0.01,
                              'adapter': 'CanteraConstantTP',
                              'adaptive_perturbation': False,
                              'atol': None,
                              'atol_second_try_factor': 100,
                              'check_coefficients': True,
                              'delta_h': 0.1,
                              'delta_k': 0.05,
                              'experimental_idt_path': None,
                              'global_observables': None,
                              'idt_criterion': 'max_dOHdt',
                              'idt_sa_end_slope': 0.1,
                              'idt_sa_method': 'brute_force',
                              'idt_sa_top_rop_reactions': None,
                              'idt_sa_top_rop_species': None,
                              'max_idt': 1.0,
                              'max_idt_refusal_fraction': 1.0,
                              'max_sa_workers': 24,
                              'pdep_SA_threshold': 0.001,
                              'pdep_min_delta_ln_k': 0.001,
                              'pdep_QM_max_transition_states': None,
                              'pdep_QM_max_networks': None,
                              'rtol': 0.0001,
                              'save_sa_yaml': True,
                              'P_list': None,
                              'T_list': None,
                              'top_SA_reactions': 10,
                              'top_SA_species': 10},
              'uncertainty': None,
              }

rmg_minimal = {'memory': None,
               'cpus': None,
               'rmg_execution_type': None,
               'database': {'kinetics_depositories': 'default',
                            'kinetics_estimator': 'rate rules',
                            'kinetics_families': 'default',
                            'kinetics_libraries': [],
                            'seed_mechanisms': [],
                            'thermo_libraries': ['primaryThermoLibrary'],
                            'transport_libraries': ['OneDMinN2',
                                                    'PrimaryTransportLibrary',
                                                    'NOx2018',
                                                    'GRI-Mech']},
               'model': {'atol': 1e-16,
                         'branching_index': None,
                         'branching_ratio_max': None,
                         'core_tolerance': [0.01, 0.001],
                         'dynamics_time_scale': None,
                         'filter_reactions': True,
                         'filter_threshold': 100000000.0,
                         'ignore_overall_flux_criterion': None,
                         'max_num_objs_per_iter': 1,
                         'max_num_species': None,
                         'maximum_edge_species': None,
                         'min_core_size_for_prune': None,
                         'min_species_exist_iterations_for_prune': None,
                         'rtol': 1e-08,
                         'terminate_at_max_objects': False,
                         'tolerance_branch_reaction_to_core': None,
                         'tolerance_interrupt_simulation': [0.01, 0.001],
                         'tolerance_keep_in_edge': None,
                         'tolerance_move_edge_reaction_to_core': None,
                         'tolerance_move_edge_reaction_to_core_interrupt': None,
                         'tolerance_move_edge_reaction_to_surface': None,
                         'tolerance_move_edge_reaction_to_surface_interrupt': None,
                         'tolerance_move_surface_reaction_to_core': None,
                         'tolerance_move_surface_species_to_core': None,
                         'tolerance_thermo_keep_species_in_edge': None},
               'options': None,
               'pdep': None,
               'reactors': [{'P': 1.0,
                             'T': 1000.0,
                             'V': None,
                             'conditions_per_iteration': 12,
                             'idt_mode': 'matrix',
                             'termination_conversion': {'H2': 0.9},
                             'termination_rate_ratio': None,
                             'termination_time': (5.0, 's'),
                             'type': 'gas batch constant T P'}],
               'species': [{'SA_observable': False,
                            'UA_observable': False,
                            'adjlist': None,
                            'balance': False,
                            'concentration': 0.67,
                            'constant': False,
                            'inchi': None,
                            'label': 'H2',
                            'observable': False,
                            'reactive': True,
                            'smiles': '[H][H]',
                            'xyz': None,
                            'seed_all_rads': None,
                            'solvent': False,
                            'role': None,
                            'equivalence_ratios': None,
                            'oxidizer_fraction': None,
                            'diluent_to_oxidizer_ratio': None,
                            },
                           {'SA_observable': False,
                            'UA_observable': False,
                            'adjlist': None,
                            'balance': False,
                            'concentration': 0.33,
                            'constant': False,
                            'inchi': None,
                            'label': 'O2',
                            'observable': False,
                            'reactive': True,
                            'smiles': '[O][O]',
                            'xyz': None,
                            'seed_all_rads': None,
                            'solvent': False,
                            'role': None,
                            'equivalence_ratios': None,
                            'oxidizer_fraction': None,
                            'diluent_to_oxidizer_ratio': None,
                            },
                           {'SA_observable': True,
                            'UA_observable': False,
                            'adjlist': None,
                            'balance': False,
                            'concentration': 0,
                            'constant': False,
                            'inchi': None,
                            'label': 'H',
                            'observable': False,
                            'reactive': True,
                            'smiles': '[H]',
                            'xyz': None,
                            'seed_all_rads': None,
                            'solvent': False,
                            'role': None,
                            'equivalence_ratios': None,
                            'oxidizer_fraction': None,
                            'diluent_to_oxidizer_ratio': None,
                            },
                           {'SA_observable': True,
                            'UA_observable': False,
                            'adjlist': None,
                            'balance': False,
                            'concentration': 0,
                            'constant': False,
                            'inchi': None,
                            'label': 'OH',
                            'observable': False,
                            'reactive': True,
                            'smiles': '[OH]',
                            'xyz': None,
                            'seed_all_rads': None,
                            'solvent': False,
                            'role': None,
                            'equivalence_ratios': None,
                            'oxidizer_fraction': None,
                            'diluent_to_oxidizer_ratio': None,
                            }],
               'species_constraints': None,
               }
rmg_minimal_defaults = rmg_minimal.copy()
rmg_minimal_defaults['options'] = {'seed_name': 'Seed',
                                   'save_edge': False,
                                   'save_html': False,
                                   'generate_seed_each_iteration': True,
                                   'save_seed_to_database': False,
                                   'units': 'si',
                                   'generate_plots': False,
                                   'save_simulation_profiles': False,
                                   'verbose_comments': False,
                                   'keep_irreversible': False,
                                   'trimolecular_product_reversible': True,
                                   'save_seed_modulus': -1
                                   }
qm_minimal = {'adapter': 'ARC',
              'job_types': {'conf_opt': True,
                            'fine': False,
                            'freq': True,
                            'opt': True,
                            'rotors': False,
                            'sp': True},
              'level_of_theory': 'b3lyp/6-31g(d,p)',
              'reactions': [],
              'species': [],
              }


@pytest.fixture
def minimal_project_directory(tmp_path):
    """An empty project directory belonging to this test only."""
    return str(tmp_path)


@pytest.fixture
def copy_test_data(tmp_path):
    """Copy input fixtures before T3 writes logs, results, or restart state beside them."""
    copied = {}

    def copy(name):
        if name not in copied:
            destination = tmp_path / name
            shutil.copytree(os.path.join(TEST_DATA_BASE_PATH, name), destination)
            copied[name] = str(destination)
        return copied[name]

    return copy


@pytest.fixture
def restart_base_path(copy_test_data):
    return copy_test_data('restart')


@pytest.fixture
def dump_species_path(tmp_path):
    return str(tmp_path / 'test_dump_species')


def test_thermodata_no_duplicate_fields():
    """Test that ThermoData dataclass doesn't have duplicate field definitions in source."""
    import inspect
    src = inspect.getsource(ThermoData)
    # Count field definitions (lines that look like 'fieldname: Type = ...')
    field_lines = [line.strip().split(':')[0] for line in src.splitlines()
                   if ':' in line and '=' in line and not line.strip().startswith(('#', 'def', 'class', '"'))]
    duplicates = [name for name in field_lines if field_lines.count(name) > 1]
    assert not duplicates, f"ThermoData has duplicate field definitions: {set(duplicates)}"


def test_args_and_attributes(minimal_project_directory):
    """Test passing args and assigning attributes in T3"""
    try:
        run_minimal(project_directory=minimal_project_directory)
        assert os.path.isfile(os.path.join(minimal_project_directory, 't3.log'))
        assert not os.path.isdir(os.path.join(minimal_project_directory, 'log_archive'))

        t3 = run_minimal(project_directory=minimal_project_directory)
        assert os.path.isfile(os.path.join(minimal_project_directory, 't3.log'))
        assert os.path.isdir(os.path.join(minimal_project_directory, 'log_archive'))

        assert t3.project == 'T3_minimal_example'
        assert t3.project_directory == minimal_project_directory
        assert t3.verbose == 10

        assert t3.rmg_exceptions_counter == 0
        assert t3.iteration == 0
        assert t3.executed_networks == list()
        assert t3.t3 == t3_minimal
        assert t3.rmg == rmg_minimal_defaults
        assert t3.qm == qm_minimal
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)


def test_as_dict(minimal_project_directory):
    """Test T3.as_dict()"""
    try:
        t3 = run_minimal(project_directory=minimal_project_directory)
        assert t3.as_dict() == {'project': 'T3_minimal_example',
                                'project_directory': minimal_project_directory,
                                'qm': qm_minimal,
                                'rmg': rmg_minimal_defaults,
                                't3': t3_minimal,
                                'verbose': 10}
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)


def test_write_t3_input_file(minimal_project_directory):
    """Test automatically writing a T3 input file"""
    try:
        t3 = run_minimal(project_directory=minimal_project_directory)
        t3.write_t3_input_file()
        assert os.path.isfile(os.path.join(minimal_project_directory, 'T3_auto_saved_input.yml'))
        with open(os.path.join(minimal_project_directory, 'T3_auto_saved_input.yml')) as f:
            assert f.readline() == 'project: T3_minimal_example\n'
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)


def test_set_paths(minimal_project_directory):
    """Test updating self.paths"""
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    iteration_directory = os.path.join(minimal_project_directory, 'iteration_1')
    paths = {
        'ARC': os.path.join(iteration_directory, 'ARC'),
        'ARC info': os.path.join(iteration_directory, 'ARC', 'T3_minimal_example_info.yml'),
        'ARC input': os.path.join(iteration_directory, 'ARC', 'input.yml'),
        'ARC kinetics lib': os.path.join(iteration_directory, 'ARC', 'output', 'RMG libraries', 'kinetics'),
        'ARC log': os.path.join(iteration_directory, 'ARC', 'arc.log'),
        'ARC restart': os.path.join(iteration_directory, 'ARC', 'restart.yml'),
        'ARC status': os.path.join(iteration_directory, 'ARC', 'output', 'status.yml'),
        'ARC thermo lib': os.path.join(iteration_directory, 'ARC', 'output', 'RMG libraries', 'thermo', 'T3_minimal_example.py'),
        'PDep SA': os.path.join(iteration_directory, 'PDep_SA'),
        'PDep capture': os.path.join(iteration_directory, 'PDep_capture'),
        'PDep hybrid': os.path.join(iteration_directory, 'PDep_hybrid'),
        'PDep QM budget': os.path.join(iteration_directory, 't3_pdep_qm_budget.yml'),
        'PDep network assessments': os.path.join(iteration_directory, 't3_pdep_network_assessments.yml'),
        'ARC finalization marker': os.path.join(iteration_directory, 'arc_finalization_complete.marker'),
        'ARC start file': os.path.join(iteration_directory, 'arc_started.marker'),
        'RMG': os.path.join(iteration_directory, 'RMG'),
        'RMG PDep': os.path.join(iteration_directory, 'RMG', 'pdep'),
        'RMG coll vio': os.path.join(iteration_directory, 'RMG', 'collision_rate_violators.log'),
        'RMG input': os.path.join(iteration_directory, 'RMG', 'input.py'),
        'RMG log': os.path.join(iteration_directory, 'RMG', 'RMG.log'),
        'RMG job log': os.path.join(iteration_directory, 'RMG', 'job.log'),
        'RMS': os.path.join(iteration_directory, 'RMG', 'rms'),
        'figs': os.path.join(iteration_directory, 'Figures'),
        'SA': os.path.join(iteration_directory, 'SA'),
        'SA input': os.path.join(iteration_directory, 'SA', 'input.py'),
        'SA coefficients': os.path.join(iteration_directory, 'SA', 'sa_coefficients.yml'),
        'SA dict': os.path.join(iteration_directory, 'SA', 'sa.yaml'),
        'SA IDT dict': os.path.join(iteration_directory, 'SA', 'sa_idt.yaml'),
        'SA IDT dict top X': os.path.join(iteration_directory, 'SA', 'sa_idt_top_x.yaml'),
        'SA IDT report': os.path.join(iteration_directory, 'SA', 'sa_idt_report.yaml'),
        'SA solver': os.path.join(iteration_directory, 'SA', 'solver'),
        'cantera annotated': os.path.join(iteration_directory, 'RMG', 'cantera_from_ck', 'chem_annotated.yaml'),
        'chem annotated': os.path.join(iteration_directory, 'RMG', 'chemkin', 'chem_annotated.inp'),
        'flux diagrams': os.path.join(iteration_directory, 'flux'),
        'iteration': iteration_directory,
        'species dict': os.path.join(iteration_directory, 'RMG', 'chemkin', 'species_dictionary.txt'),
        'T3 thermo lib': os.path.join(minimal_project_directory, 'Libraries', 'T3lib.py'),
        'T3 kinetics lib': os.path.join(minimal_project_directory, 'Libraries', 'T3'),
        'shared T3 thermo lib': None,
        'shared T3 kinetics lib': None,
    }
    # Iterate the LIVE paths, so a key added to set_paths() without being added here is a failure
    # rather than a silent omission -- assert the key set first so that shows up as a readable
    # message instead of a bare KeyError from the lookup below.
    assert set(t3.paths) == set(paths), (f'set_paths() keys drifted from this test: '
                                         f'only in set_paths: {sorted(set(t3.paths) - set(paths))}, '
                                         f'only in this test: {sorted(set(paths) - set(t3.paths))}')
    for key, path in t3.paths.items():
        if path is None:
            assert paths[key] is None
        else:
            assert paths[key] in path


def test_restart(restart_base_path):
    """Test that the restart() method deduces the correct status of a project"""
    # empty folders are not saved in git, add them if they don't already exist
    empty_dirs = [os.path.join(restart_base_path, 'r0'),
                  os.path.join(restart_base_path, 'r1', 'iteration_1')]
    for empty_dir in empty_dirs:
        if not os.path.isdir(empty_dir):
            os.makedirs(empty_dir)

    # empty project directory
    # results in iteration=0, run_rmg=True, restart_rmg=False
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r0'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (0, True, False)

    # empty 'iteration_1' folder in project directory
    # results in iteration=1, run_rmg=True, restart_rmg=False
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r1'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (1, True, False)

    # 'iteration_2' folder with an 'RMG.log' indicating a non-converged job
    # results in iteration=2, run_rmg=False, restart_rmg=True (RMG started but didn't terminate)
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r2'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (2, False, True)

    # 'iteration_3' folder with an 'RMG.log' indicating a converged job
    # results in iteration=3, run_rmg=False, restart_rmg=False
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r3'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (3, False, False)

    # 'iteration_4' folder with an 'RMG.log' indicating a converged job and an 'arc.log' indicating a non-converged job
    # results in iteration=4, run_rmg=False, restart_rmg=False
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r4'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (4, False, False)

    # 'iteration_5' folder with an 'RMG.log' indicating a converged job and an 'arc.log' indicating a non-converged job
    # results in iteration=5, run_rmg=False, restart_rmg=False
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r5'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (5, False, False)

    # 'iteration_6' folder with an 'RMG.log' indicating a converged job, an 'arc.log' indicating
    # a converged ARC run, and an ARC 'restart.yml' file (left over from a previous interrupted run).
    # Because arc.log already contains the termination line, the state machine sees ARC as
    # terminated and returns (6, False, False); restart_arc is NOT triggered.
    # The ARC-finalization branch does not fire either: this iteration left no P-dep join sidecar,
    # so there are no transition state artifacts for finalization to rescue and the pre-existing
    # behavior is preserved (see T3.has_pending_ts_join).
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r6'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    t3.species = {0: T3Species(label='Imipramine_1_peroxy',
                               qm_label='Imipramine_1_peroxy_0',
                               smiles='C',
                               reasons=['reason'],
                               t3_status=T3Status.PENDING,
                               t3_index=0,
                               created_at_iteration=2)}
    t3.dump_species_and_reactions()
    assert t3.restart() == (6, False, False)
    t3.process_arc_run()
    assert t3.species[0].is_converged is True
    with open(os.path.join(restart_base_path, 'r6', 'iteration_6', 'ARC', 'arc.log')) as f:
        lines = f.readlines()
        assert 'Starting project T3_ARC_restart_test\n' in lines
        assert 'All jobs terminated. Summary for project T3_ARC_restart_test:\n' in lines
    r6_marker_path = os.path.join(restart_base_path, 'r6', 'iteration_6', 'arc_finalization_complete.marker')
    assert os.path.isfile(r6_marker_path)

    # 'iteration_7' folder with an 'RMG.log' indicating a converged job and an 'arc.log' indicating a converged job
    # results in iteration=7+1=8, run_rmg=True
    t3 = T3(project='test_restart',
            project_directory=os.path.join(restart_base_path, 'r7'),
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    assert t3.restart() == (7, False, False)

    # restore r6 log file
    with open(os.path.join(restart_base_path, 'r6', 'iteration_6', 'ARC', 'arc.log'), 'w') as f:
        f.writelines("""Dummy ARC log file\n
Starting project T3_ARC_restart_test\n
All jobs terminated. Summary for project T3_ARC_restart_test:\n
Total execution time: 00:00:00\n
ARC execution terminated on Sun Dec  4 11:50:29 2022""")

    # the explicit process_arc_run() call above writes the durable ARC finalization marker as its
    # last step; remove it so the tracked fixture tree stays pristine across runs
    if os.path.isfile(r6_marker_path):
        os.remove(r6_marker_path)


def test_should_run_rmg():
    """
    Test that T3._should_run_rmg decides correctly whether RMG runs for an iteration.
    In particular, an interrupted RMG run at the start iteration (restart_rmg=True)
    must be resumed even when run_rmg_at_start is False.
    """
    # Iterations after the start iteration always run RMG.
    assert T3._should_run_rmg(iteration=3, iteration_start=2, run_rmg_at_start=False, restart_rmg=False) is True
    # Start iteration, RMG has not run yet -> run it.
    assert T3._should_run_rmg(iteration=2, iteration_start=2, run_rmg_at_start=True, restart_rmg=False) is True
    # Start iteration, RMG already completed -> skip it.
    assert T3._should_run_rmg(iteration=2, iteration_start=2, run_rmg_at_start=False, restart_rmg=False) is False
    # Start iteration, RMG began but did not terminate -> restart it (regression guard).
    assert T3._should_run_rmg(iteration=2, iteration_start=2, run_rmg_at_start=False, restart_rmg=True) is True


def test_determine_params_based_on_sa_idt_resolves_index_attr(monkeypatch, copy_test_data):
    """
    determine_params_based_on_sa_idt must resolve the Cantera reaction index via the
    reaction's .index attribute (which stays aligned with the full annotated YAML,
    including duplicates) rather than by positional indexing into the duplicate-pruned
    rmg_reactions list. A Cantera index that exceeds len(rmg_reactions) (as happens once
    earlier duplicate reactions are dropped) must still resolve to the right reaction.
    """
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    try:
        t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
        assert len(t3.rmg_reactions) > 0
        target = t3.rmg_reactions[0]
        # Simulate a duplicate-pruned mechanism: this reaction's Cantera index lies
        # beyond the length of the pruned rmg_reactions list.
        ct_index = len(t3.rmg_reactions) + 5
        target.index = ct_index
        t3.iteration = 1
        # Shape: {token: {'IDT': {reactor: {phi: {P: {T: {ct_index: coeff}}}}}}}
        t3.sa_dict_idt = {'thermo': {'IDT': dict()},
                          'kinetics': {'IDT': {0: {0: {1.0: {1000.0: {ct_index: 9.9}}}}}}}
        seen_reactions = list()
        monkeypatch.setattr(t3, 'reaction_requires_refinement',
                            lambda reaction: seen_reactions.append(reaction) or True)
        monkeypatch.setattr(t3, 'add_reaction', lambda reaction, reasons: 42)
        monkeypatch.setattr(t3, 'species_requires_refinement', lambda species: False)
        _, rxn_keys = t3.determine_params_based_on_sa_idt()
        # With positional indexing the ct index is out of bounds and silently skipped;
        # resolving by .index finds the reaction.
        assert seen_reactions and seen_reactions[0] is target
        assert 42 in rxn_keys
    finally:
        shutil.rmtree(t3.paths['SA'], ignore_errors=True)
        t3_log = os.path.join(copy_test_data('minimal_data'), 't3.log')
        if os.path.isfile(t3_log):
            os.remove(t3_log)


def test_check_arc_args(minimal_project_directory):
    """Test the check_arc_args() method"""
    minimal_input = os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'input.yml')
    input_dict = read_yaml_file(path=minimal_input)
    input_dict['verbose'] = 10
    input_dict['project_directory'] = minimal_project_directory
    input_dict['qm'] = {'adapter': 'ARC',
                        'unsupported_ARC_arg': 'value',
                        'bac_type': 'm',
                        }
    t3 = T3(**input_dict)
    assert t3.qm['adapter'] == 'ARC'
    assert t3.qm['bac_type'] == 'm'
    assert 'unsupported_ARC_arg' not in t3.qm


def test_run_arc(minimal_project_directory):
    """Test executing ARC"""
    try:
        t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
        t3.run_arc(arc_kwargs=t3.qm)
        with open(t3.paths['ARC log']) as f:
            lines = f.readlines()
        for line in ['Starting project T3_minimal_example\n',
                     'Geometry optimization: b3lyp/6-31g(d,p), software: gaussian\n',
                     'All jobs terminated. Summary for project T3_minimal_example:\n',
                     'Total execution time: 00:00:00\n',
                     ]:
            assert line in lines
        assert os.path.isfile(t3.paths['ARC input'])
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)


def test_process_arc_run(copy_test_data):
    """Tests processing an ARC run and copying over a thermo library to the RMG-database repository"""
    t3 = run_minimal(project='T3',
                     project_directory=copy_test_data('process_arc'),
                     iteration=2,
                     set_paths=True,
                     )
    t3.species = {0: T3Species(label='imipramine_ol_2_ket_4',
                               qm_label='imipramine_ol_2_ket_4',
                               smiles='C',
                               reasons=['reason 1', 'reason 2'],
                               t3_status=T3Status.PENDING,
                               t3_index=0,
                               created_at_iteration=1),
                  1: T3Species(label='imipramine_ol_2_ket_5',
                               qm_label='imipramine_ol_2_ket_5',
                               smiles='CC',
                               reasons=['reason 3'],
                               t3_status=T3Status.PENDING,
                               t3_index=1,
                               created_at_iteration=1),
                  }
    try:
        t3.process_arc_run()
        assert t3.species[0].is_converged is True
        assert t3.species[1].is_converged is False
        assert os.path.isfile(t3.paths['T3 thermo lib'])
        with open(t3.paths['T3 thermo lib']) as f:
            lines = f.readlines()
        for line in ['name = "T3"\n',
                     "Species imipramine_ol_2_ket_4 (run time: 1 day, 8:24:38)\n",
                     '    label = "imipramine_ol_2_ket_4",\n',
                     "        E0 = (-171.078,'kJ/mol'),\n"]:
            assert line in lines
    finally:
        if os.path.isfile(t3.paths['T3 thermo lib']):
            os.remove(t3.paths['T3 thermo lib'])
        # process_arc_run() also writes the durable ARC finalization marker as its last step;
        # remove it so the tracked fixture tree stays pristine across test runs.
        if os.path.isfile(t3.paths['ARC finalization marker']):
            os.remove(t3.paths['ARC finalization marker'])


class StoppedARC:
    """A stand-in for ARC that breaks before it writes anything."""
    def __init__(self, **kwargs):
        pass

    def as_dict(self) -> dict:
        """What T3 writes as ARC's input file."""
        return dict()

    def execute(self):
        """Break at the start of the run."""
        raise RuntimeError('ARC was stopped')


def _t3_with_a_complete_arc_run(copy_test_data, monkeypatch) -> tuple[T3, list[str]]:
    """Return a T3 object whose ARC run of iteration 2 is complete and processed, and the list that its log goes to."""
    t3 = run_minimal(project='T3', project_directory=copy_test_data('process_arc'), iteration=2, set_paths=True)
    t3.species = {0: T3Species(label='imipramine_ol_2_ket_4', qm_label='imipramine_ol_2_ket_4', smiles='C',
                               reasons=['reason 1'], t3_status=T3Status.PENDING, t3_index=0, created_at_iteration=1)}
    t3.process_arc_run()
    assert t3.species[0].is_converged is True
    assert os.path.isfile(t3.paths['ARC info']) and os.path.isfile(t3.paths['ARC finalization marker'])
    messages = list()
    monkeypatch.setattr(t3.logger, 'log', lambda message, level='info': messages.append(message))
    monkeypatch.setattr(t3_main, 'ARC', StoppedARC)
    return t3, messages


def test_a_new_arc_run_does_not_leave_the_results_of_the_old_one(copy_test_data, monkeypatch):
    """ARC ran to its end, is started anew, and breaks before it writes anything: a restart does not take the old results."""
    t3, messages = _t3_with_a_complete_arc_run(copy_test_data, monkeypatch)
    info_path = t3.paths['ARC info']
    t3.species[0].t3_status = T3Status.PENDING
    with pytest.raises(RuntimeError, match='ARC was stopped'):
        t3.run_arc(arc_kwargs={'project': 'T3', 'species': list()})
    with pytest.raises(ValueError, match='ARC did not save a project_info.yml'):
        t3.handle_arc_finalization_restart(2)
    assert t3.species[0].t3_status is T3Status.PENDING
    assert len([message for message in messages if info_path in message and 'Removed' in message]) == 1


def test_arc_restarted_from_its_own_file_keeps_its_info_file(copy_test_data, monkeypatch):
    """A restart of ARC from its restart file goes on with the same run, so the info file stays, and nothing is logged on it."""
    t3, messages = _t3_with_a_complete_arc_run(copy_test_data, monkeypatch)
    save_yaml_file(path=t3.paths['ARC restart'], content={'project': 'T3', 'species': list()})
    with pytest.raises(RuntimeError, match='ARC was stopped'):
        t3.run_arc(input_file_path=t3.paths['ARC restart'])
    assert os.path.isfile(t3.paths['ARC info'])
    assert not any('Removed' in message for message in messages)


@pytest.mark.parametrize('written, is_its_own', [('as a relative path', True), ('through a link to its folder', True),
                                                 ('through a link to the file', True), ('as a file elsewhere', False)])
def test_last_round_arc_restarted_by_another_path(copy_test_data, monkeypatch, tmp_path, written, is_its_own):
    """The info file stays if ARC goes on from its own restart file, and goes for a file of the same name elsewhere."""
    t3, messages = _t3_with_a_complete_arc_run(copy_test_data, monkeypatch)
    own_path, info_path = t3.paths['ARC restart'], t3.paths['ARC info']
    save_yaml_file(path=own_path, content={'project': 'T3', 'species': list()})
    elsewhere = str(tmp_path / 'elsewhere')
    path = os.path.join(elsewhere, os.path.basename(own_path))
    if written == 'as a relative path':
        path = os.path.relpath(own_path)
    elif written == 'through a link to its folder':
        os.symlink(os.path.dirname(own_path), elsewhere)
    else:
        os.makedirs(elsewhere)
        if is_its_own:
            os.symlink(own_path, path)
        else:
            shutil.copy(own_path, path)
    assert path != own_path and os.path.isfile(path)
    with pytest.raises(RuntimeError, match='ARC was stopped'):
        t3.run_arc(input_file_path=path)
    assert os.path.isfile(info_path) == is_its_own
    assert any('Removed' in message and info_path in message for message in messages) != is_its_own


def run_process_arc_and_capture_log(copy_test_data, monkeypatch, status_content: str | None) -> list[str]:
    """
    Run the real ``process_arc_run()`` on a copy of the ``process_arc`` fixture and return the log.

    Args:
        copy_test_data: The fixture that copies test data into a temporary directory.
        monkeypatch: The pytest monkeypatch fixture.
        status_content (str, optional): Raw text written to ARC's ``output/status.yml``;
            ``None`` leaves the file absent.

    Returns:
        list[str]: The messages passed to ``Logger.log`` during the run.
    """
    t3 = run_minimal(project='T3',
                     project_directory=copy_test_data('process_arc'),
                     iteration=2,
                     set_paths=True,
                     )
    t3.species = {0: T3Species(label='imipramine_ol_2_ket_4', qm_label='imipramine_ol_2_ket_4', smiles='C',
                               reasons=['reason 1'], t3_status=T3Status.PENDING, t3_index=0,
                               created_at_iteration=1),
                  1: T3Species(label='imipramine_ol_2_ket_5', qm_label='imipramine_ol_2_ket_5', smiles='CC',
                               reasons=['reason 3'], t3_status=T3Status.PENDING, t3_index=1,
                               created_at_iteration=1),
                  }
    if status_content is not None:
        with open(t3.paths['ARC status'], 'w') as f:
            f.write(status_content)
    messages = list()
    monkeypatch.setattr(t3.logger, 'log', lambda message, level='info': messages.append(message))
    t3.process_arc_run()
    return messages


def unconverged_species_line(messages: list[str]) -> str:
    """Return the single report line for the unconverged fixture species (key 1)."""
    lines = [line for line in messages if line.startswith('1: imipramine_ol_2_ket_5')]
    assert len(lines) == 1
    return lines[0]


def test_process_arc_run_reports_cause_when_status_file_absent(copy_test_data, monkeypatch):
    """Test that a missing ARC status file still prints the entry, naming the cause unavailable"""
    messages = run_process_arc_and_capture_log(copy_test_data, monkeypatch, status_content=None)
    line = unconverged_species_line(messages)
    assert 'status: Failed' in line
    assert 'failure cause: cause unavailable: ARC status file not found' in line


def test_process_arc_run_reports_cause_when_status_file_unparseable(copy_test_data, monkeypatch):
    """Test that an unparseable ARC status file still prints the entry, naming the cause unavailable"""
    messages = run_process_arc_and_capture_log(copy_test_data, monkeypatch,
                                               status_content='imipramine_ol_2_ket_5: {job_types: [\n  :::\n')
    line = unconverged_species_line(messages)
    assert 'status: Failed' in line
    assert 'failure cause: cause unavailable: could not parse ARC status file' in line


def test_process_arc_run_reports_cause_from_status_file(copy_test_data, monkeypatch):
    """Test that ARC's errors text and incomplete job types reach the unconverged species line"""
    status = {'imipramine_ol_2_ket_5': {'job_types': {'opt': True, 'freq': False, 'sp': True},
                                        'paths': {'geo': '', 'freq': '', 'sp': '', 'composite': ''},
                                        'conformers': '', 'isomorphism': '', 'convergence': False,
                                        'restart': '', 'info': '', 'warnings': '',
                                        'errors': 'Error: ESS troubleshooting attempts exhausted for '
                                                  'imipramine_ol_2_ket_5 freq; '}}
    messages = run_process_arc_and_capture_log(copy_test_data, monkeypatch, status_content=yaml.safe_dump(status))
    line = unconverged_species_line(messages)
    assert 'failure cause: ARC errors: Error: ESS troubleshooting attempts exhausted for ' \
           'imipramine_ol_2_ket_5 freq; incomplete job types: freq' in line


JUDGED, OTHER = 's0_CH4O', 's1_C2H6'
JUDGED_SMILES, OTHER_SMILES = 'CO', 'CC'
MISMATCH = {'aec_method_mismatch': {'sp_method': 'gfn2', 'aec_method': 'cbs-qb3'}}
UNVERIFIED = {'conformer_verified': False, 'conformer_verified_cause': 'the opt job of conformer 3 failed'}
PENDING_CHANGE = {'conformer_change_pending': 1}


def arc_thermo_record(label: str, **fields) -> dict:
    """Return one record of the ``species`` list of ARC's ``output.yml``, without a mark unless given in ``fields``."""
    return {'label': label, 'aec_method_mismatch': None, 'conformer_verified': True, 'conformer_verified_cause': None,
            'conformer_change_pending': None, 'statmech_failure': None, **fields}


def write_thermo_library(path: str, entries: dict[str, str], h298: dict[str, float] | None = None):
    """Write an RMG thermo library with one entry per label, from a {label: SMILES} table and, if given, one of H298."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    library = Library(name='lib', longDesc='levels of theory')
    for i, (label, smiles) in enumerate(entries.items()):
        library.entries.append(Entry(index=i + 1, label=label, molecule=Molecule(smiles=smiles).to_adjacency_list(),
                                     thermo=ThermoData(Tdata=([300.0, 1000.0], 'K'), Cpdata=([3.0, 10.0], 'cal/(mol*K)'),
                                                       H298=((h298 or dict()).get(label, -20.0 - i), 'kcal/mol'),
                                                       S298=(50.0, 'cal/(mol*K)'))))
    with open(path, 'w') as f:
        f.write(write_library_to_string(library))


def read_thermo_library(path: str) -> dict[str, str]:
    """Return the text of each entry of an RMG thermo library by its label."""
    with open(path) as f:
        return {entry.label: repr(entry) for entry in parse_rmg_library(f.read()).entries}


def write_arc_thermo_run(t3: T3, records: list[dict] | None, entries: dict[str, str]):
    """
    Write the three files of an ARC run in which the jobs of every species of ``t3`` ended well.

    Args:
        t3 (T3): The T3 object, with its species and paths set.
        records (list[dict] | None): The ``species`` list of ARC's ``output.yml``; ``None`` leaves the file out.
        entries (dict[str, str]): The {label: SMILES} table of ARC's thermo library; an empty one leaves the file out.
    """
    os.makedirs(os.path.join(t3.paths['ARC'], 'output'), exist_ok=True)
    save_yaml_file(path=t3.paths['ARC info'],
                   content={'species': [{'label': species.qm_label, 'success': True} for species in t3.species.values()],
                            'reactions': []})
    if records is not None:
        save_yaml_file(path=os.path.join(t3.paths['ARC'], 'output', 'output.yml'), content={'species': records})
    if entries:
        write_thermo_library(path=t3.paths['ARC thermo lib'], entries=entries)


def open_thermo_project(project_directory, iteration: int = 1) -> T3:
    """Return a T3 object whose shared library is a folder in its project directory."""
    t3 = run_minimal(project_directory=str(project_directory), iteration=iteration)
    t3.t3['options']['external_library_path'] = os.path.join(str(project_directory), 'shared')
    t3.t3['options']['shared_library_name'] = 'shared_lib'
    t3.set_paths()
    return t3


def build_thermo_run(tmp_path, records: list[dict] | None, entries: dict[str, str], **judged_kwargs) -> T3:
    """
    Return a T3 object with two species that ARC computed: the judged one, and one that is always as it should be.

    Args:
        tmp_path: The project directory.
        records (list[dict] | None): See ``write_arc_thermo_run``.
        entries (dict[str, str]): See ``write_arc_thermo_run``.
        **judged_kwargs: Arguments of the judged species that differ from the default ones.
    """
    t3 = open_thermo_project(tmp_path)
    defaults = {'thermo_method': 'GAV', 'reasons': ['(i 1) All core species']}
    t3.species = {0: T3Species(label='CH3OH', key=0, qm_label=JUDGED, smiles=JUDGED_SMILES, **{**defaults, **judged_kwargs}),
                  1: T3Species(label='C2H6', key=1, qm_label=OTHER, smiles=OTHER_SMILES, **defaults)}
    write_arc_thermo_run(t3, records=records, entries=entries)
    return t3


def read_t3_log(t3: T3) -> str:
    """Return the text of ``t3.log``."""
    with open(t3.logger.log_file) as f:
        return f.read()


def thermo_warnings(t3: T3) -> list[str]:
    """Return the warnings of ``t3.log`` on species whose thermo is not refined."""
    return [line for line in read_t3_log(t3).splitlines() if line.startswith('WARNING: The thermo of species ')]


def assert_other_species_is_refined(t3: T3):
    """Check that the second species is converged, is not warned about, and is in both libraries."""
    assert t3.species[1].t3_status == T3Status.CONVERGED
    assert not any(OTHER in line for line in thermo_warnings(t3))
    assert OTHER in read_thermo_library(t3.paths['T3 thermo lib'])
    assert OTHER in read_thermo_library(t3.paths['shared T3 thermo lib'])


def assert_left_out(t3: T3, *causes: str):
    """Check the state and the one warning of a species that ARC left out of its thermo library."""
    assert t3.species[0].t3_status == T3Status.SKIPPED
    warnings = thermo_warnings(t3)
    assert len(warnings) == 1
    assert warnings[0].startswith(f'WARNING: The thermo of species {JUDGED} is not refined: '
                                  f'ARC left it out of its thermo library (')
    assert warnings[0].endswith('). RMG will use its own estimate.')
    for cause in causes:
        assert cause in warnings[0]


def assert_marked(t3: T3, *causes: str):
    """Check the state and the one warning of a species whose entry ARC marked, and where the entry is."""
    assert t3.species[0].t3_status == T3Status.SKIPPED
    warnings = thermo_warnings(t3)
    assert len(warnings) == 1
    assert warnings[0].startswith(f'WARNING: The thermo of species {JUDGED} is not counted as refined: '
                                  f'ARC marked it in its thermo library (')
    assert warnings[0].endswith("). It is kept in this project's library only, not in the shared library.")
    for cause in causes:
        assert cause in warnings[0]


def test_refined_thermo_left_out_for_a_method_mismatch(tmp_path):
    """Test a species that ARC left out because the energy and the atom energies are of two methods"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **MISMATCH), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_left_out(t3, 'gfn2', 'cbs-qb3')
    assert_other_species_is_refined(t3)


def test_refined_thermo_left_out_for_an_unverified_conformer(tmp_path):
    """Test a species that ARC left out because a lower conformer is known and was not reached"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **UNVERIFIED), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_left_out(t3, 'the opt job of conformer 3 failed')
    assert_other_species_is_refined(t3)


def test_refined_thermo_left_out_for_a_pending_conformer_change(tmp_path):
    """Test a species that ARC left out because a lower conformer was found and never judged"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **PENDING_CHANGE), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_left_out(t3, 'conformer')
    assert_other_species_is_refined(t3)


@pytest.mark.parametrize('mark, cause', [(MISMATCH, 'cbs-qb3'),
                                         (UNVERIFIED, 'the opt job of conformer 3 failed'),
                                         (PENDING_CHANGE, 'conformer')])
def test_refined_thermo_marked_entry_is_not_shared(tmp_path, mark, cause):
    """Test that a marked entry goes to the project's library and not into a new shared library"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **mark), arc_thermo_record(OTHER)],
                          entries={JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_marked(t3, cause)
    assert_other_species_is_refined(t3)
    assert list(read_thermo_library(t3.paths['T3 thermo lib'])) == [JUDGED, OTHER]
    assert list(read_thermo_library(t3.paths['shared T3 thermo lib'])) == [OTHER]


def test_refined_thermo_marked_entry_is_not_appended_to_a_shared_library(tmp_path):
    """Test that a marked entry does not enter an existing shared library, whose entries stay as they are"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **MISMATCH), arc_thermo_record(OTHER)],
                          entries={JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES})
    shared_path = t3.paths['shared T3 thermo lib']
    write_thermo_library(path=shared_path, entries={'C3H8': 'CCC', 'H2O': 'O'})
    before = read_thermo_library(shared_path)
    t3.process_arc_run()
    assert_marked(t3, 'gfn2', 'cbs-qb3')
    assert_other_species_is_refined(t3)
    assert list(read_thermo_library(t3.paths['T3 thermo lib'])) == [JUDGED, OTHER]
    after = read_thermo_library(shared_path)
    assert list(after) == ['C3H8', 'H2O', OTHER]
    assert {label: after[label] for label in before} == before


def test_refined_thermo_left_out_without_a_known_cause(tmp_path):
    """Test a species that is not in ARC's thermo library although ARC recorded nothing about it"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_left_out(t3, '(cause unknown)')
    assert_other_species_is_refined(t3)


# What T3 says if ARC's output has a thermo of null for a species that converged, and no cause.
NO_THERMO_NO_CAUSE = "ARC computed no thermo, cause unknown: ARC's log may name it"


def test_no_thermo_is_told_to_the_user(tmp_path):
    """Test that T3 says that ARC computed no thermo if ARC's output shows it, in the warning and in the stored cause"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, converged=True, thermo=None),
                                             arc_thermo_record(OTHER, converged=True, thermo={'h298_kj_mol': 1.0})],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_left_out(t3, f'({NO_THERMO_NO_CAUSE})')
    assert t3.species[0].status_cause == NO_THERMO_NO_CAUSE
    assert_other_species_is_refined(t3)


def test_no_thermo_is_told_after_a_mark(tmp_path):
    """Test that a mark on the thermo stands before the fact that there is none"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, converged=True, thermo=None, **MISMATCH),
                                             arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    cause = f'the energy and the atom energies are of two methods: gfn2 and cbs-qb3; {NO_THERMO_NO_CAUSE}'
    assert_left_out(t3, f'({cause})')
    assert t3.species[0].status_cause == cause
    assert_other_species_is_refined(t3)


def test_refined_thermo_without_a_library_file(tmp_path):
    """Test an ARC run that left every species out and wrote no thermo library"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **MISMATCH), arc_thermo_record(OTHER, **UNVERIFIED)],
                          entries={})
    t3.process_arc_run()
    assert [species.t3_status for species in t3.species.values()] == [T3Status.SKIPPED, T3Status.SKIPPED]
    warnings = thermo_warnings(t3)
    assert len(warnings) == 2
    assert JUDGED in warnings[0] and 'cbs-qb3' in warnings[0]
    assert OTHER in warnings[1] and 'the opt job of conformer 3 failed' in warnings[1]
    assert not os.path.exists(t3.paths['T3 thermo lib'])
    assert not os.path.exists(t3.paths['shared T3 thermo lib'])
    assert 'ERROR' not in read_t3_log(t3)


def test_refined_thermo_covered_by_an_isomorphic_entry(tmp_path):
    """Test that an unmarked entry of the same structure with another label covers the species"""
    t3 = build_thermo_run(tmp_path,
                          records=[arc_thermo_record('s7_CH4O'), arc_thermo_record(JUDGED), arc_thermo_record(OTHER)],
                          entries={'s7_CH4O': JUDGED_SMILES, OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert t3.species[0].t3_status == T3Status.CONVERGED
    assert thermo_warnings(t3) == []
    assert_other_species_is_refined(t3)


def test_refined_thermo_covered_by_a_marked_isomorphic_entry(tmp_path):
    """Test that the mark of the covering entry counts, also if the entry has the label of another species"""
    t3 = build_thermo_run(tmp_path,
                          records=[arc_thermo_record('s7_CH4O', **MISMATCH), arc_thermo_record(JUDGED),
                                   arc_thermo_record(OTHER)],
                          entries={'s7_CH4O': JUDGED_SMILES, OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert_marked(t3, 'gfn2', 'cbs-qb3')
    assert_other_species_is_refined(t3)
    assert list(read_thermo_library(t3.paths['T3 thermo lib'])) == ['s7_CH4O', OTHER]
    assert list(read_thermo_library(t3.paths['shared T3 thermo lib'])) == [OTHER]


def test_refined_thermo_left_out_species_is_settled(copy_test_data):
    """Test that a species that ARC left out asks for no further iteration and is not queued again"""
    t3 = open_thermo_project(copy_test_data('determine_species'), iteration=2)
    t3.t3['options']['all_core_species'] = True
    assert t3.determine_species_and_reactions_to_calculate() is True
    assert [species.qm_label for species in t3.species.values()] == ['s0_HO', 's1_HO2', 's2_H2O2']
    assert len(t3.qm['species']) == 3

    write_arc_thermo_run(t3,
                         records=[arc_thermo_record('s0_HO', **MISMATCH), arc_thermo_record('s1_HO2'),
                                  arc_thermo_record('s2_H2O2')],
                         entries={'s1_HO2': '[O]O', 's2_H2O2': 'OO'})
    t3.process_arc_run()
    assert [species.t3_status for species in t3.species.values()] == \
        [T3Status.SKIPPED, T3Status.CONVERGED, T3Status.CONVERGED]

    # The same model again: it offers the same three species, each with an estimated thermo.
    assert t3.determine_species_and_reactions_to_calculate() is False
    assert t3.qm['species'] == []
    left_out = next(species for species in t3.rmg_species if species.is_isomorphic(t3.species[0]))
    assert t3.add_species(species=left_out, reasons='again') is None
    assert t3.qm['species'] == []
    assert len(t3.species) == 3
    assert t3.species_requires_refinement(t3.species[0]) is False


def test_refined_thermo_state_survives_a_restart_and_a_redo(tmp_path):
    """Test that the state is stored and restored, and that a second finalization changes nothing"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **MISMATCH), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES})
    t3.process_arc_run()
    t3.dump_species_and_reactions()

    def read_libraries() -> list[bytes]:
        content = list()
        for key in ['T3 thermo lib', 'shared T3 thermo lib']:
            with open(t3.paths[key], 'rb') as f:
                content.append(f.read())
        return content

    libraries = read_libraries()
    restarted = open_thermo_project(tmp_path)
    restarted.species = dict()
    restarted.load_species_and_reactions()
    states = [T3Status.SKIPPED, T3Status.CONVERGED]
    assert [species.t3_status for species in restarted.species.values()] == states

    os.remove(restarted.paths['ARC finalization marker'])
    restarted.process_arc_run()
    assert os.path.isfile(restarted.paths['ARC finalization marker'])
    assert [species.t3_status for species in restarted.species.values()] == states
    assert_left_out(restarted, 'gfn2', 'cbs-qb3')
    assert read_libraries() == libraries


@pytest.mark.parametrize('entries, assert_not_refined', [
    pytest.param({OTHER: OTHER_SMILES}, assert_left_out, id='left out'),
    pytest.param({JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES}, assert_marked, id='marked'),
])
def test_refined_thermo_is_judged_over_a_version_2_marker(tmp_path, entries, assert_not_refined):
    """Test that a species that an older T3 counted as converged is judged, although that T3 left its marker"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **MISMATCH), arc_thermo_record(OTHER)],
                          entries=entries)
    for species in t3.species.values():
        species.t3_status = T3Status.CONVERGED
    # The text is typed out, since a text built from the constant would always be of the present version.
    with open(t3.paths['ARC finalization marker'], 'w') as f:
        f.write('ARC finalization completed (v2) at 2026-12-01T00:00:00\n')
    t3.process_arc_run()
    assert_not_refined(t3, 'gfn2', 'cbs-qb3')
    assert_other_species_is_refined(t3)
    assert list(read_thermo_library(t3.paths['shared T3 thermo lib'])) == [OTHER]
    assert t3.check_arc_finalization_complete() is True


@pytest.mark.parametrize('judged_kwargs', [{'thermo_method': 'Library'},
                                           {'reasons': ['(i 1) no need to compute thermo', 'no need to compute thermo']}])
def test_refined_thermo_not_asked_for(tmp_path, judged_kwargs):
    """Test that a species whose thermo T3 did not ask for is converged without an entry"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED), arc_thermo_record(OTHER)],
                          entries={OTHER: OTHER_SMILES}, **judged_kwargs)
    t3.process_arc_run()
    assert t3.species[0].t3_status == T3Status.CONVERGED
    assert thermo_warnings(t3) == []
    assert_other_species_is_refined(t3)


@pytest.mark.parametrize('records, missing', [
    (None, ['output.yml']),
    ([{'label': JUDGED}, {'label': OTHER}],
     ['output.yml', 'aec_method_mismatch', 'conformer_verified', 'conformer_change_pending'])])
def test_refined_thermo_without_readable_marks(tmp_path, records, missing):
    """Test that T3 goes by the library, and says so once, when ARC's output has no marks to read"""
    t3 = build_thermo_run(tmp_path, records=records, entries={JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert t3.species[0].t3_status == T3Status.CONVERGED
    log = read_t3_log(t3)
    lines = [line for line in log.splitlines() if 'output.yml' in line]
    assert len(lines) == 1
    assert all(name in lines[0] for name in missing)
    assert 'WARNING' not in log
    assert_other_species_is_refined(t3)


@pytest.mark.parametrize('fields', [{'conformer_verified': None},
                                    {'statmech_failure': {'step': 'kinetics', 'cause': 'the TS failed'}}])
def test_refined_thermo_no_mark(tmp_path, fields):
    """Test fields that say nothing about the thermo of a species"""
    t3 = build_thermo_run(tmp_path, records=[arc_thermo_record(JUDGED, **fields), arc_thermo_record(OTHER)],
                          entries={JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES})
    t3.process_arc_run()
    assert t3.species[0].t3_status == T3Status.CONVERGED
    assert thermo_warnings(t3) == []
    assert_other_species_is_refined(t3)
    assert JUDGED in read_thermo_library(t3.paths['shared T3 thermo lib'])


# A species that ARC computes in two iterations of one project. The two values and the two marks differ, so that a test
# can tell from which run a value or a cause is.
FIRST_VALUE, SECOND_VALUE, OTHER_VALUE = -11.0, -22.0, -5.0
RESULT_MARKS = {1: MISMATCH, 2: UNVERIFIED}
MARK_CAUSES = {1: 'the energy and the atom energies are of two methods: gfn2 and cbs-qb3',
               2: 'a lower conformer is known and was not reached: the opt job of conformer 3 failed'}
MARKED_CAUSES = {run: f"ARC marked its thermo, which is in this project's library: {cause}"
                 for run, cause in MARK_CAUSES.items()}
OTHER_LABEL = 's7_CH4O'


def write_thermo_result(t3: T3, result: str, entry_label: str = JUDGED):
    """
    Write the files of the ARC run of the present iteration, 1 or 2, which computed the judged species and the other one.
    The other species always has a clean value, a new one in each iteration.

    Args:
        t3 (T3): The T3 object, with its species, iteration and paths set.
        result (str): What ARC has for the judged species: 'clean', 'marked' (an entry with a mark), 'left out' (no
                      entry, for a mark) or 'failed' (no success and no entry).
        entry_label (str): The label of the judged species in ARC's thermo library and of its record with the mark.
    """
    mark = RESULT_MARKS[t3.iteration] if result in ('marked', 'left out') else dict()
    records = [arc_thermo_record(label, **(mark if label == entry_label else dict()))
               for label in dict.fromkeys([entry_label, JUDGED, OTHER])]
    write_arc_thermo_run(t3, records=records, entries={})
    judged_entry = {entry_label: JUDGED_SMILES} if result in ('clean', 'marked') else dict()
    write_thermo_library(path=t3.paths['ARC thermo lib'], entries={**judged_entry, OTHER: OTHER_SMILES},
                         h298={entry_label: FIRST_VALUE if t3.iteration == 1 else SECOND_VALUE,
                               OTHER: OTHER_VALUE - t3.iteration + 1})
    if result == 'failed':
        info = read_yaml_file(t3.paths['ARC info'])
        info['species'][0]['success'] = False
        save_yaml_file(path=t3.paths['ARC info'], content=info)
        save_yaml_file(path=t3.paths['ARC status'],
                       content={JUDGED: {'job_types': {'opt': False}, 'errors': f'no luck in iteration {t3.iteration}'}})


def take_first_result(tmp_path, result: str, entry_label: str = JUDGED, **judged_kwargs) -> T3:
    """Return a T3 object that took a first result for the judged species, and that is now in iteration 2."""
    t3 = build_thermo_run(tmp_path, records=None, entries={}, **judged_kwargs)
    write_thermo_result(t3, result, entry_label=entry_label)
    t3.process_arc_run()
    t3.iteration = 2
    t3.set_paths()
    return t3


def read_values(path: str) -> dict[str, float]:
    """Return H298 of each entry of a thermo library by its label, in the order of the file; empty without a file."""
    if not os.path.isfile(path):
        return dict()
    with open(path) as f:
        return {entry.label: entry.thermo.H298[0] for entry in parse_rmg_library(f.read()).entries}


def take_results(t3: T3) -> str:
    """Let T3 take the results of the ARC run of the present iteration, and return what it logged meanwhile."""
    log = read_t3_log(t3)
    t3.process_arc_run()
    return read_t3_log(t3)[len(log):]


def lines_on_two_results(log: str) -> list[str]:
    """Return the lines of a log on a species whose thermo is not refined, or that has a value of an earlier iteration."""
    return [line for line in log.splitlines() if line.startswith('WARNING: The thermo of species ') or 'earlier iteration' in line]


REPLACED_LINE = f'The thermo of {JUDGED} takes the place of the value of an earlier iteration, which ARC had marked as not ' \
                f'reliable.'
KEPT_LINE = f'ARC has no reliable thermo of species {JUDGED} this time. Its value of an earlier iteration stays in the ' \
            f'library of this project.'
NOT_IN_LINE = f'WARNING: The thermo of species {JUDGED} is still not refined: the value that ARC computed this time did ' \
              f'not get into the library of this project. The cause from before stays: {MARKED_CAUSES[1]}.'
MARKED_LINE = f'WARNING: The thermo of species {JUDGED} is not counted as refined: ARC marked it in its thermo library ' \
              f"({MARK_CAUSES[2]}). It is kept in this project's library only, not in the shared library."
LEFT_OUT_LINE = f'WARNING: The thermo of species {JUDGED} is not refined: ARC left it out of its thermo library ' \
                f'({MARK_CAUSES[2]}). RMG will use its own estimate.'
RESULTS = ['clean', 'marked', 'left out', 'failed']


@pytest.mark.parametrize('first, second, status, cause, own, shared, lines', [
    pytest.param(*row, id=f'{row[0]} then {row[1]}') for row in [
        ('marked', 'clean', T3Status.CONVERGED, None, SECOND_VALUE, SECOND_VALUE, [REPLACED_LINE]),
        ('marked', 'marked', T3Status.SKIPPED, MARKED_CAUSES[1], FIRST_VALUE, None, [KEPT_LINE]),
        ('marked', 'left out', T3Status.SKIPPED, MARKED_CAUSES[1], FIRST_VALUE, None, [KEPT_LINE]),
        ('marked', 'failed', T3Status.SKIPPED, MARKED_CAUSES[1], FIRST_VALUE, None, [KEPT_LINE]),
        ('clean', 'clean', T3Status.CONVERGED, None, FIRST_VALUE, FIRST_VALUE, []),
        ('clean', 'marked', T3Status.CONVERGED, None, FIRST_VALUE, FIRST_VALUE, [KEPT_LINE]),
        ('clean', 'left out', T3Status.CONVERGED, None, FIRST_VALUE, FIRST_VALUE, [KEPT_LINE]),
        ('clean', 'failed', T3Status.CONVERGED, None, FIRST_VALUE, FIRST_VALUE, [KEPT_LINE]),
        ('left out', 'clean', T3Status.CONVERGED, None, SECOND_VALUE, SECOND_VALUE, []),
        ('left out', 'marked', T3Status.SKIPPED, MARKED_CAUSES[2], SECOND_VALUE, None, [MARKED_LINE]),
        ('failed', 'clean', T3Status.CONVERGED, None, SECOND_VALUE, SECOND_VALUE, []),
        ('failed', 'marked', T3Status.SKIPPED, MARKED_CAUSES[2], SECOND_VALUE, None, [MARKED_LINE]),
    ]])
def test_second_result_state_and_value(tmp_path, first, second, status, cause, own, shared, lines):
    """The state of a species that ARC computed twice agrees with its value in the project's own library."""
    t3 = take_first_result(tmp_path, first)
    write_thermo_result(t3, second)
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (status, cause)
    own_values, shared_values = read_values(t3.paths['T3 thermo lib']), read_values(t3.paths['shared T3 thermo lib'])
    assert (own_values.get(JUDGED), shared_values.get(JUDGED)) == (own, shared)
    assert lines_on_two_results(log) == lines
    failed_lines = [line for line in log.splitlines() if line.startswith(f'0: {JUDGED} ')]
    assert len(failed_lines) == (1 if second == 'failed' else 0)
    assert all('status: Failed' in line and 'no luck in iteration 2' in line for line in failed_lines)
    # The other species of the two runs keeps its first value.
    assert (t3.species[1].t3_status, t3.species[1].status_cause) == (T3Status.CONVERGED, None)
    assert own_values[OTHER] == shared_values[OTHER] == OTHER_VALUE
    assert set(own_values) == {JUDGED, OTHER}


@pytest.mark.parametrize('marked_beside', [False, True], ids=['clean entry alone', 'marked entry of ARC beside it'])
def test_second_result_under_another_label(tmp_path, marked_beside):
    """A clean value takes the place of a marked one of the same structure that has another label."""
    t3 = take_first_result(tmp_path, 'marked', entry_label=OTHER_LABEL)
    assert read_values(t3.paths['T3 thermo lib']) == {OTHER_LABEL: FIRST_VALUE, OTHER: OTHER_VALUE}
    write_thermo_result(t3, 'clean')
    if marked_beside:
        output_path = os.path.join(t3.paths['ARC'], 'output', 'output.yml')
        output = read_yaml_file(output_path)
        output['species'].append(arc_thermo_record(OTHER_LABEL, **UNVERIFIED))
        save_yaml_file(path=output_path, content=output)
        write_thermo_library(path=t3.paths['ARC thermo lib'],
                             entries={OTHER_LABEL: JUDGED_SMILES, JUDGED: JUDGED_SMILES, OTHER: OTHER_SMILES},
                             h298={OTHER_LABEL: -33.0, JUDGED: SECOND_VALUE})
    log = take_results(t3)
    values = read_values(t3.paths['T3 thermo lib'])
    assert values == {JUDGED: SECOND_VALUE, OTHER: OTHER_VALUE}
    assert list(values) == [JUDGED, OTHER]
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.CONVERGED, None)
    assert read_values(t3.paths['shared T3 thermo lib']) == {JUDGED: SECOND_VALUE, OTHER: OTHER_VALUE}
    assert lines_on_two_results(log) == [REPLACED_LINE]


def read_file(path: str) -> bytes | None:
    """Return the content of a file, ``None`` if there is none."""
    if not os.path.isfile(path):
        return None
    with open(path, 'rb') as f:
        return f.read()


@pytest.mark.parametrize('states_were_stored', [True, False], ids=['died before the end marker', 'died before the states'])
@pytest.mark.parametrize('second', RESULTS)
@pytest.mark.parametrize('first', RESULTS)
def test_second_result_taken_twice(tmp_path, first, second, states_were_stored):
    """T3 died after it wrote the libraries of the second run. The next T3 takes the same results, and nothing moves."""
    t3 = take_first_result(tmp_path, first)
    store_path = os.path.join(t3.project_directory, 'species.yml')
    store_before = read_file(store_path)
    write_thermo_result(t3, second)
    take_results(t3)

    def read_all(project: T3) -> tuple:
        return [(species.t3_status, species.status_cause) for species in project.species.values()], \
            read_file(project.paths['T3 thermo lib']), read_file(project.paths['shared T3 thermo lib'])

    after_the_first_time = read_all(t3)
    os.remove(t3.paths['ARC finalization marker'])
    if not states_were_stored:
        with open(store_path, 'wb') as f:
            f.write(store_before)
    restarted = open_thermo_project(tmp_path, iteration=2)
    restarted.species = dict()
    restarted.load_species_and_reactions()
    log = take_results(restarted)
    assert read_all(restarted) == after_the_first_time
    assert read_values(restarted.paths['T3 thermo lib'])[OTHER] == OTHER_VALUE
    has_an_earlier_value = first in ('clean', 'marked') and second != 'clean'
    assert [line for line in lines_on_two_results(log) if 'earlier iteration' in line] == \
        ([KEPT_LINE] if has_an_earlier_value else [])


def test_second_result_after_a_run_that_was_not_asked_for_thermo(tmp_path):
    """A species is converged without an entry if its thermo was not needed. That is no value that could stay."""
    t3 = take_first_result(tmp_path, 'left out', reasons=['(i 1) no need to compute thermo'])
    assert t3.species[0].t3_status == T3Status.CONVERGED
    assert read_values(t3.paths['T3 thermo lib']) == {OTHER: OTHER_VALUE}
    t3.species[0].reasons.append('(i 2) All core species')
    write_thermo_result(t3, 'left out')
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.SKIPPED, MARK_CAUSES[2])
    assert lines_on_two_results(log) == [LEFT_OUT_LINE]


def test_second_result_over_the_end_marker_of_an_older_t3(tmp_path):
    """The states that an older T3 stored with its end marker are those of this same run: ARC's mark counts."""
    t3 = take_first_result(tmp_path, 'clean')
    write_thermo_result(t3, 'marked')
    with open(t3.paths['ARC finalization marker'], 'w') as f:
        f.write('ARC finalization completed (v3) at 2026-12-01T00:00:00\n')
    assert [species.t3_status for species in t3.species.values()] == [T3Status.CONVERGED, T3Status.CONVERGED]
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.SKIPPED, MARKED_CAUSES[2])
    assert lines_on_two_results(log) == [MARKED_LINE]


def test_second_result_of_a_run_whose_mark_was_not_seen(tmp_path):
    """
    An older T3 stored the species as converged and died before its end marker, and ARC marked the thermo in this run.
    The entry in the library is of this same run, so it is no proof of a reliable value.
    """
    t3 = take_first_result(tmp_path, 'failed')
    write_thermo_result(t3, 'marked')
    t3.process_arc_run()
    assert read_values(t3.paths['T3 thermo lib']) == {OTHER: OTHER_VALUE, JUDGED: SECOND_VALUE}
    t3.species[0].t3_status, t3.species[0].status_cause = T3Status.CONVERGED, None
    os.remove(t3.paths['ARC finalization marker'])
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.SKIPPED, MARKED_CAUSES[2])
    assert lines_on_two_results(log) == [MARKED_LINE]


def test_second_result_is_asked_for_as_a_partner_in_a_reaction(tmp_path, monkeypatch):
    """T3 hands ARC a species that was skipped for a mark again, inside a reaction, with its thermo asked for."""
    t3 = take_first_result(tmp_path, 'marked')
    assert t3.species[0].t3_status == T3Status.SKIPPED
    t3.species[0].label = 'CH4O'  # T3 makes the label for ARC, s0_CH4O, from this one.
    r_species = [T3Species(label='OH', smiles='[OH]'), T3Species(label='CH3OH', smiles=JUDGED_SMILES)]
    p_species = [T3Species(label='H2O', smiles='O'), T3Species(label='CH2OH', smiles='[CH2]O')]
    t3.add_reaction(T3Reaction(r_species=r_species, p_species=p_species), reasons='(i 2) the most sensitive reaction')
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    partners = {species.label: species for species in got['reactions'][0].r_species}
    assert partners[JUDGED].compute_thermo is True and partners[JUDGED].include_in_thermo_lib is True
    # ARC computes the reaction from the species on its list only: it is there, once.
    assert [species.label for species in got['species']].count(JUDGED) == 1


def take_the_structure_out_of_arcs_entry(t3: T3):
    """Leave the judged species an entry in ARC's thermo library that has its label and its thermo, but no structure."""
    with open(t3.paths['ARC thermo lib']) as f:
        library = parse_rmg_library(f.read())
    next(entry for entry in library.entries if entry.label == JUDGED).molecule = None
    with open(t3.paths['ARC thermo lib'], 'w') as f:
        f.write(write_library_to_string(library))


def break_the_projects_library(t3: T3):
    """Leave the project a thermo library that cannot be parsed."""
    with open(t3.paths['T3 thermo lib'], 'a') as f:
        f.write('\nentry(\n')


NOT_GETTING_IN = [pytest.param(take_the_structure_out_of_arcs_entry, id='no structure'),
                  pytest.param(break_the_projects_library, id='own library cannot be parsed')]


@pytest.mark.parametrize('damage', NOT_GETTING_IN)
def test_second_result_that_does_not_get_in(tmp_path, damage):
    """A species is not converged by a clean value that did not get into the project's own library."""
    t3 = take_first_result(tmp_path, 'marked')
    write_thermo_result(t3, 'clean')
    damage(t3)
    library = read_file(t3.paths['T3 thermo lib'])
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.SKIPPED, MARKED_CAUSES[1])
    assert lines_on_two_results(log) == [NOT_IN_LINE]
    assert read_file(t3.paths['T3 thermo lib']) == library


@pytest.mark.parametrize('second, damage, stands', [
    pytest.param('clean', None, False, id='marked then clean'),
    pytest.param('marked', None, True, id='marked then marked'),
    pytest.param('left out', None, True, id='marked then left out'),
    pytest.param('failed', None, True, id='marked then failed'),
    pytest.param('clean', take_the_structure_out_of_arcs_entry, True, id='no structure'),
    pytest.param('clean', break_the_projects_library, True, id='own library cannot be parsed'),
])
def test_second_result_in_the_end_report(tmp_path, second, damage, stands):
    """T3 ends with a report that calls no species converged while its marked value stands in the project's library."""
    t3 = take_first_result(tmp_path, 'marked')
    write_thermo_result(t3, second)
    if damage is not None:
        damage(t3)
    take_results(t3)
    log = read_t3_log(t3)
    t3.logger.log_species_summary(species_dict=t3.species)
    t3.logger.log_refinement_outcome(species_dict=t3.species, reactions_dict=t3.reactions)
    report = [line for line in read_t3_log(t3)[len(log):].splitlines() if line]
    state = 'Skipped' if stands else 'Converged'
    outcome = ['Not refined (1); RMG uses its own estimate unless the cause says otherwise:',
               f'{JUDGED} (status: Skipped, cause: {MARKED_CAUSES[1]})'] if stands else \
        ['All 2 species and 0 reactions that T3 asked for were refined.']
    assert report == ['Species Summary:', '----------------', f'0: {JUDGED} "CO" (status: {state})',
                      f'1: {OTHER} "CC" (status: Converged)', *outcome]
    # What the report says is true of the library.
    marked_value_stands = f'H298=({FIRST_VALUE}, ' in read_file(t3.paths['T3 thermo lib']).decode()
    assert marked_value_stands is stands


# Two ways to a species that is converged while a value that ARC marked, or may have marked, stands in the project's library.
NOT_ASKED_FOR = {'thermo of a library': {'thermo_method': 'Library'},
                 'no need of thermo': {'reasons': ['(i 1) no need to compute thermo']}}
FAILED_BEFORE_LINE = f'The thermo of {JUDGED} takes the place of the value of an earlier iteration. T3 had stored this species ' \
                     f'as failed, so it is not known whether ARC had marked that value.'


def not_wanted_line(run: int, entry_label: str = JUDGED) -> str:
    """Return the line of the log on a marked value that T3 did not ask for, by the ARC run that gave it."""
    return f'ARC marked the thermo of {entry_label} as not reliable ({MARK_CAUSES[run]}). T3 did not ask for it, and leaves it ' \
           f'out of its libraries.'


def take_first_result_as_an_older_t3(tmp_path, result: str) -> T3:
    """Take a first result, and store the species as failed although it may have a value, as an older T3 did."""
    t3 = take_first_result(tmp_path, result)
    t3.species[0].t3_status, t3.species[0].status_cause = T3Status.FAILED, 'the jobs of an older T3'
    return t3


@pytest.mark.parametrize('entry_label', [JUDGED, OTHER_LABEL], ids=['own label', 'another label'])
@pytest.mark.parametrize('judged_kwargs', NOT_ASKED_FOR.values(), ids=NOT_ASKED_FOR.keys())
@pytest.mark.parametrize('results, value', [
    pytest.param(results, value, id=' then '.join(results)) for results, value in [
        (['marked'], None),
        (['clean'], FIRST_VALUE),
        (['left out'], None),
        (['left out', 'marked'], None),
        (['clean', 'marked'], FIRST_VALUE),
        (['marked', 'clean'], SECOND_VALUE),
    ]])
def test_marked_value_that_nobody_asked_for(tmp_path, results, value, judged_kwargs, entry_label):
    """A marked value of a species whose thermo T3 did not ask for gets into no library, and a clean one into both."""
    t3 = take_first_result(tmp_path, results[0], entry_label=entry_label, **judged_kwargs)
    if len(results) == 2:
        write_thermo_result(t3, results[1], entry_label=entry_label)
        t3.process_arc_run()
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.CONVERGED, None)
    values = {OTHER: OTHER_VALUE} if value is None else {entry_label: value, OTHER: OTHER_VALUE}
    assert read_values(t3.paths['T3 thermo lib']) == values
    assert read_values(t3.paths['shared T3 thermo lib']) == values
    assert [line for line in read_t3_log(t3).splitlines() if line.startswith('ARC marked the thermo of ')] == \
        [not_wanted_line(run, entry_label) for run, result in enumerate(results, start=1) if result == 'marked']
    assert thermo_warnings(t3) == []


@pytest.mark.parametrize('first, second, status, cause, own, shared, lines', [
    pytest.param(*row, id=f'{row[0]} then {row[1]}') for row in [
        ('marked', 'clean', T3Status.CONVERGED, None, SECOND_VALUE, SECOND_VALUE, [FAILED_BEFORE_LINE]),
        ('marked', 'marked', T3Status.SKIPPED, MARKED_CAUSES[2], FIRST_VALUE, None, [MARKED_LINE]),
        ('marked', 'left out', T3Status.SKIPPED, MARK_CAUSES[2], FIRST_VALUE, None, [LEFT_OUT_LINE]),
        ('marked', 'failed', T3Status.FAILED, 'no luck in iteration 2', FIRST_VALUE, None, []),
        ('clean', 'clean', T3Status.CONVERGED, None, SECOND_VALUE, FIRST_VALUE, [FAILED_BEFORE_LINE]),
        ('clean', 'marked', T3Status.SKIPPED, MARKED_CAUSES[2], FIRST_VALUE, FIRST_VALUE, [MARKED_LINE]),
        ('clean', 'left out', T3Status.SKIPPED, MARK_CAUSES[2], FIRST_VALUE, FIRST_VALUE, [LEFT_OUT_LINE]),
        ('clean', 'failed', T3Status.FAILED, 'no luck in iteration 2', FIRST_VALUE, FIRST_VALUE, []),
    ]])
def test_marked_value_of_a_species_that_an_older_t3_stored_as_failed(tmp_path, first, second, status, cause, own, shared, lines):
    """A clean value takes the place of the old one, of which T3 does not know whether ARC marked it. No other result does."""
    t3 = take_first_result_as_an_older_t3(tmp_path, first)
    write_thermo_result(t3, second)
    log = take_results(t3)
    assert t3.species[0].t3_status == status
    if second == 'failed':
        assert cause in t3.species[0].status_cause
    else:
        assert t3.species[0].status_cause == cause
    with open(t3.paths['T3 thermo lib']) as f:
        entries = parse_rmg_library(f.read()).entries
    assert [(entry.index, entry.label, entry.thermo.H298[0]) for entry in entries] == [(1, JUDGED, own), (2, OTHER, OTHER_VALUE)]
    assert read_values(t3.paths['shared T3 thermo lib']) == \
        ({OTHER: OTHER_VALUE} if shared is None else {JUDGED: shared, OTHER: OTHER_VALUE})
    assert lines_on_two_results(log) == lines


@pytest.mark.parametrize('first', ['marked', 'clean'])
@pytest.mark.parametrize('damage', NOT_GETTING_IN)
def test_review_a_failed_species_whose_new_value_does_not_get_in(tmp_path, damage, first):
    """The old value still stands in the project's library, so the species is failed as before, and T3 says so."""
    t3 = take_first_result_as_an_older_t3(tmp_path, first)
    write_thermo_result(t3, 'clean')
    damage(t3)
    library = read_file(t3.paths['T3 thermo lib'])
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.FAILED, 'the jobs of an older T3')
    assert lines_on_two_results(log) == [NOT_IN_LINE.replace(MARKED_CAUSES[1], 'the jobs of an older T3')]
    assert read_file(t3.paths['T3 thermo lib']) == library


@pytest.mark.parametrize('judged_kwargs', NOT_ASKED_FOR.values(), ids=NOT_ASKED_FOR.keys())
def test_review_a_failed_species_whose_thermo_nobody_asked_for(tmp_path, judged_kwargs):
    """ARC computes it this time and has no entry of it. No value was asked for, so none is missing."""
    t3 = take_first_result(tmp_path, 'failed', **judged_kwargs)
    assert t3.species[0].t3_status == T3Status.FAILED
    write_thermo_result(t3, 'left out')
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.CONVERGED, None)
    assert lines_on_two_results(log) == []


def test_review_a_failed_species_whose_new_value_gets_in(tmp_path):
    """The new value stands in the project's library, so the species is converged."""
    t3 = take_first_result_as_an_older_t3(tmp_path, 'marked')
    assert read_values(t3.paths['T3 thermo lib'])[JUDGED] == FIRST_VALUE
    write_thermo_result(t3, 'clean')
    log = take_results(t3)
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.CONVERGED, None)
    assert read_values(t3.paths['T3 thermo lib']) == {JUDGED: SECOND_VALUE, OTHER: OTHER_VALUE}
    assert lines_on_two_results(log) == [FAILED_BEFORE_LINE]


def test_marked_value_that_covers_two_species(tmp_path):
    """
    One marked value covers two species, and T3 asked for the thermo of one. It does not replace a clean value.
    The second species is put into the store by hand, since no way is known by which T3 makes one.
    """
    t3 = take_first_result(tmp_path, 'clean')
    t3.species[2] = T3Species(label='methanol', key=2, qm_label='s2_CH4O', smiles=JUDGED_SMILES,
                              thermo_method='Library', reasons=['(i 1) a partner in a reaction'])
    t3.species[2].t3_status, t3.species[2].status_cause = T3Status.FAILED, 'no luck in iteration 1'
    write_thermo_result(t3, 'marked')
    t3.process_arc_run()
    assert read_values(t3.paths['T3 thermo lib']) == {JUDGED: FIRST_VALUE, OTHER: OTHER_VALUE}
    states = [(species.t3_status, species.status_cause) for species in t3.species.values()]
    assert states == [(T3Status.CONVERGED, None)] * 3


@pytest.mark.parametrize('states_were_stored', [True, False], ids=['died before the end marker', 'died before the states'])
@pytest.mark.parametrize('way, first, second', [
    *[pytest.param(way, 'left out', second, id=f'{way}, {second}') for way in NOT_ASKED_FOR for second in RESULTS[:3]],
    *[pytest.param(None, first, second, id=f'{first}, stored as failed, {second}') for first in RESULTS[:2] for second in RESULTS],
])
def test_marked_value_taken_twice(tmp_path, way, first, second, states_were_stored):
    """T3 died after it wrote the libraries. The next T3 takes the same results, and no state and no value moves."""
    t3 = take_first_result(tmp_path, first, **NOT_ASKED_FOR[way]) if way is not None else \
        take_first_result_as_an_older_t3(tmp_path, first)
    t3.dump_species_and_reactions()
    store_path = os.path.join(t3.project_directory, 'species.yml')
    store_before = read_file(store_path)
    write_thermo_result(t3, second)
    take_results(t3)

    def read_all(project: T3) -> tuple:
        return [(species.t3_status, species.status_cause) for species in project.species.values()], \
            read_file(project.paths['T3 thermo lib']), read_file(project.paths['shared T3 thermo lib'])

    after_the_first_time = read_all(t3)
    stands = read_values(t3.paths['T3 thermo lib']).get(JUDGED)
    if second == 'clean':
        assert stands == SECOND_VALUE
    else:
        assert stands == (None if way is not None else FIRST_VALUE)
    os.remove(t3.paths['ARC finalization marker'])
    if not states_were_stored:
        with open(store_path, 'wb') as f:
            f.write(store_before)
    restarted = open_thermo_project(tmp_path, iteration=2)
    restarted.species = dict()
    restarted.load_species_and_reactions()
    log = take_results(restarted)
    assert read_all(restarted) == after_the_first_time
    assert 'takes the place' not in log


@pytest.mark.parametrize('nobody_asked', [True, False], ids=['nobody asked for it', 'stored as failed'])
def test_marked_value_in_the_end_report(tmp_path, nobody_asked):
    """The report at the end calls the species converged, and the marked value of its first result is in no library."""
    if nobody_asked:
        t3, values = take_first_result(tmp_path, 'marked', thermo_method='Library'), {OTHER: OTHER_VALUE}
    else:
        t3, values = take_first_result_as_an_older_t3(tmp_path, 'marked'), {JUDGED: SECOND_VALUE, OTHER: OTHER_VALUE}
        write_thermo_result(t3, 'clean')
        t3.process_arc_run()
    log = read_t3_log(t3)
    t3.logger.log_species_summary(species_dict=t3.species)
    t3.logger.log_refinement_outcome(species_dict=t3.species, reactions_dict=t3.reactions)
    assert [line for line in read_t3_log(t3)[len(log):].splitlines() if line] == \
        ['Species Summary:', '----------------', f'0: {JUDGED} "CO" (status: Converged)', f'1: {OTHER} "CC" (status: Converged)',
         'All 2 species and 0 reactions that T3 asked for were refined.']
    assert read_values(t3.paths['T3 thermo lib']) == read_values(t3.paths['shared T3 thermo lib']) == values


def test_get_current_rmg_tol(minimal_project_directory):
    """Test getting the correct RMG tolerances"""
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.rmg['model']['core_tolerance'] = [0.1, 0.05, 0.01, 0.001]
    t3.iteration = 1
    assert t3.get_current_rmg_tol() == 0.1
    t3.iteration = 2
    assert t3.get_current_rmg_tol() == 0.05
    t3.iteration = 3
    assert t3.get_current_rmg_tol() == 0.01
    t3.iteration = 4
    assert t3.get_current_rmg_tol() == 0.001
    t3.iteration = 5
    assert t3.get_current_rmg_tol() == 0.001
    t3.iteration = 6
    assert t3.get_current_rmg_tol() == 0.001
    t3.iteration = 238
    assert t3.get_current_rmg_tol() == 0.001


def test_run_rmg(minimal_project_directory):
    """Test the ability to run RMG from T3"""
    try:
        t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
        t3.rmg['rmg_execution_type'] = 'incore'
        write_rmg_input_file(
            rmg=t3.rmg,
            t3=t3.t3,
            iteration=t3.iteration,
            path=t3.paths['RMG input'],
            walltime=t3.t3['options']['max_RMG_walltime'],
        )
        t3.run_rmg()
        with open(t3.paths['RMG input']) as f:
            lines = f.readlines()
        for line in ["    thermoLibraries=['primaryThermoLibrary'],\n",
                     "simulator(atol=1e-16, rtol=1e-08)\n",
                     ]:
            assert line in lines
        with open(t3.paths['RMG log']) as f:
            lines = f.readlines()
        for line in ["    thermoLibraries=['primaryThermoLibrary'],\n",
                     "simulator(atol=1e-16, rtol=1e-08)\n",
                     "MODEL GENERATION COMPLETED\n",
                     ]:
            assert line in lines
        assert os.path.isfile(t3.paths['chem annotated'])
        assert os.path.isfile(t3.paths['species dict'])
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)


def test_determine_species_to_calculate(copy_test_data):
    """Test determining the species to be calculated"""

    t3 = run_minimal(project_directory=copy_test_data('determine_species'))

    # 1. no calculations required
    t3.iteration = 1
    t3.set_paths()
    t3.t3['options']['all_core_species'] = True
    additional_calcs_required = t3.determine_species_and_reactions_to_calculate()
    assert not additional_calcs_required

    # 2. All core species
    t3.iteration = 2
    t3.set_paths()
    t3.t3['options']['all_core_species'] = True
    additional_calcs_required = t3.determine_species_and_reactions_to_calculate()
    assert additional_calcs_required
    assert len(list(t3.species.keys())) == 3
    assert all([species.reasons == ['(i 2) All core species'] for species in t3.species.values()])
    assert all([species.label in ['OH[4]', 'HO2[6]', 'H2O2[9]'] for species in t3.species.values()])
    print([species.qm_label for species in t3.species.values()])
    assert all([species.qm_label in ['s0_HO', 's1_HO2', 's2_H2O2'] for species in t3.species.values()])

    # 3. collision violators
    t3.iteration = 3
    t3.set_paths()
    t3.species = dict()
    t3.t3['options']['all_core_species'] = False
    t3.t3['options']['collision_violators_thermo'] = True
    additional_calcs_required = t3.determine_species_and_reactions_to_calculate()
    assert additional_calcs_required
    assert len(list(t3.species.keys())) == 38
    assert all(['Species participates in collision rate violating reaction:' in species.reasons[0]
                or 'Participates in a reaction for which a rate coefficient is computed' in species.reasons[0]
                for species in t3.species.values() if species.label not in ['H', 'OH']])

    # 4. SA observables
    # Species labels are legalized by ARC: '(' → '[', ')' → ']'
    # Reason strings retain the original RMG format from the collision violators file.
    assert t3.species[0].label == 'H[3]'
    assert t3.species[0].reasons == \
           ['(i 3) Participates in a reaction for which a rate coefficient is computed.']
    assert t3.species[3].label == 'C7H13[920]'
    assert t3.species[3].reasons == \
           ['(i 3) Species participates in collision rate violating reaction: H(3)+C7H13(920)=C7H14(323)']
    assert t3.species[10].label == 'C6H8[2027]'
    assert t3.species[10].reasons == \
           ['(i 3) Species participates in collision rate violating reaction: C6H8(2027)=C2H4(21)+C4H4(2531)']


def test_reaction_requires_refinement(copy_test_data):
    """Test properly identifying the kinetic comment of a reaction to determine whether it requires refinement"""
    t3 = run_minimal(project_directory=copy_test_data('determine_reactions'),
                     iteration=1,
                     set_paths=True,
                     )
    reactions = t3.load_species_and_reactions_from_yaml_file()[1]

    # Reaction list indices are 0-based after deduplicating DUPLICATE entries.
    # Chemkin DUPLICATE reactions share an equation; only the first is kept.
    assert reactions[24].kinetics_method.value == 'Library'
    assert reactions[24].kinetics_source == 'JetSurF2.0'
    assert reactions[24].kinetics_comment.strip() == """Reaction index: Chemkin #30; RMG #4278
Library reaction: JetSurF2.0
Flux pairs: PC4H9(191), C4H8(197); CH3(23), CH4(31);"""

    assert reactions[67].kinetics_method.value == 'Library'
    assert reactions[67].kinetics_source == 'JetSurF2.0'
    assert reactions[67].kinetics_comment.strip() == """Reaction index: Chemkin #76; RMG #4237
Library reaction: JetSurF2.0
Flux pairs: IC3H7(102), C3H6(104); H(2), H2(4);"""

    assert reactions[102].kinetics_method.value == 'Rate Rules'
    assert reactions[102].kinetics_source == 'Disproportionation'
    comment_102 = '\n'.join(line.rstrip() for line in reactions[102].kinetics_comment.strip().splitlines())
    assert comment_102 == """Reaction index: Chemkin #114; RMG #6134
Template reaction: Disproportionation
Flux pairs: S(842), fuel(1); C2H5(52), C2H4(22);
Estimated from node Root_N-4R->H_4CNOS-u1_N-1R!H->O_N-4CNOS->O_Ext-4CNS-R_N-Sp-5R!H#4CCCNNNSSS_N-2R!H->S_N-5R!H->O_Sp-5CS-4CCNSS_Ext-4CNS-R
Multiplied by reaction path degeneracy 3.0"""

    assert reactions[126].kinetics_method.value == 'Library'
    assert reactions[126].kinetics_source == 'JetSurF2.0'
    assert reactions[126].kinetics_comment.strip() == """Reaction index: Chemkin #141; RMG #4977
Library reaction: JetSurF2.0
Flux pairs: fuel(1), S(838); H(2), H2(4);"""

    assert reactions[146].kinetics_method.value == 'Library'
    assert reactions[146].kinetics_source == 'JetSurF2.0'
    assert reactions[146].kinetics_comment.strip() == """Reaction index: Chemkin #163; RMG #4413
Library reaction: JetSurF2.0
Flux pairs: C5H11(428), C5H10(431); H(2), H2(4);"""


def test_reaction_requires_refinement_characterization(copy_test_data):
    """
    Characterize the behavior of ``T3.reaction_requires_refinement``, which delegates to the shared
    ``is_this_reaction_uncertain`` / ``is_this_kinetics_comment_uncertain`` predicate (on top of its
    own dedup gate via ``get_reaction_key``). A reaction is not uncertain if its kinetics method is
    one of Library/Training Set (``CERTAIN_KINETICS_METHODS``; QM/User are deliberately NOT
    method-level short circuits and fall through to comment analysis, like every other method --
    see ``t3.utils.uncertainty``'s module docstring), or if its comment carries a certain
    provenance marker (an exact rate-rule match, a matched training reaction, or a library
    statement) that is not itself wrapped in an "Estimated using ..." qualifier; otherwise it is
    uncertain.
    """
    t3 = run_minimal(project_directory=copy_test_data('determine_reactions'),
                     iteration=1,
                     set_paths=True,
                     )
    reactions = t3.load_species_and_reactions_from_yaml_file()[1]

    # A None reaction returns None.
    assert t3.reaction_requires_refinement(None) is None

    # A library reaction is never uncertain.
    assert reactions[24].kinetics_method.value == 'Library'
    assert t3.reaction_requires_refinement(reactions[24]) is False

    # An exact-match rate-rule reaction is not uncertain.
    assert 'Exact match found for rate rule' in reactions[8].kinetics_comment
    assert t3.reaction_requires_refinement(reactions[8]) is False

    # A "Estimated using template ... for rate rule" comment is uncertain.
    assert 'Estimated using template' in reactions[5].kinetics_comment \
        and 'for rate rule' in reactions[5].kinetics_comment
    assert t3.reaction_requires_refinement(reactions[5]) is True

    # A "Estimated using an average for rate rule" comment is uncertain.
    assert 'Estimated using an average for rate rule' in reactions[82].kinetics_comment
    assert t3.reaction_requires_refinement(reactions[82]) is True

    # A "Matched reaction ... /training" reaction (this reaction IS the matched training reaction)
    # is not uncertain, even though its kinetics method is Rate Rules (not Library/Training Set).
    assert 'Matched reaction' in reactions[44].kinetics_comment \
        and '/training' in reactions[44].kinetics_comment
    assert t3.reaction_requires_refinement(reactions[44]) is False

    # An unseen reaction with an empty kinetics comment is uncertain (permissive default).
    reactions[5].kinetics_comment = ''
    assert t3.reaction_requires_refinement(reactions[5]) is True

    # An already-queued reaction (a non-None reaction key) is not flagged for refinement,
    # regardless of its comment content, since the dedup gate short-circuits it.
    t3.reactions = {0: reactions[82]}
    assert t3.get_reaction_key(reaction=reactions[82]) == 0
    assert t3.reaction_requires_refinement(reactions[82]) is False


def test_determine_species_based_on_sa(copy_test_data):
    """Test determining species to calculate based on sensitivity analysis"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    try:
        t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
        sa_observables = ['H2', 'OH']
        simulate_adapter = simulate_factory(simulate_method=t3.t3['sensitivity']['adapter'],
                                            t3=t3.t3,
                                            rmg=t3.rmg,
                                            paths=t3.paths,
                                            logger=t3.logger,
                                            atol=t3.rmg['model']['atol'],
                                            rtol=t3.rmg['model']['rtol'],
                                            observable_list=sa_observables,
                                            sa_atol=t3.t3['sensitivity']['atol'],
                                            sa_rtol=t3.t3['sensitivity']['rtol'],
                                            )
        simulate_adapter.simulate()
        # return the dictionary containing all SA coefficients for these species
        t3.sa_dict = simulate_adapter.get_sa_coefficients()
        species_keys = t3.determine_species_based_on_sa()
        assert species_keys == [0, 1]
    finally:
        # remove directories created when performing SA
        shutil.rmtree(t3.paths['SA'], ignore_errors=True)
        t3_log = os.path.join(copy_test_data('minimal_data'), 't3.log')
        if os.path.isfile(t3_log):
            os.remove(t3_log)


def test_determine_reactions_based_on_sa_cantera(copy_test_data):
    """Test determining reactions to calculate based on SA using the CanteraConstantTP adapter"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    try:
        t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
        sa_observables = ['H2', 'OH']
        simulate_adapter = simulate_factory(simulate_method='CanteraConstantTP',
                                            t3=t3.t3,
                                            rmg=t3.rmg,
                                            paths=t3.paths,
                                            logger=t3.logger,
                                            atol=t3.rmg['model']['atol'],
                                            rtol=t3.rmg['model']['rtol'],
                                            observable_list=sa_observables,
                                            sa_atol=t3.t3['sensitivity']['atol'],
                                            sa_rtol=t3.t3['sensitivity']['rtol'],
                                            )
        simulate_adapter.simulate()
        t3.sa_dict = simulate_adapter.get_sa_coefficients()
        reaction_keys = t3.determine_reactions_based_on_sa()
        assert isinstance(reaction_keys, list)
        # all returned keys should correspond to reactions stored in t3.reactions
        for key in reaction_keys:
            assert key in t3.reactions
            assert isinstance(t3.reactions[key], T3Reaction)
            assert len(t3.reactions[key].reasons) > 0
    finally:
        shutil.rmtree(t3.paths['SA'], ignore_errors=True)
        t3_log = os.path.join(copy_test_data('minimal_data'), 't3.log')
        if os.path.isfile(t3_log):
            os.remove(t3_log)


def test_generate_flux_diagrams(copy_test_data):
    """_generate_flux_diagrams resolves base-label observables to cantera names and writes a diagram."""
    import shutil
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1, set_paths=True)
    # minimal_data species labels are base labels ('H2','O2','H','OH'); model uses 'H2(1)' etc.
    t3.sa_observables = ['H', 'OH']            # base labels on purpose -> must be mapped
    t3.rmg['reactors'][0]['termination_time'] = (0.001, 's')  # keep the batch integration fast
    t3.t3['options']['generate_flux_diagrams'] = True
    t3.t3['options']['flux_diagrams_with_images'] = True
    t3.t3['options']['flux_diagram_reactors'] = None
    try:
        t3._generate_flux_diagrams()
        pngs = []
        for root, _d, files in os.walk(t3.paths['flux diagrams']):
            pngs += [f for f in files if f.startswith('flux_diagram_') and f.endswith('.png')]
        assert pngs, 'expected at least one flux diagram PNG'
        # image mode drew molecule PNGs
        assert os.path.isdir(os.path.join(t3.paths['flux diagrams'], 'species_images'))
    finally:
        shutil.rmtree(t3.paths['flux diagrams'], ignore_errors=True)


def test_flux_reactor_type(minimal_project_directory):
    """_flux_reactor_type maps the simulate adapter to (reactor_type, energy) or None."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    cases = {
        'CanteraJSR': ('JSR', False),
        'CanteraConstantTP': ('BatchP', False),
        'CanteraConstantHP': ('BatchP', True),
        'CanteraConstantUV': None,
        'CanteraPFR': None,
        'FooAdapter': None,          # unknown adapter -> skip, do not default to BatchP
    }
    for adapter, expected in cases.items():
        t3.t3['sensitivity'] = {'adapter': adapter}
        assert t3._flux_reactor_type() == expected, f'adapter {adapter}'
    # no sensitivity adapter configured -> default gas batch const T P
    t3.t3['sensitivity'] = None
    assert t3._flux_reactor_type() == ('BatchP', False)


def test_select_flux_reactors(minimal_project_directory):
    """_select_flux_reactors resolves 1-based selection to 0-based indices, dropping out-of-range."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.rmg['reactors'] = [{}, {}, {}]  # three reactors; only the count matters here
    t3.t3['options']['flux_diagram_reactors'] = None
    assert t3._select_flux_reactors() == [0]
    t3.t3['options']['flux_diagram_reactors'] = 'all'
    assert t3._select_flux_reactors() == [0, 1, 2]
    t3.t3['options']['flux_diagram_reactors'] = 2
    assert t3._select_flux_reactors() == [1]
    t3.t3['options']['flux_diagram_reactors'] = [1, 3]
    assert t3._select_flux_reactors() == [0, 2]
    t3.t3['options']['flux_diagram_reactors'] = [2, 9]  # 9 is out of range -> dropped
    assert t3._select_flux_reactors() == [1]


def test_execute_generates_flux_for_converged_model(minimal_project_directory):
    """execute() calls _generate_flux_diagrams once more AFTER the T3 loop, on the converged model.

    A regression that dropped the post-loop call would leave the final converged mechanism without a
    flux diagram. Every heavy step (and _generate_flux_diagrams itself) is stubbed; each flux call
    records self.iteration. In-loop calls occur for iterations 1..max_T3_iterations, while the
    post-loop converged-model call fires only after self.iteration is incremented past that bound.
    """
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.t3['sensitivity'] = None                      # skip the (real) SA / simulate block entirely
    t3.t3['options']['max_T3_iterations'] = 1        # one in-loop iteration, then the post-loop RMG
    t3.qm['species'], t3.qm['reactions'] = [], []    # no pre-loop ARC-only iteration
    flux_call_iterations = []
    t3.restart = lambda: (0, False, False)  # (iteration_start, run_rmg_at_start, restart_rmg)
    t3.run_rmg = lambda *a, **k: None
    t3.run_arc = lambda *a, **k: None
    t3.process_arc_run = lambda *a, **k: None
    t3.check_overtime = lambda *a, **k: False
    t3.determine_species_and_reactions_to_calculate = lambda *a, **k: True  # never converge -> reach post-loop RMG
    t3._generate_flux_diagrams = lambda: flux_call_iterations.append(t3.iteration)
    try:
        t3.execute()
    finally:
        shutil.rmtree(minimal_project_directory, ignore_errors=True)
    assert flux_call_iterations, 'expected _generate_flux_diagrams to be called during execute()'
    assert max(flux_call_iterations) > t3.t3['options']['max_T3_iterations'], \
        'expected a post-loop _generate_flux_diagrams call on the converged model'


def test_generate_flux_diagrams_explicit_single_reactor_subfolder(minimal_project_directory):
    """An explicit single-reactor selection writes to a reactor_<n> subfolder, not the generic flux folder.

    With flux_diagram_reactors=2 and two reactors, _select_flux_reactors resolves to the 0-based
    index 1, so the output folder must be '<flux diagrams>/reactor_2' (1-based) rather than the
    generic '<flux diagrams>' folder reserved for the default single-reactor case.
    """
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    t3.t3['options']['generate_flux_diagrams'] = True
    t3.t3['options']['flux_diagrams_with_images'] = False
    t3.t3['options']['flux_diagram_reactors'] = 2                 # explicit -> per-reactor subfolder
    t3.rmg['reactors'] = [dict(t3.rmg['reactors'][0]), dict(t3.rmg['reactors'][0])]  # two reactors
    # Bypass the real cantera name resolution: identity mapping keeps observables/species usable.
    t3._flux_observables = lambda: ['H']
    t3._cantera_name_map = lambda model: (dict(), set(), set())
    t3._resolve_species_name = lambda label, *a, **k: label
    model_path = t3.paths['cantera annotated']
    os.makedirs(os.path.dirname(model_path), exist_ok=True)
    open(model_path, 'w').close()                                # satisfy the os.path.isfile guard
    captured = {}
    with mock.patch('t3.main.fix_cantera'), \
            mock.patch('t3.main.ct.Solution', return_value=object()), \
            mock.patch('t3.main.generate_flux',
                       side_effect=lambda **kw: captured.update(kw)) as mock_generate_flux:
        try:
            t3._generate_flux_diagrams()
        finally:
            shutil.rmtree(t3.paths['iteration'], ignore_errors=True)
    assert mock_generate_flux.call_count == 1
    expected = os.path.join(t3.paths['flux diagrams'], 'reactor_2')
    assert captured['folder_path'] == expected, \
        f"expected explicit-single reactor folder {expected}, got {captured.get('folder_path')}"
    assert captured['folder_path'] != t3.paths['flux diagrams']


def _name_map_model() -> ct.Solution:
    """A model with a label that has its own parenthesis, ``CH2(S)``, and two isomers named ``C2H4O``."""
    names = {'CH2(1)': {'C': 1, 'H': 2}, 'CH2(S)(2)': {'C': 1, 'H': 2},
             'C2H4O(3)': {'C': 2, 'H': 4, 'O': 1}, 'C2H4O(4)': {'C': 2, 'H': 4, 'O': 1}}
    model = {'phases': [{'name': 'gas', 'thermo': 'ideal-gas', 'elements': ['C', 'H', 'O'], 'species': list(names)}],
             'species': [{'name': name, 'composition': composition, 'thermo': {'model': 'constant-cp'}}
                         for name, composition in names.items()]}
    return ct.Solution(yaml=yaml.safe_dump(model))


def test_cantera_name_map_keeps_a_parenthesis_of_the_label(minimal_project_directory):
    """``CH2`` and ``CH2(S)`` are two base names, and each resolves to its own species."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    base_map, ambiguous, full_names = t3._cantera_name_map(_name_map_model())
    assert 'CH2' not in ambiguous
    assert t3._resolve_species_name('CH2', base_map, ambiguous, full_names) == 'CH2(1)'
    assert t3._resolve_species_name('CH2(S)', base_map, ambiguous, full_names) == 'CH2(S)(2)'


def test_cantera_name_map_reports_isomers_as_ambiguous(minimal_project_directory):
    """A base name that two species share does not resolve; a full name does."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    base_map, ambiguous, full_names = t3._cantera_name_map(_name_map_model())
    assert 'C2H4O' in ambiguous
    assert t3._resolve_species_name('C2H4O', base_map, ambiguous, full_names) is None
    assert t3._resolve_species_name('C2H4O(4)', base_map, ambiguous, full_names) == 'C2H4O(4)'


def test_determine_reactions_based_on_sa_rmg(copy_test_data):
    """Test determining reactions to calculate based on SA using the RMGConstantTP adapter"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    try:
        t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
        sa_observables = ['H2', 'OH']
        simulate_adapter = simulate_factory(simulate_method='RMGConstantTP',
                                            t3=t3.t3,
                                            rmg=t3.rmg,
                                            paths=t3.paths,
                                            logger=t3.logger,
                                            atol=t3.rmg['model']['atol'],
                                            rtol=t3.rmg['model']['rtol'],
                                            observable_list=sa_observables,
                                            sa_atol=t3.t3['sensitivity']['atol'],
                                            sa_rtol=t3.t3['sensitivity']['rtol'],
                                            )
        simulate_adapter.simulate()
        t3.sa_dict = simulate_adapter.get_sa_coefficients()
        reaction_keys = t3.determine_reactions_based_on_sa()
        assert isinstance(reaction_keys, list)
        for key in reaction_keys:
            assert key in t3.reactions
            assert isinstance(t3.reactions[key], T3Reaction)
            assert len(t3.reactions[key].reasons) > 0
    finally:
        shutil.rmtree(t3.paths['SA'], ignore_errors=True)
        t3_log = os.path.join(copy_test_data('minimal_data'), 't3.log')
        if os.path.isfile(t3_log):
            os.remove(t3_log)


def test_determine_species_from_pdep_network(copy_test_data):
    """Test determining species from pdep network"""
    t3 = run_minimal(project_directory=copy_test_data('pdep_network'),
                     iteration=1,
                     set_paths=True,
                     )
    try:
        t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
        # focus on reaction 2 in network4_2.py, whose species correspond to the indices below
        # reactants = ['H(34)', 'C4ene(26)'],
        # products = ['C4rad(5)'],
        pdep_rxn = PDepReaction(index=1,
                                reactants=[t3.rmg_species[35],
                                           t3.rmg_species[27]],
                                products=[t3.rmg_species[6]],
                                network=PDepNetwork(index=4))
        pdep_rxns_to_explore = [(pdep_rxn, 2, t3.rmg_species[6].label)]
        species_keys = t3.determine_species_from_pdep_network(pdep_rxns_to_explore=pdep_rxns_to_explore)
        assert len(species_keys) == 1
        shutil.rmtree(t3.paths['PDep SA'], ignore_errors=True)

        # Also test with T3Reaction (the production path)
        t3.species = dict()
        t3_rxn = T3Reaction(
            r_species=[t3.rmg_species[35], t3.rmg_species[27]],
            p_species=[t3.rmg_species[6]],
            is_pressure_dependent=True,
            network=PDepNetwork(index=4),
        )
        pdep_rxns_to_explore = [(t3_rxn, 2, t3.rmg_species[6].label)]
        species_keys = t3.determine_species_from_pdep_network(pdep_rxns_to_explore=pdep_rxns_to_explore)
        assert len(species_keys) == 1
    finally:
        shutil.rmtree(t3.paths['PDep SA'], ignore_errors=True)


@pytest.mark.parametrize('family_name', ['R_Recombination', 'Birad_R_Recombination'])
def test_determine_species_and_reactions_to_calculate_refuses_a_barrierless_channel(tmp_path, monkeypatch, family_name):
    """A barrierless channel must not be queued for a TS search by the legacy iteration path.

    The PES exploration loop asks ``t3.pdep.barrierless.classify_barrierless`` before queueing
    anything; the iteration path reached through ``determine_species_and_reactions_to_calculate``
    did not, queued the channel, and the whole iteration aborted when the TS search inevitably
    failed. This drives that entry point for real -- through ``determine_species_based_on_sa``,
    ``determine_species_from_pdep_network`` and ``queue_pdep_transition_states`` -- and asserts the
    channel is refused with the classifier's own reason, and that the call returns rather than
    aborting.

    Parametrized over the family so this seam is asserted for both ``R_Recombination`` and
    ``Birad_R_Recombination`` (I-008): the fix to ``BARRIERLESS_FAMILIES`` protects two call sites
    -- this one and ``split_qm_candidates`` -- and a classifier fix exercised through only one seam
    would leave the other's behaviour unasserted.
    """
    t3 = build_t3(tmp_path)
    network_file = network_path(t3)
    with open(network_file, 'r') as f:
        network_text = f.read()
    # reaction1/TS1 (CH2(S)(53) + C3rad(4) <=> C4rad(5)) is the channel this fixture's sensitivity
    # data selects and queues. Its family is relabelled to a barrierless one in the tmp_path copy so
    # that the queued channel is one the classifier recognizes: only the family string is
    # fixture-made, a carbene recombining with a radical genuinely has no saddle point. The
    # fixture's other 1,2_Insertion_carbene entry (TS6) is deliberately left alone.
    assert network_text.count('family: 1,2_Insertion_carbene') == 2
    network_text = network_text.replace('family: 1,2_Insertion_carbene', f'family: {family_name}', 1)
    with open(network_file, 'w') as f:
        f.write(network_text)

    # The sensitivity fixture does not carry TS1's two reactant structures; they are built here from
    # the SMILES network4_2.py itself declares for them, so that WITHOUT the gate this channel is
    # fully queueable and the test can only pass because of the gate.
    sa_dict = build_sa_dict(t3)
    sa_dict['structures'] = {**sa_dict['structures'],
                             'CH2(S)(53)': Molecule(smiles='[CH2]').to_adjacency_list(),
                             'C3rad(4)': Molecule(smiles='[CH2]CC').to_adjacency_list(),
                             }
    sa_path = candidate_sa_path(t3, method='CSE')
    os.makedirs(os.path.dirname(sa_path), exist_ok=True)
    save_yaml_file(sa_path, sa_dict)
    write_sa_cache_metadata(sa_path=sa_path,
                            network_path=network_file,
                            network_id=NETWORK_NAME,
                            method='CSE',
                            )

    def _fail_if_called(*args, **kwargs):
        raise AssertionError('run_arkane_job must not be invoked: a valid cached SA is present.')

    monkeypatch.setattr('t3.main.run_arkane_job', _fail_if_called)

    # The fixture's Chemkin model carries no pressure-dependent reaction, and this test is about
    # what the queueing decision does with the network rather than about how the model is loaded,
    # so the loader hands back the real fixture species plus the P-dep reaction pointing at
    # network 4. Everything downstream of it runs for real.
    pdep_reaction = build_pdep_rxns_to_explore(t3)[0][0]
    pdep_reaction.index = 0
    monkeypatch.setattr(t3, 'load_species_and_reactions_from_yaml_file',
                        lambda *args, **kwargs: (t3.rmg_species, [pdep_reaction]))
    t3.sa_dict = {'kinetics': [{'H': {1: np.array([0.5, 0.6])}}], 'thermo': [{'H': dict()}]}

    additional_calcs_required = t3.determine_species_and_reactions_to_calculate()

    assert isinstance(additional_calcs_required, bool), 'the iteration did not complete'
    records = {record.network_ts_label: record for record in t3.pdep_ts_join_records}
    assert 'TS1' in records, 'the barrierless channel never reached the queueing decision'
    assert records['TS1'].status == JOIN_STATUS_NOT_QUEUED
    assert records['TS1'].t3_reaction_key is None
    assert family_name in records['TS1'].reason
    assert 'barrierless' in records['TS1'].reason
    assert not any(record.status == JOIN_STATUS_QUEUED for record in t3.pdep_ts_join_records)


def test_determine_species_based_on_collision_violators(minimal_project_directory, copy_test_data):
    """Test determining species to calculate based on collision rate violating reactions"""
    t3 = run_minimal(project_directory=minimal_project_directory)
    collision_data = copy_test_data('collision_rate_violators')
    t3.paths['RMG coll vio'] = os.path.join(collision_data, 'collision_rate_violators.log')
    t3.paths['cantera annotated'] = os.path.join(collision_data, 'cantera', 'chem_annotated.yaml')
    t3.paths['species dict'] = os.path.join(collision_data, 'species_dictionary.txt')
    t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
    species_to_calc = t3.determine_species_and_reactions_based_on_collision_violators()[0]
    assert len(species_to_calc) == 18
    expected_species_to_calc = [
        'C7H13(920)',
        'C6H9(1933)',
        'C6H8(2025)',
        'C6H9(2035)',
        'C6H8(2027)',
        'S(1752)',
        'S(11767)',
        'S(11972)',
        'S(17233)',
        'S(16488)',
        'S(16530)',
        'S(25139)',
        'S(16448)',
        'S(16972)',
        'S(13229)',
        'C6H8(8657)',
        'S(26357)',
        'S(25149)'
    ]
    expected_numeric_identifiers = [int(re.findall(r'\((\d+)\)', species)[0]) for species in expected_species_to_calc]
    # ARC legalizes '(' → '[', ')' → ']' in species labels
    numeric_identifiers = [int(re.findall(r'[\[\(](\d+)[\]\)]', t3.species[index].label)[0]) for index in species_to_calc]

    # Assert that the numeric identifiers are the same
    # We do this because 'S' is a generic label for a species, and the numeric identifier is what distinguishes them
    assert expected_numeric_identifiers == numeric_identifiers


def test_trsh_rmg_tol(minimal_project_directory):
    """Test troubleshooting the RMG tolerance"""
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.t3['options']['max_T3_iterations'] = 10

    t3.rmg['model']['core_tolerance'] = [0.1, 0.1, 0.001, 0.0001]
    t3.iteration = 1
    t3.trsh_rmg_tol()
    assert t3.rmg['model']['core_tolerance'] == [0.1, 0.05, 0.001, 0.0001]

    t3.rmg['model']['core_tolerance'] = [0.1, 0.1, 0.001, 0.0001]
    t3.iteration = 2
    t3.trsh_rmg_tol()
    assert t3.rmg['model']['core_tolerance'] == [0.1, 0.1, 0.001, 0.0001]

    t3.rmg['model']['core_tolerance'] = [0.1, 0.1, 0.001, 0.0001]
    t3.iteration = 6
    t3.trsh_rmg_tol()
    assert t3.rmg['model']['core_tolerance'] == [0.1, 0.1, 0.001, 0.0001, 0.00005, 0.00005, 0.00005]

    t3.rmg['model']['core_tolerance'] = [0.1, 0.1, 0.001, 0.0001]
    t3.iteration = 12
    t3.trsh_rmg_tol()
    assert t3.rmg['model']['core_tolerance'] == [0.1, 0.1, 0.001, 0.0001]


def test_get_species_key(copy_test_data):
    """Test checking whether a species already exists in self.species and getting its key"""
    t3 = run_minimal(project_directory=copy_test_data('determine_species'),
                     iteration=2,
                     set_paths=True,
                     )
    t3.t3['options']['all_core_species'] = True
    t3.determine_species_and_reactions_to_calculate()

    # 1. by species
    assert t3.get_species_key(species=T3Species(label='OH', smiles='[OH]')) == 0
    assert t3.get_species_key(species=T3Species(label='O2', smiles='O[O]')) == 1
    assert t3.get_species_key(species=T3Species(label='O2', smiles='OO')) == 2
    assert t3.get_species_key(species=T3Species(label='O', smiles='O')) is None

    # 2. by label
    t3.species = {5: T3Species(label='O2', smiles='O[O]', reasons=['reason'], qm_label='s5_O2')}
    key = t3.get_species_key(label='s5_O2')
    assert key == 5
    t3.species = {6: T3Species(label='O2', smiles='O[O]', reasons=['reason'], qm_label='s5_O2')}
    key = t3.get_species_key(label='O2')
    assert key == 6


def test_get_species_key_rmg_label_not_shadowed(copy_test_data):
    """Test that get_species_key with RMG label_type can find species
    whose RMG label differs from their ARC-legalized label."""
    t3 = run_minimal(project_directory=copy_test_data('determine_species'),
                     iteration=2,
                     set_paths=True,
                     )
    # Add a species whose ARC label differs from its RMG label
    spc = T3Species(label='OH(4)', smiles='[OH]', reasons=['test'])
    # ARC legalizes 'OH(4)' to 'OH[4]', so spc.label == 'OH[4]'
    assert spc.label == 'OH[4]'
    t3.species = {0: spc}
    # Searching for 'OH(4)' with RMG label_type should still find the species
    # since the RMG label check should compare against the original RMG label,
    # not the legalized ARC label. Currently line 1113 is unreachable because
    # line 1109 catches all label == t3_species.label matches first.
    # With 'OH(4)' != 'OH[4]' (legalized), the generic check at line 1109 won't match,
    # but RMG check at line 1113 also compares against t3_species.label (the legalized one),
    # so neither will match. This test exposes the bug.
    key = t3.get_species_key(label='OH(4)', label_type='RMG')
    assert key == 0


def test_get_reaction_key_smiles(copy_test_data):
    """Test that get_reaction_key with SMILES label_type finds the right reaction."""
    t3 = run_minimal(project_directory=copy_test_data('determine_species'),
                     iteration=2,
                     set_paths=True,
                     )
    t3.rmg_species, t3.rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
    # Add a reaction to t3.reactions
    rxn = t3.rmg_reactions[0]
    t3.reactions = {0: rxn}
    smiles_label = rxn.get_reaction_smiles_label()
    # get_reaction_key with SMILES label_type should find the reaction and return its key
    key = t3.get_reaction_key(label=smiles_label, label_type='SMILES')
    assert key == 0


def test_paths_shared_lib_with_none_external_path(minimal_project_directory):
    """Test that set_paths doesn't crash when shared_library_name is set
    but external_library_path is None."""
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1)
    t3.t3['options']['shared_library_name'] = 'my_shared_lib'
    t3.t3['options']['external_library_path'] = None
    # This should not raise a TypeError from os.path.join(None, ...)
    try:
        t3.set_paths()
    except TypeError as e:
        if 'expected str' in str(e) or 'NoneType' in str(e):
            raise AssertionError(
                f"set_paths crashed with TypeError when external_library_path is None: {e}"
            )
        raise


def test_load_species_and_reactions_from_yaml_file(copy_test_data):
    """Test loading RMG species and reactions from a Chemkin file"""
    t3 = run_minimal(project_directory=copy_test_data('determine_species'),
                     iteration=2,
                     set_paths=True,
                     )
    rmg_species, rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
    assert len(rmg_species) == 12
    assert len(rmg_reactions) == 17
    assert rmg_species[0].label == 'Ar'
    assert rmg_species[10].label == 'H2O[7]'
    assert 'H(3) + H(3) <=> H2(1)' in str(rmg_reactions[0])
    assert 'OH(4) + H2O2(9) <=> HO2(6) + H2O(7)' in str(rmg_reactions[10])


def test_add_species(copy_test_data):
    """Test adding a species to self.species and to self.qm['species']"""
    t3 = run_minimal(project_directory=copy_test_data('determine_species'),
                     iteration=2,
                     set_paths=True,
                     )
    t3.t3['options']['all_core_species'] = True
    t3.determine_species_and_reactions_to_calculate()
    spc_1 = T3Species(label='OH', smiles='[OH]')
    spc_2 = T3Species(label='hydrazine', smiles='NN')
    spc_3 = T3Species(label='H2', smiles='[H][H]')
    for spc in [spc_1, spc_2, spc_3]:
        spc.thermo = ThermoData()

    assert t3.get_species_key(species=spc_1) == 0
    assert t3.species[0].label == 'OH[4]'
    assert t3.species[0].reasons == ['(i 2) All core species']

    t3.add_species(species=spc_1, reasons='Some other reason')
    assert t3.get_species_key(species=spc_1) == 0
    assert t3.species[0].label == 'OH[4]'
    assert t3.species[0].reasons == ['(i 2) All core species', 'Some other reason']

    assert t3.get_species_key(species=spc_2) is None

    t3.add_species(species=spc_2, reasons=['R1', 'R2'])
    assert t3.get_species_key(species=spc_2) == 3
    assert t3.species[3].label == 'hydrazine'
    assert t3.species[3].reasons == ['R1', 'R2']

    h2_xyz = """H  0.0000000  0.0000000  0.3736550
H  0.0000000  0.0000000 -0.3736550"""
    for i, rmg_species in enumerate(t3.rmg['species']):
        if rmg_species['label'] == 'H2':
            rmg_species['xyz'] = [h2_xyz]
    t3.add_species(species=spc_3, reasons=['R3'])
    assert t3.get_species_key(species=spc_3) == 4
    assert t3.species[4].label == 'H2'
    assert t3.species[4].reasons == ['R3']

    found_h2 = False
    for qm_species in t3.qm['species']:
        if qm_species.label == 's4_H2':
            found_h2 = True
            assert isinstance(qm_species, T3Species)
            assert qm_species.conformers == [{'symbols': ('H', 'H'),
                                              'isotopes': (1, 1),
                                              'coords': ((0.0, 0.0, 0.373655),
                                                         (0.0, 0.0, -0.373655)),
                                              }]
    assert found_h2


def test_add_reaction(copy_test_data):
    """Test adding a reaction to self.reactions and to self.qm['reactions']"""
    t3 = run_minimal(project_directory=copy_test_data('determine_reactions'),
                     iteration=1,
                     set_paths=True,
                     )
    rmg_species, rmg_reactions = t3.load_species_and_reactions_from_yaml_file()

    # Filter for valid/balanced reactions to use in test
    valid_reactions = []
    for r in rmg_reactions:
        # Explicitly skip known invalid reaction from test data
        if "fuel(1)" in r.label:
            continue
        try:
            if r.check_atom_balance(raise_error=False):
                valid_reactions.append(r)
        except Exception:
            pass

    assert len(valid_reactions) > 0, "No valid balanced reactions found in the test dataset!"

    # Use valid reactions for adding
    t3.add_reaction(reaction=valid_reactions[0], reasons='reason 1')
    t3.add_reaction(reaction=valid_reactions[min(100, len(valid_reactions)-1)], reasons='reason 2')
    t3.add_reaction(reaction=valid_reactions[min(14, len(valid_reactions)-1)], reasons=['reason 3a', 'reason 3b'])

    assert t3.get_reaction_key(reaction=valid_reactions[0]) == 0
    # assert t3.reactions[0].rmg_label == 's0_H + s1_CC=CCCC <=> s2_S2XC6H13'
    # The first valid reaction in the filtered set is different
    assert t3.reactions[0].label == valid_reactions[0].label
    assert t3.reactions[0].qm_label == valid_reactions[0].label

    assert isinstance(t3.reactions[0], T3Reaction)
    assert t3.reactions[0].reasons == ['reason 1']
    assert t3.reactions[0].is_converged is False
    assert t3.reactions[0].created_at_iteration == 1

    assert t3.get_reaction_key(reaction=valid_reactions[min(100, len(valid_reactions)-1)]) == 1
    assert isinstance(t3.reactions[1], T3Reaction)
    assert t3.reactions[1].reasons == ['reason 2']
    assert t3.reactions[1].is_converged is False
    assert t3.reactions[1].created_at_iteration == 1

    assert t3.get_reaction_key(reaction=valid_reactions[min(14, len(valid_reactions)-1)]) == 2
    assert isinstance(t3.reactions[2], T3Reaction)
    assert t3.reactions[2].reasons == ['reason 3a', 'reason 3b']
    assert t3.reactions[2].is_converged is False
    assert t3.reactions[2].created_at_iteration == 1

    # check that reactant and product labels of an RMG reaction are set correctly when adding a reaction
    h_species = T3Species(label='H', smiles='[H]', thermo=ThermoData(comment='comment 1'))
    ch4_species = T3Species(label='CH4', smiles='C', thermo=ThermoData(comment='comment 2'))
    ch3_species = T3Species(label='CH3', smiles='[CH3]', thermo=ThermoData(comment='comment 3'))
    h2_species = T3Species(label='H2', smiles='[H][H]', thermo=ThermoData(comment='comment 4'))

    rmg_rxn_1 = T3Reaction(label='H + CH4 <=> CH3 + H2',
                           r_species=[h_species, ch4_species],
                           p_species=[ch3_species, h2_species],
                           kinetics=Arrhenius(A=(1, 'cm^3/(mol*s)'), n=0, Ea=(0, 'kJ/mol'), comment='kinetic comment 0'))
    t3.add_reaction(reaction=rmg_rxn_1, reasons='reason 4')
    assert t3.get_reaction_key(reaction=rmg_rxn_1) == 3
    assert t3.reactions[3].rmg_label == 'H + CH4 <=> CH3 + H2'
    # qm_label is built in the qm-labelled namespace (matching the qm_reaction handed off to ARC),
    # not in the RMG/core namespace that rmg_label/label use.
    assert t3.reactions[3].qm_label == t3.qm['reactions'][-1].label
    assert re.match(r's\d+_H \+ s\d+_CH4 <=> s\d+_CH3 \+ s\d+_H2', t3.reactions[3].qm_label)
    assert isinstance(t3.reactions[3], T3Reaction)
    assert t3.reactions[3].reasons == ['reason 4']
    assert t3.reactions[3].is_converged is False
    assert t3.reactions[3].created_at_iteration == 1


def test_add_reaction_resolves_reactant_product_namespace(copy_test_data):
    """
    Regression test for a reaction whose incoming r_species/p_species labels differ from the
    labels of the already-stored (isomorphic) species (e.g. the formyl radical spelled 'CHO' in
    the Chemkin dictionary vs '[CH]=O' in a pdep network file, both resolving to the same stored
    T3Species by isomorphism). After add_reaction(), reaction.label, reaction.reactants/products
    and reaction.r_species/p_species must all be mutually consistent in the SAME (stored/core)
    namespace, or ARC's check_attributes() raises a ReactionError.
    """
    t3 = T3(project='test_add_reaction_namespace',
           project_directory=copy_test_data('determine_reactions'),
           t3=t3_minimal,
           rmg=rmg_minimal,
           qm=qm_minimal,
           )
    # Pre-populate self.species with the formyl radical under its "core" label.
    cho_core = T3Species(label='CHO', smiles='[CH]=O')
    co_species = T3Species(label='CO', smiles='[C-]#[O+]')
    o2_species = T3Species(label='O2', smiles='[O][O]')
    ho2_species = T3Species(label='HO2', smiles='[O]O')
    t3.add_species(species=cho_core, reasons='seed core species')
    t3.add_species(species=co_species, reasons='seed core species')
    t3.add_species(species=o2_species, reasons='seed core species')
    t3.add_species(species=ho2_species, reasons='seed core species')

    # The incoming reaction uses an isomorphic but differently-spelled label for the formyl
    # radical ('[CH]=O' instead of the already-stored 'CHO'), simulating the pdep-network vs
    # Chemkin-dictionary label mismatch.
    cho_isomorphic = T3Species(label='[CH]=O', smiles='[CH]=O')
    reaction = T3Reaction(label='[CH]=O + O2 <=> CO + HO2',
                          r_species=[cho_isomorphic, o2_species],
                          p_species=[co_species, ho2_species],
                          kinetics=Arrhenius(A=(1, 'cm^3/(mol*s)'), n=0, Ea=(0, 'kJ/mol'), comment='kinetic comment'))
    t3.add_reaction(reaction=reaction, reasons='reason')

    rxn_key = t3.get_reaction_key(reaction=reaction)
    stored_reaction = t3.reactions[rxn_key]

    # label, reactants/products and r_species/p_species must all agree on the same (core) namespace.
    assert set(stored_reaction.reactants) == {spc.label for spc in stored_reaction.r_species}
    assert set(stored_reaction.products) == {spc.label for spc in stored_reaction.p_species}
    stored_reaction.check_attributes()  # must not raise


def test_add_reaction_deduplicates_reactants_products_stoichiometry(copy_test_data):
    """
    Regression test: a reaction with a repeated species on one side (H + HO2 <=> OH + OH) must
    keep reaction.reactants/products deduplicated (no repeated 'OH' entry), while reaction.label
    keeps the full stoichiometry-expanded text ('OH + OH'), and check_attributes() passes.
    """
    t3 = T3(project='test_add_reaction_stoichiometry',
           project_directory=copy_test_data('determine_reactions'),
           t3=t3_minimal,
           rmg=rmg_minimal,
           qm=qm_minimal,
           )
    h_species = T3Species(label='H', smiles='[H]')
    ho2_species = T3Species(label='HO2', smiles='[O]O')
    oh_species_1 = T3Species(label='OH', smiles='[OH]')
    oh_species_2 = T3Species(label='OH', smiles='[OH]')

    reaction = T3Reaction(label='H + HO2 <=> OH + OH',
                          r_species=[h_species, ho2_species],
                          p_species=[oh_species_1, oh_species_2],
                          kinetics=Arrhenius(A=(1, 'cm^3/(mol*s)'), n=0, Ea=(0, 'kJ/mol'), comment='kinetic comment'))
    t3.add_reaction(reaction=reaction, reasons='reason')

    rxn_key = t3.get_reaction_key(reaction=reaction)
    stored_reaction = t3.reactions[rxn_key]

    assert stored_reaction.products.count('OH') == 1
    assert 'OH + OH' in stored_reaction.label
    stored_reaction.check_attributes()  # must not raise


def test_add_reaction_qm_reaction_namespace_consistency(copy_test_data):
    """
    Regression test: the qm_reaction object handed off to ARC (self.qm['reactions'][-1]) must have
    reactants/products matching its own r_species/p_species labels, mimicking ARC's Scheduler
    string-match logic (arc/scheduler.py:371-378), which rebuilds species objects by testing
    e.g. 's0_CHO' in qm_reaction.reactants.
    """
    t3 = T3(project='test_add_reaction_qm_consistency',
           project_directory=copy_test_data('determine_reactions'),
           t3=t3_minimal,
           rmg=rmg_minimal,
           qm=qm_minimal,
           )
    h_species = T3Species(label='H', smiles='[H]')
    ch4_species = T3Species(label='CH4', smiles='C')
    ch3_species = T3Species(label='CH3', smiles='[CH3]')
    h2_species = T3Species(label='H2', smiles='[H][H]')

    reaction = T3Reaction(label='H + CH4 <=> CH3 + H2',
                          r_species=[h_species, ch4_species],
                          p_species=[ch3_species, h2_species],
                          kinetics=Arrhenius(A=(1, 'cm^3/(mol*s)'), n=0, Ea=(0, 'kJ/mol'), comment='kinetic comment'))
    t3.add_reaction(reaction=reaction, reasons='reason')

    qm_reaction = t3.qm['reactions'][-1]
    for spc in qm_reaction.r_species + qm_reaction.p_species:
        # This is the exact check ARC's Scheduler performs (arc/scheduler.py:371-378) to rebuild
        # species objects from the reaction's plain reactants/products string lists.
        assert spc.label in qm_reaction.reactants or spc.label in qm_reaction.products


def test_add_reaction_qm_label_round_trip(copy_test_data):
    """
    Regression test: after add_reaction(), simulating an ARC result reported using the
    qm_reaction's own label string must round-trip back to the same T3 reaction via
    get_reaction_key(label=...), which compares against t3_reaction.qm_label.
    """
    t3 = T3(project='test_add_reaction_qm_label_round_trip',
           project_directory=copy_test_data('determine_reactions'),
           t3=t3_minimal,
           rmg=rmg_minimal,
           qm=qm_minimal,
           )
    h_species = T3Species(label='H', smiles='[H]')
    ch4_species = T3Species(label='CH4', smiles='C')
    ch3_species = T3Species(label='CH3', smiles='[CH3]')
    h2_species = T3Species(label='H2', smiles='[H][H]')

    reaction = T3Reaction(label='H + CH4 <=> CH3 + H2',
                          r_species=[h_species, ch4_species],
                          p_species=[ch3_species, h2_species],
                          kinetics=Arrhenius(A=(1, 'cm^3/(mol*s)'), n=0, Ea=(0, 'kJ/mol'), comment='kinetic comment'))
    t3.add_reaction(reaction=reaction, reasons='reason')

    rxn_key = t3.get_reaction_key(reaction=reaction)
    qm_reaction = t3.qm['reactions'][-1]

    # ARC reports results using the label of the reaction object it actually ran (qm_reaction).
    arc_reported_label = qm_reaction.label
    assert t3.get_reaction_key(label=arc_reported_label) == rxn_key


# A reaction of a later iteration in which species of an earlier one take part.
PARTNER_SMILES = {'OH': '[OH]', 'CH4O': 'CO', 'H2O': 'O', 'CH2OH': '[CH2]O', 'H': '[H]', 'H2': '[H][H]', 'CH3O': 'C[O]',
                  'O': '[O]', 'HO2': 'O[O]', 'CH4': 'C'}
FIRST_RXN, SECOND_RXN = 'OH + CH4O <=> H2O + CH2OH', 'H + CH4O <=> H2 + CH2OH'
HYDROXYL_XYZ = 'O 0.0 0.0 0.0\nH 0.0 0.0 0.97'


def make_partner(label: str, **kwargs) -> T3Species:
    """Return a species of ``PARTNER_SMILES``, with an estimated thermo unless ``kwargs`` says otherwise."""
    return T3Species(label=label, smiles=PARTNER_SMILES[label], **{'thermo_method': 'GAV', **kwargs})


def add_partner_reaction(t3: T3, label: str, **species_kwargs):
    """Let T3 ask for a new reaction of species of ``PARTNER_SMILES``."""
    r_species, p_species = ([make_partner(spc, **species_kwargs) for spc in side.split(' + ')]
                            for side in label.split(' <=> '))
    reaction = T3Reaction(r_species=r_species, p_species=p_species)
    key = t3.add_reaction(reaction, reasons=f'(i {t3.iteration}) the most sensitive reaction')
    assert key is not None


def begin_iteration(t3: T3, iteration: int):
    """Bring T3 to a later iteration, after it took the results of ARC: nothing is queued."""
    t3.iteration = iteration
    t3.set_paths()
    t3.qm['species'], t3.qm['reactions'] = list(), list()


def open_partner_project(project_directory, iteration: int = 1) -> T3:
    """Return a T3 object that has read its store from the disk, and that has nothing queued."""
    t3 = open_thermo_project(project_directory, iteration=iteration)
    t3.species, t3.reactions = dict(), dict()
    t3.load_species_and_reactions()
    begin_iteration(t3, iteration)
    return t3


def settle(t3: T3, status: T3Status = T3Status.CONVERGED):
    """Give each species and reaction in the store a state, and a cause if it is not converged."""
    for entry in list(t3.species.values()) + list(t3.reactions.values()):
        entry.t3_status = status
        entry.status_cause = None if status == T3Status.CONVERGED else f'a cause of {entry.qm_label}'


def go_to_iteration_2(t3: T3, restarted: bool) -> T3:
    """Return a T3 object in iteration 2: the same one, or a new one that read the store of the first from the disk."""
    if not restarted:
        begin_iteration(t3, 2)
        return t3
    t3.dump_species_and_reactions()
    return open_partner_project(t3.project_directory, iteration=2)


def take_first_partner_reaction(project_directory, status: T3Status = T3Status.CONVERGED, restarted: bool = False,
                                also: str | None = None) -> T3:
    """
    Return a T3 object in iteration 2, after ARC had ``FIRST_RXN`` and its four species in iteration 1, and one more
    reaction with its species if ``also`` names one.
    """
    t3 = open_partner_project(project_directory)
    add_partner_reaction(t3, FIRST_RXN)
    assert [species.qm_label for species in t3.species.values()] == ['s0_OH', 's1_CH4O', 's2_H2O', 's3_CH2OH']
    if also is not None:
        add_partner_reaction(t3, also)
    settle(t3, status)
    return go_to_iteration_2(t3, restarted)


def read_store(t3: T3) -> dict[int, dict]:
    """Return all that T3 stores of each species, by its key."""
    return copy.deepcopy({key: species.as_dict() for key, species in t3.species.items()})


def given_again_lines(log: str) -> list[str]:
    """Return the lines of a log on species that are given to ARC again."""
    return [line for line in log.splitlines() if 'given to ARC again' in line]


def given_again_line(label: str) -> str:
    """Return the line of the log on one species that is given to ARC again."""
    return f'Species {label} was given to ARC before. It is given to ARC again, for a reaction in which it takes part.'


def check_partners_of_second_reaction(t3: T3, monkeypatch):
    """Let T3 ask for ``SECOND_RXN``, and check what ARC gets, what T3 stores and what it logs."""
    before, log = read_store(t3), read_t3_log(t3)
    add_partner_reaction(t3, SECOND_RXN)
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert pass_as_arcs_scheduler(got['species'], got['reactions']) == [(['s4_H', 's1_CH4O'], ['s5_H2', 's3_CH2OH'])]
    assert sorted(species.label for species in got['species']) == ['s1_CH4O', 's3_CH2OH', 's4_H', 's5_H2']
    after = read_store(t3)
    assert list(after) == [0, 1, 2, 3, 4, 5]
    assert {key: after[key] for key in before} == before
    assert given_again_lines(read_t3_log(t3)[len(log):]) == [given_again_line('s1_CH4O'), given_again_line('s3_CH2OH')]


@pytest.mark.parametrize('status', list(T3Status))
def test_old_partner_in_each_state(tmp_path, monkeypatch, status):
    """ARC finds each species of the reaction on its list, whatever became of the old ones, and T3's store stays."""
    t3 = take_first_partner_reaction(tmp_path, status=status)
    check_partners_of_second_reaction(t3, monkeypatch)
    assert {species.t3_status for key, species in t3.species.items() if key < 4} == {status}


@pytest.mark.parametrize('also, label, sides, given_again', [
    pytest.param(None, 'OH + CH4O <=> HO2 + CH4', (['s0_OH', 's1_CH4O'], ['s4_HO2', 's5_CH4']),
                 ['s0_OH', 's1_CH4O'], id='all reactants are old'),
    pytest.param(None, 'HO2 + CH4 <=> OH + CH4O', (['s4_HO2', 's5_CH4'], ['s0_OH', 's1_CH4O']),
                 ['s0_OH', 's1_CH4O'], id='all products are old'),
    pytest.param(SECOND_RXN, 'H + H2O <=> OH + H2', (['s4_H', 's2_H2O'], ['s0_OH', 's5_H2']),
                 ['s4_H', 's2_H2O', 's0_OH', 's5_H2'], id='all are old'),
])
def test_old_partner_on_a_whole_side(tmp_path, monkeypatch, also, label, sides, given_again):
    """ARC would go on with a reaction that has an empty side: its check looks only at a side that has a species."""
    t3 = take_first_partner_reaction(tmp_path, also=also)
    log = read_t3_log(t3)
    add_partner_reaction(t3, label)
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert pass_as_arcs_scheduler(got['species'], got['reactions']) == [sides]
    assert given_again_lines(read_t3_log(t3)[len(log):]) == [given_again_line(spc) for spc in given_again]


def test_old_partner_in_three_reactions(tmp_path, monkeypatch):
    """Three new reactions of one iteration share old species, and one has old species only: each is on the list once."""
    t3 = take_first_partner_reaction(tmp_path, also=SECOND_RXN)
    log = read_t3_log(t3)
    for label in ('OH + CH4O <=> H2O + CH3O', 'H + CH4O <=> H2 + CH3O', 'H + H2O <=> OH + H2'):
        add_partner_reaction(t3, label)
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert len(pass_as_arcs_scheduler(got['species'], got['reactions'])) == 3
    old = ['s0_OH', 's1_CH4O', 's2_H2O', 's4_H', 's5_H2']
    assert sorted(species.label for species in got['species']) == old + ['s6_CH3O']
    assert sorted(given_again_lines(read_t3_log(t3)[len(log):])) == [given_again_line(label) for label in old]


def test_old_partner_twice_on_one_side(tmp_path, monkeypatch):
    """The label of the reaction keeps both of two equal old reactants, and the species is on the list once."""
    t3 = take_first_partner_reaction(tmp_path)
    add_partner_reaction(t3, 'OH + OH <=> H2O + O')
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert got['reactions'][0].label == 's0_OH + s0_OH <=> s2_H2O + s4_O'
    assert pass_as_arcs_scheduler(got['species'], got['reactions']) == [(['s0_OH'], ['s2_H2O', 's4_O'])]
    assert sorted(species.label for species in got['species']) == ['s0_OH', 's2_H2O', 's4_O']


def test_old_partner_after_a_new_start_of_t3(tmp_path, monkeypatch):
    """T3 was started again between the two iterations and read its store from the disk."""
    check_partners_of_second_reaction(take_first_partner_reaction(tmp_path, restarted=True), monkeypatch)


@pytest.mark.parametrize('restarted', [False, True], ids=['one start', 'new start'])
@pytest.mark.parametrize('method, reasons, include, compute', [
    pytest.param('GAV', None, True, True, id='group additivity'),
    pytest.param('Library', None, False, True, id='library'),
    pytest.param('GAV', '(i 1) no need to compute thermo', True, False, id='no need')])
def test_old_partner_asks_for_thermo_as_at_its_first_time(tmp_path, monkeypatch, method, reasons, include, compute, restarted):
    """The two switches of a species that say what ARC does with its thermo are the same at both times."""
    t3 = open_partner_project(tmp_path)
    if reasons is not None:
        t3.add_species(make_partner('CH4O'), reasons=reasons)
    add_partner_reaction(t3, FIRST_RXN, thermo_method=method)

    def read_switches() -> tuple[bool, bool]:
        got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
        found = [species for species in got['species'] if species.label.endswith('_CH4O')]
        assert len(found) == 1
        return found[0].include_in_thermo_lib, found[0].compute_thermo

    assert read_switches() == (include, compute)
    settle(t3)
    t3 = go_to_iteration_2(t3, restarted)
    add_partner_reaction(t3, SECOND_RXN, thermo_method=method)
    assert read_switches() == (include, compute)


@pytest.mark.parametrize('restarted', [False, True], ids=['one start', 'new start'])
def test_old_partner_keeps_the_geometry_of_the_rmg_block(tmp_path, monkeypatch, restarted):
    """The geometry that the user gave in the rmg block goes to ARC the second time too, and not into T3's store."""
    def give_geometry(project: T3):
        next(species for species in project.rmg['species'] if species['label'] == 'OH')['xyz'] = [HYDROXYL_XYZ]

    def read_geometry(label: str) -> list[dict]:
        add_partner_reaction(t3, label)
        got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
        found = [species for species in got['species'] if species.label == 's0_OH']
        assert len(found) == 1
        return found[0].conformers

    t3 = open_partner_project(tmp_path)
    give_geometry(t3)
    assert read_geometry(FIRST_RXN) == [str_to_xyz(HYDROXYL_XYZ)]
    settle(t3)
    t3 = go_to_iteration_2(t3, restarted)
    give_geometry(t3)
    before = read_store(t3)[0]
    assert read_geometry('OH + CH4O <=> H2O + CH3O') == [str_to_xyz(HYDROXYL_XYZ)]
    assert read_store(t3)[0] == before


@pytest.mark.parametrize('asked', [['CH4'], ['OH', 'CH4'], ['OH', 'CH4', 'H2O', 'CH3']],
                         ids=['one partner', 'both reactants', 'all four'])
def test_old_partner_of_the_qm_block(minimal_project_directory, monkeypatch, asked):
    """Species that the qm block asked for in iteration 0 take part in a reaction of iteration 1."""
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                              species=[{'label': label, 'smiles': RATE_SMILES[label]} for label in asked])
    assert len(get_queue_of_iteration_0(t3)) == len(asked)
    del t3.run_arc  # The stand-in of get_queue_of_iteration_0().
    settle(t3)
    begin_iteration(t3, 1)
    t3.add_reaction(make_reaction(REFINED_RXN), reasons='(i 1) the most sensitive reaction')
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    (reactants, products), = pass_as_arcs_scheduler(got['species'], got['reactions'])
    assert [sorted(label.split('_')[1] for label in side) for side in (reactants, products)] == [['CH4', 'OH'], ['CH3', 'H2O']]
    labels = [species.label for species in got['species']]
    assert sorted(labels) == sorted(species.qm_label for species in t3.species.values()) and len(labels) == 4


@pytest.mark.parametrize('restarted', [False, True], ids=['one start', 'new start'])
def test_review_the_wish_holds_for_a_partner_in_a_later_reaction(minimal_project_directory, monkeypatch, restarted):
    """The user wanted no entry of OH in iteration 0. ARC gets it again in a reaction, and is asked for none again."""
    t3, _, _, _ = build_t3_with_input_species(
        minimal_project_directory, monkeypatch,
        species=[{'label': 'OH', 'smiles': '[OH]', 'include_in_thermo_lib': False}, {'label': 'CH4', 'smiles': 'C'}])
    assert len(get_queue_of_iteration_0(t3)) == 2
    del t3.run_arc  # The stand-in of get_queue_of_iteration_0().
    settle(t3)
    if restarted:
        t3.dump_species_and_reactions()
        t3 = open_partner_project(minimal_project_directory)
        assert len(t3.species) == 2
    begin_iteration(t3, 1)
    t3.add_reaction(make_reaction(REFINED_RXN), reasons='(i 1) the most sensitive reaction')
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    switches = {species.label.split('_')[1]: (species.compute_thermo, species.include_in_thermo_lib)
                for species in got['species']}
    # The other two are here for the first time.
    assert set(switches) == {'OH', 'CH4', 'H2O', 'CH3'}
    assert (switches['OH'], switches['CH4']) == ((True, False), (True, True))


def test_old_partner_is_not_a_species_of_the_same_iteration(tmp_path, monkeypatch):
    """A species that is new and that was put on the list earlier in this iteration is there once, without a word."""
    t3 = open_partner_project(tmp_path)
    t3.add_species(make_partner('CH4O'), reasons='(i 1) All core species')
    add_partner_reaction(t3, FIRST_RXN)
    add_partner_reaction(t3, SECOND_RXN)
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert len(pass_as_arcs_scheduler(got['species'], got['reactions'])) == 2
    assert [species.label for species in got['species']] == ['s0_CH4O', 's1_OH', 's2_H2O', 's3_CH2OH', 's4_H', 's5_H2']
    assert given_again_lines(read_t3_log(t3)) == []


def test_old_partner_beside_entries_that_t3_did_not_read_yet(tmp_path):
    """Before T3 is executed, its list for ARC may still hold the entries of the user, which are dictionaries."""
    t3 = open_partner_project(tmp_path)
    t3.qm['species'] = [{'label': 'hydroperoxyl', 'smiles': 'O[O]'}]
    add_partner_reaction(t3, FIRST_RXN)
    add_partner_reaction(t3, SECOND_RXN)
    assert [species.label for species in t3.qm['species'][1:]] == ['s0_OH', 's1_CH4O', 's2_H2O', 's3_CH2OH', 's4_H', 's5_H2']


@pytest.mark.parametrize('first, second, value', [('marked', 'clean', 'second'), ('clean', 'clean', 'first'),
                                                  ('clean', 'failed', 'first')])
def test_old_partner_from_its_first_result_to_its_second(tmp_path, monkeypatch, first, second, value):
    """A species has a result, comes back as a partner in a reaction, reaches ARC, and has a second result."""
    t3 = take_first_result(tmp_path, first)
    t3.species[0].label = 'CH4O'  # T3 makes the label for ARC, s0_CH4O, from this one.
    state = t3.species[0].t3_status, t3.species[0].status_cause
    add_partner_reaction(t3, FIRST_RXN, thermo_method='Library')
    got = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs=t3.qm)
    assert pass_as_arcs_scheduler(got['species'], got['reactions']) == [(['s2_OH', JUDGED], ['s3_H2O', 's4_CH2OH'])]
    judged, = [species for species in got['species'] if species.label == JUDGED]
    assert judged.compute_thermo is True and judged.include_in_thermo_lib is True
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == state

    write_thermo_result(t3, second)
    # ARC says nothing about the species that it did not get.
    info = read_yaml_file(t3.paths['ARC info'])
    info['species'] = [entry for entry in info['species'] if entry['label'] in [species.label for species in got['species']]]
    assert len(info['species']) == 4
    save_yaml_file(path=t3.paths['ARC info'], content=info)
    t3.process_arc_run()
    assert (t3.species[0].t3_status, t3.species[0].status_cause) == (T3Status.CONVERGED, None)
    assert read_values(t3.paths['T3 thermo lib'])[JUDGED] == (FIRST_VALUE if value == 'first' else SECOND_VALUE)
    assert read_values(t3.paths['shared T3 thermo lib'])[JUDGED] == (FIRST_VALUE if value == 'first' else SECOND_VALUE)


def test_old_partner_in_the_end_report(tmp_path):
    """The report at the end names each species that ARC got again, with the iterations, and no other one."""
    def read_report(project: T3) -> list[str]:
        settle(project)
        log = read_t3_log(project)
        project.logger.log_refinement_outcome(species_dict=project.species, reactions_dict=project.reactions)
        return [line for line in read_t3_log(project)[len(log):].splitlines() if line]

    t3 = take_first_partner_reaction(tmp_path)
    assert read_report(t3) == ['All 4 species and 1 reactions that T3 asked for were refined.']
    add_partner_reaction(t3, SECOND_RXN)
    settle(t3)
    t3.dump_species_and_reactions()
    t3 = open_partner_project(tmp_path, iteration=3)
    assert read_report(t3) == ['All 6 species and 2 reactions that T3 asked for were refined.',
                               'Given to ARC again, for a reaction of a later iteration (2):',
                               's1_CH4O (iteration 2)',
                               's3_CH2OH (iteration 2)']
    add_partner_reaction(t3, 'O + CH4O <=> OH + CH2OH')
    assert read_report(t3) == ['All 7 species and 3 reactions that T3 asked for were refined.',
                               'Given to ARC again, for a reaction of a later iteration (3):',
                               's0_OH (iteration 3)',
                               's1_CH4O (iterations 2, 3)',
                               's3_CH2OH (iterations 2, 3)']


def test_dump_species(dump_species_path):
    """Test dump species for restart purposes"""
    # create an empty `iteration_5` directory
    if not os.path.isdir(os.path.join(dump_species_path, 'iteration_5')):
        os.makedirs(os.path.join(dump_species_path, 'iteration_5'))
    t3 = T3(project='test_dump_species',
            project_directory=dump_species_path,
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    t3.species = {0: T3Species(label='Imipramine_1_peroxy',
                               qm_label='Imipramine_1_peroxy_0',
                               smiles='C',
                               reasons=['reason'],
                               t3_status=T3Status.PENDING,
                               t3_index=0,
                               created_at_iteration=2)}
    t3.dump_species_and_reactions()
    assert os.path.isfile(os.path.join(dump_species_path, 't3.log'))
    assert os.path.isfile(os.path.join(dump_species_path, 'species.yml'))
    assert t3.restart() == (5, True, False)


def test_load_species(dump_species_path):
    """Test loading a species dictionary dumped in this test's own directory."""
    t3 = T3(project='test_dump_species',
            project_directory=dump_species_path,
            t3=t3_minimal,
            rmg=rmg_minimal,
            qm=qm_minimal,
            )
    t3.species = {0: T3Species(label='Imipramine_1_peroxy',
                               qm_label='Imipramine_1_peroxy_0',
                               smiles='C',
                               reasons=['reason'],
                               t3_status=T3Status.PENDING,
                               t3_index=0,
                               created_at_iteration=2)}
    t3.dump_species_and_reactions()
    t3.species = {}
    t3.load_species_and_reactions()
    assert t3.species[0].label == 'Imipramine_1_peroxy'
    assert t3.species[0].qm_label == 'Imipramine_1_peroxy_0'


# main functions:

def test_get_reaction_by_index(copy_test_data):
    """Test getting reaction by index"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    rmg_species, rmg_reactions = t3.load_species_and_reactions_from_yaml_file()
    index = 5
    reaction = get_reaction_by_index(index, rmg_reactions)
    # Species labels are ARC-legalized: '(' → '[', ')' → ']'
    assert reaction.r_species[0].label == 'H[3]'
    assert reaction.r_species[1].label == 'HO2[6]'
    assert reaction.p_species[0].label == 'OO[9]'


def test_legalize_species_label():
    """Test the legalize_species_label() function"""
    species = T3Species(smiles='C', label='CH4')
    legalize_species_label(species=species)
    assert species.label == 'CH4'

    species = T3Species(smiles='C#C', label='C#C')
    legalize_species_label(species=species)
    # ARC legalizes 'C#C' → 'CtC' during ARCSpecies.__init__; all chars in CtC are valid
    assert species.label == 'CtC'

    species = T3Species(smiles='C=CC', label='S(2398)')
    legalize_species_label(species=species)
    # S(2398) matches the S(...) pattern → replaced with formula, then ARC legalizes parentheses
    assert species.label == 'C3H6'


def test_get_species_label_by_structure(copy_test_data):
    """Test getting the species label from a list by its structure"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    rmg_species = t3.load_species_and_reactions_from_yaml_file()[0]
    adj = """1 O u0 p2 c0 {2,S} {3,S}
2 H u0 p0 c0 {1,S}
3 H u0 p0 c0 {1,S}"""
    label = get_species_label_by_structure(adj, rmg_species)
    assert label == 'H2O[7]'

    adj_1 = """CH2
multiplicity 3
1 C u2 p0 c0 {2,S} {3,S}
2 H u0 p0 c0 {1,S}
3 H u0 p0 c0 {1,S}"""
    spc_1 = T3Species(label='CH2', adjlist=adj_1)
    adj_2 = """CH2[S]
multiplicity 1
1 C u0 p1 c0 {2,S} {3,S}
2 H u0 p0 c0 {1,S}
3 H u0 p0 c0 {1,S}"""
    spc_2 = T3Species(label='CH2[S]', adjlist=adj_2)
    species_list = [spc_1, spc_2]
    label_1 = get_species_label_by_structure(adj_1, species_list)
    assert label_1 == 'CH2'
    label_2 = get_species_label_by_structure(adj_2, species_list)
    assert label_2 == 'CH2[S]'


def test_check_overtime(copy_test_data):
    """Test checking overtime"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    t3.t3['options']['max_T3_walltime'] = '01:00:00:00'
    t3.t0 = datetime.datetime.today()
    assert t3.check_overtime() is False
    t3.t0 = t3.t0.replace(year=t3.t0.year - 1)
    assert t3.check_overtime() is True


def test_auto_complete_rmg_libraries(copy_test_data):
    """Test auto completing RMG libraries"""
    t3 = run_minimal(project_directory=copy_test_data('minimal_data'),
                     iteration=1,
                     set_paths=True,
                     )
    assert t3.rmg['database']['thermo_libraries'] == ['primaryThermoLibrary']
    assert t3.rmg['database']['kinetics_libraries'] == []
    database_1 = t3.rmg['database'].copy()
    database_1['chemistry_sets'] = None  # auto_complete_rmg_libraries() is called upon initiation, these get deleted
    database_1['use_low_credence_libraries'] = False
    database_1 = auto_complete_rmg_libraries(database_1)
    assert database_1['thermo_libraries'] == ['primaryThermoLibrary']
    assert database_1['kinetics_libraries'] == []
    assert 'chemistry_sets' not in database_1

    database_2 = t3.rmg['database'].copy()
    database_2['chemistry_sets'] = ['primary', 'nitrogen']
    database_2['use_low_credence_libraries'] = False
    database_2 = auto_complete_rmg_libraries(database_2)
    assert database_2['thermo_libraries'] == ['primaryThermoLibrary', 'BurkeH2O2', 'Spiekermann_refining_elementary_reactions',
                                              'thermo_DFT_CCSDTF12_BAC', 'DFT_QCI_thermo', 'CBS_QB3_1dHR', 'NH3', 'NitrogenCurran',
                                              'CHON_G4', 'CN', 'NOx2018']
    assert database_2['kinetics_libraries'] == ['primaryNitrogenLibrary', 'HydrazinePDep', 'Ethylamine']
    assert database_2['seed_mechanisms'] == ['primaryH2O2']
    assert 'chemistry_sets' not in database_2

    database_3 = t3.rmg['database'].copy()
    database_3['chemistry_sets'] = ['primary', 'nitrogen']
    database_3['use_low_credence_libraries'] = True
    database_3 = auto_complete_rmg_libraries(database_3)
    assert database_3['thermo_libraries'] == ['primaryThermoLibrary', 'BurkeH2O2', 'Spiekermann_refining_elementary_reactions',
                                              'thermo_DFT_CCSDTF12_BAC', 'DFT_QCI_thermo', 'CBS_QB3_1dHR', 'NH3', 'NitrogenCurran',
                                              'CHON_G4', 'CN', 'NOx2018', 'primaryNS', 'CHN', 'CHON', 'BurcatNS']
    assert database_3['kinetics_libraries'] == ['primaryNitrogenLibrary', 'HydrazinePDep', 'Ethylamine']
    assert database_2['seed_mechanisms'] == ['primaryH2O2']
    assert 'chemistry_sets' not in database_3


RMG_LOG_HEAD = """RMG execution initiated at Sat Nov  7 08:02:19 2026

Loading thermodynamics library from primaryThermoLibrary.py...
Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:00:00:23
For reaction CO2(11) + C4H6CHO1-13(529) <=> CC=CC(C=O)O[C]=O(28856), Ea raised from 154.1 to 158.2 kJ/mol.
Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:01:05:10
"""

RMG_LOG_WALLTIME_BLOCK = """MODEL GENERATION TERMINATED

There is not enough time to complete the next iteration before the wall time is reached.
The output model may be incomplete.

The current model core has 616 species and 27494 reactions
The current model edge has 58151 species and 152674 reactions
"""

RMG_LOG_MAX_ITERATIONS_BLOCK = """MODEL GENERATION TERMINATED

The maximum number of iterations of 5 has been reached
The output model may be incomplete.

The current model core has 616 species and 27494 reactions
The current model edge has 58151 species and 152674 reactions
"""

RMG_LOG_COMPLETED_BLOCK = """
MODEL GENERATION COMPLETED

The final model core has 616 species and 27494 reactions
The final model edge has 58151 species and 152674 reactions
"""

RMG_LOG_TERMINATED_LINE = """
RMG execution terminated at Sat Nov  7 09:10:42 2026
"""


def _t3_with_rmg_log(project_directory: str, iteration: int, content: str | None) -> T3:
    """
    Build a minimal T3 project whose ``iteration_<iteration>/RMG/RMG.log`` holds ``content``.

    Args:
        project_directory (str): The per-test project directory.
        iteration (int): The iteration whose RMG log is written.
        content (Optional[str]): The RMG log text; ``None`` writes no log.

    Returns:
        T3: The T3 object, with paths set for ``iteration``.
    """
    t3 = run_minimal(project_directory=project_directory, iteration=iteration, set_paths=True)
    if content is not None:
        os.makedirs(os.path.dirname(t3.paths['RMG log']), exist_ok=True)
        with open(t3.paths['RMG log'], 'w') as f:
            f.write(content)
    return t3


def test_rmg_walltime_stop_is_terminal_and_not_restarted(minimal_project_directory):
    """A run RMG stopped at its wall time, with no COMPLETED banner, is terminal: restart does not rerun RMG."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK)
    status = t3.check_rmg_status()
    assert status.began is True
    assert status.terminated is True
    assert status.walltime_stop == RMGWalltimeStop(datetime.datetime(2026, 11, 7, 9, 7, 29), 'execution-time')
    i_max, run_rmg, restart_rmg = t3.restart()
    assert (i_max, run_rmg, restart_rmg) == (1, False, False)
    assert t3.rmg_walltime_stops == {1: status.walltime_stop}


def test_rmg_log_without_walltime_stop_is_still_restarted(minimal_project_directory):
    """The same log without the wall-time block (a crash or a foreign kill) is restarted, as before."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, RMG_LOG_HEAD)
    assert t3.check_rmg_status() == RMGRunStatus(True, False, None)
    assert t3.restart() == (1, False, True)
    assert t3.rmg_walltime_stops == {}


def test_rmg_max_iterations_stop_is_still_restarted(minimal_project_directory):
    """A max-iterations TERMINATED block is not a wall-time stop and keeps today's restart behaviour."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, RMG_LOG_HEAD + RMG_LOG_MAX_ITERATIONS_BLOCK)
    assert t3.check_rmg_status() == RMGRunStatus(True, False, None)
    assert t3.restart() == (1, False, True)


def test_rmg_walltime_stop_in_an_earlier_run_of_an_appended_log_does_not_count(minimal_project_directory):
    """Only the latest run in an appended RMG.log is judged; an earlier run's wall-time stop is ignored."""
    content = (RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK + RMG_LOG_TERMINATED_LINE
               + RMG_LOG_HEAD.replace('08:02:19', '10:00:00'))
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, content)
    assert t3.check_rmg_status() == RMGRunStatus(True, False, None)
    assert t3.restart() == (1, False, True)


def test_rmg_completed_banner_of_an_earlier_run_does_not_count(minimal_project_directory):
    """A completed run followed by an appended run that died early is not terminal."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1,
                          RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK + RMG_LOG_TERMINATED_LINE)
    assert t3.check_rmg_status() == RMGRunStatus(True, True, None)
    with open(t3.paths['RMG log'], 'a') as f:
        f.write('RMG execution initiated at Sat Nov  7 10:00:00 2026\n\nLoading transport library...\n')
    assert t3.check_rmg_status() == RMGRunStatus(True, False, None)
    assert t3.restart() == (1, False, True)


def test_rmg_completed_banner_counts_anywhere_in_the_newest_run(minimal_project_directory):
    """The banner counts however many lines follow it, and an empty log is not terminal."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1,
                          RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK + 'Saving...\n' * 600)
    assert t3.check_rmg_status() == RMGRunStatus(True, True, None)
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, '')
    assert t3.check_rmg_status() == RMGRunStatus(True, False, None)


def test_rmg_walltime_stop_time_sources(minimal_project_directory):
    """The stop time comes from RMG's terminated line, else the start plus the last save time, else the log mtime."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1,
                          RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK + RMG_LOG_TERMINATED_LINE)
    assert t3.check_rmg_status().walltime_stop == RMGWalltimeStop(datetime.datetime(2026, 11, 7, 9, 10, 42),
                                                                  'terminated-line')

    t3 = _t3_with_rmg_log(minimal_project_directory, 1, RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK)
    assert t3.check_rmg_status().walltime_stop == RMGWalltimeStop(datetime.datetime(2026, 11, 7, 9, 7, 29),
                                                                  'execution-time')

    t3 = _t3_with_rmg_log(minimal_project_directory, 1, 'Loading thermodynamics library...\n' + RMG_LOG_WALLTIME_BLOCK)
    mtime = datetime.datetime(2026, 11, 15, 0, 5, 6)
    os.utime(t3.paths['RMG log'], (mtime.timestamp(), mtime.timestamp()))
    assert t3.check_rmg_status().walltime_stop == RMGWalltimeStop(mtime, 'log-mtime')


def test_rmg_completed_run_is_distinguishable_from_a_walltime_stop(minimal_project_directory, tmp_path):
    """A normally completed run carries no stop time; a wall-time stop carries its stop time."""
    completed = _t3_with_rmg_log(str(tmp_path / 'completed'), 1,
                                 RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK + RMG_LOG_TERMINATED_LINE)
    stopped = _t3_with_rmg_log(str(tmp_path / 'stopped'), 1,
                               RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK + RMG_LOG_TERMINATED_LINE)
    assert completed.check_rmg_status() == RMGRunStatus(True, True, None)
    assert stopped.check_rmg_status() == RMGRunStatus(
        True, True, RMGWalltimeStop(datetime.datetime(2026, 11, 7, 9, 10, 42), 'terminated-line'))
    completed.restart()
    stopped.restart()
    assert completed.rmg_walltime_stops == {}
    assert stopped.rmg_walltime_stops[1].stopped_at == datetime.datetime(2026, 11, 7, 9, 10, 42)


def test_run_rmg_records_a_walltime_stop_and_keeps_exception_counting(minimal_project_directory):
    """After a live RMG run that stopped at its wall time, the stop time is recorded; exception counting is unchanged."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, None)

    def fake_runner(**kwargs):
        os.makedirs(os.path.dirname(t3.paths['RMG log']), exist_ok=True)
        with open(t3.paths['RMG log'], 'w') as f:
            f.write(RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK)
        return True

    with mock.patch('t3.main.rmg_runner', side_effect=fake_runner):
        t3.run_rmg()
    assert t3.rmg_exceptions_counter == 1
    assert t3.rmg_walltime_stops == {1: RMGWalltimeStop(datetime.datetime(2026, 11, 7, 9, 7, 29), 'execution-time')}


def test_run_rmg_normal_completion_records_no_walltime_stop(minimal_project_directory):
    """A live RMG run that completed normally leaves no stop time."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, None)

    def fake_runner(**kwargs):
        os.makedirs(os.path.dirname(t3.paths['RMG log']), exist_ok=True)
        with open(t3.paths['RMG log'], 'w') as f:
            f.write(RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK)
        return False

    with mock.patch('t3.main.rmg_runner', side_effect=fake_runner):
        t3.run_rmg()
    assert t3.rmg_exceptions_counter == 0
    assert t3.rmg_walltime_stops == {}


# Two saves were begun and one was finished: RMG logs the execution time as the last act of a save.
RMG_LOG_KILLED_AFTER_A_SAVE = """RMG execution initiated at Sat Nov  7 08:02:19 2026

After model enlargement:
    The model core has 12 species and 34 reactions
    The model edge has 56 species and 78 reactions

Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:00:00:23

After model enlargement:
    The model core has 13 species and 40 reactions
    The model edge has 60 species and 90 reactions
"""

RMG_MODEL_DATA_PATH = os.path.join(TEST_DATA_BASE_PATH, 'minimal_data', 'iteration_1', 'RMG')


def _write_rmg_output(t3: T3, log: str, model: bool) -> None:
    """
    Write what an RMG run leaves in the RMG folder of the current iteration.

    Args:
        t3 (T3): The T3 object, with its paths set.
        log (str): The text of ``RMG.log``.
        model (bool): Whether to leave the Cantera model and the species dictionary.
    """
    os.makedirs(t3.paths['RMG'], exist_ok=True)
    with open(t3.paths['RMG log'], 'w') as f:
        f.write(log)
    if model:
        for folder in ('cantera_from_ck', 'chemkin'):
            shutil.copytree(os.path.join(RMG_MODEL_DATA_PATH, folder), os.path.join(t3.paths['RMG'], folder),
                            dirs_exist_ok=True)


def _stand_in_for_rmg(t3: T3, tmp_path, monkeypatch, log: str, model: bool, command: str) -> list:
    """
    Let T3's own incore runner start a real child process that is not RMG.

    Args:
        t3 (T3): The T3 object. Its RMG execution type is set to ``incore``.
        tmp_path (Path): The per-test folder.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        log (str): The text of ``RMG.log`` that the run leaves.
        model (bool): Whether the run leaves a model.
        command (str): The shell command that takes the place of the RMG command.

    Returns:
        list: Filled with the processes as they are started.
    """
    real_popen, spawned = subprocess.Popen, []

    def spawn(cmd, *args, **kwargs):
        if 'rmg_incore_script.py' not in str(cmd):
            return real_popen(cmd, *args, **kwargs)
        _write_rmg_output(t3, log=log, model=model)
        spawned.append(real_popen(command, *args, **kwargs))
        return spawned[-1]

    t3.rmg['rmg_execution_type'] = 'incore'
    monkeypatch.setattr(rmg_runner_module, 'local_t3_path', str(tmp_path / '.t3'))
    monkeypatch.setattr(rmg_runner_module.subprocess, 'Popen', spawn)
    return spawned


def _build_t3_for_one_iteration(project_directory: str) -> T3:
    """
    Build a T3 object that runs one iteration: RMG, a stand-in for the SA, and the reading of the model.

    Args:
        project_directory (str): The per-test project directory.

    Returns:
        T3: The T3 object. ``simulate_calls`` lists the iterations in which the SA step was reached.
    """
    t3 = run_minimal(project_directory=project_directory, iteration=1, set_paths=True)
    t3.t3['options']['max_T3_iterations'] = 1
    # No species of the model is asked for, so that no QM step follows. The SA step is still reached.
    for species in t3.rmg['species']:
        species['SA_observable'] = False
    t3.sa_observables = ['H']
    t3._generate_flux_diagrams = lambda: None
    t3.simulate_calls = []
    return t3


def _execute(t3: T3, monkeypatch) -> tuple[Exception | None, str]:
    """
    Execute T3 with a stand-in for the simulation of the SA step.

    Args:
        t3 (T3): The T3 object.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.

    Returns:
        tuple[Optional[Exception], str]: The error that left ``execute()``, if any, and the text of ``t3.log``.
    """
    def fake_simulate_factory(**kwargs):
        t3.simulate_calls.append(t3.iteration)
        return mock.Mock(**{'get_sa_coefficients.return_value': None})

    monkeypatch.setattr(t3_main, 'simulate_factory', fake_simulate_factory)
    error = None
    try:
        t3.execute()
    except Exception as e:
        error = e
    with open(os.path.join(t3.project_directory, 't3.log')) as f:
        return error, f.read()


def _assert_logged_before_the_footer(error: Exception, log: str, before: tuple[str, ...] = ()) -> None:
    """
    Check that an error is one ERROR line of the log, followed by the footer that ends every T3 run.

    Args:
        error (Exception): The error that left ``execute()``.
        log (str): The text of ``t3.log``.
        before (tuple[str, ...], optional): The texts of all other errors of the log. Each is there once, before this one.
    """
    assert '\n' not in str(error)
    assert log.count(f'\nERROR: {error}\n') == 1
    assert log.count('ERROR') == 1 + len(before)
    for text in before:
        assert log.count(f'\nERROR: {text}\n') == 1
        assert log.index(text) < log.index(str(error))
    assert log.index(str(error)) < log.index('T3 execution terminated on')


def test_t3_timeout_of_rmg_without_a_model_ends_t3(minimal_project_directory, tmp_path, monkeypatch):
    """T3's timeout kills RMG before it wrote a model: T3 ends with a typed error, not with 0 species."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    t3.t3['options']['max_RMG_walltime'] = '00:00:00:01'
    spawned = _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=RMG_LOG_KILLED_AFTER_A_SAVE, model=False,
                                command='sleep 600')
    error, log = _execute(t3, monkeypatch)
    assert len(spawned) == 1 and spawned[0].returncode is not None, 'no real child process was stopped'
    assert 'This RMG model has 0 species' not in log
    assert t3.simulate_calls == []
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError)
    assert error.stop == t3_main.RMG_STOP_T3_TIMEOUT == 'T3 timeout'
    assert (error.core_species, error.core_reactions) == (12, 34)
    assert error.rmg_folder == t3.paths['RMG']
    assert error.model_path == t3.paths['cantera annotated']
    assert t3.rmg_exceptions_counter == 0
    _assert_logged_before_the_footer(error, log, before=('RMG incore timed out after 2s',))
    assert re.search(r'stopped by T3 after \d+ s and wrote no model file \(chem_annotated.yaml\)', str(error))
    assert 'core size at the last save of RMG: 12 species and 34 reactions' in str(error)
    assert t3.paths['RMG'] in str(error)


def test_restart_on_an_rmg_walltime_stop_without_a_model_ends_t3(minimal_project_directory, monkeypatch):
    """A restart on a folder that RMG left at its wall time without a model ends the same way, before the SA."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    _write_rmg_output(t3, log=RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK + RMG_LOG_TERMINATED_LINE, model=False)
    t3.run_rmg = mock.Mock()
    error, log = _execute(t3, monkeypatch)
    t3.run_rmg.assert_not_called()
    assert 'This RMG model has 0 species' not in log
    assert t3.simulate_calls == []
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError)
    assert error.stop == t3_main.RMG_STOP_RMG_WALLTIME == 'RMG wall time'
    assert (error.core_species, error.core_reactions) == (616, 27494)
    assert error.rmg_folder == t3.paths['RMG']
    assert error.model_path == t3.paths['cantera annotated']
    _assert_logged_before_the_footer(error, log)
    assert 'stopped by its own wall time at 2026-11-07 09:10:42 and wrote no model file' in str(error)
    assert 'core size at the last save of RMG: 616 species and 27494 reactions' in str(error)


@pytest.mark.parametrize('allowed', [0, 10])
@pytest.mark.parametrize('timeout_s', [None, 7])
def test_a_stop_without_a_model_is_not_counted_as_an_rmg_exception(minimal_project_directory, monkeypatch,
                                                                   allowed, timeout_s):
    """The typed end comes before the limit on RMG exceptions and leaves the count as it was, for either stop."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    t3.t3['options']['max_RMG_exceptions_allowed'] = allowed

    def fake_runner(timeout_record, **kwargs):
        # No core size is in the log of the timed-out run: it was killed before its first save.
        log = RMG_LOG_HEAD if timeout_s else RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK
        _write_rmg_output(t3, log=log, model=False)
        timeout_record.timeout_s = timeout_s
        return True

    monkeypatch.setattr(t3_main, 'rmg_runner', fake_runner)
    error, _ = _execute(t3, monkeypatch)
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError)
    assert error.stop == ('T3 timeout' if timeout_s else 'RMG wall time')
    assert t3.rmg_exceptions_counter == 0
    if timeout_s:
        assert (error.core_species, error.core_reactions) == (None, None)
        assert 'after 7 s' in str(error) and 'last save of RMG: not known' in str(error)


def test_a_stop_without_a_model_in_the_final_rmg_run_ends_t3(minimal_project_directory, monkeypatch):
    """The RMG run after the last iteration is judged like the others."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    t3.determine_species_and_reactions_to_calculate = lambda: True
    t3.run_arc = t3.process_arc_run = lambda **kwargs: None
    t3.run_rmg = lambda restart_rmg: _write_rmg_output(t3, log=RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK,
                                                       model=t3.iteration == 1)
    error, _ = _execute(t3, monkeypatch)
    assert t3.iteration == 2
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError)
    assert error.rmg_folder.endswith(os.path.join('iteration_2', 'RMG'))


def _build_t3_whose_rmg_step_raises(project_directory: str, error: Exception) -> T3:
    """Return a T3 object with one pending species, whose RMG step raises the error."""
    t3, _ = build_t3_for_loop(project_directory)
    t3.species = {0: make_ho2(T3Status.PENDING)}

    def raise_in_the_rmg_step(restart_rmg):
        raise error

    t3.run_rmg = raise_in_the_rmg_step
    return t3


@pytest.mark.parametrize('error', [ValueError('the first line\nthe second line'), ct.CanteraError('of the solver'),
                                   KeyError('a key')], ids=lambda error: type(error).__name__)
def test_ended_by_an_error_that_the_log_names(minimal_project_directory, monkeypatch, error):
    """An error of an iteration is in the log with its traceback, before the end block and the footer. T3 raises it."""
    t3 = _build_t3_whose_rmg_step_raises(minimal_project_directory, error)
    raised, log = _execute(t3, monkeypatch)
    assert raised is error
    parts = [f'\nERROR: T3 stops on an error. {type(error).__name__}: {error}\n', 'Traceback (most recent call last):',
             'in raise_in_the_rmg_step', 'Not refined (1);', 'T3 execution terminated on']
    assert [part for part in parts if part not in log] == []
    places = [log.index(part) for part in parts]
    assert places == sorted(places)
    assert log.count('ERROR: ') == 1


def test_ended_by_an_error_before_a_summary_fails(minimal_project_directory, monkeypatch):
    """If a summary fails after an error of an iteration, T3 raises the first error, with the second as its context."""
    first, second = ValueError('the first'), RuntimeError('of the summary')
    t3 = _build_t3_whose_rmg_step_raises(minimal_project_directory, first)
    monkeypatch.setattr(t3.logger, 'log_species_summary', mock.Mock(side_effect=second))
    raised, log = _execute(t3, monkeypatch)
    assert raised is first
    assert '\nERROR: T3 stops on an error. ValueError: the first\n' in log
    assert raised.__context__ is second


def test_ended_by_an_error_that_cannot_be_logged(minimal_project_directory, monkeypatch):
    """If the log cannot be written, T3 still raises the error of the iteration."""
    first = ValueError('the first')
    t3 = _build_t3_whose_rmg_step_raises(minimal_project_directory, first)
    monkeypatch.setattr(t3.logger, 'error', mock.Mock(side_effect=OSError('no space left on device')))
    raised, _ = _execute(t3, monkeypatch)
    assert raised is first


def test_ended_by_an_error_of_a_summary_alone(minimal_project_directory, monkeypatch):
    """If no error came before, T3 raises the error of the summary."""
    t3, _ = build_t3_for_loop(minimal_project_directory)
    error = RuntimeError('of the summary')
    monkeypatch.setattr(t3.logger, 'log_species_summary', mock.Mock(side_effect=error))
    raised, _ = _execute(t3, monkeypatch)
    assert raised is error


def _build_t3_with_rmg_folders(project_directory: str,
                               folders: dict[int, tuple[str | None, bool]],
                               ) -> tuple[T3, list]:
    """
    Build a T3 object of one iteration, so that the final RMG run is iteration 2, on existing iteration folders.

    Args:
        project_directory (str): The per-test project directory.
        folders (dict): For each iteration, the text of ``RMG.log`` (``None`` for no log) and whether a model is there.

    Returns:
        tuple[T3, list]: The T3 object, and the ``(iteration, restart_rmg)`` of each call of ``run_rmg()``, which is
                         a stand-in that leaves a completed run with a model.
    """
    t3 = _build_t3_for_one_iteration(project_directory)
    for iteration, (log, model) in folders.items():
        t3.set_paths(iteration=iteration)
        if log is None:
            os.makedirs(t3.paths['RMG'])
        else:
            _write_rmg_output(t3, log=log, model=model)
    t3.set_paths(iteration=1)
    calls = []

    def fake_run_rmg(restart_rmg):
        calls.append((t3.iteration, restart_rmg))
        _write_rmg_output(t3, log=RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK, model=True)

    t3.run_rmg = fake_run_rmg
    return t3, calls


COMPLETED_RMG_RUN = (RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK, True)


def test_restart_on_a_final_rmg_run_stopped_without_a_model_ends_t3(minimal_project_directory, monkeypatch):
    """A restart finds that the final RMG run stopped at its wall time without a model: T3 ends with the typed error."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory,
                                           {1: COMPLETED_RMG_RUN, 2: (RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK, False)})
    error, log = _execute(t3, monkeypatch)
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError)
    assert error.rmg_folder.endswith(os.path.join('iteration_2', 'RMG'))
    assert calls == []
    _assert_logged_before_the_footer(error, log)


@pytest.mark.parametrize('rmg_log, restart_rmg', [(RMG_LOG_KILLED_AFTER_A_SAVE, True), (None, False)],
                         ids=['killed', 'no log'])
def test_restart_does_the_final_rmg_run(minimal_project_directory, monkeypatch, rmg_log, restart_rmg):
    """A final RMG run that was killed is restarted, and one that never began is started."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN, 2: (rmg_log, False)})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert calls == [(2, restart_rmg)]
    assert t3.simulate_calls == []


@pytest.mark.parametrize('rmg_log', [RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK, RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK],
                         ids=['completed', 'wall-time stop'])
def test_restart_leaves_an_ended_final_rmg_run_alone(minimal_project_directory, monkeypatch, rmg_log):
    """A final RMG run that ended and left its model is not run again."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN, 2: (rmg_log, True)})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert calls == []
    assert t3.iteration == 2


def test_restart_of_arc_in_the_last_iteration_is_followed_by_the_final_rmg_run(minimal_project_directory, monkeypatch):
    """If the restart finishes ARC of the last iteration, the new calculations still get into a model."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN})
    t3.check_arc_status = lambda: (True, False)
    t3.run_arc = t3.process_arc_run = lambda **kwargs: None
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert calls == [(2, False)]


def test_restart_starts_no_rmg_beyond_the_final_run(minimal_project_directory, monkeypatch):
    """A folder beyond the final run, left from a larger ``max_T3_iterations``, starts nothing."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN, 3: (None, False)})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert calls == []


def test_the_final_run_after_a_restarted_iteration_is_not_a_restart(minimal_project_directory, monkeypatch):
    """The restart of RMG in the last iteration is not carried over to the final run, also if the time is over."""
    t3, calls = _build_t3_with_rmg_folders(minimal_project_directory, {1: (RMG_LOG_KILLED_AFTER_A_SAVE, False)})
    t3.determine_species_and_reactions_to_calculate = lambda: True
    t3.check_overtime = lambda: True
    t3.run_arc = t3.process_arc_run = lambda **kwargs: None
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert calls == [(1, True), (2, False)]


def test_restart_of_a_killed_final_rmg_run_starts_a_process(minimal_project_directory, tmp_path, monkeypatch):
    """The restarted final run goes through T3's own runner, and leaves its model."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory,
                                       {1: COMPLETED_RMG_RUN, 2: (RMG_LOG_KILLED_AFTER_A_SAVE, False)})
    del t3.run_rmg  # The real method again.
    spawned = _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK, model=True,
                                command='true')
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert len(spawned) == 1
    assert os.path.isfile(os.path.join(minimal_project_directory, 'iteration_2', 'RMG', 'cantera_from_ck',
                                       'chem_annotated.yaml'))
    assert log.count('T3 iteration 2 (just generating a model using RMG):') == 1


@pytest.mark.parametrize('stop', ['T3 timeout', 'RMG wall time', 'RMG wall time, restart'])
def test_a_stopped_rmg_run_with_a_model_goes_on(minimal_project_directory, tmp_path, monkeypatch, stop):
    """If the stopped run did leave its model, T3 goes on with it."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    t3.t3['options']['max_RMG_walltime'] = '00:00:00:01'
    log = RMG_LOG_KILLED_AFTER_A_SAVE if stop == 'T3 timeout' else RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK
    if stop == 'RMG wall time, restart':
        _write_rmg_output(t3, log=log, model=True)
    else:
        _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=log, model=True,
                          command='sleep 600' if stop == 'T3 timeout' else 'true')
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert t3.simulate_calls == [1]
    assert len(t3.rmg_species) > 0
    assert f'This RMG model has {len(t3.rmg_species)} species and {len(t3.rmg_reactions)} reactions in its core.' in log
    assert t3.rmg_exceptions_counter == (1 if stop == 'T3 timeout' else 0)


@pytest.mark.parametrize('model', [True, False])
def test_an_rmg_crash_is_counted_and_t3_goes_on(minimal_project_directory, tmp_path, monkeypatch, model):
    """A crash is not a stop: it is counted, warned about in the same words, and T3 goes on."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=RMG_LOG_KILLED_AFTER_A_SAVE, model=model, command='exit 1')
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert t3.rmg_exceptions_counter == 1
    assert t3.simulate_calls == [1]
    assert ('\n\nWARNING: RMG did not converge. This is the 1st exception raised by RMG.\n'
            'The maximum number of exceptions allowed is 10.\n\n'
            'RMG terminated, execution time: ') in log


def test_an_rmg_crash_over_the_allowed_number_ends_t3_as_before(minimal_project_directory, tmp_path, monkeypatch):
    """The limit on RMG exceptions still ends the run with its own error, also with no model file."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    t3.t3['options']['max_RMG_exceptions_allowed'] = 0
    _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=RMG_LOG_KILLED_AFTER_A_SAVE, model=False, command='exit 1')
    error, log = _execute(t3, monkeypatch)
    assert type(error) is ValueError
    assert str(error) == 'Terminating due to RMG exceptions.'
    assert ('\n\nERROR: This is the 1st exception raised by RMG.\nCannot allow more than 0 RMG exceptions during a T3 '
            'run.\nNot allowing additional exceptions, terminating.\n') in log
    assert t3.simulate_calls == []


def test_a_normal_rmg_run_logs_no_warning(minimal_project_directory, tmp_path, monkeypatch):
    """A run that RMG completed is neither counted nor warned about."""
    t3 = _build_t3_for_one_iteration(minimal_project_directory)
    _stand_in_for_rmg(t3, tmp_path, monkeypatch, log=RMG_LOG_HEAD + RMG_LOG_COMPLETED_BLOCK, model=True, command='true')
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert t3.rmg_exceptions_counter == 0
    assert t3.simulate_calls == [1]
    assert 'WARNING' not in log and 'ERROR' not in log
    assert f'This RMG model has {len(t3.rmg_species)} species and {len(t3.rmg_reactions)} reactions in its core.' in log


def _build_t3_with_budget(project_directory: str,
                          budget: str | None,
                          execution_type: str | None,
                          t3_block: dict | None = None,
                          ) -> T3:
    """
    Build the minimal T3 project from an input that sets ``max_RMG_walltime``, or that does not.

    Args:
        project_directory (str): The per-test project directory.
        budget (Optional[str]): The value of ``max_RMG_walltime``; ``None`` leaves the key out of the input.
        execution_type (Optional[str]): The value of ``rmg_execution_type``.
        t3_block (Optional[dict]): The whole ``t3`` block of the input, in place of the one with the budget.

    Returns:
        T3: The T3 object, with its paths set for iteration 1.
    """
    input_dict = read_yaml_file(os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'input.yml'))
    input_dict['project_directory'] = project_directory
    input_dict['rmg']['rmg_execution_type'] = execution_type
    options = input_dict['t3']['options']
    options.pop('max_RMG_walltime')
    if budget is not None:
        options['max_RMG_walltime'] = budget
    if t3_block is not None:
        input_dict['t3'] = t3_block
    t3 = T3(**input_dict)
    t3.iteration = 1
    t3.set_paths()
    return t3


def _read_rmg_walltime(t3: T3) -> str:
    """
    Read the wall time that T3 wrote into the RMG input file.

    Args:
        t3 (T3): The T3 object.

    Returns:
        str: The value of ``wallTime``.
    """
    with open(t3.paths['RMG input']) as f:
        return re.search(r"wallTime='(.*)'", f.read()).group(1)


# The columns: the budget, RMG's own limit, and the seconds to T3's kill.
@pytest.mark.parametrize('budget, rmg_limit, kill_s', [
    ('00:00:00:01', '00:00:00:01', 2),
    ('00:00:10:00', '00:00:08:00', 1200),
    ('00:00:15:00', '00:00:12:00', 1800),
    ('00:00:50:00', '00:00:40:00', 3900),
    ('00:02:00:00', '00:01:50:00', 8100),
    ('00:03:20:00', '00:03:10:00', 12900),
    (None, '00:05:42:00', 22500),
    ('01:00:00:00', '00:22:48:00', 87300),
    ('00:00:00:00', '00:00:00:00', None),
])
def test_one_budget_gives_the_limits_of_rmg_and_of_t3(minimal_project_directory, tmp_path, monkeypatch,
                                                      budget, rmg_limit, kill_s):
    """The RMG input file carries RMG's limit, and T3's runner waits for the kill time."""
    t3 = _build_t3_with_budget(minimal_project_directory, budget=budget, execution_type='incore')
    process = mock.Mock(returncode=0, **{'communicate.return_value': ('', '')})
    monkeypatch.setattr(rmg_runner_module, 'local_t3_path', str(tmp_path / '.t3'))
    monkeypatch.setattr(rmg_runner_module.subprocess, 'Popen', lambda *args, **kwargs: process)
    t3.run_rmg()
    process.communicate.assert_called_once()
    assert (_read_rmg_walltime(t3), process.communicate.call_args.kwargs['timeout']) == (rmg_limit, kill_s)


@pytest.mark.parametrize('budget, in_input, in_settings, rmg_limit', [
    (None, 'local', 'incore', '00:00:00:00'),
    (None, None, 'local', '00:00:00:00'),
    (None, None, 'incore', '00:05:42:00'),
    (None, 'incore', 'local', '00:05:42:00'),
    ('00:06:00:00', 'local', 'incore', '00:05:42:00'),
    ('00:06:00:00', None, 'local', '00:05:42:00'),
    ('00:02:00:00', 'local', 'incore', '00:01:50:00'),
    ('00:00:00:00', 'local', 'incore', '00:00:00:00'),
])
def test_a_local_run_without_a_value_keeps_no_limit(minimal_project_directory, monkeypatch,
                                                    budget, in_input, in_settings, rmg_limit):
    """Only a ``local`` run whose input sets no value has no limit; a written 6 hours is a value."""
    monkeypatch.setattr(rmg_runner_module, 'RMG_EXECUTION_TYPE', in_settings)
    t3 = _build_t3_with_budget(minimal_project_directory, budget=budget, execution_type=in_input)
    monkeypatch.setattr(t3_main, 'rmg_runner', lambda **kwargs: False)
    t3.run_rmg()
    assert _read_rmg_walltime(t3) == rmg_limit


@pytest.mark.parametrize('t3_block', [{}, {'options': {}}, {'options': {'max_T3_iterations': 2}}])
def test_a_local_run_with_an_absent_t3_block_keeps_no_limit(minimal_project_directory, monkeypatch, t3_block):
    """The ``t3`` block and its ``options`` may be absent. A value set on the object later does count."""
    t3 = _build_t3_with_budget(minimal_project_directory, budget=None, execution_type='local', t3_block=t3_block)
    monkeypatch.setattr(t3_main, 'rmg_runner', lambda **kwargs: False)
    t3.run_rmg()
    assert _read_rmg_walltime(t3) == '00:00:00:00'
    t3.t3['options']['max_RMG_walltime'] = '00:02:00:00'
    t3.run_rmg()
    assert _read_rmg_walltime(t3) == '00:01:50:00'


@pytest.mark.parametrize('budget, execution_type, line', [
    ('00:02:00:00', 'incore', 'RMG time budget (max_RMG_walltime): 00:02:00:00; RMG stops itself at 00:01:50:00; '
                              'T3 stops RMG after 8100 s.'),
    ('00:02:00:00', 'local', 'RMG time budget (max_RMG_walltime): 00:02:00:00; RMG stops itself at 00:01:50:00; '
                             'T3 sets no timer for a queue run.'),
    ('00:00:00:00', 'incore', 'RMG time budget (max_RMG_walltime): no limit.'),
    (None, 'local', 'RMG time budget (max_RMG_walltime): no limit.'),
])
def test_the_time_budget_is_logged_once_per_rmg_run(minimal_project_directory, monkeypatch,
                                                    budget, execution_type, line):
    """One line states the budget, RMG's limit and T3's kill time."""
    t3 = _build_t3_with_budget(minimal_project_directory, budget=budget, execution_type=execution_type)
    monkeypatch.setattr(t3_main, 'rmg_runner', lambda **kwargs: False)
    t3.run_rmg()
    with open(os.path.join(minimal_project_directory, 't3.log')) as f:
        log = f.read()
    assert log.count('RMG time budget') == log.count(f'\n{line}\n') == 1


def test_an_rmg_walltime_stop_is_a_warning_that_names_the_option(minimal_project_directory):
    """The line on RMG's own stop says that the model may be incomplete, and what to raise."""
    t3 = _t3_with_rmg_log(minimal_project_directory, 1, RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK)
    t3.restart()
    with open(os.path.join(minimal_project_directory, 't3.log')) as f:
        log = f.read()
    assert ('\nWARNING: RMG stopped at its wall time for iteration 1, stop time 2026-11-07 09:07:29 '
            '(from execution-time); not restarting RMG. The model may be incomplete: '
            'raise max_RMG_walltime to give RMG more time, or set it to 00:00:00:00 for no limit.\n') in log


def test_max_t3_walltime_run_out_in_the_pdep_sa_ends_the_run(minimal_project_directory):
    """T3WalltimeExceeded from the P-dep SA step logs the time limit, skips the final RMG run and logs the summaries."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.t3['options']['max_T3_walltime'] = '00:01:00:00'
    t3.t3['options']['max_T3_iterations'] = 2
    t3.t3['sensitivity'] = None
    t3.qm['species'], t3.qm['reactions'] = [], []
    t3.restart = lambda: (0, True, False)
    rmg_iterations = []
    t3.run_rmg = lambda *a, **k: rmg_iterations.append(t3.iteration)
    t3.determine_species_and_reactions_to_calculate = mock.Mock(side_effect=T3WalltimeExceeded())
    t3._generate_flux_diagrams = lambda: None
    t3.t0 = datetime.datetime.now()
    with mock.patch.object(t3.logger, 'log_max_time_reached') as log_max_time_reached, \
            mock.patch.object(t3.logger, 'log_species_summary') as log_species_summary, \
            mock.patch.object(t3.logger, 'log_reactions_summary') as log_reactions_summary:
        t3.execute()
    log_max_time_reached.assert_called_once()
    assert rmg_iterations == [1]
    log_species_summary.assert_called_once()
    log_reactions_summary.assert_called_once()


def test_remaining_max_t3_walltime(minimal_project_directory):
    """The remaining budget is None without a limit, and the limit minus the elapsed time with one."""
    t3 = run_minimal(project_directory=minimal_project_directory)
    t3.t3['options']['max_T3_walltime'] = None
    assert t3._remaining_max_t3_walltime_s() is None
    t3.t3['options']['max_T3_walltime'] = '00:01:00:00'
    t3.t0 = datetime.datetime.now() - datetime.timedelta(minutes=10)
    assert 2990 < t3._remaining_max_t3_walltime_s() <= 3000
    t3.t0 = datetime.datetime.now() - datetime.timedelta(hours=2)
    assert t3._remaining_max_t3_walltime_s() < 0


RATE_SMILES = {'H': '[H]', 'CH4': 'C', 'H2': '[H][H]', 'CH3': '[CH3]', 'OH': '[OH]', 'H2O': 'O',
               'C2H5': 'C[CH2]', 'C2H4': 'C=C'}
REFINED_RXN = 'OH + CH4 <=> H2O + CH3'
NO_THERMO = 'Arkane found no rotational symmetry'


def make_reaction(label: str, **kwargs) -> T3Reaction:
    """Return a reaction of species of ``RATE_SMILES`` from its label."""
    r_species, p_species = ([T3Species(label=spc, smiles=RATE_SMILES[spc]) for spc in side.split(' + ')]
                            for side in label.split(' <=> '))
    return T3Reaction(r_species=r_species, p_species=p_species, **kwargs)


def make_ho2(status: T3Status) -> T3Species:
    """Return HO2, whose thermo is an estimate in the RMG model of the stand-in, as a species that T3 asked for."""
    return T3Species(label='HO2', key=0, qm_label='s0_HO2', smiles='[O]O', thermo_method='GAV',
                     reasons=['(i 1) All core species'], t3_status=status)


def write_kinetics_library(folder: str, labels: list[str], unknown_rate_class: bool = False):
    """Write an RMG kinetics library folder with one entry per reaction label."""
    os.makedirs(folder, exist_ok=True)
    library = Library(name='lib', entries=[Entry(index=i + 1, label=label,
                                                 kinetics=Arrhenius(A=(1e6, 'cm^3/(mol*s)'), n=2.0, Ea=(40.0, 'kJ/mol')))
                                           for i, label in enumerate(labels)])
    with open(os.path.join(folder, 'reactions.py'), 'w') as f:
        f.write(write_library_to_string(library))
        if unknown_rate_class:
            f.write("\nentry(index=99, label='A <=> B', kinetics=StickingCoefficient(A=0.1, n=0, Ea=(0, 'kJ/mol')))\n")
    with open(os.path.join(folder, 'dictionary.txt'), 'w') as f:
        f.write('')


def write_arc_run(t3: T3,
                  species: dict[str, bool],
                  reactions: dict[str, bool] | None = None,
                  thermo_failures: dict[str, str] | None = None,
                  errors: dict[str, str] | None = None,
                  rates: list[str] | None = None,
                  unknown_rate_class: bool = False,
                  no_entry: list[str] | None = None,
                  ):
    """
    Write the files of an ARC run that ended, in the ARC folder of the current paths of ``t3``.

    Args:
        t3 (T3): The T3 object, with its species, reactions and paths set.
        species (dict[str, bool]): What ARC says as ``success``, per species label.
        reactions (dict[str, bool]): What ARC says as ``success``, per reaction label.
        thermo_failures (dict[str, str]): The cause per species for which ARC's thermo step failed. These species, and
                                          the ones without success, are not in ARC's thermo library.
        errors (dict[str, str]): ARC's errors text per species label.
        rates (list[str]): The reactions with an entry in ARC's kinetics library; ``None`` leaves its folder out.
        unknown_rate_class (bool): Whether the kinetics library also has an entry that T3 cannot read.
        no_entry (list[str]): The species that are not in ARC's thermo library because ARC was asked for no entry.
    """
    reactions, thermo_failures, errors = reactions or dict(), thermo_failures or dict(), errors or dict()
    output = os.path.join(t3.paths['ARC'], 'output')
    os.makedirs(output, exist_ok=True)
    save_yaml_file(path=t3.paths['ARC info'],
                   content={'species': [{'label': label, 'success': success} for label, success in species.items()],
                            'reactions': [{'label': label, 'success': success} for label, success in reactions.items()]})
    save_yaml_file(path=os.path.join(output, 'output.yml'), content={
        'species': [arc_thermo_record(label, statmech_failure={'step': 'thermo', 'cause': thermo_failures[label]}
                                      if label in thermo_failures else None) for label in species],
        'reactions': [{'label': label, 'kinetics': {'n': 2.0} if label in (rates or []) else None} for label in reactions]})
    save_yaml_file(path=t3.paths['ARC status'],
                   content={label: {'job_types': {'opt': True}, 'errors': errors.get(label, '')} for label in species})
    entries = {spc.qm_label: spc.mol.to_smiles() for spc in t3.species.values()
               if species.get(spc.qm_label) and spc.qm_label not in thermo_failures
               and spc.qm_label not in (no_entry or [])}
    if entries:
        write_thermo_library(path=t3.paths['ARC thermo lib'], entries=entries)
    if rates is not None:
        write_kinetics_library(t3.paths['ARC kinetics lib'], labels=rates, unknown_rate_class=unknown_rate_class)
    with open(t3.paths['ARC log'], 'w') as f:
        f.write('ARC execution terminated on Sat Nov  7 10:00:00 2026\n')


def stand_in_for_arc(t3: T3, **arc_run) -> list[list[str]]:
    """
    Let ``write_arc_run()`` take the place of ARC. What T3 does with these files is not replaced.

    Args:
        t3 (T3): The T3 object.
        **arc_run: The arguments of ``write_arc_run()``.

    Returns:
        list[list[str]]: Filled with the labels of the species that each ARC run gets, as it begins.
    """
    asked = []

    def fake_run_arc(input_file_path=None, arc_kwargs=None):
        asked.append([species.label for species in arc_kwargs['species']] if arc_kwargs is not None else [])
        write_arc_run(t3, **arc_run)

    t3.run_arc = fake_run_arc
    return asked


def build_t3_for_loop(project_directory: str, max_iterations: int = 4) -> tuple[T3, list]:
    """Return a T3 object of one core tolerance with a stand-in for RMG, and the list of the RMG runs."""
    t3, rmg_runs = _build_t3_with_rmg_folders(project_directory, {})
    t3.t3['options']['max_T3_iterations'] = max_iterations
    t3.rmg['model']['core_tolerance'] = [0.01]
    return t3, rmg_runs


def build_t3_with_interrupted_arc(project_directory: str, *reactions: T3Reaction) -> T3:
    """
    Return a T3 object that finds the ARC run of iteration 1 interrupted, so that ``execute()`` runs ARC again,
    processes it, and ends with the final RMG run.

    Args:
        project_directory (str): The per-test project directory.
        *reactions (T3Reaction): The reactions that T3 asked for. Their species are asked for too.
    """
    t3, _ = _build_t3_with_rmg_folders(project_directory, {1: COMPLETED_RMG_RUN})
    for reaction in reactions:
        t3.add_reaction(reaction, reasons='(i 1) the most sensitive reaction for H')
    os.makedirs(t3.paths['ARC'])
    save_yaml_file(path=t3.paths['ARC restart'], content={'project': 'test'})
    return t3


def execute_rate_run(project_directory: str,
                     monkeypatch,
                     judged: str = 'H + CH4 <=> H2 + CH3',
                     success: bool = True,
                     compute_rates: bool | None = None,
                     library: bool = True,
                     unknown_rate_class: bool = False,
                     **judged_kwargs,
                     ) -> tuple[T3, str]:
    """
    Execute T3 on an ARC run with no rate for the judged reaction (key 0) and with a rate for the other one (key 1).

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        judged (str): The label of the judged reaction.
        success (bool): What ARC says as ``success`` of the judged reaction.
        compute_rates (bool): The key of the ``qm`` block; ``None`` leaves it out.
        library (bool): Whether ARC wrote a kinetics library.
        unknown_rate_class (bool): Whether that library has an entry that T3 cannot read.
        **judged_kwargs: Further arguments of the judged reaction.

    Returns:
        tuple[T3, str]: The T3 object and the text of ``t3.log``.
    """
    t3 = build_t3_with_interrupted_arc(project_directory, make_reaction(judged, **judged_kwargs), make_reaction(REFINED_RXN))
    if compute_rates is not None:
        t3.qm['compute_rates'] = compute_rates
    stand_in_for_arc(t3, species={species.qm_label: True for species in t3.species.values()},
                     reactions={t3.reactions[0].qm_label: success, t3.reactions[1].qm_label: True},
                     rates=[t3.reactions[1].qm_label] if library else None, unknown_rate_class=unknown_rate_class)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    return t3, log


def rate_warnings(log: str) -> list[str]:
    """Return the warnings of a log on reactions whose rate is not refined."""
    return [line for line in log.splitlines() if line.startswith('WARNING: The rate of reaction ')]


def end_block(log: str) -> list[str]:
    """Return the lines between the summaries and the footer that say what was refined, and check that they are there."""
    lines = log[log.index('Reactions Summary:'):log.index('Total T3 execution time:')].splitlines()
    starts = [i for i, line in enumerate(lines) if line.startswith(('Not refined (', 'All ', 'T3 asked for no '))]
    assert len(starts) == 1, 'there is not one end block'
    return [line for line in lines[starts[0]:] if line]


@pytest.mark.parametrize('success', [True, False], ids=['old ARC', 'new ARC'])
def test_arc_verdict_reaction_without_a_rate(minimal_project_directory, monkeypatch, success):
    """A reaction that ARC left out of its library is not refined, whatever ARC says as its success."""
    t3, log = execute_rate_run(minimal_project_directory, monkeypatch, success=success)
    judged = t3.reactions[0].qm_label
    assert t3.reactions[0].t3_status == (T3Status.SKIPPED if success else T3Status.FAILED)
    assert rate_warnings(log) == ([f'WARNING: The rate of reaction {judged} is not refined: ARC left it out of its '
                                   f'kinetics library (ARC computed no rate). RMG will use its own estimate.']
                                  if success else [])
    assert t3.reactions[1].t3_status == T3Status.CONVERGED
    with open(os.path.join(t3.paths['T3 kinetics lib'], 'reactions.py')) as f:
        assert [entry.label for entry in parse_rmg_library(f.read()).entries] == [t3.reactions[1].qm_label]
    assert end_block(log) == ['Not refined (1); RMG uses its own estimate unless the cause says otherwise:',
                              f'{judged} (status: {"Skipped" if success else "Failed"}, cause: ARC computed no rate)']


def test_arc_verdict_no_kinetics_library(minimal_project_directory, monkeypatch):
    """No reaction is refined if ARC wrote no kinetics library, and T3 goes on."""
    t3, log = execute_rate_run(minimal_project_directory, monkeypatch, library=False)
    assert [reaction.t3_status for reaction in t3.reactions.values()] == [T3Status.SKIPPED, T3Status.SKIPPED]
    assert len(rate_warnings(log)) == 2
    assert len(end_block(log)) == 3
    assert 'ERROR' not in log


def test_arc_verdict_rates_not_asked_for(minimal_project_directory, monkeypatch):
    """Without a request for rates, the reaction is as ARC said."""
    t3, log = execute_rate_run(minimal_project_directory, monkeypatch, compute_rates=False)
    assert [reaction.t3_status for reaction in t3.reactions.values()] == [T3Status.CONVERGED, T3Status.CONVERGED]
    assert 'WARNING' not in log


def test_arc_verdict_unknown_rate_class(minimal_project_directory, monkeypatch):
    """A library that T3 cannot read is one warning; it does not end T3 and does not count as no rate."""
    t3, log = execute_rate_run(minimal_project_directory, monkeypatch, unknown_rate_class=True)
    assert [reaction.t3_status for reaction in t3.reactions.values()] == [T3Status.CONVERGED, T3Status.CONVERGED]
    assert log.count('WARNING') == log.count('WARNING: Could not read the kinetics library ') == 1


def test_arc_verdict_path_reaction_of_a_network(minimal_project_directory, monkeypatch):
    """T3 uses the captured transition state of a network's path reaction, so its rate may be absent."""
    t3, log = execute_rate_run(minimal_project_directory, monkeypatch, judged='C2H5 <=> C2H4 + H',
                               is_pressure_dependent=True, ts_label='T3PDep_network4_2_TS9')
    assert [reaction.t3_status for reaction in t3.reactions.values()] == [T3Status.CONVERGED, T3Status.CONVERGED]
    assert 'WARNING' not in log


@pytest.mark.parametrize('success', [True, False], ids=['old ARC', 'new ARC'])
def test_arc_verdict_species_without_thermo_is_settled(minimal_project_directory, monkeypatch, success):
    """A species without thermo asks for nothing more when RMG gives the same model again."""
    t3, _ = build_t3_for_loop(minimal_project_directory)
    t3.t3['options']['all_core_species'] = True
    stand_in_for_arc(t3, species={'s0_HO2': success, 's1_H2O2': True}, thermo_failures={'s0_HO2': NO_THERMO})
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert re.findall('Additional calculations required: (.*)', log) == ['True', 'False']
    status = T3Status.SKIPPED if success else T3Status.FAILED
    assert [species.t3_status for species in t3.species.values()] == [status, T3Status.CONVERGED]
    assert end_block(log) == ['Not refined (1); RMG uses its own estimate unless the cause says otherwise:',
                              f's0_HO2 (status: {"Skipped" if success else "Failed"}, '
                              f'cause: ARC computed no thermo: {NO_THERMO})']


def test_no_thermo_is_not_said_of_a_species_that_failed(minimal_project_directory):
    """ARC has no thermo for a species whose jobs failed either. The cause is that of the jobs alone."""
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    t3.species = {0: make_ho2(T3Status.PENDING)}
    write_arc_run(t3, species={'s0_HO2': False}, errors={'s0_HO2': 'SCF failed'})
    save_yaml_file(path=os.path.join(t3.paths['ARC'], 'output', 'output.yml'),
                   content={'species': [arc_thermo_record('s0_HO2', converged=False, thermo=None)]})
    t3.process_arc_run()
    assert get_states(t3) == {'s0_HO2': (T3Status.FAILED, 'ARC errors: SCF failed')}


@pytest.mark.parametrize('failed_from_the_start', [False, True])
def test_arc_verdict_failed_species_ends_the_loop(minimal_project_directory, monkeypatch, failed_from_the_start):
    """A failed species starts no ARC run without species, and no further RMG run."""
    t3, rmg_runs = build_t3_for_loop(minimal_project_directory)
    if failed_from_the_start:
        t3.species = {0: make_ho2(T3Status.FAILED)}
    else:
        t3.t3['options']['all_core_species'] = True
    asked = stand_in_for_arc(t3, species={'s0_HO2': False, 's1_H2O2': True}, errors={'s0_HO2': 'SCF failed'})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    expected_asked = [] if failed_from_the_start else [['s0_HO2', 's1_H2O2']]
    expected_rmg_runs = [(1, False)] if failed_from_the_start else [(1, False), (2, False)]
    assert (asked, rmg_runs) == (expected_asked, expected_rmg_runs)


def test_arc_verdict_pending_species_that_nothing_queues_does_not_ask_for_arc(minimal_project_directory, monkeypatch):
    """A species that is pending from before and that nothing queues starts no ARC run, and T3 says so."""
    t3, rmg_runs = build_t3_for_loop(minimal_project_directory)
    t3.species = {0: make_ho2(T3Status.PENDING)}
    asked = stand_in_for_arc(t3, species={'s0_HO2': True})
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert asked == []
    assert [iteration for iteration, _ in rmg_runs] == [1]
    assert t3.species[0].t3_status == T3Status.PENDING
    warnings = [line for line in log.splitlines() if line.startswith('WARNING')]
    assert len(warnings) == 1 and 'not queued again: s0_HO2.' in warnings[0]


def execute_mixed_run(project_directory: str, monkeypatch) -> tuple[T3, str]:
    """Execute T3 on an ARC run that leaves H failed, CH4 skipped, H2 pending, CH3 converged, and their reaction failed."""
    t3 = build_t3_with_interrupted_arc(project_directory, make_reaction('H + CH4 <=> H2 + CH3'))
    for species in t3.species.values():
        species.thermo_method = ThermoMethod.GAV
    assert [species.qm_label for species in t3.species.values()] == ['s0_H', 's1_CH4', 's2_H2', 's3_CH3']
    stand_in_for_arc(t3, species={'s0_H': False, 's1_CH4': True, 's3_CH3': True},
                     reactions={t3.reactions[0].qm_label: False},
                     errors={'s0_H': 'SCF failed'}, thermo_failures={'s1_CH4': NO_THERMO})
    error, log = _execute(t3, monkeypatch)
    assert error is None
    return t3, log


MIXED_END_BLOCK = ['Not refined (4); RMG uses its own estimate unless the cause says otherwise:',
                   's0_H (status: Failed, cause: ARC errors: SCF failed)',
                   f's1_CH4 (status: Skipped, cause: ARC computed no thermo: {NO_THERMO})',
                   's2_H2 (status: Pending, cause: not computed before T3 ended)',
                   's0_H + s1_CH4 <=> s2_H2 + s3_CH3 (status: Failed, cause: ARC computed no rate)']


def test_arc_verdict_end_block_names_what_is_not_refined(minimal_project_directory, monkeypatch):
    """The end block has one line for each species and reaction that is not converged."""
    t3, log = execute_mixed_run(minimal_project_directory, monkeypatch)
    assert t3.species[3].t3_status == T3Status.CONVERGED
    assert end_block(log) == MIXED_END_BLOCK


def test_arc_verdict_end_block_of_a_refined_model(minimal_project_directory, monkeypatch):
    """The end block says that all is refined."""
    t3 = build_t3_with_interrupted_arc(minimal_project_directory, make_reaction(REFINED_RXN))
    label = t3.reactions[0].qm_label
    stand_in_for_arc(t3, species={species.qm_label: True for species in t3.species.values()},
                     reactions={label: True}, rates=[label])
    _, log = _execute(t3, monkeypatch)
    assert end_block(log) == ['All 4 species and 1 reactions that T3 asked for were refined.']


def test_arc_verdict_end_block_with_nothing_asked(minimal_project_directory, monkeypatch):
    """The end block says that T3 asked for nothing."""
    t3, rmg_runs = build_t3_for_loop(minimal_project_directory)
    _, log = _execute(t3, monkeypatch)
    assert rmg_runs == [(1, False)]
    assert end_block(log) == ['T3 asked for no species and no reaction.']


@pytest.mark.parametrize('end', ['time limit', 'time limit in a step', 'RMG without a model'])
def test_arc_verdict_end_block_at_an_early_end(minimal_project_directory, monkeypatch, end):
    """The end block is there when T3 ends early, after the summaries and before the footer."""
    t3, _ = build_t3_for_loop(minimal_project_directory)
    t3.species = {0: make_ho2(T3Status.PENDING)}
    t3.idt_refusal_summaries = {1: 'one point'}
    stand_in_for_arc(t3, species={})
    if end == 'time limit':
        t3.rmg['model']['core_tolerance'] = [0.1, 0.01]  # with one, the loop would end before the time check
        t3.t3['options']['max_T3_walltime'] = '00:00:01:00'
        t3.t0 = datetime.datetime.now() - datetime.timedelta(hours=1)
    elif end == 'time limit in a step':
        t3.run_rmg = mock.Mock(side_effect=T3WalltimeExceeded())
    else:
        t3.run_rmg = lambda restart_rmg: _write_rmg_output(t3, log=RMG_LOG_HEAD + RMG_LOG_WALLTIME_BLOCK, model=False)
    error, log = _execute(t3, monkeypatch)
    assert isinstance(error, t3_main.RMGStoppedWithoutModelError) is (end == 'RMG without a model')
    assert ('Terminating T3 due to time limit.' in log) is (end != 'RMG without a model')
    assert end_block(log) == ['Not refined (1); RMG uses its own estimate unless the cause says otherwise:',
                              's0_HO2 (status: Pending, cause: not computed before T3 ended)']
    assert log.index('Iteration 1: one point') < log.index('Not refined (') < log.index('Total T3 execution time:')


def test_first_stage_line_at_the_end_of_the_run(minimal_project_directory, monkeypatch):
    """Of two iterations, the second one has IDT points that ran to a later end: one line for it at the end of T3."""
    t3, _ = build_t3_for_loop(minimal_project_directory)
    t3.rmg['model']['core_tolerance'] = [0.1, 0.01]
    t3.t3['sensitivity'].update({'adapter': None, 'global_observables': ['IDT']})
    simulated = []

    def fake_simulate_factory(**kwargs):
        simulated.append((t3.iteration, kwargs['simulate_method']))
        return mock.Mock(refusal_summary=None, get_sa_coefficients=lambda: None,
                         partial_ignition_summary='three points ran longer' if t3.iteration == 2 else None)

    monkeypatch.setattr(t3_main, 'simulate_factory', fake_simulate_factory)
    t3.execute()
    assert simulated == [(1, 'CanteraIDT'), (2, 'CanteraIDT')]
    with open(os.path.join(t3.project_directory, 't3.log')) as f:
        log = f.read()
    assert re.findall(r'Iteration (\d+): (.*)', log) == [('2', 'three points ran longer')]
    assert log.index('three points ran longer') < log.index('Total T3 execution time:')


def _execute_with_sa(project_directory: str,
                     monkeypatch,
                     bad_runs: int,
                     network: type = CrawlingNetwork,
                     mismatches: int = 0,
                     idt: bool = True,
                     **sensitivity,
                     ) -> SimpleNamespace:
    """
    Execute two iterations of T3 with its own simulations and with stand-ins for RMG and ARC. The model of both
    iterations is that of the stand-in for RMG, H is the observable, and the mixture ignites. ARC computes nothing, so
    what is picked in iteration 1 can be picked in iteration 2 again.

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        bad_runs (int): How many runs of the simulation for the observables have the bad ``network`` in iteration 2.
        network (type, optional): The class of the bad network.
        mismatches (int, optional): How many coefficients of iteration 2 the check calls a mismatch.
        idt (bool, optional): Whether ignition times are asked for too.
        **sensitivity: Further keys of the ``sensitivity`` block.

    Returns:
        SimpleNamespace: The T3 object, the ``error`` that left ``execute()``, the ``log``, and per iteration the
        ``networks`` of the simulation for the observables, the ``sa_dict`` at the picks, the ``idt`` adapter, and the
        ``paths``.
    """
    t3, _ = build_t3_for_loop(project_directory, max_iterations=2)
    t3.rmg['model']['core_tolerance'] = [0.1, 0.01]
    t3.rmg['reactors'][0]['termination_time'] = [0.5, 's']  # It ignites at 0.189 s.
    for species in t3.rmg['species']:
        species['SA_observable'] = species['label'] == 'H'
    t3.t3['sensitivity'].update({'adapter': 'CanteraConstantUV', 'global_observables': ['IDT'] if idt else None,
                                 'max_sa_workers': 1, 'idt_sa_top_rop_reactions': 2, 'idt_sa_top_rop_species': 1,
                                 **sensitivity})
    run = SimpleNamespace(t3=t3, error=None, networks=dict(), sa_dict=dict(), idt=dict(), paths=dict())
    t3.run_arc = lambda arc_kwargs: arc_kwargs.update({'species': list(), 'reactions': list()})
    t3.process_arc_run = lambda: None
    real_network, real_find_mismatches = ct.ReactorNet, sa_check.find_mismatches
    real_picks = t3.determine_species_and_reactions_to_calculate

    def make_adapter(**kwargs):
        run.paths[t3.iteration] = kwargs['paths']
        adapter = simulate_factory(**kwargs)
        if kwargs['simulate_method'] == 'CanteraIDT':
            run.idt[t3.iteration] = adapter
            return adapter
        real_simulate, made = adapter.simulate, list()
        run.networks[t3.iteration] = made

        def make_network(reactors):
            is_bad = t3.iteration == 2 and len(made) < bad_runs
            made.append((network if is_bad else real_network)(reactors))
            return made[-1]

        def simulate():
            with mock.patch.object(ct, 'ReactorNet', side_effect=make_network):
                real_simulate()

        adapter.simulate = simulate
        return adapter

    def pick():
        run.sa_dict[t3.iteration] = t3.sa_dict
        return real_picks()

    monkeypatch.setattr(t3_main, 'simulate_factory', make_adapter)
    monkeypatch.setattr(sa_check, 'find_mismatches', lambda checks, threshold: checks[:mismatches]
                        if mismatches and t3.iteration == 2 else real_find_mismatches(checks, threshold))
    t3.determine_species_and_reactions_to_calculate = pick
    try:
        t3.execute()
    except Exception as e:
        run.error = e
    with open(os.path.join(project_directory, 't3.log')) as f:
        run.log = f.read()
    return run


def _reasons_of_the_observable(t3: T3) -> list[str]:
    """The reasons of T3's species and reactions that come from the coefficients of H."""
    return [reason for entry in list(t3.species.values()) + list(t3.reactions.values()) for reason in entry.reasons
            if ' for H(3)' in reason]


def _sa_file(run: SimpleNamespace, iteration: int) -> dict:
    """The content of the file with the coefficients of an iteration."""
    return read_yaml_file(run.paths[iteration]['SA coefficients'])


def _assert_goes_on_without_sa(run: SimpleNamespace, reason: str) -> None:
    """
    T3 came to its normal end. Iteration 1 has coefficients and picks from them; iteration 2 has none, says so with the
    ``reason`` in its file and in the log, and has its ignition time and the sensitivities of that.
    """
    assert run.error is None
    assert run.sa_dict[1]['kinetics'] and run.sa_dict[2] is None
    reasons = _reasons_of_the_observable(run.t3)
    assert reasons and all(reason_of_pick.startswith('(i 1) ') for reason_of_pick in reasons)
    assert sorted(_sa_file(run, 1)) == ['conditions', 'metadata']
    content = _sa_file(run, 2)
    assert list(content) == ['metadata'] and content['metadata']['iteration'] == 2
    assert reason in content['metadata']['no_coefficients']
    idt = run.idt[2]
    assert idt.reactor_idt_dict[0][0][1.0][1000.0] == pytest.approx(0.189, rel=1e-2)
    assert idt.idt_sa_dict['kinetics']['IDT'][0][0][1.0][1000.0]
    assert os.path.isfile(run.paths[2]['SA IDT dict'])
    errors = [line for line in run.log.splitlines() if line.startswith('ERROR: T3 goes on without ')]
    assert len(errors) == 1 and 'of H in iteration 2' in errors[0] and reason in errors[0]
    assert "T3's sa_dict was None" not in run.log
    end = run.log[run.log.index('Reactions Summary:'):]
    assert len(re.findall(r'Iteration 2: .*sensitivity coefficients of H', end)) == 1 and 'Iteration 1:' not in end
    # What a later reader gets from this file is "none" too, also if it has other coefficients at hand.
    run.t3.paths, run.t3.sa_dict = run.paths[2], run.sa_dict[1]
    run.t3.load_sa_coefficients()
    assert run.t3.sa_dict is None


def test_without_sa_t3_goes_on_after_two_crawls(minimal_project_directory, monkeypatch):
    """The simulation for the observables crawls in both tries, and ignition times are asked for: T3 goes on."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=2)
    _assert_goes_on_without_sa(run, reason='crawls after the ignition')
    assert [network.atol_sensitivity for network in run.networks[2]] == [1e-6, 1e-4]


def test_without_sa_as_the_only_source_of_picks_t3_ends(minimal_project_directory, monkeypatch):
    """The same without ignition times: nothing else could pick, so the error ends T3, after the second try."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=2, idt=False)
    assert isinstance(run.error, SolverStalledError) and 'crawls after the ignition' in str(run.error)
    assert [network.atol_sensitivity for network in run.networks[2]] == [1e-6, 1e-4]
    assert list(run.sa_dict) == [1]
    assert 'ERROR: T3 stops on the error above, a SolverStalledError.' in run.log
    assert run.log.count(str(run.error)) == 1


@pytest.mark.parametrize('idt', [True, False], ids=['ignition too', 'only source'])
def test_without_sa_that_the_check_refuses_after_a_second_try(minimal_project_directory, monkeypatch, idt):
    """The second try comes to its end, but two of its coefficients are a mismatch: as if it had crawled too."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=1, mismatches=2, idt=idt)
    assert [network.atol_sensitivity for network in run.networks[2]][:2] == [1e-6, 1e-4]
    if idt:
        _assert_goes_on_without_sa(run, reason='2 mismatches')
        assert _sa_file(run, 2)['metadata']['looser_run']['checked'] is True
    else:
        assert isinstance(run.error, SolverStalledError) and '2 mismatches' in str(run.error)
        assert list(run.sa_dict) == [1]


def test_without_sa_check_the_looser_coefficients_are_used(minimal_project_directory, monkeypatch):
    """The second try comes to its end, and the user wants no check: T3 picks from it; the log and the record say so."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=1, idt=False, check_coefficients=False)
    assert run.error is None
    assert run.sa_dict[2]['kinetics']
    assert any(reason.startswith('(i 2) ') for reason in _reasons_of_the_observable(run.t3))
    assert 'looser_run' not in _sa_file(run, 1)['metadata']
    content = _sa_file(run, 2)
    assert content['conditions']
    assert content['metadata']['looser_run'] == {'atol': 1e-4, 'first_atol': 1e-6, 'conditions': '1 of 1',
                                                 'from_condition': 'T = 1000 K, P = 1 bar', 'checked': False}
    warnings = [line for line in run.log.splitlines() if 'looser and not checked' in line]
    assert len(warnings) == 1 and warnings[0].startswith('WARNING: ')
    assert 'ERROR' not in run.log


def test_without_sa_second_try_a_mismatch_only_warns(minimal_project_directory, monkeypatch):
    """A mismatch after a first try: one warning, T3 picks from the coefficients, and the record has no second try."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=0, mismatches=2, idt=False)
    assert run.error is None
    assert run.sa_dict[2]['kinetics']
    assert any(reason.startswith('(i 2) ') for reason in _reasons_of_the_observable(run.t3))
    content = _sa_file(run, 2)
    assert content['conditions'] and sorted(content['metadata']) == ['adapter', 'iteration', 'observables']
    warnings = [line for line in run.log.splitlines() if line.startswith('WARNING') and 'finite differences' in line]
    assert len(warnings) == 1 and warnings[0].startswith('WARNING: 2 of ')
    assert 'ERROR' not in run.log


def test_without_sa_t3_goes_on_at_a_given_temperature(minimal_project_directory, monkeypatch):
    """At a given temperature a run that stands still has no second try. T3 goes on without its coefficients too."""
    run = _execute_with_sa(minimal_project_directory, monkeypatch, bad_runs=1, network=StandingNetwork,
                           adapter='CanteraConstantTP')
    _assert_goes_on_without_sa(run, reason='no second try at a given temperature')
    assert [network.atol_sensitivity for network in run.networks[2]] == [1e-14]


def test_arc_verdict_causes_survive_a_restart(minimal_project_directory, monkeypatch):
    """A new T3 object on the same folder ends with the same block."""
    _, log = execute_mixed_run(minimal_project_directory, monkeypatch)
    assert end_block(log) == MIXED_END_BLOCK
    restarted, rmg_runs = _build_t3_with_rmg_folders(minimal_project_directory, {})
    error, log = _execute(restarted, monkeypatch)
    assert error is None
    assert rmg_runs == []
    assert end_block(log) == MIXED_END_BLOCK


def test_arc_verdict_project_without_stored_causes(minimal_project_directory, monkeypatch):
    """A project of an older T3 has no causes, which is said and is no error."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN, 2: COMPLETED_RMG_RUN})
    t3.species = {0: make_ho2(T3Status.FAILED)}
    t3.dump_species_and_reactions()
    path = os.path.join(minimal_project_directory, 'species.yml')
    stored = read_yaml_file(path)
    assert sorted(stored[0]['extensions']['t3']) == sorted(T3_SPECIES_METADATA_KEYS)
    restarted, _ = _build_t3_with_rmg_folders(minimal_project_directory, {})
    error, log = _execute(restarted, monkeypatch)
    assert error is None
    assert end_block(log) == ['Not refined (1); RMG uses its own estimate unless the cause says otherwise:',
                              's0_HO2 (status: Failed, cause: cause unknown)']


def test_arc_verdict_stored_reactions_are_loaded(minimal_project_directory):
    """A restart gives back the reactions that T3 stored, on the species that T3 stored."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory, {})
    t3.add_reaction(make_reaction('H + CH4 <=> H2 + CH3'), reasons='asked')
    t3.add_reaction(make_reaction('C2H5 <=> C2H4 + H', is_pressure_dependent=True, ts_label='T3PDep_network4_2_TS9'),
                    reasons='asked')
    t3.dump_species_and_reactions()
    restarted, _ = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN})
    restarted.restart()
    assert list(restarted.reactions) == [0, 1]

    def stored_fields(reaction: T3Reaction) -> dict:
        return {name: value for name, value in reaction.as_dict().items() if name not in ('r_species', 'p_species')}

    for key, reaction in restarted.reactions.items():
        assert stored_fields(reaction) == stored_fields(t3.reactions[key])
        for side in ('r_species', 'p_species'):
            assert {species.label for species in getattr(reaction, side)} == \
                {species.label for species in getattr(t3.reactions[key], side)}
        assert all(any(species is stored for stored in restarted.species.values())
                   for species in reaction.r_species + reaction.p_species)


def restart_after_arc(project_directory: str,
                      monkeypatch,
                      status: T3Status,
                      marker: str = 'valid',
                      max_iterations: int = 4,
                      ) -> tuple[list, list, str]:
    """
    Stop T3 after it processed the ARC run of iteration 1, and restart it.

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        status (T3Status): The state in which ARC's results leave the one species.
        marker (str): The end marker that the restart finds, 'valid', 'empty' or 'absent'.
        max_iterations (int): The limit on the number of iterations.

    Returns:
        tuple[list, list, str]: The RMG runs and the ARC runs of the restarted T3, and the text of its ``t3.log``.
    """
    t3, _ = _build_t3_with_rmg_folders(project_directory, {1: COMPLETED_RMG_RUN})
    t3.species = {0: make_ho2(T3Status.PENDING)}
    write_arc_run(t3, species={'s0_HO2': status != T3Status.FAILED},
                  thermo_failures={'s0_HO2': NO_THERMO} if status == T3Status.SKIPPED else None)
    t3.process_arc_run()
    assert t3.species[0].t3_status == status
    if marker == 'empty':
        with open(t3.paths['ARC finalization marker'], 'w') as f:
            f.write('')
    elif marker == 'absent':
        os.remove(t3.paths['ARC finalization marker'])

    restarted, rmg_runs = build_t3_for_loop(project_directory, max_iterations=max_iterations)
    asked = stand_in_for_arc(restarted, species={})
    error, log = _execute(restarted, monkeypatch)
    assert error is None
    return rmg_runs, asked, log


RESTART_AFTER_ARC_LINE = 'Restarting T3 from iteration 1: RMG and ARC ended and the results of ARC were taken, ' \
                         'going on at the RMG run of iteration 2.'


@pytest.mark.parametrize('status', [T3Status.CONVERGED, T3Status.SKIPPED, T3Status.FAILED])
def test_arc_verdict_restart_after_arc_goes_on_at_rmg(minimal_project_directory, monkeypatch, status):
    """The results of ARC that were taken before the stop get into a model."""
    rmg_runs, asked, log = restart_after_arc(minimal_project_directory, monkeypatch, status)
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert log.count(RESTART_AFTER_ARC_LINE) == 1


def test_arc_verdict_restart_after_arc_of_the_last_iteration(minimal_project_directory, monkeypatch):
    """After the last iteration that is allowed, the restart does the final RMG run."""
    rmg_runs, asked, log = restart_after_arc(minimal_project_directory, monkeypatch, T3Status.CONVERGED, max_iterations=1)
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert log.count(RESTART_AFTER_ARC_LINE) == 1
    assert log.count('T3 iteration 2 (just generating a model using RMG):') == 1


@pytest.mark.parametrize('marker', ['absent', 'empty'])
def test_arc_verdict_restart_without_an_end_marker(minimal_project_directory, monkeypatch, marker):
    """Without a valid end marker the folder may be of an older T3, and the restart is as it was."""
    rmg_runs, asked, log = restart_after_arc(minimal_project_directory, monkeypatch, T3Status.CONVERGED, marker=marker)
    assert (rmg_runs, asked) == ([], [])
    assert 'Restarting T3 from iteration 1: skipping RMG.' in log


# The texts are typed out, since a text built from the constant would always be of the present version.
VERSION_2_MARKER = 'ARC finalization completed (v2) at 2026-12-01T00:00:00\n'
OLDER_MARKERS = [pytest.param('ARC finalization completed at 2026-12-01T00:00:00\n', id='no version'),
                 pytest.param(VERSION_2_MARKER, id='version 2'),
                 pytest.param('ARC finalization completed (v3) at 2026-12-01T00:00:00\n', id='version 3')]
LEFT_OUT_SPC = 's1_CH4'
LEFT_OUT_RXN = 's0_H + s1_CH4 <=> s2_H2 + s3_CH3'
KEPT_RXN = 's4_OH + s1_CH4 <=> s5_H2O + s3_CH3'


def store_as_an_older_t3(t3: T3, marker: str, **arc_run):
    """
    Leave the project as an older T3 left it, which went by what ARC reported as success: all is converged and
    without a cause, ARC's entries are in the libraries, and the end marker is of that T3.

    Args:
        t3 (T3): The T3 object, with its species, reactions and paths set.
        marker (str): The text of the end marker.
        **arc_run: The arguments of ``write_arc_run()``.
    """
    write_arc_run(t3, **arc_run)
    t3.process_arc_run()
    for item in list(t3.species.values()) + list(t3.reactions.values()):
        item.t3_status, item.status_cause = T3Status.CONVERGED, None
    t3.dump_species_and_reactions()
    with open(t3.paths['ARC finalization marker'], 'w') as f:
        f.write(marker)


def build_project_of_an_older_t3(project_directory: str, marker: str, left_out: bool):
    """
    Write a project of six species and two reactions that an older T3 stored after the ARC run of iteration 1.

    Args:
        project_directory (str): The per-test project directory.
        marker (str): The text of the end marker.
        left_out (bool): Whether ARC left the thermo of one species and the rate of one reaction out of its libraries.
    """
    t3, _ = _build_t3_with_rmg_folders(project_directory, {1: COMPLETED_RMG_RUN})
    share_libraries(t3)
    for label in ('H + CH4 <=> H2 + CH3', REFINED_RXN):
        t3.add_reaction(make_reaction(label), reasons='(i 1) the most sensitive reaction for H')
    for species in t3.species.values():
        species.thermo_method = ThermoMethod.GAV
    assert [reaction.qm_label for reaction in t3.reactions.values()] == [LEFT_OUT_RXN, KEPT_RXN]
    store_as_an_older_t3(t3, marker=marker, species={species.qm_label: True for species in t3.species.values()},
                         reactions={LEFT_OUT_RXN: True, KEPT_RXN: True},
                         thermo_failures={LEFT_OUT_SPC: NO_THERMO} if left_out else None,
                         rates=[KEPT_RXN] if left_out else [LEFT_OUT_RXN, KEPT_RXN])


def share_libraries(t3: T3):
    """Give a T3 object of iteration 1 a shared library in its project directory."""
    t3.t3['options']['external_library_path'] = os.path.join(t3.project_directory, 'shared')
    t3.t3['options']['shared_library_name'] = 'shared_lib'
    t3.set_paths(iteration=1)


def reopen_project(project_directory: str) -> tuple[T3, list, list]:
    """Return a new T3 object on a project, with stand-ins for RMG and ARC, and the lists of their runs."""
    t3, rmg_runs = build_t3_for_loop(project_directory)
    share_libraries(t3)
    return t3, rmg_runs, stand_in_for_arc(t3, species={})


def read_library_files(project_directory: str) -> dict[str, bytes]:
    """Return the content of each file of the project's library and of the shared library by its path."""
    content = dict()
    for library in ('Libraries', 'shared'):
        for folder, _, names in os.walk(os.path.join(project_directory, library)):
            for name in names:
                with open(os.path.join(folder, name), 'rb') as f:
                    content[os.path.join(folder, name)] = f.read()
    return content


def assert_each_entry_is_there_once(t3: T3, species: list[str], reactions: list[str]):
    """Check the labels in the project's library and in the shared library."""
    for key in ('T3 thermo lib', 'shared T3 thermo lib', 'T3 kinetics lib', 'shared T3 kinetics lib'):
        path = os.path.join(t3.paths[key], 'reactions.py') if 'kinetics' in key else t3.paths[key]
        with open(path) as f:
            labels = [entry.label for entry in parse_rmg_library(f.read()).entries]
        assert sorted(labels) == sorted(reactions if 'kinetics' in key else species), key


def get_states(t3: T3) -> dict[str, tuple]:
    """Return the state and the cause of each species and reaction by its label."""
    return {item.qm_label: (item.t3_status, item.status_cause)
            for item in list(t3.species.values()) + list(t3.reactions.values())}


@pytest.mark.parametrize('left_out', [True, False], ids=['left out', 'nothing left out'])
@pytest.mark.parametrize('marker', OLDER_MARKERS)
def test_restart_over_a_marker_of_an_older_t3(minimal_project_directory, monkeypatch, marker, left_out):
    """The results of ARC are taken again with the present checks, and get into a model."""
    build_project_of_an_older_t3(minimal_project_directory, marker=marker, left_out=left_out)
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, asked) == ([(2, False)], [])

    causes = {LEFT_OUT_SPC: f'ARC computed no thermo: {NO_THERMO}', LEFT_OUT_RXN: 'ARC computed no rate'} if left_out else {}
    all_species = ['s0_H', LEFT_OUT_SPC, 's2_H2', 's3_CH3', 's4_OH', 's5_H2O']
    assert get_states(t3) == {label: (T3Status.SKIPPED, causes[label]) if label in causes else (T3Status.CONVERGED, None)
                              for label in all_species + [LEFT_OUT_RXN, KEPT_RXN]}
    assert [line for line in log.splitlines() if ' is not refined: ' in line] == ([
        f'WARNING: The thermo of species {LEFT_OUT_SPC} is not refined: ARC left it out of its thermo library '
        f'({causes[LEFT_OUT_SPC]}). RMG will use its own estimate.',
        f'WARNING: The rate of reaction {LEFT_OUT_RXN} is not refined: ARC left it out of its kinetics library '
        f'({causes[LEFT_OUT_RXN]}). RMG will use its own estimate.'] if left_out else [])
    assert end_block(log) == (['Not refined (2); RMG uses its own estimate unless the cause says otherwise:',
                               f'{LEFT_OUT_SPC} (status: Skipped, cause: {causes[LEFT_OUT_SPC]})',
                               f'{LEFT_OUT_RXN} (status: Skipped, cause: {causes[LEFT_OUT_RXN]})'] if left_out else
                              ['All 6 species and 2 reactions that T3 asked for were refined.'])
    if left_out:
        assert log.count('The end marker of iteration 1 is of an older T3.') == 1
    assert 'did not complete' not in log
    t3.set_paths(iteration=1)
    assert_each_entry_is_there_once(t3, species=[label for label in all_species if label not in causes],
                                    reactions=[label for label in (LEFT_OUT_RXN, KEPT_RXN) if label not in causes])


def test_restart_over_a_version_3_marker_without_a_recorded_cause(minimal_project_directory, monkeypatch):
    """What ARC left out of its libraries without a recorded cause is not refined either, and T3 says so."""
    build_project_of_an_older_t3(minimal_project_directory, left_out=True,
                                 marker='ARC finalization completed (v3) at 2026-12-01T00:00:00\n')
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    output_path = os.path.join(t3.paths['ARC'], 'output', 'output.yml')
    arc_output = read_yaml_file(output_path)
    for record in arc_output['species']:
        record['statmech_failure'] = None
    for record in arc_output['reactions']:
        record['kinetics'] = {'n': 2.0}
    save_yaml_file(path=output_path, content=arc_output)
    assert LEFT_OUT_SPC not in read_thermo_library(t3.paths['ARC thermo lib'])
    with open(os.path.join(t3.paths['ARC kinetics lib'], 'reactions.py')) as f:
        assert [entry.label for entry in parse_rmg_library(f.read()).entries] == [KEPT_RXN]

    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert {label: state for label, state in get_states(t3).items() if state != (T3Status.CONVERGED, None)} == \
        {LEFT_OUT_SPC: (T3Status.SKIPPED, None), LEFT_OUT_RXN: (T3Status.SKIPPED, None)}
    assert [line for line in log.splitlines() if line.startswith('WARNING') and ' is not refined: ' in line] == [
        f'WARNING: The thermo of species {LEFT_OUT_SPC} is not refined: ARC left it out of its thermo library '
        f'(cause unknown). RMG will use its own estimate.',
        f'WARNING: The rate of reaction {LEFT_OUT_RXN} is not refined: ARC left it out of its kinetics library '
        f'(cause unknown). RMG will use its own estimate.']
    assert end_block(log) == ['Not refined (2); RMG uses its own estimate unless the cause says otherwise:',
                              f'{LEFT_OUT_SPC} (status: Skipped, cause: cause unknown)',
                              f'{LEFT_OUT_RXN} (status: Skipped, cause: cause unknown)']


@pytest.mark.parametrize('marker', [
    pytest.param(b'ARC finalization completed (v99) at 2026-12-01T00:00:00\n', id='version 99'),
    pytest.param(b'ARC finalization completed (v2', id='cut short'),
    pytest.param(b'\xff\xfe\x00', id='not text'),
])
def test_restart_over_a_marker_that_is_not_of_an_older_t3(minimal_project_directory, monkeypatch, marker):
    """A marker of a newer T3, or one that T3 cannot read, is no proof: the iteration is replayed."""
    build_project_of_an_older_t3(minimal_project_directory, marker='', left_out=True)
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    with open(t3.paths['ARC finalization marker'], 'wb') as f:
        f.write(marker)
    t3.process_arc_run = mock.Mock()
    error, log = _execute(t3, monkeypatch)
    assert error is None
    t3.process_arc_run.assert_not_called()
    assert (rmg_runs, asked) == ([], [])
    assert 'Restarting T3 from iteration 1: skipping RMG.' in log


def cut_file(path: str, before: str):
    """Leave of a text file only what stands before the last occurrence of a text."""
    with open(path) as f:
        content = f.read()
    with open(path, 'w') as f:
        f.write(content[:content.rindex(before)])


def empty_file(path: str):
    """Leave a file without content."""
    assert os.path.getsize(path)
    with open(path, 'w'):
        pass


def remove_arc_folder_but_its_log(t3: T3):
    """Remove all that ARC wrote but its log file."""
    shutil.rmtree(os.path.join(t3.paths['ARC'], 'output'))
    os.remove(t3.paths['ARC info'])
    assert os.listdir(t3.paths['ARC']) == ['arc.log']


@pytest.mark.parametrize('damage, named_file', [
    pytest.param(remove_arc_folder_but_its_log, 'T3_minimal_example_info.yml', id='all but the log removed'),
    pytest.param(lambda t3: os.remove(t3.paths['ARC info']), 'T3_minimal_example_info.yml', id='info file removed'),
    pytest.param(lambda t3: cut_file(t3.paths['ARC info'], before='success'), 'T3_minimal_example_info.yml',
                 id='info file cut in a record'),
    pytest.param(lambda t3: cut_file(t3.paths['ARC info'], before='species:'), 'T3_minimal_example_info.yml',
                 id='info file cut after a list'),
    pytest.param(lambda t3: os.remove(t3.paths['ARC thermo lib']), os.path.join('thermo', 'T3_minimal_example.py'),
                 id='thermo library removed'),
    pytest.param(lambda t3: cut_file(t3.paths['ARC thermo lib'], before='S298'),
                 os.path.join('thermo', 'T3_minimal_example.py'), id='thermo library cut'),
    pytest.param(lambda t3: os.remove(os.path.join(t3.paths['ARC kinetics lib'], 'reactions.py')),
                 os.path.join('kinetics', 'reactions.py'), id='reactions.py removed'),
    pytest.param(lambda t3: cut_file(t3.paths['ARC info'], before=' true'), 'T3_minimal_example_info.yml',
                 id='info file cut after its last key'),
    pytest.param(lambda t3: cut_file(t3.paths['ARC info'], before='ue\n'), 'T3_minimal_example_info.yml',
                 id='info file cut in its last value'),
    pytest.param(lambda t3: empty_file(os.path.join(t3.paths['ARC kinetics lib'], 'reactions.py')),
                 os.path.join('kinetics', 'reactions.py'), id='reactions.py empty'),
    pytest.param(lambda t3: cut_file(os.path.join(t3.paths['ARC kinetics lib'], 'reactions.py'), before='n='),
                 os.path.join('kinetics', 'reactions.py'), id='reactions.py cut in an entry'),
    pytest.param(lambda t3: empty_file(t3.paths['ARC thermo lib']), os.path.join('thermo', 'T3_minimal_example.py'),
                 id='thermo library empty'),
])
def test_restart_of_an_older_t3_project_without_all_files_of_arc(minimal_project_directory, monkeypatch, damage, named_file):
    """If the results of ARC cannot be taken again, nothing is, T3 says why, and goes on at the next RMG run."""
    build_project_of_an_older_t3(minimal_project_directory, marker=VERSION_2_MARKER, left_out=True)
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    damage(t3)
    libraries, marker_path = read_library_files(minimal_project_directory), t3.paths['ARC finalization marker']
    assert len(libraries) == 6
    t3.process_arc_run = mock.Mock()
    error, log = _execute(t3, monkeypatch)
    assert error is None
    t3.process_arc_run.assert_not_called()
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert len(t3.species) == 6 and len(t3.reactions) == 2
    assert set(get_states(t3).values()) == {(T3Status.CONVERGED, None)}
    assert read_library_files(minimal_project_directory) == libraries
    with open(marker_path) as f:
        assert f.read() == VERSION_2_MARKER
    warnings = [line for line in log.splitlines() if line.startswith(('WARNING', 'ERROR'))]
    assert len(warnings) == 1
    assert warnings[0].startswith("WARNING: The results of ARC's run of iteration 1 could not be taken again: ")
    assert os.path.join('iteration_1', 'ARC') in warnings[0] and named_file in warnings[0]
    assert 'the states are those that the older T3 stored, without the checks that were added since' in warnings[0]


MARKED_SPC = 's0_H'


def get_arc_output_path(t3: T3) -> str:
    """Return the path of ARC's ``output.yml``."""
    return os.path.join(t3.paths['ARC'], 'output', 'output.yml')


def build_project_with_a_marked_species(project_directory: str, marked: str = MARKED_SPC) -> dict[str, tuple]:
    """
    Write the project of ``build_project_of_an_older_t3()`` as a T3 of version 3 left it if ARC marked the thermo of one
    species: this species is skipped without a cause, and its entry is in the project's library only.

    Args:
        project_directory (str): The per-test project directory.
        marked (str): The label of the marked species.

    Returns:
        dict[str, tuple]: The stored states, see ``get_states()``.
    """
    build_project_of_an_older_t3(project_directory, marker='', left_out=False)
    t3, _, _ = reopen_project(project_directory)
    t3.load_species_and_reactions()
    shutil.rmtree(os.path.join(project_directory, 'shared'))
    arc_output = read_yaml_file(get_arc_output_path(t3))
    key = t3.get_species_key(label=marked)
    assert arc_output['species'][key]['label'] == marked
    arc_output['species'][key].update(PENDING_CHANGE)
    save_yaml_file(path=get_arc_output_path(t3), content=arc_output)
    t3.process_arc_run()
    t3.species[key].status_cause = None
    t3.dump_species_and_reactions()
    with open(t3.paths['ARC finalization marker'], 'w') as f:
        f.write('ARC finalization completed (v3) at 2026-12-01T00:00:00\n')
    states = get_states(t3)
    assert {label: state for label, state in states.items() if state != (T3Status.CONVERGED, None)} == \
        {marked: (T3Status.SKIPPED, None)}
    assert marked in read_thermo_library(t3.paths['T3 thermo lib'])
    assert len(read_thermo_library(t3.paths['shared T3 thermo lib'])) == 5
    assert marked not in read_thermo_library(t3.paths['shared T3 thermo lib'])
    return states


@pytest.mark.parametrize('damage', [
    pytest.param(lambda t3: os.remove(get_arc_output_path(t3)), id='output.yml removed'),
    pytest.param(lambda t3: cut_file(get_arc_output_path(t3), before=': true'), id='output.yml cut'),
])
def test_restart_over_a_version_3_marker_without_the_marks_of_arc(minimal_project_directory, monkeypatch, damage):
    """If the mark for which a species was skipped is lost, nothing is taken again, and its entry is not shared."""
    states = build_project_with_a_marked_species(minimal_project_directory)
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    damage(t3)
    if os.path.isfile(get_arc_output_path(t3)):
        with pytest.raises(yaml.YAMLError):
            read_yaml_file(get_arc_output_path(t3))
    libraries, output_path = read_library_files(minimal_project_directory), get_arc_output_path(t3)
    t3.process_arc_run = mock.Mock()
    error, log = _execute(t3, monkeypatch)
    assert error is None
    t3.process_arc_run.assert_not_called()
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert get_states(t3) == states
    assert len(libraries) == 6 and read_library_files(minimal_project_directory) == libraries
    warnings = [line for line in log.splitlines() if line.startswith(('WARNING', 'ERROR'))]
    assert len(warnings) == 1
    assert warnings[0].startswith("WARNING: The results of ARC's run of iteration 1 could not be taken again: ")
    assert output_path in warnings[0]


def set_last_success_to_null(t3: T3):
    """Let ARC's info file say of its last species what ARC says if the jobs never came to an end."""
    content = read_yaml_file(t3.paths['ARC info'])
    content['species'][-1]['success'] = None
    save_yaml_file(path=t3.paths['ARC info'], content=content)


@pytest.mark.parametrize('marked, change, not_converged', [
    pytest.param(False, set_last_success_to_null, {'s5_H2O': (T3Status.FAILED, NOTHING_RECORDED)},
                 id='null as a success'),
    pytest.param(False, lambda t3: os.remove(get_arc_output_path(t3)), {}, id='no output.yml'),
    pytest.param(False, lambda t3: write_kinetics_library(t3.paths['ARC kinetics lib'], labels=[LEFT_OUT_RXN, KEPT_RXN],
                                                          unknown_rate_class=True), {}, id='unknown rate class'),
    pytest.param(True, lambda t3: None,
                 {MARKED_SPC: (T3Status.SKIPPED, "ARC marked its thermo, which is in this project's library: "
                                                 "a lower conformer was found and never judged")}, id='marked species'),
])
def test_restart_of_an_older_t3_project_with_whole_files_of_arc(minimal_project_directory, monkeypatch,
                                                                marked, change, not_converged):
    """What ARC may leave in an honest run is no obstacle: its results are taken again."""
    if marked:
        build_project_with_a_marked_species(minimal_project_directory)
    else:
        build_project_of_an_older_t3(minimal_project_directory, marker=VERSION_2_MARKER, left_out=False)
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    change(t3)
    libraries = read_library_files(minimal_project_directory)
    t3.process_arc_run = mock.Mock(side_effect=t3.process_arc_run)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    t3.process_arc_run.assert_called_once_with()
    assert 'could not be taken again' not in log
    assert (rmg_runs, asked) == ([(2, False)], [])
    states = get_states(t3)
    assert len(states) == 8
    assert {label: state for label, state in states.items() if state != (T3Status.CONVERGED, None)} == not_converged
    assert len(libraries) == 6 and read_library_files(minimal_project_directory) == libraries


def test_restart_of_an_older_t3_project_whose_only_species_has_no_thermo(minimal_project_directory, monkeypatch):
    """ARC writes no thermo library if it left every species out. Its output says why, so that nothing is missing."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN})
    share_libraries(t3)
    t3.species = {0: make_ho2(T3Status.PENDING)}
    store_as_an_older_t3(t3, marker=VERSION_2_MARKER, species={'s0_HO2': True}, thermo_failures={'s0_HO2': NO_THERMO})
    assert not os.path.exists(t3.paths['ARC thermo lib'])
    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert get_states(t3) == {'s0_HO2': (T3Status.SKIPPED, f'ARC computed no thermo: {NO_THERMO}')}
    assert 'could not be taken again' not in log


def test_no_thermo_of_any_species_is_no_lost_library(minimal_project_directory, monkeypatch):
    """ARC has no thermo for any species and names no cause. That it wrote no library fits this: none was lost."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN})
    share_libraries(t3)
    t3.species = {0: make_ho2(T3Status.PENDING),
                  1: T3Species(label='H2O2', key=1, qm_label='s1_H2O2', smiles='OO', thermo_method='GAV',
                               reasons=['(i 1) All core species'], t3_status=T3Status.PENDING)}
    labels = ['s0_HO2', 's1_H2O2']
    store_as_an_older_t3(t3, marker=VERSION_2_MARKER, species={label: True for label in labels},
                         thermo_failures={label: NO_THERMO for label in labels})
    save_yaml_file(path=os.path.join(t3.paths['ARC'], 'output', 'output.yml'),
                   content={'species': [arc_thermo_record(label, converged=True, thermo=None) for label in labels]})
    assert not os.path.exists(t3.paths['ARC thermo lib'])

    t3, rmg_runs, asked = reopen_project(minimal_project_directory)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert 'could not be taken again' not in log
    assert (rmg_runs, asked) == ([(2, False)], [])
    assert get_states(t3) == {label: (T3Status.SKIPPED, NO_THERMO_NO_CAUSE) for label in labels}


def test_restart_twice_over_a_marker_of_an_older_t3(minimal_project_directory):
    """The second restart finds the marker of the first one and changes nothing."""
    build_project_of_an_older_t3(minimal_project_directory, marker=VERSION_2_MARKER, left_out=True)
    first, _, _ = reopen_project(minimal_project_directory)
    assert first.restart() == (2, True, False)
    libraries, states = read_library_files(minimal_project_directory), get_states(first)
    assert [states[label][0] for label in (LEFT_OUT_SPC, LEFT_OUT_RXN)] == [T3Status.SKIPPED, T3Status.SKIPPED]

    second, _, _ = reopen_project(minimal_project_directory)
    second.process_arc_run = mock.Mock()
    assert second.restart() == (2, True, False)
    second.process_arc_run.assert_not_called()
    assert get_states(second) == states
    assert len(libraries) == 6 and read_library_files(minimal_project_directory) == libraries
    second.set_paths(iteration=1)
    assert_each_entry_is_there_once(second, species=['s0_H', 's2_H2', 's3_CH3', 's4_OH', 's5_H2O'], reactions=[KEPT_RXN])


ASKED_SPECIES = ['s0_OH', 's1_CH4', 's2_H2O', 's3_CH3']
ASKED_RXN = 's0_OH + s1_CH4 <=> s2_H2O + s3_CH3'
ALL_ASKED_CONVERGED = {label: (T3Status.CONVERGED, None) for label in ASKED_SPECIES + [ASKED_RXN]}
NOT_TAKEN_UP_WARNING = 'and no sign that a T3 of today started this run'
NO_RESTART_FILE_WARNING = 'ARC was started here and left no restart file'


def build_t3_that_asks_for_arc(project_directory: str, iteration: int = 1) -> T3:
    """Return a T3 object after the RMG run of an iteration. It asks ARC for four species and their reaction."""
    t3, _ = _build_t3_with_rmg_folders(project_directory, {i: COMPLETED_RMG_RUN for i in range(1, iteration + 1)})
    share_libraries(t3)
    t3.iteration = iteration
    t3.set_paths()
    t3.add_reaction(make_reaction(REFINED_RXN), reasons='the most sensitive reaction for H')
    for species in t3.species.values():
        species.thermo_method = ThermoMethod.GAV
    t3.dump_species_and_reactions()
    assert get_states(t3) == {label: (T3Status.PENDING, None) for label in ASKED_SPECIES + [ASKED_RXN]}
    return t3


def replace_arc_class(t3: T3, monkeypatch, watch=None, constructor_error: Exception | None = None,
                      asked: list | None = None, by_switches: bool = False, **arc_run) -> list:
    """
    Put a class in the place of ARC that treats its log as ARC does: the constructor moves an old one away and
    opens a new one, and ``execute()`` ends it. ``T3.run_arc()`` is not replaced.

    Args:
        t3 (T3): The T3 object that starts ARC.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        watch (Callable): Called with 'constructor' and with 'execute' as each of them begins.
        constructor_error (Exception): Raised by the constructor before it touches the log.
        asked (list): Filled with the labels of the species and of the reactions that each ARC run gets.
        by_switches (bool): Whether a species has no entry in the thermo library if its own switches, or the one of the
                            whole run, ask for none, as in ARC. By default each computed species has one.
        **arc_run: Arguments of ``write_arc_run()``. By default all that ARC is asked for is computed.

    Returns:
        list: Filled with the iteration and the project name of each ARC run.
    """
    runs = []

    class ARCStandIn:
        # T3 reads the names of these arguments, and removes any other key from its qm block.
        def __init__(self, project=None, project_directory=None, species=None, reactions=None, job_types=None,
                     level_of_theory=None, compute_thermo=True):
            if watch is not None:
                watch('constructor')
            if constructor_error is not None:
                raise constructor_error
            self.project = project
            # Entries that are read from a file are dictionaries, also for ARC.
            self.dicts = {'species': [spc if isinstance(spc, dict) else spc.as_dict() for spc in species or []],
                          'reactions': [rxn if isinstance(rxn, dict) else rxn.as_dict() for rxn in reactions or []]}
            self.species = [spc['label'] for spc in self.dicts['species']]
            self.no_entry = [spc['label'] for spc in self.dicts['species']
                             if not compute_thermo or not spc.get('compute_thermo', True)
                             or not spc.get('include_in_thermo_lib', True) or spc.get('e0_only', False)] \
                if by_switches else []
            self.reactions = [rxn['label'] for rxn in self.dicts['reactions']]
            if os.path.isfile(t3.paths['ARC log']):
                os.replace(t3.paths['ARC log'], f'{t3.paths["ARC log"]}.old')
            with open(t3.paths['ARC log'], 'w') as f:
                f.write('ARC execution initiated on Sat Nov  7 09:00:00 2026\n')

        def as_dict(self):
            return {'project': self.project, **self.dicts}

        def execute(self):
            if watch is not None:
                watch('execute')
            runs.append((t3.iteration, self.project))
            if asked is not None:
                asked.append((self.species, self.reactions))
            write_arc_run(t3, **{'species': {label: True for label in self.species},
                                 'reactions': {label: True for label in self.reactions},
                                 'rates': self.reactions or None, 'no_entry': self.no_entry, **arc_run})

    monkeypatch.setattr(t3_main, 'ARC', ARCStandIn)
    return runs


def start_t3_again(project_directory: str, monkeypatch, max_iterations: int = 4, **arc_run) -> tuple[T3, list, list]:
    """Return a new T3 object on the folder of a T3 that died, and the lists of its RMG runs and of its ARC runs."""
    t3, rmg_runs = build_t3_for_loop(project_directory, max_iterations=max_iterations)
    share_libraries(t3)
    return t3, rmg_runs, replace_arc_class(t3, monkeypatch, **arc_run)


def write_ended_arc_run(t3: T3):
    """Leave the files of an ARC run that ended and computed all that ``t3`` asks for."""
    write_arc_run(t3, species={label: True for label in ASKED_SPECIES}, reactions={ASKED_RXN: True}, rates=[ASKED_RXN])


def write_interrupted_arc_log(t3: T3):
    """Leave the log of an ARC run that did not end."""
    os.makedirs(t3.paths['ARC'])
    with open(t3.paths['ARC log'], 'w') as f:
        f.write('ARC execution initiated on Sat Nov  7 09:00:00 2026\n')


def write_start_file(project_directory: str):
    """Leave the file that says that a T3 of today started the ARC run of iteration 1."""
    with open(os.path.join(project_directory, 'iteration_1', 'arc_started.marker'), 'w') as f:
        f.write('ARC started at 2026-12-01T00:00:00\n')


def warnings_and_errors(log: str) -> list[str]:
    """Return the warnings and the errors of a log."""
    return [line for line in log.splitlines() if line.startswith(('WARNING', 'ERROR'))]


def assert_arc_results_are_not_taken_up(project_directory: str, monkeypatch, iteration: int = 1):
    """Check that a restart does not process the ended ARC run of the latest iteration, and says so once."""
    t3, _, _ = start_t3_again(project_directory, monkeypatch)
    t3.process_arc_run = mock.Mock()
    assert t3.restart() == (iteration, False, False)
    t3.process_arc_run.assert_not_called()
    warnings = warnings_and_errors(read_t3_log(t3))
    assert len(warnings) == 1
    assert NOT_TAKEN_UP_WARNING in warnings[0]
    assert os.path.join(project_directory, f'iteration_{iteration}', 'ARC') in warnings[0]
    assert 'T3 may start ARC again in this folder, which writes over them' in warnings[0]


@pytest.mark.parametrize('max_iterations', [4, 1])
def test_arc_start_file_t3_dies_after_arc_ended(minimal_project_directory, monkeypatch, max_iterations):
    """T3 dies after ARC ended and before it processed the run: a restart takes the results and starts no ARC run."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    first_runs = replace_arc_class(first, monkeypatch)
    first.run_arc(arc_kwargs=first.qm)
    assert len(first_runs) == 1
    with open(first.paths['ARC info'], 'rb') as f:
        arc_info = f.read()

    t3, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch, max_iterations=max_iterations)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, arc_runs) == ([(2, False)], [])
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert warnings_and_errors(log) == []
    assert end_block(log) == ['All 4 species and 1 reactions that T3 asked for were refined.']
    with open(first.paths['ARC info'], 'rb') as f:
        assert f.read() == arc_info
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])


def test_arc_start_file_t3_dies_after_arc_failed_on_a_species(minimal_project_directory, monkeypatch):
    """An ARC run in which a species failed ended normally too, and is taken up with its cause."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    replace_arc_class(first, monkeypatch, species={label: label != 's1_CH4' for label in ASKED_SPECIES},
                      errors={'s1_CH4': 'SCF failed'})
    first.run_arc(arc_kwargs=first.qm)

    t3, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, arc_runs) == ([(2, False)], [])
    assert get_states(t3) == {**ALL_ASKED_CONVERGED, 's1_CH4': (T3Status.FAILED, 'ARC errors: SCF failed')}
    assert 'The following species did not converge in iteration 1:\n1: s1_CH4 ' in log


def test_arc_start_file_t3_dies_after_the_library_step(minimal_project_directory, monkeypatch):
    """T3 dies after it wrote to the libraries and before it stored the states: a restart adds no entry again."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    replace_arc_class(first, monkeypatch)
    first.run_arc(arc_kwargs=first.qm)
    first.dump_species_and_reactions = mock.Mock(side_effect=OSError('No space left on device'))
    with pytest.raises(OSError, match='No space left on device'):
        first.process_arc_run()
    assert_each_entry_is_there_once(first, species=ASKED_SPECIES, reactions=[ASKED_RXN])

    t3, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch)
    assert t3.restart() == (2, True, False)
    assert arc_runs == []
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])


def test_arc_start_file_is_of_the_run_that_executes(minimal_project_directory, monkeypatch):
    """Both files of an earlier run are gone before ARC is set up, and the new start file is there before ARC executes."""
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    write_start_file(minimal_project_directory)
    folder = os.path.join(minimal_project_directory, 'iteration_1')
    with open(os.path.join(folder, 'arc_finalization_complete.marker'), 'w') as f:
        f.write(f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    seen = {}

    def watch(step: str):
        seen[step] = [name for name in sorted(os.listdir(folder)) if name.endswith('.marker')]

    replace_arc_class(t3, monkeypatch, watch=watch)
    t3.run_arc(arc_kwargs=t3.qm)
    assert seen == {'constructor': [], 'execute': ['arc_started.marker']}


def test_arc_start_file_arc_breaks_in_its_constructor(minimal_project_directory, monkeypatch):
    """The end line of an earlier ARC run is not taken for that of a run that broke before ARC opened its log."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_ended_arc_run(first)
    replace_arc_class(first, monkeypatch, constructor_error=ValueError('a wrong setting'))
    with pytest.raises(ValueError, match='a wrong setting'):
        first.run_arc(arc_kwargs=first.qm)
    assert_arc_results_are_not_taken_up(minimal_project_directory, monkeypatch)


def test_arc_start_file_absent_in_an_old_folder(minimal_project_directory, monkeypatch):
    """An ended ARC run without any file of T3 may be of an older T3: it is not taken up, and T3 says so."""
    write_ended_arc_run(build_t3_that_asks_for_arc(minimal_project_directory))
    assert_arc_results_are_not_taken_up(minimal_project_directory, monkeypatch)


def test_arc_start_file_of_an_earlier_iteration(minimal_project_directory, monkeypatch):
    """The files of iteration 1 say nothing about the ARC run of iteration 2."""
    write_ended_arc_run(build_t3_that_asks_for_arc(minimal_project_directory, iteration=2))
    write_start_file(minimal_project_directory)
    with open(os.path.join(minimal_project_directory, 'iteration_1', 'arc_finalization_complete.marker'), 'w') as f:
        f.write(f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    assert_arc_results_are_not_taken_up(minimal_project_directory, monkeypatch, iteration=2)


def test_arc_start_file_of_an_interrupted_arc_run(minimal_project_directory, monkeypatch):
    """An ARC run that did not end is resumed from its restart file, as without a start file."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_interrupted_arc_log(first)
    write_start_file(minimal_project_directory)
    save_yaml_file(path=first.paths['ARC restart'], content={'project': 'named_in_the_restart_file'})

    t3, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                     species={label: True for label in ASKED_SPECIES}, reactions={ASKED_RXN: True},
                                     rates=[ASKED_RXN])
    assert t3.restart() == (2, True, False)
    assert arc_runs == [(1, 'named_in_the_restart_file')]
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert warnings_and_errors(read_t3_log(t3)) == []


def test_arc_start_file_without_a_restart_file_of_arc(minimal_project_directory, monkeypatch):
    """ARC was started and left nothing to resume from: T3 says so, and that jobs may still be on the server."""
    write_interrupted_arc_log(build_t3_that_asks_for_arc(minimal_project_directory))
    write_start_file(minimal_project_directory)
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    assert t3.restart() == (1, False, False)
    warnings = warnings_and_errors(read_t3_log(t3))
    assert len(warnings) == 1
    assert NO_RESTART_FILE_WARNING in warnings[0]
    assert os.path.join(minimal_project_directory, 'iteration_1', 'ARC') in warnings[0]
    assert 'Jobs of this start may still be on the server' in warnings[0]


def test_arc_start_file_beside_a_valid_end_marker(minimal_project_directory, monkeypatch):
    """The end marker says that the results were taken, and a start file does not change that."""
    write_ended_arc_run(build_t3_that_asks_for_arc(minimal_project_directory))
    write_start_file(minimal_project_directory)
    with open(os.path.join(minimal_project_directory, 'iteration_1', 'arc_finalization_complete.marker'), 'w') as f:
        f.write(f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    t3.process_arc_run = mock.Mock()
    assert t3.restart() == (2, True, False)
    t3.process_arc_run.assert_not_called()
    assert warnings_and_errors(read_t3_log(t3)) == []


@pytest.mark.parametrize('marker', [pytest.param('', id='empty'),
                                    pytest.param('ARC finalization completed (v99) at 2026-12-01T00:00:00\n',
                                                 id='version 99')])
def test_arc_start_file_beside_an_end_marker_that_says_nothing(minimal_project_directory, monkeypatch, marker):
    """The start file is enough if the end marker cannot be read or is of a newer T3."""
    write_ended_arc_run(build_t3_that_asks_for_arc(minimal_project_directory))
    write_start_file(minimal_project_directory)
    with open(os.path.join(minimal_project_directory, 'iteration_1', 'arc_finalization_complete.marker'), 'w') as f:
        f.write(marker)
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    assert t3.restart() == (2, True, False)
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])


def test_arc_start_file_beside_an_older_end_marker_without_the_info_file(minimal_project_directory, monkeypatch):
    """The older T3 did take the results once: with a file of ARC gone, a start file does not let T3 take them again."""
    build_project_of_an_older_t3(minimal_project_directory, left_out=True,
                                 marker='ARC finalization completed (v3) at 2026-12-01T00:00:00\n')
    write_start_file(minimal_project_directory)
    t3, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch)
    os.remove(t3.paths['ARC info'])
    libraries = read_library_files(minimal_project_directory)
    t3.process_arc_run = mock.Mock()
    error, log = _execute(t3, monkeypatch)
    assert error is None
    t3.process_arc_run.assert_not_called()
    assert (rmg_runs, arc_runs) == ([(2, False)], [])
    assert set(get_states(t3).values()) == {(T3Status.CONVERGED, None)}
    assert len(libraries) == 6 and read_library_files(minimal_project_directory) == libraries
    warnings = warnings_and_errors(log)
    assert len(warnings) == 1
    assert 'could not be taken again' in warnings[0] and 'T3_minimal_example_info.yml' in warnings[0]


ALL_ASKED = (ASKED_SPECIES, [ASKED_RXN])


def die_as_arc_executes(step: str):
    """Let T3 die after it started ARC and before ARC wrote a file to resume from."""
    if step == 'execute':
        raise KeyboardInterrupt()


def leave_arc_started(project_directory: str, monkeypatch):
    """Leave the folder of a T3 that asked ARC for four species and a reaction, and died right after it started ARC."""
    t3 = build_t3_that_asks_for_arc(project_directory)
    # Only run_arc() is to store the states here.
    for name in ('species.yml', 'reactions.yml'):
        os.remove(os.path.join(project_directory, name))
    replace_arc_class(t3, monkeypatch, watch=die_as_arc_executes)
    with pytest.raises(KeyboardInterrupt):
        t3.run_arc(arc_kwargs=t3.qm)
    assert os.path.isfile(t3.paths['ARC start file']) and not os.path.isfile(t3.paths['ARC restart'])


def write_arc_input(t3: T3, project: str = 'named_in_the_input_file'):
    """Leave the input file of an ARC run with all that ``t3`` asks for."""
    save_yaml_file(path=t3.paths['ARC input'],
                   content={'project': project, 'species': [spc.as_dict() for spc in t3.qm['species']],
                            'reactions': [rxn.as_dict() for rxn in t3.qm['reactions']]})


def assert_arc_gets_the_same_work_again(project_directory: str, monkeypatch):
    """Check that a new T3 starts ARC once more with all that was asked for, and that the results get into a model."""
    asked = []
    t3, rmg_runs, arc_runs = start_t3_again(project_directory, monkeypatch, asked=asked)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert ([iteration for iteration, _ in arc_runs], asked) == ([1], [ALL_ASKED])
    assert rmg_runs == [(2, False)]
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])
    warnings = warnings_and_errors(log)
    assert len(warnings) == 1
    arc_folder = os.path.join(project_directory, 'iteration_1', 'ARC')
    assert f'{NO_RESTART_FILE_WARNING}: {arc_folder}.' in warnings[0]
    assert os.path.join(arc_folder, 'input.yml') in warnings[0]
    assert re.search('[Jj]obs .* may run a second time', warnings[0])
    assert 'ARC has not run for iteration' not in log and 'skipping RMG' not in log


def test_arc_again_after_t3_died_as_arc_executed(minimal_project_directory, monkeypatch):
    """T3 dies after it started ARC, and ARC left no restart file: the next T3 starts ARC again from its input file."""
    leave_arc_started(minimal_project_directory, monkeypatch)
    assert_arc_gets_the_same_work_again(minimal_project_directory, monkeypatch)


def test_arc_again_after_the_second_start_broke_too(minimal_project_directory, monkeypatch):
    """A constructor of ARC that raises at the start from the input file does not lose the way back."""
    leave_arc_started(minimal_project_directory, monkeypatch)
    second, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                         constructor_error=ValueError('a wrong setting'))
    error, _ = _execute(second, monkeypatch)
    assert isinstance(error, ValueError) and arc_runs == []
    assert_arc_gets_the_same_work_again(minimal_project_directory, monkeypatch)


def test_arc_again_input_file_is_of_the_newest_run(minimal_project_directory, monkeypatch):
    """A second ARC run in one folder does not keep the input file of the first."""
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    asked = []
    replace_arc_class(t3, monkeypatch, asked=asked)
    t3.run_arc(arc_kwargs={**t3.qm, 'species': t3.qm['species'][:1], 'reactions': []})
    t3.run_arc(arc_kwargs=t3.qm)
    assert asked == [(ASKED_SPECIES[:1], []), ALL_ASKED]
    content = read_yaml_file(t3.paths['ARC input'])
    assert tuple([entry['label'] for entry in content[kind]] for kind in ('species', 'reactions')) == ALL_ASKED


def test_arc_again_prefers_the_restart_file(minimal_project_directory, monkeypatch):
    """ARC is resumed from its restart file if there is one, also with a start file and an input file."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_interrupted_arc_log(first)
    write_start_file(minimal_project_directory)
    write_arc_input(first)
    save_yaml_file(path=first.paths['ARC restart'], content={'project': 'named_in_the_restart_file'})
    with open(first.paths['ARC input'], 'rb') as f:
        arc_input = f.read()

    t3, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                     species={label: True for label in ASKED_SPECIES}, reactions={ASKED_RXN: True},
                                     rates=[ASKED_RXN])
    assert t3.restart() == (2, True, False)
    assert arc_runs == [(1, 'named_in_the_restart_file')]
    assert warnings_and_errors(read_t3_log(t3)) == []
    with open(first.paths['ARC input'], 'rb') as f:
        assert f.read() == arc_input


@pytest.mark.parametrize('marker', [pytest.param(None, id='present version'), OLDER_MARKERS[-1]])
def test_arc_again_not_over_an_end_marker(minimal_project_directory, monkeypatch, marker):
    """An end marker says that the results were taken once: with ARC's log gone, ARC is not started again."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    os.makedirs(first.paths['ARC'])
    write_arc_input(first)
    write_start_file(minimal_project_directory)
    with open(first.paths['ARC finalization marker'], 'w') as f:
        f.write(marker or f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    t3.run_arc = mock.Mock()
    assert t3.restart() == (2, True, False)
    t3.run_arc.assert_not_called()
    log = read_t3_log(t3)
    assert NO_RESTART_FILE_WARNING not in log
    assert 'ARC has not run for iteration' not in log


def test_arc_again_not_without_a_start_file(minimal_project_directory, monkeypatch):
    """Without a start file nothing says that the input file is of the ARC run that did not end."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_interrupted_arc_log(first)
    write_arc_input(first)
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    t3.run_arc = mock.Mock()
    assert t3.restart() == (1, False, False)
    t3.run_arc.assert_not_called()
    assert warnings_and_errors(read_t3_log(t3)) == []


def test_arc_again_after_a_corrected_setting(minimal_project_directory, monkeypatch):
    """Species that ARC could not be set up for are asked for again at the next start of T3."""
    first, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                               constructor_error=ValueError('a wrong setting'))
    first.t3['options']['all_core_species'] = True
    error, _ = _execute(first, monkeypatch)
    assert isinstance(error, ValueError) and str(error) == 'a wrong setting'
    assert (rmg_runs, arc_runs) == ([(1, False)], [])

    asked = []
    second, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch, asked=asked)
    second.t3['options']['all_core_species'] = True
    error, log = _execute(second, monkeypatch)
    assert error is None
    assert ([iteration for iteration, _ in arc_runs], asked) == ([1], [(['s0_HO2', 's1_H2O2'], [])])
    assert rmg_runs == [(2, False)]
    assert get_states(second) == {label: (T3Status.CONVERGED, None) for label in ('s0_HO2', 's1_H2O2')}
    assert warnings_and_errors(log) == []


def test_arc_again_beside_the_restart_file_of_an_earlier_run(minimal_project_directory, monkeypatch):
    """
    T3 starts a new ARC run in the folder of an ended one, and dies before ARC saves its first restart file. The next
    T3 starts the new run again and does not resume the ended one. The old file is gone before ARC's constructor.
    """
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    write_ended_arc_run(t3)
    save_yaml_file(path=t3.paths['ARC restart'], content={'project': 'the_ended_run', 'species': [], 'reactions': []})
    there = dict()

    def watch(step: str):
        there[step] = os.path.isfile(t3.paths['ARC restart'])
        die_as_arc_executes(step)

    replace_arc_class(t3, monkeypatch, watch=watch)
    with pytest.raises(KeyboardInterrupt):
        t3.run_arc(arc_kwargs=t3.qm)

    asked = []
    second, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch, asked=asked)
    error, _ = _execute(second, monkeypatch)
    assert error is None
    assert (len(arc_runs), asked) == (1, [ALL_ASKED])
    assert arc_runs[0][1] != 'the_ended_run'
    assert get_states(second) == ALL_ASKED_CONVERGED
    assert there == {'constructor': False, 'execute': False}


def test_arc_again_keeps_the_restart_file_that_it_resumes(minimal_project_directory, monkeypatch):
    """T3 resumes ARC from its restart file and dies before ARC saves it anew: the file is still there."""
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    os.makedirs(t3.paths['ARC'])
    save_yaml_file(path=t3.paths['ARC restart'],
                   content={'project': 'the_stopped_run', 'species': [spc.as_dict() for spc in t3.qm['species'][:1]],
                            'reactions': []})
    replace_arc_class(t3, monkeypatch, watch=die_as_arc_executes)
    with pytest.raises(KeyboardInterrupt):
        t3.run_arc(input_file_path=t3.paths['ARC restart'])
    assert read_yaml_file(t3.paths['ARC restart'])['project'] == 'the_stopped_run'
    assert t3.check_arc_status() == (True, False)


def test_arc_again_moves_the_restart_files_of_earlier_runs(minimal_project_directory, monkeypatch):
    """
    Two new ARC runs, each beside the restart file of an earlier one. This ARC archives nothing, and both files are
    still on disk with their content, each under a name of its own that the log gives.
    """
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    os.makedirs(t3.paths['ARC'])
    replace_arc_class(t3, monkeypatch, watch=die_as_arc_executes)
    for project in ('the_first_run', 'the_second_run'):
        save_yaml_file(path=t3.paths['ARC restart'], content={'project': project})
        with pytest.raises(KeyboardInterrupt):
            t3.run_arc(arc_kwargs=t3.qm)
        assert not os.path.isfile(t3.paths['ARC restart'])
    paths = [os.path.join(t3.paths['ARC'], name) for name in sorted(os.listdir(t3.paths['ARC']))
             if name.startswith('restart')]
    assert [read_yaml_file(path)['project'] for path in paths] == ['the_first_run', 'the_second_run']
    log = read_t3_log(t3)
    assert all(f'earlier ARC run was moved to {path}\n' in log for path in paths)


def test_fresh_arc_run_whose_constructor_raises_after_it_moved_the_old_log(minimal_project_directory, monkeypatch):
    """
    A new ARC run begins in the folder of an ended one. ARC's constructor moves the log of the ended run away, and with
    it the line that says so, and raises. The next T3 does not resume the ended run from its restart file.
    """
    t3 = build_t3_that_asks_for_arc(minimal_project_directory)
    write_ended_arc_run(t3)
    save_yaml_file(path=t3.paths['ARC restart'], content={'project': 'the_ended_run', 'species': [], 'reactions': []})
    there = []

    def move_the_log(step: str):
        there.append((step, os.path.isfile(t3.paths['ARC restart'])))
        os.replace(t3.paths['ARC log'], f'{t3.paths["ARC log"]}.old')
        with open(t3.paths['ARC log'], 'w') as f:
            f.write('ARC execution initiated on Sat Nov  7 09:00:00 2026\n')

    replace_arc_class(t3, monkeypatch, watch=move_the_log, constructor_error=ValueError('a wrong setting'))
    with pytest.raises(ValueError, match='a wrong setting'):
        t3.run_arc(arc_kwargs=t3.qm)

    second, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch)
    error, _ = _execute(second, monkeypatch)
    assert error is None
    assert 'the_ended_run' not in [project for _, project in arc_runs]
    assert there == [('constructor', False)]


NOT_QUEUED_AGAIN_WARNING = 'were asked for before, were not computed, and are not queued again'


def test_no_empty_arc_run_over_an_ended_one(minimal_project_directory, monkeypatch):
    """Pending entries that nothing queues start no ARC run, which would write over the ended one of an older T3."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_ended_arc_run(first)

    def read_arc_folder() -> dict[str, bytes]:
        content = dict()
        for folder, _, names in os.walk(first.paths['ARC']):
            for name in names:
                with open(os.path.join(folder, name), 'rb') as f:
                    content[os.path.join(folder, name)] = f.read()
        return content

    arc_files = read_arc_folder()
    t3, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert (rmg_runs, arc_runs) == ([], [])
    assert len(arc_files) > 4 and read_arc_folder() == arc_files
    warnings = [line for line in warnings_and_errors(log) if NOT_QUEUED_AGAIN_WARNING in line]
    assert len(warnings) == 1
    assert all(label in warnings[0] for label in ASKED_SPECIES + [f', {ASKED_RXN}'])
    assert end_block(log) == ['Not refined (5); RMG uses its own estimate unless the cause says otherwise:'] \
        + [f'{label} (status: Pending, cause: not computed before T3 ended)' for label in ASKED_SPECIES + [ASKED_RXN]]


def test_no_empty_arc_run_for_a_species_that_arc_left_out(minimal_project_directory, monkeypatch):
    """A species that ARC says nothing about starts no further ARC run, and is named once in all iterations."""
    t3, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch, species={'s0_HO2': True})
    t3.t3['options']['all_core_species'] = True
    t3.rmg['model']['core_tolerance'] = [0.1, 0.05, 0.01]
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert [iteration for iteration, _ in arc_runs] == [1]
    assert get_states(t3) == {'s0_HO2': (T3Status.CONVERGED, None), 's1_H2O2': (T3Status.PENDING, None)}
    warnings = warnings_and_errors(log)
    assert len(warnings) == 1
    assert NOT_QUEUED_AGAIN_WARNING in warnings[0] and 's1_H2O2' in warnings[0] and 's0_HO2' not in warnings[0]
    assert rmg_runs == [(1, False), (2, False), (3, False)]


@pytest.mark.parametrize('final_run_done', [False, True])
def test_no_empty_arc_run_but_a_full_one_without_stored_states(minimal_project_directory, monkeypatch, final_run_done):
    """
    What the documentation says a user can do for pending entries: without the two files of the stored states, T3 asks
    for all that it selects from the latest model. After the final RMG run it also takes one more iteration.
    """
    def start(max_iterations: int, **arc_run) -> tuple[T3, list, list]:
        t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch, max_iterations=max_iterations)
        asked = []
        arc_runs = replace_arc_class(t3, monkeypatch, asked=asked, **arc_run)
        # The SA selects one reaction. Its species are asked for with it.
        t3.rmg['species'][0]['SA_observable'] = True
        t3.species_requires_refinement = mock.Mock(return_value=False)
        t3.determine_species_based_on_sa = list
        t3.determine_reactions_based_on_sa = lambda: [t3.add_reaction(make_reaction(REFINED_RXN), reasons='SA')]
        error, _ = _execute(t3, monkeypatch)
        assert error is None
        return t3, [iteration for iteration, _ in arc_runs], asked

    limit = 1 if final_run_done else 4
    t3, arc_runs, _ = start(limit, species={label: label != 's1_CH4' for label in ASKED_SPECIES[:3]}, reactions={},
                            rates=None)
    assert arc_runs == [1]
    states = {label: status for label, (status, _) in get_states(t3).items()}
    assert states == {'s0_OH': T3Status.CONVERGED, 's1_CH4': T3Status.FAILED, 's2_H2O': T3Status.CONVERGED,
                      's3_CH3': T3Status.PENDING, ASKED_RXN: T3Status.PENDING}
    assert start(limit)[1] == []

    for name in ('species.yml', 'reactions.yml'):
        os.remove(os.path.join(minimal_project_directory, name))
    if final_run_done:
        assert start(limit)[1] == []
    t3, arc_runs, asked = start(2 if final_run_done else limit)
    assert (arc_runs, asked) == ([2], [ALL_ASKED])
    assert get_states(t3) == ALL_ASKED_CONVERGED


LAST_SPC = 's5_H2O'


def cut_info_file_before_its_last_species(t3: T3):
    """Cut ARC's info file exactly between two entries: it still reads, and does not name its last species."""
    labels = [record['label'] for record in read_yaml_file(t3.paths['ARC info'])['species']]
    cut_file(t3.paths['ARC info'], before='- ')
    assert labels[-1] == LAST_SPC
    assert [record['label'] for record in read_yaml_file(t3.paths['ARC info'])['species']] == labels[:-1]


def execute_without_files_of_arc(project_directory: str, monkeypatch, lose) -> tuple[int, str]:
    """
    Execute T3 on a project of which files of ARC were lost, and check what holds for each loss: no library and no
    status changes, ARC is not started, and T3 goes on at the RMG run of iteration 2.

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        lose (Callable): Removes or cuts files of ARC. It is called with a T3 object.

    Returns:
        tuple[int, str]: How many times T3 took the results of ARC, and the text of ``t3.log``.
    """
    stored, _, _ = reopen_project(project_directory)
    stored.load_species_and_reactions()
    states, libraries = get_states(stored), read_library_files(project_directory)
    t3, rmg_runs, arc_runs = reopen_project(project_directory)
    lose(t3)
    t3.process_arc_run = mock.Mock(side_effect=t3.process_arc_run)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert len(libraries) == 6 and read_library_files(project_directory) == libraries
    assert (rmg_runs, arc_runs) == ([(2, False)], [])
    taken, new_states = t3.process_arc_run.call_count, get_states(t3)
    if taken:
        # A cause that the older T3 did not record may be filled in.
        states, new_states = ({label: status for label, (status, _) in both.items()} for both in (states, new_states))
    assert len(states) == 8 and new_states == states
    return taken, log


def test_lost_files_of_arc_info_of_a_marked_species_and_its_mark(minimal_project_directory, monkeypatch):
    """Two damaged files hide a species that ARC marked. Its entry does not get into the shared library."""
    build_project_with_a_marked_species(minimal_project_directory, marked=LAST_SPC)
    output_paths = []

    def lose(t3: T3):
        cut_info_file_before_its_last_species(t3)
        output_paths.append(get_arc_output_path(t3))
        os.remove(output_paths[0])

    taken, log = execute_without_files_of_arc(minimal_project_directory, monkeypatch, lose)
    assert taken == 0
    warnings = warnings_and_errors(log)
    assert len(warnings) == 1
    assert all(text in warnings[0] for text in ('could not be taken again', output_paths[0], LAST_SPC))


def test_lost_files_of_arc_info_of_a_marked_species(minimal_project_directory, monkeypatch):
    """The mark in ARC's output is enough to keep the entry of a species out that the cut info file does not name."""
    build_project_with_a_marked_species(minimal_project_directory, marked=LAST_SPC)
    taken, log = execute_without_files_of_arc(minimal_project_directory, monkeypatch, cut_info_file_before_its_last_species)
    assert taken == 1
    assert 'could not be taken again' not in log


def test_lost_files_of_arc_info_of_a_species_without_thermo(minimal_project_directory, monkeypatch):
    """A species that was skipped since ARC computed no thermo has no entry that could be shared: it is no obstacle."""
    t3, _ = _build_t3_with_rmg_folders(minimal_project_directory, {1: COMPLETED_RMG_RUN})
    share_libraries(t3)
    for label in ('H + CH4 <=> H2 + CH3', REFINED_RXN):
        t3.add_reaction(make_reaction(label), reasons='(i 1) the most sensitive reaction for H')
    for species in t3.species.values():
        species.thermo_method = ThermoMethod.GAV
    write_arc_run(t3, species={species.qm_label: True for species in t3.species.values()},
                  reactions={LEFT_OUT_RXN: True, KEPT_RXN: True}, rates=[LEFT_OUT_RXN, KEPT_RXN],
                  thermo_failures={LAST_SPC: NO_THERMO})
    t3.process_arc_run()
    t3.species[t3.get_species_key(label=LAST_SPC)].status_cause = None
    t3.dump_species_and_reactions()
    with open(t3.paths['ARC finalization marker'], 'w') as f:
        f.write('ARC finalization completed (v3) at 2026-12-01T00:00:00\n')
    assert {label: state for label, state in get_states(t3).items() if state != (T3Status.CONVERGED, None)} == \
        {LAST_SPC: (T3Status.SKIPPED, None)}
    assert LAST_SPC not in read_thermo_library(t3.paths['ARC thermo lib'])

    def lose(t3: T3):
        cut_info_file_before_its_last_species(t3)
        os.remove(get_arc_output_path(t3))

    taken, log = execute_without_files_of_arc(minimal_project_directory, monkeypatch, lose)
    assert taken == 1
    assert 'could not be taken again' not in log


def remove_arc_log_and_leave_a_restart_file(t3: T3):
    """Remove ARC's log. The restart file of the ended run is still there."""
    os.remove(t3.paths['ARC log'])
    save_yaml_file(path=t3.paths['ARC restart'], content={'project': 'named_in_the_restart_file'})


@pytest.mark.parametrize('lose, whole_but_the_log', [
    pytest.param(lambda t3: shutil.rmtree(t3.paths['ARC']), False, id='ARC folder'),
    pytest.param(lambda t3: os.remove(t3.paths['ARC log']), True, id='log'),
    pytest.param(remove_arc_log_and_leave_a_restart_file, True, id='log but not restart.yml'),
])
@pytest.mark.parametrize('marker', [pytest.param(None, id='present version'), *OLDER_MARKERS[1:]])
def test_lost_files_of_arc_log(minimal_project_directory, monkeypatch, marker, lose, whole_but_the_log):
    """An end marker proves that ARC ended: with ARC's log gone, T3 goes on as over an ended ARC run."""
    if marker == VERSION_2_MARKER:
        build_project_of_an_older_t3(minimal_project_directory, marker=marker, left_out=False)
    else:
        build_project_with_a_marked_species(minimal_project_directory)
    with open(os.path.join(minimal_project_directory, 'iteration_1', 'arc_finalization_complete.marker'), 'w') as f:
        f.write(marker or f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    taken, log = execute_without_files_of_arc(minimal_project_directory, monkeypatch, lose)
    assert taken == (1 if marker and whole_but_the_log else 0)
    assert log.count('could not be taken again') == (1 if marker and not whole_but_the_log else 0)


def test_lost_files_of_arc_log_beside_an_empty_end_marker(minimal_project_directory, monkeypatch):
    """An empty end marker proves nothing: ARC is started again from its input file."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    os.makedirs(first.paths['ARC'])
    write_arc_input(first)
    write_start_file(minimal_project_directory)
    with open(first.paths['ARC finalization marker'], 'w'):
        pass
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    t3.run_arc, t3.process_arc_run = mock.Mock(), mock.Mock()
    assert t3.restart() == (2, True, False)
    t3.run_arc.assert_called_once_with(input_file_path=first.paths['ARC input'])


def test_lost_files_of_arc_but_not_the_log_of_an_interrupted_run(minimal_project_directory, monkeypatch):
    """A log that is there is believed, also beside an end marker: ARC is resumed from its restart file."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_interrupted_arc_log(first)
    save_yaml_file(path=first.paths['ARC restart'], content={'project': 'named_in_the_restart_file'})
    with open(first.paths['ARC finalization marker'], 'w') as f:
        f.write(f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    t3, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                     species={label: True for label in ASKED_SPECIES}, reactions={ASKED_RXN: True},
                                     rates=[ASKED_RXN])
    assert t3.restart() == (2, True, False)
    assert arc_runs == [(1, 'named_in_the_restart_file')]
    assert get_states(t3) == ALL_ASKED_CONVERGED


@pytest.mark.parametrize('marker', [pytest.param(None, id='present version'), OLDER_MARKERS[2]])
def test_lost_files_of_arc_part_of_the_log(minimal_project_directory, monkeypatch, marker):
    """A log without its end line, beside an end marker and with no restart file: ARC is not started again from its input."""
    first = build_t3_that_asks_for_arc(minimal_project_directory)
    write_interrupted_arc_log(first)
    write_arc_input(first)
    write_start_file(minimal_project_directory)
    with open(first.paths['ARC finalization marker'], 'w') as f:
        f.write(marker or f'{t3_main.ARC_FINALIZATION_MARKER_TEXT} at 2026-12-01T00:00:00\n')
    t3, _, _ = start_t3_again(minimal_project_directory, monkeypatch)
    t3.run_arc, t3.process_arc_run = mock.Mock(), mock.Mock()
    assert t3.restart() == (1, False, False)
    t3.run_arc.assert_not_called()


def leave_an_old_info_file(project_directory: str) -> dict[str, str]:
    """
    Leave an ARC run that did not end, with its input file and T3's start file, beside the info file of an earlier ARC
    run in the same folder, by which no species and no reaction converged. Return the paths.
    """
    t3 = build_t3_that_asks_for_arc(project_directory)
    write_interrupted_arc_log(t3)
    with open(t3.paths['ARC log']) as f:
        cut_log = f.read()
    write_arc_run(t3, species={label: False for label in ASKED_SPECIES}, reactions={ASKED_RXN: False})
    with open(t3.paths['ARC log'], 'w') as f:
        f.write(cut_log)
    write_arc_input(t3)
    write_start_file(project_directory)
    assert os.path.isfile(t3.paths['ARC info'])
    return t3.paths


def look_for_the_two_files(paths: dict[str, str]) -> tuple[bool, bool]:
    """Return whether ARC's info file is there, and whether T3's start file is there."""
    return os.path.isfile(paths['ARC info']), os.path.isfile(paths['ARC start file'])


def test_old_info_file_is_gone_when_arc_starts_again_from_its_input(minimal_project_directory, monkeypatch):
    """A new ARC run from the saved input removes the info file of an earlier run, and keeps T3's start file."""
    paths = leave_an_old_info_file(minimal_project_directory)
    seen, asked = [], []
    t3, rmg_runs, _ = start_t3_again(minimal_project_directory, monkeypatch, asked=asked,
                                     watch=lambda step: seen.append((step, *look_for_the_two_files(paths))))
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert seen == [('constructor', False, True), ('execute', False, True)]
    assert (asked, rmg_runs) == ([ALL_ASKED], [(2, False)])
    assert get_states(t3) == ALL_ASKED_CONVERGED


@pytest.mark.parametrize('broken_step', ['constructor', 'execute'])
def test_old_info_file_is_not_taken_after_the_new_start_broke(minimal_project_directory, monkeypatch, broken_step):
    """ARC breaks at the start from the saved input: the next T3 starts it once more, and takes no old result."""
    paths = leave_an_old_info_file(minimal_project_directory)

    def break_arc(step: str):
        if step == broken_step:
            raise RuntimeError('ARC was stopped')

    second, rmg_runs, arc_runs = start_t3_again(minimal_project_directory, monkeypatch, watch=break_arc)
    error, _ = _execute(second, monkeypatch)
    assert isinstance(error, RuntimeError) and str(error) == 'ARC was stopped'
    assert (rmg_runs, arc_runs) == ([], [])
    assert not os.path.isfile(paths['ARC info'])

    asked = []
    third, rmg_runs, _ = start_t3_again(minimal_project_directory, monkeypatch, asked=asked)
    error, _ = _execute(third, monkeypatch)
    assert error is None
    assert (asked, rmg_runs) == ([ALL_ASKED], [(2, False)])
    assert get_states(third) == ALL_ASKED_CONVERGED


def test_old_info_file_stays_when_arc_goes_on_from_its_restart_file(minimal_project_directory, monkeypatch):
    """A restart from ARC's own restart file goes on with the same run: the info file and T3's start file stay."""
    paths = leave_an_old_info_file(minimal_project_directory)
    save_yaml_file(path=paths['ARC restart'], content={'project': 'named_in_the_restart_file'})
    seen = []
    t3, _, arc_runs = start_t3_again(minimal_project_directory, monkeypatch,
                                     species={label: True for label in ASKED_SPECIES}, reactions={ASKED_RXN: True},
                                     rates=[ASKED_RXN],
                                     watch=lambda step: seen.append((step, *look_for_the_two_files(paths))))
    assert t3.restart() == (2, True, False)
    assert seen == [('constructor', True, True), ('execute', True, True)]
    assert arc_runs == [(1, 'named_in_the_restart_file')]
    assert get_states(t3) == ALL_ASKED_CONVERGED


WATER_XYZ = 'O 0.0 0.0 0.119\nH 0.0 0.763 -0.477\nH 0.0 -0.763 -0.477'
ETHANE_XYZ = ('C -0.76 0.0 0.0\nC 0.76 0.0 0.0\nH -1.16 1.02 0.0\nH -1.16 -0.51 0.88\nH -1.16 -0.51 -0.88\n'
              'H 1.16 -1.02 0.0\nH 1.16 0.51 0.88\nH 1.16 0.51 -0.88')
H_TRANSFER_XYZ = 'C 0.0 0.0 0.0\nH 0.6 0.9 0.0\nH 0.6 -0.9 0.0\nH -1.0 0.0 0.0\nH 0.0 0.0 1.3\nH 0.0 0.0 2.2'


def make_species_of_a_stopped_arc_run() -> list[ARCSpecies]:
    """Return a species that ARC optimized, one with a scanned rotor and conformers, and a transition state."""
    water = ARCSpecies(label='s0_water', smiles='O')
    water.initial_xyz, water.final_xyz = str_to_xyz(WATER_XYZ), str_to_xyz(WATER_XYZ)
    water.e_elect, water.opt_level = -2.0e5, 'wb97xd/def2tzvp'
    ethane = ARCSpecies(label='s1_ethane', smiles='CC')
    ethane.final_xyz = str_to_xyz(ETHANE_XYZ)
    ethane.conformers, ethane.conformer_energies = [str_to_xyz(ETHANE_XYZ)] * 2, [0.0, 0.4]
    ethane.determine_rotors()
    ethane.rotors_dict[0].update({'success': True, 'symmetry': 3})
    ts = ARCSpecies(label='TS0', is_ts=True, multiplicity=2, charge=0, xyz=[H_TRANSFER_XYZ])
    ts.final_xyz, ts.chosen_ts, ts.chosen_ts_method = str_to_xyz(H_TRANSFER_XYZ), 0, 'user guess 0'
    ts.ts_checks['freq'] = True
    ts.ts_adapter_failures = [{'adapter': 'autotst', 'exception_type': 'ValueError', 'message': 'no guess'}]
    return [water, ethane, ts]


def run_arc_up_to_its_constructor(t3: T3, monkeypatch, **run_arc_kwargs) -> dict:
    """Call ``T3.run_arc()`` and return the arguments that the constructor of ARC gets. ARC does not run."""
    got = dict()

    def take_the_arguments(**kwargs):
        got.update(kwargs)
        raise KeyboardInterrupt()

    monkeypatch.setattr(t3_main, 'ARC', take_the_arguments)
    with pytest.raises(KeyboardInterrupt):
        t3.run_arc(**run_arc_kwargs)
    return got


@pytest.mark.parametrize('source', ['ARC restart', 'ARC input'])
def test_a_resumed_arc_run_keeps_what_arc_had_computed(minimal_project_directory, monkeypatch, source):
    """
    Each species of the file that ARC goes on from reaches ARC as ARC alone reads it, and a reaction is not changed.
    This is ARC's restart file, or ARC's input file if there is no restart file yet.
    """
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    os.makedirs(t3.paths['ARC'])
    reaction = {'label': 'CH4 + H <=> CH3 + H2', 'ts_label': 'TS0', 'family': 'H_Abstraction',
                'family_source': 'determined', 'family_candidates': ['H_Abstraction'], 'n_family_candidates': 1,
                'family_tie': None}
    species = [spc.as_dict() for spc in make_species_of_a_stopped_arc_run()]
    save_yaml_file(path=t3.paths[source], content={'project': 'T3', 'species': species, 'reactions': [reaction]})
    got = run_arc_up_to_its_constructor(t3, monkeypatch, input_file_path=t3.paths[source])
    alone = [ARCSpecies(species_dict=entry).as_dict() for entry in read_yaml_file(t3.paths[source])['species']]
    assert all(entry['final_xyz'] for entry in alone) and alone[0]['e_elect'] == -2.0e5
    assert alone[1]['rotors_dict'][0]['success'] and alone[1]['conformer_energies'] == [0.0, 0.4]
    assert alone[2]['chosen_ts'] == 0 and alone[2]['ts_adapter_failures']
    assert [spc.as_dict() for spc in got['species']] == alone
    assert got['reactions'] == [reaction]


def test_a_resumed_arc_run_passes_arcs_own_constructor(minimal_project_directory, monkeypatch):
    """
    ARC's own constructor takes a restart file in the form that ARC writes, with a species that has an energy and a
    transition state for which a search adapter failed. Only ARC's execution is left out: no job is started and no
    server is asked.
    """
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    species = [ARCSpecies(label='CH4', smiles='C'), ARCSpecies(label='H', smiles='[H]'),
               ARCSpecies(label='CH3', smiles='[CH3]'), ARCSpecies(label='H2', smiles='[H][H]')]
    water, _, ts = make_species_of_a_stopped_arc_run()
    reaction = ARCReaction(label='CH4 + H <=> CH3 + H2', ts_label='TS0', r_species=species[:2], p_species=species[2:])
    stopped = t3_main.ARC(project='T3', project_directory=t3.paths['ARC'], species=[water, *species, ts],
                          reactions=[reaction], ess_settings={'gaussian': ['local']}, level_of_theory='wb97xd/def2tzvp')
    save_yaml_file(path=t3.paths['ARC restart'], content=stopped.as_dict())
    resumed = []
    monkeypatch.setattr(t3_main.ARC, 'execute', lambda self: resumed.append(self))
    t3.run_arc(input_file_path=t3.paths['ARC restart'])
    arc, = resumed
    assert arc is not stopped
    assert [spc.label for spc in arc.species] == ['s0_water', 'CH4', 'H', 'CH3', 'H2', 'TS0']
    assert (arc.species[0].e_elect, arc.species[0].final_xyz) == (-2.0e5, str_to_xyz(WATER_XYZ))
    assert arc.species[-1].ts_adapter_failures == [
        {'adapter': 'autotst', 'exception_type': 'ValueError', 'message': 'no guess'}]
    assert (arc.species[-1].chosen_ts, arc.species[-1].final_xyz) == (0, str_to_xyz(H_TRANSFER_XYZ))
    assert [(rxn.label, rxn.ts_label) for rxn in arc.reactions] == [('CH4 + H <=> CH3 + H2', 'TS0')]


def test_a_resumed_arc_run_goes_on_with_an_optimized_species(minimal_project_directory, monkeypatch):
    """
    ARC was stopped after it had optimized a species, and T3 resumes it. ARC's own scheduler starts the missing
    frequency and energy jobs at the optimized geometry, and does not optimize again. No job and no server is touched.
    """
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    water = ARCSpecies(label='s0_water', smiles='O')
    water.initial_xyz = water.final_xyz = str_to_xyz(WATER_XYZ)
    paths = {'geo': os.path.join(t3.paths['ARC'], 'opt.log'), 'geo_coarse': '', 'freq': '', 'sp': '', 'composite': ''}
    output = {'job_types': {'opt': True, 'conf_opt': True, 'fine': True, 'freq': False, 'sp': False, 'rotors': True},
              'paths': paths, 'convergence': None}
    output.update({key: '' for key in ('conformers', 'isomorphism', 'restart', 'errors', 'warnings', 'info')})
    os.makedirs(t3.paths['ARC'])
    save_yaml_file(path=t3.paths['ARC restart'], content={
        'project': 'T3', 'species': [water.as_dict()], 'output': {'s0_water': output}, 'running_jobs': {}})
    started = []

    class ARCUpToItsScheduler:
        """ARC as far as T3's resume needs it: its real scheduler, with the arguments that T3 gives."""
        def __init__(self, project=None, project_directory=None, species=None, output=None, running_jobs=None):
            self.kwargs = dict(project=project, project_directory=project_directory, species_list=species,
                               output=output)

        def execute(self):
            level = Level(repr='wb97xd/def2tzvp')
            arc_scheduler.Scheduler(ess_settings={'gaussian': ['local']}, conformer_opt_level=level, opt_level=level,
                                    freq_level=level, sp_level=Level(repr='ccsd(t)/cc-pvtz'), scan_level=level,
                                    job_types=initialize_job_types({'rotors': False}), **self.kwargs)

    monkeypatch.setattr(arc_scheduler.Scheduler, 'run_job',
                        lambda self, job_type, label=None, xyz=None, **kwargs: started.append((label, job_type, xyz)))
    monkeypatch.setattr(arc_scheduler.time, 'sleep', lambda seconds: None)
    monkeypatch.setattr(t3_main, 'ARC', ARCUpToItsScheduler)
    t3.run_arc(input_file_path=t3.paths['ARC restart'])
    assert sorted((label, job_type) for label, job_type, _ in started) == [('s0_water', 'freq'), ('s0_water', 'sp')]
    assert all(xyz == str_to_xyz(WATER_XYZ) for _, _, xyz in started)


@pytest.mark.parametrize('reason', ['no need to compute thermo', 'All core species'])
def test_a_resumed_arc_run_computes_only_the_thermo_that_is_needed(minimal_project_directory, monkeypatch, reason):
    """If all reasons for a species say that its thermo is not needed, ARC is told so, also at a resume."""
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    t3.add_species(T3Species(label='water', smiles='O'), reasons=f'(i 1) {reason}')
    os.makedirs(t3.paths['ARC'])
    save_yaml_file(path=t3.paths['ARC restart'],
                   content={'project': 'T3', 'species': [ARCSpecies(label='s0_water', smiles='O').as_dict()]})
    got = run_arc_up_to_its_constructor(t3, monkeypatch, input_file_path=t3.paths['ARC restart'])
    assert [spc.compute_thermo for spc in got['species']] == [reason == 'All core species']


@pytest.mark.parametrize('entry', [{'label': 'water', 'xyz': WATER_XYZ},
                                   {'label': 'water', 'xyz': WATER_XYZ, 'multiplicity': 1, 'charge': 0},
                                   {'label': 'water', 'xyz': WATER_XYZ, 'smiles': 'O'},
                                   {'label': 'water', 'xyz': WATER_XYZ, 'smiles': 'O', 'rotors_dict': None}],
                         ids=['alone', 'with multiplicity', 'with SMILES', 'no rotors'])
def test_a_species_given_by_its_coordinates_reaches_arc(minimal_project_directory, monkeypatch, entry):
    """What a user writes for a species gets to ARC: its coordinates, and that its rotors are not to be scanned."""
    t3 = run_minimal(project_directory=minimal_project_directory, iteration=1, set_paths=True)
    species = run_arc_up_to_its_constructor(t3, monkeypatch, arc_kwargs={'species': [entry]})['species'][0]
    assert species.label == 'water' and species.mol.to_smiles() == 'O'
    if 'rotors_dict' in entry:
        assert species.rotors_dict is None
    assert species.get_xyz(generate=False) == str_to_xyz(WATER_XYZ)


INPUT_SPECIES = [{'label': 'OH', 'smiles': '[OH]'}, {'label': 'CH4', 'smiles': 'C'}, {'label': 'H2O', 'smiles': 'O'},
                 {'label': 'CH3', 'smiles': '[CH3]'}]
INPUT_REACTION = {'label': REFINED_RXN}
GUESS_XYZ = 'O 0 0 0\nH 0 0 1.2\nC 0 0 2.4\nH 0 1 2.8\nH 1 0 2.8\nH -1 0 2.8\nH 0 0 -1'


def build_t3_with_input_species(project_directory: str, monkeypatch, species: list[dict] | None = None,
                                reactions: list[dict] | None = None, **arc_run) -> tuple[T3, list, list, list]:
    """
    Return a T3 object whose qm block asks for species and reactions, by default for four species and their reaction,
    with stand-ins for RMG and ARC, and the lists of its RMG runs, of its ARC runs and of what ARC was asked for.
    """
    t3, rmg_runs = build_t3_for_loop(project_directory)
    share_libraries(t3)
    t3.iteration = 0  # As in a T3 that a user starts.
    t3.set_paths()
    if species is None:
        species, reactions = INPUT_SPECIES, [INPUT_REACTION] if reactions is None else reactions
    t3.qm['species'], t3.qm['reactions'] = [dict(entry) for entry in species], [dict(rxn) for rxn in reactions or []]
    asked = []
    arc_runs = replace_arc_class(t3, monkeypatch, asked=asked, by_switches=True, **arc_run)
    return t3, rmg_runs, arc_runs, asked


def get_queue_of_iteration_0(t3: T3) -> list[ARCSpecies]:
    """Execute T3 up to the ARC run of iteration 0, and return the species for ARC. ARC does not run."""
    t3.run_arc = mock.Mock(side_effect=KeyboardInterrupt)
    with pytest.raises(KeyboardInterrupt):
        t3.execute()
    return [ARCSpecies(species_dict=species) if isinstance(species, dict) else species
            for species in t3.run_arc.call_args.kwargs['arc_kwargs']['species']]


def test_input_species_reach_the_store_and_the_libraries(minimal_project_directory, monkeypatch):
    """The species and the reaction of the qm block are computed once, and their results get into the libraries."""
    t3, rmg_runs, arc_runs, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert ([iteration for iteration, _ in arc_runs], asked) == ([0], [ALL_ASKED])
    assert rmg_runs == [(1, False)]
    assert get_states(t3) == ALL_ASKED_CONVERGED
    stored = read_yaml_file(os.path.join(minimal_project_directory, 'species.yml'))
    assert [entry['label'] for entry in stored.values()] == ['OH', 'CH4', 'H2O', 'CH3']
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])
    assert end_block(log) == ['All 4 species and 1 reactions that T3 asked for were refined.']
    assert warnings_and_errors(log) == []
    for label, qm_label in zip(['OH', 'CH4', 'H2O', 'CH3'], ASKED_SPECIES):
        assert log.count(f'Species {label} of the qm block is computed as {qm_label}.') == 1
    assert log.count(f'Reaction {REFINED_RXN} of the qm block is computed as {ASKED_RXN}.') == 1


def test_input_species_are_not_asked_for_again(minimal_project_directory, monkeypatch):
    """A species of the qm block that T3 finds in the model by another label is not computed a second time."""
    species = [{'label': 'hydroperoxyl', 'smiles': 'O[O]'}]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    t3.t3['options']['all_core_species'] = True
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert asked == [(['s0_hydroperoxyl'], []), (['s1_H2O2'], [])]


@pytest.mark.parametrize('entry', [
    {'label': 'water', 'smiles': 'O', 'xyz': WATER_XYZ},
    {'label': 'water', 'xyz': WATER_XYZ, 'multiplicity': 1, 'charge': 0},
    {'label': 'water', 'smiles': 'O', 'bond_corrections': {'H-O': 1}, 'rotors_dict': None, 'external_symmetry': 2},
    {'label': 'water', 'smiles': 'O', 'compute_thermo': False}], ids=['xyz', 'xyz alone', 'settings', 'no thermo'])
def test_input_species_reach_arc_as_the_user_wrote_them(minimal_project_directory, monkeypatch, entry):
    """ARC gets an entry as it would read it alone, but under T3's label."""
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=[entry])
    species, = get_queue_of_iteration_0(t3)
    alone = ARCSpecies(species_dict=dict(entry))
    assert species.is_isomorphic(alone)
    queued, expected = species.as_dict(), alone.as_dict()
    queued_label, expected_label = queued.pop('label'), expected.pop('label')
    assert queued_label == 's0_water' and expected_label == 'water'
    # The graphs were compared above. Their atoms have other IDs.
    queued_mol, expected_mol = queued.pop('mol'), expected.pop('mol')
    assert queued_mol and expected_mol
    assert queued == expected


def test_input_species_with_a_label_that_arc_cannot_use(minimal_project_directory, monkeypatch):
    """T3 makes the label from the formula, as for a species that T3 chooses. The reaction uses the user's labels."""
    species = [{'label': 'propyl(n)', 'smiles': '[CH2]CC'}, {'label': 'propyl(i)', 'smiles': 'C[CH]C'}]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species,
                                                  reactions=[{'label': 'propyl(n) <=> propyl(i)'}])
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert asked == [(['s0_C3H7', 's1_C3H7'], ['s0_C3H7 <=> s1_C3H7'])]
    assert {status for status, _ in get_states(t3).values()} == {T3Status.CONVERGED}
    assert 'Species propyl(n) of the qm block is computed as s0_C3H7.' in log
    assert 'Species propyl(i) of the qm block is computed as s1_C3H7.' in log


def test_input_species_with_coordinates_in_the_rmg_block(minimal_project_directory, monkeypatch):
    """Coordinates of the rmg block reach ARC if the entry has none. A transition state goes to ARC as it is."""
    entries = [{'label': 'H2', 'smiles': '[H][H]'}, {'label': 'TS0', 'is_ts': True, 'multiplicity': 2, 'charge': 0},
               {'label': 'H', 'smiles': '[H]', 'xyz': 'H 0.0 0.0 5.0'}]
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=entries)
    in_rmg_block = {species['label']: species for species in t3.rmg['species']}
    in_rmg_block['H2']['xyz'], in_rmg_block['H']['xyz'] = ['H 0.0 0.0 0.0\nH 0.0 0.0 0.74'], ['H 0.0 0.0 1.0']
    queued = {species.label: species for species in get_queue_of_iteration_0(t3)}
    assert set(queued) == {'TS0', 's0_H2', 's1_H'} and queued['TS0'].is_ts
    assert queued['s0_H2'].get_xyz(generate=False)['coords'][1][2] == 0.74
    expected = ARCSpecies(species_dict=entries[2])
    assert queued['s1_H'].get_xyz(generate=False) == expected.get_xyz(generate=False)
    assert queued['s1_H'].conformers == expected.conformers
    assert [species.label for species in t3.species.values()] == ['H2', 'H']


def test_input_species_without_thermo_is_not_judged(minimal_project_directory, monkeypatch):
    """With ``compute_thermo: false`` a missing thermo is no failure."""
    species = [{'label': 'water', 'smiles': 'O', 'compute_thermo': False}]
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species,
                                              thermo_failures={'s0_water': 'not asked for'})
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert get_states(t3) == {'s0_water': (T3Status.CONVERGED, None)}
    assert warnings_and_errors(log) == []


def test_input_species_twice_the_same_molecule(minimal_project_directory, monkeypatch):
    """Two entries of one molecule, also with the same label, are computed once. A reaction may use either label."""
    species = INPUT_SPECIES + [{'label': 'hydroxyl', 'smiles': '[OH]'}, {'label': 'CH4', 'smiles': 'C'}]
    reactions = [{'label': 'hydroxyl + CH4 <=> H2O + CH3'}, INPUT_REACTION]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species,
                                                  reactions=reactions)
    error, log = _execute(t3, monkeypatch)
    assert error is None and asked == [ALL_ASKED]
    assert 'Species hydroxyl of the qm block is the same molecule as OH, and is computed once, as s0_OH.' in log
    assert 'Species CH4 of the qm block is the same molecule as CH4, and is computed once, as s1_CH4.' in log
    assert f'Reaction {REFINED_RXN} of the qm block is there twice, and is computed once, as {ASKED_RXN}.' in log


@pytest.mark.parametrize('first', [False, True])
def test_input_species_twice_with_thermo_asked_for_once(minimal_project_directory, monkeypatch, first):
    """Of two entries of one molecule, one asks for its thermo: it is computed, and judged."""
    species = [{'label': 'water', 'smiles': 'O', 'compute_thermo': first},
               {'label': 'steam', 'smiles': 'O', 'compute_thermo': not first}]
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species,
                                              thermo_failures={'s0_water': NO_THERMO})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert get_states(t3) == {'s0_water': (T3Status.SKIPPED, f'ARC computed no thermo: {NO_THERMO}')}
    entry, = read_yaml_file(os.path.join(minimal_project_directory, 'iteration_0', 'ARC', 'input.yml'))['species']
    assert entry.get('compute_thermo', True)


WATER = {'label': 'water', 'smiles': 'O'}
NO_ENTRY_WANTED = [pytest.param({'include_in_thermo_lib': False}, id='not for the library'),
                   pytest.param({'e0_only': True}, id='energy alone')]


@pytest.mark.parametrize('chosen_by_t3', [False, True], ids=['of the qm block', 'chosen by T3'])
def test_review_no_thermo_asked_for_at_all(minimal_project_directory, monkeypatch, chosen_by_t3):
    """With ``compute_thermo: false`` for the whole run, ARC writes no thermo library, and no species is skipped."""
    t3, _, arc_runs, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                                     species=[] if chosen_by_t3 else [WATER])
    t3.t3['options']['all_core_species'] = chosen_by_t3
    t3.qm['compute_thermo'] = False
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert [iteration for iteration, _ in arc_runs] == [1 if chosen_by_t3 else 0]
    assert not os.path.exists(t3.paths['T3 thermo lib'])
    assert t3.species and set(get_states(t3).values()) == {(T3Status.CONVERGED, None)}
    assert warnings_and_errors(log) == []


@pytest.mark.parametrize('wish', NO_ENTRY_WANTED)
def test_review_no_entry_asked_for(minimal_project_directory, monkeypatch, wish):
    """The user wants no entry of one species. This is no failure, and ARC gets the switches as the user wrote them."""
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                              species=[{**WATER, **wish}, {'label': 'CH4', 'smiles': 'C'}])
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert list(read_thermo_library(t3.paths['T3 thermo lib'])) == ['s1_CH4']
    assert get_states(t3) == {'s0_water': (T3Status.CONVERGED, None), 's1_CH4': (T3Status.CONVERGED, None)}
    assert warnings_and_errors(log) == []
    arc_input = read_yaml_file(os.path.join(minimal_project_directory, 'iteration_0', 'ARC', 'input.yml'))
    species = ARCSpecies(species_dict=arc_input['species'][0])
    alone = ARCSpecies(species_dict={**WATER, **wish})
    assert species.compute_thermo is True
    assert (species.include_in_thermo_lib, species.e0_only) == (alone.include_in_thermo_lib, alone.e0_only)


@pytest.mark.parametrize('wish', NO_ENTRY_WANTED)
@pytest.mark.parametrize('first', [False, True], ids=['entry wanted by the second', 'entry wanted by the first'])
def test_review_one_of_two_entries_wants_the_thermo_in_the_library(minimal_project_directory, monkeypatch, wish, first):
    """Of two entries of one molecule, one wants its thermo in the library: ARC is asked for it, and it is judged."""
    entries = [WATER, {'label': 'steam', 'smiles': 'O', **wish}]
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                              species=entries if first else entries[::-1],
                                              thermo_failures={'s0_water': NO_THERMO, 's0_steam': NO_THERMO})
    error, _ = _execute(t3, monkeypatch)
    assert error is None
    assert list(get_states(t3).values()) == [(T3Status.SKIPPED, f'ARC computed no thermo: {NO_THERMO}')]
    entry, = read_yaml_file(os.path.join(minimal_project_directory, 'iteration_0', 'ARC', 'input.yml'))['species']
    species = ARCSpecies(species_dict=entry)
    assert (species.compute_thermo, species.include_in_thermo_lib, species.e0_only) == (True, True, False)


@pytest.mark.parametrize('wish, switches', [
    pytest.param({'include_in_thermo_lib': False}, (True, False, False), id='not for the library'),
    pytest.param({'e0_only': True}, (True, True, True), id='energy alone')])
@pytest.mark.parametrize('first', [False, True], ids=['no thermo second', 'no thermo first'])
def test_review_none_of_two_entries_wants_the_thermo_in_the_library(minimal_project_directory, monkeypatch, wish,
                                                                    switches, first):
    """Of two entries of one molecule, one wants no thermo. What the other one asks for is computed, and no more."""
    entries = [{**WATER, 'compute_thermo': False}, {'label': 'steam', 'smiles': 'O', **wish}]
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                              species=entries if first else entries[::-1])
    species, = get_queue_of_iteration_0(t3)
    assert (species.compute_thermo, species.include_in_thermo_lib, species.e0_only) == switches


def test_input_species_with_one_label_for_two_molecules(minimal_project_directory, monkeypatch):
    """One label for two molecules is an error before anything runs, since T3 cannot tell what a reaction means."""
    species = [{'label': 'C3H7', 'smiles': '[CH2]CC'}, {'label': 'C3H7', 'smiles': 'C[CH]C'}]
    t3, rmg_runs, arc_runs, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    error, _ = _execute(t3, monkeypatch)
    assert isinstance(error, ValueError) and 'two different species with the label C3H7' in str(error)
    assert (rmg_runs, arc_runs) == ([], [])


@pytest.mark.parametrize('labels', [('O2(T)', 'O2(S)'), ('O2', 'O2')], ids=['two labels', 'one label'])
def test_input_species_with_one_structure_for_two_spin_states(minimal_project_directory, monkeypatch, labels):
    """
    One structure with two multiplicities is an error before anything runs: only one of the two would be computed. ARC
    has one structure for both states of O2, since the unpaired electrons are on two atoms.
    """
    species = [{'label': label, 'smiles': '[O][O]', 'multiplicity': multiplicity}
               for label, multiplicity in zip(labels, (3, 1))]
    t3, rmg_runs, arc_runs, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    error, _ = _execute(t3, monkeypatch)
    assert isinstance(error, ValueError)
    assert f'Species {labels[1]} and {labels[0]} of the qm block' in str(error)
    assert 'different multiplicities (1 and 3)' in str(error)
    assert 'adjacency list' in str(error) and '"adjlist"' in str(error)
    assert (rmg_runs, arc_runs) == ([], [])


def test_input_species_two_spin_states_by_their_structures(minimal_project_directory, monkeypatch):
    """Each spin state given by its own adjacency list is computed, as the error for one structure advises."""
    hydrogens = '2 H u0 p0 c0 {1,S}\n3 H u0 p0 c0 {1,S}'
    species = [{'label': 'CH2_T', 'adjlist': f'1 C u2 p0 c0 {{2,S}} {{3,S}}\n{hydrogens}', 'multiplicity': 3},
               {'label': 'CH2_S', 'adjlist': f'1 C u0 p1 c0 {{2,S}} {{3,S}}\n{hydrogens}', 'multiplicity': 1}]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    error, _ = _execute(t3, monkeypatch)
    assert error is None and asked == [(['s0_CH2_T', 's1_CH2_S'], [])]
    assert [species.multiplicity for species in t3.species.values()] == [3, 1]


def test_input_species_missing_in_a_reaction(minimal_project_directory, monkeypatch):
    """A reaction with species that the qm block does not list is an error that names them, before anything runs."""
    t3, rmg_runs, arc_runs, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                                            species=INPUT_SPECIES[:2], reactions=[INPUT_REACTION])
    error, _ = _execute(t3, monkeypatch)
    assert isinstance(error, ValueError) and str(error).endswith('does not list: H2O, CH3.')
    assert f'The reaction {REFINED_RXN} of the qm block' in str(error)
    assert (rmg_runs, arc_runs) == ([], [])


@pytest.mark.parametrize('reaction', [
    {'reactants': ['OH', 'CH4'], 'products': ['H2O', 'CH3']},
    {**INPUT_REACTION, 'ts_xyz_guess': [GUESS_XYZ]},
    {**INPUT_REACTION, 'xyz': [GUESS_XYZ], 'ts_label': 'TS7', 'family': 'H_Abstraction'}],
    ids=['no label', 'guess', 'guess as xyz'])
def test_input_species_in_a_reaction(minimal_project_directory, monkeypatch, reaction):
    """A reaction is given by its label or by its two sides. What the user wrote on its transition state is kept."""
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=INPUT_SPECIES,
                                                  reactions=[reaction])
    error, _ = _execute(t3, monkeypatch)
    assert error is None and asked == [ALL_ASKED] and get_states(t3) == ALL_ASKED_CONVERGED
    entry, = read_yaml_file(os.path.join(minimal_project_directory, 'iteration_0', 'ARC', 'input.yml'))['reactions']
    guess = reaction.get('ts_xyz_guess') or reaction.get('xyz')
    assert t3.reactions[0].ts_xyz_guess == (guess or []) and entry.get('ts_xyz_guess') == guess
    assert entry.get('ts_label') == reaction.get('ts_label')
    if 'family' in reaction:
        assert (entry['family'], entry['family_source']) == ('H_Abstraction', 'input')


@pytest.mark.parametrize('reaction', [{'label': 'OH + OH <=> H2O + O'}, {'label': 'OH + hydroxyl <=> H2O + O'},
                                      {'reactants': ['OH', 'OH'], 'products': ['H2O', 'O']}],
                         ids=['label', 'two labels', 'no label'])
def test_input_species_two_of_one_in_a_reaction(minimal_project_directory, monkeypatch, reaction):
    """A species that takes part twice is there twice in the label that ARC gets."""
    species = [{'label': 'OH', 'smiles': '[OH]'}, {'label': 'hydroxyl', 'smiles': '[OH]'},
               {'label': 'H2O', 'smiles': 'O'}, {'label': 'O', 'smiles': '[O]'}]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species,
                                                  reactions=[reaction])
    error, _ = _execute(t3, monkeypatch)
    label = 's0_OH + s0_OH <=> s1_H2O + s2_O'
    assert error is None and asked == [(['s0_OH', 's1_H2O', 's2_O'], [label])]
    assert get_states(t3)[label] == (T3Status.CONVERGED, None)
    assert t3.reactions[0].reactant_keys == [0, 0]


def test_input_species_that_are_in_the_store_already(minimal_project_directory, monkeypatch):
    """Who builds a T3 object in Python may add a reaction to it before it executes: ARC gets it, as it was added."""
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=[])
    t3.add_reaction(make_reaction(REFINED_RXN), reasons='added in Python')
    error, _ = _execute(t3, monkeypatch)
    assert error is None and asked == [ALL_ASKED] and get_states(t3) == ALL_ASKED_CONVERGED


def test_input_species_added_after_the_start(minimal_project_directory, monkeypatch):
    """A species that is added to the qm block of a project that has begun is not computed, and is named once."""
    first, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch)
    assert _execute(first, monkeypatch)[0] is None
    second, _, arc_runs, _ = build_t3_with_input_species(
        minimal_project_directory, monkeypatch, reactions=[INPUT_REACTION],
        species=INPUT_SPECIES + [{'label': 'ethane', 'smiles': 'CC'}, {'label': 'TS0', 'is_ts': True}])
    error, log = _execute(second, monkeypatch)
    assert error is None and arc_runs == []
    named = [line for line in warnings_and_errors(log) if 'does not have in its store' in line]
    assert len(named) == 1 and 'store: ethane.' in named[0]


def test_input_species_with_a_lost_file_after_the_start(minimal_project_directory, monkeypatch):
    """In a project that has begun, an entry that can no longer be read is a warning, not the end of T3."""
    first, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch)
    assert _execute(first, monkeypatch)[0] is None
    lost = [{'label': 'ethane', 'yml_path': os.path.join(minimal_project_directory, 'lost.yml')}]
    second, _, arc_runs, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=lost)
    error, log = _execute(second, monkeypatch)
    assert error is None and arc_runs == []
    warnings = [line for line in warnings_and_errors(log) if 'Could not compare the species of the qm block' in line]
    assert len(warnings) == 1 and 'lost.yml' in warnings[0]


def stop_in_iteration_0(project_directory: str, monkeypatch, at: str) -> T3:
    """
    Let T3 stop in iteration 0, and return its T3 object with the paths of this iteration.

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        at (str): 'execute' (as ARC executes), 'process_arc_run' (before T3 takes ARC's results) or 'run_rmg' (after).
    """
    t3, _, _, _ = build_t3_with_input_species(project_directory, monkeypatch,
                                              watch=die_as_arc_executes if at == 'execute' else None)
    if at != 'execute':
        setattr(t3, at, mock.Mock(side_effect=KeyboardInterrupt))
    with pytest.raises(KeyboardInterrupt):
        t3.execute()
    assert not os.path.isdir(os.path.join(project_directory, 'iteration_1'))
    t3.iteration = 0
    t3.set_paths()
    return t3


def assert_goes_on_from_iteration_0(project_directory: str, monkeypatch, asked_again: bool) -> tuple[list, list]:
    """
    Execute a new T3 on the folder of one that stopped in iteration 0, and check that all is computed and gets into the
    libraries once, and that T3 goes on at the RMG run of iteration 1.

    Returns:
        tuple[list, list]: The project names of the ARC runs, and the warnings and errors of the log of this start.
    """
    log_path = os.path.join(project_directory, 't3.log')
    if os.path.isfile(log_path):
        os.remove(log_path)
    t3, rmg_runs, arc_runs, asked = build_t3_with_input_species(project_directory, monkeypatch)
    error, log = _execute(t3, monkeypatch)
    assert error is None
    assert rmg_runs == [(1, False)]
    assert asked == ([ALL_ASKED] if asked_again else [])
    assert [iteration for iteration, _ in arc_runs] == [0] * asked_again
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert_each_entry_is_there_once(t3, species=ASKED_SPECIES, reactions=[ASKED_RXN])
    return [project for _, project in arc_runs], warnings_and_errors(log)


@pytest.mark.parametrize('stop', ['before the results were taken', 'after the results were taken',
                                  'ARC left a restart file', 'ARC left no restart file'])
def test_input_species_stop_in_iteration_0(minimal_project_directory, monkeypatch, stop):
    """T3 stops in iteration 0. The next T3 computes nothing twice, and the results get into the libraries."""
    at = 'execute' if stop.startswith('ARC') else 'process_arc_run' if stop.startswith('before') else 'run_rmg'
    first = stop_in_iteration_0(minimal_project_directory, monkeypatch, at=at)
    if stop == 'ARC left a restart file':
        save_yaml_file(path=first.paths['ARC restart'],
                       content={**read_yaml_file(first.paths['ARC input']), 'project': 'named_in_the_restart_file'})
    projects, warnings = assert_goes_on_from_iteration_0(minimal_project_directory, monkeypatch,
                                                         asked_again=at == 'execute')
    assert ('named_in_the_restart_file' in projects) == (stop == 'ARC left a restart file')
    assert len(warnings) == (stop == 'ARC left no restart file')
    assert all(NO_RESTART_FILE_WARNING in warning for warning in warnings)


@pytest.mark.parametrize('lose', ['the end line of the log', 'the log', 'the start file'])
def test_input_species_stop_in_iteration_0_and_a_lost_file(minimal_project_directory, monkeypatch, lose):
    """What T3 stored in iteration 0 and one sign that ARC ended are enough to go on, without another ARC run."""
    at = 'process_arc_run' if lose == 'the start file' else 'run_rmg'
    first = stop_in_iteration_0(minimal_project_directory, monkeypatch, at=at)
    if lose == 'the end line of the log':
        with open(first.paths['ARC log'], 'w') as f:
            f.write('ARC execution initiated on Sat Nov  7 09:00:00 2026\n')
    else:
        os.remove(first.paths['ARC start file' if lose == 'the start file' else 'ARC log'])
    _, warnings = assert_goes_on_from_iteration_0(minimal_project_directory, monkeypatch, asked_again=False)
    assert warnings == []


@pytest.mark.parametrize('at', ['process_arc_run', 'run_rmg', 'execute'])
def test_input_species_of_an_older_t3_in_iteration_0(minimal_project_directory, monkeypatch, at):
    """An older T3 stored nothing of iteration 0: T3 says so and starts from scratch."""
    stop_in_iteration_0(minimal_project_directory, monkeypatch, at=at)
    for name in ('species.yml', 'reactions.yml'):
        save_yaml_file(path=os.path.join(minimal_project_directory, name), content=dict())
    for name in ('Libraries', 'shared'):
        shutil.rmtree(os.path.join(minimal_project_directory, name), ignore_errors=True)
    _, warnings = assert_goes_on_from_iteration_0(minimal_project_directory, monkeypatch, asked_again=True)
    assert len(warnings) == 1
    assert 'cannot be taken up' in warnings[0]
    assert 'computes the species and reactions of the qm block again' in warnings[0]


def test_input_species_without_a_way_back_to_the_arc_run(minimal_project_directory, monkeypatch):
    """T3 stored the species, but ARC's folder was removed: T3 starts from scratch, and all is asked for again."""
    first = stop_in_iteration_0(minimal_project_directory, monkeypatch, at='execute')
    shutil.rmtree(first.paths['ARC'])
    _, warnings = assert_goes_on_from_iteration_0(minimal_project_directory, monkeypatch, asked_again=True)
    assert warnings == []


def test_input_species_arc_could_not_be_set_up(minimal_project_directory, monkeypatch):
    """ARC's constructor raises in iteration 0: the next start asks for all again, without a warning."""
    first, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch,
                                                 constructor_error=ValueError('a wrong setting'))
    error, _ = _execute(first, monkeypatch)
    assert isinstance(error, ValueError) and str(error) == 'a wrong setting'
    _, warnings = assert_goes_on_from_iteration_0(minimal_project_directory, monkeypatch, asked_again=True)
    assert warnings == []


def queue_and_store_one_species(project_directory: str, monkeypatch, entry: dict) -> tuple[ARCSpecies, T3Species]:
    """Return the only species of a qm block as ARC gets it, and as T3 stores it."""
    t3, _, _, _ = build_t3_with_input_species(project_directory, monkeypatch, species=[entry])
    queued, = get_queue_of_iteration_0(t3)
    stored, = t3.species.values()
    return queued, stored


def write_arkane_file_of_water(path: str) -> str:
    """Write the parts of an Arkane species file that ARC reads, for water, and return the path."""
    xyz = str_to_xyz(WATER_XYZ)
    save_yaml_file(path=path, content={
        'label': 'water', 'smiles': 'O',
        'conformer': {'coordinates': {'value': {'object': [list(coords) for coords in xyz['coords']]}},
                      'number': {'value': {'object': [8, 1, 1]}},
                      'E0': {'value': -300.0, 'units': 'kJ/mol'}}})
    return path


@pytest.mark.parametrize('smiles, charge', [('[NH4+]', 1), ('[OH-]', -1), ('[O-][O-]', -2), ('[NH3+]CC[NH3+]', 2)])
def test_fresh_ion_has_the_charge_of_its_structure(minimal_project_directory, monkeypatch, smiles, charge):
    """The user gives an ion by its structure alone: ARC computes the ion, not a neutral species."""
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch,
                                                 {'label': 'ion', 'smiles': smiles})
    assert (queued.charge, queued.multiplicity) == (charge, 1)
    assert (stored.charge, stored.multiplicity) == (charge, 1)


@pytest.mark.parametrize('smiles, charge', [('[NH4+]', 1), ('[O-][O-]', -2)])
def test_fresh_ion_has_the_charge_of_its_structure_by_run_arc(minimal_project_directory, monkeypatch, smiles, charge):
    """The same for a dictionary that ``run_arc()`` gets directly."""
    t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=[])
    species, = run_arc_up_to_its_constructor(
        t3, monkeypatch, arc_kwargs={'species': [{'label': 'ion', 'smiles': smiles}]})['species']
    assert (species.charge, species.multiplicity) == (charge, 1)


@pytest.mark.parametrize('key, value', [('conformers', ['O 0 0 0\nO 0 0 1.5']), ('rotors_dict', None)])
def test_fresh_ion_with_a_key_of_the_restart_file(minimal_project_directory, monkeypatch, key, value):
    """A key that only ARC's restart file has reaches ARC, beside the charge of the structure."""
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch,
                                                 {'label': 'ion', 'smiles': '[O-][O-]', key: value})
    assert queued.charge == stored.charge == -2
    if key == 'conformers':
        assert queued.conformers == [str_to_xyz(value[0])]
    else:
        assert queued.rotors_dict is None


@pytest.mark.parametrize('smiles', ['[CH2]', '[O]'])
@pytest.mark.parametrize('further', [{}, {'rotors_dict': None}], ids=['alone', 'with a key of the restart file'])
def test_fresh_singlet_has_no_unpaired_electron(minimal_project_directory, monkeypatch, smiles, further):
    """The multiplicity that the user gives beside SMILES determines the structure, for ARC and in the store."""
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch,
                                                 {'label': 'singlet', 'smiles': smiles, 'multiplicity': 1, **further})
    for species in (queued, stored):
        assert (species.multiplicity, species.mol.multiplicity, species.mol.get_radical_count()) == (1, 1, 0)


def test_fresh_two_spin_states_by_their_multiplicities(minimal_project_directory, monkeypatch):
    """CH2 with multiplicity 3 and CH2 with multiplicity 1 are two species with two structures. Both are computed."""
    species = [{'label': 'CH2_T', 'smiles': '[CH2]', 'multiplicity': 3},
               {'label': 'CH2_S', 'smiles': '[CH2]', 'multiplicity': 1}]
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    error, _ = _execute(t3, monkeypatch)
    assert error is None and asked == [(['s0_CH2_T', 's1_CH2_S'], [])]
    assert get_states(t3) == {label: (T3Status.CONVERGED, None) for label in ('s0_CH2_T', 's1_CH2_S')}
    arc_input = read_yaml_file(os.path.join(minimal_project_directory, 'iteration_0', 'ARC', 'input.yml'))
    for both in ([ARCSpecies(species_dict=entry) for entry in arc_input['species']], list(t3.species.values())):
        assert [(spc.multiplicity, spc.mol.get_radical_count()) for spc in both] == [(3, 2), (1, 0)]


@pytest.mark.parametrize('place', ['qm block', 'restart file'])
@pytest.mark.parametrize('switch, value', [('compute_thermo', False), ('include_in_thermo_lib', False),
                                           ('e0_only', True)])
def test_fresh_switch_beside_an_arkane_file(minimal_project_directory, monkeypatch, switch, value, place):
    """A switch beside a ``yml_path`` reaches ARC, also if T3 resumes the ARC run."""
    path = write_arkane_file_of_water(os.path.join(minimal_project_directory, 'water.yml'))
    entry = {'label': 'water', 'yml_path': path, switch: value}
    if place == 'qm block':
        species, _ = queue_and_store_one_species(minimal_project_directory, monkeypatch, entry)
    else:
        t3, _, _, _ = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=[])
        os.makedirs(t3.paths['ARC'])
        save_yaml_file(path=t3.paths['ARC restart'],
                       content={'project': 'T3', 'species': [ARCSpecies(**entry).as_dict()]})
        species, = run_arc_up_to_its_constructor(t3, monkeypatch, input_file_path=t3.paths['ARC restart'])['species']
    assert getattr(species, switch) is value
    assert species.yml_path == path and species.final_xyz == str_to_xyz(WATER_XYZ) and species.e0 == -300.0


@pytest.mark.parametrize('entry, charge, multiplicity', [
    pytest.param({'smiles': 'O', 'charge': 1, 'multiplicity': 2}, 1, 2, id='given'),
    pytest.param({'smiles': '[NH3+]CC(=O)[O-]'}, 0, 1, id='zwitterion')])
def test_fresh_charge_and_multiplicity(minimal_project_directory, monkeypatch, entry, charge, multiplicity):
    """What the user gives is taken as it is, and a zwitterion is neutral."""
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch, {'label': 'spc', **entry})
    assert (queued.charge, queued.multiplicity) == (charge, multiplicity)
    assert (stored.charge, stored.multiplicity) == (charge, multiplicity)


@pytest.mark.parametrize('smiles', [{}, {'smiles': 'O'}], ids=['alone', 'with SMILES'])
@pytest.mark.parametrize('key', ['xyz', 'initial_xyz', 'final_xyz'])
def test_fresh_coordinates_by_each_name(minimal_project_directory, monkeypatch, key, smiles):
    """The coordinates reach ARC under the name that the user gave them, and are there once."""
    species, _ = queue_and_store_one_species(minimal_project_directory, monkeypatch,
                                             {'label': 'water', key: WATER_XYZ, **smiles})
    xyz = str_to_xyz(WATER_XYZ)
    assert species.get_xyz(generate=False) == xyz and species.mol.to_smiles() == 'O'
    assert {'xyz': species.conformers, 'initial_xyz': [species.initial_xyz], 'final_xyz': [species.final_xyz]} \
        == {'xyz': [], 'initial_xyz': [None], 'final_xyz': [None], key: [xyz]}


def test_fresh_graph_by_an_adjacency_list_under_mol(minimal_project_directory, monkeypatch):
    """ARC's restart reader also takes an adjacency list as ``mol``, and so may the user."""
    graph = '1 C u0 p1 c0 {2,S} {3,S}\n2 H u0 p0 c0 {1,S}\n3 H u0 p0 c0 {1,S}'
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch, {'label': 'CH2', 'mol': graph})
    for species in (queued, stored):
        assert (species.multiplicity, species.mol.get_radical_count(), len(species.mol.atoms)) == (1, 0, 3)


def test_fresh_record_of_arc_keeps_what_arc_computed(minimal_project_directory, monkeypatch):
    """The user puts a species as ARC wrote it into the qm block: ARC gets it with all that ARC had found."""
    record = make_species_of_a_stopped_arc_run()[0].as_dict()
    species, _ = queue_and_store_one_species(minimal_project_directory, monkeypatch, record)
    assert (species.e_elect, species.opt_level) == (-2.0e5, 'wb97xd/def2tzvp')
    assert species.final_xyz == str_to_xyz(WATER_XYZ)


@pytest.mark.parametrize('entry', [{'smiles': 'CCO'}, {'smiles': '[CH2]', 'multiplicity': 1}, {'smiles': '[OH-]'}],
                         ids=['ethanol', 'singlet CH2', 'OH-'])
def test_fresh_record_of_arc_without_coordinates(minimal_project_directory, monkeypatch, entry):
    """A species as ARC wrote it may have its graph alone. It is read by this graph, with what ARC had computed."""
    species = ARCSpecies(label='spc', **entry)
    species.e_elect = -2.0e5
    record = species.as_dict()
    assert not {'smiles', 'adjlist', 'initial_xyz', 'final_xyz', 'conformers'} & set(record)
    queued, stored = queue_and_store_one_species(minimal_project_directory, monkeypatch, record)
    assert queued.e_elect == -2.0e5
    for spc in (queued, stored):
        assert (spc.charge, spc.multiplicity) == (species.charge, species.multiplicity)
        assert spc.mol.is_isomorphic(species.mol) and spc.mol.get_radical_count() == 0


@pytest.mark.parametrize('label', ['OH(4)', 'water#1'])
def test_fresh_label_that_arc_changes_beside_a_key_of_the_restart_file(minimal_project_directory, monkeypatch, label):
    """Both labels, the one of ARC and the one of the user, are the same with such a key and without it."""
    entry = {'label': label, 'smiles': 'O'}
    labels = list()
    for further in ({}, {'rotors_dict': None}):
        species, _ = queue_and_store_one_species(minimal_project_directory, monkeypatch, {**entry, **further})
        labels.append((species.label, species.original_label))
    assert labels[0] == labels[1] and labels[0][1] == label


@pytest.mark.parametrize('failed', ['s0_s1_water', 's1_water'], ids=['methane fails', 'water fails'])
def test_fresh_label_of_the_user_is_the_one_of_t3_for_another_species(minimal_project_directory, monkeypatch, failed):
    """The user calls methane as T3 calls water for ARC. Each of the two gets its own result."""
    species = [{'label': 's1_water', 'smiles': 'C'}, {'label': 'water', 'smiles': 'O'}]
    labels = ['s0_s1_water', 's1_water']
    t3, _, _, asked = build_t3_with_input_species(minimal_project_directory, monkeypatch, species=species)
    replace_arc_class(t3, monkeypatch, asked=asked, species={label: label != failed for label in labels})
    error, _ = _execute(t3, monkeypatch)
    assert error is None and asked == [(labels, [])]
    assert {label: status for label, (status, _) in get_states(t3).items()} \
        == {label: T3Status.FAILED if label == failed else T3Status.CONVERGED for label in labels}


TWO_SIDES = {'reactants': ['OH', 'CH4'], 'products': ['H2O', 'CH3']}
TS_SETTINGS = {'ts_xyz_guess': [GUESS_XYZ], 'ts_label': 'TS7', 'family': 'H_Abstraction'}


def build_t3_with_a_reaction_in_both_places(project_directory: str, monkeypatch, reaction: dict | ARCReaction,
                                            species: list[dict] | None = None, added: dict | None = None,
                                            **arc_run) -> tuple[T3, list]:
    """
    Return a T3 object with a reaction in its qm block that was added to it in Python too, and the list of what ARC is
    asked for.

    Args:
        project_directory (str): The per-test project directory.
        monkeypatch (MonkeyPatch): The pytest monkeypatch fixture.
        reaction (dict | ARCReaction): The reaction of the qm block.
        species (list[dict]): The species of the qm block, by default those of the reaction.
        added (dict): What is given for ARC with the reaction that is added in Python.
        **arc_run: Arguments of ``replace_arc_class()``.
    """
    t3, _, _, asked = build_t3_with_input_species(project_directory, monkeypatch, species=species or INPUT_SPECIES)
    if arc_run:
        replace_arc_class(t3, monkeypatch, asked=asked, **arc_run)
    t3.qm['reactions'] = [reaction]
    t3.add_reaction(make_reaction(REFINED_RXN, **(added or dict())), reasons='added in Python')
    return t3, asked


def read_reaction_for_arc(project_directory: str) -> dict:
    """Return the only reaction in the input file of the ARC run of iteration 0."""
    reaction, = read_yaml_file(os.path.join(project_directory, 'iteration_0', 'ARC', 'input.yml'))['reactions']
    return reaction


@pytest.mark.parametrize('form', ['label', 'label that ARC changes', 'two sides', 'other order', 'object with label',
                                  'object with two sides'])
def test_fresh_reaction_in_both_places(minimal_project_directory, monkeypatch, form):
    """However the qm block gives a reaction that is in the store too, ARC gets it once, as the store has it."""
    other_labels = {'OH': 'OH(4)', 'CH4': 'CH4(1)', 'H2O': 'H2O(5)', 'CH3': 'CH3(3)'}
    reaction = {'label': {'label': REFINED_RXN},
                'label that ARC changes': {'label': 'OH(4) + CH4(1) <=> H2O(5) + CH3(3)'},
                'two sides': dict(TWO_SIDES),
                'other order': {'label': 'CH4 + OH <=> CH3 + H2O'},
                'object with label': ARCReaction(label=REFINED_RXN),
                'object with two sides': ARCReaction(**TWO_SIDES)}[form]
    species = [{**entry, 'label': other_labels[entry['label']]} for entry in INPUT_SPECIES] \
        if form == 'label that ARC changes' else INPUT_SPECIES
    t3, asked = build_t3_with_a_reaction_in_both_places(minimal_project_directory, monkeypatch, reaction, species)
    error, log = _execute(t3, monkeypatch)
    assert error is None and asked == [ALL_ASKED]
    assert get_states(t3) == ALL_ASKED_CONVERGED
    assert warnings_and_errors(log) == []
    entry = read_reaction_for_arc(minimal_project_directory)
    assert [spc['label'] for spc in entry['r_species'] + entry['p_species']] == ASKED_SPECIES
    if not form.startswith('object'):
        # ARC gives a reaction object without its species the multiplicity 1, and T3 cannot tell that from a wish.
        assert entry['multiplicity'] == 2


def test_fresh_reaction_in_both_places_keeps_the_multiplicity_of_the_user(minimal_project_directory, monkeypatch):
    """The multiplicity that the qm block gives is not replaced by the one that follows from the species."""
    t3, _ = build_t3_with_a_reaction_in_both_places(minimal_project_directory, monkeypatch,
                                                    {'label': REFINED_RXN, 'multiplicity': 4})
    error, _ = _execute(t3, monkeypatch)
    entry = read_reaction_for_arc(minimal_project_directory)
    assert error is None and (entry['label'], entry['multiplicity']) == (ASKED_RXN, 4)


@pytest.mark.parametrize('in_block, added', [
    pytest.param(TS_SETTINGS, {}, id='in the qm block'),
    pytest.param({}, TS_SETTINGS, id='in Python'),
    pytest.param({'ts_label': 'TS7'}, {**TS_SETTINGS, 'ts_label': 'TS8'}, id='in both')])
def test_fresh_reaction_in_both_places_keeps_what_is_given(minimal_project_directory, monkeypatch, in_block, added):
    """What the user gave on the transition state reaches ARC from either place, and the qm block wins."""
    t3, _ = build_t3_with_a_reaction_in_both_places(minimal_project_directory, monkeypatch,
                                                    {'label': REFINED_RXN, **in_block}, added=added)
    error, _ = _execute(t3, monkeypatch)
    entry = read_reaction_for_arc(minimal_project_directory)
    assert error is None and entry['label'] == ASKED_RXN
    assert {key: entry.get(key) for key in TS_SETTINGS} == TS_SETTINGS and entry['family_source'] == 'input'


def test_fresh_reaction_in_both_places_without_a_rate(minimal_project_directory, monkeypatch):
    """If ARC gets no rate for it, the reaction failed, and the end of the log does not say that ARC did not run it."""
    success = dict()

    def fail_on_the_reaction(step: str):
        if step == 'execute':
            success[read_reaction_for_arc(minimal_project_directory)['label']] = False  # ARC uses the label it got.

    t3, _ = build_t3_with_a_reaction_in_both_places(minimal_project_directory, monkeypatch, {'label': REFINED_RXN},
                                                    watch=fail_on_the_reaction, reactions=success, rates=None)
    error, log = _execute(t3, monkeypatch)
    assert error is None and get_states(t3)[ASKED_RXN][0] == T3Status.FAILED
    lines = [line for line in end_block(log) if ASKED_RXN in line]
    assert len(lines) == 1 and 'before T3 ended' not in lines[0]
