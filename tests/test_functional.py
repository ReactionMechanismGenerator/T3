#!/usr/bin/env python3
# encoding: utf-8

"""
functional test that runs T3's minimal example
"""


import os
import re
import shutil

import pytest

from arc.common import read_yaml_file

from t3 import T3
from t3.chem import T3Species
from t3.common import TEST_DATA_BASE_PATH
from t3.runners.rmg_runner import backup_rmg_files
from t3.utils.dependencies import check_dependencies
from t3.utils.rmg_shim import parse_rmg_library


def test_no_t3_no_qm():
    """Test proper execution of T3 without specifying neither of the t3 nor qm args"""
    rmg_args = {'database': {'thermo_libraries': ['primaryThermoLibrary', 'BurkeH2O2'],
                             'kinetics_libraries': ['primaryH2O2']},
                'species': [{'label': 'H2',
                             'smiles': '[H][H]',
                             'concentration': 0.67},
                            {'label': 'O2',
                             'smiles': '[O][O]',
                             'concentration': 0.33}],
                'reactors': [{'type': 'gas batch constant T P',
                              'T': 1000,
                              'P': 1,
                              'termination_conversion': {'H2': 0.1},
                              'termination_time': [1, 'ms']}],
                'model': {'core_tolerance': 0.01},
                'rmg_execution_type': 'incore',
                }

    t3_object = T3(project='T3_functional_test_1',
                   rmg=rmg_args,
                   clean_dir=True,
                   )
    t3_object.execute()
    with open(os.path.join(t3_object.project_directory, 't3.log'), 'r') as f:
        lines = f.readlines()
    for line in ['#                  The   Tandem   Tool   (T3)                  #\n',
                 'Starting project T3_functional_test_1\n',
                 'T3 iteration 1:\n',
                 ]:
        assert line in lines
    assert not any('T3 iteration 0:\n' in line for line in lines)
    assert any('T3 execution terminated' in line for line in lines)
    shutil.rmtree(t3_object.project_directory, ignore_errors=True)


@pytest.fixture(scope='module')
def computed_thermo_directory() -> str:
    """Compute the thermo of species with ARC, run RMG with the updated data, and return the project directory."""
    T3Species.reset_counter()
    functional_test_directory = os.path.join(TEST_DATA_BASE_PATH, 'functional_2_thermo')
    delete_selective_content_from_test_dirs(test_dir=functional_test_directory)
    input_file = os.path.join(functional_test_directory, 'input.yml')
    input_dict = read_yaml_file(path=input_file)
    input_dict['verbose'] = 20
    input_dict['project_directory'] = functional_test_directory
    check_dependencies()
    t3_object = T3(**input_dict)
    t3_object.execute()
    return functional_test_directory


def test_computing_thermo(computed_thermo_directory):
    """
    Tests computing thermo for two species and running RMG with the updated data.
    Needs xtb installed.
    """
    functional_test_directory = computed_thermo_directory
    assert os.path.isfile(os.path.join(functional_test_directory, 't3.log'))
    assert os.path.isfile(os.path.join(functional_test_directory, 'species.yml'))
    assert os.path.isfile(os.path.join(functional_test_directory, 'reactions.yml'))
    assert os.path.isdir(os.path.join(functional_test_directory, 'iteration_1'))
    assert os.path.isfile(os.path.join(functional_test_directory, 'iteration_1', 'RMG', 'chemkin', 'species_dictionary.txt'))
    assert os.path.isdir(os.path.join(functional_test_directory, 'iteration_2'))
    assert os.path.isfile(os.path.join(functional_test_directory, 'iteration_2', 'RMG', 'input.py'))
    assert os.path.isfile(os.path.join(functional_test_directory, 'iteration_2', 'RMG', 'RMG.log'))

    with open(os.path.join(functional_test_directory, 't3.log'), 'r') as f:
        log_text = f.read()

    # Check expected log entries (plain substring matches)
    for expected in ['T3 iteration 1:',
                     'Running RMG (tolerance = 0.1, iteration 1)...',
                     'Running RMG (tolerance = 0.1, iteration 2)...',
                     'Running a simulation with SA using CanteraConstantTP',
                     'Additional calculations required: True',
                     'T3 iteration 2 (just generating a model using RMG):',
                     'Species Summary:',
                     ]:
        assert expected in log_text, f"Expected '{expected}' not found in t3.log"

    # 1-propyl enters the first five species of the thermo SA only at a pressure far below the declared 1 bar.
    assert not re.search(r'\d+: \S+ "\[CH2\]CC" \(status: ', log_text), \
        "Unexpected 1-propyl species line in t3.log"


@pytest.mark.parametrize('expected_branch', ['left out', 'marked', 'refined'])
def test_computed_thermo_status_agrees_with_arc(computed_thermo_directory, expected_branch):
    """
    What ARC does with a species depends on its version: it leaves the species out of its thermo library, writes an
    entry and marks it, or writes an entry without a mark. The status that T3 gives must agree with ARC's own files.
    The branch that ARC took is the one that is not skipped.
    """
    with open(os.path.join(computed_thermo_directory, 't3.log'), 'r') as f:
        log_text = f.read()

    # Check species status line (key number depends on global counter, so use regex).
    match = re.search(r'\d+: (s\d+_C3H7) "C\[CH\]C" \(status: (\w+)\)', log_text)
    assert match is not None, "Expected a 2-propyl species line in t3.log"
    label, status = match.groups()

    arc_output_directory = os.path.join(computed_thermo_directory, 'iteration_1', 'ARC', 'output')
    library_path = os.path.join(arc_output_directory, 'RMG libraries', 'thermo', 'functional_2_thermo.py')
    entry_labels = list()
    if os.path.isfile(library_path):
        with open(library_path, 'r') as f:
            entry_labels = [entry.label for entry in parse_rmg_library(f.read()).entries]
    output_path = os.path.join(arc_output_directory, 'output.yml')
    records = read_yaml_file(path=output_path)['species'] if os.path.isfile(output_path) else list()
    record = next((record for record in records if record['label'] == label), dict())
    is_marked = record.get('aec_method_mismatch') is not None \
        or record.get('conformer_verified') is False \
        or bool(record.get('conformer_change_pending'))
    if label not in entry_labels:
        branch, expected_status = 'left out', 'Skipped'
        expected_warning = rf'The thermo of species {label} is not refined: ARC left it out .+ \((.+)\)\.'
    elif is_marked:
        branch, expected_status = 'marked', 'Skipped'
        expected_warning = rf'The thermo of species {label} is not counted as refined: ARC marked it .+ \((.+)\)\.'
    else:
        branch, expected_status, expected_warning = 'refined', 'Converged', None
    if branch != expected_branch:
        pytest.skip(f'ARC took another branch: {branch}')
    warnings = [line for line in log_text.splitlines() if f'The thermo of species {label} is not' in line]
    print(f'ARC and the thermo of {label}: {branch}; T3 status: {status}; warnings: {warnings}')
    assert status == expected_status
    if expected_warning is None:
        assert not warnings
    else:
        assert len(warnings) == 1
        warning_match = re.search(expected_warning, warnings[0])
        assert warning_match is not None
        assert not is_marked or warning_match.group(1) != 'cause unknown'


def test_rmg_files_backup_before_restart():
    """
    Test for backup key files and folder from an RMG run before restarting it
    1.pdep folder
    2.chem_annotated
    3.chem_edge_annotated
    4.RMG log files
    """
    backup_test_directory = os.path.join(TEST_DATA_BASE_PATH, 'backup_rmg_files_before_restart', 'iteration_1', 'RMG')

    # 1. Clean existing backups to ensure test isolation
    if os.path.isdir(backup_test_directory):
        for item in os.listdir(backup_test_directory):
            if item.startswith('restart_backup'):
                shutil.rmtree(os.path.join(backup_test_directory, item))

    try:
        # 2. Run backup
        backup_rmg_files(backup_test_directory)

        # 3. Verify
        backup_directories = [d for d in os.listdir(backup_test_directory) if d.startswith('restart_backup')]
        assert len(backup_directories) == 1, "There should be one backup directory per restart"

        backup_directory = os.path.join(backup_test_directory, backup_directories[0])
        assert os.path.exists(backup_directory)
        assert os.path.exists(os.path.join(backup_directory, 'chemkin'))
        assert os.path.exists(os.path.join(backup_directory, 'RMG.log'))
        assert os.path.exists(os.path.join(backup_directory, 'chemkin', 'chem_annotated.inp'))
        assert os.path.exists(os.path.join(backup_directory, 'pdep'))
    finally:
        # Always clean any restart_backup* dirs the test created, even on failure.
        if os.path.isdir(backup_test_directory):
            for item in os.listdir(backup_test_directory):
                if item.startswith('restart_backup'):
                    shutil.rmtree(os.path.join(backup_test_directory, item), ignore_errors=True)


def delete_selective_content_from_test_dirs(test_dir: str):
    """remove directories created by the test_minimal_example functional test"""
    for (_, dirs, files) in os.walk(test_dir):
        for file_ in files:
            if file_ != 'input.yml' and os.path.isfile(os.path.join(test_dir, file_)):
                os.remove(os.path.join(test_dir, file_))
        for dir_ in dirs:
            if os.path.isdir(os.path.join(test_dir, dir_)):
                shutil.rmtree(os.path.join(test_dir, dir_), ignore_errors=True)
        break


def teardown_module():
    """teardown any state that was previously setup with a setup_module method."""
    test_dirs_to_selectively_delete = [os.path.join(TEST_DATA_BASE_PATH, 'functional_2_thermo'),
                                       ]
    for test_dir in test_dirs_to_selectively_delete:
        delete_selective_content_from_test_dirs(test_dir)
    test_dirs = [os.path.join(TEST_DATA_BASE_PATH, 'T3_functional_test_1'),
                 ]
    for test_dir in test_dirs:
        shutil.rmtree(test_dir, ignore_errors=True)
