#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_own_folders module

The Cantera adapter tests leave the shared test data alone, so that two processes can run them at the same time.
"""

import os
import shutil
import subprocess
import sys

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, t3_path

TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test')
MODEL = os.path.join('iteration_0', 'RMG', 'cantera_from_ck', 'chem_annotated.yaml')
# One test of each file that makes an adapter in the shared folder by its module's TEST_DIR, and is quick.
QUICK_TESTS = ['test_cantera_base.py::test_sa_tolerance_assignment',
               'test_cantera_constant_hp.py::test_find_equilibrium',
               'test_cantera_constant_tp.py::test_find_equilibrium',
               'test_cantera_constant_uv.py::test_find_equilibrium',
               'test_cantera_jsr.py::test_find_equilibrium',
               'test_cantera_pfr_t_profile.py::test_find_equilibrium_runs',
               'test_cantera_pfr.py::test_find_equilibrium']


def _list_shared_data():
    """
    Every folder and file of the shared project folder, with its size and the time of its last change. A file that comes and
    goes changes the time of its folder.
    """
    paths = [os.path.join(folder, name) for folder, folders, files in os.walk(TEST_DIR) for name in ('', *folders, *files)]
    return {path: (os.stat(path).st_size, os.stat(path).st_mtime_ns) for path in paths}


def test_adapter_tests_do_not_write_into_the_shared_folder():
    """The listing of the shared data is the same before and after a test of each file, its clean-up included."""
    here = os.path.dirname(os.path.abspath(__file__))
    before = _list_shared_data()
    result = subprocess.run([sys.executable, '-m', 'pytest', '-q', '-p', 'no:cacheprovider',
                             *(os.path.join(here, test) for test in QUICK_TESTS)],
                            cwd=t3_path, capture_output=True, text=True)
    assert f'{len(QUICK_TESTS)} passed' in result.stdout, result.stdout + result.stderr
    assert _list_shared_data() == before


def test_copy_goes_on_when_a_backup_vanishes(request, monkeypatch, tmp_path_factory):
    """
    An adapter in another process removes its backup of the model while the folder is copied: the copy leaves backups out.
    """
    shared = shutil.copytree(TEST_DIR, tmp_path_factory.mktemp('shared') / 'cantera_simulator_test')
    backup = shared / (MODEL + '.bak')
    shutil.copy(shared / MODEL, backup)
    copytree = shutil.copytree

    shared_test_dir = TEST_DIR

    def copy_while_the_backup_vanishes(source, target):
        """Copy a file as ``copytree`` does. The backup is gone as soon as its folder has been listed."""
        if os.path.dirname(source) == str(backup.parent):
            backup.unlink(missing_ok=True)
        return shutil.copy2(source, target)

    def copytree_with_the_stand_in(source, target, *args, **kwargs):
        """The first call has the shared folder. ``copytree`` calls itself, by this name, for the folders in it."""
        if source == shared_test_dir:
            source, kwargs['copy_function'] = shared, copy_while_the_backup_vanishes
        return copytree(source, target, *args, **kwargs)

    monkeypatch.setattr(shutil, 'copytree', copytree_with_the_stand_in)
    request.getfixturevalue('own_folders')
    assert not backup.exists()
    assert TEST_DIR != shared_test_dir  # This module's constant now names the test's own folder.
    assert sorted(os.listdir(os.path.dirname(os.path.join(TEST_DIR, MODEL)))) == ['chem_annotated.cti', 'chem_annotated.yaml']
