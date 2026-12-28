"""
Fixtures of the simulate adapter tests
"""

import os
import shutil

import pytest

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH

SHARED_TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test')
SHARED_NH3_MODEL_PATH = os.path.join(TEST_DATA_BASE_PATH, 'models', 'NH3.yaml')


@pytest.fixture
def own_folders(request, tmp_path, monkeypatch):
    """
    Give a test its own copy of the shared project folder and of the NH3 model, below its ``tmp_path``. A constant of the test
    module that names one of them, or another project folder in the simulate test data, gets the path of the test's own one.
    An adapter writes and removes a backup next to the model it is given, and T3 writes its log into the project directory, so
    tests that share a folder can disturb each other, also from another process.
    """
    own_paths = {SHARED_TEST_DIR: shutil.copytree(SHARED_TEST_DIR, tmp_path / os.path.basename(SHARED_TEST_DIR),
                                                  ignore=shutil.ignore_patterns('t3.log', 'log_archive', '*.bak')),
                 SHARED_NH3_MODEL_PATH: shutil.copy(SHARED_NH3_MODEL_PATH, tmp_path)}
    for name, value in list(vars(request.module).items()):
        if isinstance(value, str) and (value in own_paths or os.path.dirname(value) == SIMULATE_TEST_DATA_BASE_PATH):
            monkeypatch.setattr(request.module, name, str(own_paths.get(value, tmp_path / os.path.basename(value))))
