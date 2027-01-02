#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_rmg_incore_script module

The script runs in RMG's environment. Here stand-ins take the place of RMG's modules, so RMG is not needed.
"""

import runpy
import sys
from pathlib import Path
from types import ModuleType
from unittest import mock

import pytest

import t3.runners

ERRORS = ['ChemicallySignificantEigenvaluesError', 'ChemkinError', 'CollisionError', 'CoreError', 'InputError',
          'InvalidMicrocanonicalRateError', 'KineticsError', 'ModifiedStrongCollisionError', 'NetworkError',
          'PressureDependenceError', 'ReactionError', 'ReservoirStateError', 'StatmechError', 'StatmechFitError']


def _run_script(monkeypatch, *arguments):
    """Run the script with the arguments. Get the stand-ins of RMG's class and of the function that opens its log."""
    rmg, initialize_log = mock.Mock(), mock.Mock()
    contents = {'pydas': {}, 'pydas.daspk': {'DASPKError': type('DASPKError', (Exception,), {})},
                'rmgpy': {}, 'rmgpy.exceptions': {name: type(name, (Exception,), {}) for name in ERRORS},
                'rmgpy.rmg': {}, 'rmgpy.rmg.main': {'RMG': rmg, 'initialize_log': initialize_log}}
    for name, attributes in contents.items():
        module = ModuleType(name)
        vars(module).update(attributes)
        monkeypatch.setitem(sys.modules, name, module)
    script = str(Path(t3.runners.__file__).parent / 'rmg_incore_script.py')
    monkeypatch.setattr(sys, 'argv', [script, '/project/input.py', *arguments])
    runpy.run_path(script, run_name='__main__')
    return rmg, initialize_log


@pytest.mark.parametrize('arguments, level, limit', [
    ((), 20, {}),
    (('-v', '10'), 10, {}),
    (('-m', '3'), 20, {'max_iterations': 3}),
    (('-v', '10', '-m', '100'), 10, {'max_iterations': 100}),
])
def test_rmg_gets_the_level_and_the_limit_as_numbers(monkeypatch, arguments, level, limit):
    """RMG gets numbers for the level of its log and for the limit of iterations, and no limit if none is given."""
    rmg, initialize_log = _run_script(monkeypatch, *arguments)
    rmg.assert_called_once_with(input_file='/project/input.py', output_directory='/project')
    initialize_log.assert_called_once_with(verbose=level, log_file_name='/project/RMG.log')
    rmg.return_value.execute.assert_called_once_with(initialize=True, **limit)
