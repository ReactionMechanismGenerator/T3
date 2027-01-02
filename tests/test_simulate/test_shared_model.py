#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_shared_model module

T3 reads the state of a run from the model that it gave to the reactor, so the reactor must not work on a copy of it.
After version 3.2 Cantera makes such a copy unless it is told not to.
"""

import ast
import glob
import os
from unittest import mock

import cantera as ct
import numpy as np
import pytest

from t3.common import t3_path
from t3.simulate import cantera_pfr
from t3.utils.flux import get_profiles_from_simulation
from tests.test_simulate.test_experimental_idt import _adapter as _rcm_adapter, _parsed_rcm_point
from tests.test_simulate.test_sensitivity_accuracy import (CH4_MIX, CH4_MODEL, HEPTANE_MODEL, _make_adapter, _make_t3,
                                                           _mole_fractions)

COPYING = ('IdealGasReactor', 'IdealGasConstPressureReactor', 'Reservoir')
METHANE_IN_AIR = {'ch4': 1.0, 'o2': 2.0, 'n2': 7.52}  # By the names in the heptane model.


def _copying_by_default(original):
    """The class of Cantera, with a copy of the model unless ``clone`` says otherwise."""
    class Copying(original):
        def __new__(cls, *args, **kwargs):  # Cantera reads the argument here already.
            return super().__new__(cls, *args, **{'clone': True, **kwargs})

        def __init__(self, *args, **kwargs):
            super().__init__(*args, **{'clone': True, **kwargs})

    return Copying


@pytest.fixture
def next_cantera(monkeypatch):
    """A call switches on what Cantera does after version 3.2, and sees that it is on."""
    def switch_on():
        for name in COPYING:
            monkeypatch.setattr(ct, name, _copying_by_default(getattr(ct, name)))
        gas = ct.Solution('h2o2.yaml')
        gas.TP = 1000, 1e5
        reactor = ct.IdealGasReactor(gas)
        reactor.thermo.TP = 1500, 1e5
        assert gas.T == 1000
    return switch_on


@pytest.mark.parametrize('folder, at_least', [('t3', 26), ('tests', 6)])
def test_shared_model_is_asked_for_at_each_place(folder, at_least):
    """
    Each reactor and reservoir that T3 and its tests make is told not to copy the model. This also finds a place that is
    new. This file is left out, since it makes one by the default on purpose.
    """
    places, silent = 0, list()
    for path in glob.glob(os.path.join(t3_path, folder, '**', '*.py'), recursive=True):
        if os.path.samefile(path, __file__):
            continue
        with open(path) as f:
            calls = [node for node in ast.walk(ast.parse(f.read())) if isinstance(node, ast.Call)]
        for call in calls:
            name = call.func.attr if isinstance(call.func, ast.Attribute) else getattr(call.func, 'id', '')
            if name != 'Reservoir' and not (name.endswith('Reactor') and hasattr(ct, name)):
                continue
            places += 1
            clone = [keyword.value for keyword in call.keywords if keyword.arg == 'clone']
            if not (clone and isinstance(clone[0], ast.Constant) and clone[0].value is False):
                silent.append(f'{os.path.relpath(path, t3_path)}:{call.lineno}')
    assert silent == list()
    assert places >= at_least


def test_shared_model_the_state_does_not_move_if_one_reactor_copies_the_model(monkeypatch, next_cantera):
    """What is at stake: with a copy at one place, the flux data of a batch reactor are those of the inlet."""
    def state():
        (profile,) = get_profiles_from_simulation(model_path=HEPTANE_MODEL, reactor_type='BatchP', times=[1e-2],
                                                  composition=METHANE_IN_AIR, T=1500.0, P=10.0, energy=True).values()
        return profile['T'], profile['X']['ch4']

    next_cantera()
    temperature, methane = state()
    assert temperature > 2500
    assert methane < 1e-3
    shared = ct.IdealGasConstPressureReactor
    monkeypatch.setattr(ct, 'IdealGasConstPressureReactor',
                        lambda *args, **kwargs: shared(*args, **{**kwargs, 'clone': True}))
    temperature, methane = state()
    assert temperature == pytest.approx(1500.0, rel=1e-9)
    assert methane == pytest.approx(1.0 / 10.52, rel=1e-9)


@pytest.mark.parametrize('method', ['CanteraConstantTP', 'CanteraConstantUV', 'CanteraConstantHP', 'CanteraJSR',
                                    'CanteraPFR', 'CanteraPFRTProfile'])
def test_shared_model_each_adapter_gives_the_same_with_the_next_cantera(tmp_path, next_cantera, method):
    """
    The mole fractions at the end of the run are equal to the last digit. So is the half-life of a batch reactor, and
    the bare reactor of the other ones holds T3's own model.
    """
    batch = method.startswith('CanteraConstant')
    found = list()
    for name in ('now', 'next'):
        if name == 'next':
            next_cantera()
        t3 = _make_t3(tmp_path / name, CH4_MODEL, CH4_MIX, T=1300, P=10, time=1e-3)
        adapter = _make_adapter(t3, method=method)
        adapter.simulate()
        fractions = _mole_fractions(adapter)
        more = adapter.get_t50('methane(1)') if batch else adapter.create_reactor().thermo is adapter.model
        found.append((fractions, more))
    (now, now_more), (then, then_more) = found
    np.testing.assert_array_equal(then, now)
    assert now_more
    assert then_more == now_more


def test_shared_model_a_chain_of_cells_gives_the_same_with_the_next_cantera(tmp_path, next_cantera):
    """The other method of the plug flow reactor, with 3 cells."""
    found = list()
    for name in ('now', 'next'):
        if name == 'next':
            next_cantera()
        t3 = _make_t3(tmp_path / name, CH4_MODEL, CH4_MIX, T=1300, P=10, time=1e-3)
        adapter = _make_adapter(t3, method='CanteraPFR')
        with mock.patch.object(cantera_pfr, 'METHOD', 'chain'), mock.patch.object(cantera_pfr, 'N_CELLS', 3):
            adapter.simulate()
        found.append(_mole_fractions(adapter))
    np.testing.assert_array_equal(found[1], found[0])


@pytest.mark.parametrize('method', ['CanteraIDT', 'CanteraRCM'])
def test_shared_model_an_ignition_is_the_same_with_the_next_cantera(tmp_path, next_cantera, method):
    """The ignition delay of both adapters is equal to the last digit."""
    found = list()
    for name in ('now', 'next'):
        if name == 'next':
            next_cantera()
        t3 = _make_t3(tmp_path / name, CH4_MODEL, CH4_MIX, T=1300, P=10, max_idt=1e-2)
        adapter = _make_adapter(t3, method=method)
        adapter.simulate()
        found.append(adapter.reactor_idt_dict[0][0][10][1300])
    assert found[0] is not None
    assert found[1] == found[0]


@pytest.mark.parametrize('apparatus', ['shock tube', 'rapid compression machine'])
def test_shared_model_a_measured_point_is_the_same_with_the_next_cantera(tmp_path, next_cantera, apparatus):
    """The trace of a point that is compared with an experiment, which has a reactor of its own for each apparatus."""
    adapter = _make_adapter(_make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=1300, P=10), method='CanteraIDT')
    point = {'t': 1300.0, 'p': 10.0, 'x': CH4_MIX, 'infile': CH4_MODEL, 'apparatus': apparatus, 'max_idt': 1e-2}
    now = adapter._integrate_point(**point)
    next_cantera()
    then = adapter._integrate_point(**point)
    np.testing.assert_array_equal(then.T, now.T)
    np.testing.assert_array_equal(then.X, now.X)


def test_shared_model_a_volume_history_is_the_same_with_the_next_cantera(next_cantera):
    """The trace of a point with a measured volume, whose reactor has a wall to a reservoir."""
    adapter, point = _rcm_adapter(), _parsed_rcm_point()
    composition, _ = adapter._map_experimental_composition(point.composition)
    now = adapter._simulate_rcm_volume_history(point, composition)
    next_cantera()
    then = adapter._simulate_rcm_volume_history(point, composition)
    np.testing.assert_array_equal(then.T, now.T)
    np.testing.assert_array_equal(then.X, now.X)


@pytest.mark.parametrize('model, mix', [(CH4_MODEL, CH4_MIX), (HEPTANE_MODEL, METHANE_IN_AIR)],
                         ids=['of_RMG', 'not_of_RMG'])
@pytest.mark.parametrize('reactor', ['BatchP', 'JSR', 'PFR'])
def test_shared_model_flux_data_are_the_same_with_the_next_cantera(next_cantera, reactor, model, mix):
    """
    The rates of the reactions and the mole fractions are equal to the last digit, and the fuel has reacted. The copy
    works for the model that is not of RMG, so without ``clone=False`` its flux data in the batch and the stirred
    reactor would be those of the inlet, with no error.
    """
    fuel = next(iter(mix))
    arguments = {'model_path': model, 'reactor_type': reactor, 'times': [1e-4], 'composition': mix, 'T': 1500.0,
                 'P': 10.0, 'V': 1.0, 'n_cells': 3, 'energy': reactor == 'BatchP'}
    now = get_profiles_from_simulation(**arguments)
    next_cantera()
    then = get_profiles_from_simulation(**arguments)
    assert then == now
    (profile,) = then.values()
    assert profile['X'][fuel] < 0.999 * mix[fuel] / sum(mix.values())
