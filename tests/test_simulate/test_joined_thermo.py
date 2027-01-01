#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_joined_thermo module

The two halves of a species' thermo meet at their switch temperature after T3 has loaded the model, and T3 says what it did.
The numbers 1e-10 (the halves meet already) and 1e-2 (a fault in the data, not joined) are written out here on purpose.
"""

import copy
import math
import os

import cantera as ct
import numpy as np
import pytest
import yaml

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH
from t3.schema import ExperimentalIDTFile, T3Options
from t3.simulate.cantera_idt import CanteraIDT, compute_source_defined_idt, perturb_enthalpy, worker
from t3.simulate.factory import simulate_factory
from t3.utils.cantera_network import load_model
from t3.utils.flux import get_profiles_from_simulation

NH3_MODEL = os.path.join(TEST_DATA_BASE_PATH, 'models', 'NH3.yaml')
CH4_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_4', 'RMG', 'cantera_from_ck',
                         'chem_annotated.yaml')
SWITCH = 1000.0
LOW = [3.5, 1.0e-3, -2.0e-7, 1.0e-11, 0.0, -1.0e3, 4.0]


class _Log:
    """A logger that keeps what it is given."""

    def __init__(self):
        self.infos, self.warnings = list(), list()

    def info(self, message):
        self.infos.append(message)

    def warning(self, message):
        self.warnings.append(message)

    def about_thermo(self):
        """The info lines and the warnings on the joining."""
        return [[line for line in lines if 'NASA7' in line] for lines in (self.infos, self.warnings)]


# ---------------------------------------------------------------------------
# What the thermo is
# ---------------------------------------------------------------------------

def _properties(species, T):
    """cp/R, h/RT and s/R of a species at a temperature, by Cantera."""
    thermo = species.thermo
    return np.array([thermo.cp(T), thermo.h(T) / T, thermo.s(T)]) / ct.gas_constant


def _jumps(species):
    """By how much cp/R, h/RT and s/R change from the switch temperature to the next floating-point number above it."""
    T = species.thermo.coeffs[0]
    return _properties(species, np.nextafter(T, np.inf)) - _properties(species, T)


def _high(cp=0.0, h=0.0, s=0.0):
    """The coefficients of a high range that misses ``LOW`` at the switch temperature by the given cp/R, h/RT and s/R."""
    high = list(LOW)
    high[0] += cp
    high[5] += (h - cp) * SWITCH
    high[6] += s - cp * math.log(SWITCH)
    return high


def _nasa7(high):
    return {'model': 'NASA7', 'temperature-ranges': [200.0, SWITCH, 3000.0], 'data': [LOW, high]}


def _write_model(folder, thermo):
    """Write a model of isomers of N2, one for each entry of ``thermo``, into an iteration folder. Returns its path."""
    path = folder / 'RMG' / 'chem_annotated.yaml'
    os.makedirs(path.parent, exist_ok=True)
    path.write_text(yaml.safe_dump({
        'phases': [{'name': 'gas', 'thermo': 'ideal-gas', 'elements': ['N'], 'species': list(thermo), 'kinetics': 'gas',
                    'state': {'T': 300.0, 'P': 1.0e5}}],
        'species': [{'name': name, 'composition': {'N': 2}, 'thermo': entry} for name, entry in thermo.items()],
        'reactions': []}, sort_keys=False))
    return str(path)


def _make_adapter(model, iteration_folder, method='CanteraIDT', logger=None):
    """An adapter as T3 makes it, on a model file of an iteration."""
    return simulate_factory(
        simulate_method=method, t3={'sensitivity': dict(), 'options': T3Options().model_dump()},
        logger=logger or _Log(), atol=1e-16, rtol=1e-8,
        rmg={'species': list(), 'reactors': [{'T': 1000.0, 'P': 1.0, 'termination_time': [1.0, 's']}]},
        paths={'cantera annotated': model, 'iteration': str(iteration_folder), 'figs': str(iteration_folder / 'Figures')})


def _read_record(iteration_folder):
    with open(iteration_folder / 'thermo_jumps.yaml') as f:
        return yaml.safe_load(f)


def test_halves_meet_and_the_low_half_stays():
    """
    In the NH3 model the halves of 34 of the 35 species miss each other. After the load they meet. The low half has not moved
    by one bit, nor has anything that is not the first, the sixth or the seventh coefficient of the high half. So cp, h and s
    are the old ones up to the switch temperature, which is below 900 K for 19 of the species.
    """
    plain, model = ct.Solution(NH3_MODEL), load_model(NH3_MODEL)
    assert sum(np.abs(_jumps(species)).max() > 1e-9 for species in plain.species()) >= 30
    for old, new in zip(plain.species(), model.species()):
        assert np.abs(_jumps(new)).max() < 1e-9, new.name
        assert np.array_equal(old.thermo.coeffs[8:], new.thermo.coeffs[8:])
        assert np.array_equal(old.thermo.coeffs[[0, 2, 3, 4, 5]], new.thermo.coeffs[[0, 2, 3, 4, 5]])
        assert (old.name, old.composition, old.charge, old.size) == (new.name, new.composition, new.charge, new.size)
        assert (old.thermo.min_temp, old.thermo.max_temp, old.thermo.reference_pressure) == \
            (new.thermo.min_temp, new.thermo.max_temp, new.thermo.reference_pressure)
        assert (old.transport is None) == (new.transport is None)
        if old.transport is not None:
            assert old.transport.input_data == new.transport.input_data
        switch = old.thermo.coeffs[0]
        for T in (300.0, 900.0, switch):
            if T <= switch:
                assert np.array_equal(_properties(old, T), _properties(new, T))
    assert sum(species.thermo.coeffs[0] >= 900.0 for species in plain.species()) == 16  # They are compared at 900 K too.


def test_species_over_the_limit_is_not_touched_and_is_named(tmp_path):
    """One species over the limit in h alone, one in cp alone, one in s alone: T3 keeps their data and lists them."""
    model = _write_model(tmp_path, {'small': _nasa7(_high(cp=3e-3, h=-4e-3, s=5e-3)), 'h_over': _nasa7(_high(h=0.02)),
                                    'cp_over': _nasa7(_high(cp=-0.03)), 's_over': _nasa7(_high(s=0.04))})
    log = _Log()
    adapter = _make_adapter(model, tmp_path, logger=log)

    plain = ct.Solution(model)
    for name in ('h_over', 'cp_over', 's_over'):
        assert np.array_equal(adapter.model.species(name).thermo.coeffs, plain.species(name).thermo.coeffs)
    assert np.abs(_jumps(plain.species('small'))).max() == pytest.approx(5e-3)
    assert np.abs(_jumps(adapter.model.species('small'))).max() < 1e-9

    infos, warnings = log.about_thermo()
    assert len(infos) == len(warnings) == 1
    assert 'joined for 1,' in infos[0] and 'left alone for 0,' in infos[0] and 'over the limit for 3' in infos[0]
    record = _read_record(tmp_path)
    assert (record['joined'], record['left_alone']) == (1, 0)
    assert [entry['species'] for entry in record['over_limit']] == ['h_over', 'cp_over', 's_over']
    for entry, expected in zip(record['over_limit'], ([0, 0.02, 0], [-0.03, 0, 0], [0, 0, 0.04])):
        assert entry['switch_temperature'] == SWITCH
        jumps = [entry['cp_R'], entry['h_RT'], entry['s_R']]
        np.testing.assert_allclose(jumps, expected, atol=1e-12)
        text = f'{entry["species"]} at 1000 K: cp/R {jumps[0]:.2g}, h/RT {jumps[1]:.2g}, s/R {jumps[2]:.2g}'
        assert text in warnings[0]
    assert 'small' not in warnings[0]
    assert sorted(os.listdir(tmp_path)) == ['RMG', 'thermo_jumps.yaml']  # No temporary file is left.


@pytest.mark.parametrize('jumps, joined, over', [((9.9e-3, 0, 0), 1, 0), ((0, 9.9e-3, 0), 1, 0), ((0, 0, 9.9e-3), 1, 0),
                                                 ((1.01e-2, 0, 0), 0, 1), ((0, -1.01e-2, 0), 0, 1), ((0, 0, 1.01e-2), 0, 1),
                                                 ((2e-10, 0, 0), 1, 0), ((0, 2e-10, 0), 1, 0), ((0, 0, -2e-10), 1, 0),
                                                 ((5e-11, 0, 0), 0, 0), ((0, 5e-11, 0), 0, 0), ((0, 0, -5e-11), 0, 0)])
def test_each_jump_counts_by_itself(tmp_path, jumps, joined, over):
    """Each of the three jumps alone decides, on both sides of the upper limit and of the lower one."""
    model = _write_model(tmp_path, {'A': _nasa7(_high(*jumps))})
    _make_adapter(model, tmp_path)
    record = _read_record(tmp_path)
    assert (record['joined'], record['left_alone'], len(record['over_limit'])) == (joined, 1 - joined - over, over)


def test_thermo_that_has_nothing_to_join_is_left_alone(tmp_path):
    """Halves that meet, one range, more than two ranges and other forms of thermo: not touched, and counted."""
    nasa9 = [[0.0, 0.0, 3.5, 0.0, 0.0, 0.0, 0.0, -1000.0, s] for s in (4.0, 5.0, 6.0)]  # Two jumps of s/R, of 1.
    shomate = [[26.0, 8.0, -3.0, 0.4, 0.1, -8.0, 220.0], [27.0, 8.0, -3.0, 0.4, 0.1, -8.0, 220.0]]  # A jump of cp.
    model = _write_model(tmp_path, {
        'equal': _nasa7(LOW), 'tiny': _nasa7(_high(s=5e-11)), 'joined': _nasa7(_high(s=1e-5)),
        'one_range': {'model': 'NASA7', 'temperature-ranges': [200.0, 3000.0], 'data': [LOW]},
        'three_ranges': {'model': 'NASA9', 'temperature-ranges': [200.0, 1000.0, 2000.0, 3000.0], 'data': nasa9},
        'two_of_nasa9': {'model': 'NASA9', 'temperature-ranges': [200.0, 1000.0, 3000.0], 'data': nasa9[:2]},
        'shomate': {'model': 'Shomate', 'temperature-ranges': [200.0, 1000.0, 3000.0], 'data': shomate},
        'constant_cp': {'model': 'constant-cp', 'h0': 0.0, 's0': 0.0, 'cp0': 3.0e4}})
    log = _Log()
    adapter = _make_adapter(model, tmp_path, logger=log)

    plain = ct.Solution(model)
    for old, new in zip(plain.species(), adapter.model.species()):
        assert type(old.thermo) is type(new.thermo)
        assert np.array_equal(old.thermo.coeffs, new.thermo.coeffs) == (old.name != 'joined')
    (info,), warnings = log.about_thermo()
    assert 'joined for 1,' in info and 'left alone for 7,' in info and 'over the limit for 0' in info
    assert warnings == []
    record = _read_record(tmp_path)
    assert (record['joined'], record['left_alone'], record['over_limit']) == (1, 7, [])


# ---------------------------------------------------------------------------
# What follows from it
# ---------------------------------------------------------------------------

def _write_joined_file(model, source, target):
    """Write the model file ``source`` anew with the thermo that ``model`` has in memory."""
    with open(source) as f:
        content = yaml.safe_load(f)
    for species in content['species']:
        coefficients = model.species(species['name']).thermo.coeffs.tolist()
        if len(species['thermo']['data']) == 2:
            species['thermo']['data'] = [coefficients[8:], coefficients[1:8]]
    with open(target, 'w') as f:
        yaml.safe_dump(content, f)


def _solver_trace(gas, T, P, X, end):
    """Every step of a constant-volume reactor: the time, T and the mole fractions."""
    gas.TPX = T, P, X
    network = ct.ReactorNet([ct.IdealGasReactor(gas, clone=False)])
    network.rtol, network.atol = 1e-10, 1e-20
    rows = list()
    while network.time < end:
        time = network.step()
        rows.append([time, gas.T, *gas.X])
    return np.array(rows)


def test_rates_and_trace_are_those_of_a_joined_file(tmp_path):
    """
    The reverse rates follow the new thermo: a model joined in memory and one that has the joined coefficients in its file give
    the same net rates and the same trace through an ignition, bitwise, and the plain model gives others above the switch.
    """
    plain, model = ct.Solution(NH3_MODEL), load_model(NH3_MODEL)
    mix = {next(name for name in plain.species_names if name.split('(')[0] == label): x
           for label, x in (('NH3', 0.5), ('O2', 0.25), ('N2', 0.25))}
    _write_joined_file(model, NH3_MODEL, tmp_path / 'joined.yaml')
    from_file = ct.Solution(str(tmp_path / 'joined.yaml'))
    X = np.linspace(1.0, 2.0, plain.n_species)
    rates = dict()
    for T in (900.0, 1200.0):
        for gas in (plain, model, from_file):
            gas.TPX = T, 1e5, X
        rates[T] = [gas.net_production_rates for gas in (plain, model, from_file)]
        assert np.array_equal(rates[T][1], rates[T][2]) and np.abs(rates[T][1]).max() > 0
    assert not np.array_equal(rates[1200.0][0], rates[1200.0][1])

    in_memory, of_file = (_solver_trace(gas, 1100.0, 1e6, mix, 0.05) for gas in (model, from_file))
    assert in_memory[-1, 1] > 2000
    assert np.array_equal(in_memory, of_file)


def _time_of_rise(gas, T, P, X, rise):
    """The time at which a constant-volume reactor is ``rise`` K over its start, interpolated between two solver samples."""
    gas.TPX = T, P, X
    network = ct.ReactorNet([ct.IdealGasReactor(gas, clone=False)])
    network.rtol, network.atol = 1e-10, 1e-20
    samples = [(0.0, T)]
    while samples[-1][1] < T + rise:
        assert samples[-1][0] < 10
        samples.append((network.step(), gas.T))
    times, temperatures = zip(*samples[-2:])
    return float(np.interp(T + rise, temperatures, times))


@pytest.mark.parametrize('T, P', [(1200.0, 1e6), (1600.0, 1e5)])
def test_ignition_is_that_of_the_model_as_it_is(T, P):
    """
    The joining moves the ignition of stoichiometric methane in air by less than 1e-4 of its time, though the thermo has changed.
    The level is a rise by 750 K, not the steepest rise, which is one of the solver's samples and moves by more than that.
    """
    plain, model = ct.Solution(CH4_MODEL), load_model(CH4_MODEL)
    assert any(old.thermo.cp(old.thermo.coeffs[0] + 200) != new.thermo.cp(old.thermo.coeffs[0] + 200)
               for old, new in zip(plain.species(), model.species()))
    of_plain, of_joined = (_time_of_rise(gas, T, P, {'methane(1)': 1.0, 'O2(2)': 2.0, 'N2': 7.52}, 750.0) for gas in (plain, model))
    assert of_joined == pytest.approx(of_plain, rel=1e-4)
    assert of_joined != of_plain


def test_perturbed_model_is_joined_like_the_nominal_one():
    """The enthalpy shift of the brute-force sensitivity is in both halves, so it changes no jump: only h differs after the load."""
    nominal = load_model(NH3_MODEL)
    index = next(i for i, name in enumerate(nominal.species_names) if name.startswith('OH'))
    assert np.abs(_jumps(ct.Solution(NH3_MODEL).species(index))).max() > 1e-10
    perturbed = load_model(NH3_MODEL)
    changed = perturb_enthalpy(perturbed, index, delta_h=0.1)
    assert changed is True
    for i, (old, new) in enumerate(zip(nominal.species(), perturbed.species())):
        assert np.abs(_jumps(new)).max() < 1e-9
        moved = new.thermo.coeffs - old.thermo.coeffs
        expected = np.zeros(15)
        if i == index:
            expected[[6, 13]] = 100 / 8.31446
        np.testing.assert_allclose(moved, expected, atol=2e-9, rtol=1e-5)


# ---------------------------------------------------------------------------
# What the user sees
# ---------------------------------------------------------------------------

def _ch4_adapter(model, iteration_folder, logger, temperatures=(1500.0, 1600.0)):
    """An ignition adapter on the reduced CH4 model of the test data, or a copy of it."""
    rmg = {'species': [{'label': 'methane(1)', 'concentration': 0.095}, {'label': 'O2(2)', 'concentration': 0.19},
                       {'label': 'N2', 'concentration': 0.715}],
           'reactors': [{'T': list(temperatures), 'P': 10.0, 'idt_mode': 'row'}]}
    paths = {'cantera annotated': model, 'iteration': str(iteration_folder), 'figs': str(iteration_folder / 'Figures'),
             'SA': str(iteration_folder / 'SA')}
    return CanteraIDT(t3={'sensitivity': dict()}, rmg=rmg, paths=paths, logger=logger)


def _faulty_ch4_model(iteration_folder):
    """The reduced CH4 model with one species whose high half is wrong by 0.05 in h/RT. Returns its path and that species."""
    with open(CH4_MODEL) as f:
        content = yaml.safe_load(f)
    species = next(s for s in content['species'] if s['name'].startswith('H2O2'))
    species['thermo']['data'][1][5] += 0.05 * species['thermo']['temperature-ranges'][1]
    path = iteration_folder / 'RMG' / 'chem_annotated.yaml'
    os.makedirs(path.parent)
    path.write_text(yaml.safe_dump(content, sort_keys=False))
    return str(path), species['name']


def test_report_comes_once_for_a_model_and_an_iteration(tmp_path):
    """
    Two points, a second adapter on the same model, and two tasks of the brute-force sensitivity: one info line and one warning
    in all, both from the first load. The model of the next iteration gets a report of its own.
    """
    model, name = _faulty_ch4_model(tmp_path / 'iteration_1')
    log = _Log()
    adapter = _ch4_adapter(model, tmp_path / 'iteration_1', log)
    adapter.simulate()
    assert len(adapter.detections) == 2
    infos, warnings = log.about_thermo()
    assert len(infos) == len(warnings) == 1
    assert model in infos[0] and str(tmp_path / 'iteration_1' / 'thermo_jumps.yaml') in infos[0]
    assert name in warnings[0]
    record = _read_record(tmp_path / 'iteration_1')
    assert [entry['species'] for entry in record['over_limit']] == [name]

    _ch4_adapter(model, tmp_path / 'iteration_1', log)
    os.makedirs(adapter.paths['SA'])
    for task in (('thermo', 0), ('kinetics', 0)):
        result = worker(task, model, adapter.t3, adapter.paths, adapter.rmg, log)
        assert result.perturbed and result.idt
    assert log.about_thermo() == [infos, warnings]
    assert _read_record(tmp_path / 'iteration_1') == record

    model, name = _faulty_ch4_model(tmp_path / 'iteration_2')
    _ch4_adapter(model, tmp_path / 'iteration_2', log)
    assert [len(lines) for lines in log.about_thermo()] == [2, 2]
    assert model in log.about_thermo()[0][1]
    # The worker switched the report off for its own loads only.
    assert _read_record(tmp_path / 'iteration_2')['model'] == model


@pytest.mark.parametrize('method', ['CanteraIDT', 'CanteraRCM', 'CanteraConstantTP', 'CanteraConstantUV', 'CanteraJSR'])
def test_each_adapter_gives_the_report(tmp_path, method):
    """The report does not depend on the adapter that T3 loads the model for."""
    log = _Log()
    _make_adapter(_write_model(tmp_path, {'A': _nasa7(_high(h=0.02))}), tmp_path, method, log)
    assert [len(lines) for lines in log.about_thermo()] == [1, 1]
    assert _read_record(tmp_path)['over_limit'][0]['species'] == 'A'


def test_flux_diagrams_give_the_report(tmp_path):
    """An iteration that loads its model for the flux diagrams only gives the same report, once for all reactors."""
    model, name = _faulty_ch4_model(tmp_path)
    log = _Log()
    for time in (1e-5, 2e-5):
        get_profiles_from_simulation(model_path=model, reactor_type='BatchP', times=[time], T=1200, P=1, logger=log,
                                     composition={'methane(1)': 0.1, 'O2(2)': 0.2, 'N2': 0.7}, iteration_folder=str(tmp_path))
    infos, warnings = log.about_thermo()
    assert len(infos) == len(warnings) == 1 and name in warnings[0]
    assert _read_record(tmp_path)['model'] == model


def test_model_without_an_iteration_folder_gives_the_lines_alone(tmp_path):
    """An adapter used by itself, with no iteration folder, or one that is not there: the lines are given, no folder is made."""
    for folder, paths in (('a', dict()), ('b', {'iteration': str(tmp_path / 'not_there')})):
        model = _write_model(tmp_path / folder, {'A': _nasa7(_high(h=0.02))})
        log = _Log()
        CanteraIDT(t3={'sensitivity': dict()}, rmg={'species': list(), 'reactors': list()}, logger=log,
                   paths={'cantera annotated': model, **paths})
        assert [len(lines) for lines in log.about_thermo()] == [1, 1]
        assert 'thermo_jumps.yaml' not in log.about_thermo()[0][0]
    assert sorted(os.listdir(tmp_path)) == ['a', 'b']


# ---------------------------------------------------------------------------
# An experimental point
# ---------------------------------------------------------------------------

def test_point_with_a_volume_history_runs_on_the_joined_model():
    """A rapid compression machine with a volume history: its own load is joined too, and the criterion reads that trace."""
    point = {'temperature': {'value': 1400.0, 'units': 'K'}, 'pressure': {'value': 5.0, 'units': 'bar'},
             'initial_temperature': {'value': 1100.0, 'units': 'K'}, 'initial_pressure': {'value': 2.0, 'units': 'bar'},
             'composition': [{'smiles': 'C', 'mole_fraction': 0.095057}, {'smiles': '[O][O]', 'mole_fraction': 0.190114},
                             {'smiles': 'N#N', 'mole_fraction': 0.714829}],
             'apparatus': 'rapid compression machine', 'ignition_definition': {'target': 'temperature', 'type': 'd/dt max'},
             'idt': {'value': 10.0, 'units': 'ms'}, 'source': {'doi': '10.0000/example', 'record': 'one point'},
             'volume_history': {'time': {'values': [0.0, 1.0, 2.0, 20.0], 'units': 'ms'},
                                'volume': {'values': [100.0, 75.0, 50.0, 50.0], 'units': 'cm3'}}}
    rmg = {'species': [{'label': 'methane', 'smiles': 'C'}, {'label': 'O2', 'smiles': '[O][O]'},
                       {'label': 'N2', 'smiles': 'N#N'}]}
    adapter = CanteraIDT(t3={}, rmg=rmg, paths={'cantera annotated': CH4_MODEL, 'figs': None}, logger=_Log())
    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [copy.deepcopy(point)]}).points[0]
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    assert max(np.abs(_jumps(species)).max() for species in ct.Solution(CH4_MODEL).species()) > 1e-6
    assert max(np.abs(_jumps(species)).max() for species in history._phase.species()) < 1e-9

    after = history.t >= 0.002
    expected = compute_source_defined_idt(history.t[after] - 0.002, history.T[after], 'd/dt max')
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})['points'][0]
    assert result['refusal'] is None and result['idt_sim'] == expected > 0
