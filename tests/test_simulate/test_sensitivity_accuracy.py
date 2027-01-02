#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_sensitivity_accuracy module

Does T3 rank by right coefficients? The reference is reactor code of this file: Cantera alone, the state only, and each
rate multiplied and divided by 1.01.
"""

import os
import re
import shutil
from contextlib import contextmanager, nullcontext
from dataclasses import replace
from types import SimpleNamespace
from unittest import mock

import cantera as ct
import numpy as np
import pytest
from arc.common import read_yaml_file

from t3.common import EXAMPLES_BASE_PATH, SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH
from t3.main import T3
from t3.schema import RMGSpecies, T3Sensitivity
from t3.simulate import cantera_idt, cantera_pfr, cantera_pfr_t_profile
from t3.simulate.cantera_base import Refusal, find_steepest_heating
from t3.simulate.cantera_constant_tp import CanteraConstantTP
from t3.simulate.cantera_idt import find_idt_index
from t3.simulate.factory import simulate_factory
from t3.utils import cantera_network
from t3.utils.cantera_network import NoSteadyStateError, load_model, step_within
from t3.utils.flux import run_jsr
from tests.common import run_minimal
from tests.test_simulate.test_experimental_idt import _adapter as make_experiment_adapter, _point, _rcm_history_point

IN_ITERATION = os.path.join('RMG', 'cantera_from_ck', 'chem_annotated.yaml')
H2_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test', 'iteration_0', IN_ITERATION)
NH3_MODEL = os.path.join(TEST_DATA_BASE_PATH, 'models', 'NH3.yaml')
H2_MIX = {'H2': 0.67, 'O2': 0.33}
CH4_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_4', IN_ITERATION)
HEPTANE_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_1', IN_ITERATION)
NH3_MIX = {'NH3': 0.5, 'O2': 0.25, 'N2': 0.25}
CH4_MIX = {'methane(1)': 1.0, 'O2(2)': 2.0, 'N2': 7.52}  # By the full names in the model.
# NH2(6) + OH(27) <=> H2O(29) + NH(S)(71), counted from 1 as T3 does.
NH3_FALSE_LEADER = 460


# ---------------------------------------------------------------------------
# T3's side
# ---------------------------------------------------------------------------

def _make_t3(tmp_path, model, mix, observables=(), T=1000, P=1, time=5, **sensitivity):
    """A T3 object in a folder of its own, with its own copy of ``model`` and the given ``sensitivity`` keys."""
    os.makedirs(tmp_path, exist_ok=True)
    t3 = run_minimal(project_directory=str(tmp_path / 'project'), iteration=1, set_paths=True)
    t3.paths['cantera annotated'] = str(shutil.copy(model, tmp_path / 'model.yaml'))
    template = {'smiles': None, 'observable': False, 'SA_observable': False, 'role': None, 'xyz': None}
    t3.rmg['species'] = [{**template, 'label': label, 'concentration': x} for label, x in mix.items()]
    t3.rmg['species'] += [{**template, 'label': label, 'concentration': 0, 'SA_observable': True} for label in observables]
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P', 'T': T, 'P': P, 'termination_time': [time, 's']}]
    t3.t3['sensitivity'].update(sensitivity)
    return t3


def _make_adapter(t3, observables=(), method='CanteraConstantTP'):
    """The adapter that T3 makes from its own input blocks."""
    return simulate_factory(simulate_method=method, t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=t3.logger,
                            atol=t3.rmg['model']['atol'], rtol=t3.rmg['model']['rtol'], observable_list=list(observables),
                            sa_atol=t3.t3['sensitivity']['atol'], sa_rtol=t3.t3['sensitivity']['rtol'])


def _run_sa(tmp_path, model, mix, observables, method='CanteraConstantTP', **kwargs):
    """Run T3's SA of one case. Returns the T3 object, with ``sa_dict`` set, and the adapter."""
    t3 = _make_t3(tmp_path, model, mix, observables, **kwargs)
    adapter = _make_adapter(t3, observables, method)
    adapter.simulate()
    t3.sa_dict = adapter.get_sa_coefficients()
    return t3, adapter


def _chosen_reactions(t3, observable):
    """
    The reactions, counted from 1, that T3's own ``determine_reactions_based_on_sa()`` takes for an observable, in its order.
    """
    taken = list()
    with mock.patch('t3.main.get_reaction_by_index', side_effect=lambda index, _: index + 1), \
            mock.patch.object(t3, 'reaction_requires_refinement', return_value=True), \
            mock.patch.object(t3, 'add_reaction', side_effect=lambda reaction, reasons: taken.append((reaction, reasons))):
        t3.determine_reactions_based_on_sa()
    return [reaction for reaction, reason in taken if reason.endswith(f'for {observable}')]


def _mole_fractions(adapter, sample=-1, condition=0):
    """The mole fractions of all species at one sample of an adapter's results."""
    return np.array([species.data[sample] for species in adapter.all_data[condition][1][2:]])


# ---------------------------------------------------------------------------
# The reference
# ---------------------------------------------------------------------------

def _full_name(gas, label):
    """The name in the model of a species label without an index."""
    names = [name for name in gas.species_names if name == label or name.rsplit('(', 1)[0] == label]
    assert len(names) == 1
    return names[0]


def _set_inlet(gas, mix, T, P):
    """Set T, P [bar] and the mixture, given by labels without an index."""
    gas.TPX = T, P * 1e5, {_full_name(gas, label): x for label, x in mix.items()}


def _own_batch(gas, mix, T, P, times, rtol=1e-10, atol=1e-26):
    """The mole fractions of a batch reactor at constant T and P [bar] at the given times, one row per time."""
    _set_inlet(gas, mix, T, P)
    network = ct.ReactorNet([ct.IdealGasConstPressureReactor(gas, energy='off', clone=False)])
    network.rtol, network.atol, network.max_steps = rtol, atol, 10 ** 6
    rows = list()
    for time in times:
        network.advance(time)
        rows.append(gas.X)
    return np.array(rows)


def _own_jsr(gas, mix, T, P, residence_time, n_residence_times=100, rtol=1e-11, atol=1e-24):
    """
    A stirred reactor at constant T after a number of residence times. ``gas`` is its content afterwards.
    Returns the mole fractions at the end, and what each one ranged over in the last residence time, relative to its largest value.
    """
    _set_inlet(gas, mix, T, P)
    inlet, outlet = ct.Reservoir(gas, clone=False), ct.Reservoir(gas, clone=False)
    reactor = ct.IdealGasReactor(gas, energy='off', volume=1e-4, clone=False)
    feed = ct.MassFlowController(inlet, reactor, mdot=reactor.mass / residence_time)
    drain = ct.PressureController(reactor, outlet, primary=feed, K=0.01)
    network = ct.ReactorNet([reactor])
    network.rtol, network.atol, network.max_steps = rtol, atol, 10 ** 6
    network.advance((n_residence_times - 1) * residence_time)
    samples = list()
    for i in range(1, 101):
        network.advance((n_residence_times - 1 + i / 100) * residence_time)
        samples.append(gas.X)
    assert drain.mass_flow_rate > 0
    samples = np.array(samples)
    return samples[-1], (samples.max(axis=0) - samples.min(axis=0)) / np.maximum(samples.max(axis=0), 1e-30)


def _own_ignition(gas, mix, T, P, times=None, end=None):
    """
    An adiabatic batch reactor at constant P [bar]. Returns the mole fractions at the given times, one row per time, or, without
    times, the time of the steepest temperature rise of a run to ``end``.
    """
    _set_inlet(gas, mix, T, P)
    network = ct.ReactorNet([ct.IdealGasConstPressureReactor(gas, energy='on', clone=False)])
    network.rtol, network.atol, network.max_steps = 1e-11, 1e-26, 10 ** 6
    if times is not None:
        rows = list()
        for time in times:
            network.advance(time)
            rows.append(gas.X)
        return np.array(rows)
    times, temperatures = [0.0], [gas.T]
    while times[-1] < end:
        times.append(network.step())
        temperatures.append(gas.T)
    return times[int(np.argmax(np.diff(temperatures) / np.diff(times)))]


def _rate_differences(gas, simulate, reactions, factor=1.01):
    """d ln(x) / d ln(k) of the given reactions, counted from 0, as (reaction, ..., species)."""
    differences = list()
    for j in reactions:
        gas.set_multiplier(factor, j)
        up = simulate()
        gas.set_multiplier(1 / factor, j)
        down = simulate()
        gas.set_multiplier(1.0, j)
        with np.errstate(divide='ignore', invalid='ignore'):
            differences.append(np.log(up / down) / (2 * np.log(factor)))
    return np.array(differences)


# ---------------------------------------------------------------------------
# The default tolerance
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('T, end', [(1000, 5), (700, 1)])
def test_default_tolerance_ranks_nh3_by_right_coefficients(tmp_path, T, end):
    """
    With T3's default tolerances, the ten reactions that T3 takes for H are the ten with the largest finite differences. The colder
    the run, the tighter the tolerance has to be: at 1e-12, six of the ten are right at 700 K.
    """
    t3, _ = _run_sa(tmp_path, NH3_MODEL, NH3_MIX, ['H'], T=T, time=end)
    chosen = _chosen_reactions(t3, 'H(24)')
    assert len(chosen) == 10
    assert NH3_FALSE_LEADER not in chosen

    gas = ct.Solution(t3.paths['cantera annotated'])
    times = np.logspace(-8, np.log10(end), 40)
    differences = _rate_differences(gas, lambda: _own_batch(gas, NH3_MIX, T, 1, times), range(gas.n_reactions))
    largest = np.abs(differences[:, :, gas.species_index('H(24)')]).max(axis=1)
    assert largest[NH3_FALSE_LEADER - 1] < 1e-4
    tenth = np.sort(largest)[-10]
    for number in chosen:  # 0.98: a tie is not a fault.
        assert largest[number - 1] >= 0.98 * tenth, f'reaction {number} is not among the ten'


def test_default_tolerance_ranks_nh3_by_right_coefficients_through_the_ignition(tmp_path):
    """
    NH3 with the energy on, 1400 K, 1 bar, to 1.05 times its ignition time, with T3's default tolerances: the ten reactions that
    T3 takes for H are the ten with the largest finite differences. The largest coefficients, about 500, are in the front.
    """
    gas = ct.Solution(NH3_MODEL)
    ignition = _own_ignition(gas, NH3_MIX, 1400, 1, end=0.015)
    assert ignition == pytest.approx(0.0093183, rel=1e-3)
    t3, _ = _run_sa(tmp_path, NH3_MODEL, NH3_MIX, ['H'], method='CanteraConstantHP', T=1400, time=1.05 * ignition)
    chosen = _chosen_reactions(t3, 'H(24)')
    assert len(chosen) == 10

    times = np.concatenate([np.geomspace(1e-8, 0.99 * ignition, 30), np.linspace(0.995, 1.01, 150) * ignition, [1.05 * ignition]])
    differences = _rate_differences(gas, lambda: _own_ignition(gas, NH3_MIX, 1400, 1, times), range(gas.n_reactions),
                                    factor=1 + 1e-5)
    largest = np.abs(differences[:, :, gas.species_index('H(24)')]).max(axis=1)
    assert largest.max() > 100
    tenth = np.sort(largest)[-10]
    for number in chosen:  # 0.98: a tie is not a fault.
        assert largest[number - 1] >= 0.98 * tenth, f'reaction {number} is not among the ten'


DEFAULT_ATOL = {'CanteraConstantTP': 1e-14, 'CanteraPFR': 1e-14, 'CanteraPFRTProfile': 1e-14, 'CanteraJSR': 1e-12,
                'CanteraConstantHP': 1e-6, 'CanteraConstantUV': 1e-6, 'CanteraIDT': 1e-6, 'CanteraRCM': 1e-6}


@pytest.fixture
def networks():
    """All reactor networks that are made in a test, in their order. Those with sensitivities have ``n_sensitivity_params``."""
    made, real_network = list(), ct.ReactorNet
    with mock.patch.object(ct, 'ReactorNet', side_effect=lambda reactors: made.append(real_network(reactors)) or made[-1]):
        yield made


@pytest.mark.parametrize('given', [{}, {'atol': 3e-8}])
@pytest.mark.parametrize('method', DEFAULT_ATOL)
def test_tolerance_that_reaches_the_solver(tmp_path, networks, method, given):
    """The solver gets the default of the adapter's kind of reactor, or the user's value whatever the adapter."""
    is_ignition = method in ('CanteraIDT', 'CanteraRCM')
    mix = {'H2(1)': 0.67, 'O2(2)': 0.33} if is_ignition else H2_MIX
    # Nothing ignites within max_idt; without an end slope, the ignition adapters run such a point too.
    t3 = _make_t3(tmp_path, H2_MODEL, mix, () if is_ignition else ['H'], time=1e-3, idt_sa_method='forward', max_idt=1e-6,
                  idt_sa_end_slope=None, save_sa_yaml=False, **given)
    adapter = _make_adapter(t3, () if is_ignition else ['H'], method)
    if is_ignition:
        adapter.get_sa_coefficients()
    else:
        adapter.simulate()
    values = [network.atol_sensitivity for network in networks if network.n_sensitivity_params]
    assert values == [given.get('atol', DEFAULT_ATOL[method])]


@pytest.mark.parametrize('given, expected', [({}, '1e-06'), ({'atol': 3e-8}, '3e-08')])
def test_tolerance_of_the_rmg_adapter(tmp_path, given, expected):
    """The RMG adapter, whose tolerance was not measured, keeps the old default. RMG reads the value from its input file."""
    t3 = run_minimal(project_directory=str(tmp_path), iteration=1, set_paths=True)  # The writer needs the whole input.
    t3.t3['sensitivity'].update(adapter='RMGConstantTP', **given)
    os.makedirs(t3.paths['SA'])
    adapter = _make_adapter(t3, ['H'], method='RMGConstantTP')
    assert adapter.sa_atol == float(expected)
    with open(t3.paths['SA input']) as f:
        assert f'sens_atol={expected}, sens_rtol=0.0001)' in f.read()


@pytest.mark.parametrize('given, expected', [({}, [1e-14, 1e-6]), ({'atol': 1e-8}, [1e-8, 1e-8])])
def test_two_adapters_of_one_iteration_have_their_own_tolerances(tmp_path, networks, given, expected):
    """
    T3's own main loop with the ignition delay as a global observable: the reactor at a given temperature and the ignition run get
    each its own default, and a user's value goes to both. The lines that start the two runs name the values.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, {'H2(1)': 0.67, 'O2(2)': 0.33}, ['H'], time=0.01, idt_sa_method='forward',
                  global_observables=['IDT'], **given)
    t3.rmg['species'] = [RMGSpecies(**{**species, 'smiles': '[H]'}).model_dump() for species in t3.rmg['species']]
    os.makedirs(os.path.dirname(os.path.join(t3.paths['RMG'], 'cantera_from_ck', 'chem_annotated.yaml')))
    shutil.copy(H2_MODEL, os.path.join(t3.paths['RMG'], 'cantera_from_ck', 'chem_annotated.yaml'))
    t3.t3['options']['max_T3_iterations'] = 1
    t3.restart = lambda: (1, False, False)  # (iteration_start, run_rmg_at_start, restart_rmg)
    t3._generate_flux_diagrams = lambda: None
    t3.determine_species_and_reactions_to_calculate = lambda: False
    t3.logger = mock.MagicMock()
    t3.execute()
    assert [network.atol_sensitivity for network in networks if network.n_sensitivity_params] == expected
    starts = _log_lines(t3, 'info', 'sensitivity atol')
    assert len(starts) == 2
    assert 'CanteraConstantTP' in starts[0] and f'{expected[0]:g}' in starts[0]
    assert 'IDT' in starts[1] and f'{expected[1]:g}' in starts[1]


IDT_FORWARD = {'global_observables': ['IDT'], 'idt_sa_method': 'forward'}


@pytest.mark.parametrize('given, loose, tight', [
    ({}, [], []),
    ({'adapter': 'CanteraConstantHP'}, [], []),
    ({'rtol': 1e-2}, [], []),
    ({'atol': 1e-14}, [], []),
    ({'atol': 1e-12}, ['CanteraConstantTP'], []),
    ({'atol': 1e-16}, [], []),
    ({'atol': 1e-17}, [], ['CanteraConstantTP']),
    ({'adapter': 'CanteraPFRTProfile', 'atol': 1e-17}, [], ['CanteraPFRTProfile']),
    ({'adapter': 'CanteraJSR', 'atol': 1e-12}, [], []),
    ({'adapter': 'CanteraJSR', 'atol': 1e-13}, [], ['CanteraJSR']),
    ({'adapter': 'RMGConstantTP', 'atol': 1e-17}, [], []),  # Not measured.
    ({'atol': 1e-6}, ['CanteraConstantTP'], []),
    ({'adapter': 'CanteraConstantHP', 'atol': 1e-6}, [], []),
    ({'adapter': 'CanteraConstantHP', 'atol': 1e-5}, ['CanteraConstantHP'], []),
    ({'adapter': 'CanteraConstantUV', 'atol': 1e-9}, [], []),
    ({'adapter': 'CanteraConstantUV', 'atol': 1e-10}, [], ['CanteraConstantUV']),
    ({'atol': 1e-14, **IDT_FORWARD}, [], ['CanteraIDT']),
    ({'atol': 1e-7, **IDT_FORWARD}, ['CanteraConstantTP'], []),
    ({'adapter': 'CanteraIDT', 'atol': 1e-12, **IDT_FORWARD}, [], ['CanteraIDT']),
    ({'atol': 1e-14, 'global_observables': ['IDT']}, [], []),  # Brute force: no coefficients from the solver.
])
def test_warnings_of_the_tolerance(tmp_path, given, loose, tight):
    """
    The user's atol is compared with the default of each adapter that uses it: one warning if it is looser, and another one if it is
    so tight that a run of this kind of reactor may crawl, which says whether T3 ends such a run. No warning without a value of the
    user.
    """
    input_dict = read_yaml_file(os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'input.yml'))
    if given.get('adapter') == 'CanteraIDT':  # It takes no observable species.
        for spc in input_dict['rmg']['species']:
            spc['SA_observable'] = False
    with mock.patch('t3.logger.Logger.warning') as warning:
        t3 = T3(project='test', project_directory=str(tmp_path), rmg=input_dict['rmg'], t3={'sensitivity': given})
    lines = [call.args[0] for call in warning.call_args_list if 'atol' in call.args[0]]
    assert len(lines) == len(loose) + len(tight)
    for adapter, line in zip(loose, lines):
        assert adapter in line and f"{given['atol']:g}" in line and f'{DEFAULT_ATOL[adapter]:g}' in line
        assert 'may be wrong' in line and 'crawl' not in line and 'very long time' not in line
    for adapter, line in zip(tight, lines[len(loose):]):
        assert adapter in line and f"{given['atol']:g}" in line and f'{DEFAULT_ATOL[adapter]:g}' in line
        assert 'may be wrong' not in line
        if DEFAULT_ATOL[adapter] == 1e-6:  # With the energy on.
            assert 'crawl after the ignition; it ends with an error then' in line
        else:
            assert 'very long time' in line and 'T3 does not end it' in line and 'ignition' not in line
    assert t3.t3['sensitivity']['atol'] == given.get('atol')


# ---------------------------------------------------------------------------
# The check of the chosen coefficients
# ---------------------------------------------------------------------------

def _check(t3, adapter):
    """Run T3's check with a mocked logger."""
    t3.logger = mock.MagicMock()
    t3.check_sa_coefficients(adapter)


def _log_lines(t3, level, text):
    """The messages with ``text`` in them that were given to a method of T3's logger, which has to be a mock."""
    return [call.args[0] for call in getattr(t3.logger, level).call_args_list if text in call.args[0]]


def test_check_reports_a_mismatch_and_leaves_the_choice(tmp_path):
    """NH3 at a loose tolerance: the check warns, and what T3 takes is the same before and after it."""
    t3, adapter = _run_sa(tmp_path, NH3_MODEL, NH3_MIX, ['H', 'NH2'], atol=1e-6)
    before = {observable: _chosen_reactions(t3, observable) for observable in ('H(24)', 'NH2(6)')}
    values = {number: series.copy() for number, series in t3.sa_dict['kinetics'][0]['H(24)'].items()}
    assert NH3_FALSE_LEADER in before['H(24)']
    _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 0 mismatches' not in line
    assert len(_log_lines(t3, 'warning', 'finite differences')) == 1
    assert {observable: _chosen_reactions(t3, observable) for observable in before} == before
    for number, series in values.items():
        np.testing.assert_array_equal(t3.sa_dict['kinetics'][0]['H(24)'][number], series)


@pytest.mark.parametrize('method, time', [('CanteraConstantTP', 5), ('CanteraPFR', 5), ('CanteraJSR', 5),
                                          ('CanteraConstantHP', 1e-4), ('CanteraConstantUV', 1e-4)])
def test_check_finds_no_mismatch_at_the_default(tmp_path, method, time):
    """
    H2 with the defaults: the leading reactions and species for each of the two observables are checked, none is a mismatch,
    and the line gives the seconds. The adapter gives the same results after the check as before it. The adiabatic runs end
    before the ignition; they take five species, since the coefficients of the last ones are the solver's noise, 1e-19.
    """
    species = 5 if method in ('CanteraConstantHP', 'CanteraConstantUV') else 10
    t3, adapter = _run_sa(tmp_path, H2_MODEL, H2_MIX, ['H', 'OH'], method=method, time=time, top_SA_species=species)
    before = adapter.get_sa_coefficients()
    _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 0 mismatches' in line and line.endswith('seconds.'), t3.logger.warning.call_args_list
    n_reactions = [len(_chosen_reactions(t3, observable)) for observable in ('H(3)', 'OH(4)')]
    assert min(n_reactions) >= 2 and int(line.split()[1]) == sum(n_reactions) + 2 * species
    assert _log_lines(t3, 'warning', 'finite differences') == []
    adapter.simulate()
    after = adapter.get_sa_coefficients()
    np.testing.assert_array_equal(after['time'][0], before['time'][0])
    for section in ('kinetics', 'thermo'):
        for parameter, series in before[section][0]['H(3)'].items():
            np.testing.assert_array_equal(after[section][0]['H(3)'][parameter], series)


def test_check_can_be_turned_off(tmp_path):
    """``check_coefficients: false``: no line, and the reactor does not run again."""
    assert T3Sensitivity().check_coefficients is True
    t3, adapter = _run_sa(tmp_path, H2_MODEL, H2_MIX, ['H'], check_coefficients=False)
    with mock.patch.object(adapter, 'get_mole_fractions', side_effect=AssertionError('the check ran')):
        _check(t3, adapter)
    assert t3.logger.method_calls == []


def test_check_says_that_an_adapter_is_not_checked(tmp_path):
    """An adapter that the check does not know gets one info line."""
    t3, adapter = _run_sa(tmp_path, H2_MODEL, H2_MIX, ['H'], method='CanteraPFRTProfile', time=0.01)
    _check(t3, adapter)
    assert len(t3.logger.method_calls) == 1
    assert len(_log_lines(t3, 'info', 'not checked')) == 1


@pytest.mark.parametrize('section', ['kinetics', 'thermo'])
def test_check_reports_a_wrong_coefficient(tmp_path, section):
    """The largest coefficient of an adapter that doubles it is the one mismatch, and the warning names it."""
    class DoublingAdapter(CanteraConstantTP):
        def get_sa_coefficients(self):
            sa_dict = super().get_sa_coefficients()
            coefficients = sa_dict[section][0]['H(3)']
            self.wrong = max(coefficients, key=lambda parameter: np.abs(coefficients[parameter]).max())
            coefficients[self.wrong] = 2 * coefficients[self.wrong]
            return sa_dict

    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, ['H', 'OH'])
    adapter = DoublingAdapter(t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=t3.logger, observable_list=['H', 'OH'])
    adapter.simulate()
    t3.sa_dict = adapter.get_sa_coefficients()
    _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 1 mismatches' in line, t3.logger.warning.call_args_list
    (warning,) = _log_lines(t3, 'warning', 'finite differences')
    assert (f'k{adapter.wrong},' if section == 'kinetics' else f'H({adapter.wrong})') in warning


@pytest.fixture(scope='module')
def h2_ignition(tmp_path_factory):
    """T3's SA of H2 with the energy on, through the ignition at 0.468152 s, with the default tolerances."""
    return _run_sa(tmp_path_factory.mktemp('h2_ignition'), H2_MODEL, H2_MIX, ['H', 'OH'], method='CanteraConstantHP', time=0.47)


def test_check_finds_no_mismatch_through_an_ignition(h2_ignition):
    """
    The coefficients in the front are over 100,000, and a change of a rate by 1 % would move the ignition by much more than its
    width. The check finds no mismatch, and checks every chosen reaction and species for both observables.
    """
    t3, adapter = h2_ignition
    assert adapter.all_data[0][1][0].data[-1] > 3000
    assert max(np.abs(series).max() for series in t3.sa_dict['kinetics'][0]['H(3)'].values()) > 1e5
    _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 0 mismatches' in line and 'not checked' not in line, t3.logger.warning.call_args_list
    assert int(line.split()[1]) == 2 * (10 + 10)
    assert _log_lines(t3, 'warning', 'finite differences') == []


@pytest.mark.parametrize('section', ['kinetics', 'thermo'])
def test_check_reports_a_wrong_coefficient_through_an_ignition(h2_ignition, section):
    """One coefficient times 2, not the leading one: one mismatch, and the warning names it."""
    t3, adapter = h2_ignition
    right = t3.sa_dict
    largest = {parameter: np.abs(series).max() for parameter, series in right[section][0]['H(3)'].items()}
    leading = max(largest.values())
    wrong = max((parameter for parameter in largest if largest[parameter] < 0.4 * leading), key=largest.get)
    assert largest[wrong] > 0.01 * leading
    coefficients = {**right[section][0]['H(3)'], wrong: 2 * right[section][0]['H(3)'][wrong]}
    t3.sa_dict = {**right, section: [{**right[section][0], 'H(3)': coefficients}]}
    try:
        _check(t3, adapter)
    finally:
        t3.sa_dict = right
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 1 mismatches' in line, t3.logger.warning.call_args_list
    (warning,) = _log_lines(t3, 'warning', 'finite differences')
    assert (f'H(3) to k{wrong},' if section == 'kinetics' else f'H(3) to H({wrong})') in warning


def test_check_does_not_count_a_common_factor_through_an_ignition(h2_ignition):
    """
    All coefficients of H times 1.5, as if they were read at another point of the front: the order of the reactions is the same, and
    the check, which divides by the leading one, finds no mismatch.
    """
    t3, adapter = h2_ignition
    right = t3.sa_dict
    t3.sa_dict = {**right, 'kinetics': [{**right['kinetics'][0], 'H(3)': {parameter: 1.5 * series for parameter, series
                                                                          in right['kinetics'][0]['H(3)'].items()}}]}
    try:
        _check(t3, adapter)
    finally:
        t3.sa_dict = right
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert ' 0 mismatches' in line, t3.logger.warning.call_args_list


def test_check_goes_on_when_a_run_of_its_own_fails(h2_ignition):
    """
    The solver fails in the runs of the leading reaction of H: this one is counted as not checked, without a warning about the
    choice, and the others are still checked, also those that would be compared with it.
    """
    t3, adapter = h2_ignition
    coefficients = t3.sa_dict['kinetics'][0]['H(3)']
    leading = max(coefficients, key=lambda parameter: np.abs(coefficients[parameter]).max())
    get_mole_fractions = adapter.get_mole_fractions

    def fail_for_the_leading_one(*args):
        if adapter.model.multiplier(leading - 1) != 1:
            raise ct.CanteraError('CVodes error encountered. Error code: -3')
        return get_mole_fractions(*args)

    with mock.patch.object(adapter, 'get_mole_fractions', side_effect=fail_for_the_leading_one):
        _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert line.startswith('Checked 38 ') and ' 0 mismatches, 2 not checked, ' in line, t3.logger.warning.call_args_list
    assert _log_lines(t3, 'warning', '') == []
    assert adapter.model.multiplier(leading - 1) == 1


# ---------------------------------------------------------------------------
# A run that stands still or crawls
# ---------------------------------------------------------------------------

REAL_NETWORK = ct.ReactorNet


class StandingNetwork:
    """
    A real ``ReactorNet`` that stands still after 50 solver steps: each further step moves the time by 1e-13 of it. It ends the
    run by itself after 5000 steps, so that a loop without a guard comes to its end.
    """
    step_fraction, max_steps_in_all = 1e-13, 5000

    def __init__(self, reactors):
        self.__dict__.update(network=REAL_NETWORK(reactors), reactor=reactors[0], steps=0, stands_since=None, stood_at=None)

    def __getattr__(self, name):
        return getattr(self.network, name)

    def __setattr__(self, name, value):
        setattr(self.network, name, value)

    def _stands(self):
        return self.steps >= 50

    @property
    def time(self):
        if self.steps >= self.max_steps_in_all:
            return 1e9
        if self.stands_since is None:
            return self.network.time
        return self.stood_at * (1 + self.step_fraction * (self.steps - self.stands_since))

    def _move(self, move, *args):
        """Let the real network move, or stand still. Returns whether it stands."""
        if not self._stands():
            before = self.network.time
            try:
                move(*args)
            finally:
                self.__dict__['steps'] += self.network.time > before
            return False
        if self.stands_since is None:
            self.__dict__.update(stands_since=self.steps, stood_at=self.network.time)
        self.__dict__['steps'] += 1
        return True

    def step(self):
        self._move(self.network.step)
        return self.time

    def advance(self, time):
        """With one step allowed, a standing network does not reach a later time: the error of the real one."""
        if self._stands() and time == self.time:
            return
        if self._move(self.network.advance, time) and self.steps < self.max_steps_in_all:
            raise ct.CanteraError('Maximum number of timesteps (1) taken without reaching output time')


class CrawlingNetwork(StandingNetwork):
    """
    Goes through the ignition of a mixture at 1000 K, and crawls once it is over 3000 K: each further step moves the time by 1e-8
    of it, too much for a run that stands still, and changes nothing else. It ends the run by itself after 20,000 steps.
    """
    step_fraction, max_steps_in_all = 1e-8, 20000

    def _stands(self):
        return self.stands_since is not None or self.reactor.T > 3000


def _assert_facts(message, network, temperature, pressure, atol):
    """The error gives the time, the temperature, the pressure, atol, the number of steps, and one way out."""
    assert f't = {network.time:.10g} s' in message
    assert f'T = {temperature}' in message
    assert f'P = {pressure} bar' in message
    assert f'atol = {atol:g}' in message
    assert f'after {network.steps} solver steps' in message
    assert 'looser atol' in message and 'thermo' not in message


@pytest.mark.parametrize('fraction, stands', [(1.02e-9, False), (0.98e-9, True)])
def test_guard_tells_a_slow_run_from_a_standing_one(fraction, stands):
    """
    A made run of many small steps: 500 of them move the time by a little more, or a little less, than 1e-9 of it. The first
    500 steps, from a time near 0, never end a run.
    """
    first_steps = [1e-12 * 1.05 ** i for i in range(501)]
    slow_steps = [first_steps[-1] * (1 + fraction / 500 * i) for i in range(1, 3001)]
    times = list()
    with pytest.raises(cantera_network.SolverStalledError) if stands else nullcontext():
        for time in first_steps + slow_steps:
            times.append(time)
            cantera_network.check_solver_progress(times, temperatures=[1000.0] * len(times), pressure=1e5, sa_atol=1e-12)
    assert len(times) == (1001 if stands else 3501)


@pytest.mark.parametrize('case, hot, rise, end, crawls', [('crawls', 2000.0, 0.99, 2.0, True),
                                                          ('still heats', 2000.0, 1.01, 2.0, False),
                                                          ('before its ignition', 1399.0, 0.0, 2.0, False),
                                                          ('comes to its end', 2000.0, 0.0, 1.00005, False),
                                                          ('at a given temperature', 2000.0, 0.0, None, False)])
def test_guard_tells_a_crawling_run_from_others(case, hot, rise, end, crawls):
    """
    A made run: 99 steps at 1000 K, then 6000 steps from 1 s on, of 1e-10 s each, 5000 of which heat it by ``rise`` K. It crawls if
    it is hot, does not heat any more, and has over a million steps left, which are 1e-4 s.
    """
    steps = [(0.01 * i, 1000.0) for i in range(1, 100)] + [(1 + 1e-10 * i, hot + rise * i / 5000) for i in range(6000)]
    times, temperatures = list(), list()
    with pytest.raises(cantera_network.SolverStalledError) if crawls else nullcontext() as error:
        for time, temperature in steps:
            times.append(time)
            temperatures.append(temperature)
            cantera_network.check_solver_progress(times, temperatures, pressure=1e5, sa_atol=1e-12, end=end)
    assert len(times) == (99 + 5001 if crawls else len(steps)), case
    if crawls:
        message = str(error.value)
        assert 't = 1.0000005 s' in message and 'T = 2000.99 K' in message and 'atol = 1e-12' in message
        assert '1e+10 more steps' in message and 'looser atol' in message


def test_standing_run_ends_with_an_error(tmp_path):
    """The base loop ends a run with sensitivities that stands still, and gives no coefficients then."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, ['H'])
    adapter = _make_adapter(t3, ['H'])
    adapter.generate_conditions(['IdealGasConstPressureReactor'], ([5], 's'), [adapter.initialconds], ([1000, 1100], 'K'),
                                ([1e5], 'Pa'))
    networks = [REAL_NETWORK, StandingNetwork]  # The first condition runs to its end.
    with mock.patch.object(ct, 'ReactorNet', side_effect=lambda reactors: networks.pop(0)(reactors)):
        with pytest.raises(cantera_network.SolverStalledError) as error:
            adapter.simulate()
    _assert_facts(str(error.value), adapter.cantera_simulation, '1100.00 K', 1, adapter.sa_atol)
    assert adapter.cantera_simulation.steps <= 600
    assert adapter.get_sa_coefficients() == {'kinetics': [], 'thermo': [], 'time': []}


def test_crawling_run_ends_with_an_error(tmp_path):
    """
    The base loop ends a run with the energy on that crawls after its ignition, in a second try at a looser tolerance
    too, and gives no coefficients then.
    """
    adapter = _make_adapter(_make_t3(tmp_path, H2_MODEL, H2_MIX, ['H']), ['H'], method='CanteraConstantHP')
    with mock.patch.object(ct, 'ReactorNet', side_effect=CrawlingNetwork) as made:
        with pytest.raises(cantera_network.SolverStalledError) as error:
            adapter.simulate()
    assert made.call_count == 2
    network = adapter.cantera_simulation
    _assert_facts(str(error.value), network, f'{network.reactor.T:.2f} K', 1, 100 * adapter.sa_atol)
    # The last steps before the crawl can move the temperature by less than 1 K already.
    assert network.stands_since + 4990 <= network.steps <= network.stands_since + 5000
    assert 'more steps' in str(error.value)
    assert adapter.get_sa_coefficients() == {'kinetics': [], 'thermo': [], 'time': []}


def test_crawling_ignition_run_ends_with_an_error(tmp_path):
    """The loop of the forward ignition-delay SA ends such a run too, here one whose ignition time is not known before."""
    t3 = _make_t3(tmp_path, H2_MODEL, {'H2(1)': 0.67, 'O2(2)': 0.33}, idt_sa_method='forward')
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.reactor_idt_dict = {0: {0: {1: {1000: 0.378}}}}
    made = list()
    with mock.patch.object(ct, 'ReactorNet', side_effect=lambda reactors: made.append(CrawlingNetwork(reactors)) or made[-1]):
        with pytest.raises(cantera_network.SolverStalledError) as error:
            adapter.get_sa_coefficients()
    (network,) = made
    assert f'T = {network.reactor.T:.2f} K' in str(error.value) and 'more steps' in str(error.value)
    # The last steps before the crawl can move the temperature by less than 1 K already.
    assert network.stands_since + 4990 <= network.steps <= network.stands_since + 5000
    assert adapter.idt_sa_dict == dict()


def test_standing_ignition_run_ends_with_an_error(tmp_path):
    """The loop of the forward ignition-delay SA ends such a run too."""
    t3 = _make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=1200, P=10, idt_sa_method='forward')
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.reactor_idt_dict = {0: {0: {10: {1200: 1e-3}}}}
    made = list()
    with mock.patch.object(ct, 'ReactorNet', side_effect=lambda reactors: made.append(StandingNetwork(reactors)) or made[-1]):
        with pytest.raises(cantera_network.SolverStalledError) as error:
            adapter.get_sa_coefficients()
    _assert_facts(str(error.value), made[-1], '1200.00 K', 10, adapter.sa_atol)
    assert made[-1].steps <= 600
    assert adapter.idt_sa_dict == dict()


@pytest.mark.parametrize('model, mix, observable, method, T, P, time',
                         [(H2_MODEL, H2_MIX, 'H', 'CanteraConstantTP', 1000, 1, 5),
                          (H2_MODEL, H2_MIX, 'H', 'CanteraConstantHP', 1000, 1, 0.468156),  # It ignites at 0.468152 s.
                          (NH3_MODEL, NH3_MIX, 'H', 'CanteraConstantTP', 1000, 1, 5),
                          (CH4_MODEL, CH4_MIX, 'OH', 'CanteraConstantTP', 1200, 10, 0.05)])
def test_moving_run_is_not_ended(tmp_path, model, mix, observable, method, T, P, time):
    """A run that moves goes to its end, through its first steps and through an ignition."""
    mix = {label.split('(')[0]: x for label, x in mix.items()}
    _, adapter = _run_sa(tmp_path, model, mix, [observable], method=method, T=T, P=P, time=time)
    assert adapter.all_data[0][0].data[-1] >= time * (1 - 1e-9)
    if method == 'CanteraConstantHP':
        assert adapter.all_data[0][1][0].data[-1] > T + 1000


def test_moving_ignition_run_is_not_ended(tmp_path):
    """The forward ignition-delay SA of methane at 1200 K goes through the ignition."""
    t3 = _make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=1200, P=10, idt_sa_method='forward', save_sa_yaml=False, max_idt=0.01)
    adapter = _make_adapter(t3, method='CanteraIDT')
    assert len(adapter.get_sa_coefficients()['kinetics']['IDT'][0][0][10][1200]) == 10


# ---------------------------------------------------------------------------
# A second try after a crawl
# ---------------------------------------------------------------------------

def _crawl_adapter(tmp_path, model=H2_MODEL, mix=H2_MIX, method='CanteraConstantUV', **kwargs):
    """An adapter with sensitivities of H and OH. Returns the T3 object, whose logger is a mock, and the adapter."""
    t3 = _make_t3(tmp_path, model, mix, ['H', 'OH'], **kwargs)
    t3.logger = mock.MagicMock()
    return t3, _make_adapter(t3, ['H', 'OH'], method=method)


def test_crawl_gets_a_second_try_at_a_looser_tolerance(tmp_path, networks):
    """
    Hydrogen in air at 950, 1200 and 1300 K. The model is among the test data because the solver crawls on it at the
    default tolerance. At 950 K nothing ignites in this time. At 1200 K the solver crawls after the ignition, so this
    condition runs again, 100 times looser, and 1300 K begins there. One warning, no error, coefficients for all three.
    """
    t3, adapter = _crawl_adapter(tmp_path, os.path.join(TEST_DATA_BASE_PATH, 'models', 'H2_singlet_O2.yaml'),
                                 {'H2(1)': 0.2958, 'O2(2)': 0.1479, 'N2': 0.5563}, T=[950, 1200, 1300], P=2, time=0.05)
    adapter.simulate()
    assert [network.atol_sensitivity for network in networks] == [1e-6, 1e-6, 1e-4, 1e-4]
    sa_dict = adapter.get_sa_coefficients()
    assert [times[-1] for times in sa_dict['time']] == [0.05] * 3
    for section in ('kinetics', 'thermo'):
        assert [sorted(condition) for condition in sa_dict[section]] == [['H(4)', 'OH(3)']] * 3
        assert all(np.isfinite(values).all() for condition in sa_dict[section] for values in condition['H(4)'].values())
    assert _log_lines(t3, 'error', '') == []
    (warning,) = _log_lines(t3, 'warning', '')
    assert 'atol = 1e-06' in warning and 'atol = 0.0001' in warning and 'T = 1200 K, P = 2 bar' in warning
    assert 'all later conditions' in warning
    assert adapter.sa_second_try == {'atol': 1e-4, 'first_atol': 1e-6, 'from_condition': 'T = 1200 K, P = 2 bar',
                                     'conditions': '2 of 3'}


def test_crawl_in_both_tries_is_an_error(tmp_path):
    """Two runs and no third one: the error, which is the one error line of the log, has the looser tolerance."""
    t3, adapter = _crawl_adapter(tmp_path)
    with _standing_networks(kind=CrawlingNetwork) as made, pytest.raises(cantera_network.SolverStalledError) as error:
        adapter.simulate()
    assert [network.atol_sensitivity for network in made] == [1e-6, 1e-4]
    message = str(error.value)
    assert 'crawls after the ignition' in message and 'atol = 0.0001' in message and 'atol = 1e-06' not in message
    assert _log_lines(t3, 'error', '') == [message]
    assert len(_log_lines(t3, 'warning', '')) == 1
    assert adapter.get_sa_coefficients() == {'kinetics': [], 'thermo': [], 'time': []}


def test_crawl_and_then_a_solver_that_stops_is_the_same_error(tmp_path):
    """The run crawls, and at the looser tolerance the solver stops with an error twice: this try has failed too."""
    _, adapter = _crawl_adapter(tmp_path)
    made = list()

    def make(reactors):
        made.append(StoppingNetwork(reactors) if made else CrawlingNetwork(reactors))
        if len(made) > 1:
            made[-1].limit = 1e-23
        return made[-1]

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        with pytest.raises(cantera_network.SolverStalledError) as error:
            adapter.simulate()
    tolerances = [(network.atol, network.atol_sensitivity) for network in made]
    assert tolerances == [(1e-20, 1e-6), (1e-20, 1e-4), (1e-22, 1e-4)]
    assert SOLVER_TEXT in str(error.value) and 'sensitivity atol = 0.0001' in str(error.value)
    assert adapter.all_data == []


def test_crawl_leaves_nothing_looser_for_the_next_simulation(tmp_path):
    """The same adapter simulates again, and nothing crawls: the first tolerance again, and no second try on record."""
    _, adapter = _crawl_adapter(tmp_path)
    with _standing_networks(only={0}, kind=CrawlingNetwork) as made:
        adapter.simulate()
        assert [network.atol_sensitivity for network in made] == [1e-6, 1e-4]
        assert adapter.sa_second_try['conditions'] == '1 of 1'
        adapter.simulate()
    assert [network.atol_sensitivity for network in made] == [1e-6, 1e-4, 1e-6]
    assert adapter.sa_second_try is None


def test_crawl_second_try_has_the_factor_of_the_user(tmp_path):
    """A factor of 10 gives 1e-5. The input takes no factor that is not above 1, or that is not finite."""
    _, adapter = _crawl_adapter(tmp_path, atol_second_try_factor=10)
    with _standing_networks(only={0}, kind=CrawlingNetwork) as made:
        adapter.simulate()
    assert [network.atol_sensitivity for network in made] == [1e-6, 1e-5]
    assert T3Sensitivity().atol_second_try_factor == 100
    for factor in (1, float('inf')):
        with pytest.raises(ValueError, match='atol_second_try_factor'):
            T3Sensitivity(atol_second_try_factor=factor)


def test_crawl_has_no_second_try_at_a_given_temperature(tmp_path):
    """A run at a given temperature that stands still: the error after one run, which is in the log, and no warning."""
    t3, adapter = _crawl_adapter(tmp_path, method='CanteraConstantTP')
    with _standing_networks() as made, pytest.raises(cantera_network.SolverStalledError) as error:
        adapter.simulate()
    assert [network.atol_sensitivity for network in made] == [1e-14]
    assert _log_lines(t3, 'error', '') == [str(error.value)]
    assert _log_lines(t3, 'warning', '') == []


# ---------------------------------------------------------------------------
# The end of a forward ignition run
# ---------------------------------------------------------------------------

H2_IGNITION_MIX = {'H2(1)': 0.67, 'O2(2)': 0.33}


def _run_forward(tmp_path, networks, model, mix, T, P, known_times=1.0, **sensitivity):
    """
    Run T3's forward SA of one ignition point after ``simulate()``. The ignition time that ``simulate()`` found is multiplied by
    ``known_times`` before. Returns the T3 object, whose logger is a mock, the adapter, the known time, what the run with
    sensitivities returned, and its network, or ``None`` if there was no such run.
    """
    t3 = _make_t3(tmp_path, model, mix, T=T, P=P, idt_sa_method='forward', **sensitivity)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    points = adapter.reactor_idt_dict[0][0][P]
    if points[T] is not None:
        points[T] *= known_times
    returned, run_point = list(), adapter._simulate_idt_forward_sa
    with mock.patch.object(adapter, '_simulate_idt_forward_sa', side_effect=lambda **kw: returned.append(run_point(**kw)) or returned[-1]):
        adapter.get_sa_coefficients()
    (result,) = returned
    runs = [network for network in networks if network.n_sensitivity_params]
    assert len(runs) <= 1
    return t3, adapter, points[T], result, runs[0] if runs else None


@pytest.mark.parametrize('model, mix, T, P', [(CH4_MODEL, CH4_MIX, 1600, 10), (H2_MODEL, H2_IGNITION_MIX, 1000, 1)])
@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_dTdt'])
def test_forward_run_ends_after_the_ignition_with_the_same_result(tmp_path, networks, model, mix, T, P, criterion):
    """
    The ignition time and all coefficients are bit for bit those of a run to ``max_idt``, with fewer steps. One line in the log
    gives the point, the ignition time, the end, and the steps between them.
    """
    t3, _, known, short, run = _run_forward(tmp_path / 'short', networks, model, mix, T, P, idt_criterion=criterion)
    networks.clear()
    whole_t3, _, _, whole, whole_run = _run_forward(tmp_path / 'whole', networks, model, mix, T, P, idt_criterion=criterion,
                                                    idt_sa_end_slope=None)
    assert short[0] == whole[0] == pytest.approx(known, rel=1e-3)
    assert short[1] == whole[1] and short[2] == whole[2]  # Equal floats, in the same places.
    assert len(short[1]) > 10 and len(short[2]) > 5
    assert short[3].index == whole[3].index and short[3].watched == whole[3].watched

    assert whole_run.time >= 1.0
    assert short[0] < run.time < 1.01 * short[0]
    steps, whole_steps = run.solver_stats['steps'], whole_run.solver_stats['steps']
    assert steps < whole_steps
    (line,) = _log_lines(t3, 'info', 'steps after the ignition')
    assert f'T={float(T)} K, P={float(P)} bar' in line
    assert f'{short[0]:.6g} s' in line and f'{run.time:.6g} s' in line and f'{steps - 1 - short[3].index} steps' in line
    assert _log_lines(whole_t3, 'info', 'steps after the ignition') == []
    assert _log_lines(t3, 'warning', '') == _log_lines(whole_t3, 'warning', '') == []


def test_forward_run_at_a_tight_tolerance_ends_before_it_crawls(tmp_path, networks):
    """H2 at 1e-12, where the solver crawls soon after the ignition: the run ends before that, with the leading reactions."""
    _, adapter, known, (idt, kinetics, _, _), run = _run_forward(tmp_path, networks, H2_MODEL, H2_IGNITION_MIX, 1000, 1, atol=1e-12)
    assert run.atol_sensitivity == 1e-12
    assert idt == pytest.approx(known, rel=1e-5) and run.time < 1.0001 * idt
    assert run.solver_stats['steps'] < 4000
    assert sorted(kinetics, key=lambda j: -abs(kinetics[j]))[:3] == [1, 7, 6]  # As at constant pressure, by finite differences.


class StateOnlyReactor(ct.IdealGasReactor):
    """A reactor that takes no sensitivity parameter, for a run of the state alone."""
    def add_sensitivity_reaction(self, m):
        pass

    def add_sensitivity_species_enthalpy(self, k):
        pass


def test_forward_run_does_not_end_after_a_cool_flame(tmp_path):
    """
    n-Heptane at 800 K and 10 bar: OH rises first in the cool flame, near 1 ms, falls, and rises again in the ignition near 2.3 ms.
    The run ends after the second rise. The state alone is integrated here.
    """
    traces = list()

    class StateOnlyNetwork(REAL_NETWORK):
        def __init__(self, reactors):
            super().__init__(reactors)
            self.reactor, self.trace = reactors[0], list()
            traces.append(self.trace)

        def step(self):
            time = super().step()
            self.trace.append((time, self.reactor.thermo.X[self.reactor.thermo.species_index('oh')]))
            return time

        def sensitivity(self, component, p, r=0):
            return 1.0

    t3 = _make_t3(tmp_path, HEPTANE_MODEL, {'nc7h16': 1.0, 'o2': 11.0, 'n2': 41.36}, T=800, P=10, idt_sa_method='forward',
                  save_sa_yaml=False, max_idt=0.01)
    adapter = _make_adapter(t3, method='CanteraIDT')
    with mock.patch.object(ct, 'ReactorNet', StateOnlyNetwork):
        adapter.simulate()
        with mock.patch.object(adapter, '_create_reactor', side_effect=lambda model, energy: StateOnlyReactor(model, energy=energy)):
            idt, _, _, _ = adapter._simulate_idt_forward_sa(r=0, t=800.0, p=10.0, x={'nc7h16': 1.0, 'o2': 11.0, 'n2': 41.36},
                                                            phi=None, infile=t3.paths['cantera annotated'])
    known = adapter.reactor_idt_dict[0][0][10][800]
    assert known == pytest.approx(2.283e-3, rel=0.01) and idt == pytest.approx(known, rel=1e-3)
    times, oh = np.array(traces[-1]).T
    slopes = np.diff(oh) / np.diff(times)
    early = times[:-1] < 0.8 * known
    cool_flame = int(np.argmax(np.where(early, slopes, -np.inf)))
    assert 0.8e-3 < times[cool_flame] < 1.2e-3
    assert slopes[cool_flame:][early[cool_flame:]].min() < 0.1 * slopes[cool_flame]  # The first rise is over before the second one.
    assert known < times[-1] < 1.01 * known


@pytest.mark.parametrize('known_times', [1.02, 0.98])
def test_forward_run_whose_rise_is_not_at_the_known_time(tmp_path, networks, known_times):
    """The known time is 2 % off the rise of the run with sensitivities: the run goes to ``max_idt``, with one warning."""
    t3, _, known, result, run = _run_forward(tmp_path / 'off', networks, H2_MODEL, H2_IGNITION_MIX, 1000, 1, known_times=known_times)
    assert run.time >= 1.0
    (warning,) = _log_lines(t3, 'warning', '')
    assert f'{known:.6g} s' in warning and f'{result[0]:.6g} s' in warning and 'max_idt' in warning
    assert _log_lines(t3, 'info', 'steps after the ignition') == []
    networks.clear()
    _, _, _, whole, _ = _run_forward(tmp_path / 'whole', networks, H2_MODEL, H2_IGNITION_MIX, 1000, 1, idt_sa_end_slope=None)
    assert result[:3] == whole[:3]


def test_forward_run_of_a_refused_point(tmp_path, networks, caplog):
    """Methane at 800 K does not ignite within 1 s: no coefficients, one line with the reason, and the reason in the report."""
    with caplog.at_level('INFO', logger='t3.simulate.cantera_idt'):
        t3, adapter, known, result, _ = _run_forward(tmp_path, networks, CH4_MODEL, CH4_MIX, 800, 10)
    assert known is None and result[:3] == (None, dict(), dict())
    assert adapter.idt_sa_dict == {'thermo': {'IDT': {0: {}}}, 'kinetics': {'IDT': {0: {}}}}
    (line,) = [record.getMessage() for record in caplog.records if 'point skipped' in record.getMessage()]
    assert 'T=800.0 K' in line and 'steepest rise in the last 9 samples' in line and 'raise sensitivity.max_idt' in line
    (point,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors'][0]['points']
    assert point == {'phi': 0, 'P': 10.0, 'T': 800.0, 'idt': None, 'idt_species': 'OH(6)',
                     'refusal': 'steepest rise in the last 9 samples', 'horizon_ended': True}


def test_forward_run_without_a_known_time(tmp_path, networks):
    """An adapter whose ignition times were set from elsewhere: the run goes to ``max_idt``, without a warning."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, idt_sa_method='forward')
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.reactor_idt_dict = {0: {0: {1.0: {1000.0: 0.378}}}}
    coefficients = adapter.get_sa_coefficients()['kinetics']['IDT'][0][0][1.0][1000.0]
    assert len(coefficients) == 10
    (run,) = networks
    assert run.time >= 1.0
    assert _log_lines(t3, 'warning', '') == _log_lines(t3, 'info', 'steps after the ignition') == []


class OneStallNetwork(REAL_NETWORK):
    """A real network that, after ``stall_after`` steps, once moves the time by 1e-15 of it, and nothing else."""
    def __init__(self, reactors):
        super().__init__(reactors)
        self.steps, self.stall_after = 0, None

    def step(self):
        if self.steps == self.stall_after:
            self.stall_after = None
            return self.time * (1 + 1e-15)
        self.steps += 1
        return super().step()


def _run_forward_with_a_stall(tmp_path, stall_in=None, after=None):
    """
    As ``_run_forward`` for methane at 1600 K and 10 bar. The solver stands still once, in the first run (0, without
    sensitivities) or in the second one (1, with them), after a number of steps. Returns the adapter, what the second run
    returned, its network, and its point in the report.
    """
    made = list()

    def make(reactors):
        made.append(OneStallNetwork(reactors))
        if len(made) - 1 == stall_in:
            made[-1].stall_after = after
        return made[-1]

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        _, adapter, _, result, run = _run_forward(tmp_path, made, CH4_MODEL, CH4_MIX, 1600, 10)
    assert len(made) == 2 and run is made[1]
    (point,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors'][0]['points']
    return adapter, result, run, point


def test_stall_after_the_steepest_rise_does_not_end_the_forward_run(tmp_path):
    """
    The solver stands still one sample after the steepest rise, where OH still rises: over that step it does not rise at all, but
    the slope does not count, so the run goes on to the step at which it ends without the stall. The time comes from the
    other slopes around the steepest one, so it is not bit for bit the same.
    """
    _, (idt, kinetics, thermo, plain), plain_run, _ = _run_forward_with_a_stall(tmp_path / 'plain')
    assert plain_run.steps > plain.index + 3 and plain_run.time < 0.1
    _, stalled, run, _ = _run_forward_with_a_stall(tmp_path / 'stalled', stall_in=1, after=plain.index + 2)
    assert run.stall_after is None  # It did stand still.
    assert (run.steps, run.time) == (plain_run.steps, plain_run.time)
    assert stalled[1:3] == (kinetics, thermo) and stalled[3].index == plain.index
    assert stalled[0] == pytest.approx(idt, rel=1.5e-4)


@pytest.mark.parametrize('stall_in, passed_over', [(0, (2, 0)), (1, (0, 2))])
def test_stalls_are_reported_for_the_run_that_had_them(tmp_path, stall_in, passed_over):
    """A stall after 50 steps in the run without sensitivities, or in the one with them: the other one's record has none."""
    adapter, result, _, point = _run_forward_with_a_stall(tmp_path, stall_in=stall_in, after=50)
    (known,) = adapter.detections.values()
    assert (known.passed_over, result[3].passed_over) == passed_over
    assert point['refusal'] is None and point.get('samples_passed_over', 0) == passed_over[1]


OF_ANOTHER_RUN = {'second_try_atol', 'samples_passed_over', 'stall_was_steepest'}


def test_forward_report_names_no_second_try_of_a_run_that_was_not_made(tmp_path):
    """
    Hydrogen at 800 K: the run without sensitivities needs its second try and finds no ignition, so there is no run with
    sensitivities. The file on the refused points has the second try, the report on the sensitivities the reason alone.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, T=800, time=0.5, idt_sa_method='forward')
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    made = list()

    def make(reactors):
        network = StoppingNetwork(reactors)
        network.calls, network.limit = 280, 1e-21  # It stops after 20 steps: the whole run has fewer than 300.
        made.append(network)
        return network

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        adapter.simulate()
        adapter.get_sa_coefficients()
    assert [network.atol for network in made] == [1e-20, 1e-22]
    assert not any(network.n_sensitivity_params for network in made)
    listed = read_yaml_file(adapter.refused_points_path)
    assert listed['second_tries'] == [{'reactor': 0, 'T': 800.0, 'P': 1.0, 'phi': 0, 'second_try_atol': 1e-22}]
    (refused,), (reactor,) = listed['refused_points'], read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    (point,) = reactor['points']
    assert point['idt'] is None and point['idt_species'] == 'OH(4)'
    assert (point['refusal'], point['horizon_ended']) == (refused['refusal'], refused['horizon_ended'])
    assert OF_ANOTHER_RUN & point.keys() == set()


@pytest.mark.parametrize('of_the_other_run', [{'passed_over': 3, 'stall_was_steepest': True},
                                              {'second_try_atol': 1e-22}])
def test_forward_report_of_a_refused_point_beside_points_that_ignite(tmp_path, of_the_other_run):
    """
    Each run without sensitivities had a second try, or samples that were passed over. The refused point has its reason,
    its species and whether it still heated, and nothing of that run. The others have the record of their own run with
    sensitivities.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, T=[800, 1000, 1050], time=0.5, idt_sa_method='forward')
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.detections = {key: replace(detection, **of_the_other_run) for key, detection in adapter.detections.items()}
    known = {T: detection for (_, _, _, T), detection in adapter.detections.items()}
    adapter.get_sa_coefficients()
    (reactor,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    refused, *ignited = reactor['points']
    assert refused == {'phi': 0, 'P': 1.0, 'T': 800.0, 'idt': None, 'idt_species': known[800.0].watched,
                       'refusal': known[800.0].refusal.value, 'horizon_ended': known[800.0].horizon_ended}
    assert [point['T'] for point in ignited] == [1000.0, 1050.0]
    assert ignited[0]['idt'] == pytest.approx(0.37799, rel=1e-3)
    assert [OF_ANOTHER_RUN & point.keys() for point in ignited] == [set(), set()]


# ---------------------------------------------------------------------------
# The coefficients of a forward ignition run are those of the ignition delay
# ---------------------------------------------------------------------------

def _run_delay_sa(tmp_path, method, model, mix, T, P, **sensitivity):
    """Run T3's IDT SA of one reactor. Returns the adapter and, for a forward run, the reactor in its report."""
    t3 = _make_t3(tmp_path / method, model, mix, T=T, P=P, idt_sa_method=method, max_sa_workers=1, **sensitivity)
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.get_sa_coefficients()
    return adapter, read_yaml_file(adapter.paths['SA IDT report']).get('reactors', [None])[0]


def _delay_coefficients(adapter, T, P):
    """All coefficients of one point, by their kind and then by the species or the reaction, counted from 0."""
    coefficients = read_yaml_file(adapter.paths['SA IDT dict'])
    return {kind: coefficients[kind]['IDT'][0][0][P][T] for kind in ('thermo', 'kinetics')}


def _over_threshold(coefficients):
    """The parameters of one kind that T3 takes at the default ``SA_threshold``, the largest coefficient first."""
    threshold = T3Sensitivity().SA_threshold
    over = [i for i, value in coefficients.items() if abs(value) >= threshold]
    return sorted(over, key=lambda i: -abs(coefficients[i]))


def _assert_delay_moves_so(coefficients, adapter, T, P):
    """
    Compare the ten largest coefficients by rate and the three largest by enthalpy with the ignition delays that T3's
    own ``worker()`` gives with this one parameter changed up and down: each within 2 %, and the five largest reactions
    in the same order.
    """
    delta_h, delta_k = cantera_idt.DELTA_H, cantera_idt.DELTA_K

    def delay(kind, index, sign):
        result = cantera_idt.worker((kind, index), adapter.paths['cantera annotated'], adapter.t3,
                                    adapter.paths, adapter.rmg, adapter.logger, max_idt=adapter.max_idt,
                                    delta_h=sign * delta_h, delta_k=sign * delta_k, atol=adapter.atol,
                                    rtol=adapter.rtol, points={(0, 0, float(P), float(T))})
        return result.idt[0][0][P][T]

    changes = {'kinetics': np.log((1 + delta_k) / (1 - delta_k)), 'thermo': 2 * delta_h}
    ratios = dict()
    for kind, number in (('kinetics', 10), ('thermo', 3)):
        largest = sorted(coefficients[kind], key=lambda i: -abs(coefficients[kind][i]))[:number]
        assert len(largest) == number
        expected = {i: np.log(delay(kind, i, 1) / delay(kind, i, -1)) / changes[kind] for i in largest}
        assert sorted(largest, key=lambda i: -abs(expected[i]))[:5] == largest[:5]
        ratios.update({(kind, i): float(coefficients[kind][i] / expected[i]) for i in largest})
    assert {key: ratio for key, ratio in ratios.items() if not abs(ratio - 1) < 0.02} == dict()


@pytest.mark.parametrize('T, P, criterion', [(1000, 1, 'max_dOHdt'), (1300, 10, 'max_dOHdt'), (1000, 1, 'max_dTdt')])
def test_delay_coefficients_are_those_of_brute_force(tmp_path, T, P, criterion):
    """
    Hydrogen, all parameters: the same ones are over the threshold by both methods, each within 10 % and with its sign.
    Most of the difference is from brute_force, which changes a rate by +5 % only.
    """
    found, expected = [_delay_coefficients(_run_delay_sa(tmp_path, method, H2_MODEL, H2_IGNITION_MIX, T, P,
                                                         idt_criterion=criterion)[0], T, P)
                       for method in ('forward', 'brute_force')]
    for kind in ('thermo', 'kinetics'):
        over = _over_threshold(expected[kind])
        assert len(over) >= 3
        assert set(_over_threshold(found[kind])) == set(over)
        assert {i: found[kind][i] for i in over} == pytest.approx({i: expected[kind][i] for i in over}, rel=0.1)


@pytest.mark.parametrize('T, P, criterion', [(1000, 10, 'max_dOHdt'), (1300, 10, 'max_dOHdt'), (1600, 10, 'max_dOHdt'),
                                             (1900, 1, 'max_dOHdt'), (1600, 10, 'max_dTdt')])
def test_delay_moves_as_the_largest_coefficients_say(tmp_path, T, P, criterion):
    """Methane: the largest coefficients agree with the delays of changed models."""
    adapter, _ = _run_delay_sa(tmp_path, 'forward', CH4_MODEL, CH4_MIX, T, P, idt_criterion=criterion)
    _assert_delay_moves_so(_delay_coefficients(adapter, T, P), adapter, T, P)


def test_delay_coefficients_of_both_methods_give_the_same_choice(tmp_path):
    """
    Hydrogen at 1000 K: T3 takes the same species and reactions from the coefficients of both methods. The model has no
    species dictionary, so numbered stand-ins take the place of its species and reactions, and each may be refined.
    """
    chosen = dict()
    for method in ('forward', 'brute_force'):
        t3 = _make_t3(tmp_path / method, H2_MODEL, H2_IGNITION_MIX, idt_sa_method=method, max_sa_workers=1)
        adapter = _make_adapter(t3, method='CanteraIDT')
        adapter.simulate()
        t3.sa_dict_idt = adapter.get_sa_coefficients()
        t3.rmg_species = [SimpleNamespace(index=i) for i in range(adapter.num_ct_species)]
        t3.rmg_reactions = [SimpleNamespace(index=i, r_species=[], p_species=[])
                            for i in range(adapter.num_ct_reactions)]
        with mock.patch.object(t3, 'species_requires_refinement', return_value=True), \
                mock.patch.object(t3, 'reaction_requires_refinement', return_value=True), \
                mock.patch.object(t3, 'add_species', side_effect=lambda species, reasons: species.index), \
                mock.patch.object(t3, 'add_reaction', side_effect=lambda reaction, reasons: reaction.index):
            chosen[method] = [set(keys) for keys in t3.determine_params_based_on_sa_idt()]
    assert all(chosen['brute_force'])
    assert chosen['forward'] == chosen['brute_force']


def test_delay_coefficients_by_a_slow_temperature_rise(tmp_path):
    """
    Methane in 97 % N2 at 2200 K, by the temperature: d ln(T) / d ln(t) is 0.12 only. A reference calculation, with
    tight tolerances, short steps and each rate changed up and down, has 22 reactions over the threshold.
    """
    mix = {'methane(1)': 0.01, 'O2(2)': 0.02, 'N2': 0.97}
    adapter, reactor = _run_delay_sa(tmp_path, 'forward', CH4_MODEL, mix, 2200, 2, idt_criterion='max_dTdt')
    kinetics = _delay_coefficients(adapter, 2200, 2)['kinetics']
    over = _over_threshold(kinetics)
    assert 20 <= len(over) <= 24
    assert over[0] == 42 and -0.40 <= kinetics[42] <= -0.35
    (point,) = reactor['points']
    assert point['observable_slope'] == pytest.approx(0.12, abs=0.005)


def _slopes(*slopes):
    """Give these slopes to the igniting points, in the order of their runs. ``None`` leaves a point its real slope."""
    return mock.patch.object(cantera_idt, 'log_slope', wraps=cantera_idt.log_slope,
                             side_effect=[mock.DEFAULT if slope is None else slope for slope in slopes])


def _t3_log_lines(tmp_path, level):
    """The lines of t3.log that begin a message of the level, 'WARNING' or 'ERROR', for a T3 made in ``tmp_path``."""
    lines = (tmp_path / 'project' / 't3.log').read_text().splitlines()
    return [line for line in lines if line.startswith(f'{level}: ')]


@pytest.mark.parametrize('slope', [0.05, -0.05, 0.0, float('nan'), float('inf'), float('-inf')])
def test_delay_coefficients_need_a_slope(tmp_path, slope):
    """
    At the first of three points the observable hardly changes at the ignition, or its slope is not a finite number: the
    point has its ignition time and no entry among the coefficients, not an entry without values. One warning in t3.log
    names the point, the observable and the slope. The two other points have their coefficients.
    """
    with _slopes(slope, None, None):
        adapter, reactor = _run_delay_sa(tmp_path, 'forward', H2_MODEL, H2_IGNITION_MIX, [1000, 1050, 1100], 1)
    for coefficients in (adapter.idt_sa_dict, read_yaml_file(adapter.paths['SA IDT dict'])):
        for kind in ('thermo', 'kinetics'):
            by_temperature = coefficients[kind]['IDT'][0][0][1]
            assert set(by_temperature) == {1050, 1100} and all(by_temperature.values())
    point = reactor['points'][0]
    assert point['idt'] == pytest.approx(0.378, rel=0.01) and point['refusal'] is None
    assert point['observable_slope'] == pytest.approx(slope, nan_ok=True)
    (warning,) = [line for line in _t3_log_lines(tmp_path / 'forward', 'WARNING') if 'no coefficients' in line]
    assert 'at 1 of 3 igniting points' in warning and 'OH(4)' in warning
    assert f'T=1000.0 K, P=1.0 bar, phi=None: {slope:.3g}' in warning
    assert _t3_log_lines(tmp_path / 'forward', 'ERROR') == []


@pytest.mark.parametrize('temperatures, igniting', [([1000], [1000]), ([800, 1000, 1050], [1000, 1050])])
def test_delay_without_any_coefficient_ends_t3(tmp_path, temperatures, igniting):
    """
    No igniting point has a usable slope: an error ends T3, and is in t3.log with the number of these points. The report
    with their slopes is written before. The point at 800 K does not ignite within ``max_idt``, and does not count.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, T=temperatures, idt_sa_method='forward', max_idt=0.5)
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    with _slopes(*[0.05 for _ in igniting]), pytest.raises(RuntimeError) as error:
        adapter.get_sa_coefficients()
    message = str(error.value)
    assert f'any of the {len(igniting)} igniting points' in message
    assert 'does not mean that nothing is sensitive' in message
    assert 'idt_sa_method: brute_force' in message and 'idt_criterion' in message
    assert _t3_log_lines(tmp_path, 'ERROR') == [f'ERROR: {message}']
    (reactor,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    assert [point['T'] for point in reactor['points']] == temperatures
    assert {point['T']: point['observable_slope'] for point in reactor['points'] if point['refusal'] is None} \
        == {T: 0.05 for T in igniting}


@pytest.mark.parametrize('slopes', [(0.05, None), (None, 0.05)])
def test_delay_without_coefficients_in_one_reactor_is_no_error(tmp_path, slopes):
    """Of two reactors, one has no coefficients and the other has: T3 goes on with those, and t3.log has a warning."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, idt_sa_method='forward')
    t3.rmg['reactors'].append({**t3.rmg['reactors'][0], 'T': 1050})
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    with _slopes(*slopes):
        coefficients = adapter.get_sa_coefficients()
    without, having = slopes.index(0.05), slopes.index(None)
    for kind in ('thermo', 'kinetics'):
        assert coefficients[kind]['IDT'][without] == {}
        assert coefficients[kind]['IDT'][having][0][1][(1000, 1050)[having]]
    (warning,) = [line for line in _t3_log_lines(tmp_path, 'WARNING') if 'no coefficients' in line]
    assert f'reactor {without}: no coefficients at 1 of 1 igniting points' in warning
    assert _t3_log_lines(tmp_path, 'ERROR') == []


def test_delay_slope_of_an_observable():
    """d ln(x) / d ln(t) by the tangent at a sample; no finite number for a zero value and beside a step of no time."""
    log_slope = cantera_idt.log_slope
    times = np.linspace(1, 2, 100001)
    assert log_slope(times, times ** 3, 50000) == pytest.approx(3, rel=1e-4)
    assert log_slope(times, times ** -2, 50000) == pytest.approx(-2, rel=1e-4)
    times = np.linspace(1, 2, 101)  # A fall of 5 % in each step: the difference over one step would be 2.5 % off.
    assert log_slope(times, np.exp(-5 * times), 50) == pytest.approx(-7.5, rel=1e-3)
    values = np.array([1.0, 2.0, 2.5, 3.0])
    assert not np.isfinite(log_slope(np.array([1.0, 1.2, 1.4, 1.6]), 0 * values, 1))
    assert not np.isfinite(log_slope(np.array([1.0, 1.2, 1.4, 1.6]), values - 2, 1))
    assert not np.isfinite(log_slope(np.array([1.0, 1.5, 1.5, 2.0]), values, 1))
    assert not np.isfinite(log_slope(np.array([1.0, 1.0, 1.5, 2.0]), values, 1))


@pytest.mark.parametrize('T', [830, 1000])
def test_delay_moves_as_a_falling_observable_says(tmp_path, T):
    """
    Methane under ``max_radical_dt``: the median, 809.5 K, does not ignite, so CH3OO is held. At ``T`` the ignition is
    located by OH, and CH3OO falls there. The slope is that of CH3OO, and the coefficients are those of the delay all
    the same.
    """
    adapter, reactor = _run_delay_sa(tmp_path, 'forward', CH4_MODEL, CH4_MIX, [790, 809.5, T], 10,
                                     idt_criterion='max_radical_dt')
    (point,) = [point for point in reactor['points'] if point['refusal'] is None]
    assert (point['T'], reactor['observable'], point['idt_species']) == (T, 'CH3OO(26)', 'OH(6)')
    _assert_delay_moves_so(_delay_coefficients(adapter, T, 10), adapter, T, 10)
    assert point['observable_slope'] < -1e5
    assert reactor['coefficients'] == 'd ln(IDT) / d p, by conversion from CH3OO(26) at the ignition sample'


# ---------------------------------------------------------------------------
# An ignition time of a plain reactor is one of a mixture that ignited
# ---------------------------------------------------------------------------

LATE, SMALL_RISE = 'steepest rise in the last 9 samples', 'temperature rise under 50 K'
EARLY = 'steepest rise before 1e-12 s'


def _run_plain_ignition(tmp_path, method, T, end):
    """Run H2 with the energy on at 1 bar to ``end``. Returns the result of ``get_idt_by_T()`` and the warnings of T3's log."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, T=T, time=end)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    adapter.simulate()
    return adapter.get_idt_by_T(), _log_lines(t3, 'warning', '')


@pytest.mark.parametrize('method', ['CanteraConstantUV', 'CanteraConstantHP'])
@pytest.mark.parametrize('T, end, guard, rise, left', [
    (800, 1.0, LATE, (0, 1), (0.999, 1)),  # The rise would refuse it too.
    (1000, 1e-4, SMALL_RISE, (-1, 1), (0.999, 1)),  # The steepest sample is in the first 1e-7 s, 1e-8 K under the start.
    (1000, 0.37, LATE, (60, 200), (0.5, 0.99)),
], ids=['cold', 'short', 'cut_in_the_rise'])
def test_ignition_time_of_a_plain_reactor_needs_an_ignition(tmp_path, method, T, end, guard, rise, left):
    """
    H2 that did not ignite within the run has no ignition time. One warning gives the condition, the guard that failed, the rise of
    the temperature at the steepest sample, and how much is left of the fuel.
    """
    result, warnings = _run_plain_ignition(tmp_path, method, T, end)
    assert result == {'idt': [None], 'idt_index': [None]}
    (warning,) = warnings
    assert f'T = {T} K, P = 1 bar' in warning and guard in warning
    assert [clause in warning for clause in (LATE, SMALL_RISE, EARLY)].count(True) == 1
    (rise_said, left_said, species), = re.findall(r'is (\S+) K above the start; (\S+) of (\S+) is left', warning)
    assert rise[0] < float(rise_said) < rise[1]
    assert left[0] < float(left_said) <= left[1] and species == 'H2(1)'


@pytest.mark.parametrize('method, expected', [('CanteraConstantUV', 0.37799), ('CanteraConstantHP', 0.46815)])
def test_ignition_time_of_a_plain_reactor_that_ignited(tmp_path, method, expected):
    """H2 at 1000 K ignites within 1 s: its time, and no warning."""
    result, warnings = _run_plain_ignition(tmp_path, method, 1000, 1.0)
    assert result['idt'] == [pytest.approx(expected, rel=1e-4)]
    assert result['idt_index'][0] > 0 and warnings == []


@pytest.mark.parametrize('guard, refused, accepted', [
    (LATE, {'steepest': 31}, {'steepest': 30}),
    (SMALL_RISE, {'rise': 49.9}, {'rise': 50.1}),
    (EARLY, {'time': 0.99e-12}, {'time': 1.01e-12}),
], ids=['late', 'small_rise', 'early'])
def test_ignition_time_has_one_rule_in_both_kinds_of_adapter(tmp_path, guard, refused, accepted):
    """
    A made-up trace of 40 samples that one guard alone refuses, and one that just passes it: the ignition adapters' detection by the
    temperature and the plain adapters give the same verdict on each.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, time=1e-6)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraConstantUV')
    adapter.simulate()
    time_data, (temperature_data, *_) = adapter.all_data[0][0], adapter.all_data[0][1]
    for case, clause in ((refused, guard), (accepted, None)):
        case = {'steepest': 20, 'rise': 100.0, 'time': 1e-3, **case}
        steepest = case['steepest']
        times = np.arange(1, 41) * case['time'] / (steepest + 1)
        temperatures = np.append(np.linspace(1000, 1000 + case['rise'], steepest + 1), np.full(39 - steepest, 2500.0))
        history = ct.SolutionArray(ct.Solution(H2_MODEL), len(times), extra={'t': times})
        history.TP = temperatures, 1e5
        detection = find_idt_index(history, criterion='max_dTdt')
        time_data.data, temperature_data.data = times, temperatures
        t3.logger.reset_mock()
        result, warnings = adapter.get_idt_by_T(), _log_lines(t3, 'warning', '')
        if clause is None:
            assert detection.refusal is None and detection.index == steepest
            assert result == {'idt': [times[steepest + 1]], 'idt_index': [steepest]} and warnings == []
        else:
            assert detection.refusal.value == clause
            assert result == {'idt': [None], 'idt_index': [None]}
            assert len(warnings) == 1 and clause in warnings[0]


# ---------------------------------------------------------------------------
# The absolute tolerance of an ignition run
# ---------------------------------------------------------------------------

IGNITION_METHODS = ['CanteraConstantUV', 'CanteraConstantHP', 'CanteraIDT', 'CanteraRCM']


@pytest.mark.parametrize('method', IGNITION_METHODS)
@pytest.mark.parametrize('given, expected', [(1e-16, 1e-20), (1e-12, 1e-20), (1e-24, 1e-24)])
def test_ignition_time_has_a_tight_tolerance(tmp_path, networks, method, given, expected):
    """
    The solver gets 1e-20, or the user's tolerance if it is tighter. If it is not the user's, one line in the log gives both, right after
    the line that starts the run.
    """
    mix = H2_IGNITION_MIX if method in ('CanteraIDT', 'CanteraRCM') else H2_MIX
    t3 = _make_t3(tmp_path, H2_MODEL, mix, time=1e-6, max_idt=1e-6)
    t3.rmg['model']['atol'] = given
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    adapter.simulate()
    assert [network.atol for network in networks] == [expected]
    lines = [line for line in _log_lines(t3, 'info', '') if not line.startswith('The mixture of this simulation')]
    start, *others = lines[-2 if given != expected else -1:]
    assert start.startswith('Running a simulation') and method in start
    assert [f'atol = {expected:g}' in line and f'{given:g}' in line for line in others] == [True] * (given != expected)
    assert len(_log_lines(t3, 'info', 'atol')) == len(others)


def _run_ignition_adapter(tmp_path, kind, atol=None):
    """
    One run of the ignition adapter of the given kind, for a mixture that ignites, at its own tolerance or at ``atol``. Returns the
    adapter and what the run returned.
    """
    if kind in ('volume history', 'experimental point'):
        adapter = make_experiment_adapter()
        adapter.logger = mock.MagicMock()
        adapter.atol = atol or adapter.atol
        point = _rcm_history_point() if kind == 'volume history' else _point()
        (record,) = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})['points']
        return adapter, record
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, idt_sa_method='brute_force', max_sa_workers=1, idt_sa_top_rop_reactions=2,
                  idt_sa_top_rop_species=1)
    t3.rmg['model']['atol'] = atol or t3.rmg['model']['atol']
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    infile = t3.paths['cantera annotated']
    if kind == 'prescan':
        return adapter, adapter._prescan_radical(infile=infile, T=1000.0, P=1.0, X=H2_IGNITION_MIX)
    if kind == 'forward':
        return adapter, adapter._simulate_idt_forward_sa(r=0, t=1000.0, p=1.0, x=H2_IGNITION_MIX, phi=None, infile=infile)
    adapter.simulate()
    return adapter, adapter.get_sa_coefficients() if kind == 'brute force' else adapter.reactor_idt_dict


@pytest.mark.parametrize('kind, n_networks', [('plain', 1), ('prescan', 1), ('forward', 1), ('brute force', 4),
                                              ('volume history', 2), ('experimental point', 1)])
def test_ignition_time_has_one_tolerance_in_every_kind_of_run(tmp_path, networks, kind, n_networks):
    """Each run of the ignition adapter has 1e-20: brute force runs the point, two reactions and one species in this process."""
    _run_ignition_adapter(tmp_path, kind)
    assert [network.atol for network in networks] == [1e-20] * n_networks


@pytest.mark.parametrize('method', ['CanteraConstantTP', 'CanteraPFR', 'CanteraPFRTProfile', 'CanteraJSR'])
def test_ignition_time_tolerance_is_not_that_of_a_given_temperature(tmp_path, networks, method):
    """A reactor at a given temperature has the user's tolerance, here the default."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, time=1e-3)
    t3.logger = mock.MagicMock()
    _make_adapter(t3, method=method).simulate()
    assert networks and {network.atol for network in networks} == {1e-16}
    assert _log_lines(t3, 'info', 'atol') == []


# ---------------------------------------------------------------------------
# A second try after an error of the solver
# ---------------------------------------------------------------------------

SOLVER_TEXT = 'CVodes error encountered. Error code: -4'


class StoppingNetwork(REAL_NETWORK):
    """A real network. If it has a ``limit``, its solver ends with an error after 300 calls if its ``atol`` is above that limit."""
    def __init__(self, reactors):
        super().__init__(reactors)
        self.calls, self.limit = 0, None

    def _count(self):
        self.calls += 1
        if self.limit is not None and self.calls > 300 and self.atol > self.limit:
            raise ct.CanteraError(SOLVER_TEXT)

    def step(self):
        self._count()
        return super().step()

    def advance(self, time):
        self._count()
        super().advance(time)


@contextmanager
def _stopping_networks(limit, only=None):
    """
    Each network that is made stops at an ``atol`` above ``limit``, or only those with the given places in the order. 1e-21 stops a
    first try alone, 1e-23 stops the second one too. Yields the list of the networks.
    """
    made = list()

    def make(reactors):
        network = StoppingNetwork(reactors)
        if only is None or len(made) in only:
            network.limit = limit
        made.append(network)
        return network

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        yield made


def _assert_names_the_tries(line, T=1000, P=1):
    """A line of the log, or an error, gives the condition and both tolerances."""
    assert re.search(rf'T ?= ?{T}(\.0)? K, P ?= ?{P}(\.0)? bar', line), line
    assert 'atol = 1e-20' in line and 'atol = 1e-22' in line, line


def _ignition_time(tmp_path, method, atol=1e-16):
    """The ignition time of H2 at 1000 K and 1 bar by one adapter. Returns the T3 object, the time, and the record of second tries."""
    is_ignition = method in ('CanteraIDT', 'CanteraRCM')
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX if is_ignition else H2_MIX, time=0.5)
    t3.rmg['model']['atol'] = atol
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    adapter.simulate()
    if is_ignition:
        return t3, adapter.reactor_idt_dict[0][0][1.0][1000.0], read_yaml_file(adapter.refused_points_path).get('second_tries')
    return t3, adapter.get_idt_by_T()['idt'][0], getattr(adapter, 'second_tries', None)


@pytest.mark.parametrize('method, expected', [('CanteraConstantUV', 0.37799), ('CanteraConstantHP', 0.46815),
                                              ('CanteraIDT', 0.37799), ('CanteraRCM', 0.46815)])
def test_ignition_time_of_a_second_try(tmp_path, method, expected):
    """
    The solver stops at 1e-20: the time is bit for bit that of a run at 1e-22, with one warning, and the record of the results has the
    point with the tolerance of its second try.
    """
    _, at_1e_22, _ = _ignition_time(tmp_path / 'plain', method, atol=1e-22)
    assert at_1e_22 == pytest.approx(expected, rel=1e-3)
    with _stopping_networks(1e-21) as made:
        t3, time, second_tries = _ignition_time(tmp_path / 'stopped', method)
    assert [network.atol for network in made] == [1e-20, 1e-22]
    assert time == at_1e_22
    (warning,) = _log_lines(t3, 'warning', '')
    _assert_names_the_tries(warning)
    assert second_tries == ({0: 1e-22} if method in ('CanteraConstantUV', 'CanteraConstantHP') else
                            [{'reactor': 0, 'T': 1000.0, 'P': 1.0, 'phi': 0, 'second_try_atol': 1e-22}])


def _forward_report(tmp_path, atol=1e-16, **sensitivity):
    """
    T3's forward SA of one H2 point after ``simulate()``. Returns the T3 object, all coefficients, the record of the run without
    sensitivities, and the one of the run with them.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, idt_sa_method='forward', **sensitivity)
    t3.rmg['model']['atol'] = atol
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.get_sa_coefficients()
    (reactor,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    return t3, read_yaml_file(adapter.paths['SA IDT dict']), read_yaml_file(adapter.refused_points_path), reactor


@pytest.mark.parametrize('criterion, stopped, place', [('max_dOHdt', 0, 'nominal'), ('max_dOHdt', 1, 'forward'),
                                                       ('max_radical_dt', 1, 'prescan'), ('max_radical_dt', 2, 'forward')])
def test_ignition_time_sensitivities_of_a_second_try(tmp_path, criterion, stopped, place):
    """
    The solver stops at 1e-20 in one of the runs of a forward SA: the one without sensitivities, the one that picks the radical, or
    the one with sensitivities. The time and all coefficients are bit for bit those of a run at the tolerance that the run with
    sensitivities had at last. One warning, and the record of this run alone names the second try.
    """
    atol = 1e-22 if place == 'forward' else 1e-20
    _, expected, _, expected_reactor = _forward_report(tmp_path / 'plain', atol=atol, idt_criterion=criterion)
    with _stopping_networks(1e-21, only={stopped}) as made:
        t3, coefficients, nominal, reactor = _forward_report(tmp_path / 'stopped', idt_criterion=criterion)
    assert [network.atol for network in made] == [1e-22 if i == stopped + 1 else 1e-20 for i in range(len(made))]
    assert made[-1].n_sensitivity_params and made[-1].atol == atol
    assert coefficients == expected and len(coefficients['kinetics']['IDT'][0][0][1.0][1000.0]) > 10
    (point,), (expected_point,) = reactor['points'], expected_reactor['points']
    assert point['idt'] == expected_point['idt'] == pytest.approx(0.37799, rel=1e-3)
    assert reactor['observable'] == expected_reactor['observable']
    (warning,) = _log_lines(t3, 'warning', '')
    _assert_names_the_tries(warning)
    said = {'nominal': [entry['second_try_atol'] for entry in nominal.get('second_tries', [])],
            'prescan': [reactor[key] for key in reactor if key == 'prescan_second_try_atol'],
            'forward': [point[key] for key in point if key == 'second_try_atol']}
    assert said == {**dict.fromkeys(said, []), place: [1e-22]}


@pytest.mark.parametrize('kind, stopped, T, P', [('experimental point', 0, 1200, 10), ('volume history', 0, 1100, 2),
                                                 ('volume history', 1, 1100, 2)])
def test_ignition_time_of_an_experiment_with_a_second_try(tmp_path, kind, stopped, T, P):
    """
    The solver stops at 1e-20 in the run of an experimental point, or in one of the two runs of a point with a volume history, with
    chemistry and without: the result is bit for bit that of a run at 1e-22, or at 1e-20 where the one with chemistry did not stop,
    and the record of the point has the tolerance of the second try.
    """
    _, expected = _run_ignition_adapter(tmp_path, kind, atol=1e-20 if stopped else 1e-22)
    assert expected['refusal'] is None
    with _stopping_networks(1e-21, only={stopped}) as made:
        adapter, record = _run_ignition_adapter(tmp_path, kind)
    assert [network.atol for network in made] == [1e-22 if i == stopped + 1 else 1e-20 for i in range(len(made))]
    assert record == {**expected, 'second_try_atol': 1e-22}
    (warning,) = _log_lines(adapter, 'warning', '')
    _assert_names_the_tries(warning, T, P)


def test_ignition_time_of_a_plain_reactor_with_sensitivities_and_a_second_try(tmp_path):
    """H2 at constant volume with coefficients of H: all samples and all coefficients are bit for bit those of a run at 1e-22."""
    results = list()
    for atol, networks in ((1e-22, nullcontext()), (1e-16, _stopping_networks(1e-21))):
        t3 = _make_t3(tmp_path / str(atol), H2_MODEL, H2_MIX, ['H'], time=0.38)
        t3.rmg['model']['atol'] = atol
        t3.logger = mock.MagicMock()
        adapter = _make_adapter(t3, ['H'], method='CanteraConstantUV')
        with networks:
            adapter.simulate()
        results.append((adapter.get_idt_by_T(), adapter.get_sa_coefficients()))
    (expected_idt, expected), (idt, found) = results
    assert idt == expected_idt and idt['idt'][0] == pytest.approx(0.37799, rel=1e-3)
    np.testing.assert_array_equal(found['time'][0], expected['time'][0])
    for section in ('kinetics', 'thermo'):
        assert len(found[section][0]['H(3)']) == len(expected[section][0]['H(3)']) > 5
        for parameter, series in expected[section][0]['H(3)'].items():
            np.testing.assert_array_equal(found[section][0]['H(3)'][parameter], series)
    assert adapter.second_tries == {0: 1e-22}
    (warning,) = _log_lines(t3, 'warning', '')
    _assert_names_the_tries(warning)


def test_ignition_time_sensitivities_by_brute_force_with_a_second_try(tmp_path):
    """
    The solver stops at 1e-20 in the run of one changed reaction: its coefficient is there, the report names the reaction, and T3's
    log has one warning with the number of such runs.
    """
    with _stopping_networks(1e-21, only={2}) as made:  # The point itself, a species, this reaction, and another one.
        adapter, coefficients = _run_ignition_adapter(tmp_path, 'brute force')
    assert [network.atol for network in made] == [1e-20, 1e-20, 1e-20, 1e-22, 1e-20]
    (chosen,) = adapter.sa_selection.values()
    reaction = min(chosen['kinetics'])
    assert coefficients['kinetics']['IDT'][0][0][1.0][1000.0].keys() == set(chosen['kinetics'])
    report = read_yaml_file(adapter.paths['SA IDT report'])
    assert report['tasks']['failed'] == report['tasks']['retried'] == 0
    assert report['second_tries'] == {'runs': 1, 'second_try_atol': 1e-22, 'parameters': [
        {'kind': 'kinetics', 'index': reaction, 'parameter': adapter.model.reaction(reaction).equation, 'runs': 1}]}
    (warning,) = _log_lines(adapter, 'warning', '')
    assert warning.startswith('1 ') and 'atol = 1e-20' in warning and 'atol = 1e-22' in warning
    assert 'second_tries' not in read_yaml_file(adapter.refused_points_path)


@pytest.mark.parametrize('method', ['CanteraConstantUV', 'CanteraIDT'])
def test_ignition_time_of_two_stops_is_an_error(tmp_path, method):
    """
    The solver stops at 1e-20 and at 1e-22 in the second of three conditions: one error with the condition, both tolerances and the
    solver's text. It is in the log too, and there are no results, also not of the first condition.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX if method == 'CanteraIDT' else H2_MIX, T=[1100, 1000, 1050], time=0.5)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    with _stopping_networks(1e-23, only={1, 2}) as made, pytest.raises(ct.CanteraError) as error:
        adapter.simulate()
    message = str(error.value)
    _assert_names_the_tries(message)
    assert SOLVER_TEXT in message and str(error.value.__cause__) == SOLVER_TEXT
    assert type(error.value) is cantera_network.SolverStoppedError
    assert [network.atol for network in made] == [1e-20, 1e-20, 1e-22]
    assert _log_lines(t3, 'error', '') == [message]
    if method == 'CanteraIDT':
        assert adapter.reactor_idt_dict is None and adapter.detections == dict()
        assert not os.path.exists(adapter.refused_points_path)
    else:
        assert adapter.all_data == [] and adapter.get_idt_by_T() == {'idt': [], 'idt_index': []}
        assert adapter.second_tries == dict()


def test_ignition_time_of_an_experiment_with_two_stops_is_refused(tmp_path):
    """The solver stops in both runs of one experimental point: this point is refused with the message, the next one is compared."""
    adapter = make_experiment_adapter()
    adapter.logger = mock.MagicMock()
    with _stopping_networks(1e-23, only={0, 1}):
        result = adapter._compare_versioned_experiment({'version': 1, 'points': [_point(), _point()]})
    stopped, good = result['points']
    assert stopped['idt_sim'] is None and stopped['refusal']['reason'] == 'simulation failed'
    _assert_names_the_tries(stopped['refusal']['detail'], T=1200, P=10)
    assert SOLVER_TEXT in stopped['refusal']['detail']
    assert good['refusal'] is None and good['idt_sim'] == pytest.approx(2.62e-3, rel=0.01)
    assert result['refusals_by_reason'] == {'simulation failed': 1}


@pytest.mark.parametrize('method', ['CanteraConstantUV', 'CanteraIDT'])
def test_ignition_time_of_an_unknown_species_has_no_second_try(tmp_path, networks, method):
    """
    A mixture that names a species that is not in the model: an error with its name, and nothing runs again. For an
    ignition T3 looks the species up itself, so the error is T3's; at constant volume it is Cantera's own.
    """
    expected, text = ct.CanteraError, 'nope'
    if method == 'CanteraIDT':
        expected, text = ValueError, "Species 'nope' not found in the Cantera model"
    mix = {'H2(1)': 0.67, 'nope': 0.33}
    t3 = _make_t3(tmp_path, H2_MODEL, mix if method == 'CanteraIDT' else H2_MIX)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    if method == 'CanteraConstantUV':
        adapter.generate_conditions(['IdealGasReactor'], ([1], 's'), [mix], ([1000], 'K'), ([1e5], 'Pa'))
    with pytest.raises(expected, match=text) as error:
        adapter.simulate()
    assert type(error.value) is expected
    assert len(networks) <= 1 and _log_lines(t3, 'warning', '') == _log_lines(t3, 'error', '') == []


@pytest.mark.parametrize('method', ['CanteraConstantUV', 'CanteraIDT'])
def test_ignition_time_of_a_standing_run_has_no_second_try(tmp_path, method):
    """
    A run with sensitivities that stands still ends with the error that says so. The ignition adapter does not run it
    again; the plain reactor does once, at a looser tolerance of the coefficients.
    """
    is_ignition = method == 'CanteraIDT'
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX if is_ignition else H2_MIX, [] if is_ignition else ['H'], idt_sa_method='forward')
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, [] if is_ignition else ['H'], method=method)
    adapter.reactor_idt_dict = {0: {0: {1.0: {1000.0: 0.378}}}}
    made = list()
    with mock.patch.object(ct, 'ReactorNet', side_effect=lambda reactors: made.append(StandingNetwork(reactors)) or made[-1]):
        with pytest.raises(cantera_network.SolverStalledError):
            adapter.get_sa_coefficients() if is_ignition else adapter.simulate()
    assert len(made) == (1 if is_ignition else 2) and len(_log_lines(t3, 'warning', '')) == len(made) - 1


@pytest.mark.parametrize('kind', ['CanteraConstantUV', 'CanteraConstantHP', 'forward', 'brute force', 'volume history',
                                  'experimental point'])
def test_ignition_time_without_a_stop_says_nothing_of_a_second_try(tmp_path, kind):
    """No stop: no file and no record speaks of a second try, and there is no warning."""
    if kind == 'forward':
        logger_owner, *record = _forward_report(tmp_path, idt_criterion='max_radical_dt')
    elif kind in IGNITION_METHODS:
        logger_owner, *record = _ignition_time(tmp_path, kind)
        second_tries = record.pop()
        assert not second_tries
    else:
        logger_owner, record = _run_ignition_adapter(tmp_path, kind)
    assert 'second_tr' not in repr(record)
    written = [path for path in tmp_path.rglob('*.yaml') if path.name in ('idt_refused_points.yaml', 'sa_idt_report.yaml')]
    assert len(written) == (2 if kind in ('forward', 'brute force') else 0)
    assert all('second_tr' not in path.read_text() for path in written)
    assert _log_lines(logger_owner, 'warning', '') == []


# ---------------------------------------------------------------------------
# A run without sensitivities that stands still
# ---------------------------------------------------------------------------

class NeverLeavesItsStart(StandingNetwork):
    """A network whose time stays at the start of the run. It ends the run by itself after 5000 steps too."""
    def _stands(self):
        return True


@contextmanager
def _standing_networks(only=None, kind=StandingNetwork):
    """Each network that is made stands still, or only those with the given places in the order. Yields the networks."""
    made = list()

    def make(reactors):
        made.append(kind(reactors) if only is None or len(made) in only else REAL_NETWORK(reactors))
        return made[-1]

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        yield made


def _h2_adapter(tmp_path, method, T=1000):
    """H2 at 1 bar for 0.5 s. Returns the T3 object, whose logger is a mock, and the adapter."""
    mix = H2_IGNITION_MIX if method in ('CanteraIDT', 'CanteraRCM') else H2_MIX
    t3 = _make_t3(tmp_path, H2_MODEL, mix, T=T, time=0.5)
    t3.logger = mock.MagicMock()
    return t3, _make_adapter(t3, method=method)


@pytest.mark.parametrize('kind', [StandingNetwork, NeverLeavesItsStart])
@pytest.mark.parametrize('method', IGNITION_METHODS)
def test_loops_a_run_with_the_energy_on_that_stands_still_twice(tmp_path, method, kind):
    """Both tries stand still, after 50 steps or from the start: one warning, and one error, which is in the log too."""
    t3, adapter = _h2_adapter(tmp_path, method)
    with _standing_networks(kind=kind) as made, pytest.raises(ct.CanteraError) as error:
        adapter.simulate()
    assert type(error.value) is cantera_network.SolverStoppedError
    assert [network.atol for network in made] == [1e-20, 1e-22]
    assert all(network.steps <= 600 for network in made)
    message = str(error.value)
    _assert_names_the_tries(message)
    assert 'stood still' in message and 'stopped with an error' not in message
    assert f'stands still at t = {made[1].time:.10g} s' in message and f'after {made[1].steps} solver steps' in message
    assert _log_lines(t3, 'error', '') == [message]
    (warning,) = _log_lines(t3, 'warning', '')
    assert 'stood still' in warning and 'stopped with an error' not in warning


def test_loops_a_run_that_stands_still_and_then_stops(tmp_path):
    """The two tries end in two ways, and the error has both, each with its own tolerance."""
    _, adapter = _h2_adapter(tmp_path, 'CanteraIDT')

    def make(reactors):
        made.append(StoppingNetwork(reactors) if made else StandingNetwork(reactors))
        if len(made) == 2:
            made[1].limit = 1e-23
        return made[-1]

    made = list()
    with mock.patch.object(ct, 'ReactorNet', side_effect=make), pytest.raises(ct.CanteraError) as error:
        adapter.simulate()
    message = str(error.value)
    assert re.search('stood still .* atol = 1e-20.* stopped with an error with atol = 1e-22', message), message
    assert SOLVER_TEXT in message and 'again' not in message


@pytest.mark.parametrize('method', ['CanteraConstantTP', 'CanteraJSR'])
def test_loops_a_run_at_a_given_temperature_that_stands_still(tmp_path, method):
    """There is no second try at a given temperature: one error, in the log with the condition, and no results."""
    t3, adapter = _h2_adapter(tmp_path, method)
    with _standing_networks() as made, pytest.raises(ct.CanteraError) as error:
        adapter.simulate()
    (network,) = made
    assert network.steps <= 600
    message = str(error.value)
    assert f'stands still at t = {network.time:.10g} s, T = 1000.00 K, P = 1 bar' in message
    assert f'after {network.steps} solver steps' in message
    (line,) = _log_lines(t3, 'error', '')
    assert message in line and 'T = 1000 K, P = 1 bar' in line
    assert _log_lines(t3, 'warning', '') == [] and adapter.all_data == []


def test_loops_the_half_life_of_a_run_that_stands_still(tmp_path):
    """The loop of the half-life has the same end."""
    _, adapter = _h2_adapter(tmp_path, 'CanteraConstantTP')
    with _standing_networks() as made, pytest.raises(ct.CanteraError, match='stands still'):
        adapter.get_t50('H2(1)')
    assert [network.steps <= 600 for network in made] == [True]


def test_loops_the_stirred_reactor_of_a_flux_diagram_that_stands_still():
    """The stirred reactor of the flux diagrams has a loop of its own, with the same end."""
    gas = ct.Solution(H2_MODEL)
    with _standing_networks() as made, pytest.raises(ct.CanteraError, match='stands still .* T = 1000.00 K, P = 1 bar'):
        run_jsr(gas=gas, times=[0.5], composition=H2_IGNITION_MIX, T=1000, P=1)
    assert [network.steps <= 600 for network in made] == [True]


@pytest.mark.parametrize('method', ['CanteraConstantUV', 'CanteraIDT'])
def test_loops_the_second_try_of_a_run_that_stood_still(tmp_path, method):
    """The first try stands still, the second one does not: the time is bit for bit that of a run at 1e-22."""
    _, at_1e_22, _ = _ignition_time(tmp_path / 'plain', method, atol=1e-22)
    with _standing_networks(only={0}) as made:
        t3, time, second_tries = _ignition_time(tmp_path / 'stood', method)
    assert [network.atol for network in made] == [1e-20, 1e-22] and made[0].steps <= 600
    assert time == at_1e_22 == pytest.approx(0.37799, rel=1e-3)
    assert len(second_tries) == 1
    (warning,) = _log_lines(t3, 'warning', '')
    _assert_names_the_tries(warning)
    assert 'stood still' in warning


def test_loops_the_run_that_picks_the_radical(tmp_path):
    """The run that picks the radical gets its second try too, and picks what a run at 1e-22 picks."""
    _, expected = _run_ignition_adapter(tmp_path / 'plain', 'prescan', atol=1e-22)
    with _standing_networks(only={0}) as made:
        adapter, radical = _run_ignition_adapter(tmp_path / 'stood', 'prescan')
    assert [network.atol for network in made] == [1e-20, 1e-22] and made[0].steps <= 600
    assert expected is not None
    assert radical == expected
    assert adapter.prescan_second_try_atol == 1e-22
    (warning,) = _log_lines(adapter, 'warning', '')
    assert 'stood still' in warning


def _volume_history_from(start):
    """The experimental point with a volume history, on a time axis that begins at ``start`` seconds."""
    point = _rcm_history_point()
    point['volume_history']['time'] = {'values': [start + t for t in (0.0, 1e-3, 2e-3, 20e-3)], 'units': 's'}
    point['ignition_definition'] = {'target': 'temperature', 'type': 'd/dt max'}
    return point


@pytest.mark.parametrize('start', [0.0, -0.05])
def test_loops_a_volume_history_that_stands_still(start):
    """Both tries stand still, also on an axis before zero: this point is refused with the reason, the next compared."""
    adapter = make_experiment_adapter()
    adapter.logger = mock.MagicMock()
    points = [_volume_history_from(start), _point()]
    with _standing_networks(only={0, 1}) as made:
        result = adapter._compare_versioned_experiment({'version': 1, 'points': points})
    stood, good = result['points']
    assert made[0].steps <= 600 and made[1].steps <= 600
    assert stood['refusal']['reason'] == 'simulation failed' and 'stood still' in stood['refusal']['detail']
    _assert_names_the_tries(stood['refusal']['detail'], T=1100, P=2)
    assert good['refusal'] is None and good['idt_sim'] == pytest.approx(2.62e-3, rel=0.01)


@pytest.mark.parametrize('start', [-0.05, 0.5])
def test_loops_the_start_of_the_time_axis_of_a_volume_history(start):
    """The time axis of a good history can begin anywhere: the same time after the compression, in one try."""
    found = list()
    for first in (0.0, start):
        adapter = make_experiment_adapter()
        adapter.logger = mock.MagicMock()
        result = adapter._compare_versioned_experiment({'version': 1, 'points': [_volume_history_from(first)]})
        (record,) = result['points']
        assert record['refusal'] is None, record['refusal']
        assert _log_lines(adapter, 'warning', '') == []
        found.append(record['idt_sim'])
    assert found[0] == pytest.approx(found[1], rel=1e-3)


def test_loops_a_run_with_sensitivities_that_never_leaves_its_start():
    """By the guard alone: before its first step a network has no coefficients that an adapter could read."""
    logger = mock.MagicMock()
    for steps, stands in ((500, False), (501, True)):
        with pytest.raises(cantera_network.SolverStalledError, match='at t = 0 s') if stands else nullcontext():
            cantera_network.check_solver_progress([0.0] * steps, [1000.0] * steps, pressure=1e5, sa_atol=1e-16,
                                                  logger=logger)
        assert logger.error.call_count == stands


# ---------------------------------------------------------------------------
# What stays after a run that failed
# ---------------------------------------------------------------------------

def test_loops_a_longer_run_that_stops_twice_is_no_error_of_t3(tmp_path):
    """The point has its time, and the next longer run gives a better one: a warning says that T3 goes on, no error."""
    t3 = _make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=1300, P=10, max_idt=3e-4)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    with _stopping_networks(1e-23, only={1, 2}):
        adapter.simulate()
    assert adapter.reactor_idt_dict[0][0][10][1300] == pytest.approx(7.2396e-4, rel=1e-3)
    assert _log_lines(t3, 'error', '') == []
    (line,) = _log_lines(t3, 'warning', SOLVER_TEXT)
    assert 'T3 goes on' in line
    _assert_names_the_tries(line, T=1300, P=10)


@pytest.mark.parametrize('make_point, stopped, T, P', [
    (_point, {0, 1}, 1200, 10), (_rcm_history_point, {0, 1}, 1100, 2), (_rcm_history_point, {1, 2}, 1100, 2),
], ids=['plain', 'volume_history', 'volume_history_without_chemistry'])
def test_loops_an_experiment_that_stops_twice_is_no_error_of_t3(make_point, stopped, T, P):
    """This point is refused and the next one is compared: a warning says that T3 goes on, and no error."""
    adapter = make_experiment_adapter()
    adapter.logger = mock.MagicMock()
    with _stopping_networks(1e-23, only=stopped):
        result = adapter._compare_versioned_experiment({'version': 1, 'points': [make_point(), _point()]})
    assert [entry['refusal'] is None for entry in result['points']] == [False, True]
    assert _log_lines(adapter, 'error', '') == []
    (line,) = _log_lines(adapter, 'warning', SOLVER_TEXT)
    assert 'T3 goes on' in line
    _assert_names_the_tries(line, T=T, P=P)


@pytest.mark.parametrize('method, way', [('CanteraPFRTProfile', None), ('CanteraPFR', 'chain'),
                                         ('CanteraPFR', 'lagrangian')])
def test_loops_a_plug_flow_run_that_fails_keeps_no_results(tmp_path, monkeypatch, method, way):
    """
    The solver ends the second of three conditions with an error: there are no results, also not of the first one, nor
    of the run before, which came to its end.
    """
    monkeypatch.setattr(cantera_pfr, 'METHOD', way)
    _, adapter = _h2_adapter(tmp_path, method, T=[1000, 1050, 1100])
    adapter.simulate()
    assert len(adapter.all_data) == len(adapter.distance_data) == len(adapter.conditions) == 3
    made = list()

    class FailsInTheSecondCondition(REAL_NETWORK):
        def __init__(self, reactors):
            super().__init__(reactors)
            made.append(self)

        def advance(self, *args, **kwargs):
            if len(made) == 2:
                raise ct.CanteraError(SOLVER_TEXT)
            return super().advance(*args, **kwargs)

        def advance_to_steady_state(self, *args, **kwargs):
            if len(made) == 2:
                raise ct.CanteraError(SOLVER_TEXT)
            return super().advance_to_steady_state(*args, **kwargs)

    with mock.patch.object(ct, 'ReactorNet', FailsInTheSecondCondition):
        with pytest.raises(ct.CanteraError, match=SOLVER_TEXT):
            adapter.simulate()
    assert len(made) == 2
    assert adapter.all_data == [] and adapter.distance_data == []
    assert adapter.get_sa_coefficients()['time'] == []
    assert method == 'CanteraPFR' or adapter.temperature_data == []


# ---------------------------------------------------------------------------
# Rules that no other test holds
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('after, refused', [(8, True), (9, False)])
def test_loops_the_refusal_names_the_number_of_samples_of_its_rule(after, refused):
    """The steepest rise has 8 samples after it, so it is in the last 9, and is refused; with 9 after it, it is not."""
    n = 100 + after + 1
    temperatures = np.where(np.arange(n) > 100, 2500.0, 1000.0)
    index, refusal = find_steepest_heating(np.linspace(1e-6, 1e-3, n), temperatures)
    assert index == 100
    if refused:
        assert refusal.value == 'steepest rise in the last 9 samples'
    else:
        assert refusal is not Refusal.LATE_INDEX


def test_loops_the_forward_run_of_a_point_with_a_longer_run_ends_after_its_ignition(tmp_path, networks):
    """The time of this point is that of a run to ten times the end. Its run with sensitivities does not go that far."""
    t3 = _make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=1300, P=10, max_idt=3e-4, idt_sa_method='forward')
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.get_sa_coefficients()
    (forward,) = [network for network in networks if network.n_sensitivity_params]
    assert 7.2396e-4 < forward.time < 8e-4
    assert max(network.time for network in networks if network is not forward) >= 3e-3


def test_loops_a_coefficient_that_was_not_a_number_still_moves():
    """A coefficient that is a number only from 7.5 residence times on: the eighth one has it at its end alone."""
    def coefficients(time):
        rates, enthalpies = _still()
        if time < 7.5:
            rates[0, 1] = np.nan
        return rates, enthalpies

    assert _made_residence_times(coefficients) == 9


# ---------------------------------------------------------------------------
# The last sample at the requested time
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('method, observables', [('CanteraConstantTP', ['H']), ('CanteraConstantTP', []),
                                                 ('CanteraConstantHP', []), ('CanteraConstantUV', []),
                                                 ('CanteraPFR', ['H']), ('CanteraPFR', [])])
@pytest.mark.parametrize('time', [5, 0.0123])
def test_last_sample_is_at_the_requested_time(tmp_path, method, observables, time):
    """
    The last time is the requested one. All samples before it, coefficients included, are those of the solver's own steps.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, observables, time=time, atol=1e-12)
    adapter = _make_adapter(t3, observables, method)
    adapter.simulate()
    times = np.array(adapter.all_data[0][0].data)
    assert times[-1] == pytest.approx(time, rel=1e-9)
    assert np.all(np.diff(times) > 0)

    condition = adapter.conditions[0]
    adapter.reinitialize_simulation(T0=1000, P0=1e5, X0=condition.mol_frac)
    step_times, step_mole_fractions, step_coefficients = list(), list(), list()
    while adapter.cantera_simulation.time < time:
        step_times.append(adapter.cantera_simulation.step())
        step_mole_fractions.append(adapter.cantera_reactor.thermo.X)
        if observables:  # Reaction 3 alone; its row is raw, so take the same out of the adapter's results.
            step_coefficients.append(adapter.cantera_simulation.sensitivity('H(3)', 2)
                                     - _non_inert_change(adapter, step_mole_fractions[-1])[2])
    assert len(times) == len(step_times)  # The last step passes the end, and is taken back to it.
    assert step_times[-1] > time
    np.testing.assert_array_equal(times[:-1], step_times[:-1])
    mole_fractions = np.column_stack([species.data for species in adapter.all_data[0][1][2:]])
    np.testing.assert_array_equal(mole_fractions[:-1], step_mole_fractions[:-1])
    if observables:
        coefficients = adapter.get_sa_coefficients()['kinetics'][0]['H(3)'][3]
        np.testing.assert_allclose(coefficients[:-1], step_coefficients[:-1], rtol=1e-12)


def test_end_time_within_the_first_step(tmp_path):
    """A mixture in which nothing reacts: the solver's first step would pass the requested time."""
    adapter = _make_adapter(_make_t3(tmp_path, H2_MODEL, {'N2': 1.0}, time=1e-6))
    adapter.simulate()
    assert adapter.all_data[0][0].data == pytest.approx([1e-6], rel=1e-9)
    np.testing.assert_allclose(_mole_fractions(adapter).max(), 1)


def _non_inert_change(adapter, mole_fractions):
    """The sum of x_i d ln(w_i) / d ln(k) over the species that are not inert: from mass to mole fractions."""
    inert = np.isin(adapter.model.species_names, adapter.inert_list)
    return np.where(inert, 0, mole_fractions) @ adapter.cantera_simulation.sensitivities()[-adapter.num_ct_species:]


@pytest.mark.parametrize('model, mix, name', [(H2_MODEL, H2_MIX, 'H(3)'), (NH3_MODEL, NH3_MIX, 'H(24)')])
def test_last_coefficients_are_those_of_the_requested_time(tmp_path, model, mix, name):
    """Each last coefficient above 0.01 agrees to 1 % with the finite difference at the requested time."""
    t3, adapter = _run_sa(tmp_path, model, mix, ['H'], atol=1e-12)
    last = np.array([t3.sa_dict['kinetics'][0][name][j + 1][-1] for j in range(adapter.num_ct_reactions)])
    leading = np.flatnonzero(np.abs(last) > 0.01)
    assert len(leading) >= 5
    gas = load_model(t3.paths['cantera annotated'])  # With joined thermo, which moves the NH3 mole fractions by up to 1.4e-4.
    expected = _rate_differences(gas, lambda: _own_batch(gas, mix, 1000, 1, [5])[0], leading)[:, gas.species_index(name)]
    np.testing.assert_allclose(last[leading], expected, rtol=0.01, atol=1e-4)
    np.testing.assert_allclose(_mole_fractions(adapter), _own_batch(gas, mix, 1000, 1, [5])[0], rtol=1e-5, atol=1e-13)


# ---------------------------------------------------------------------------
# The reactor with a temperature profile
# ---------------------------------------------------------------------------

def _own_tube(gas, mix, temperatures, durations):
    """The mole fractions at the end of each cell of a tube at 1 bar, one row per cell. Each cell has a solver of its own."""
    _set_inlet(gas, mix, temperatures[0], 1)
    rows = list()
    for temperature, duration in zip(temperatures, durations):
        gas.TP = temperature, 1e5
        network = ct.ReactorNet([ct.IdealGasConstPressureReactor(gas, energy='off', clone=False)])
        network.rtol, network.atol, network.max_steps = 1e-11, 1e-28, 10 ** 6
        network.advance(duration)
        rows.append(gas.X)
    return np.array(rows)


@pytest.mark.parametrize('model, mix, observables, profile, T, time', [
    (NH3_MODEL, NH3_MIX, ['H(24)', 'NH2(6)'], {'temperature_profile': lambda z: 900 + 375 * z}, 900, 1),  # To 1200 K at 0.8 m.
    (NH3_MODEL, NH3_MIX, ['H(24)', 'NH2(6)'], {'T_INLET': 600, 'T_HOT': 900, 'T_OUTLET': 700}, 1000, 5),
    (H2_MODEL, H2_MIX, ['H(3)', 'HO2(6)'], {'T_INLET': 300, 'T_HOT': 900, 'T_OUTLET': 500}, 1000, 5),
], ids=['nh3_line', 'nh3_hill', 'h2_hill'])
def test_profile_reactor_gives_right_coefficients(tmp_path, model, mix, observables, profile, T, time):
    """
    With T3's defaults, each coefficient that T3 takes agrees with the finite difference in a tube of the same temperatures and cell
    times: to 1 % where T3 reads it, and to 0.5 % of its largest value in every cell. Each cell has at least one step of the solver,
    and the gas leaves the tube at the time at which it does without sensitivities. 50 cells, since a run with 200 takes longer.
    """
    labels = [name.split('(')[0] for name in observables]
    with mock.patch.multiple(cantera_pfr_t_profile, N_CELLS=50, **profile):
        t3, adapter = _run_sa(tmp_path / 'sa', model, mix, labels, method='CanteraPFRTProfile', T=T, time=time)
        _, plain = _run_sa(tmp_path / 'plain', model, mix, [], method='CanteraPFRTProfile', T=T, time=time)
    ends = np.array(t3.sa_dict['time'][0])
    durations = np.diff(ends, prepend=0)
    assert len(ends) == 50 and durations.min() > 0
    assert ends[-1] == pytest.approx(plain.all_data[0][0].data[-1], rel=1e-5)

    chosen = {name: _chosen_reactions(t3, name) for name in observables}
    assert [len(reactions) for reactions in chosen.values()] == [10, 10]
    numbers = sorted(set(chosen[observables[0]] + chosen[observables[1]]))
    gas = load_model(t3.paths['cantera annotated'])
    differences = _rate_differences(gas, lambda: _own_tube(gas, mix, adapter.temperature_data[0], durations),
                                    [number - 1 for number in numbers])
    for name, reactions in chosen.items():
        for number in reactions:
            values = t3.sa_dict['kinetics'][0][name][number]
            expected = differences[numbers.index(number), :, gas.species_index(name)]
            cell = np.abs(values).argmax()
            assert values[cell] == pytest.approx(expected[cell], rel=0.01), f'{name}, reaction {number}, cell {cell}'
            assert np.abs(values - expected).max() < 0.005 * np.abs(expected).max(), f'{name}, reaction {number}, along the tube'


def test_profile_reactor_without_sensitivities_goes_from_end_to_end(tmp_path):
    """Without sensitivities the solver goes to the end of each cell, all numbers bit for bit those of the loop of this test."""
    adapter = _make_adapter(_make_t3(tmp_path, H2_MODEL, H2_MIX), method='CanteraPFRTProfile')
    adapter.simulate()
    gas = load_model(H2_MODEL)
    _set_inlet(gas, H2_MIX, 1000, 1)
    mass_flow_rate = gas.density * (0.80 / 5) * 1e-4
    _set_inlet(gas, H2_MIX, adapter.temperature_data[0][0], 1)
    reactor = ct.IdealGasConstPressureReactor(gas, energy='off', clone=False)
    network = ct.ReactorNet([reactor])
    network.rtol, network.atol = adapter.rtol, adapter.atol
    times, mole_fractions = list(), list()
    for temperature in adapter.temperature_data[0]:
        gas.TP = temperature, 1e5
        reactor.syncState()
        network.advance(network.time + 0.80 / 200 / (mass_flow_rate / (gas.density * 1e-4)))
        times.append(network.time)
        mole_fractions.append(reactor.thermo.X)
    assert len(times) == 200
    np.testing.assert_array_equal(adapter.all_data[0][0].data, times)
    np.testing.assert_array_equal(np.column_stack([species.data for species in adapter.all_data[0][1][2:]]), mole_fractions)


class PassingNetwork:
    """
    A real ``ReactorNet`` that ends the last cell but one of a tube with one temperature as late as the step limit allows: it
    goes to just before the planned end of this cell, and from there one whole step limit on.
    """
    cells = 5

    def __init__(self, reactors):
        self.__dict__.update(network=REAL_NETWORK(reactors), limits=list())

    def __getattr__(self, name):
        return getattr(self.network, name)

    def __setattr__(self, name, value):
        setattr(self.network, name, value)
        if name == 'max_time_step':
            self.limits.append(value)  # With one temperature, the limit is the time of the cell.

    def step(self):
        """One step of the solver, but in the last cell but one the two that are said above."""
        if len(self.limits) < self.cells - 1:
            return self.network.step()
        before_the_end = sum(self.limits) - 1e-6 * self.limits[-1]
        self.network.advance(before_the_end if self.network.time < before_the_end else self.network.time + self.limits[-1])
        return self.network.time


def test_profile_reactor_whose_solver_passed_the_end_of_the_tube(tmp_path):
    """
    The gas gets lighter along the tube, so the last cell is shorter than the step limit of the cell before. If the solver passed
    the end of the tube with its last step there, the run ends where the solver stands, and does not go back in time.
    """
    with mock.patch.multiple(cantera_pfr_t_profile, N_CELLS=PassingNetwork.cells, temperature_profile=lambda z: 1400), \
            mock.patch.object(ct, 'ReactorNet', PassingNetwork):
        t3, adapter = _run_sa(tmp_path, NH3_MODEL, {'NH3': 1}, ['H'], method='CanteraPFRTProfile', T=1400, time=0.1)
    times = np.array(t3.sa_dict['time'][0])
    limits = adapter.cantera_simulation.limits
    assert len(times) == 5 and times[-1] == times[-2] == pytest.approx(sum(limits) + limits[-1], rel=1e-5)
    values = np.array(list(t3.sa_dict['kinetics'][0]['H(24)'].values()))
    assert values.shape[1] == 5 and np.isfinite(values).all()
    np.testing.assert_allclose(values[:, -1], values[:, -2], rtol=1e-12)


# ---------------------------------------------------------------------------
# The stirred reactor at its steady state
# ---------------------------------------------------------------------------

def test_solver_failure_is_not_taken_for_a_step():
    """When the solver gives up, the network has the time that it tried last. The error goes on, and nothing is tried again."""
    class FailingNetwork:
        time, max_steps, calls = 1.0, 20000, 0

        def advance(self, time):
            self.calls += 1
            self.time = 1.5
            raise ct.CanteraError('CVodes error encountered. Error code: -4')

    network = FailingNetwork()
    with pytest.raises(ct.CanteraError, match='CVodes error'):
        step_within(network, 2.0)
    assert network.calls == 1
    assert network.max_steps == 20000


@pytest.mark.parametrize('residence_time', [5, 0.5, 0.05])
def test_jsr_ends_at_its_steady_state(tmp_path, residence_time):
    """
    The last sample of the JSR is what 100 residence times give, at a whole number of residence times. The way to it is kept.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, time=residence_time)
    adapter = _make_adapter(t3, method='CanteraJSR')
    adapter.simulate()
    times = np.array(adapter.all_data[0][0].data)
    assert times[0] < 1e-3 * residence_time and np.all(np.diff(times) > 0)
    assert times[-1] / residence_time == pytest.approx(round(times[-1] / residence_time), rel=1e-9)
    assert 5 <= round(times[-1] / residence_time) <= 30

    expected, _ = _own_jsr(ct.Solution(t3.paths['cantera annotated']), H2_MIX, 1000, 1, residence_time)
    major = expected > 1e-9
    assert major.sum() == 7  # All reactive species but H.
    np.testing.assert_allclose(_mole_fractions(adapter)[major], expected[major], rtol=1e-5)


@pytest.fixture(scope='module')
def nh3_jsr(tmp_path_factory):
    """
    T3's SA of NH3 in a JSR of 0.5 s for H, and d ln(x of H) / d ln(k) of the steady state for every reaction.
    The atol is given, so that this does not depend on T3's default.
    """
    t3, adapter = _run_sa(tmp_path_factory.mktemp('nh3_jsr'), NH3_MODEL, NH3_MIX, ['H'], method='CanteraJSR', time=0.5,
                          atol=1e-12)
    gas = ct.Solution(t3.paths['cantera annotated'])
    differences = _rate_differences(gas, lambda: _own_jsr(gas, NH3_MIX, 1000, 1, 0.5, n_residence_times=30)[0],
                                    range(gas.n_reactions))
    return t3, differences[:, gas.species_index('H(24)')]


def test_jsr_coefficients_are_those_of_the_steady_state(nh3_jsr):
    """Each coefficient above 0.01, by T3 or by the finite differences, agrees with the finite difference to 1 %."""
    t3, expected = nh3_jsr
    assert [len(times) for times in t3.sa_dict['time']] == [1]
    coefficients = np.array([t3.sa_dict['kinetics'][0]['H(24)'][j + 1] for j in range(len(expected))])
    assert coefficients.shape == (len(expected), 1)
    leading = np.maximum(np.abs(coefficients[:, 0]), np.abs(expected)) > 0.01
    assert leading.sum() >= 10
    np.testing.assert_allclose(coefficients[leading, 0], expected[leading], rtol=0.01, atol=1e-4)
    assert all(series.shape == (1,) for series in t3.sa_dict['thermo'][0]['H(24)'].values())


def test_t3_takes_the_leading_reactions_of_the_steady_state(nh3_jsr):
    """What ``determine_reactions_based_on_sa()`` takes for a JSR are the ten largest coefficients of the steady state."""
    t3, expected = nh3_jsr
    chosen = _chosen_reactions(t3, 'H(24)')
    assert len(chosen) == 10
    tenth = np.sort(np.abs(expected))[-10]
    for number in chosen:  # 0.98: a tie is not a fault.
        assert abs(expected[number - 1]) >= 0.98 * tenth, f'reaction {number} is not among the ten'


def test_jsr_goes_on_until_the_coefficients_of_a_trace_stand_still(tmp_path):
    """
    NH3 at 680 K, 0.5 s, with T3's defaults: H has a mole fraction of 1e-20, and its coefficients still move long after the
    composition stands still. The ten reactions that T3 takes are the ten with the largest finite differences after 60 residence
    times, and T3's check finds no mismatch, for the reactions and for the enthalpies.
    """
    t3, adapter = _run_sa(tmp_path, NH3_MODEL, NH3_MIX, ['H'], method='CanteraJSR', T=680, time=0.5)
    chosen = _chosen_reactions(t3, 'H(24)')
    assert len(chosen) == 10
    gas = load_model(t3.paths['cantera annotated'])
    expected = _rate_differences(gas, lambda: _own_jsr(gas, NH3_MIX, 680, 1, 0.5, n_residence_times=60, atol=1e-28)[0],
                                 range(gas.n_reactions))[:, gas.species_index('H(24)')]
    tenth = np.sort(np.abs(expected))[-10]
    for number in chosen:  # 0.98: a tie is not a fault.
        assert abs(expected[number - 1]) >= 0.98 * tenth, f'reaction {number} is not among the ten'
        assert t3.sa_dict['kinetics'][0]['H(24)'][number][0] == pytest.approx(expected[number - 1], rel=0.01)
    _check(t3, adapter)
    (line,) = _log_lines(t3, 'info', 'finite differences')
    assert line.startswith('Checked 20 ') and ' 0 mismatches' in line, t3.logger.warning.call_args_list


def test_jsr_ends_at_once_where_the_coefficients_stand_still_with_the_composition(nh3_jsr):
    """NH3 at 1000 K: 15 residence times, as many as the composition alone needs."""
    t3, _ = nh3_jsr
    assert t3.sa_dict['time'][0][0] / 0.5 == pytest.approx(15, rel=1e-9)


@pytest.mark.parametrize('T', [600, 1000])
def test_jsr_does_not_wait_for_an_inert_species(tmp_path, T):
    """
    N2 and Ar are in the feed, Ne is not, and none of them reacts. With their coefficients asked for, the reactor ends when it does
    without sensitivities. At 600 K hardly anything reacts, and all their coefficients are the noise of the solver.
    """
    mix = {'H2': 0.3, 'O2': 0.15, 'N2': 0.5, 'Ar': 0.05}
    ends = list()
    for observables in ([], ['N2', 'Ar', 'Ne']):
        t3 = _make_t3(tmp_path / str(len(observables)), H2_MODEL, mix, ['Ne'], T=T, time=0.5)
        adapter = _make_adapter(t3, observables, method='CanteraJSR')
        assert sorted(adapter.sensitive_species) == sorted(observables)
        adapter.simulate()
        ends.append(adapter.all_data[0][0].data[-1])
    assert ends[1] == pytest.approx(ends[0], rel=1e-9)


def test_jsr_with_a_trace_that_does_not_settle_is_an_error(tmp_path):
    """NH3 at 660 K: NH(S) has a mole fraction of 3e-19, the noise of the solver. Here the limit is 8 residence times."""
    adapter = _make_adapter(_make_t3(tmp_path, NH3_MODEL, NH3_MIX, ['NH(S)'], T=660, time=0.5), ['NH(S)'], method='CanteraJSR')
    with mock.patch.object(cantera_network, 'STEADY_STATE_MAX_RESIDENCE_TIMES', 8), pytest.raises(NoSteadyStateError) as error:
        adapter.simulate()
    message = str(error.value)
    assert 'mole fraction of NH(S)(71), which was asked for, still moves, by ' in message and 'the limit is 0.0001' in message
    assert '8 residence times of 0.5 s' in message and 'T = 660.00 K' in message
    assert adapter.all_data == [] and adapter.get_sa_coefficients() == {'kinetics': [], 'thermo': [], 'time': []}


class MadeReactor:
    """
    A network and its phase, made up: four samples in each residence time of 1 s, at 1000 K. The mole fractions of two species
    stand still, and that of the trace C moves by ``trace`` of it in each residence time.
    """
    T, P, species_names, max_steps = 1000.0, 1e5, ['A', 'B', 'C'], 20000

    def __init__(self, trace=0.0):
        self.time, self.trace = 0.0, trace

    def advance(self, time):
        self.time = min(time, self.time + 0.25)

    @property
    def X(self):
        return np.array([0.9, 0.1, 1e-12 * (1 + self.trace * self.time)])


PER_ENTHALPY = 1 / (8314.46 * 1000)  # 1 / RT, in kmol/J.


def _made_residence_times(coefficients=None, asked=(1, 2), **kwargs):
    """
    The residence times after which ``steady_state_samples()`` ends for a ``MadeReactor``. ``coefficients`` gives the rates and the
    enthalpies at a time, one row for each asked species.
    """
    reactor = MadeReactor(**kwargs)
    for _ in cantera_network.steady_state_samples(network=reactor, phase=reactor, residence_time=1.0, asked_species=asked,
                                                  get_coefficients=coefficients and (lambda: coefficients(reactor.time))):
        pass
    return reactor.time


def _still(time=None):
    """Coefficients that stand still: those of the first species are large, those of the second one small."""
    return np.array([[1000.0, 1.0, 0.0], [2.0, 0.5, 0.0]]), PER_ENTHALPY * np.array([[1000.0, 1.0], [2.0, 0.5]])


@pytest.mark.parametrize('kind, unit', [(0, 1.0), (1, PER_ENTHALPY)])
@pytest.mark.parametrize('largest, step', [(2.0, 2e-3), (0.01, 1e-5), (1e-9, 1e-5)])
@pytest.mark.parametrize('part, settles', [(0.9, True), (1.1, False)])
def test_limit_of_the_coefficients(kind, unit, largest, step, part, settles):
    """
    One coefficient of the second species goes on by a little less, or a little more, than 1e-3 of the largest one of this species
    and of this kind in each residence time; the largest one counts as at least 0.01, or as 0.01 / RT for an enthalpy. The state
    stands still, and so do all others, of which some are much larger.
    """
    def coefficients(time):
        values = _still()
        values[kind][1, :2] = unit * largest, unit * part * step * (time - 50)
        return values

    if settles:
        assert _made_residence_times(coefficients) == 5
        return
    with pytest.raises(NoSteadyStateError) as error:
        _made_residence_times(coefficients)
    message = str(error.value)
    assert f"sensitivity coefficients of C to the {('rates', 'enthalpies')[kind]} still move, by 0.0011" in message
    assert 'the limit is 0.001' in message and 'mole fraction' not in message


def test_coefficients_are_compared_from_end_to_end():
    """The coefficients move until 7.5 residence times: the end of the seventh and of the eighth differ, the next ones do not."""
    def coefficients(time):
        values = _still()
        values[0][1, 1] = 0.1 * min(time, 7.5)
        return values

    assert _made_residence_times(coefficients) == 9


@pytest.mark.parametrize('trace, asked, settles', [(0.9e-4, (1, 2), True), (1.2e-4, (1, 2), False), (1.2e-4, (0, 1), True)])
def test_limit_of_the_mole_fraction_of_a_trace(trace, asked, settles):
    """A trace moves by a little less, or a little more, than 1e-4 of it: this counts if it was asked for."""
    if settles:
        assert _made_residence_times(_still, asked, trace=trace) == 5
        return
    with pytest.raises(NoSteadyStateError, match='mole fraction of C, which was asked for, still moves, by 0.000119'):  # 1.2e-4 / 1.012
        _made_residence_times(_still, asked, trace=trace)


def test_coefficients_that_are_not_numbers_are_no_steady_state():
    """A coefficient that is not a number does not pass for one that stands still."""
    with pytest.raises(NoSteadyStateError, match='coefficients of B to the rates still move, by nan'):
        _made_residence_times(lambda time: (np.array([[np.nan, 1.0], [2.0, 0.5]]), _still()[1]))


# The Brusselator, a made reaction network whose two intermediates X and Y oscillate without an end. All species are one atom of
# the same element, so that each reaction is balanced. At 1000 K and 1 bar, with a tenth of A and of B: about three cycles in the
# residence time of 20 s, X and Y are near a mole fraction of 1e-5, and A and B are hardly used up.
OSCILLATING_MODEL = """
units: {length: m, quantity: kmol, time: s, activation-energy: K}
phases:
- name: gas
  thermo: ideal-gas
  elements: [Ar]
  species: [A, B, I, X, Y, D, E]
  kinetics: gas
  state: {T: 1000.0, P: 1.0e+05}
species:
""" + ''.join(f"""- name: {name}
  composition: {{Ar: 1}}
  thermo: {{model: constant-cp, h0: 0.0, s0: 0.0, cp0: 20.8e+03}}
""" for name in 'ABIXYDE') + """
reactions:
- equation: A => X
  rate-constant: {A: 1.0e-04, b: 0, Ea: 0}
- equation: 2 X + Y => 3 X
  rate-constant: {A: 6.9e+13, b: 0, Ea: 0}
- equation: B + X => Y + D
  rate-constant: {A: 2.5e+03, b: 0, Ea: 0}
- equation: X => E
  rate-constant: {A: 1.0, b: 0, Ea: 0}
"""
OSCILLATING_MIX = {'A': 0.1, 'B': 0.1, 'I': 0.8}


@pytest.fixture
def oscillating_model(tmp_path):
    """The path of the made model, and the species that moves the most in the last of 100 residence times."""
    path = tmp_path / 'oscillating.yaml'
    path.write_text(OSCILLATING_MODEL)
    gas = ct.Solution(str(path))
    x, moved = _own_jsr(gas, OSCILLATING_MIX, 1000, 1, 20, rtol=1e-8, atol=1e-16)
    assert np.count_nonzero(moved[x > 1e-9] > 0.1) >= 2  # The system does oscillate.
    return str(path), gas.species_names[moved.argmax()]


def _assert_no_steady_state(error, largest_mover):
    """The error names the species, how much it moved, T, P and the residence time."""
    message = str(error.value)
    assert f'mole fraction of {largest_mover} still moves the most, by 0.' in message
    assert '100 residence times of 20 s' in message
    assert 'T = 1000.00 K' in message and 'P = 1 bar' in message


def test_jsr_that_does_not_settle_is_an_error(tmp_path, oscillating_model):
    """No results and no coefficients from a JSR that oscillates, also not from another condition of the run."""
    model, largest_mover = oscillating_model
    t3 = _make_t3(tmp_path, model, OSCILLATING_MIX, ['X'], time=20, atol=1e-6)  # At 1e-12 the solver itself gives up here.
    adapter = _make_adapter(t3, ['X'], method='CanteraJSR')
    settles = [{'I': 1.0}, adapter.conditions[0].mol_frac]  # The first condition has nothing that reacts.
    adapter.generate_conditions([adapter.cantera_reactor_type], ([20], 's'), settles, ([1000], 'K'), ([1e5], 'Pa'))
    with pytest.raises(NoSteadyStateError) as error:
        adapter.simulate()
    _assert_no_steady_state(error, largest_mover)
    assert adapter.all_data == []
    assert adapter.get_sa_coefficients() == {'kinetics': [], 'thermo': [], 'time': []}


def test_flux_jsr_that_does_not_settle_is_an_error(oscillating_model):
    """The JSR of the flux diagrams has the same criterion."""
    model, largest_mover = oscillating_model
    with pytest.raises(NoSteadyStateError) as error:
        run_jsr(gas=ct.Solution(model), times=[20], composition=OSCILLATING_MIX, T=1000, P=1)
    _assert_no_steady_state(error, largest_mover)


def test_flux_jsr_agrees_with_the_adapter(tmp_path):
    """The JSR of the flux diagrams and the JSR adapter give one composition, for each residence time."""
    residence_times = [0.3, 0.05]  # 0.3 is no multiple of 0.3 / 500 in floating-point numbers.
    gas = ct.Solution(H2_MODEL)
    profiles = run_jsr(gas=gas, times=residence_times, composition={_full_name(gas, label): x for label, x in H2_MIX.items()},
                       T=1000, P=1)
    assert list(profiles) == residence_times
    for residence_time, profile in profiles.items():
        adapter = _make_adapter(_make_t3(tmp_path / str(residence_time), H2_MODEL, H2_MIX, time=residence_time),
                                method='CanteraJSR')
        adapter.simulate()
        expected = _mole_fractions(adapter)
        major = expected > 1e-9
        np.testing.assert_allclose(np.array(list(profile['X'].values()))[major], expected[major], rtol=1e-4)
        # At a steady state, the rates of progress balance the flow: what is used up of H2 is what comes in less what goes out.
        h2 = gas.species_index('H2(1)')
        _set_inlet(gas, H2_MIX, 1000, 1)
        mass_flow, inlet_fraction = gas.density / residence_time, gas.Y[h2]  # per volume
        gas.TPX = profile['T'], profile['P'], profile['X']
        production = sum(profile['ROPs']['H2(1)'].values()) * gas.molecular_weights[h2]
        assert production < 0
        assert production == pytest.approx(mass_flow * (gas.Y[h2] - inlet_fraction), rel=1e-4)
