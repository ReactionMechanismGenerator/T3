#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_sensitivity_accuracy module

Does T3 rank by right coefficients? The reference is reactor code of this file: Cantera alone, the state only, and each
rate multiplied and divided by 1.01.
"""

import os
import shutil
from unittest import mock

import cantera as ct
import numpy as np
import pytest

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH
from t3.simulate.factory import simulate_factory
from t3.utils.cantera_network import NoSteadyStateError, step_within
from t3.utils.flux import run_jsr
from tests.common import run_minimal

IN_ITERATION = os.path.join('RMG', 'cantera_from_ck', 'chem_annotated.yaml')
H2_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test', 'iteration_0', IN_ITERATION)
NH3_MODEL = os.path.join(TEST_DATA_BASE_PATH, 'models', 'NH3.yaml')
H2_MIX = {'H2': 0.67, 'O2': 0.33}
NH3_MIX = {'NH3': 0.5, 'O2': 0.25, 'N2': 0.25}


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


def _rate_differences(gas, simulate, reactions):
    """d ln(x) / d ln(k) of the given reactions, counted from 0, as (reaction, ..., species)."""
    differences = list()
    for j in reactions:
        gas.set_multiplier(1.01, j)
        up = simulate()
        gas.set_multiplier(1 / 1.01, j)
        down = simulate()
        gas.set_multiplier(1.0, j)
        with np.errstate(divide='ignore', invalid='ignore'):
            differences.append(np.log(up / down) / (2 * np.log(1.01)))
    return np.array(differences)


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
    gas = ct.Solution(t3.paths['cantera annotated'])
    expected = _rate_differences(gas, lambda: _own_batch(gas, mix, 1000, 1, [5])[0], leading)[:, gas.species_index(name)]
    np.testing.assert_allclose(last[leading], expected, rtol=0.01, atol=1e-4)
    np.testing.assert_allclose(_mole_fractions(adapter), _own_batch(gas, mix, 1000, 1, [5])[0], rtol=1e-5, atol=1e-13)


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
    t3 = _make_t3(tmp_path, model, OSCILLATING_MIX, ['X'], time=20)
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
