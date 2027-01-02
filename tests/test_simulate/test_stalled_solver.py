#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_stalled_solver module

A sample at which the solver hardly moved in time is never taken for an ignition, at any place that looks for the steepest rise.
"""

import os
import random
from types import SimpleNamespace
from unittest.mock import patch

import cantera as ct
import numpy as np
import pytest
import yaml

from t3.common import SIMULATE_TEST_DATA_BASE_PATH
from t3.simulate.cantera_base import CanteraBase
from t3.simulate.cantera_idt import (CanteraIDT, Refusal, SteepestRiseRows, _steepest_rise_index, compute_source_defined_idt,
                                     find_idt_index, source_defined_idt_is_resolved, trace_ended_heating)
from t3.utils.cantera_network import SolverStalledError
from tests.test_simulate.test_sensitivity_accuracy import (H2_MIX, H2_MODEL, StandingNetwork, _assert_facts,
                                                           _made_residence_times, _make_adapter, _make_t3, _run_sa)

HEPTANE_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_1', 'RMG', 'cantera_from_ck',
                             'chem_annotated.yaml')
IGNITION, STALL = 0.70e-3, 0.20e-3
STEPS = [0.0, 1e-19, 1e-16]


# ---------------------------------------------------------------------------
# A made-up trace: the ignition at 0.70 ms, and one more sample at 0.20 ms
# ---------------------------------------------------------------------------

def _made_up_trace(stall_step=None):
    """Times, temperatures and mole fractions of OH; the solver stands still at 0.20 ms if ``stall_step`` is given."""
    times = np.arange(1, 201) * 1e-5
    front = 1 / (1 + np.exp(-(times - 0.702e-3) / 2e-5))
    cooling = 40 * np.clip(times / 1e-3 - 0.95, 0, None)
    temperatures, radicals = 1000 + 1500 * front - cooling, 1e-9 + 5e-3 * front
    if stall_step is not None:
        i = int(np.argmin(np.abs(times - STALL)))
        times = np.insert(times, i + 1, times[i] + stall_step)
        temperatures = np.insert(temperatures, i + 1, temperatures[i] + 1e-4)
        radicals = np.insert(radicals, i + 1, radicals[i] + 1e-9)
    return times, temperatures, radicals


def _time_history(times, temperatures, radicals):
    """The trace as T3 stores one."""
    gas = ct.Solution('h2o2.yaml')
    fractions = np.zeros((len(times), gas.n_species))
    fractions[:, gas.species_index('OH')] = radicals
    fractions[:, gas.species_index('N2')] = 1 - radicals
    history = ct.SolutionArray(gas, len(times), extra={'t': times})
    history.TPX = temperatures, 1e5, fractions
    return history


@pytest.mark.parametrize('step', STEPS)
@pytest.mark.parametrize('criterion', ['max_dTdt', 'max_dOHdt', 'max_radical_dt'])
def test_the_detection_finds_the_ignition_after_a_stall(criterion, step):
    """The ignition stays at 0.70 ms, and the record says that two samples were passed over and that one had the steepest rise."""
    history = _time_history(*_made_up_trace(step))
    detection = find_idt_index(history, radical_label='OH', criterion=criterion)
    assert detection.refusal is None
    assert history.t[detection.index] == pytest.approx(IGNITION)
    assert not detection.horizon_ended and not trace_ended_heating(history)
    assert (detection.passed_over, detection.stall_was_steepest) == (2, True)
    plain = find_idt_index(_time_history(*_made_up_trace()), radical_label='OH', criterion=criterion)
    assert (plain.passed_over, plain.stall_was_steepest) == (0, False)
    assert detection.index == plain.index + 1  # One more sample stands before it.


@pytest.mark.parametrize('step', STEPS)
def test_a_stall_at_the_end_does_not_count_as_heating(step):
    """A trace that ignited, whose solver stands still in the last samples, did not end while the mixture was heating."""
    times, temperatures, radicals = _made_up_trace()
    times, temperatures = np.append(times, times[-1] + step), np.append(temperatures, temperatures[-1] + 1e-4)
    history = _time_history(times, temperatures, np.append(radicals, radicals[-1]))
    assert not trace_ended_heating(history)
    assert history.t[find_idt_index(history, criterion='max_dTdt').index] == pytest.approx(IGNITION)


@pytest.mark.parametrize('step', STEPS)
def test_the_rows_of_the_forward_sensitivity_are_those_of_the_ignition(step):
    """The coefficients that are kept are those at 0.70 ms."""
    times, temperatures, radicals = _made_up_trace(step)
    rows = SteepestRiseRows(n_series=2)
    for i, time in enumerate(times):
        rows.update(time, np.array([temperatures[i], radicals[i]]), np.array([time]))
    assert times[rows.indices] == pytest.approx([IGNITION, IGNITION])
    assert rows.row(int(rows.indices[0]))[0] == pytest.approx(IGNITION)


@pytest.mark.parametrize('step', STEPS)
@pytest.mark.parametrize('criterion', ['d/dt max', 'd/dt max extrapolated', 'max', '1/2 max'])
def test_the_criteria_of_the_experiments_do_not_see_the_stall(criterion, step):
    """Each criterion of an experimental point gives the time that it gives without the stall. A zero step voids no trace."""
    plain_times, plain_temperatures, _ = _made_up_trace()
    times, temperatures, _ = _made_up_trace(step)
    expected = compute_source_defined_idt(plain_times, plain_temperatures, criterion)
    assert compute_source_defined_idt(times, temperatures, criterion) == expected
    if criterion == 'd/dt max':
        assert expected == pytest.approx(IGNITION)
    assert source_defined_idt_is_resolved(times, temperatures, criterion, 'temperature')
    assert source_defined_idt_is_resolved(times, temperatures, criterion, 'temperature', adaptive_sampling=True)


@pytest.mark.parametrize('step', STEPS)
def test_the_chemical_heating_is_read_at_the_ignition(step):
    """The comparison with the run without chemistry is made at 0.70 ms, where the reactions have heated the gas."""
    times, temperatures, _ = _made_up_trace(step)
    reference = np.full(len(times), 1000.0)
    assert CanteraIDT._rcm_has_chemical_heating(times, temperatures, temperatures, reference, 'd/dt max')
    assert not CanteraIDT._rcm_has_chemical_heating(times, temperatures, reference, reference, 'd/dt max')


@pytest.mark.parametrize('step', [None] + STEPS)
def test_an_experimental_point_is_scored_at_the_ignition_after_a_stall(step):
    """The simulated delay is 0.70 ms with a stall as without one, and the record of the point names the stall."""
    point = {'temperature': {'value': 1000.0, 'units': 'K'}, 'pressure': {'value': 1.0, 'units': 'bar'},
             'composition': [{'smiles': '[O][O]', 'mole_fraction': 0.2}, {'smiles': 'N#N', 'mole_fraction': 0.8}],
             'apparatus': 'shock tube', 'ignition_definition': {'target': 'temperature', 'type': 'd/dt max'},
             'idt': {'value': 0.7, 'units': 'ms'}, 'source': {'doi': '10.0000/example', 'record': 'made up'}}
    adapter = CanteraIDT(t3={}, rmg={'species': [{'label': 'o2', 'smiles': '[O][O]'}, {'label': 'n2', 'smiles': 'N#N'}]},
                         paths={'cantera annotated': HEPTANE_MODEL, 'figs': None}, logger=None)
    with patch.object(adapter, 'simulate_idt_for_a_point', return_value=_time_history(*_made_up_trace(step))):
        (result,) = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})['points']
    assert result['refusal'] is None and result['idt_sim'] == pytest.approx(IGNITION)
    if step is None:
        assert 'samples_passed_over' not in result
    else:
        assert (result['samples_passed_over'], result['stall_was_steepest']) == (2, True)


def _idt_by_T(times, temperatures):
    """What the constant-volume and constant-pressure adapters report for a trace."""
    condition = SimpleNamespace(data=times), [SimpleNamespace(data=temperatures)], list(), list()
    return CanteraBase.get_idt_by_T(SimpleNamespace(all_data=[condition]))


@pytest.mark.parametrize('step', STEPS)
def test_the_batch_adapters_find_the_ignition_after_a_stall(step):
    """They report the time of the sample after the steepest rise, with a stall as without one."""
    plain, stalled = _idt_by_T(*_made_up_trace()[:2]), _idt_by_T(*_made_up_trace(step)[:2])
    assert stalled['idt'] == plain['idt'] == pytest.approx([IGNITION + 1e-5])
    assert stalled['idt_index'] == [plain['idt_index'][0] + 1]


# ---------------------------------------------------------------------------
# Nothing but a stall
# ---------------------------------------------------------------------------

def _nothing_but_stalls():
    times = STALL * (1 + 1e-15 * np.arange(30))
    front = np.linspace(0, 1, 30) ** 2
    return times, 1000 + 1500 * front, 1e-9 + 5e-3 * front


@pytest.mark.parametrize('criterion', ['max_dTdt', 'max_dOHdt', 'max_radical_dt'])
def test_a_trace_of_stalls_alone_is_refused_with_its_own_clause(criterion):
    """Where every slope is passed over there is no ignition, however much T and OH rise."""
    times, temperatures, radicals = _nothing_but_stalls()
    assert np.all(np.diff(times) > 0)
    detection = find_idt_index(_time_history(times, temperatures, radicals), radical_label='OH', criterion=criterion)
    assert detection.index is None and detection.refusal is Refusal.STALLED
    assert (detection.passed_over, detection.horizon_ended) == (30, False)
    assert compute_source_defined_idt(times, temperatures, 'd/dt max') is None
    assert not source_defined_idt_is_resolved(times, temperatures, 'd/dt max', 'temperature')
    assert _idt_by_T(times, temperatures) == {'idt': [None], 'idt_index': [None]}


def test_one_long_step_after_the_stalls_is_no_ignition():
    """The last sample alone has a true step before it, and no slope belongs to it: there is still nothing to report."""
    times, temperatures, radicals = _nothing_but_stalls()
    times[-1] = 2 * STALL
    history = _time_history(times, temperatures, radicals)
    for criterion in ('max_dTdt', 'max_dOHdt'):
        assert find_idt_index(history, radical_label='OH', criterion=criterion).refusal is Refusal.STALLED
    assert _idt_by_T(times, temperatures) == {'idt': [None], 'idt_index': [None]}
    assert not source_defined_idt_is_resolved(times, temperatures, 'd/dt max', 'temperature')


def test_times_that_are_no_stall_keep_their_answer():
    """Falling times, and times that are all the same, give no source-defined ignition; a falling pair is still a slope."""
    for times in ([3.0, 2.0, 1.0], [0.0, 2.0, 1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 0.0]):
        for criterion in ('d/dt max', 'max', '1/2 max'):
            assert compute_source_defined_idt(times, [1.0, 2.0, 5.0], criterion) is None
    assert _steepest_rise_index(np.array([3.0, 2.0, 1.0]), np.array([5.0, 2.0, 1.0])) == 0


# ---------------------------------------------------------------------------
# One rule for the trace as a whole and sample by sample
# ---------------------------------------------------------------------------

def _random_trace(seed):
    """A random trace of 3 to 60 samples and 3 series; that of an odd seed has stalls."""
    generator = random.Random(seed)
    times, stalls, time = list(), 0, generator.uniform(0, 1e-3)
    for _ in range(generator.randint(3, 60)):
        times.append(time)
        stalled = seed % 2 and generator.random() < 0.3
        stalls += bool(stalled)
        time += time * generator.choice([0, 3e-16, 1e-14, 5e-13]) if stalled else generator.uniform(1e-9, 1e-3)
    values = np.cumsum([[generator.gauss(0, 1) for _ in range(3)] for _ in times], axis=0)
    return np.array(times), values, stalls


def _choose_by_hand(times, values):
    """The sample of the steepest rise, by the rule in words: the first of the largest slopes that count."""
    best, chosen = -np.inf, None
    for i in range(len(times) - 1):
        steps = [times[i + 1] - times[i]] + ([times[i] - times[i - 1]] if i else [])
        if min(steps) == 0 or min(steps) < 1e-12 * times[i]:
            continue
        slope = (values[i + 1] - values[i]) / steps[0]
        if slope > best:
            best, chosen = slope, i
    return chosen


def test_rows_and_detection_choose_the_same_sample():
    """On 200 random traces, half of them with stalls, both choose the sample that the rule gives."""
    with_stalls = 0
    for seed in range(200):
        times, values, stalls = _random_trace(seed)
        with_stalls += bool(stalls)
        rows = SteepestRiseRows(n_series=3)
        for i, time in enumerate(times):
            rows.update(time, values[i], np.array([float(i)]))
        expected = [_choose_by_hand(times, values[:, k]) for k in range(3)]
        assert [_steepest_rise_index(times, values[:, k]) for k in range(3)] == expected
        assert rows.indices.tolist() == expected
        assert [rows.row(index)[0] for index in expected] == expected
        assert set(rows.rows) == set(expected)
    assert with_stalls >= 90


def test_a_trace_without_a_slope_has_no_sample():
    """If the time never moves, neither the rows nor the detection choose a sample."""
    times, values = np.ones(4), np.arange(4.0)
    rows = SteepestRiseRows(n_series=1)
    for i, time in enumerate(times):
        rows.update(time, values[i:i + 1], np.array([float(i)]))
    assert _choose_by_hand(times, values) is None
    assert _steepest_rise_index(times, values) is None
    assert rows.rows == dict()


# ---------------------------------------------------------------------------
# A model with a species over the limit, and the run's record
# ---------------------------------------------------------------------------

def _heptane_adapter(tmp_path):
    rmg = {'species': [{'label': 'nc7h16', 'concentration': 1.0}, {'label': 'o2', 'concentration': 11.0},
                       {'label': 'n2', 'concentration': 41.36}],
           'reactors': [{'T': [1000.0, 1050.0], 'P': 1.0, 'idt_mode': 'row'}]}
    paths = {'cantera annotated': HEPTANE_MODEL, 'iteration': str(tmp_path), 'figs': str(tmp_path / 'Figures')}
    return CanteraIDT(t3={'sensitivity': {'max_idt': 0.1}}, rmg=rmg, paths=paths, logger=None)


def test_no_ignition_at_a_switch_temperature_where_the_solver_stands(tmp_path, caplog):
    """
    In this heptane model the halves of c7h15o-1 miss each other at 1391 K, so T3 does not join them. The trace of the point at
    1000 K gets ten samples there between which the time does not move, or hardly, as from a solver that stands still. The
    ignition stays where it is without them, and the record of the run names this point and not the other one.
    """
    adapter = _heptane_adapter(tmp_path)
    adapter.simulate()
    plain = adapter.reactor_idt_dict[0][0][1.0]
    record = tmp_path / 'Figures' / 'idt_refused_points.yaml'
    assert 'stalled_points' not in yaml.safe_load(record.read_text())
    integrate, switch = adapter._integrate_point, dict()

    def integrate_with_a_stall(**kwargs):
        history = integrate(**kwargs)
        if kwargs['t'] != 1000.0:
            return history
        i = int(np.argmax(history.T > 1391.0))
        switch['time'] = float(history.t[i])
        times, states = history.t.tolist(), np.column_stack([history.T, history.density, history.Y])
        stalled = ct.SolutionArray(history._phase, extra='t')
        for j, time in enumerate(times):
            stalled.append(states[j], t=time)
            for k in range(10 if j == i else 0):
                state = states[j].copy()
                state[0] += 1e-3 * (k + 1)  # K
                state[2 + history.species_index('oh')] += 1e-6 * (k + 1)
                stalled.append(state, t=time * (1 + 2.3e-16 * (k // 2)))
        return stalled

    with patch.object(adapter, '_integrate_point', side_effect=integrate_with_a_stall), \
            caplog.at_level('INFO', logger='t3.simulate.cantera_idt'):
        for criterion in ('max_dTdt', 'max_dOHdt'):
            adapter.idt_criterion = criterion
            adapter.simulate()
            found = adapter.reactor_idt_dict[0][0][1.0]
            assert abs(found[1000.0] - switch['time']) > 1e-9
            if criterion == 'max_dOHdt':
                assert found == plain
    (point,) = yaml.safe_load(record.read_text())['stalled_points']
    assert (point['reactor'], point['T'], point['P'], point['phi']) == (0, 1000.0, 1.0, 0)
    assert (point['samples_passed_over'], point['stall_was_steepest']) == (11, True)
    lines = [entry.getMessage() for entry in caplog.records if 'stood still' in entry.getMessage()]
    assert len(lines) == 2 and all('T=1000.0 K' in line and '11 samples' in line for line in lines)


# ---------------------------------------------------------------------------
# A run that ends at its steepest rise, with stalls among its last samples
# ---------------------------------------------------------------------------

CRITERIA = ['max_dTdt', 'max_dOHdt', 'max_radical_dt']


def _cut_trace(end, stalls, step=0.0):
    """
    The made-up trace up to ``end`` (s). ``stalls`` gives, by the index of a sample, how many more samples come after it
    at which the solver stands still: the time goes on by ``step`` (s), and nothing else changes.
    """
    times, temperatures, radicals = _made_up_trace()
    n = int(np.argmin(np.abs(times - end))) + 1
    copies = np.ones(n, dtype=int)
    for index, n_stalls in stalls.items():
        copies[index] += n_stalls
    passed = np.concatenate([step * np.arange(count) for count in copies])
    times, temperatures, radicals = (np.repeat(series[:n], copies) for series in (times, temperatures, radicals))
    return _time_history(times + passed, temperatures, radicals)


def _assert_refused_as_late(history, criterion):
    """The trace is refused since its steepest rise is among its last samples, and it counts as heating at its end."""
    detection = find_idt_index(history, radical_label='OH', criterion=criterion)
    assert (detection.refusal, detection.index, detection.horizon_ended) == (Refusal.LATE_INDEX, None, True)
    assert trace_ended_heating(history)


@pytest.mark.parametrize('step', [0.0, 1e-19])
@pytest.mark.parametrize('end, n_stalls', [(0.69e-3, 0), (0.69e-3, 1), (0.69e-3, 9), (0.69e-3, 10), (0.69e-3, 12),
                                           (0.69e-3, 40), (0.78e-3, 0), (0.78e-3, 1)])
@pytest.mark.parametrize('criterion', CRITERIA)
def test_last_round_a_run_that_ends_too_early_is_refused_with_stalls_before_its_end(criterion, end, n_stalls, step):
    """
    A run that ends just before its ignition at 0.70 ms, and one that has nine samples from it on, one too few: however
    long the solver stood still before the last sample, neither gives an ignition.
    """
    _assert_refused_as_late(_cut_trace(end, {-2: n_stalls}, step), criterion)


@pytest.mark.parametrize('n_stalls', [0, 1, 40])
@pytest.mark.parametrize('criterion', CRITERIA)
def test_last_round_a_run_that_ends_well_after_its_ignition_gives_it(criterion, n_stalls):
    """The run goes on to 1.5 ms: the ignition stays at 0.70 ms."""
    history = _cut_trace(1.5e-3, {-2: n_stalls})
    detection = find_idt_index(history, radical_label='OH', criterion=criterion)
    assert detection.refusal is None and history.t[detection.index] == pytest.approx(IGNITION)
    assert not trace_ended_heating(history)


@pytest.mark.parametrize('n_stalls', [0, 1, 40])
@pytest.mark.parametrize('place, index', [('at the steepest rise', 69), ('after it', 72),
                                          ('before the last sample', -2), ('at the last sample', -1)])
@pytest.mark.parametrize('criterion', CRITERIA)
def test_last_round_the_limit_does_not_move_with_a_stall(criterion, place, index, n_stalls):
    """
    A run that has nine samples from its steepest rise on is refused, and one that has ten is not, wherever the solver
    stood still and for however many samples. If it did at the steepest rise itself, T3 takes the sample beside it.
    """
    _assert_refused_as_late(_cut_trace(0.78e-3, {index: n_stalls}), criterion)
    history = _cut_trace(0.79e-3, {index: n_stalls})
    detection = find_idt_index(history, radical_label='OH', criterion=criterion)
    beside = 1e-5 if place == 'at the steepest rise' and n_stalls else 0
    assert detection.refusal is None and abs(history.t[detection.index] - IGNITION) == pytest.approx(beside, abs=1e-9)
    assert not trace_ended_heating(history)


@pytest.mark.parametrize('criterion', CRITERIA)
def test_last_round_a_run_that_ends_too_early_is_refused_with_a_stall_at_each_of_its_last_samples(criterion):
    """The run ends just before its ignition, and T3 passes over the slope at each of its last twelve samples."""
    _assert_refused_as_late(_cut_trace(0.69e-3, {-1 - i: 1 for i in range(12)}), criterion)


@pytest.mark.parametrize('n', [2, 9, 10, 11, 30])
def test_last_round_the_rule_for_a_trace_without_a_stall(n):
    """The steepest rise at each sample that has one after it: late if there are fewer than ten samples from it on."""
    times = 1e-5 * np.cumsum(1.1 ** np.arange(n))
    for index in range(n - 1):
        history = _time_history(times, np.where(np.arange(n) > index, 2500.0, 1000.0), np.zeros(n))
        assert _steepest_rise_index(history.t, history.T) == index
        late = index > n - 10
        assert (find_idt_index(history, criterion='max_dTdt').refusal is Refusal.LATE_INDEX) == late, index
        assert trace_ended_heating(history) == late, index


# ---------------------------------------------------------------------------
# A profile reactor that stands still
# ---------------------------------------------------------------------------

def test_last_round_a_profile_reactor_that_stands_still_ends_with_an_error(tmp_path):
    """The solver stands still in a cell: the error is that of the other reactors, and T3's log has it once."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_MIX, ['H'], time=0.01)
    adapter = _make_adapter(t3, ['H'], method='CanteraPFRTProfile')
    with patch.object(ct, 'ReactorNet', StandingNetwork), pytest.raises(SolverStalledError) as error:
        adapter.simulate()
    network = adapter.cantera_simulation
    _assert_facts(str(error.value), network, f'{network.reactor.T:.2f} K', 1, adapter.sa_atol)
    assert 'stands still' in str(error.value) and network.steps <= 600
    with open(t3.logger.log_file) as f:
        lines = [line for line in f if 'stands still' in line]
    assert len(lines) == 1 and lines[0].startswith('ERROR: ')


# ---------------------------------------------------------------------------
# A stirred reactor without reactions
# ---------------------------------------------------------------------------

def test_last_round_rows_without_a_rate_stand_still():
    """No reaction, so no coefficient to a rate: the made-up reactor ends after the least number of residence times."""
    assert _made_residence_times(lambda time: (np.zeros((2, 0)), np.ones((2, 2)))) == 5


def test_last_round_a_stirred_reactor_without_reactions_has_a_steady_state(tmp_path):
    """The hydrogen model without its reactions, by T3's own route: a result after five residence times of 5 s."""
    bare = ct.Solution(thermo='ideal-gas', kinetics='gas', species=ct.Solution(H2_MODEL).species(), reactions=[])
    path = str(tmp_path / 'bare.yaml')
    bare.write_yaml(path)
    t3, adapter = _run_sa(tmp_path / 'run', path, H2_MIX, ['H'], method='CanteraJSR')
    assert adapter.num_ct_reactions == 0
    assert t3.sa_dict['time'][0] == pytest.approx([25.0])
    assert t3.sa_dict['kinetics'] == [dict()]
    assert np.isfinite(list(t3.sa_dict['thermo'][0]['H(3)'].values())).all()
