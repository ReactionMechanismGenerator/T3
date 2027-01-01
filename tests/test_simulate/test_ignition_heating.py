#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_ignition_heating module

An ignition time that T3 takes from a species lies on the temperature rise of the same run.
"""

import os

import cantera as ct
import numpy as np
import pytest
from arc.common import read_yaml_file

from t3.common import TEST_DATA_BASE_PATH
from t3.simulate.cantera_idt import (CanteraIDT, compute_source_defined_idt, find_idt_index,
                                     source_defined_idt_is_resolved)
from tests.test_simulate.test_experimental_idt import _adapter, _compare, _shock_tube_points
from tests.test_simulate.test_sensitivity_accuracy import CH4_MODEL, H2_IGNITION_MIX, H2_MODEL, _make_adapter, _make_t3

OWN_REASON = 'steepest rise of the species outside the temperature rise'
EXPERIMENT_REASON = 'target event apart from the heating'
THIN_H2_MIX = {'H2(1)': 2e-3 / 3, 'O2(2)': 1e-3 / 3, 'Ar': 0.999}
THIN_CH4_MIX = {'methane(1)': 1e-3 / 3, 'O2(2)': 2e-3 / 3, 'N2': 0.999}
H2_AIR_MODEL = os.path.join(TEST_DATA_BASE_PATH, 'models', 'H2_singlet_O2.yaml')
# Temperatures [K] and pressures [bar] at which OH from hydrogen in air falls by under 10 % after its peak.
HOT_AIR = ([(float(T), 1.0) for T in (1100, 1150, 1200, 1230, 1260, 1290, 1320, 1400, 1600, 1800)]
           + [(float(T), 2.5) for T in (1230, 1260, 1290, 1320, 1400, 1600, 1800)] + [(1600.0, 10.0), (1800.0, 10.0)])

# ---------------------------------------------------------------------------
# Made-up traces of 1 s: the ignition is at 1 ms, from 1200 K to 2700 K, and over in 0.1 ms
# ---------------------------------------------------------------------------

TIMES = np.unique(np.concatenate(([0.0], np.geomspace(1e-6, 1.0, 1201), np.linspace(0.9e-3, 1.1e-3, 401))))
STEP = 1 / (1 + np.exp(-(TIMES - 1e-3) / 1e-5))


def _bump(center, width):
    """A peak of the height 1."""
    return np.exp(-((TIMES - center) / width) ** 2)


HOT = 1200.0 + 1500.0 * STEP
ON_THE_RISE = 1e-2 * _bump(1.01e-3, 2e-5) + 1e-3 * STEP
LATE_PEAK = 2e-3 * STEP + 1e-2 * _bump(0.1, 0.03)  # Long after the heat, and it falls again.
EARLY = 1e-2 * _bump(1e-4, 1e-5) + 5e-3 * STEP  # The peak and the steepest rise are long before the heat.
HALF_ON_THE_RISE = 6e-3 * STEP + 4e-3 * (1 - np.exp(-TIMES / 1e-2))  # The peak is far after the heat.


def _trace(radicals, temperatures=HOT):
    """A trace of the methane model at constant volume with these mole fractions of OH, and the full name of OH."""
    gas = ct.Solution(_adapter().paths['cantera annotated'])
    oh, n2 = gas.species_index('OH(6)'), gas.species_index('N2')
    fractions = np.zeros((len(TIMES), gas.n_species))
    fractions[:, oh], fractions[:, n2] = radicals, 1 - radicals
    history = ct.SolutionArray(gas, len(TIMES), extra={'t': TIMES})
    history.TPX = temperatures, 1e6 * temperatures / temperatures[0], fractions
    return history, gas.species_names[oh]


# ---------------------------------------------------------------------------
# T3's own criteria
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_radical_dt'])
@pytest.mark.parametrize('radicals, reason', [(ON_THE_RISE, None), (LATE_PEAK, None), (HALF_ON_THE_RISE, None),
                                              (EARLY, OWN_REASON)],
                         ids=['on_the_rise', 'late_peak', 'half_on_the_rise', 'early'])
def test_belongs_the_steepest_rise_of_a_species(radicals, reason, criterion):
    """A steepest rise at 0.1 ms is refused, since the ignition is at 1 ms. By the temperature the trace has a time."""
    history, label = _trace(radicals)
    detection = find_idt_index(history, label, criterion)
    assert (detection.refusal and detection.refusal.value) == reason
    if reason is None:
        assert TIMES[detection.index] == pytest.approx(1e-3, rel=2e-2)
    by_temperature = find_idt_index(history, criterion='max_dTdt')
    assert TIMES[by_temperature.index] == pytest.approx(1e-3, rel=2e-2)


def test_belongs_a_peak_without_any_heating():
    """OH has a peak while the gas gets 5 K colder: there is no temperature rise that its time could lie on."""
    detection = find_idt_index(*_trace(ON_THE_RISE, 1200.0 - 5.0 * STEP), 'max_dOHdt')
    assert (detection.refusal and detection.refusal.value) == OWN_REASON


@pytest.mark.parametrize('model, mix, T, expected', [(H2_MODEL, THIN_H2_MIX, 1500, None),
                                                     (CH4_MODEL, THIN_CH4_MIX, 2200, 4.60e-4)],
                         ids=['hydrogen', 'methane'])
def test_belongs_the_time_of_a_thin_mixture(tmp_path, model, mix, T, expected):
    """
    T3's own runs in 99.9 % of an inert gas. OH from hydrogen rises with the fuel still there and the gas no hotter: no
    time, after one run. Methane burns, and keeps its time.
    """
    t3 = _make_t3(tmp_path, model, mix, T=T, P=1, max_idt=1.0)
    t3.rmg['model']['atol'] = 1e-20
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    idt = adapter.reactor_idt_dict[0][0][1][T]
    (detection,) = adapter.detections.values()
    if expected is None:
        assert idt is None
        assert detection.refusal.value == OWN_REASON and detection.runs == ()
    else:
        assert idt == pytest.approx(expected, rel=5e-3)


def _two_mixtures(tmp_path, monkeypatch, points, method):
    """
    Run ``simulate()`` and the sensitivities of hydrogen at 1 bar for some points, each a phi, a mixture and a
    temperature. No input of T3 gives two amounts of argon, so the mixtures are put in; phi is then a mere name. Returns
    the adapter.
    """
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, idt_sa_method=method, max_sa_workers=1, max_idt=1.0)
    t3.rmg['model']['atol'] = 1e-20
    phis, mixtures, temperatures = (list(column) for column in zip(*points))
    t3.rmg['reactors'][0].update({'T': temperatures, 'P': [1.0] * len(points), 'idt_mode': 'row'})
    monkeypatch.setattr(CanteraIDT, 'get_concentration_combinations', lambda self: (phis, mixtures))
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.get_sa_coefficients()
    return adapter


@pytest.mark.parametrize('method', ['brute_force', 'forward'])
def test_belongs_a_refused_point_beside_one_that_ignites(tmp_path, monkeypatch, method):
    """
    The refused point is in both files with its reason and has no coefficients. Those of the other point are, bit for
    bit, the ones that it has alone.
    """
    refused, ignited = (1.0, THIN_H2_MIX, 1500.0), (2.0, H2_IGNITION_MIX, 1000.0)
    adapter = _two_mixtures(tmp_path / 'both', monkeypatch, [refused, ignited], method)
    alone = _two_mixtures(tmp_path / 'alone', monkeypatch, [ignited], method)
    listed = read_yaml_file(adapter.refused_points_path)
    assert (listed['points'], listed['refused']) == (2, 1)
    (entry,) = listed['refused_points']
    assert entry == {'reactor': 0, 'T': 1500.0, 'P': 1.0, 'phi': 1.0, 'refusal_name': 'APART_FROM_HEATING',
                     'refusal': OWN_REASON, 'horizon_ended': False}
    report = read_yaml_file(adapter.paths['SA IDT report'])
    if method == 'brute_force':
        (reported,) = report['points_without_nominal_idt']
    else:
        reported = report['reactors'][0]['points'][0]
        assert reported['idt'] is None and report['reactors'][0]['igniting'] == 1
    assert (reported['phi'], reported['T'], reported['refusal']) == (1.0, 1500.0, OWN_REASON)
    both, one = (read_yaml_file(each.paths['SA IDT dict']) for each in (adapter, alone))
    for token in ('kinetics', 'thermo'):
        assert not both[token]['IDT'][0].get(1.0, {}).get(1.0, {}).get(1500.0)
        coefficients = both[token]['IDT'][0][2.0][1.0][1000.0]
        assert len(coefficients) > 5 and coefficients == one[token]['IDT'][0][2.0][1.0][1000.0]


# ---------------------------------------------------------------------------
# The criteria of an experiment
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('start, rise', [(1200.0, 1500.0), (1500.0, 1400.0)],
                         ids=['half_reached_early', 'start_over_half'])
def test_belongs_half_of_the_maximum_is_half_of_the_rise(start, rise):
    """
    The half is at 1 ms, in the middle of the ignition. Half of the highest value, 1350 K, would be reached before it,
    and 1450 K at once. A species that starts at zero has the same half by both.
    """
    assert compute_source_defined_idt(TIMES, start + rise * STEP, '1/2 max') == pytest.approx(1e-3, rel=1e-3)
    assert compute_source_defined_idt(TIMES, 5e-3 * STEP, '1/2 max') == pytest.approx(1e-3, rel=1e-3)


def _compare_made_up(tmp_path, monkeypatch, traces, target, criterion, **tolerances):
    """
    Compare an experiment with one point for each made-up trace, at 1200 K, 1201 K and so on. ``tolerances`` are the
    ``rtol`` and ``atol`` of the adapter if they are not its own. Returns the result.
    """
    adapter = _adapter()
    for name, tolerance in tolerances.items():
        setattr(adapter, name, tolerance)
    monkeypatch.setattr(adapter, 'simulate_idt_for_a_point', lambda t, **kwargs: traces[round(t - 1200)][0])
    points = _shock_tube_points(criterion, [(1200.0 + i, 10.0) for i in range(len(traces))])
    for point in points:
        point['ignition_definition']['target'] = target
    return _compare(adapter, tmp_path, points)


@pytest.mark.parametrize('radicals, criterion, expected', [
    (ON_THE_RISE, 'max', 1.01e-3), (ON_THE_RISE, '1/2 max', 0.99e-3),
    (ON_THE_RISE, 'd/dt max', 1.00e-3), (ON_THE_RISE, 'd/dt max extrapolated', 0.98e-3),
    (LATE_PEAK, 'max', None), (LATE_PEAK, '1/2 max', None), (LATE_PEAK, 'd/dt max', 1.00e-3),
    (EARLY, 'max', None), (EARLY, '1/2 max', None), (EARLY, 'd/dt max', None), (EARLY, 'd/dt max extrapolated', None),
    (HALF_ON_THE_RISE, '1/2 max', 1.01e-3),
], ids=['on_the_rise-max', 'on_the_rise-half', 'on_the_rise-slope', 'on_the_rise-extrapolated',
        'late_peak-max', 'late_peak-half', 'late_peak-slope',
        'early-max', 'early-half', 'early-slope', 'early-extrapolated', 'half_on_the_rise-half'])
def test_belongs_the_event_of_a_species_in_an_experiment(tmp_path, monkeypatch, radicals, criterion, expected):
    """
    The time by OH has to lie on the temperature rise, by each criterion. The late peak is a real one, since OH falls
    after it, so this rule alone refuses it. For half of the maximum it is the time that counts, not the peak.
    """
    result = _compare_made_up(tmp_path, monkeypatch, [_trace(radicals)], 'OH', criterion)
    (point,) = result['points']
    if expected is not None:
        assert point['refusal'] is None and point['idt_sim'] == pytest.approx(expected, rel=1e-2)
        return
    assert point['idt_sim'] is None
    assert point['refusal']['reason'] == EXPERIMENT_REASON
    assert 'not on the temperature rise' in point['refusal']['detail']


@pytest.mark.parametrize('target', ['temperature', 'pressure', 'OH'])
def test_belongs_a_maximum_on_a_flat_end_is_refused(tmp_path, monkeypatch, target):
    """After the ignition nothing changes any more, and a hair at 0.5 s makes the highest sample."""
    hair = 1e-7 * _bump(0.5, 1e-3)
    history = _trace(5e-3 * STEP * (1 + hair), HOT + 1500 * hair)
    (point,) = _compare_made_up(tmp_path, monkeypatch, [history], target, 'max')['points']
    assert point['idt_sim'] is None
    assert point['refusal']['reason'] == EXPERIMENT_REASON and 'flat end' in point['refusal']['detail']


def test_belongs_a_maximum_at_a_peak_of_the_temperature(tmp_path, monkeypatch):
    """The temperature has a real peak just after the ignition, at 1.05 ms: that is its time."""
    history = _trace(ON_THE_RISE, HOT + 100 * _bump(1.05e-3, 3e-5))
    (point,) = _compare_made_up(tmp_path, monkeypatch, [history], 'temperature', 'max')['points']
    assert point['refusal'] is None and point['idt_sim'] == pytest.approx(1.05e-3, rel=1e-2)


@pytest.mark.parametrize('adaptive_sampling', [True, False])
@pytest.mark.parametrize('criterion', ['max', '1/2 max'])
def test_belongs_a_run_that_still_rises_is_not_resolved_by_a_solver_that_stands_still(criterion, adaptive_sampling):
    """The run ends in the ignition. Samples after it at which the time did not move show nothing more."""
    times = np.arange(1, 70) * 1e-5
    temperatures = 1000 + 1500 / (1 + np.exp(-(times - 0.702e-3) / 2e-5))
    resolved = [source_defined_idt_is_resolved(np.append(times, [times[-1]] * stalls),
                                               np.append(temperatures, [temperatures[-1]] * stalls),
                                               criterion, 'temperature', adaptive_sampling=adaptive_sampling)
                for stalls in (0, 1, 40)]
    assert resolved == [False, False, False]


def test_belongs_a_refused_point_of_an_experiment_is_counted(tmp_path, monkeypatch):
    """The refused point has the new reason, which is counted once, and the mean error is that of the other point."""
    result = _compare_made_up(tmp_path, monkeypatch, [_trace(EARLY), _trace(ON_THE_RISE)], 'OH', 'd/dt max')
    refused, compared = result['points']
    assert compared['idt_sim'] == pytest.approx(1e-3, rel=1e-2)
    assert result['rmse_log'] == abs(compared['log10_error'])
    assert result['refusals_by_reason'] == {EXPERIMENT_REASON: 1}
    assert (result['n_points'], result['n_matched'], result['n_refused']) == (2, 1, 1)
    assert (refused['idt_sim'], refused['log10_error']) == (None, None)
    assert refused['refusal'] == {'reason': EXPERIMENT_REASON, 'detail': refused['refusal']['detail']}
    assert 'OH' in refused['refusal']['detail'] and '9.333e-05 s' in refused['refusal']['detail']


# ---------------------------------------------------------------------------
# Rows of the rules that no other test holds
# ---------------------------------------------------------------------------

def test_loops_the_extrapolated_time_of_an_experiment_is_judged_by_its_steepest_sample(tmp_path, monkeypatch):
    """
    OH grows slowly from the start and steeply at 1 ms. The crossing, at 0.84 ms, is before the temperature rise, and
    the steepest sample is on it: the point has its time.
    """
    radicals = 8e-3 * np.minimum(TIMES / 1e-3, 1.0) + 2e-3 * STEP
    (point,) = _compare_made_up(tmp_path, monkeypatch, [_trace(radicals)], 'OH', 'd/dt max extrapolated')['points']
    assert point['refusal'] is None and point['idt_sim'] == pytest.approx(0.84e-3, rel=2e-2)


def test_loops_a_late_highest_temperature_is_refused_also_if_it_falls_again(tmp_path, monkeypatch):
    """The highest temperature is at 0.1 s, long after the ignition. A fall after it makes a peak of a species only."""
    history = _trace(ON_THE_RISE, HOT + 300 * _bump(0.1, 0.06))
    (point,) = _compare_made_up(tmp_path, monkeypatch, [history], 'temperature', 'max')['points']
    assert point['idt_sim'] is None and point['refusal']['reason'] == EXPERIMENT_REASON
    assert 'flat end' in point['refusal']['detail']


def test_loops_a_species_with_a_real_peak_keeps_its_time_after_a_slow_last_rise(tmp_path, monkeypatch):
    """
    OH is at 99 % of its rise at 0.96 ms and creeps up to a peak at 1.07 ms, over 5 % later, but it falls after it. So
    this is no flat end, and the peak is on the temperature rise.
    """
    creep = 0.99 + 0.01 * _bump(1.07e-3, 5e-5)
    fall = np.where(TIMES > 1.07e-3, 0.5 + 0.5 * _bump(1.07e-3, 5e-4), 1.0)
    radicals = 1e-2 / (1 + np.exp(-(TIMES - 0.95e-3) / 2e-6)) * creep * fall
    (point,) = _compare_made_up(tmp_path, monkeypatch, [_trace(radicals)], 'OH', 'max')['points']
    assert point['refusal'] is None and point['idt_sim'] == pytest.approx(1.07e-3, rel=5e-3)


def _late_peak_that_falls_by(part):
    """
    OH rises by 0.01, is at 99 % of it at 0.96 ms, creeps up to its peak at 1.07 ms, over 5 % later, and falls after it
    by this part of the rise.
    """
    creep = np.where(TIMES > 1.07e-3, 1.0, 0.99 + 0.01 * _bump(1.07e-3, 5e-5))
    fall = np.where(TIMES > 1.07e-3, 1 - part * (1 - _bump(1.07e-3, 5e-4)), 1.0)
    return 1e-2 / (1 + np.exp(-(TIMES - 0.95e-3) / 2e-6)) * creep * fall


@pytest.mark.parametrize('rtol, part, is_peak', [
    (1e-9, 2e-6, True), (1e-9, 5e-7, False), (1e-8, 2e-5, True), (1e-8, 5e-6, False), (1e-6, 2e-3, True),
    (1e-6, 5e-4, False), (5e-10, 0.2, True), (5e-10, 0.05, False), (1e-5, 0.2, True), (1e-5, 0.05, False)])
def test_peak_falls_by_more_than_the_noise_of_the_solver(tmp_path, monkeypatch, rtol, part, is_peak):
    """
    A fall of twice the limit makes a peak, and one of half the limit does not. The limit is 1000 times the relative
    tolerance from 1e-9 to 1e-6, and 10 % of the rise at the two tolerances outside this range.
    """
    history = _trace(_late_peak_that_falls_by(part))
    (point,) = _compare_made_up(tmp_path, monkeypatch, [history], 'OH', 'max', rtol=rtol, atol=1e-20)['points']
    if is_peak:
        assert point['refusal'] is None and point['idt_sim'] == pytest.approx(1.07e-3, rel=5e-3)
    else:
        assert point['idt_sim'] is None
        assert point['refusal']['reason'] == EXPERIMENT_REASON and 'flat end' in point['refusal']['detail']


@pytest.mark.parametrize('atol, second_try, has_time', [(1e-2 / 1100, {}, True), (2e-5, {}, False),
                                                        (2e-5, {'second_try_atol': 2e-7}, True)],
                         ids=['1100_times', '500_times', '500_times-second_try'])
def test_peak_of_a_species_that_rises_above_the_absolute_tolerance(tmp_path, monkeypatch, atol, second_try, has_time):
    """
    OH rises by 0.01 and falls by 20 % of it. A rise of under 1000 times the absolute tolerance has no time. If the
    trace is that of a second try, the tolerance of this try counts, 1/100 of the adapter's.
    """
    history, label = _trace(_late_peak_that_falls_by(0.2))
    history.meta = second_try
    (point,) = _compare_made_up(tmp_path, monkeypatch, [(history, label)], 'OH', 'max', rtol=1e-8, atol=atol)['points']
    if has_time:
        assert point['refusal'] is None and point['idt_sim'] == pytest.approx(1.07e-3, rel=5e-3)
    else:
        assert point['idt_sim'] is None and point['refusal']['reason'] == EXPERIMENT_REASON
        assert 'rises by 0.01 only' in point['refusal']['detail']
        assert 'absolute tolerance of the solver, 2e-05' in point['refusal']['detail']


@pytest.mark.parametrize('model, mix, conditions', [
    (H2_AIR_MODEL, {'H2(1)': ('[H][H]', 0.2959), 'O2(2)': ('[O][O]', 0.1479), 'N2': ('N#N', 0.5562)}, HOT_AIR),
    (H2_MODEL, {'H2(1)': ('[H][H]', 0.0067), 'O2(2)': ('[O][O]', 0.0033), 'Ar': ('[Ar]', 0.99)}, [(1200.0, 40.0)]),
], ids=['air', 'argon'])
def test_peak_of_oh_in_hot_hydrogen_has_a_time(tmp_path, model, mix, conditions):
    """
    T3's own runs. OH has a smooth peak, falls by under 10 % and stays there. The time is that of the peak and not of
    noise, since a relative tolerance of 1e-9 gives the same one as 1e-8.
    """
    times = dict()
    for rtol in (1e-8, 1e-9):
        t3 = _make_t3(tmp_path / f'{rtol:g}', model, {label: x for label, (_, x) in mix.items()}, max_idt=1.0)
        t3.rmg['model'].update({'atol': 1e-20, 'rtol': rtol})
        for species, (smiles, _) in zip(t3.rmg['species'], mix.values()):
            species['smiles'] = smiles
        given = _shock_tube_points('max', conditions)
        for point in given:
            point['ignition_definition']['target'] = 'OH'
            point['composition'] = [{'smiles': smiles, 'mole_fraction': x} for smiles, x in mix.values()]
        points = _compare(_make_adapter(t3, method='CanteraIDT'), tmp_path, given)['points']
        refused = {condition: point['refusal'] for condition, point in zip(conditions, points) if point['refusal']}
        assert refused == {}
        times[rtol] = [point['idt_sim'] for point in points]
    assert len(times[1e-8]) == len(conditions)
    assert times[1e-8] == pytest.approx(times[1e-9], rel=1e-2)


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_radical_dt'])
def test_loops_a_run_that_ends_while_it_heats_is_refused_as_that(criterion):
    """
    The steepest rise of OH is long before the heat, and the run ends in the heat. The reason is the one that a longer
    max_idt can mend, and not that of an event apart from the heating.
    """
    history, label = _trace(EARLY)
    detection = find_idt_index(history[:int(np.searchsorted(TIMES, 1e-3))], label, criterion)
    assert detection.refusal.value == 'trace ended while the mixture was still heating'
