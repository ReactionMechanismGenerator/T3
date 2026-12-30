#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_step_noise module

The time of an ignition lies between the samples, so the steps that the solver chooses do not move it.
"""

from functools import partial

import numpy as np
import pytest
from arc.common import read_yaml_file

from t3.simulate.cantera_base import _steepest_rise_index
from t3.simulate.cantera_idt import detect_idt, find_time_of_steepest_rise, perturb_reaction_rate_coefficient
from t3.utils.cantera_network import changed_model, load_model
from tests.test_simulate.test_sensitivity_accuracy import CH4_MIX, CH4_MODEL, _make_adapter, _make_t3
from tests.test_simulate.test_stalled_solver import _time_history

CENTER, WIDTH = 1e-4, 1e-6
# Methane and oxygen as in air, in 95 % nitrogen.
FUEL_AND_OXYGEN = {label: x for label, x in CH4_MIX.items() if label != 'N2'}
DILUTE_MIX = {**{label: x / sum(FUEL_AND_OXYGEN.values()) * 0.05 for label, x in FUEL_AND_OXYGEN.items()}, 'N2': 0.95}
# By a reference that shares no code with T3, none of these reactions moves the ignition time of this mixture, by OH, by
# over 7e-5 of it when its rate goes up by 5 %.
WITHOUT_EFFECT = [109, 123, 155, 188, 53, 12, 222, 66]


def _rise(times):
    """A rise that is steepest at ``CENTER``."""
    return 1750 + 750 * np.tanh((times - CENTER) / WIDTH)


def _random_steps(rng, step=0.1 * WIDTH, n=300):
    """Sample times around ``CENTER`` with steps that differ, as those of a solver do."""
    times = np.cumsum(step * np.exp(rng.normal(0, 0.3, n)))
    return times - times[n // 2] + CENTER + rng.uniform(-1, 1) * step


def _time(times, values):
    """The time of the steepest rise of a whole trace."""
    return find_time_of_steepest_rise(times, values, _steepest_rise_index(times, values))


def test_step_noise_the_time_does_not_depend_on_the_steps():
    """On 100 choices of the steps, the time stays within 1 % of the width of the rise. The steepest sample does not."""
    rng = np.random.default_rng(311)
    traces = [_random_steps(rng) for _ in range(100)]
    samples = np.array([times[_steepest_rise_index(times, _rise(times))] for times in traces])
    found = np.array([_time(times, _rise(times)) for times in traces])
    assert np.max(np.abs(samples - CENTER)) > 0.08 * WIDTH
    assert np.max(np.abs(found - CENTER)) < 0.01 * WIDTH


@pytest.mark.parametrize('criterion', ['max_dTdt', 'max_dOHdt'])
def test_step_noise_the_detection_gives_that_time(criterion):
    """``detect_idt`` gives the time of the series that it watches, and the index stays that of the sample."""
    times = _random_steps(np.random.default_rng(1))
    later = 1e-9 + 5e-3 / (1 + np.exp(-2 * (times - CENTER - 0.5 * WIDTH) / WIDTH))
    idt, detection = detect_idt(_time_history(times, _rise(times), later), radical_label='OH', criterion=criterion)
    values = _rise(times) if criterion == 'max_dTdt' else later
    assert detection.index == _steepest_rise_index(times, values)
    expected = CENTER + (0 if criterion == 'max_dTdt' else 0.5 * WIDTH)
    assert idt == pytest.approx(expected, abs=0.01 * WIDTH)


@pytest.mark.parametrize('beside, limit', [(-2, 0.01), (-1, 0.051), (0, 0.051), (1, 0.01), (2, 0.01)])
@pytest.mark.parametrize('step', [0.0, 1e-20])
def test_step_noise_a_stall_beside_the_steepest_rise(beside, limit, step):
    """
    The slopes at which the solver stood still are left out: a rise over such a step does not pull the time to it. With
    the stall right at the steepest rise, the slopes that are left lie on one side of it. The time is then the middle of
    the outermost one, half a step away.
    """
    times = CENTER + np.arange(-50, 51) * 0.1 * WIDTH
    at = 50 + beside
    # A jump over no time, too small to bend the slope before it.
    values = np.insert(_rise(times), at, _rise(times)[at] - 0.01)
    times = np.insert(times, at, times[at] - step)
    assert abs(_time(times, values) - CENTER) < limit * WIDTH


@pytest.mark.parametrize('before, after, expected', [(0, 2, 0.05), (1, 1, -0.05)])
def test_step_noise_two_intervals_give_the_middle_of_the_steepest(before, after, expected):
    """A trace of three samples has no parabola: the time is the middle of the steepest interval."""
    times = CENTER + np.arange(-before, after + 1) * 0.1 * WIDTH
    values = 1000 + 1500 * np.tanh((times - CENTER - expected * WIDTH) / WIDTH)
    assert _time(times, values) == pytest.approx(CENTER + expected * WIDTH, rel=1e-12)


def test_step_noise_no_vertex_gives_the_middle_of_the_steepest():
    """
    Slopes that bend upwards have a lowest point and no highest one. The lowest one lies elsewhere, since the two sides
    differ.
    """
    times = np.arange(1.0, 7.0)
    values = np.append(0.0, np.cumsum([5.0, 4.0, 5.1, 4.5, 5.0]))
    assert _steepest_rise_index(times, values) == 2
    assert find_time_of_steepest_rise(times, values, 2) == 3.5


def test_step_noise_the_time_stays_within_the_slopes_that_give_it():
    """A slope that is highest at the first interval and hardly bends has its vertex far before the trace."""
    times = np.arange(1.0, 7.0)
    values = np.append(0.0, np.cumsum([5.0, 4.9, 4.79, 4.67, 4.54]))
    assert _steepest_rise_index(times, values) == 0
    assert find_time_of_steepest_rise(times, values, 0) == 1.5


@pytest.mark.parametrize('criterion', ['max_dTdt', 'max_dOHdt'])
def test_step_noise_a_reaction_without_effect_does_not_move_the_ignition(tmp_path, criterion):
    """
    Dilute methane at 2200 K and 2 bar, with 5 % on one rate at a time, each without an effect: the time stays within
    1.5e-4 of itself. The threshold of 0.01 of a sensitivity is 5e-4 of it. The time of the steepest sample moves by
    more than that.
    """
    def ignition(name):
        t3 = _make_t3(tmp_path / name, CH4_MODEL, DILUTE_MIX, T=2200, P=2, max_idt=1.0, idt_criterion=criterion)
        t3.rmg['model']['atol'] = 1e-20
        adapter = _make_adapter(t3, method='CanteraIDT')
        adapter.simulate()
        return adapter.reactor_idt_dict[0][0][2][2200]

    nominal = ignition('nominal')
    moves = dict()
    for index in WITHOUT_EFFECT:
        change = partial(perturb_reaction_rate_coefficient, reaction_index=index)
        changed = change(load_model(CH4_MODEL))
        assert changed is True
        with changed_model(change):
            moves[index] = abs(ignition(str(index)) / nominal - 1)
    assert max(moves.values()) < 1.5e-4, moves


@pytest.mark.parametrize('criterion', ['max_dTdt', 'max_dOHdt'])
def test_step_noise_both_methods_give_the_same_time(tmp_path, criterion):
    """The run with sensitivities takes other steps than the one without, and gives the same time within 1.5e-4."""
    t3 = _make_t3(tmp_path, CH4_MODEL, DILUTE_MIX, T=2200, P=2, max_idt=1.0, idt_criterion=criterion,
                  idt_sa_method='forward')
    t3.rmg['model']['atol'] = 1e-20
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    adapter.get_sa_coefficients()
    (reactor,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    (point,) = reactor['points']
    assert point['idt'] == pytest.approx(adapter.reactor_idt_dict[0][0][2][2200], rel=1.5e-4)
