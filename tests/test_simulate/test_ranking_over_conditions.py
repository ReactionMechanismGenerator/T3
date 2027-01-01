#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_ranking_over_conditions module

With several conditions each parameter takes one place in the ranking, and the check of the coefficients still divides by
the leading one of each condition.
"""

from unittest import mock

import numpy as np
import pytest

from t3.simulate.sa_check import check_sa_coefficients, compare_with_finite_differences, get_top_sa_parameters
from tests.test_simulate.test_sensitivity_accuracy import H2_MIX, H2_MODEL, _chosen_reactions, _run_sa


# ---------------------------------------------------------------------------
# The ranking
# ---------------------------------------------------------------------------

def _section(*conditions):
    """One observable, with a series of two times per parameter: 0 and then the given value."""
    return [{'OH': {parameter: np.array([0.0, value]) for parameter, value in condition.items()}}
            for condition in conditions]


def _ranked(section, top, threshold=None):
    """The parameter, the largest coefficient, and the condition of each entry."""
    return [(entry.parameter, entry.max_sa, entry.condition)
            for entry in get_top_sa_parameters(section, top, threshold)['OH']]


def test_a_parameter_takes_one_place_by_its_largest_coefficient():
    """Parameter 1 leads at each condition. It takes the first place alone, with the condition of its largest value."""
    section = _section({1: 8.0, 2: 1.0, 3: 0.5}, {1: -9.0, 2: -2.0, 3: 0.4}, {1: 7.0, 2: 1.5, 3: 0.6, 4: 3.0})
    assert _ranked(section, 3) == [(1, 9.0, 1), (4, 3.0, 2), (2, 2.0, 1)]
    assert _ranked(section, 10) == [(1, 9.0, 1), (4, 3.0, 2), (2, 2.0, 1), (3, 0.6, 2)]
    assert _ranked(section, 10, threshold=2.0) == [(1, 9.0, 1), (4, 3.0, 2)]
    assert _ranked(section, 0) == []


def test_equal_coefficients_give_the_first_condition():
    """The same largest value at two conditions: the entry is that of the first one."""
    assert _ranked(_section({'H2': 2.0}, {'H2': -2.0}), 10) == [('H2', 2.0, 0)]


def test_a_coefficient_that_is_no_number_hides_no_other():
    """A parameter without a number at the first condition is ranked by its value at the second one."""
    assert _ranked(_section({1: np.nan, 2: 1.0}, {1: 3.0, 2: 0.5}), 10, threshold=0.01) == [(1, 3.0, 1), (2, 1.0, 0)]


def test_one_condition_is_ranked_as_before():
    """With one condition each parameter has one entry, in the order of the coefficients."""
    assert _ranked(_section({1: 0.3, 2: -0.5, 3: 0.4}), 2) == [(2, 0.5, 0), (3, 0.4, 0)]


@pytest.fixture(scope='module')
def nine_conditions(tmp_path_factory):
    """T3's SA of H2 at three temperatures and three pressures, at given temperatures."""
    return _run_sa(tmp_path_factory.mktemp('nine'), H2_MODEL, H2_MIX, ['H', 'OH'], T=[800, 1000, 1500], P=[1, 10, 100],
                   time=1e-3)


@pytest.mark.parametrize('observable', ['H(3)', 'OH(4)'])
def test_t3_takes_as_many_reactions_as_the_input_says(nine_conditions, observable):
    """More than ten reactions are above the threshold: T3 takes ten different ones, by the largest coefficients."""
    t3, adapter = nine_conditions
    assert len(t3.sa_dict['kinetics']) == len(adapter.conditions) == 9
    largest = dict()
    for condition in t3.sa_dict['kinetics']:
        for reaction, series in condition[observable].items():
            largest[reaction] = max(largest.get(reaction, 0.0), np.abs(series).max())
    assert sum(value > t3.t3['sensitivity']['SA_threshold'] for value in largest.values()) > 10
    taken = _chosen_reactions(t3, observable)
    assert len(set(taken)) == 10
    assert taken == sorted(largest, key=largest.get, reverse=True)[:10]


# ---------------------------------------------------------------------------
# The check of the coefficients, with the energy on
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def ignitions(tmp_path_factory):
    """T3's SA of H2 with the energy on, at three temperatures."""
    return _run_sa(tmp_path_factory.mktemp('ignitions'), H2_MODEL, H2_MIX, ['H', 'OH'], method='CanteraConstantHP',
                   T=[800, 1000, 1500], time=1e-3, top_SA_species=5)


def _leading(section, condition, observable):
    """The parameter with the largest coefficient of one condition."""
    series = section[condition][observable]
    return max(series, key=lambda parameter: np.abs(series[parameter]).max())


def _copy(section):
    """A copy in which a series can be replaced without a change of the original."""
    return [{observable: dict(series) for observable, series in condition.items()} for condition in section]


def test_the_check_compares_with_the_leading_coefficient_of_the_condition(ignitions):
    """
    With the energy on, each coefficient is divided by the leading one of its condition, also if T3 chose that
    parameter for another condition. The check finds no mismatch.
    """
    t3, adapter = ignitions
    checks, not_checked = compare_with_finite_differences(adapter, t3.sa_dict, t3.t3['sensitivity'])
    assert checks and not_checked == 0
    for check in checks:
        section = t3.sa_dict['kinetics' if check.is_rate else 'thermo']
        condition, observable = check.entry.condition, check.observable
        series = section[condition][observable][_leading(section, condition, observable)]
        assert abs(check.leading[0]) == np.abs(series).max()
    mismatches = check_sa_coefficients(adapter, t3.sa_dict, t3.t3['sensitivity'], mock.Mock())
    assert mismatches == 0


def test_the_check_finds_a_wrong_coefficient_that_does_not_lead_its_condition(ignitions):
    """
    T3 chose one reaction for OH at 800 K, where another one leads, which it chose at another temperature. The first one
    gets the wrong sign, so that it keeps its place: one mismatch, and the warning names it.
    """
    t3, adapter = ignitions
    kinetics = _copy(t3.sa_dict['kinetics'])
    chosen = get_top_sa_parameters(kinetics, 10, 0.01)['OH(4)']
    at_800 = [entry.parameter for entry in chosen if entry.condition == 0]
    assert len(at_800) == 1
    wrong, leading = at_800[0], _leading(kinetics, 0, 'OH(4)')
    assert leading != wrong and leading in [entry.parameter for entry in chosen]
    kinetics[0]['OH(4)'][wrong] = -kinetics[0]['OH(4)'][wrong]
    logger = mock.Mock()
    mismatches = check_sa_coefficients(adapter, {**t3.sa_dict, 'kinetics': kinetics}, t3.t3['sensitivity'], logger)
    assert mismatches == 1
    ((warning,), _), = logger.warning.call_args_list
    assert f'OH(4) to k{wrong},' in warning


def test_the_check_does_not_divide_by_a_coefficient_that_is_no_number(ignitions):
    """
    The first reaction of the model has no number for OH at 800 K. T3 does not choose it there, and the check does not
    take it for the leading one: no mismatch.
    """
    t3, adapter = ignitions
    kinetics = _copy(t3.sa_dict['kinetics'])
    first = next(iter(kinetics[0]['OH(4)']))
    kinetics[0]['OH(4)'][first] = np.full_like(kinetics[0]['OH(4)'][first], np.nan)
    logger = mock.Mock()
    mismatches = check_sa_coefficients(adapter, {**t3.sa_dict, 'kinetics': kinetics}, t3.t3['sensitivity'], logger)
    assert mismatches == 0, logger.warning.call_args_list


@pytest.mark.parametrize('kind, number', [('kinetics', 'top_SA_reactions'), ('thermo', 'top_SA_species')])
def test_the_check_finds_a_wrong_coefficient_that_leads_its_condition_alone(ignitions, kind, number):
    """
    T3 takes one parameter for an observable, the leading one of its condition. Its coefficient is twice as large as it
    should be: the check does not compare it with itself alone, and finds the mismatch.
    """
    t3, adapter = ignitions
    sensitivity = {**t3.t3['sensitivity'], 'top_SA_reactions': 0, 'top_SA_species': 0, number: 1}
    section = _copy(t3.sa_dict[kind])
    (chosen,) = get_top_sa_parameters(section, 1)['OH(4)']
    mismatches = check_sa_coefficients(adapter, t3.sa_dict, sensitivity, mock.Mock())
    assert mismatches == 0
    section[chosen.condition]['OH(4)'][chosen.parameter] = 2 * section[chosen.condition]['OH(4)'][chosen.parameter]
    mismatches = check_sa_coefficients(adapter, {**t3.sa_dict, kind: section}, sensitivity, mock.Mock())
    assert mismatches > 0


def _check(coefficients, finite_differences, top=3, kind='kinetics'):
    """
    The check with the energy on, for one observable whose coefficients and finite differences are given: one dictionary
    of both per condition. A parameter without a finite difference is one whose run failed. No reactor runs.

    Returns the number of mismatches, the line of the log, and the warnings.
    """
    def get_finite_differences(adapter, condition, parameter, step, times):
        value = finite_differences[condition].get(parameter)
        return None if value is None else np.full((len(times), 1), value)

    adapter = mock.Mock(energy_on=True, supports_sa_check=True)
    adapter.model.species_index.return_value = 0
    times = [np.array([0.0, 1.0])] * len(coefficients)
    sa_dict = {'kinetics': list(), 'thermo': list(), 'time': times, kind: _section(*coefficients)}
    sensitivity = {'top_SA_reactions': top, 'top_SA_species': top, 'SA_threshold': 0.01}
    logger = mock.Mock()
    with mock.patch('t3.simulate.sa_check._get_finite_differences', side_effect=get_finite_differences):
        mismatches = check_sa_coefficients(adapter, sa_dict, sensitivity, logger)
    ((line,), _), = logger.info.call_args_list
    return mismatches, line, [call.args[0] for call in logger.warning.call_args_list]


def test_a_wrong_coefficient_that_leads_its_condition_alone_gives_the_warning():
    """At the first condition T3 takes only reaction 1, which leads there. Its coefficient is 100 and should be 50."""
    coefficients = [{1: 100.0, 2: 90.0, 3: 1.0, 4: 1.0}, {1: 10.0, 2: 200.0, 3: 80.0, 4: 60.0}]
    assert _ranked(_section(*coefficients), 3) == [(2, 200.0, 1), (1, 100.0, 0), (3, 80.0, 1)]
    mismatches, line, warnings = _check(coefficients, coefficients)
    assert mismatches == 0 and not warnings
    assert line.startswith('Checked 4 ') and 'not checked' not in line
    mismatches, _, warnings = _check(coefficients, [{**coefficients[0], 1: 50.0}, coefficients[1]])
    assert mismatches == 1 and len(warnings) == 1


def test_the_next_one_is_added_only_beside_a_leading_one_that_is_alone():
    """T3 takes reactions 1 and 3 at the first condition and 2 at the second: only there another one is compared."""
    coefficients = [{1: 100.0, 2: 90.0, 3: 80.0}, {1: 10.0, 2: 200.0, 3: 1.0}]
    assert _ranked(_section(*coefficients), 3) == [(2, 200.0, 1), (1, 100.0, 0), (3, 80.0, 0)]
    mismatches, line, _ = _check(coefficients, coefficients)
    assert mismatches == 0 and line.startswith('Checked 4 ')


def test_a_coefficient_of_zero_does_not_show_that_the_leading_one_is_right():
    """At the first condition T3 takes the leading species, whose 100 should be 50, and one that has no effect."""
    coefficients = [{'O2': 100.0, 'OH': 90.0, 'N2': 0.0}, {'O2': 10.0, 'OH': 200.0, 'N2': 0.0}]
    assert _ranked(_section(*coefficients), 3) == [('OH', 200.0, 1), ('O2', 100.0, 0), ('N2', 0.0, 0)]
    mismatches, _, _ = _check(coefficients, coefficients, kind='thermo')
    assert mismatches == 0
    mismatches, _, _ = _check(coefficients, [{**coefficients[0], 'O2': 50.0}, coefficients[1]], kind='thermo')
    assert mismatches == 1


@pytest.mark.parametrize('coefficients, finite_differences, number', [
    ({1: 100.0}, {1: 50.0}, 1),  # There is no second reaction.
    ({1: 100.0, 2: np.nan}, {1: 50.0, 2: 90.0}, 1),  # The second one has no number.
    ({1: 100.0, 2: 90.0}, {1: 50.0}, 2),  # The run of the second one fails.
    ({1: 100.0, 2: 90.0}, {2: 50.0}, 2),  # The run of the leading one fails.
])
def test_a_coefficient_with_no_other_to_compare_with_is_not_checked(coefficients, finite_differences, number):
    """It is not divided by itself and found right: the line says that it is not checked, and nothing was checked."""
    mismatches, line, warnings = _check([coefficients], [finite_differences], top=1)
    assert mismatches is None and not warnings
    assert line.startswith('Checked 0 ') and f' {number} not checked, ' in line


@pytest.mark.parametrize('coefficients, finite_differences, checked, not_checked', [
    ({'H2': np.nan, 'O2': 4.0, 'OH': 2.0}, {'H2': 3.0, 'O2': 4.0, 'OH': 2.0}, 3, ''),
    ({'H2': np.nan, 'O2': 4.0}, {'H2': 3.0, 'O2': 2.0}, 1, ' 1 not checked, '),
])
def test_the_check_does_not_divide_by_a_chosen_coefficient_that_is_no_number(coefficients, finite_differences, checked,
                                                                            not_checked):
    """
    A species needs no least coefficient to be chosen, so one without a number may be. It is the one mismatch: the
    others are not divided by it, and it does not show whether the leading one is right.
    """
    mismatches, line, warnings = _check([coefficients], [finite_differences], kind='thermo')
    assert mismatches == 1 and 'OH to H(H2)' in warnings[0]
    assert line.startswith(f'Checked {checked} ') and not_checked in line
