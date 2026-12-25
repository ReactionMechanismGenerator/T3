#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_pdep test_chebyshev
"""

import math
import os
import re

import pytest

from t3.common import TEST_DATA_BASE_PATH
from t3.pdep.chebyshev import (ChebyshevFit,
                               ChebyshevRangeError,
                               RateTable,
                               measure_fit_agreement,
                               parse_arkane_rate_tables,
                               )
from t3.pdep.parser import parse_arkane_pdep_output_file

PDEP_ME_DIR = os.path.join(TEST_DATA_BASE_PATH, 'pdep_me')
SUCCESS_OUTPUT = os.path.join(PDEP_ME_DIR, 'success', 'output.py')
OVERLAPPING_OUTPUT = os.path.join(PDEP_ME_DIR, 'overlapping_channels', 'output.py')
MULTI_OUTPUT = os.path.join(PDEP_ME_DIR, 'success_multi', 'output.py')


def _success_fit() -> ChebyshevFit:
    """The real Arkane 6x4 Chebyshev fit of the ``success`` fixture (300-2100 K, 0.1-100 bar)."""
    reaction = parse_arkane_pdep_output_file(SUCCESS_OUTPUT)[0]
    return ChebyshevFit.from_kinetics_params(reaction.kinetics_params)


# --- The refusal: no evaluation outside the fitted range ---

@pytest.mark.parametrize('temperature, pressure', [
    (299.0, 1.0),      # below Tmin
    (2101.0, 1.0),     # above Tmax
    (1000.0, 0.099),   # below Pmin
    (1000.0, 101.0),   # above Pmax
    (250.0, 0.01),     # both below
])
def test_evaluation_outside_the_fitted_range_is_refused(temperature, pressure):
    """A Chebyshev fit evaluated outside [Tmin, Tmax] x [Pmin, Pmax] diverges silently, so T3
    refuses the evaluation rather than return a number."""
    fit = _success_fit()
    with pytest.raises(ChebyshevRangeError) as exc:
        fit.log10_k(temperature, pressure)
    message = str(exc.value)
    assert '300' in message and '2100' in message
    assert '0.1' in message and '100' in message


def test_out_of_range_refusal_is_a_value_error():
    """Callers that already handle ValueError keep handling the refusal."""
    assert issubclass(ChebyshevRangeError, ValueError)


@pytest.mark.parametrize('temperature, pressure', [(300.0, 0.1), (2100.0, 100.0), (300.0, 100.0),
                                                   (2100.0, 0.1)])
def test_evaluation_at_the_bounds_is_allowed(temperature, pressure):
    """The fitted range is closed: its four corners are inside it."""
    assert math.isfinite(_success_fit().log10_k(temperature, pressure))


@pytest.mark.parametrize('temperature, pressure', [(float('nan'), 1.0), (1000.0, float('inf')),
                                                   (0.0, 1.0), (1000.0, -1.0)])
def test_non_physical_condition_is_refused(temperature, pressure):
    with pytest.raises(ValueError):
        _success_fit().log10_k(temperature, pressure)


def test_tolerance_admits_rounding_and_evaluates_at_the_bound():
    """A condition within ``rtol`` of a bound (e.g. Arkane's 4-significant-figure pressure labels)
    is admitted and evaluated AT the bound, never beyond it; without the tolerance it is refused."""
    fit = _success_fit()
    just_below = 0.1 * (1.0 - 1.0e-4)
    with pytest.raises(ChebyshevRangeError):
        fit.log10_k(1000.0, just_below)
    assert fit.log10_k(1000.0, just_below, rtol=5.0e-4) == fit.log10_k(1000.0, 0.1)


# --- The polynomial itself ---

def test_constant_fit_is_its_coefficient_everywhere():
    fit = ChebyshevFit(coeffs=((2.5,),), t_min=300.0, t_max=3200.0, p_min=0.01, p_max=100.0)
    assert fit.log10_k(300.0, 0.01) == 2.5
    assert fit.log10_k(1234.0, 3.3) == 2.5


def test_reduced_coordinates_span_minus_one_to_one():
    """Reduced T runs from -1 at Tmin to +1 at Tmax in 1/T; reduced P from -1 at Pmin to +1 at Pmax
    in log10 P (RMG's own mapping)."""
    t_only = ChebyshevFit(coeffs=((0.0,), (1.0,)), t_min=300.0, t_max=3200.0, p_min=0.01, p_max=100.0)
    assert t_only.log10_k(300.0, 1.0) == pytest.approx(-1.0)
    assert t_only.log10_k(3200.0, 1.0) == pytest.approx(1.0)
    assert t_only.log10_k(2.0 / (1.0 / 300.0 + 1.0 / 3200.0), 1.0) == pytest.approx(0.0, abs=1e-12)
    p_only = ChebyshevFit(coeffs=((0.0, 1.0),), t_min=300.0, t_max=3200.0, p_min=0.01, p_max=100.0)
    assert p_only.log10_k(1000.0, 0.01) == pytest.approx(-1.0)
    assert p_only.log10_k(1000.0, 100.0) == pytest.approx(1.0)
    assert p_only.log10_k(1000.0, 1.0) == pytest.approx(0.0, abs=1e-12)


def test_higher_order_terms_follow_the_chebyshev_recurrence():
    """T_3(x) = 4x^3 - 3x, evaluated at a reduced temperature of 0.5 (and T_0 in pressure)."""
    fit = ChebyshevFit(coeffs=((0.0,), (0.0,), (0.0,), (1.0,)),
                       t_min=300.0, t_max=3200.0, p_min=0.01, p_max=100.0)
    x = 0.5
    temperature = 2.0 / (x * (1.0 / 3200.0 - 1.0 / 300.0) + 1.0 / 3200.0 + 1.0 / 300.0)
    assert fit.log10_k(temperature, 1.0) == pytest.approx(4 * x ** 3 - 3 * x)


# --- Reading a fit from parsed Arkane kinetics ---

def test_from_kinetics_params_reads_the_success_fixture():
    fit = _success_fit()
    assert (fit.t_min, fit.t_max, fit.p_min, fit.p_max) == (300.0, 2100.0, 0.1, 100.0)
    assert len(fit.coeffs) == 6 and all(len(row) == 4 for row in fit.coeffs)
    assert fit.coeffs[0][0] == -31.1515


def test_from_kinetics_params_converts_pressure_units():
    params = {'coeffs': [[1.0]], 'Tmin': (300, 'K'), 'Tmax': (3200, 'K'),
              'Pmin': (1000.0, 'Pa'), 'Pmax': (1.0e7, 'Pa')}
    fit = ChebyshevFit.from_kinetics_params(params)
    assert fit.p_min == pytest.approx(0.01) and fit.p_max == pytest.approx(100.0)


@pytest.mark.parametrize('params', [
    {'coeffs': [[1.0]], 'Tmin': (300, 'degC'), 'Tmax': (3200, 'K'), 'Pmin': (0.01, 'bar'),
     'Pmax': (100, 'bar')},                                                           # unknown unit
    {'coeffs': [[1.0, 2.0], [3.0]], 'Tmin': (300, 'K'), 'Tmax': (3200, 'K'), 'Pmin': (0.01, 'bar'),
     'Pmax': (100, 'bar')},                                                           # ragged
    {'coeffs': [[None]], 'Tmin': (300, 'K'), 'Tmax': (3200, 'K'), 'Pmin': (0.01, 'bar'),
     'Pmax': (100, 'bar')},                                                           # rejected solve
    {'coeffs': [[1.0]], 'Tmin': (3200, 'K'), 'Tmax': (300, 'K'), 'Pmin': (0.01, 'bar'),
     'Pmax': (100, 'bar')},                                                           # inverted range
    {'coeffs': [[1.0]], 'Tmax': (3200, 'K'), 'Pmin': (0.01, 'bar'), 'Pmax': (100, 'bar')},  # no Tmin
])
def test_from_kinetics_params_refuses_an_unusable_fit(params):
    with pytest.raises(ValueError):
        ChebyshevFit.from_kinetics_params(params)


# --- The master-equation tables Arkane prints above each pdepreaction ---

def test_parse_rate_tables_reads_the_success_fixture():
    tables = parse_arkane_rate_tables(SUCCESS_OUTPUT)
    assert len(tables) == 1
    table = tables[0]
    assert table.published is True
    assert table.temperatures[0] == 302.491 and table.temperatures[-1] == 1985.54
    assert len(table.temperatures) == 8
    assert table.pressures == (0.1184, 0.4153, 3.162, 24.08, 84.45)
    assert table.rates[0][0] == 3.827e-66 and table.rates[-1][-1] == 8.464e+02


def test_parse_rate_tables_marks_commented_duplicates_unpublished():
    """Arkane prints a table for every net reaction but comments out the duplicate reverse
    pdepreaction, so only the tables followed by a live pdepreaction pair with a parsed reaction."""
    tables = parse_arkane_rate_tables(OVERLAPPING_OUTPUT)
    assert len(tables) == 24
    assert sum(table.published for table in tables) == 15
    assert len(parse_arkane_pdep_output_file(OVERLAPPING_OUTPUT)) == 15


def test_fit_reproduces_its_own_arkane_table():
    """The real 6x4 fit reproduces the 8x5 ME table it was fitted to within 0.02 decades."""
    reactions = parse_arkane_pdep_output_file(SUCCESS_OUTPUT)
    agreements = measure_fit_agreement(SUCCESS_OUTPUT, reactions)
    assert len(agreements) == 1
    agreement = agreements[0]
    assert agreement.reaction_index == 0
    assert agreement.node_count == 40
    assert 0.0 < agreement.max_abs_delta_log10_k < 0.02
    assert 302.491 <= agreement.temperature <= 1985.54


def test_fit_agreement_covers_every_published_reaction():
    """12 live reactions and 3 commented duplicates: each live fit pairs with its own table."""
    reactions = parse_arkane_pdep_output_file(MULTI_OUTPUT)
    agreements = measure_fit_agreement(MULTI_OUTPUT, reactions)
    assert [a.reaction_index for a in agreements] == list(range(12))
    assert all(0.0 < a.max_abs_delta_log10_k < 0.30 for a in agreements)


def test_fit_agreement_refuses_a_rejected_solve():
    """An all-None coefficient block (a rejected CSE solve) is not a fit to measure."""
    reactions = parse_arkane_pdep_output_file(OVERLAPPING_OUTPUT)
    with pytest.raises(ValueError, match='finite'):
        measure_fit_agreement(OVERLAPPING_OUTPUT, reactions)


def test_fit_agreement_refuses_a_table_node_outside_the_fit_range(tmp_path):
    """A table node outside the fit's own range would need an extrapolated rate to compare against;
    the measurement refuses it instead."""
    with open(SUCCESS_OUTPUT) as f:
        text = f.read()
    tampered = tmp_path / 'output.py'
    tampered.write_text(text.replace("Tmax = (2100, 'K')", "Tmax = (1500, 'K')"))
    with pytest.raises(ChebyshevRangeError):
        measure_fit_agreement(str(tampered), parse_arkane_pdep_output_file(str(tampered)))


def test_fit_agreement_refuses_unpaired_tables(tmp_path):
    """Without a table per published reaction there is nothing to measure the fit against."""
    with open(SUCCESS_OUTPUT) as f:
        text = f.read()
    stripped = tmp_path / 'output.py'
    stripped.write_text('\n'.join(line for line in text.splitlines() if not line.startswith('#   ')))
    with pytest.raises(ValueError, match='table'):
        measure_fit_agreement(str(stripped), parse_arkane_pdep_output_file(str(stripped)))


def test_fit_agreement_refuses_a_non_positive_table_rate(tmp_path):
    with open(SUCCESS_OUTPUT) as f:
        text = f.read()
    tampered = tmp_path / 'output.py'
    tampered.write_text(text.replace('3.827e-66', '0.000e+00'))
    with pytest.raises(ValueError, match='positive'):
        measure_fit_agreement(str(tampered), parse_arkane_pdep_output_file(str(tampered)))


@pytest.mark.parametrize('missing', ['rows', 'columns'])
def test_fit_agreement_refuses_an_empty_table(tmp_path, missing):
    """A table without a temperature row or without a pressure column holds no rate to compare."""
    with open(SUCCESS_OUTPUT) as f:
        lines = f.read().splitlines()
    damaged, changed = [], 0
    for line in lines:
        if re.match(r'^#\s+\d+\.\d+\s', line):
            changed += 1
            if missing == 'columns':
                damaged.append(f'#       {line.split()[1]}')
        elif missing == 'columns' and 'T / P' in line:
            # Fewer than two trailing spaces would not read as a table header.
            damaged.append('#         T / P   ')
        else:
            damaged.append(line)
    assert changed == 8
    path = tmp_path / 'output.py'
    path.write_text('\n'.join(damaged) + '\n')
    with pytest.raises(ValueError, match='Empty'):
        measure_fit_agreement(str(path), parse_arkane_pdep_output_file(str(path)))


def test_fit_agreement_refuses_to_compare_nothing(monkeypatch):
    """The measurement itself refuses a table with no rate, whatever the parser returns."""
    empty = RateTable(temperatures=(), pressures=(0.1, 1.0), rates=(), published=True)
    monkeypatch.setattr('t3.pdep.chebyshev.parse_arkane_rate_tables', lambda output_path: [empty])
    with pytest.raises(ValueError, match='no ME table rate'):
        measure_fit_agreement(SUCCESS_OUTPUT, parse_arkane_pdep_output_file(SUCCESS_OUTPUT))
