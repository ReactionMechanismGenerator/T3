#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_first_stage module

A run that ends between two stages of an ignition: T3 does not give the first stage as the ignition.
"""

import logging
import os
import re
from contextlib import contextmanager
from types import SimpleNamespace
from unittest import mock

import cantera as ct
import pytest
from arc.common import read_yaml_file

from t3.simulate import cantera_idt
from t3.simulate.cantera_base import Refusal
from t3.simulate.cantera_idt import Detection
from t3.utils.cantera_network import SolverStoppedError
from tests.test_simulate.test_sensitivity_accuracy import (CH4_MIX, CH4_MODEL, HEPTANE_MODEL, REAL_NETWORK, _log_lines,
                                                           _make_adapter, _make_t3, _stopping_networks)

HEPTANE_MIX = {'nc7h16': 1.0, 'o2': 11.0, 'n2': 41.36}
THIN_MIX = {'methane(1)': 1e-3 / 3, 'O2(2)': 2e-3 / 3, 'N2': 0.999}
BRUTE_FORCE = {'idt_sa_method': 'brute_force', 'max_sa_workers': 1,
               'idt_sa_top_rop_reactions': 2, 'idt_sa_top_rop_species': 1}


def _simulate(tmp_path, model, mix, T, P, end, method='CanteraIDT', **sensitivity):
    """Run ``simulate()`` for one point. Returns the T3 object, with a mock for its logger, the adapter and the time."""
    t3 = _make_t3(tmp_path, model, mix, T=T, P=P, max_idt=end, **sensitivity)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method=method)
    adapter.simulate()
    return t3, adapter, adapter.reactor_idt_dict[0][0][P][T]


def _partial_ignitions(adapter):
    """The entries of the file on the refused points for the points with longer runs, ``None`` if it has no such key."""
    return read_yaml_file(adapter.refused_points_path).get('partial_ignitions')


@contextmanager
def _counted_networks():
    """Yields the list of the solvers' networks that are made meanwhile, which is one for each run."""
    made = list()

    def make(reactors):
        made.append(REAL_NETWORK(reactors))
        return made[-1]

    with mock.patch.object(ct, 'ReactorNet', side_effect=make):
        yield made


@pytest.mark.parametrize('model, mix, T, end, method, first, part, expected', [
    (HEPTANE_MODEL, HEPTANE_MIX, 800, 1.6e-3, 'CanteraIDT', 9.669e-4, 0.077, 2.2832e-3),
    (CH4_MODEL, CH4_MIX, 1300, 3e-4, 'CanteraIDT', 1.27595e-4, 0.022, 7.2396e-4),
    (CH4_MODEL, CH4_MIX, 1300, 3e-4, 'CanteraRCM', 1.26654e-4, 0.019, 9.2507e-4),
], ids=['heptane', 'methane_constant_volume', 'methane_constant_pressure'])
def test_first_stage_is_not_given_as_the_ignition(tmp_path, model, mix, T, end, method, first, part, expected):
    """
    The run ends between the two stages. The time is that of the run to ten times the end, which ignited. The file has
    both runs, and T3's log has one warning.
    """
    t3, adapter, idt = _simulate(tmp_path, model, mix, T, 10, end, method)
    assert idt == pytest.approx(expected, rel=1e-3)
    (detection,) = adapter.detections.values()
    assert detection.independent_of_end is True and detection.max_idt == pytest.approx(10 * end)
    assert detection.part_of_full_reaction == pytest.approx(1, abs=0.02)
    first_run, longer_run = detection.runs
    assert first_run['idt'] == pytest.approx(first, rel=1e-3) and longer_run['idt'] == idt
    assert first_run['part_of_full_reaction'] == pytest.approx(part, rel=0.03)
    assert _partial_ignitions(adapter) == [{'reactor': 0, 'T': T, 'P': 10, 'phi': 0, 'runs': [first_run, longer_run],
                                            'moved': True, 'independent_of_end': True}]
    (warning,) = _log_lines(t3, 'warning', 'later ends')
    assert '1 of 1 IDT working points' in warning and '1 moved, 0 stayed' in warning
    assert adapter.refused_points_path in warning and 'reactor 0' not in warning


def test_first_stage_question_at_a_thin_mixture_that_ignited(tmp_path):
    """
    Methane in 99.9 % nitrogen gives its heat slowly, so the run ends with a third of the full reaction: one longer run,
    which keeps the time. It is an ignition, since the fuel is gone at that time.
    """
    with _counted_networks() as made:
        t3, adapter, idt = _simulate(tmp_path, CH4_MODEL, THIN_MIX, 2200, 1, 2e-3)
    assert idt == pytest.approx(4.622e-4, rel=5e-3)
    assert [network.time >= 0.02 for network in made] == [False, True]
    (detection,) = adapter.detections.values()
    assert detection.independent_of_end is True and detection.max_idt is None and len(detection.runs) == 2
    assert detection.runs[0]['part_of_full_reaction'] == pytest.approx(0.35, abs=0.02)
    assert detection.part_of_full_reaction == detection.runs[0]['part_of_full_reaction']
    assert _partial_ignitions(adapter) == [{'reactor': 0, 'T': 2200, 'P': 1, 'phi': 0, 'runs': list(detection.runs),
                                            'moved': False, 'independent_of_end': True}]
    (warning,) = _log_lines(t3, 'warning', '')
    assert '0 moved, 1 stayed' in warning
    trace = adapter._integrate_point(t=2200, p=1, x=THIN_MIX, infile=adapter.paths['cantera annotated'], max_idt=2e-3)
    # In the steepest interval, which begins at this sample, or in the one before or after it.
    assert trace.t[detection.index - 1] < idt < trace.t[detection.index + 2]
    assert trace.X[detection.index, trace.species_index('methane(1)')] < 0.02 * THIN_MIX['methane(1)']


def test_first_stage_question_is_not_asked_of_a_whole_ignition(tmp_path):
    """A run that went through the ignition: one run, no record, no warning."""
    with _counted_networks() as made:
        t3, adapter, idt = _simulate(tmp_path, CH4_MODEL, CH4_MIX, 1300, 10, 1.0)
    assert idt == pytest.approx(7.2396e-4, rel=1e-3)
    assert len(made) == 1
    assert _partial_ignitions(adapter) is None
    assert _log_lines(t3, 'warning', '') == []


def test_first_stage_warning_names_the_points_that_can_depend_on_the_end(tmp_path):
    """
    Four points: a whole ignition, a time that moved, one that stayed, and one that moved but can still depend on the
    end of the run. The one warning counts each point once, and names the last one alone.
    """
    t3 = _make_t3(tmp_path, CH4_MODEL, CH4_MIX, T=[1000, 1100, 1200, 1300], P=10)
    t3.logger = mock.MagicMock()
    adapter = _make_adapter(t3, method='CanteraIDT')
    runs = tuple({'max_idt': end, 'idt': 1.0, 'part_of_full_reaction': 0.1} for end in (5.0, 50.0, 500.0))
    of_an_ignition = {'index': 1, 'refusal': None, 'horizon_ended': False, 'watched': None, 'peak': None}
    made_up = iter([Detection(**of_an_ignition),
                    Detection(**of_an_ignition, runs=runs[:2], max_idt=50.0, independent_of_end=True),
                    Detection(**of_an_ignition, runs=runs[:2], independent_of_end=True),
                    Detection(**of_an_ignition, runs=runs, max_idt=500.0, independent_of_end=False)])
    with mock.patch.object(adapter, '_detect_point', side_effect=lambda *args, **kwargs: (1.0, next(made_up))):
        adapter.simulate()
    (warning,) = _log_lines(t3, 'warning', '')
    assert '3 of 4 IDT working points' in warning and '1 moved, 1 stayed' in warning
    assert '1 can depend on the end of the run' in warning
    assert [(float(T), float(P)) for T, P in re.findall(r'T=(\S+) K, P=(\S+) bar', warning)] == [(1300, 10)]
    assert [(entry['T'], entry['moved'], entry['independent_of_end']) for entry in _partial_ignitions(adapter)] == \
        [(1100, True, True), (1200, False, True), (1300, True, False)]


def test_first_stage_figure_is_that_of_the_later_run(tmp_path):
    """The figure of the point is, byte for byte, that of T3 with the end of the longer run as ``max_idt``."""
    figures = list()
    for name, end in (('cut', 1.6e-3), ('whole', 1.6e-2)):
        _, adapter, _ = _simulate(tmp_path / name, HEPTANE_MODEL, HEPTANE_MIX, 800, 10, end)
        with open(os.path.join(adapter.paths['figs'], 'IDTs', 'R0_10.00_bar_800.00_K.png'), 'rb') as f:
            figures.append(f.read())
    assert figures[0] == figures[1]


REFUSED, STOPPED = 'refused', 'stopped'


@pytest.mark.parametrize('runs, expected, n_runs, independent_of_end, end', [
    ([(1.0, 0.5)], 1.0, 1, None, None),
    ([(1.0, None)], 1.0, 1, None, None),
    ([(1.0, 0.1), (1.009, 0.1)], 1.0, 2, True, None),
    ([(1.0, 0.1), (1.011, 0.6)], 1.011, 2, True, 10.0),
    ([(1.0, 0.1), (2.0, 0.499), (2.001, 0.1)], 2.0, 3, True, 10.0),
    ([(1.0, 0.1), (2.0, None), (4.0, 0.5)], 4.0, 3, True, 100.0),
    ([(1.0, 0.1), (2.0, 0.1), (4.0, 0.1)], 4.0, 3, False, 100.0),
    ([(1.0, 0.1), REFUSED, (1.0, 0.7)], 1.0, 3, True, None),
    ([(1.0, 0.1), REFUSED, (3.0, 0.9)], 3.0, 3, True, 100.0),
    ([(1.0, 0.1), REFUSED, REFUSED], 1.0, 3, False, None),
    ([(1.0, 0.1), STOPPED, (3.0, 0.9)], 3.0, 3, True, 100.0),
    ([(1.0, 0.1), STOPPED, STOPPED], 1.0, 3, False, None),
])
def test_first_stage_what_the_longer_runs_show(tmp_path, runs, expected, n_runs, independent_of_end, end):
    """
    Made-up runs, each an ignition time and its part of full reaction. ``end`` is that of the run whose time is taken,
    ``None`` for the first one. Without a longer run, nothing is said on the end of the run.
    """
    adapter = _make_adapter(_make_t3(tmp_path, CH4_MODEL, THIN_MIX, max_idt=1.0), method='CanteraIDT')
    ends = list()

    def integrate(max_idt, **kwargs):
        ends.append(max_idt)
        if runs[len(ends) - 1] == STOPPED:
            raise SolverStoppedError('The solver stopped twice.')
        return SimpleNamespace(meta=dict())

    def detect(**kwargs):
        run = runs[len(ends) - 1]
        if run == REFUSED:
            return None, Detection(index=None, refusal=Refusal.LATE_INDEX, horizon_ended=True, watched=None, peak=None)
        return run[0], Detection(index=len(ends), refusal=None, horizon_ended=False, watched=None, peak=None)

    with mock.patch.object(adapter, '_integrate_point', side_effect=integrate), \
            mock.patch.object(cantera_idt, 'detect_idt', side_effect=detect), \
            mock.patch.object(adapter, '_select_idt_radical'), \
            mock.patch.object(adapter, '_part_of_full_reaction',
                              side_effect=lambda *args: (100.0, runs[len(ends) - 1][1])):
        idt, detection = adapter._detect_point(0, 1000.0, 1.0, THIN_MIX, None, 'model.yaml', False, 'on', 1.0)
    assert (idt, len(ends), detection.max_idt) == (expected, n_runs, end)
    assert detection.independent_of_end is independent_of_end
    assert ends == [1.0, 10.0, 100.0][:n_runs]
    assert [run['idt'] for run in detection.runs] == \
        ([None if run in (REFUSED, STOPPED) else run[0] for run in runs] if n_runs > 1 else [])
    # The rest of the record is that of the run whose time is taken.
    assert detection.index == [None, 10.0, 100.0].index(end) + 1


def test_first_stage_solver_that_stops_in_a_longer_run(tmp_path):
    """The solver stops twice in the run to ten times the end. T3 goes on, and the last run gives the ignition."""
    with _stopping_networks(1e-23, only=(1, 2)) as made:
        _, adapter, idt = _simulate(tmp_path, CH4_MODEL, CH4_MIX, 1300, 10, 3e-4)
    assert idt == pytest.approx(7.2396e-4, rel=1e-3)
    assert [network.atol for network in made] == [1e-20, 1e-20, 1e-22, 1e-20]
    (detection,) = adapter.detections.values()
    assert detection.independent_of_end is True and detection.max_idt == pytest.approx(0.03)


@pytest.mark.parametrize('sensitivity', [BRUTE_FORCE, {'idt_sa_method': 'forward'},
                                         {'idt_sa_method': 'forward', 'idt_criterion': 'max_radical_dt'}],
                         ids=['brute_force', 'forward', 'forward_by_the_highest_radical'])
def test_first_stage_sensitivities_are_those_of_the_later_run(tmp_path, sensitivity):
    """
    All coefficients are bit for bit those of T3 with the end of the longer run as ``max_idt``. The report has the runs
    of the point, as the file on the refused points has them.
    """
    coefficients, entries, listed = list(), list(), list()
    for name, end in (('cut', 3e-4), ('whole', 3e-3)):
        _, adapter, _ = _simulate(tmp_path / name, CH4_MODEL, CH4_MIX, 1300, 10, end, **sensitivity)
        adapter.get_sa_coefficients()
        content = read_yaml_file(adapter.paths['SA IDT dict'])
        coefficients.append({token: content[token]['IDT'][0][0][10][1300] for token in ('kinetics', 'thermo')})
        report = read_yaml_file(adapter.paths['SA IDT report'])
        if report['method'] == 'brute_force':
            entries.append(report.get('partial_ignitions'))
        else:
            (point,) = report['reactors'][0]['points']
            entries.append([{'reactor': 0, 'T': point['T'], 'P': point['P'], 'phi': point['phi'],
                             **point['partial_ignition']}] if 'partial_ignition' in point else None)
        listed.append(_partial_ignitions(adapter))
    cut, whole = coefficients
    assert whole['kinetics'] and whole['thermo']
    assert cut['kinetics'] == whole['kinetics'] and cut['thermo'] == whole['thermo']
    assert entries[0] and entries == listed and entries[1] is None


@pytest.mark.parametrize('model, mix, T, P, end', [
    (CH4_MODEL, CH4_MIX, 1300, 10, 3e-4),
    (CH4_MODEL, THIN_MIX, 2200, 1, 2e-3),
], ids=['the_time_moved', 'the_time_stayed'])
def test_first_stage_question_is_not_asked_by_the_worker(tmp_path, model, mix, T, P, end):
    """
    A run with one parameter changed goes to the end of the run that gave the point's time, and no further: two runs for
    the point, one for each of the three parameters. It makes no equilibrium, whatever part of the full reaction it
    reached.
    """
    real_equilibrate, held = ct.Solution.equilibrate, list()

    def equilibrate(phase, constraint):
        held.append(constraint)
        real_equilibrate(phase, constraint)

    with _counted_networks() as made, mock.patch.object(ct.Solution, 'equilibrate', equilibrate):
        _, adapter, _ = _simulate(tmp_path, model, mix, T, P, end, **BRUTE_FORCE)
        adapter.get_sa_coefficients()
    moved = end == 3e-4
    assert [network.time >= 9.99 * end for network in made] == [False, True, moved, moved, moved]
    assert held == ['UV', 'UV']


@pytest.mark.parametrize('stand_in', [{'side_effect': ct.CanteraError('no convergence')}, {'return_value': None}],
                         ids=['not_found', 'no_rise'])
def test_first_stage_equilibrium_that_is_not_known(tmp_path, stand_in):
    """Cantera does not find the equilibrium, or it is as cold as the start: the time of the first run, no record."""
    with _counted_networks() as made, mock.patch.object(ct.Solution, 'equilibrate', **stand_in):
        t3, adapter, idt = _simulate(tmp_path, CH4_MODEL, CH4_MIX, 1300, 10, 3e-4)
    assert idt == pytest.approx(1.27595e-4, rel=1e-3)
    assert len(made) == 1
    assert _partial_ignitions(adapter) is None
    assert _log_lines(t3, 'warning', '') == []


@pytest.mark.parametrize('stand_in', [{'side_effect': ct.CanteraError('no convergence')}, {'return_value': None}],
                         ids=['not_found', 'no_rise'])
def test_first_stage_equilibrium_that_is_not_known_is_said_once(tmp_path, stand_in, caplog):
    """The log has one info line on it, with the condition."""
    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'), \
            mock.patch.object(ct.Solution, 'equilibrate', **stand_in):
        _simulate(tmp_path, CH4_MODEL, CH4_MIX, 1300, 10, 3e-4)
    lines = [record for record in caplog.records if 'full reaction' in record.getMessage()]
    assert len(lines) == 1
    assert lines[0].levelno == logging.INFO and 'T=1300' in lines[0].getMessage() and 'P=10' in lines[0].getMessage()
