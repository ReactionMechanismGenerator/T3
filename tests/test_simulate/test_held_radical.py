#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_held_radical module

With ``idt_criterion: max_radical_dt``, all runs of the brute-force SA of a point watch the species that the
unperturbed run chose there. In the ammonia model of these tests NO has the highest peak in a lean mixture and OH in a
stoichiometric one. At the two mixtures ``HOT`` and ``WARM`` NO's peak is higher than OH's by 0.01 %, so a rate changed
by 5 % can turn the choice.
"""

import os
from unittest import mock

import cantera as ct
import numpy as np
import pytest
from arc.common import read_yaml_file

from t3.common import SIMULATE_TEST_DATA_BASE_PATH
from t3.simulate import cantera_idt
from t3.simulate.cantera_base import Refusal
from t3.simulate.cantera_idt import CanteraIDT, Detection, detect_idt, worker
from tests.test_simulate.test_cantera_idt import _require_real_pool
from tests.test_simulate.test_sensitivity_accuracy import IN_ITERATION, _full_name, _make_adapter, _make_t3

NH3_IDT_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_0', IN_ITERATION)
# T [K], P [bar], equivalence ratio, end of the run [s].
HOT, WARM = (1800, 10, 0.57916, 1e-3), (1500, 1, 0.56772, 1e-2)
BOTH_CASES = pytest.mark.parametrize('case, reactions', [(HOT, 12), (WARM, 8)], ids=['1800_K', '1500_K'])
NH3_AND_OH = 71  # NH3 + OH <=> H2O + NH2
NO, OH = 'NO(14)', 'OH(27)'


def _nh3_in_air(phi):
    """The mole fractions of ammonia in air, by labels without an index."""
    amounts = {'NH3': 1.0, 'O2': 0.75 / phi, 'N2': 0.75 / phi * 3.76}
    return {label: amount / sum(amounts.values()) for label, amount in amounts.items()}


def _simulated_adapter(tmp_path, case, reactions, **sensitivity):
    """
    An IDT adapter for ammonia in air at one point, after its unperturbed run. Its SA perturbs the ``reactions`` with
    the most flux, and no species.
    """
    T, P, phi, end = case
    sensitivity = {'idt_criterion': 'max_radical_dt', 'idt_sa_method': 'brute_force', 'max_sa_workers': 1,
                   'max_idt': end, 'idt_sa_top_rop_reactions': reactions, 'idt_sa_top_rop_species': 0,
                   'top_SA_reactions': 1000, 'save_sa_yaml': True, **sensitivity}
    t3 = _make_t3(tmp_path, NH3_IDT_MODEL, _nh3_in_air(phi), T=T, P=P, **sensitivity)
    adapter = _make_adapter(t3, method='CanteraIDT')
    adapter.simulate()
    return adapter


def _coefficients(adapter, case):
    """Run the SA. Returns the coefficients of the reactions at the one point, by the index of the reaction."""
    T, P, *_ = case
    return adapter.get_sa_coefficients()['kinetics']['IDT'][0][0][P][T]


def _report(adapter):
    """The report of the SA, from its file."""
    return read_yaml_file(adapter.paths['SA IDT report'])


@BOTH_CASES
def test_held_radical_is_watched_in_each_changed_run(tmp_path, case, reactions):
    """
    Each coefficient is that of the time of NO, read here from the trace of the same changed run. Some of these traces
    have a higher peak of OH, so a run that chose by itself would give another time.
    """
    T, P, *_ = case
    adapter = _simulated_adapter(tmp_path, case, reactions)
    unchanged = adapter.reactor_idt_dict[0][0][P][T]
    traces = list()
    integrate = CanteraIDT._integrate_point

    def kept(self, *args, **kwargs):
        trace = integrate(self, *args, **kwargs)
        traces.append(trace)
        return trace

    with mock.patch.object(CanteraIDT, '_integrate_point', kept):
        coefficients = _coefficients(adapter, case)
    assert len(coefficients) == len(traces) == reactions
    assert {adapter._find_best_radical(trace) for trace in traces} == {NO, OH}
    by_no = [(detect_idt(trace, NO, 'max_radical_dt')[0] / unchanged - 1) / adapter.delta_k for trace in traces]
    # The tasks run one by one, in the order of the reactions.
    assert coefficients == pytest.approx(dict(zip(sorted(coefficients), by_no)), abs=1e-9)
    assert _report(adapter).get('idt_species') == [{'reactor': 0, 'phi': 0, 'P': P, 'T': T, 'species': NO}]


def test_held_radical_keeps_a_step_between_two_species_out_of_a_coefficient(tmp_path):
    """The times of NO and OH are 0.25 % apart. Divided by the change of 5 %, this step is a coefficient of 0.05."""
    adapter = _simulated_adapter(tmp_path, HOT, 12)
    coefficients = _coefficients(adapter, HOT)
    assert abs(coefficients[NH3_AND_OH]) < 0.005


def test_held_radical_without_a_peak_drops_the_coefficient(tmp_path):
    """A changed run in which the held species does not grow gives no time, and not that of another species."""
    T, P, _, end = HOT
    adapter = _simulated_adapter(tmp_path, HOT, 1)
    ((point, detection),) = adapter.detections.items()
    os.makedirs(adapter.paths['SA'], exist_ok=True)
    result = worker(('kinetics', 0), adapter.paths['cantera annotated'], adapter.t3, adapter.paths,
                    adapter.rmg, adapter.logger, max_idt=end, atol=adapter.atol, rtol=adapter.rtol,
                    radicals={point: 'AR'})
    assert result.idt[0][0][P][T] is None
    assert result.refusals == {point: (Refusal.ALL_ZERO, False)}

    adapter.detections = {point: Detection(index=detection.index, refusal=None, horizon_ended=False, watched='AR',
                                           peak=None)}
    coefficients = _coefficients(adapter, HOT)
    assert coefficients == dict()
    (dropped,) = _report(adapter)['dropped_by_point']
    assert dropped['reasons'] == {Refusal.ALL_ZERO.value: 1}


def test_held_radical_is_kept_in_the_second_try_of_a_task(tmp_path):
    """A task that failed runs again with half of the change, and with the same species."""
    T, P, *_ = HOT
    adapter = _simulated_adapter(tmp_path, HOT, 1)
    calls = list()

    def failing_worker(task, *args, **kwargs):
        calls.append((kwargs['delta_k'], kwargs.get('radicals')))
        if len(calls) == 1:
            raise RuntimeError('made up')
        return worker(task, *args, **kwargs)

    with mock.patch.object(cantera_idt, 'worker', failing_worker):
        coefficients = _coefficients(adapter, HOT)
    held = {(0, 0, P, T): NO}
    assert calls == [(adapter.delta_k, held), (adapter.delta_k / 2, held)]
    assert len(coefficients) == 1


def test_held_radical_reaches_the_workers_of_a_real_process_pool(tmp_path):
    """
    With two worker processes and nothing patched, each coefficient is that of the run in this process. The two would
    also agree if both lost the species, so the coefficient that is wrong without it is looked at first.
    """
    _require_real_pool()
    T, P, *_ = HOT
    adapter = _simulated_adapter(tmp_path / 'pool', HOT, 12, max_sa_workers=2)
    coefficients = _coefficients(adapter, HOT)
    assert len(coefficients) == 12
    assert abs(coefficients[NH3_AND_OH]) < 0.005
    in_this_process = _coefficients(_simulated_adapter(tmp_path / 'one-process', HOT, 12), HOT)
    assert coefficients == pytest.approx(in_this_process, abs=1e-9)
    report = _report(adapter)
    assert report.get('idt_species') == [{'reactor': 0, 'phi': 0, 'P': P, 'T': T, 'species': NO}]
    assert report['tasks']['failed'] == 0


def test_held_radical_is_that_of_each_point_that_ignited():
    """Each point has its own species, a longer run counts as the run of its point, and a refused point has none."""
    def detection(watched, **kwargs):
        return Detection(**{'index': 5, 'refusal': None, 'horizon_ended': False, 'watched': watched, 'peak': 1e-2,
                            **kwargs})

    adapter = mock.Mock(idt_criterion='max_radical_dt', detections={
        (0, 0.5, 1, 1500): detection(NO),
        (0, 1.0, 1, 1500): detection(OH),
        (1, 0.5, 1, 1500): detection('H(5)', max_idt=10.0),
        (0, 0.5, 1, 700): detection(NO, index=None, refusal=Refusal.LATE_INDEX),
    })
    assert CanteraIDT._held_radicals(adapter) == {(0, 0.5, 1, 1500): NO,
                                                  (0, 1.0, 1, 1500): OH,
                                                  (1, 0.5, 1, 1500): 'H(5)'}


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_dTdt'])
def test_held_radical_is_for_max_radical_dt_alone(tmp_path, criterion):
    """The other two criteria watch the same quantity in each run already, so nothing is held or reported."""
    adapter = _simulated_adapter(tmp_path, HOT, 1, idt_criterion=criterion)
    assert adapter._held_radicals() == dict()
    coefficients = _coefficients(adapter, HOT)
    assert len(coefficients) == 1
    assert 'idt_species' not in _report(adapter)


def _time_of_no(gas, T, P, mix, about):
    """
    The time of the steepest rise of NO by Cantera alone, from steps of at most 1/2000 of the ignition delay: the
    highest point of a parabola through nine slopes. Nothing of T3 is used, and NO is watched in each run.
    """
    gas.TPX = T, P * 1e5, mix
    reactor = ct.IdealGasReactor(gas, clone=False)
    net = ct.ReactorNet([reactor])
    net.atol, net.rtol, net.max_time_step = 1e-20, 1e-10, about / 2000
    index, times, values = gas.species_index(NO), [0.0], [0.0]
    while net.time < 1.3 * about:
        net.step()
        times.append(net.time)
        values.append(reactor.phase.X[index])
    times, slopes = np.array(times), np.diff(values) / np.diff(times)
    middles, top = (times[1:] + times[:-1]) / 2, int(np.argmax(slopes))
    around = slice(top - 4, top + 5)
    a, b, _ = np.polyfit((middles[around] - middles[top]) / about, slopes[around] / slopes[top], 2)
    return middles[top] - b / (2 * a) * about


@BOTH_CASES
def test_held_radical_gives_the_coefficients_of_cantera_alone(tmp_path, case, reactions):
    """The same rates multiplied by 1.05 in Cantera itself give the same coefficients."""
    T, P, phi, _ = case
    adapter = _simulated_adapter(tmp_path, case, reactions)
    coefficients = _coefficients(adapter, case)
    about = adapter.reactor_idt_dict[0][0][P][T]
    gas = ct.Solution(NH3_IDT_MODEL)
    mix = {_full_name(gas, label): x for label, x in _nh3_in_air(phi).items()}
    unchanged = _time_of_no(gas, T, P, mix, about)
    reference = dict()
    for i in coefficients:
        gas.set_multiplier(1.05, i)
        reference[i] = (_time_of_no(gas, T, P, mix, about) / unchanged - 1) / 0.05
        gas.set_multiplier(1.0, i)
    assert len(coefficients) == reactions
    assert coefficients == pytest.approx(reference, abs=1e-3)


@pytest.mark.parametrize('phi, species', [(0.4, NO), (1.0, OH)])
def test_held_radical_changes_nothing_where_the_choice_does_not_turn(tmp_path, phi, species):
    """Far from the mixture with equal peaks, the coefficients are those of runs that choose by themselves."""
    case = (1800, 10, phi, 1e-3)
    adapter = _simulated_adapter(tmp_path / 'held', case, 8)
    held = _coefficients(adapter, case)
    choosing_adapter = _simulated_adapter(tmp_path / 'by-themselves', case, 8)
    with mock.patch.object(CanteraIDT, '_held_radicals', return_value=dict(), create=True):
        by_themselves = _coefficients(choosing_adapter, case)
    assert len(held) == 8
    assert held == pytest.approx(by_themselves, abs=1e-9)
    assert [entry['species'] for entry in _report(adapter).get('idt_species', list())] == [species]


@pytest.mark.parametrize('case, apart', [((1800, 40, 1.1, 9.24e-6), 0.0047), ((1800, 10, 1.2, 2.905e-5), 0.0074)],
                         ids=['40_bar', '10_bar'])
def test_held_radical_is_that_of_the_longer_run_if_the_two_runs_differ(tmp_path, case, apart):
    """
    The first run ends early, and the longer one has the highest peak in another species, with a time within 1 % of the
    first one. That does not show that the first time is independent of the end: the time, the species and the end are
    those of the longer run. T3 asks for a longer run in no mixture of this model by itself, so its limit of 0.5 is set
    to 0.98 here.

    The first run watches NO and the longer one OH, each with a peak at least 20 % higher than that of the next radical,
    so no step of the solver can turn a choice. The time of OH is later than that of NO by the part ``apart``.
    """
    T, P, _, end = case
    with mock.patch.object(cantera_idt, 'PARTIAL_REACTION', 0.98):
        adapter = _simulated_adapter(tmp_path, case, 4)
    (detection,) = adapter.detections.values()
    first_run, longer_run = detection.runs
    assert longer_run['idt'] == pytest.approx(first_run['idt'], rel=0.01)
    assert longer_run['idt'] != first_run['idt']
    assert longer_run['idt'] / first_run['idt'] - 1 == pytest.approx(apart, abs=0.0005)
    assert adapter.reactor_idt_dict[0][0][P][T] == longer_run['idt']
    assert detection.watched == OH
    assert detection.max_idt == pytest.approx(10 * end)
    assert detection.independent_of_end is True
    coefficients = _coefficients(adapter, case)
    assert len(coefficients) == 4
    assert [entry['species'] for entry in _report(adapter)['idt_species']] == [detection.watched]


@pytest.mark.parametrize('criterion, by_hand, lines', [('max_radical_dt', True, 1),
                                                       ('max_radical_dt', False, 0),
                                                       ('max_dOHdt', True, 0)])
def test_held_radical_is_not_known_for_times_that_are_set_by_hand(tmp_path, criterion, by_hand, lines):
    """T3's log then has one warning, for the criterion that chooses a species. The coefficients are made as before."""
    adapter = _simulated_adapter(tmp_path, HOT, 2, idt_criterion=criterion)
    if by_hand:
        adapter.detections = dict()
    adapter.logger = mock.MagicMock()
    coefficients = _coefficients(adapter, HOT)
    assert len(coefficients) == 2
    warnings = [call.args[0] for call in adapter.logger.warning.call_args_list
                if 'do not come from simulate()' in call.args[0]]
    assert len(warnings) == lines
