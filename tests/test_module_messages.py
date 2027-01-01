"""
Tests that t3.log has what T3 tells the user of a run, once: also what the modules of T3 write by Python's logging.
"""

import datetime
import logging
import os
from types import SimpleNamespace

import numpy as np
import pytest
import yaml
from matplotlib.axes import Axes

import PES
from t3.logger import Logger
from t3.pdep import pes_loop
from t3.simulate import cantera_pfr
from t3.utils.cantera_network import SolverStalledError
from tests.test_main import _execute_with_sa, build_t3_for_loop
from tests.test_simulate.test_sensitivity_accuracy import H2_IGNITION_MIX, H2_MIX, H2_MODEL, _make_adapter, _make_t3

PACKAGE = logging.getLogger('t3')
MODULE = logging.getLogger('t3.simulate.cantera_idt')  # Any module of T3 that writes by Python's logging.
MIXTURE = 'The mixture of this simulation'


def _make_logger(folder, verbose=20) -> Logger:
    """A T3 logger that writes ``t3.log`` in ``folder``."""
    return Logger(project='test', project_directory=str(folder), verbose=verbose, t0=datetime.datetime.now())


def _read_log(folder) -> str:
    """The text of ``t3.log`` in ``folder``."""
    with open(os.path.join(folder, 't3.log')) as f:
        return f.read()


@pytest.mark.parametrize('level, form', [('error', '\n\n\nERROR: a text\n\n\n'),
                                         ('warning', '\nWARNING: a text\n\n'),
                                         ('info', '\na text\n')])
def test_messages_of_a_module_are_logged_once_at_their_level(tmp_path, level, form):
    """A message is in the log once, in the form of its level. A debug line is not, as T3 logs none by default."""
    logger = _make_logger(tmp_path)
    with logger.module_messages():
        getattr(MODULE, level)('a %s', 'text')
        MODULE.debug('a debug line')
    log = _read_log(tmp_path)
    assert log.count('a text') == 1
    assert form in log
    assert ('ERROR: ' in log, 'WARNING: ' in log) == (level == 'error', level == 'warning')
    assert 'a debug line' not in log


@pytest.mark.parametrize('name', ['arc', 'cantera', 'rmgpy', 'matplotlib', 't3_of_another', None])
def test_messages_of_another_package_stay_out(tmp_path, name):
    """An error of another package, or of the root logger, is not in the log; a warning of T3 beside it is."""
    logger = _make_logger(tmp_path)
    with logger.module_messages():
        logging.getLogger(name).error('of another package')
        MODULE.warning('of T3')
    log = _read_log(tmp_path)
    assert 'of another package' not in log
    assert log.count('WARNING: of T3') == 1


@pytest.mark.parametrize('ending', [None, ValueError('it ends'), KeyboardInterrupt()],
                         ids=['normal', 'error', 'ctrl-c'])
def test_messages_end_with_the_run(tmp_path, monkeypatch, ending):
    """Of two runs in one process each log has its own warning alone, and T3 leaves nothing behind, however it ends."""
    before = (list(PACKAGE.handlers), PACKAGE.level)
    after = list()
    for run in ('first', 'second'):
        t3, _ = build_t3_for_loop(str(tmp_path / run))

        def iterations(text=f'a warning of the {run} run'):
            MODULE.warning(text)
            if ending is not None:
                raise ending

        monkeypatch.setattr(t3, '_execute_iterations', iterations)
        if ending is None:
            t3.execute()
        else:
            with pytest.raises(type(ending)):
                t3.execute()
        after.append((list(PACKAGE.handlers), PACKAGE.level))
        MODULE.warning('after the run')
    assert after == [before, before]
    for run, other in (('first', 'second'), ('second', 'first')):
        log = _read_log(tmp_path / run)
        assert log.count(f'WARNING: a warning of the {run} run') == 1
        assert f'of the {other} run' not in log
        assert 'after the run' not in log


def test_messages_are_not_taken_in_if_t3_logs_nothing(tmp_path):
    """With a ``verbose`` of ``None`` the logger of the package stays as it is."""
    before = (list(PACKAGE.handlers), PACKAGE.level)
    logger = _make_logger(tmp_path, verbose=None)
    with logger.module_messages():
        within = (list(PACKAGE.handlers), PACKAGE.level)
    assert within == before


def test_messages_of_the_pes_loop_are_logged_once(tmp_path):
    """The PES loop has T3's logger and one of its own, and writes each message to one of them."""
    logger = _make_logger(tmp_path)
    with logger.module_messages():
        pes_loop._warn('PES loop: a warning', logger)
        diagram = pes_loop._draw_round_diagram(str(tmp_path / 'none.py'), str(tmp_path / 'none.png'), logger)
    assert diagram is None
    log = _read_log(tmp_path)
    assert log.count('WARNING: PES loop: a warning') == log.count('PES loop: a warning') == 1
    assert log.count('WARNING: PES loop: could not draw the diagram') == log.count('could not draw the diagram') == 1


def test_messages_of_the_pes_loop_without_a_t3_logger(caplog):
    """Without T3's logger, the PES loop writes to its own one."""
    pes_loop._warn('PES loop: a warning', None)
    assert [(record.name, record.getMessage()) for record in caplog.records] \
        == [('t3.pdep.pes_loop', 'PES loop: a warning')]


def test_messages_of_a_run_with_its_own_simulations(tmp_path, monkeypatch):
    """
    Two iterations of T3 with brute-force sensitivities: one line of each kind per iteration, and none for a rerun. The
    T3 of this test logs debug lines too, so the line on the chosen radical is there.
    """
    run = _execute_with_sa(str(tmp_path), monkeypatch, bad_runs=0, idt_criterion='max_radical_dt')
    assert run.error is None
    counts = {text: run.log.count(text) for text in ('SA completed: ', 'SA coefficients: ', 'Auto-selected IDT radical: ')}
    assert set(counts.values()) == {2}, counts


def test_messages_of_an_error_that_was_logged_before_it_ended_t3(tmp_path, monkeypatch):
    """
    The simulation for the observables crawls in both tries, and nothing else could pick: its error is logged where it is
    raised, and ends T3. The log has its text once, and then says that T3 stops on it, with the traceback.
    """
    run = _execute_with_sa(str(tmp_path), monkeypatch, bad_runs=2, idt=False)
    assert isinstance(run.error, SolverStalledError)
    assert run.log.count(str(run.error)) == 1
    end = 'ERROR: T3 stops on the error above, a SolverStalledError.\nTraceback (most recent call last):\n'
    assert run.log.count(end) == 1
    assert run.log.index(str(run.error)) < run.log.index(end)
    assert run.log.count('SolverStalledError: (see above)\n') == 1


@pytest.mark.parametrize('method, pfr', [('CanteraConstantUV', 'lagrangian'), ('CanteraConstantTP', 'lagrangian'),
                                         ('CanteraPFR', 'lagrangian'), ('CanteraPFR', 'chain'),
                                         ('CanteraJSR', 'lagrangian'), ('CanteraIDT', 'lagrangian')])
def test_messages_on_the_mixture_of_a_simulation(tmp_path, monkeypatch, method, pfr):
    """One line gives the mixture in mole fractions, by the names of the model, also if the input has other amounts."""
    monkeypatch.setattr(cantera_pfr, 'METHOD', pfr)
    mix = H2_IGNITION_MIX if method == 'CanteraIDT' else H2_MIX
    t3 = _make_t3(tmp_path, H2_MODEL, {label: 3 * amount for label, amount in mix.items()}, T=1200, time=0.01)
    _make_adapter(t3, method=method).simulate()
    lines = [line for line in _read_log(tmp_path / 'project').splitlines() if line.startswith(MIXTURE)]
    assert lines == [f'{MIXTURE}, in mole fractions: H2(1): 0.67, O2(2): 0.33']


def test_messages_on_the_mixture_of_each_equivalence_ratio(tmp_path):
    """An ignition run with two equivalence ratios has a line for each."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, T=1200, time=0.01)
    fuel, oxidizer = t3.rmg['species']
    fuel.update({'role': 'fuel', 'equivalence_ratios': [0.5, 1.0], 'smiles': '[H][H]'})
    oxidizer.update({'role': 'oxidizer', 'smiles': '[O][O]'})
    _make_adapter(t3, method='CanteraIDT').simulate()
    lines = [line for line in _read_log(tmp_path / 'project').splitlines() if line.startswith(MIXTURE)]
    assert lines == [f'{MIXTURE} at the equivalence ratio 0.5, in mole fractions: H2(1): 0.5, O2(2): 0.5',
                     f'{MIXTURE} at the equivalence ratio 1.0, in mole fractions: H2(1): 0.666667, O2(2): 0.333333']


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_dTdt'])
def test_messages_in_the_figure_of_an_ignition(tmp_path, monkeypatch, criterion):
    """The figure of a point has one mark, at the ignition time that T3 gives, on the line between two samples."""
    t3 = _make_t3(tmp_path, H2_MODEL, H2_IGNITION_MIX, T=1100, time=1, idt_criterion=criterion)
    adapter = _make_adapter(t3, method='CanteraIDT')
    marks, lines, plot = list(), list(), Axes.plot

    def record(self, x, y, *args, **kwargs):
        (marks if args == ('o',) else lines).append((x, y))
        return plot(self, x, y, *args, **kwargs)

    monkeypatch.setattr(Axes, 'plot', record)
    adapter.simulate()
    ((time, value),), ((times, values),) = marks, lines
    assert time == adapter.reactor_idt_dict[0][0][1][1100]
    after = int(np.searchsorted(times, time))
    assert times[after - 1] < time < times[after]
    assert min(values[after - 1:after + 1]) < value < max(values[after - 1:after + 1])


def test_messages_of_a_run_of_the_pes_executable(tmp_path, monkeypatch):
    """``PES.py`` runs its loop so that a warning of a module is in the log."""
    (tmp_path / 'n.py').write_text('# a stand-in network file\n')
    (tmp_path / 'input.yml').write_text(yaml.dump({'pes': {'network': 'n.py', 'source': ['HOCHO'],
                                                           'bath_gas': {'N2': 1.0}}}))

    def loop(*args, **kwargs):
        logging.getLogger('t3.pdep.pes_qm').warning('of the loop')
        return SimpleNamespace(status=pes_loop.PES_LOOP_CONVERGED, reason='', rounds=(), not_computed=(),
                               final_network_path=None, final_diagram_path=None)

    monkeypatch.setattr(PES, 'run_pes_loop', loop)
    monkeypatch.setattr('sys.argv', ['PES.py', str(tmp_path / 'input.yml')])
    PES.main()
    log = _read_log(tmp_path)
    assert log.count('WARNING: of the loop') == log.count('of the loop') == 1
