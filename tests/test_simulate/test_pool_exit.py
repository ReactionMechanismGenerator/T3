#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_pool_exit module

A task of the brute-force IDT SA can end with a ``SystemExit``: a subclass of ``CanteraIDT`` raises one if the analysis
must not go on. It stops the analysis: the tasks that run come to their end, those that wait are not run, and the exit
reaches the caller as it is. The tests without a process pool use Python's thread pool in its place: it hands back a
task's exit, and leaves out a cancelled task, in the same way.
"""

import concurrent.futures as cf
import os
import shutil
import threading
import time
from pathlib import Path
from unittest.mock import patch

import pytest

from t3.simulate.cantera_idt import CanteraIDT, WorkerResult
from tests.test_simulate import test_cantera_idt
from tests.test_simulate.test_cantera_idt import _require_real_pool, _top_rop_adapter

REACTIONS = 12
REASON = 'the analysis must not go on'


@pytest.fixture(autouse=True)
def own_project(tmp_path, monkeypatch):
    """The adapter of these tests is made in a copy of its project folder, so that it leaves the test data alone."""
    model_folder = os.path.join('iteration_4', 'RMG')
    project = tmp_path / 'project'
    shutil.copytree(os.path.join(test_cantera_idt.SHARED_TEST_DIR_IDT, model_folder), project / model_folder)
    monkeypatch.setattr(test_cantera_idt, 'TEST_DIR_IDT', str(project))


class _HeldThreadPool(cf.ThreadPoolExecutor):
    """A pool of threads. A task that waits for ``closing`` is let go when the pool closes."""
    closing: threading.Event

    def shutdown(self, wait=True, *, cancel_futures=False):
        self.closing.set()
        super().shutdown(wait=wait, cancel_futures=cancel_futures)


def _run_with_an_exit(exit_: BaseException, in_a_retry: bool, **sensitivity) -> tuple[BaseException, list, CanteraIDT]:
    """
    Run the SA of ``REACTIONS`` reactions, where one task ends with ``exit_``: the first one, or with ``in_a_retry`` the
    first one that is tried again, after each task failed once.

    Returns:
        tuple[BaseException, list, CanteraIDT]: What left ``get_sa_coefficients()``, the tasks that were started in the
        pass of the exit, in their order, and the adapter.
    """
    adapter = _top_rop_adapter([1600.0], reactions=REACTIONS, species=0, **sensitivity)
    adapter.logger.verbose = 20
    lock, tried, started = threading.Lock(), list(), list()
    closing = threading.Event()

    def stub_worker(task, *args, **kwargs):
        with lock:
            again = task in tried
            tried.append(task)
            if in_a_retry and not again:
                raise ValueError('Simulated worker failure')
            started.append(task)
            first = len(started) == 1
        if first:
            raise exit_
        closing.wait(timeout=60)
        return WorkerResult(idt=dict(), refusals=dict(), perturbed=False)

    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _HeldThreadPool), \
            patch.object(_HeldThreadPool, 'closing', closing, create=True), \
            patch('t3.simulate.cantera_idt.worker', stub_worker), pytest.raises(type(exit_)) as raised:
        adapter.get_sa_coefficients()
    return raised.value, started, adapter


@pytest.mark.parametrize('in_a_retry', [False, True], ids=['first_pass', 'second_pass'])
@pytest.mark.parametrize('exit_type', [SystemExit, KeyboardInterrupt])
def test_pool_exit_drops_the_tasks_that_wait(exit_type, in_a_retry):
    """
    With two workers, at most the task of the exit and one more in each worker are started, of twelve. The exit itself
    reaches the caller, and its task is neither tried again nor logged as failed.
    """
    exit_ = exit_type(REASON)
    raised, started, adapter = _run_with_an_exit(exit_, in_a_retry, max_sa_workers=2)
    assert raised is exit_
    assert len(started) <= 3
    assert started.count(started[0]) == 1
    with open(adapter.logger.log_file) as f:
        log = f.read()
    assert 'permanently failed' not in log
    assert 'ERROR:' not in log


@pytest.mark.parametrize('in_a_retry', [False, True], ids=['first_pass', 'second_pass'])
def test_pool_exit_with_one_worker_starts_no_other_task(in_a_retry):
    """Without a pool the exit leaves at the task that raised it."""
    exit_ = SystemExit(REASON)
    raised, started, _ = _run_with_an_exit(exit_, in_a_retry, max_sa_workers=1)
    assert raised is exit_
    assert len(started) == 1


class _ExitingIDT(CanteraIDT):
    """
    An adapter whose first perturbed run ends with an exit. Each other one takes half a second and leaves a file, so
    that the test can count them. A worker process imports this class, so it stands at the top level.
    """

    def detect_idt_for_all_reactors(self, *args, **kwargs):
        folder = self.paths.get('runs')
        if folder is None:
            return super().detect_idt_for_all_reactors(*args, **kwargs)
        try:
            (Path(folder) / 'exit').touch(exist_ok=False)
        except FileExistsError:
            time.sleep(0.5)
            (Path(folder) / f'run-{time.time_ns()}').touch()
            return super().detect_idt_for_all_reactors(*args, **kwargs)
        raise SystemExit(REASON)


def test_pool_exit_through_the_real_process_pool(tmp_path):
    """An exit in a worker process reaches the caller with its text, and not all of the other eleven tasks are run."""
    _require_real_pool()
    adapter = _top_rop_adapter([1600.0], reactions=REACTIONS, species=0, max_sa_workers=2)
    adapter.__class__ = _ExitingIDT
    adapter.paths['runs'] = str(tmp_path)
    with pytest.raises(SystemExit, match=REASON):
        adapter.get_sa_coefficients()
    others = list(tmp_path.glob('run-*'))
    print(f'{len(others)} of the other {REACTIONS - 1} tasks were run')
    assert len(others) < REACTIONS - 1
