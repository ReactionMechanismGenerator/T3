"""
A Cantera model that T3 has finished with is freed before the next one is loaded.
"""

import gc
import os

import cantera as ct
import numpy as np
import pytest

from t3.simulate.cantera_idt import CanteraIDT
from t3.utils.cantera_network import join_thermo

MODEL = 'gri30.yaml'
MIX = {'CH4': 1.0, 'O2': 2.0, 'N2': 7.52}
T, P, END = 1400, 1, 1e-6
MAX_GROWTH = 40  # MiB; 25 models that stay in memory take about 85


def _adapter() -> CanteraIDT:
    return CanteraIDT(t3={'sensitivity': dict()}, rmg={'species': list(), 'reactors': list()},
                      paths={'cantera annotated': MODEL}, logger=None)


def _run_points(adapter: CanteraIDT, n: int) -> None:
    for _ in range(n):
        adapter._integrate_point(t=T, p=P, x=MIX, infile=MODEL, max_idt=END)


def _resident_memory() -> float:
    """The resident memory of this process in MiB."""
    with open('/proc/self/status') as f:
        return next(int(line.split()[1]) for line in f if line.startswith('VmRSS')) / 1024


def _count_models() -> int:
    return sum(isinstance(obj, ct.Solution) for obj in gc.get_objects())


@pytest.mark.skipif(not os.path.isfile('/proc/self/status'), reason='no /proc/self/status to read the memory from')
def test_memory_does_not_grow_with_the_points():
    """25 more points in one process take less than half of the memory that 25 models take."""
    adapter = _adapter()
    _run_points(adapter, 5)
    after_five = _resident_memory()
    _run_points(adapter, 25)
    growth = _resident_memory() - after_five
    assert growth < MAX_GROWTH, f'{growth:.1f} MiB more after 25 more points'


def test_finished_models_are_freed():
    """At most the model of the last point is alive after 30 points, without a run of Python's automatic collector."""
    adapter = _adapter()
    gc.collect()
    before = _count_models()
    gc.disable()
    try:
        _run_points(adapter, 30)
        assert _count_models() - before <= 1
    finally:
        gc.enable()


def test_trace_is_that_of_a_plain_load():
    """
    Freeing the finished models changes no result: the trace is bitwise the one of a plain load by Cantera with the same joining
    of the thermo.
    """
    adapter = _adapter()
    _run_points(adapter, 2)
    trace = adapter._integrate_point(t=T, p=P, x=MIX, infile=MODEL, max_idt=END)

    gas = ct.Solution(MODEL)
    join_thermo(gas)
    gas.TPX = T, P * 1e5, MIX
    reactor = ct.IdealGasReactor(gas, clone=False)
    network = ct.ReactorNet([reactor])
    network.atol, network.rtol = adapter.atol, adapter.rtol
    expected = ct.SolutionArray(gas, extra='t')
    while network.time < END:
        network.step()
        expected.append(reactor.thermo.state, t=network.time)
    assert len(trace.t) == len(expected.t) > 10
    assert np.array_equal(trace.t, expected.t)
    assert np.array_equal(trace.T, expected.T)
    assert np.array_equal(trace.X, expected.X)
