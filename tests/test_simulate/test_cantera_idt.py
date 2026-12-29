#!/usr/bin/env python3

"""
t3 tests test_cantera_idt module
"""

import concurrent.futures as cf
import copy
import functools
import importlib
import logging
import math
import os
import pickle
import shutil
import sys
import tempfile
from concurrent.futures.process import BrokenProcessPool
from types import SimpleNamespace
from unittest.mock import patch

import cantera as ct
import numpy as np
import pytest
import yaml

from arc.common import almost_equal_lists, read_yaml_file

from t3.common import (SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH,
                       determine_concentrations_by_equivalence_ratios)
from t3.pdep.chebyshev import ChebyshevRangeError
from t3.schema import RMGSpecies
from tests.common import almost_equal, run_minimal
from t3.simulate.cantera_idt import (ADJOINT_DEPRECATION_WARNING, CanteraIDT, DELTA_H, DELTA_K, Detection, Refusal,
                                     SteepestRiseRows, WorkerResult, _steepest_rise_index,
                                     calculate_arrhenius_rate_coefficient,
                                     calculate_troe_rate_coefficient,
                                     calculate_chebyshev_rate_coefficient, calculate_plog_rate_coefficient,
                                     compute_idt, compute_idt_sa, find_idt_index, get_Ea_units, get_atomic_number,
                                     get_electron_count, get_h298, get_pressure_from_cantera, get_t_and_p_lists,
                                     get_top_sa_coefficients, MIN_RADICAL_PEAK_MOLE_FRACTION, perturb_enthalpy,
                                     perturb_reaction_rate_coefficient, plot_idt_vs_temperature,
                                     log_brute_force_sa_report, summarize_brute_force_sa, worker)
from t3.simulate.cantera_rcm import CanteraRCM
from t3.utils.fix_cantera import fix_cantera


SHARED_TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test')
SHARED_TEST_DIR_IDT = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test')
# setup_module rebinds both to this worker's own copy, so no test writes into the shared tree.
TEST_DIR = SHARED_TEST_DIR
TEST_DIR_IDT = SHARED_TEST_DIR_IDT
# The root of this worker's copy. Under xdist every worker runs the module teardown, so it may remove this root only.
_WORKER_ROOT = None
# Outputs an earlier run may have left in the shared tree; a worker's copy starts without them.
_RUN_OUTPUTS = shutil.ignore_patterns('Figures', 'SA', 'log_archive', '*.log')


def setup_module():
    """
    Copy the two shared project trees into a root that belongs to this worker alone, and point the module at it.
    """
    global TEST_DIR, TEST_DIR_IDT, _WORKER_ROOT
    worker = os.environ.get('PYTEST_XDIST_WORKER', 'main')
    _WORKER_ROOT = tempfile.mkdtemp(prefix=f't3_cantera_idt_{worker}_')
    TEST_DIR = os.path.join(_WORKER_ROOT, os.path.basename(SHARED_TEST_DIR))
    TEST_DIR_IDT = os.path.join(_WORKER_ROOT, os.path.basename(SHARED_TEST_DIR_IDT))
    shutil.copytree(SHARED_TEST_DIR, TEST_DIR, ignore=_RUN_OUTPUTS)
    shutil.copytree(SHARED_TEST_DIR_IDT, TEST_DIR_IDT, ignore=_RUN_OUTPUTS)


def _make_idt_adapter(t3):
    """Helper to construct a CanteraIDT adapter from a configured T3 instance."""
    return CanteraIDT(t3=t3.t3,
                      rmg=t3.rmg,
                      paths=t3.paths,
                      logger=t3.logger,
                      atol=t3.rmg['model']['atol'],
                      rtol=t3.rmg['model']['rtol'],
                      )


def test_determine_radical_label():
    """
    Test the ``determine_radical_label()`` method.
    """
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    ct_adapter = _make_idt_adapter(t3)
    label = ct_adapter.determine_radical_label()
    assert label == 'OH(4)'


def test_get_cantera_species_label():
    """
    Test the ``get_cantera_species_label()`` method.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 2  # CH4 model
    t3.set_paths()
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.get_cantera_species_label('methane') == 'methane(1)'
    assert ct_adapter.get_cantera_species_label('O2') == 'O2(2)'
    assert ct_adapter.get_cantera_species_label('OH') == 'OH(6)'
    assert ct_adapter.get_cantera_species_label('CH3CH2OO') == 'CH3CH2OO(40)'


def test_get_t_and_p_lists():
    """
    Test the ``get_t_and_p_lists()`` function.
    """
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1000,
                           'P': 1e0,
                           'termination_conversion': {'ethane': 0.2},
                           'termination_time': [5, 's'],
                           'termination_rate_ratio': 0.01,
                           'conditions_per_iteration': 12},
                          {'type': 'gas batch constant T P',
                           'T': [800, 1750],
                           'P': [1, 100],
                           'termination_conversion': {'ethane': 0.2},
                           'termination_time': [5, 's'],
                           'termination_rate_ratio': 0.01,
                           'conditions_per_iteration': 12},
                          ]
    ct_adapter = _make_idt_adapter(t3)
    T_list, P_list = get_t_and_p_lists(ct_adapter.rmg['reactors'][0])
    assert T_list == [1000.0]
    assert P_list == [1.0]
    T_list, P_list = get_t_and_p_lists(ct_adapter.rmg['reactors'][1])
    assert almost_equal_lists(T_list, [800.0, 818.51, 837.91, 858.24, 879.58, 902.01, 925.62, 950.495, 976.74, 1004.48,
                                       1033.85, 1064.98, 1098.04, 1133.22, 1170.73, 1210.81, 1253.73, 1299.81, 1349.40,
                                       1402.92, 1460.87, 1523.81, 1592.42, 1667.49, 1750.00], rtol=0.001, atol=0.1)
    assert P_list == [1.0, 10.0, 100.0]


def test_simulate_seiser():
    """
    Test the ``simulate()`` method for computing IDT using the Seiser model.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 1  # Seiser model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1000, 'P': 1,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'nc7h16', 'smiles': 'CCCCCCC', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'o2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'n2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.reactor_idt_dict is None
    ct_adapter.simulate()
    assert almost_equal(ct_adapter.reactor_idt_dict[0][1.0][1.0][1000.0], 0.0328465)
    if os.path.exists(t3.paths['SA IDT dict']):
        os.remove(t3.paths['SA IDT dict'])
    if os.path.exists(t3.paths['SA IDT dict top X']):
        os.remove(t3.paths['SA IDT dict top X'])


def test_simulate_rmg_ammonia():
    """
    Test the ``simulate()`` method for computing IDT for NH3.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 0  # NH3 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [1500, 1600], 'P': [1, 100],
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'NH3', 'smiles': 'N', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [0.5, 1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.reactor_idt_dict is None
    ct_adapter.simulate()
    assert list(ct_adapter.reactor_idt_dict[0].keys()) == [0.5, 1.0]
    assert list(ct_adapter.reactor_idt_dict[0][0.5].keys()) == [1.0, 10.0, 100.0]
    assert almost_equal_lists(ct_adapter.reactor_idt_dict[0][0.5][10.0].keys(),
                              [1500.0, 1510.49, 1521.13, 1531.91, 1542.86,
                               1553.96, 1565.22, 1576.64, 1588.24, 1600.0],
                              rtol=0.001, atol=0.1)
    for val in ct_adapter.reactor_idt_dict[0][0.5][10.0].values():
        assert val is not None and val > 0


def test_simulate_rmg_methane():
    """
    Test the ``simulate()`` method for computing IDT for CH4.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 2  # CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [1000, 1200], 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.reactor_idt_dict is None
    ct_adapter.simulate()
    assert list(ct_adapter.reactor_idt_dict[0].keys()) == [1.0]
    assert list(ct_adapter.reactor_idt_dict[0][1.0].keys()) == [10.0]
    assert almost_equal_lists(ct_adapter.reactor_idt_dict[0][1.0][10.0].keys(),
                              [1000.0, 1008.85, 1017.86, 1027.03, 1036.36, 1045.87, 1055.56, 1065.42, 1075.47,
                               1085.71, 1096.15, 1106.80, 1117.65, 1128.71, 1140.0, 1151.52, 1163.27, 1175.26,
                               1187.5, 1200.0], rtol=0.001, atol=0.1)
    for val in ct_adapter.reactor_idt_dict[0].values():
        assert val is not None
    assert almost_equal(ct_adapter.reactor_idt_dict[0][1.0][10.0][1200.0], 0.00526738418)


def test_simulate_rmg_methane_reduced():
    """
    Test the ``simulate()`` method for computing IDT for the reduced CH4 model.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4  # Reduced CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [800, 2000], 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.reactor_idt_dict is None
    ct_adapter.simulate()
    assert list(ct_adapter.reactor_idt_dict[0].keys()) == [1.0]
    assert list(ct_adapter.reactor_idt_dict[0][1.0].keys()) == [10.0]
    idt_at_10bar = ct_adapter.reactor_idt_dict[0][1.0][10.0]
    non_none_keys = [T for T, idt in idt_at_10bar.items() if idt is not None]
    assert almost_equal_lists(non_none_keys,
                              [820.5128, 842.1052, 864.8648, 888.88888, 914.28571, 941.176470, 969.6969, 1000.0,
                               1032.2580, 1066.66666, 1103.4482, 1142.85714, 1185.1851, 1230.76923, 1280.0, 1333.33333,
                               1391.30434, 1454.54545, 1523.8095, 1600.0, 1684.2105, 1777.77777, 1882.3529, 2000.0],
                              rtol=0.001, atol=0.1)
    assert any(v is not None for v in idt_at_10bar.values())
    assert almost_equal(idt_at_10bar[1600.0], 2.8396e-05)


def test_simulate_rmg_heptane():
    """
    Test the ``simulate()`` method for computing IDT for an RMG heptane model.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 3  # C7H16 model
    t3.set_paths()
    fix_cantera(model_path=t3.paths['cantera annotated'])
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1500, 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'n-heptane', 'smiles': 'CCCCCCC', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    assert ct_adapter.reactor_idt_dict is None
    assert set(ct_adapter.get_concentration_combinations()[1][0]) == {'n-heptane(1)', 'O2(2)', 'N2'}
    ct_adapter.simulate()
    assert ct_adapter.reactor_idt_dict[0][1.0][10.0][1500.0] is not None
    assert ct_adapter.reactor_idt_dict[0][1.0][10.0][1500.0] > 0


# T grids that T3's own test data defines, at 10 bar and phi = 1:
# (iteration, (fuel label, fuel SMILES), T range, number of T points, indices kept or None for all).
# 'c7_cut' keeps 1254.90, 1280.00, 1333.33 and 1600.00 K of the 25-point C7H16 grid to bound the run time.
IDT_GRIDS = {'ch4_25': (4, ('methane', 'C'), [800, 2000], 25, None),
             'ch4_band': (4, ('methane', 'C'), [1140, 1400], 20, None),
             'c7_cut': (3, ('n-heptane', 'CCCCCCC'), [1000, 1600], 25, (13, 14, 16, 24)),
             }
IGNITING_POINTS = {'ch4_25': 24, 'ch4_band': 20, 'c7_cut': 4}
# Tripwire bound on |d ln(IDT) / d(1/T)| * R between neighbouring grid points, in kcal/mol.
# Gas-phase ignition delays show apparent activation energies of tens of kcal/mol, NTC included.
MAX_APPARENT_EA_KCAL = 100.0


def _idt_grid_adapter(iteration: int,
                      fuel: tuple[str, str],
                      t_range: list[float],
                      criterion: str = 'max_dOHdt',
                      adapter_class: type = CanteraIDT,
                      ) -> CanteraIDT:
    """
    Build a CanteraIDT adapter for one of T3's test models with a fuel/O2/N2 mixture at phi = 1 and 10 bar.

    Args:
        iteration (int): The test-data iteration whose Cantera model is used.
        fuel (tuple[str, str]): The fuel label and SMILES.
        t_range (list[float]): The reactor's [T_min, T_max] in K.
        criterion (str): The IDT criterion the adapter uses.
        adapter_class (type): ``CanteraIDT`` or a subclass of it, such as ``CanteraRCM``.

    Returns:
        CanteraIDT: The adapter, with ``rmg['reactors'][0]`` holding the reactor spec.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = iteration
    t3.set_paths()
    if iteration == 3:
        fix_cantera(model_path=t3.paths['cantera annotated'])
    # The C7H16 model holds two species named O2, so its oxidizer needs the full name.
    oxidizer = 'O2(2)' if iteration == 3 else 'O2'
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P', 'T': t_range, 'P': 10, 'termination_rate_ratio': 0.01}]
    t3.rmg['species'] = [{'label': fuel[0], 'smiles': fuel[1], 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': oxidizer, 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = criterion
    adapter = adapter_class(t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=t3.logger,
                            atol=t3.rmg['model']['atol'], rtol=t3.rmg['model']['rtol'])
    if iteration == 3:
        # Checked here for every test on the C7H16 model: the oxidizer is O2(2), not O2(877).
        assert 'O2(2)' in adapter.get_concentration_combinations()[1][0]
    return adapter


@functools.lru_cache(maxsize=None)
def _production_and_full_horizon_idts(grid: str,
                                      criterion: str = 'max_dOHdt',
                                      ) -> tuple[tuple[float, float | None, float | None, str | None], ...]:
    """
    Compute, for every point of an ``IDT_GRIDS`` grid, the IDT the production path reports and the IDT
    ``compute_idt`` finds over the full-horizon trace (``return_time_history=True``, run to ``max_idt``).

    Cached per (grid, criterion) so the identity gate and the tripwires share one set of simulations.

    Args:
        grid (str): A key of ``IDT_GRIDS``.
        criterion (str): The IDT criterion, ``'max_dOHdt'`` or ``'max_radical_dt'``.

    Returns:
        tuple: ``(T, production IDT, full-horizon IDT, watched species)`` per point, in grid order. The watched
        species is the one the criterion selects on the full-horizon trace.
    """
    iteration, fuel, t_range, num_t_points, keep = IDT_GRIDS[grid]
    adapter = _idt_grid_adapter(iteration, fuel, t_range, criterion=criterion)
    phis, concentration_combinations = adapter.get_concentration_combinations()
    t_list, p_list = get_t_and_p_lists(adapter.rmg['reactors'][0], num_t_points=num_t_points)
    if keep is not None:
        t_list = [t_list[i] for i in keep]
    point = dict(r=0, p=p_list[0], x=concentration_combinations[0], phi=phis[0],
                 infile=adapter.paths['cantera annotated'], save_fig=False)
    rows = list()
    for t in t_list:
        production = adapter.simulate_idt_for_a_point(t=t, **point)
        time_history = adapter.simulate_idt_for_a_point(t=t, return_time_history=True, **point)
        watched = adapter._select_idt_radical(time_history)
        full_horizon = compute_idt(time_history=time_history, radical_label=watched,
                                   criterion=adapter.idt_criterion)
        rows.append((t, production, full_horizon, watched))
    return tuple(rows)


@pytest.mark.parametrize('grid', sorted(IDT_GRIDS))
def test_production_idt_equals_full_horizon_idt(grid):
    """
    The IDT the production path reports equals, exactly, the IDT ``compute_idt`` finds over the
    full-horizon trace of the same criterion: nothing may cut the trace short of ``max_idt``.
    """
    rows = _production_and_full_horizon_idts(grid)
    assert sum(full is not None for _, _, full, _ in rows) == IGNITING_POINTS[grid]
    mismatches = [(t, production, full) for t, production, full, _ in rows if production != full]
    assert mismatches == []


@pytest.mark.parametrize('grid', sorted(IDT_GRIDS))
def test_max_radical_dt_production_idt_equals_full_horizon_idt(grid):
    """
    The identity gate for ``max_radical_dt``: the production IDT equals the full-horizon IDT, exactly.

    The count comes first and is the part that can fail: while the criterion selected O2 (the oxidiser) it
    returned ``None`` at every point, and ``None == None`` would pass the identity check vacuously. It must
    return a value at every point where ``max_dOHdt`` ignites, and every pick on these grids is an OH species.
    """
    rows = _production_and_full_horizon_idts(grid, criterion='max_radical_dt')
    assert sum(production is not None for _, production, _, _ in rows) == IGNITING_POINTS[grid]
    mismatches = [(t, production, full) for t, production, full, _ in rows if production != full]
    assert mismatches == []
    assert {watched.split('(')[0] for _, production, _, watched in rows if production is not None} == {'OH'}


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_radical_dt'])
def test_rcm_production_idt_equals_full_horizon_idt(criterion):
    """
    ``CanteraRCM`` overrides only the reactor, so it inherits the criterion and the detection; one igniting
    point of the reduced CH4 model must report the full-horizon IDT exactly under either radical criterion.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1200, 1200], criterion=criterion, adapter_class=CanteraRCM)
    phis, concentration_combinations = adapter.get_concentration_combinations()
    point = dict(r=0, t=1200.0, p=10.0, x=concentration_combinations[0], phi=phis[0],
                 infile=adapter.paths['cantera annotated'], save_fig=False)
    production = adapter.simulate_idt_for_a_point(**point)
    time_history = adapter.simulate_idt_for_a_point(return_time_history=True, **point)
    full_horizon = compute_idt(time_history=time_history, radical_label=adapter._select_idt_radical(time_history),
                               criterion=criterion)
    assert production is not None
    assert production == full_horizon


def test_non_igniting_point_terminates_and_returns_none():
    """The 800 K point of the reduced CH4 grid never ignites within ``max_idt``: it must still end and report None."""
    t, production, full, _ = _production_and_full_horizon_idts('ch4_25')[0]
    assert t == 800.0
    assert production is None and full is None


@pytest.mark.parametrize('grid', ['ch4_25', 'ch4_band'])
def test_tripwire_idt_monotonic_in_t_methane(grid):
    """
    Tripwire: the CH4 IDT falls as T rises across the shipped grids (no NTC region for this model).
    It caught the truncated IDTs on these grids; it does not fire on them today.
    """
    idts = [production for _, production, _, _ in _production_and_full_horizon_idts(grid) if production is not None]
    assert len(idts) == IGNITING_POINTS[grid]
    rises = [(a, b) for a, b in zip(idts, idts[1:]) if b >= a]
    assert rises == []


@pytest.mark.parametrize('grid', sorted(IDT_GRIDS))
def test_tripwire_no_idt_jump_between_neighbouring_points(grid):
    """
    Tripwire: between neighbouring grid points, the apparent activation energy
    ``R * |d ln(IDT) / d(1/T)|`` stays below ``MAX_APPARENT_EA_KCAL``.
    Unlike the monotonicity tripwire, it also catches a wrong curve that is smooth and monotone,
    as on C7H16. It does not fire on the shipped grids today.
    """
    gas_constant_kcal = ct.gas_constant / 4184e3
    points = [(t, production) for t, production, _, _ in _production_and_full_horizon_idts(grid)
              if production is not None]
    assert len(points) == IGNITING_POINTS[grid]
    jumps = list()
    for (t_1, idt_1), (t_2, idt_2) in zip(points, points[1:]):
        apparent_ea = gas_constant_kcal * math.log(idt_1 / idt_2) / (1 / t_1 - 1 / t_2)
        if abs(apparent_ea) > MAX_APPARENT_EA_KCAL:
            jumps.append((t_1, t_2, idt_1, idt_2, apparent_ea))
    assert jumps == []


@functools.lru_cache(maxsize=None)
def _grid_production_traces(grid: str) -> tuple[CanteraIDT, tuple[tuple[float, ct.SolutionArray], ...]]:
    """
    Return an adapter and the production trace of every point of an ``IDT_GRIDS`` grid: the full-horizon trace
    without the ``t = 0`` row that ``return_time_history=True`` prepends, so the same samples the production
    path hands the detection. The trace is criterion-independent; the caller sets ``adapter.idt_criterion``.

    Args:
        grid (str): A key of ``IDT_GRIDS``.
    """
    iteration, fuel, t_range, num_t_points, keep = IDT_GRIDS[grid]
    adapter = _idt_grid_adapter(iteration, fuel, t_range)
    phis, concentration_combinations = adapter.get_concentration_combinations()
    t_list, p_list = get_t_and_p_lists(adapter.rmg['reactors'][0], num_t_points=num_t_points)
    if keep is not None:
        t_list = [t_list[i] for i in keep]
    point = dict(r=0, p=p_list[0], x=concentration_combinations[0], phi=phis[0],
                 infile=adapter.paths['cantera annotated'], save_fig=False)
    return adapter, tuple((t, adapter.simulate_idt_for_a_point(t=t, return_time_history=True, **point)[1:])
                          for t in t_list)


def _independent_verdict(time_history: ct.SolutionArray, label: str | None, criterion: str) -> tuple:
    """
    Read every refusal clause of the detection independently of ``find_idt_index`` and return
    ``(index or None, first clause that fires or None, horizon_ended)``, the clauses in the order the module
    documents them. It is the step-1 probe of the refusals plan, kept as the detection record's regression test.
    """
    times, temperatures = np.asarray(time_history.t), np.asarray(time_history.T)
    if len(times) < 2:
        return None, Refusal.FEW_SAMPLES, False
    step = np.where(np.diff(times) == 0, np.finfo(float).tiny, np.diff(times))
    t_index = int(np.argmax(np.diff(temperatures) / step))
    horizon_ended = bool(t_index > len(times) - 10 and temperatures[-1] > temperatures[0])
    if criterion == 'max_dTdt':
        clauses = [(Refusal.LATE_INDEX, t_index > len(times) - 10),
                   (Refusal.BEFORE_1E_12_S, times[t_index] < 1e-12),
                   (Refusal.SMALL_RISE, temperatures[t_index] - temperatures[0] < 50)]
        index = t_index
    elif label is None:
        return None, Refusal.NO_RADICAL_LABEL, horizon_ended
    else:
        c = np.asarray(time_history.X[:, time_history.species_index(label)], dtype=np.float64)
        if not np.any(c):
            return None, Refusal.ALL_ZERO, horizon_ended
        index = int(np.argmax(np.diff(c) / step))
        clauses = [(Refusal.LATE_INDEX, index > len(times) - 10),
                   (Refusal.BEFORE_1E_12_S, times[index] < 1e-12),
                   (Refusal.NO_GROWTH, c.max() < 100 * c[0]),
                   (Refusal.BELOW_RADICAL_FLOOR, c.max() < MIN_RADICAL_PEAK_MOLE_FRACTION),
                   (Refusal.HORIZON_ENDED, horizon_ended)]
    fired = [refusal for refusal, holds in clauses if holds]
    return (None, fired[0], horizon_ended) if fired else (index, None, horizon_ended)


# The only refusals on the shipped grids, measured: ch4_25's 800 K point, voided by the late index under every
# criterion. Every other point of the three grids ignites under all three criteria.
GRID_REFUSALS = {'ch4_25': {(800.0, criterion): Refusal.LATE_INDEX
                            for criterion in ('max_dOHdt', 'max_radical_dt', 'max_dTdt')},
                 'ch4_band': dict(),
                 'c7_cut': dict()}


@pytest.mark.parametrize('grid', sorted(IDT_GRIDS))
def test_detection_matches_an_independent_reading_of_each_clause(grid):
    """
    At every point of the shipped grids and under every criterion, the detection record agrees with an
    independent reading of each clause: same index, same refusal (the first clause that fires), same
    ``horizon_ended``. The refused set is asserted first, so an empty grid cannot pass.
    """
    adapter, traces = _grid_production_traces(grid)
    refused, mismatches = dict(), list()
    for t, time_history in traces:
        for criterion in ('max_dOHdt', 'max_radical_dt', 'max_dTdt'):
            adapter.idt_criterion = criterion
            label = adapter._select_idt_radical(time_history)
            detection = find_idt_index(time_history, radical_label=label, criterion=criterion)
            expected = _independent_verdict(time_history, label, criterion)
            if detection.refusal is not None:
                refused[(t, criterion)] = detection.refusal
            if (detection.index, detection.refusal, detection.horizon_ended) != expected or detection.watched != label:
                mismatches.append((t, criterion, detection, expected))
    assert refused == GRID_REFUSALS[grid]
    assert mismatches == []


def _one_sample_trace() -> ct.SolutionArray:
    """A one-sample trace of the reduced CH4 model whose OH mole fraction is not zero."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1200, 1200])
    model = ct.Solution(infile=adapter.paths['cantera annotated'])
    model.TPX = 1200.0, 10e5, {'methane(1)': 0.095, 'O2(2)': 0.19, 'N2': 0.714, 'OH(6)': 1e-3}
    time_history = ct.SolutionArray(model, extra='t')
    time_history.append(model.state, t=1e-6)
    return time_history


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_radical_dt', 'max_dTdt'])
def test_one_sample_trace_is_refused_by_the_two_sample_clause(criterion):
    """
    The two-sample clause sits at the top of the detection and covers every criterion: a one-sample trace under a
    radical criterion is refused as ``FEW_SAMPLES``, where it used to reach ``np.argmax`` of an empty array.
    """
    detection = find_idt_index(_one_sample_trace(), radical_label='OH(6)', criterion=criterion)
    assert detection == Detection(index=None, refusal=Refusal.FEW_SAMPLES, horizon_ended=False,
                                  watched=None if criterion == 'max_dTdt' else 'OH(6)', peak=None)


def test_detection_holds_an_index_or_a_refusal():
    """A ``Detection`` carries exactly one of an index and a refusal."""
    with pytest.raises(ValueError):
        Detection(index=None, refusal=None, horizon_ended=False, watched=None, peak=None)
    with pytest.raises(ValueError):
        Detection(index=3, refusal=Refusal.LATE_INDEX, horizon_ended=False, watched=None, peak=None)


def test_compute_idt_radical_floor():
    """
    A radical that never leaves the noise floor is not an ignition, even when its d[X]/dt peaks early enough
    to pass the horizon clause; a weak ignition in a dilute mixture still is.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    _, concentration_combinations = adapter.get_concentration_combinations()
    point = dict(r=0, p=10.0, phi=1.0, infile=adapter.paths['cantera annotated'], save_fig=False)
    # Stoichiometric CH4/air at 780 K: no temperature rise within max_idt, OH peaks near 1.5e-11.
    assert adapter.simulate_idt_for_a_point(t=780.0, x=concentration_combinations[0], **point) is None
    # Stoichiometric CH4/O2 at 0.2 % and 0.02 % in N2: ignitions with a 21 K and a 2 K rise, OH peaks near 1e-6.
    for t, reactive_fraction in [(1200.0, 2e-3), (1400.0, 2e-4)]:
        dilute = {'methane(1)': reactive_fraction / 3, 'O2(2)': 2 * reactive_fraction / 3, 'N2': 1 - reactive_fraction}
        assert adapter.simulate_idt_for_a_point(t=t, x=dilute, **point) is not None


def _radical_floor_warnings(caplog) -> list[logging.LogRecord]:
    """Return the WARNING records ``t3.simulate.cantera_idt`` emitted, selected by ``levelno``."""
    return [record for record in caplog.records
            if record.name == 't3.simulate.cantera_idt' and record.levelno == logging.WARNING]


def test_radical_floor_refusal_warns_on_the_production_path(caplog):
    """
    When the radical floor is the only clause that refuses an ignition, the production path logs one warning
    per point carrying the peak and the floor, so a real ignition of a very dilute mixture is not lost in silence.
    The point is stoichiometric CH4/O2 at 0.002 % in N2, 1400 K: OH peaks near 4.8e-9, and the trace did not end
    while heating, so the floor, not the horizon, is the reason. ``save_fig=False`` shows the warning does not hang
    on the figure flag.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    dilute = {'methane(1)': 2e-5 / 3, 'O2(2)': 4e-5 / 3, 'N2': 1 - 2e-5}
    with caplog.at_level(logging.WARNING, logger='t3.simulate.cantera_idt'):
        idt = adapter.simulate_idt_for_a_point(r=0, t=1400.0, p=10.0, x=dilute, phi=1.0,
                                               infile=adapter.paths['cantera annotated'], save_fig=False)
    assert idt is None
    warnings = _radical_floor_warnings(caplog)
    assert len(warnings) == 1
    message = warnings[0].getMessage()
    assert f'MIN_RADICAL_PEAK_MOLE_FRACTION = {MIN_RADICAL_PEAK_MOLE_FRACTION:.0e}' in message
    assert 'max_idt' not in message
    peak = float(message.split('peaks at mole fraction ')[1].split(',')[0])
    assert 1e-9 < peak < MIN_RADICAL_PEAK_MOLE_FRACTION


@pytest.mark.parametrize('criterion', ['max_dOHdt', 'max_radical_dt'])
def test_horizon_ended_trace_is_refused_with_one_warning(criterion, caplog):
    """
    780 K stoichiometric CH4/air on the reduced model ignites at 2.827 s, past the 1 s horizon; its trace ends
    while the mixture is still heating (+0.375 K, steepest rise in the last samples). Under ``max_radical_dt`` the
    detection used to report CH3OO(26)'s peak at 0.232 s as the IDT, a pre-ignition value; under ``max_dOHdt`` the
    floor voided it. Under both, the point is now refused, with exactly one warning that gives the horizon in use
    and says to raise it; under ``max_dOHdt`` it also carries the floor clause that refused OH first.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000], criterion=criterion)
    adapter.rmg['reactors'][0]['T'] = 780.0
    with caplog.at_level(logging.WARNING, logger='t3.simulate.cantera_idt'):
        idt_dict = adapter.simulate_idt_for_all_reactors(save_yaml=False, save_fig=False)
    assert idt_dict[0][1.0][10.0][780.0] is None
    warnings = _radical_floor_warnings(caplog)
    assert len(warnings) == 1
    message = warnings[0].getMessage()
    assert 'No ignition within max_idt = 1 s at reactor 0, T=780.0 K' in message
    assert 'still heating' in message and 'Raise sensitivity.max_idt' in message
    if criterion == 'max_dOHdt':
        assert 'OH(6) peaks at mole fraction' in message
    else:
        assert 'peaks at mole fraction' not in message


def test_horizon_ended_refusal_is_the_last_radical_clause():
    """
    The horizon clause refuses only a trace no earlier clause refused: at 780 K it is the reason under
    ``max_radical_dt`` (CH3OO(26) passes every other clause) and not under ``max_dOHdt`` (the floor refuses OH
    first). Both records carry ``horizon_ended``.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000], criterion='max_radical_dt')
    trace_780 = adapter._integrate_point(t=780.0, p=10.0, x=adapter.get_concentration_combinations()[1][0],
                                         infile=adapter.paths['cantera annotated'])
    radical = find_idt_index(trace_780, radical_label=adapter._select_idt_radical(trace_780),
                             criterion='max_radical_dt')
    oh = find_idt_index(trace_780, radical_label='OH(6)', criterion='max_dOHdt')
    assert (radical.watched, radical.refusal, radical.horizon_ended) == ('CH3OO(26)', Refusal.HORIZON_ENDED, True)
    assert (oh.refusal, oh.horizon_ended) == (Refusal.BELOW_RADICAL_FLOOR, True)


def test_radical_floor_refusal_is_silent_in_the_sa_worker(caplog):
    """
    The brute-force SA worker reruns the whole grid once per species and per reaction, so the same refusal must
    not warn there: the 780 K point that warns on the production path emits no warning through ``worker``.
    The refusal travels back as data instead, with the clause and ``horizon_ended``.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    adapter.rmg['reactors'][0]['T'] = 780.0
    work_dir = tempfile.mkdtemp()
    try:
        with caplog.at_level(logging.WARNING, logger='t3.simulate.cantera_idt'):
            result = worker(task=('kinetics', 0),
                              model_path=adapter.paths['cantera annotated'],
                              work_dir=work_dir,
                              t3=adapter.t3,
                              paths=adapter.paths,
                              rmg=adapter.rmg,
                              logger=adapter.logger,
                              atol=adapter.atol,
                              rtol=adapter.rtol,
                              )
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
    assert result.perturbed is True
    assert result.idt[0][1.0][10.0][780.0] is None
    assert result.refusals == {(0, 1.0, 10.0, 780.0): (Refusal.BELOW_RADICAL_FLOOR, True)}
    assert _radical_floor_warnings(caplog) == []


def test_get_atomic_number():
    """Cantera resolves standard labels (Ni as nickel, D as deuterium); the map covers only what Cantera rejects."""
    standard = ('H', 'C', 'N', 'O', 'Ar', 'He', 'Si', 'D')
    assert [get_atomic_number(label) for label in standard] == [1, 6, 7, 8, 18, 2, 14, 1]
    assert [get_atomic_number(label) for label in ('T', 'Ci', 'Oi', 'X')] == [1, 6, 8, 0]
    for label in ('Ni', 'Q', 'Ni15'):
        with pytest.raises(ValueError):
            get_atomic_number(label)


def test_get_electron_count():
    """``Σ Z × stoichiometry − charge``: odd for OH, H and CH3, even for O2, atomic O, CH2 and H2O."""
    def species(composition: dict, charge: float = 0.0) -> ct.Species:
        return ct.Species('s', composition, charge=charge)
    counts = {name: get_electron_count(species(composition)) for name, composition in
              [('OH', {'O': 1, 'H': 1}), ('H', {'H': 1}), ('CH3', {'C': 1, 'H': 3}), ('O2', {'O': 2}),
               ('O', {'O': 1}), ('CH2', {'C': 1, 'H': 2}), ('H2O', {'H': 2, 'O': 1}), ('OD', {'O': 1, 'D': 1})]}
    assert counts == {'OH': 9, 'H': 1, 'CH3': 9, 'O2': 16, 'O': 8, 'CH2': 8, 'H2O': 10, 'OD': 9}
    assert get_electron_count(species({'H': 3, 'O': 1}, charge=1.0)) == 10  # H3O+
    with pytest.raises(ValueError):
        get_electron_count(species({'Ni': 1, 'H': 1}))


def test_find_best_radical_skips_even_electron_species():
    """
    R1 keeps odd-electron species only: on a reduced CH4 trace at 1600 K, where O2 peaks above the pick, the
    pick is the non-inert odd-electron species with the highest peak, and it is OH.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000], criterion='max_radical_dt')
    phis, concentration_combinations = adapter.get_concentration_combinations()
    time_history = adapter.simulate_idt_for_a_point(r=0, t=1600.0, p=10.0, x=concentration_combinations[0],
                                                    phi=phis[0], infile=adapter.paths['cantera annotated'],
                                                    save_fig=False, return_time_history=True)
    pick = adapter._find_best_radical(time_history)
    peaks = {spc.name: float(time_history.X[:, i].max()) for i, spc in enumerate(adapter.model.species())}
    odd = [name for name in peaks if get_electron_count(adapter.model.species(name)) % 2 == 1
           and adapter.model.species_index(name) not in adapter.inert_index_list]
    assert peaks['O2(2)'] > peaks[pick]
    assert pick == max(odd, key=lambda name: peaks[name])
    assert pick.split('(')[0] == 'OH'


def test_get_concentration_combinations():
    """
    Test the ``get_concentration_combinations()`` method.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 1  # Seiser test model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1000, 'P': 1,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'nc7h16', 'smiles': 'CCCCCCC', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'o2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'n2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    equivalence_ratios, concentration_combinations = ct_adapter.get_concentration_combinations()
    assert equivalence_ratios == [1.0]
    assert concentration_combinations == [{'nc7h16': 1.0, 'o2': 11.0, 'n2': 41.36}]

    t3.iteration = 0  # NH3 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [800, 1750], 'P': [1, 100],
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'NH3', 'smiles': 'N', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [0.5, 1.0, 1.5]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    equivalence_ratios, concentration_combinations = ct_adapter.get_concentration_combinations()
    assert equivalence_ratios == [0.5, 1.0, 1.5]
    # The corrected formula gives: O2 = fuel * stoich / phi.
    # NH3 stoich = 0.75 → O2 columns: 1.5, 0.75, 0.5
    # N2 (default ratio 3.76): 5.64, 2.82, 1.88
    expected = [{'NH3(1)': 1.0, 'O2(3)': 1.5, 'N2(2)': 5.64},
                {'NH3(1)': 1.0, 'O2(3)': 0.75, 'N2(2)': 2.82},
                {'NH3(1)': 1.0, 'O2(3)': 0.5, 'N2(2)': 1.88}]
    assert len(concentration_combinations) == len(expected)
    for got, want in zip(concentration_combinations, expected):
        assert set(got.keys()) == set(want.keys())
        for k, v in want.items():
            assert almost_equal(got[k], v)


def _shared_name_adapter(tmp_path, species: list[dict], extra: dict[str, dict] | None = None) -> CanteraIDT:
    """
    Build an adapter on a small model that holds three pairs of species whose names differ only by the index:
    ``C2H4O(3)`` and ``C2H4O(4)``, ``CC=O(5)`` and ``CC=O(6)``, ``CH(7)`` and ``CH(8)``.
    ``extra`` adds species, as names with their compositions.
    """
    names = {'O2(1)': {'O': 2}, 'N2': {'N': 2}, 'OH(2)': {'O': 1, 'H': 1},
             **{name: {'C': 2, 'H': 4, 'O': 1} for name in ('C2H4O(3)', 'C2H4O(4)', 'CC=O(5)', 'CC=O(6)')},
             'CH(7)': {'C': 1, 'H': 1}, 'CH(8)': {'C': 1, 'H': 1}, **(extra or {})}
    model = {'phases': [{'name': 'gas', 'thermo': 'ideal-gas', 'elements': ['C', 'H', 'O', 'N'],
                         'species': list(names)}],
             'species': [{'name': name, 'composition': composition, 'thermo': {'model': 'constant-cp'}}
                         for name, composition in names.items()]}
    path = tmp_path / 'model.yaml'
    path.write_text(yaml.safe_dump(model))
    return CanteraIDT(t3={}, rmg={'species': species}, paths={'cantera annotated': str(path), 'figs': None},
                      logger=None)


def test_mixture_refuses_a_fuel_the_model_does_not_hold():
    """A fuel whose label matches no model species is an error, not a mixture without fuel."""
    adapter = _idt_grid_adapter(4, ('ethanol', 'CCO'), [800, 2000])
    with pytest.raises(ValueError, match="'ethanol' not found"):
        mixture = adapter.get_concentration_combinations()
        print(f'mixture without an error: {mixture}')


def test_label_shared_by_isomers_is_ambiguous(tmp_path):
    """A label that two model species share is refused."""
    adapter = _shared_name_adapter(tmp_path, species=[])
    with pytest.raises(ValueError, match="Ambiguous species label 'C2H4O'"):
        label = adapter.get_cantera_species_label('C2H4O')
        print(f'species without an error: {label}')


def test_experimental_smiles_is_not_mapped_by_a_model_name_equal_to_it(tmp_path):
    """A SMILES that no input species has is not mapped, though two model species have its text as their name."""
    adapter = _shared_name_adapter(tmp_path, species=[])
    composition = [SimpleNamespace(smiles='CC=O', mole_fraction=1.0)]
    assert adapter._map_experimental_composition(composition) == (None, 'CC=O')


def test_experimental_smiles_reports_an_ambiguous_label():
    """A SMILES whose input label matches two model species is reported as ambiguous, with both names."""
    adapter = _idt_grid_adapter(3, ('n-heptane', 'CCCCCCC'), [1000, 1600])
    adapter.rmg['species'][1]['label'] = 'O2'
    composition = [SimpleNamespace(smiles='[O][O]', mole_fraction=1.0)]
    with pytest.raises(ValueError, match="Ambiguous species label 'O2'") as error:
        mapped = adapter._map_experimental_composition(composition)
        print(f'map without an error: {mapped}')
    assert 'O2(2)' in str(error.value) and 'O2(877)' in str(error.value)


def test_mixture_refuses_an_inert_the_model_does_not_hold():
    """An inert with an amount whose label matches no model species is an error."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    adapter.rmg['species'].append({'label': 'Xe', 'smiles': '[Xe]', 'concentration': 0.1})
    with pytest.raises(ValueError, match="'Xe' not found"):
        adapter.get_concentration_combinations()


def test_mixture_ignores_absent_species_without_an_amount():
    """
    A species with amount 0, with or without a role, need not be in the model. The schema takes no ratio or fraction
    of 0, but water needs no oxygen to burn, so as a fuel it gives its oxidizer and diluent the amount 0.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    species = [{'label': 'H2O', 'smiles': 'O', 'role': 'fuel', 'equivalence_ratios': [1.0]},
               {'label': 'absent oxidizer', 'smiles': '[O][O]', 'role': 'oxidizer'},
               {'label': 'absent diluent', 'smiles': '[Ar]', 'role': 'diluent', 'diluent_to_oxidizer_ratio': 2.0},
               {'label': 'absent inert', 'smiles': '[Xe]', 'concentration': 0}]
    adapter.rmg['species'] = [RMGSpecies(**entry).model_dump() for entry in species]
    columns = determine_concentrations_by_equivalence_ratios(adapter.rmg['species'])['concentrations']
    assert columns == {'H2O': [1.0], 'absent oxidizer': [0.0], 'absent diluent': [0.0]}
    assert adapter.get_concentration_combinations()[1] == [{adapter.get_cantera_species_label('H2O'): 1.0}]


METHANE_FUEL = {'label': 'methane', 'smiles': 'C', 'role': 'fuel', 'equivalence_ratios': [1.0]}
O2_OXIDIZER = {'label': 'O2', 'smiles': '[O][O]', 'role': 'oxidizer'}
N2_DILUENT = {'label': 'N2', 'smiles': 'N#N', 'role': 'diluent'}


def _mixture_adapter(species: list[dict]) -> CanteraIDT:
    """Build an adapter on the methane model with the given input species, in the form the schema gives them."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [800, 2000])
    adapter.rmg['species'] = [RMGSpecies(**entry).model_dump() for entry in species]
    return adapter


@pytest.mark.parametrize('species, label, name', [
    ([METHANE_FUEL, O2_OXIDIZER, N2_DILUENT, {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0.5}],
     'O2(2)', 'O2(2)'),
    ([METHANE_FUEL, O2_OXIDIZER, N2_DILUENT, {'label': 'N2', 'smiles': 'N#N', 'concentration': 0.5}],
     'N2', 'N2'),
    ([METHANE_FUEL, {**O2_OXIDIZER, 'oxidizer_fraction': 0.5},
      {**O2_OXIDIZER, 'label': 'O2(2)', 'oxidizer_fraction': 0.5}, N2_DILUENT],
     'O2(2)', 'O2(2)'),
    ([METHANE_FUEL, {**O2_OXIDIZER, 'oxidizer_fraction': 0.5}, {**O2_OXIDIZER, 'oxidizer_fraction': 0.5}, N2_DILUENT],
     'O2', 'O2(2)'),
    ([{'label': 'methane(1)', 'smiles': 'C', 'concentration': 0.1},
      {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0.2},
      {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0.05},
      {'label': 'N2', 'smiles': 'N#N', 'concentration': 0.7}],
     'O2(2)', 'O2(2)'),
], ids=['B1-oxidizer-and-amount', 'B2-diluent-and-amount', 'B3-two-oxidizers-two-labels',
        'B4-two-oxidizers-one-label', 'B5-two-amounts'])
def test_mixture_refuses_a_second_entry_for_one_model_species(species, label, name):
    """Two input entries that give one model species an amount are an error: neither amount is dropped."""
    adapter = _mixture_adapter(species)
    with pytest.raises(ValueError) as error:
        mixture = adapter.get_concentration_combinations()
        print(f'mixture without an error: {mixture}')
    assert f"label '{label}' gives a second input entry for the model species '{name}'" in str(error.value)


def test_mixture_allows_a_second_entry_without_an_amount():
    """A second entry with no role and no amount, before or after the one with an amount, changes no mixture."""
    second = {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0}
    for species in ([METHANE_FUEL, O2_OXIDIZER, N2_DILUENT, second], [second, METHANE_FUEL, O2_OXIDIZER, N2_DILUENT]):
        phis, mixtures = _mixture_adapter(species).get_concentration_combinations()
        assert phis == [1.0]
        assert mixtures == [{'methane(1)': 1.0, 'O2(2)': 2.0, 'N2': pytest.approx(7.52)}]


def test_mixture_allows_one_amount_per_species_without_equivalence_ratios():
    """Amounts alone, one entry per species, are allowed; without equivalence ratios there are no combinations."""
    adapter = _mixture_adapter([{'label': 'methane(1)', 'smiles': 'C', 'concentration': 0.1},
                                {'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0.2},
                                {'label': 'N2', 'smiles': 'N#N', 'concentration': 0.7}])
    assert adapter.get_concentration_combinations() == (None, None)


def _plain_amounts(*labels: str) -> list[dict]:
    """Return methane, O2 and N2 at phi = 1 as input species with the given labels, by plain amounts without roles."""
    return [{'label': label, 'smiles': smiles, 'concentration': amount}
            for label, smiles, amount in zip(labels, ('C', '[O][O]', 'N#N'), (1.0, 2.0, 7.52), strict=True)]


def _idt_at_1400_k(species: list[dict]) -> float | None:
    """Return the ignition time that the methane model gives for the input species at 1400 K and 10 bar."""
    adapter = _mixture_adapter(species)
    adapter.rmg['reactors'][0]['T'] = 1400
    idts = adapter.simulate_idt_for_all_reactors(save_fig=False)
    (idt,) = [idt for by_p in idts[0].values() for by_t in by_p.values() for idt in by_t.values()]
    return idt


def test_plain_amounts_give_one_time_however_the_mixture_is_written():
    """One mixture by plain amounts with the model's names, by plain amounts with short labels, and by roles."""
    by_names = _idt_at_1400_k(_plain_amounts('methane(1)', 'O2(2)', 'N2'))
    assert by_names is not None and by_names > 0
    assert _idt_at_1400_k([METHANE_FUEL, O2_OXIDIZER, N2_DILUENT]) == pytest.approx(by_names, rel=1e-6)
    assert _idt_at_1400_k(_plain_amounts('methane', 'O2', 'N2')) == by_names


def test_plain_amount_of_a_species_the_model_does_not_hold():
    """A plain amount whose label matches no model species is T3's own error, with the label."""
    with pytest.raises(ValueError, match="Species 'argon' not found in the Cantera model"):
        idt = _idt_at_1400_k(_plain_amounts('methane', 'O2', 'argon'))
        print(f'ignition time without an error: {idt}')


def test_plain_amounts_refuse_a_second_entry_for_one_model_species():
    """A short label and the model's name of one species, each with an amount, are an error: no amount is dropped."""
    species = _plain_amounts('methane', 'O2', 'N2') + [{'label': 'O2(2)', 'smiles': '[O][O]', 'concentration': 0.5}]
    with pytest.raises(ValueError, match="'O2\\(2\\)' gives a second input entry for the model species 'O2\\(2\\)'"):
        idt = _idt_at_1400_k(species)
        print(f'ignition time without an error: {idt}')


def test_full_name_selects_its_own_isomer(tmp_path):
    """The full name of an isomer returns that isomer, and an index the model does not hold returns nothing."""
    adapter = _shared_name_adapter(tmp_path, species=[])
    assert adapter.get_cantera_species_label('C2H4O(4)') == 'C2H4O(4)'
    assert adapter.get_cantera_species_label('C2H4O(99)') is None


def _compare_target(adapter: CanteraIDT, tmp_path, target: str) -> dict:
    """Compare the adapter with one experimental point whose ignition is defined by ``target``."""
    point = {'temperature': {'value': 1200.0, 'units': 'K'}, 'pressure': {'value': 10.0, 'units': 'bar'},
             'composition': [{'smiles': 'CC=O', 'mole_fraction': 1.0}], 'apparatus': 'shock tube',
             'ignition_definition': {'target': target, 'type': 'max'}, 'idt': {'value': 2.5, 'units': 'ms'},
             'uncertainty': {'value': 0.2, 'units': 'ms'}, 'source': {'doi': '10.0000/example', 'record': 'Table 2'}}
    path = tmp_path / 'experiment.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': [point]}))
    return adapter.compare_with_experiment(str(path))


def test_absent_ignition_target_is_a_typed_refusal(tmp_path):
    """An ignition target that matches no species refuses its point and names the target."""
    adapter = _shared_name_adapter(tmp_path, species=[{'label': 'CC=O(5)', 'smiles': 'CC=O'}])
    result = _compare_target(adapter, tmp_path, 'OH*')
    assert result['refusals_by_reason'] == {'target species absent': 1}
    assert "'OH*'" in result['points'][0]['refusal']['detail']


def test_ambiguous_ignition_target_is_a_typed_refusal(tmp_path):
    """An ignition target that matches two species refuses its point and names both."""
    adapter = _shared_name_adapter(tmp_path, species=[{'label': 'CC=O(5)', 'smiles': 'CC=O'}])
    result = _compare_target(adapter, tmp_path, 'CH')
    assert result['refusals_by_reason'] == {'ambiguous species': 1}
    assert "'CH(7)', 'CH(8)'" in result['points'][0]['refusal']['detail']


def test_label_that_ends_in_two_indices_is_a_known_limit(tmp_path):
    """
    Known limit, pinned as it is today: in a model with ``A(1)`` and ``A(1)(2)``, the label ``A(1)`` finds the
    first by its full name. A species that the input labels ``A(1)`` and RMG names ``A(1)(2)`` is not found by it.
    """
    adapter = _shared_name_adapter(tmp_path, species=[], extra={'A(1)': {'H': 2}, 'A(1)(2)': {'H': 2}})
    assert adapter.get_cantera_species_label('A(1)') == 'A(1)'
    assert adapter.get_cantera_species_label('A(1)(2)') == 'A(1)(2)'
    assert adapter.get_cantera_species_label('A') == 'A(1)'


def test_perturb_enthalpy():
    """
    Test the ``perturb_enthalpy()`` function.
    """
    model_path = os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4.yaml')
    perturbed_model_path = os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4_perturbed.yaml')
    model = ct.Solution(model_path)
    assert almost_equal(model.species('N2(2)').thermo.h(298), -0.0405687)
    assert almost_equal(model.species('N2(2)').thermo.s(298), 191501.4639)
    assert almost_equal(model.species('N2(2)').thermo.cp(298), 29083.8382)
    success = perturb_enthalpy(original_path=model_path, perturbed_path=perturbed_model_path, species_index=3)
    assert success is True
    perturbed_model = ct.Solution(perturbed_model_path)
    assert almost_equal(perturbed_model.species('N2(2)').thermo.h(298), 99999.959431)
    assert almost_equal(perturbed_model.species('N2(2)').thermo.s(298), 191501.4639)
    assert almost_equal(perturbed_model.species('N2(2)').thermo.cp(298), 29083.8382)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.h(298) - model.species("N2(2)").thermo.h(298), 1e5)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.h(2000) - model.species("N2(2)").thermo.h(2000), 1e5)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.s(298) - model.species("N2(2)").thermo.s(298), 0.0)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.s(2000) - model.species("N2(2)").thermo.s(2000), 0.0)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.cp(298) - model.species("N2(2)").thermo.cp(298), 0.0)
    assert almost_equal(perturbed_model.species("N2(2)").thermo.cp(2000) - model.species("N2(2)").thermo.cp(2000), 0.0)

    original, modified = 87426041.87140828, 87526041.8714083
    assert almost_equal(model.species('H4N2(1)').thermo.h(0.1), original)
    success = perturb_enthalpy(original_path=model_path, perturbed_path=perturbed_model_path, species_index=2)
    assert success is True
    perturbed_model = ct.Solution(perturbed_model_path)
    assert almost_equal(perturbed_model.species('H4N2(1)').thermo.h(0.1), modified)
    assert almost_equal(modified - original, DELTA_H * 1e6)  # this is 0.1 kJ/mol in J/kmol units
    if os.path.exists(perturbed_model_path):
        os.remove(perturbed_model_path)


def test_perturb_reaction_rate_coefficient():
    """
    Test the ``perturb_reaction_rate_coefficient()`` function.
    """
    model_path = os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4.yaml')
    perturbed_model_path = os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4_perturbed.yaml')
    original_model = ct.Solution(model_path)

    # Test Simple Arrhenius
    reaction_index = 1
    original_A = original_model.reaction(reaction_index).rate.pre_exponential_factor
    success = perturb_reaction_rate_coefficient(model_path, perturbed_model_path, reaction_index)
    assert success is True
    perturbed_model = ct.Solution(perturbed_model_path)
    perturbed_A = perturbed_model.reaction(reaction_index).rate.pre_exponential_factor
    assert almost_equal(perturbed_A, original_A * (1 + DELTA_K))

    # Test Falloff reaction
    reaction_index = 2
    original_low_A = original_model.reaction(reaction_index).rate.low_rate.pre_exponential_factor
    original_high_A = original_model.reaction(reaction_index).rate.high_rate.pre_exponential_factor
    success = perturb_reaction_rate_coefficient(model_path, perturbed_model_path, reaction_index)
    assert success is True
    perturbed_model = ct.Solution(perturbed_model_path)
    perturbed_low_A = perturbed_model.reaction(reaction_index).rate.low_rate.pre_exponential_factor
    perturbed_high_A = perturbed_model.reaction(reaction_index).rate.high_rate.pre_exponential_factor
    assert almost_equal(perturbed_low_A, original_low_A * (1 + DELTA_K))
    assert almost_equal(perturbed_high_A, original_high_A * (1 + DELTA_K))

    # Test Pressure-Dependent Arrhenius
    reaction_index = 5
    original_rates = [rc[1].pre_exponential_factor for rc in original_model.reaction(reaction_index).rate.rates]
    success = perturb_reaction_rate_coefficient(model_path, perturbed_model_path, reaction_index)
    assert success is True
    perturbed_model = ct.Solution(perturbed_model_path)
    perturbed_rates = [rc[1].pre_exponential_factor for rc in perturbed_model.reaction(reaction_index).rate.rates]
    for original_A, perturbed_A in zip(original_rates, perturbed_rates):
        assert almost_equal(perturbed_A, original_A * (1 + DELTA_K))

    if os.path.exists(perturbed_model_path):
        os.remove(perturbed_model_path)


def test_get_h298():
    """Test the ``get_h298()`` function."""
    model = ct.Solution(os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4.yaml'))
    assert almost_equal(get_h298(model, 2), 97.5703)  # N2H4
    assert almost_equal(get_h298(model, 3), 0.0)  # N2
    assert almost_equal(get_h298(model, 4), 217.98615)  # H


def test_get_Ea_units():
    """
    Test the ``get_Ea_units()`` function.
    """
    assert get_Ea_units(os.path.join(TEST_DATA_BASE_PATH, 'models', 'N2H4.yaml')) == 'kcal/mol'
    assert get_Ea_units(os.path.join(TEST_DATA_BASE_PATH, 'models', 'eA_units.yaml')) == 'J/mol'


def test_get_pressure_from_cantera():
    """
    Test the ``get_pressure_from_cantera()`` function.
    """
    assert get_pressure_from_cantera('1 bar') == 1.0
    assert get_pressure_from_cantera('3 atm') == 3 * 1.01325
    assert get_pressure_from_cantera('100 Pa') == 1e-3


def test_calculate_arrhenius_rate_coefficient():
    """
    Test the ``calculate_arrhenius_rate_coefficient()`` function.
    """
    assert almost_equal(calculate_arrhenius_rate_coefficient(
        A=1e12, n=0.5, Ea=30, T=1000, Ea_units='cal/mol') / 3.11e+13, 1.0, places=2)
    assert almost_equal(calculate_arrhenius_rate_coefficient(
        A=1e12, n=0.5, Ea=30, T=1000, Ea_units='kcal/mol') / 8.78e+06, 1.0, places=2)
    assert almost_equal(calculate_arrhenius_rate_coefficient(
        A=1e12, n=0.5, Ea=8.2, T=1000, Ea_units='kJ/mol') / 1.18e+13, 1.0, places=2)
    assert almost_equal(calculate_arrhenius_rate_coefficient(
        A=1e12, n=0.5, Ea=8200, T=1000, Ea_units='J/mol') / 1.18e+13, 1.0, places=2)


def test_calculate_troe_rate_coefficient():
    """
    Test the ``calculate_troe_rate_coefficient()`` function.
    """
    reaction_data = {'equation': 'NH2(5) + NH2(5) (+M) <=> H4N2(1) (+M)',
                     'type': 'falloff',
                     'low-P-rate-constant': {'A': 1.6e+34, 'b': -5.49, 'Ea': 1.987},
                     'high-P-rate-constant': {'A': 5.6e+14, 'b': -0.414, 'Ea': 0.066},
                     'Troe': {'A': 0.31, 'T3': 1.0e-30, 'T1': 1.0e+30},
                     'efficiencies': {'N2(2)': 1.0, 'Ar': 0.5, 'ammonia(9)': 2.93}}
    assert almost_equal(calculate_troe_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=0.1, Ea_units='cal/mol') / 3.69e+11, 1.0, places=2)
    assert almost_equal(calculate_troe_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=100, Ea_units='cal/mol') / 1.72e+13, 1.0, places=2)
    reaction_data = {'equation': 'H4N2(1) (+M) <=> H(3) + H3N2(6) (+M)',
                     'type': 'falloff',
                     'low-P-rate-constant': {'A': 1.95e+47, 'b': -8.5, 'Ea': 82.384},
                     'high-P-rate-constant': {'A': 5.69e+14, 'b': -0.28, 'Ea': 81.034}}
    assert almost_equal(calculate_troe_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=0.1, Ea_units='cal/mol') / 7.81e+13, 1.0, places=2)
    assert almost_equal(calculate_troe_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=100, Ea_units='cal/mol') / 7.90e+13, 1.0, places=2)


def test_calculate_plog_rate_coefficient():
    """
    Test the ``calculate_plog_rate_coefficient()`` function.
    """
    reaction_data = {'equation': 'NH2(5) + NH2(5) <=> H(3) + H3N2(6)',
                     'type': 'pressure-dependent-Arrhenius',
                     'rate-constants': [{'P': '0.1 atm', 'A': 9.2e+11, 'b': -0.01, 'Ea': 10.014},
                                        {'P': '1.0 atm', 'A': 1.2e+12, 'b': -0.03, 'Ea': 10.084},
                                        {'P': '10.0 atm', 'A': 4.7e+12, 'b': -0.2, 'Ea': 10.62}]}
    assert almost_equal(calculate_plog_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=0.5, Ea_units='cal/mol') / 9.33e+11, 1.0, places=2)
    assert almost_equal(calculate_plog_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=7.5, Ea_units='cal/mol') / 1.15e+12, 1.0, places=2)


def test_calculate_chebyshev_rate_coefficient():
    """
    Test the ``calculate_chebyshev_rate_coefficient()`` function.
    """
    reaction_data = {'equation': 'N2H3 <=> N2H2 + H',
                     'type': 'Chebyshev',
                     'temperature-range': [300.0, 3000.0],
                     'pressure-range': ['0.01 bar', '100 bar'],
                     'data': [[-6.40114, 0.924384, -0.148344, 0.00833621],
                              [14.5099, 0.809594, 0.0374586, -0.0271928],
                              [-0.620903, 0.192692, 0.0680562, 0.00277832],
                              [-0.312241, 0.0135261, 0.0200691, 0.00804536],
                              [-0.133503, -0.0148586, -0.000903153, 0.00233355],
                              [-0.0440289, -0.012249, -0.00402369, -0.000514046]]}
    assert almost_equal(calculate_chebyshev_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=100) / 2.48e+03, 1.0, places=2)
    assert almost_equal(calculate_chebyshev_rate_coefficient(
        reaction_data=reaction_data, T=1500, P=0.5) / 8.19e+04, 1.0, places=2)
    assert almost_equal(calculate_chebyshev_rate_coefficient(
        reaction_data=reaction_data, T=1000, P=20) / 1.49e+03, 1.0, places=2)
    assert almost_equal(calculate_chebyshev_rate_coefficient(
        reaction_data=reaction_data, T=2000, P=10) / 1.26e+07, 1.0, places=2)
    for T, P in ((299.0, 1.0), (3001.0, 1.0), (1000.0, 0.009), (1000.0, 101.0)):
        with pytest.raises(ChebyshevRangeError):
            calculate_chebyshev_rate_coefficient(reaction_data=reaction_data, T=T, P=P)


def test_get_top_sa_coefficients():
    """Test the ``get_top_sa_coefficients()`` function."""
    data_path = os.path.join(TEST_DATA_BASE_PATH, 'sa_idt_1.yaml')
    top_sa_dict = get_top_sa_coefficients(idt_sa_dict=read_yaml_file(data_path),
                                          top_species=10,
                                          top_reactions=10)
    assert top_sa_dict['kinetics']['IDT'][0][1.0][10.0][1000.0] == {13: 0.3205566319720274,
                                                                    14: -0.22644432990213972,
                                                                    45: -0.2211180397468687,
                                                                    46: -0.24633871316234654,
                                                                    47: 0.2964208373351383,
                                                                    51: -0.11147805613602418,
                                                                    67: 0.22325779078467647,
                                                                    68: -0.31029061953466325,
                                                                    77: 0.15626917713911037,
                                                                    110: -0.2865901229666261}
    assert top_sa_dict['kinetics']['IDT'][0][1.0][10.0][1280.0] == {14: 0.15935729904061308,
                                                                    44: -0.12459281014675062,
                                                                    47: -0.6053434095960982,
                                                                    51: -0.44917550899211955,
                                                                    53: -0.24370751128422777,
                                                                    64: -0.21607974243243627,
                                                                    67: -0.20653334574996596,
                                                                    75: -0.21197372330142064,
                                                                    77: -0.20221059540821848,
                                                                    81: -0.21607829777848703}
    assert top_sa_dict['thermo']['IDT'][0][1.0][10.0][1600.0] == {3: 0.021847208262576294,
                                                                  4: -0.01674391971202145,
                                                                  5: 0.00706845583932834,
                                                                  6: -0.007669745192204748,
                                                                  9: 0.002504932522953768,
                                                                  11: 0.01786371289736624,
                                                                  18: -0.05249629811869966,
                                                                  19: 0.03296233019706528,
                                                                  20: 0.0022711498018319824,
                                                                  21: -0.005124399631177829}
    assert top_sa_dict['thermo']['IDT'][0][1.0][10.0][2000.0] == {3: 0.0056417741975125545,
                                                                  4: -0.006821261336671581,
                                                                  5: 0.01210001530866201,
                                                                  6: -0.003575609137733701,
                                                                  10: 0.0012149600916090855,
                                                                  11: 0.003058814430615631,
                                                                  18: -0.027582072400766624,
                                                                  19: 0.01896165943937473,
                                                                  24: -0.001310798627769729,
                                                                  27: -0.0008972909873407294}

    data_path = os.path.join(TEST_DATA_BASE_PATH, 'sa_idt_2.yaml')
    top_sa_dict = get_top_sa_coefficients(idt_sa_dict=read_yaml_file(data_path),
                                          top_species=10,
                                          top_reactions=10)
    assert top_sa_dict['kinetics']['IDT'][0][1.0][10.0][1200.0] == {0: -0.1753106434982762,
                                                                    15: 0.12127708624343236,
                                                                    62: -0.1253435501225756,
                                                                    65: -0.1845257082104551,
                                                                    66: -0.1334340281883038,
                                                                    85: -0.10664923956319464,
                                                                    90: 0.12718281741288295,
                                                                    108: -0.15507533285747638,
                                                                    165: -0.11471694565718685,
                                                                    245: -0.11446478011585266}
    assert top_sa_dict['thermo']['IDT'][0][1.0][10.0][1200.0] == {2: -0.005988036940960675,
                                                                  3: -0.09572951383236826,
                                                                  4: 0.0210129385535655,
                                                                  5: -0.04500208755278678,
                                                                  9: 0.08203778520740615,
                                                                  10: 0.005072337466243485,
                                                                  12: -0.01147549061238161,
                                                                  24: 0.011809516976394461,
                                                                  34: 0.005113408917627866,
                                                                  35: 0.005070908258511206}


def test_compute_idt_sa_normalizes_by_actual_delta():
    """``compute_idt_sa`` must normalize each coefficient by the delta actually applied.

    The base run gives IDT=1.0 s. A +10% kinetics perturbation (index 0) and a +5%
    kinetics perturbation (index 1) both raise IDT to 1.1 and 1.05 respectively, i.e.
    the same true normalized sensitivity (dlnIDT/dlnk = 1.0). Without per-task deltas
    both would be normalized by the scalar base delta and disagree; with ``task_deltas``
    each is divided by its own delta and they agree.
    """
    reactor_idt_dict = {0: {1.0: {10.0: {1000.0: 1.0}}}}
    perturbed = {
        'thermo': {'IDT': {}},
        'kinetics': {'IDT': {
            0: {0: {1.0: {10.0: {1000.0: 1.10}}}},  # perturbed with delta_k = 0.10
            1: {0: {1.0: {10.0: {1000.0: 1.05}}}},  # perturbed with delta_k = 0.05 (e.g. a retry)
        }},
    }
    # Scalar-only normalization (no task_deltas): both divided by base delta_k=0.05.
    scalar = compute_idt_sa(reactor_idt_dict, perturbed, delta_h=0.1, delta_k=0.05)
    assert almost_equal(scalar['kinetics']['IDT'][0][1.0][10.0][1000.0][0], 2.0)  # 0.10/(1*0.05)
    assert almost_equal(scalar['kinetics']['IDT'][0][1.0][10.0][1000.0][1], 1.0)  # 0.05/(1*0.05)

    # Per-task deltas: index 0 actually used 0.10, index 1 used 0.05 -> both recover 1.0.
    task_deltas = {('kinetics', 0): 0.10, ('kinetics', 1): 0.05}
    fixed = compute_idt_sa(reactor_idt_dict, perturbed, delta_h=0.1, delta_k=0.05, task_deltas=task_deltas)
    assert almost_equal(fixed['kinetics']['IDT'][0][1.0][10.0][1000.0][0], 1.0)  # 0.10/(1*0.10)
    assert almost_equal(fixed['kinetics']['IDT'][0][1.0][10.0][1000.0][1], 1.0)  # 0.05/(1*0.05)


def test_get_t_and_p_lists_row():
    """In idt_mode='row', T and P are taken verbatim (no range expansion)."""
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [1000, 1100],
                           'P': [10, 20],
                           'termination_rate_ratio': 0.01,
                           'idt_mode': 'row'}]
    ct_adapter = _make_idt_adapter(t3)
    T_list, P_list = get_t_and_p_lists(ct_adapter.rmg['reactors'][0])
    assert T_list == [1000.0, 1100.0]
    assert P_list == [10.0, 20.0]



def test_get_t_and_p_lists_explicit_values():
    """In idt_mode='matrix', T and P lists longer than two are taken verbatim, in order."""
    reactor = {'T': [1200, 800, 1000], 'P': [5, 1, 20, 2], 'idt_mode': 'matrix'}
    T_list, P_list = get_t_and_p_lists(reactor)
    assert T_list == [1200.0, 800.0, 1000.0]
    assert P_list == [5.0, 1.0, 20.0, 2.0]
    assert all(isinstance(v, float) for v in T_list + P_list)

def test_idt_mode_row():
    """Test that idt_mode='row' produces index-aligned (T, P, phi) tuples, not a full matrix."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 2  # CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': [1000, 1100, 1200],
                           'P': [10, 20, 30],
                           'termination_rate_ratio': 0.01,
                           'idt_mode': 'row'},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [0.5, 1.0, 1.5]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    ct_adapter.simulate()
    # Row mode: exactly 3 conditions (one per index), not 3*3*3=27
    total_conditions = 0
    for phi_data in ct_adapter.reactor_idt_dict[0].values():
        for p_data in phi_data.values():
            total_conditions += len(p_data)
    assert total_conditions == 3


def test_multi_reactor():
    """Test that two reactor blocks produce separate entries in reactor_idt_dict."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 2  # CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01},
                          {'type': 'gas batch constant T P',
                           'T': 1100, 'P': 20,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    ct_adapter.simulate()
    assert set(ct_adapter.reactor_idt_dict.keys()) == {0, 1}
    # Reactor 0: T=1200, P=10
    assert 10.0 in ct_adapter.reactor_idt_dict[0][1.0]
    assert 1200.0 in ct_adapter.reactor_idt_dict[0][1.0][10.0]
    # Reactor 1: T=1100, P=20
    assert 20.0 in ct_adapter.reactor_idt_dict[1][1.0]
    assert 1100.0 in ct_adapter.reactor_idt_dict[1][1.0][20.0]


def test_idt_criterion_max_dTdt():
    """Test that max_dTdt criterion produces a valid IDT that differs from max_dOHdt."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4  # Reduced CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    # Run with max_dOHdt
    t3.t3['sensitivity']['idt_criterion'] = 'max_dOHdt'
    ct_adapter_oh = _make_idt_adapter(t3)
    ct_adapter_oh.simulate()
    idt_oh = ct_adapter_oh.reactor_idt_dict[0][1.0][10.0][1200.0]

    # Run with max_dTdt
    t3.t3['sensitivity']['idt_criterion'] = 'max_dTdt'
    ct_adapter_dTdt = _make_idt_adapter(t3)
    ct_adapter_dTdt.simulate()
    idt_dTdt = ct_adapter_dTdt.reactor_idt_dict[0][1.0][10.0][1200.0]

    assert idt_oh is not None and idt_oh > 0
    assert idt_dTdt is not None and idt_dTdt > 0
    # Both should be in a physically reasonable range (1e-6 to 1 s)
    assert 1e-6 < idt_oh < 1.0
    assert 1e-6 < idt_dTdt < 1.0


def test_compute_idt_radical_resize_safe():
    """compute_idt must extract the radical concentration column without triggering the
    numpy-2.x ``cannot resize`` SolutionArray error, and return a positive IDT."""
    model = ct.Solution('h2o2.yaml')
    model.TPX = 1100, 10 * 1e5, 'H2:2, O2:1, AR:4'
    reactor = ct.IdealGasReactor(model)
    net = ct.ReactorNet([reactor])
    time_history = ct.SolutionArray(model, extra='t')
    t = 0.0
    while t < 1.0:
        t = net.step()
        time_history.append(reactor.thermo.state, t=t)
    idt = compute_idt(time_history=time_history, radical_label='OH', criterion='max_dOHdt')
    assert idt is not None and 1e-6 < idt < 1.0


def test_plot_idt_vs_temperature_creates_png():
    """plot_idt_vs_temperature draws a connected line+marker sim curve and writes a PNG
    without crashing (regression: ax.scatter(linestyle=...) drew no line / could TypeError)."""
    figs_path = tempfile.mkdtemp()
    try:
        idt_dict = {1.0: {10.0: {1000.0: 1e-3, 1200.0: 1e-4, 1100.0: 3e-4}}}
        plot_idt_vs_temperature(idt_dict, figs_path=figs_path, reactor_index=0)
        out = os.path.join(figs_path, 'IDT_vs_T', 'R0_1.0_10.00_bar.png')
        assert os.path.isfile(out)
    finally:
        shutil.rmtree(figs_path, ignore_errors=True)


def test_no_radical_found():
    """Test graceful handling when no radical (OH/H) is present in the model."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 2  # CH4 model
    t3.set_paths()
    ct_adapter = _make_idt_adapter(t3)
    # Simulate a scenario where no radical is found
    ct_adapter.radical_label = None
    ct_adapter.idt_criterion = 'max_dOHdt'
    # compute_idt with radical_label=None should return None
    result = compute_idt(time_history=ct.SolutionArray(ct_adapter.model, 0, extra='t'),
                         radical_label=None, criterion='max_dOHdt')
    assert result is None


def test_experimental_comparison():
    """Test the experimental comparison method with synthetic data."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4  # Reduced CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    ct_adapter = _make_idt_adapter(t3)
    ct_adapter.simulate()
    sim_idt = ct_adapter.reactor_idt_dict[0][1.0][10.0][1200.0]
    assert sim_idt is not None

    # Create a temporary experimental data file
    exp_data = {
        'citation': 'Test et al., 2024',
        'data': [
            {'T': 1200, 'P': 10, 'phi': 1.0, 'idt': sim_idt * 1.5},  # 50% off
        ],
    }
    with tempfile.NamedTemporaryFile(mode='w', suffix='.yaml', delete=False) as f:
        yaml.dump(exp_data, f)
        exp_path = f.name

    try:
        result = ct_adapter.compare_with_experiment(exp_path)
        assert result['citation'] == 'Test et al., 2024'
        assert result['n_points'] == 1
        assert result['n_matched'] == 1
        assert result['rmse_log'] is not None
        # log10(1/1.5) ≈ -0.176
        assert almost_equal(abs(result['rmse_log']), 0.176, places=2)
    finally:
        os.remove(exp_path)


def test_sa_threshold_filtering():
    """Test that SA_threshold filtering reduces the number of returned species/reactions."""
    from t3.simulate.cantera_idt import get_top_sa_coefficients
    data_path = os.path.join(TEST_DATA_BASE_PATH, 'sa_idt_1.yaml')
    idt_sa_dict = read_yaml_file(data_path)
    # With default top-N, we get 10 entries
    top_all = get_top_sa_coefficients(idt_sa_dict=idt_sa_dict, top_species=10, top_reactions=10)

    # Manually filter at high threshold — fewer should survive
    high_threshold = 0.25
    for t_val in top_all['kinetics']['IDT'][0][1.0][10.0]:
        data = top_all['kinetics']['IDT'][0][1.0][10.0][t_val]
        filtered = {k: v for k, v in data.items() if abs(v) > high_threshold}
        assert len(filtered) <= len(data)


def test_worker_failure_logging():
    """A task that fails twice is reported in ``t3.log``, and every other task still gives its coefficient."""
    # One worker: a patched worker does not reach the processes of a pool.
    adapter = _top_rop_adapter([1200.0], reactions=3, species=0, max_sa_workers=1)
    adapter.logger.verbose = 20
    chosen = [index for tokens in adapter.sa_selection.values() for index in tokens['kinetics']]

    def failing_worker(task, *args, **kwargs):
        if task == ('kinetics', chosen[0]):
            raise RuntimeError('Simulated worker failure')
        return worker(task, *args, **kwargs)

    with patch('t3.simulate.cantera_idt.worker', failing_worker):
        result = adapter.get_sa_coefficients()
    assert set(_coefficients_by_point(result, 'kinetics')[1200.0]) == set(chosen[1:]) and len(chosen) == 3
    tasks = read_yaml_file(adapter.paths['SA IDT report'])['tasks']
    assert (tasks['total'], tasks['returned'], tasks['failed'], tasks['retried']) == (3, 2, 1, 1)
    with open(adapter.logger.log_file) as f:
        log = f.read()
    message = f"ERROR: Task ('kinetics', {chosen[0]}) permanently failed after retry:\nSimulated worker failure"
    assert log.count(message) == 1


def test_cantera_rcm_adapter():
    """Test that CanteraRCM uses a constant-pressure reactor and produces valid IDTs."""
    from t3.simulate.cantera_rcm import CanteraRCM
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4  # Reduced CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01},
                          ]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    rcm_adapter = CanteraRCM(t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=t3.logger,
                             atol=t3.rmg['model']['atol'], rtol=t3.rmg['model']['rtol'])
    # Verify the reactor type override
    model = ct.Solution(infile=t3.paths['cantera annotated'])
    reactor = rcm_adapter._create_reactor(model, energy='on')
    assert isinstance(reactor, ct.IdealGasConstPressureReactor)

    # Run simulation and verify IDT is produced
    rcm_adapter.simulate()
    idt_rcm = rcm_adapter.reactor_idt_dict[0][1.0][10.0][1200.0]
    assert idt_rcm is not None and idt_rcm > 0

    # Compare with constant-volume (CanteraIDT) — should differ since reactor types differ
    idt_adapter = _make_idt_adapter(t3)
    idt_adapter.simulate()
    idt_cv = idt_adapter.reactor_idt_dict[0][1.0][10.0][1200.0]
    assert idt_cv is not None and idt_cv > 0
    assert idt_rcm != idt_cv  # constant-P vs constant-V give different IDTs


def test_prescan_radical():
    """Test that _prescan_radical identifies a radical from a quick simulation."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4  # Reduced CH4 model
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01}]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = 'max_radical_dt'
    ct_adapter = _make_idt_adapter(t3)
    infile = ct_adapter.paths['cantera annotated']
    x = {'methane(1)': 0.095, 'O2(2)': 0.19, 'N2': 0.715}
    radical = ct_adapter._prescan_radical(infile=infile, T=1200.0, P=10.0, X=x)
    assert radical is not None
    assert isinstance(radical, str)
    # The prescan should find a small radical (OH, H, O, etc.) in a methane mechanism
    assert len(radical) > 0


def test_prescan_radical_fallback():
    """Test that _prescan_radical falls back to self.radical_label on a trivially short sim."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01}]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = 'max_radical_dt'
    ct_adapter = _make_idt_adapter(t3)
    infile = ct_adapter.paths['cantera annotated']
    x = {'methane(1)': 0.095, 'O2(2)': 0.19, 'N2': 0.715}
    # Use an extremely short max_idt so the sim barely runs — should still return a label
    radical = ct_adapter._prescan_radical(infile=infile, T=300.0, P=1.0, X=x, max_idt=1e-15)
    # Falls back to self.radical_label since no radical has meaningful concentration
    assert radical is not None


def test_forward_sa_max_radical_dt_uses_prescan():
    """Test that forward SA with max_radical_dt uses a prescanned radical, not temperature."""
    from unittest.mock import patch
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P',
                           'T': 1200, 'P': 10,
                           'termination_rate_ratio': 0.01}]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = 'max_radical_dt'
    t3.t3['sensitivity']['idt_sa_method'] = 'forward'
    t3.t3['sensitivity']['save_sa_yaml'] = False
    ct_adapter = _make_idt_adapter(t3)
    ct_adapter.simulate()

    # Patch _prescan_radical to track that it gets called and returns a species name
    original_prescan = ct_adapter._prescan_radical
    prescan_calls = []

    def tracking_prescan(*args, **kwargs):
        result = original_prescan(*args, **kwargs)
        prescan_calls.append(result)
        return result

    with patch.object(ct_adapter, '_prescan_radical', side_effect=tracking_prescan):
        ct_adapter.get_sa_coefficients()

    assert len(prescan_calls) > 0, '_prescan_radical was not called for max_radical_dt'
    assert prescan_calls[0] is not None, '_prescan_radical returned None'
    assert prescan_calls[0] != 'temperature', \
        'Forward SA should use a radical species, not temperature, for max_radical_dt'


def _ch4_phi1_adapter(criterion: str, temperatures: list[float], **sensitivity):
    """
    Build a forward-SA adapter on the reduced CH4 model (iteration 4), 10 bar, phi = 1, one reactor per T.
    Extra keyword arguments are set in the ``sensitivity`` block before the adapter reads it.
    """
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 4
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P', 'T': T, 'P': 10, 'termination_rate_ratio': 0.01}
                          for T in temperatures]
    t3.rmg['species'] = [{'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': [1.0]},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = criterion
    t3.t3['sensitivity']['idt_sa_method'] = 'forward'
    t3.t3['sensitivity']['save_sa_yaml'] = False
    t3.t3['sensitivity'].update(sensitivity)
    return _make_idt_adapter(t3)


def _run_forward_sa_with_spy(ct_adapter):
    """Run the real forward SA, recording what each real ``_simulate_idt_forward_sa`` call returned."""
    original = ct_adapter._simulate_idt_forward_sa
    returned = dict()

    def spy(**kwargs):
        result = original(**kwargs)
        returned[(kwargs['r'], kwargs['t'])] = result
        return result

    with patch.object(ct_adapter, '_simulate_idt_forward_sa', side_effect=spy):
        top_sa = ct_adapter.get_sa_coefficients()
    return returned, top_sa


def _sa_entries_at(sa_dict: dict, r: int, T: float) -> list:
    """Return every (token, phi, P) under which ``sa_dict`` holds an entry for reactor ``r`` at ``T``."""
    return [(token, phi, P) for token in ('kinetics', 'thermo')
            for phi, p_data in sa_dict[token]['IDT'].get(r, {}).items()
            for P, t_data in p_data.items() if T in t_data]


def test_forward_sa_skips_point_the_shared_detection_voids(caplog):
    """
    At 800 K, 10 bar, phi = 1 on the reduced CH4 model, the point does not ignite within the horizon.
    Before R1, ``max_radical_dt`` selected O2(2), which never grows: the production path voided the point by the
    growth clause, while the forward SA path reported the first sample time (1.1095359569543538e-11 s) with 29
    kinetic and 8 thermo coefficients. Under R1 the pick is CH3OO(26), whose d[X]/dt peaks in the last 9
    samples, so the late-index clause voids it. Either way the forward path shares the production detection, so
    the point must be skipped: no crash (the call returns), no silent zero (no entry at all under 800 K, neither
    real nor zero coefficients), and one log line.
    """
    ct_adapter = _ch4_phi1_adapter('max_radical_dt', [800.0])
    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        returned, top_sa = _run_forward_sa_with_spy(ct_adapter)

    # The production path voids this point; the forward path must reach the same verdict.
    assert ct_adapter.reactor_idt_dict[0][1.0][10.0][800.0] is None
    assert returned[(0, 800.0)][:3] == (None, dict(), dict())
    assert returned[(0, 800.0)][3].refusal is Refusal.LATE_INDEX
    # Intended skip, not a silent zero: no entry under 800 K in the full or the top-X dict.
    assert _sa_entries_at(ct_adapter.idt_sa_dict, 0, 800.0) == []
    assert _sa_entries_at(top_sa, 0, 800.0) == []
    skipped = [rec for rec in caplog.records if 'point skipped' in rec.getMessage()]
    assert len(skipped) == 1
    assert 'T=800.0 K' in skipped[0].getMessage()


def test_forward_sa_reports_coefficients_where_ignition_is_detected(caplog):
    """
    Control for the skip test: under ``max_dOHdt``, 800 K does not ignite within the horizon and 1600 K does.
    The same consumer must skip 800 K with one log line and write non-zero coefficients under 1600 K, so an
    absent entry means a skip and a present entry carries real sensitivities. Production and forward SA must
    agree on which of the two points ignited.
    """
    ct_adapter = _ch4_phi1_adapter('max_dOHdt', [800.0, 1600.0])
    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        returned, top_sa = _run_forward_sa_with_spy(ct_adapter)

    assert ct_adapter.reactor_idt_dict[0][1.0][10.0][800.0] is None
    assert returned[(0, 800.0)][:3] == (None, dict(), dict())
    assert _sa_entries_at(top_sa, 0, 800.0) == []

    production_idt = ct_adapter.reactor_idt_dict[1][1.0][10.0][1600.0]
    forward_idt, kinetics_sa, thermo_sa, detection = returned[(1, 1600.0)]
    assert detection.refusal is None and detection.index is not None
    assert production_idt is not None and forward_idt is not None
    assert abs(forward_idt - production_idt) <= 1e-3 * production_idt
    assert len(kinetics_sa) > 0 and all(v != 0 for v in kinetics_sa.values())
    assert sorted(_sa_entries_at(top_sa, 1, 1600.0)) == [('kinetics', 1.0, 10.0), ('thermo', 1.0, 10.0)]
    assert any(v != 0 for v in top_sa['kinetics']['IDT'][1][1.0][10.0][1600.0].values())
    skipped = [rec.getMessage() for rec in caplog.records if 'point skipped' in rec.getMessage()]
    assert len(skipped) == 1 and 'T=800.0 K' in skipped[0]


def test_production_and_forward_sa_watch_the_same_species():
    """
    Under ``max_radical_dt`` the production path and the forward SA path select the watched species
    through one method, so both hand the shared detection the same label at the same point.
    """
    ct_adapter = _ch4_phi1_adapter('max_radical_dt', [1600.0])
    phis, combos = ct_adapter.get_concentration_combinations()
    point = dict(r=0, t=1600.0, p=10.0, x=combos[phis.index(1.0)], phi=1.0,
                 infile=ct_adapter.paths['cantera annotated'])
    original_find_idt_index = find_idt_index
    labels = list()

    def spy_find_idt_index(time_history, radical_label=None, **kwargs):
        labels.append(radical_label)
        return original_find_idt_index(time_history, radical_label=radical_label, **kwargs)

    with patch('t3.simulate.cantera_idt.find_idt_index', side_effect=spy_find_idt_index):
        ct_adapter.simulate_idt_for_a_point(save_fig=False, **point)
        ct_adapter._simulate_idt_forward_sa(**point)

    assert len(labels) == 2
    assert labels[0] is not None and labels[0] == labels[1]


def test_forward_and_adjoint_run_the_same_method_and_only_adjoint_warns():
    """``idt_sa_method: adjoint`` is a deprecated alias: it runs the forward method, and logs one warning per call."""
    adapter = _ch4_phi1_adapter('max_dOHdt', [1600.0])
    for method, n_warnings in (('forward', 0), ('adjoint', 1)):
        adapter.idt_sa_method = method
        with patch.object(adapter, '_get_sa_coefficients_forward', return_value={'from': method}) as forward, \
                patch.object(adapter, '_get_sa_coefficients_brute_force') as brute_force, \
                patch.object(adapter.logger, 'warning') as warning:
            assert adapter.get_sa_coefficients() == {'from': method}
        forward.assert_called_once_with()
        brute_force.assert_not_called()
        assert [call.args for call in warning.call_args_list] == [(ADJOINT_DEPRECATION_WARNING,)] * n_warnings


@pytest.mark.parametrize('error', [ct.CanteraError('no such parameter'), IndexError('out of range')])
def test_forward_sa_raises_when_a_coefficient_cannot_be_read(error):
    """A failed read raises and names the observable, the parameter and the step; it is not reported as zero."""
    adapter = _ch4_phi1_adapter('max_dOHdt', [1600.0])
    adapter.simulate()

    class Net(ct.ReactorNet):
        def sensitivity(self, component, p, r=0):
            if p == 3:
                raise error
            return super().sensitivity(component, p, r)

    with patch('t3.simulate.cantera_idt.ct.ReactorNet', Net), \
            pytest.raises(RuntimeError, match=r'sensitivity of OH\(6\) to parameter 3 at step 0, t = .* s: '):
        adapter.get_sa_coefficients()


def test_steepest_rise_rows_keeps_the_row_that_the_detection_selects():
    """Each kept index is the one ``_steepest_rise_index`` returns, with one row per series at most."""
    series = [[1.0, 2.0, 2.0, 5.0, 5.5],
              [0.0, 3.0, 3.0, 4.0, 4.2],
              [0.0, 1.0, 1.0, 2.5, 2.5],
              [0.0, 1.0, 2.0, 5.0, 9.0],
              [0.0, 1.0, math.nan, 5.0, 9.0],
              [5.0, 4.0, 4.0, 2.5, 2.4]]

    def follow(times):
        rows = SteepestRiseRows(n_series=len(series))
        for k, time_ in enumerate(times):
            rows.update(time_, np.array([values[k] for values in series]), np.array([10.0 * k]))
        expected = [_steepest_rise_index(np.array(times), np.array(values)) for values in series]
        assert rows.indices.tolist() == expected
        assert sorted(rows.rows) == sorted(set(expected))
        assert [rows.row(index)[0] for index in expected] == [10.0 * index for index in expected]
        return rows, expected

    # Every step counts. In the order of the series: the steepest rise in the middle; at the first sample; slope 1 at samples 0
    # and 2, of which the first one wins; at the last slope; the first NaN wins; no rise at all, the flat part.
    rows, expected = follow([0.0, 1.0, 2.0, 3.5, 4.0])
    assert expected == [2, 0, 0, 3, 1, 1]

    # A zero step from sample 1 to sample 2: neither counts, so the first or the last slope is the steepest, and no NaN is seen.
    rows, expected = follow([0.0, 1.0, 1.0, 2.5, 3.0])
    assert expected == [0, 0, 0, 3, 3, 3]
    with pytest.raises(RuntimeError, match='No row was kept for sample 2'):
        rows.row(2)


@pytest.mark.parametrize('criterion, n_series', [('max_dTdt', 1), ('max_dOHdt', 1), ('max_radical_dt', None)])
def test_forward_sa_reports_the_row_of_the_ignition_sample(criterion, n_series):
    """
    On a real point, 1600 K, the coefficients reported are those read at the detection's own sample, divided by minus
    the slope of the observable there, the enthalpies per kJ/mol; and each series' kept index is the steepest rise of
    the stored trace. A recorder keeps every row, which the product does not.
    """
    adapter = _ch4_phi1_adapter(criterion, [1600.0])
    adapter.simulate()
    recorded = list()

    class Recorder(SteepestRiseRows):
        def __init__(self, n_series):
            super().__init__(n_series)
            self.every_row, self.n_series, self.most_rows = list(), n_series, 0
            recorded.append(self)

        def update(self, time, values, row):
            self.every_row.append(row.copy())
            super().update(time, values, row)
            self.most_rows = max(self.most_rows, len(self.rows))

    traces = list()
    select = adapter._select_idt_radical
    with patch('t3.simulate.cantera_idt.SteepestRiseRows', Recorder), \
            patch.object(adapter, '_select_idt_radical', side_effect=lambda h: traces.append(h) or select(h)):
        returned, _ = _run_forward_sa_with_spy(adapter)
    (_, kinetics_sa, thermo_sa, detection), = returned.values()
    (rows,), (trace,) = recorded, traces
    n_reactions = adapter.num_ct_reactions
    row = rows.every_row[detection.index] / -detection.observable_slope
    row[n_reactions:] *= 1e6
    assert kinetics_sa == {i: v for i, v in enumerate(row[:n_reactions]) if abs(v) > 1e-20}
    assert thermo_sa == {i: v for i, v in enumerate(row[n_reactions:]) if abs(v) > 1e-20}
    assert len(kinetics_sa) > 0 and len(thermo_sa) > 0

    labels = adapter._watchable_species()
    values = [trace.T] if criterion == 'max_dTdt' else [trace.X[:, trace.species_index(label)] for label in labels]
    assert rows.indices.tolist() == [_steepest_rise_index(trace.t, v) for v in values]
    assert rows.n_series == (n_series or len(labels)) and rows.most_rows <= rows.n_series
    assert len(rows.every_row) == len(trace.t) > 10 * rows.n_series


def test_watchable_species_are_those_the_criterion_can_select():
    """The series kept per criterion: none but T, the init-time radical, or the odd-electron candidates."""
    assert _ch4_phi1_adapter('max_dTdt', [1600.0])._watchable_species() == []
    assert _ch4_phi1_adapter('max_dOHdt', [1600.0])._watchable_species() == ['OH(6)']
    adapter = _ch4_phi1_adapter('max_radical_dt', [1600.0])
    labels = adapter._watchable_species()
    assert 'OH(6)' in labels and 'CH3OO(26)' in labels and len(labels) == len(set(labels))
    assert 'O2(2)' not in labels and 'N2' not in labels
    assert all(get_electron_count(adapter.model.species(label)) % 2 == 1 for label in labels)


def teardown_module():
    """
    A method that is run after all unit tests in this module, once per xdist worker.
    Delete this worker's own root and nothing else: the shared tree and other workers' roots stay untouched.
    """
    global TEST_DIR, TEST_DIR_IDT, _WORKER_ROOT
    # Cached adapters hold paths under the root removed below.
    _production_and_full_horizon_idts.cache_clear()
    _grid_production_traces.cache_clear()
    if _WORKER_ROOT is not None:
        shutil.rmtree(_WORKER_ROOT, ignore_errors=True)
    TEST_DIR, TEST_DIR_IDT, _WORKER_ROOT = SHARED_TEST_DIR, SHARED_TEST_DIR_IDT, None


def test_teardown_removes_only_its_own_workers_paths(tmp_path, monkeypatch):
    """
    A module teardown removes only paths its own worker created. Under xdist each worker runs the teardown, so a
    teardown that removes a shared path deletes figures another worker is still writing. Stand-ins for that other
    worker: a PNG in the shared test-data tree, and a PNG under a sibling worker's root. Both must survive.
    """
    module = sys.modules[__name__]
    own_root = tmp_path / 'own'
    own_png = own_root / 'cantera_idt_test' / 'iteration_4' / 'Figures' / 'IDTs' / 'own.png'
    sibling_png = tmp_path / 'sibling' / 'cantera_idt_test' / 'iteration_4' / 'Figures' / 'IDTs' / 'sibling.png'
    sentinel = f'other_worker_{os.getpid()}_{tmp_path.name}'
    shared_pngs = [os.path.join(SIMULATE_TEST_DATA_BASE_PATH, project, f'iteration_{iteration}', subdir, 'IDTs',
                                f'{sentinel}.png')
                   for project in ('cantera_simulator_test', 'cantera_idt_test')
                   for iteration in (0, 4)
                   for subdir in ('Figures', 'SA')]
    for path in [own_png, sibling_png, *shared_pngs]:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as f:
            f.write('png')
    monkeypatch.setattr(module, '_WORKER_ROOT', str(own_root), raising=False)
    monkeypatch.setattr(module, 'TEST_DIR', TEST_DIR)
    monkeypatch.setattr(module, 'TEST_DIR_IDT', TEST_DIR_IDT)
    try:
        teardown_module()
        assert [path for path in shared_pngs if not os.path.isfile(path)] == []
        assert sibling_png.is_file()
        assert not own_root.exists()
    finally:
        # Remove only the sentinel files: removing a shared directory here would be the very race under test.
        for path in shared_pngs:
            if os.path.isfile(path):
                os.remove(path)


def test_module_project_directories_live_under_the_worker_root():
    """Every project directory this module's tests write into lies under this worker's own root."""
    worker_root = getattr(sys.modules[__name__], '_WORKER_ROOT', None)
    assert worker_root is not None
    for project_directory in (TEST_DIR, TEST_DIR_IDT):
        t3 = run_minimal(project_directory=project_directory, iteration=4, set_paths=True)
        for key in ('figs', 'SA'):
            assert os.path.commonpath([t3.paths[key], worker_root]) == worker_root


class _RecordingExecutor:
    """
    A stand-in for ``ProcessPoolExecutor`` that runs nothing: it records the keyword arguments of every
    ``submit`` and returns a finished future holding an unperturbed result (the sandbox refuses the real pool's
    socket).
    """
    submits: list[dict] = list()

    def __init__(self, max_workers=None):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        return False

    def submit(self, fn, *args, **kwargs):
        _RecordingExecutor.submits.append(kwargs)
        future = cf.Future()
        future.set_result(WorkerResult(idt=dict(), refusals=dict(), perturbed=False))
        return future


def test_sensitivity_max_idt_reaches_every_horizon():
    """
    ``sensitivity.max_idt`` reaches every live horizon. ch4_25's 800 K point ignites at 1.572 s: at the 1 s default
    it is refused, at 2 s the production path and the forward SA path both report it, the prescan integrates to
    2 s, every brute-force task is submitted with 2 s, and an experimental point's horizon floor is 2 s.
    """
    adapter = _ch4_phi1_adapter('max_radical_dt', [800.0], max_idt=2.0)
    assert adapter.max_idt == 2.0
    with patch.object(adapter, '_prescan_radical', wraps=adapter._prescan_radical) as prescan:
        returned, _ = _run_forward_sa_with_spy(adapter)
    production = adapter.reactor_idt_dict[0][1.0][10.0][800.0]
    assert production == pytest.approx(1.572, rel=1e-3)
    forward_idt, kinetics_sa, _, detection = returned[(0, 800.0)]
    assert detection.refusal is None and len(kinetics_sa) > 0
    assert abs(forward_idt - production) <= 1e-3 * production
    assert prescan.call_args.kwargs['max_idt'] == 2.0

    _RecordingExecutor.submits.clear()
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _RecordingExecutor):
        adapter._get_sa_coefficients_brute_force()
    assert len(_RecordingExecutor.submits) == adapter.num_ct_species + adapter.num_ct_reactions
    assert {submit['max_idt'] for submit in _RecordingExecutor.submits} == {2.0}

    point = {'temperature': {'value': 1200.0, 'units': 'K'}, 'pressure': {'value': 10.0, 'units': 'bar'},
             'composition': [{'smiles': 'C', 'mole_fraction': 0.095057},
                             {'smiles': '[O][O]', 'mole_fraction': 0.190114},
                             {'smiles': 'N#N', 'mole_fraction': 0.714829}],
             'apparatus': 'shock tube', 'ignition_definition': {'target': 'temperature', 'type': 'd/dt max'},
             'idt': {'value': 2.5, 'units': 'ms'}, 'source': {'doi': '10.0000/example', 'record': 'one point'}}
    with patch.object(adapter, 'simulate_idt_for_a_point', wraps=adapter.simulate_idt_for_a_point) as simulate:
        adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert simulate.call_args.kwargs['max_idt'] == 2.0


def test_sensitivity_max_idt_defaults_to_one_second():
    """Without the key, every horizon is the 1 s default, and 800 K stays refused as horizon-ended."""
    adapter = _ch4_phi1_adapter('max_dOHdt', [800.0])
    assert adapter.max_idt == 1.0
    _, detections = adapter.detect_idt_for_all_reactors(save_fig=False)
    assert detections[(0, 1.0, 10.0, 800.0)].horizon_ended is True


def _refusal_limit_adapter(temperatures: list[float], limit: float) -> tuple[CanteraIDT, str]:
    """
    Return a ``max_dOHdt`` adapter on the reduced CH4 model with the given limit on the refused share, and the path of
    its list of refused points. A list that an earlier test left there is removed.
    """
    adapter = _ch4_phi1_adapter('max_dOHdt', temperatures, max_idt_refusal_fraction=limit)
    path = os.path.join(adapter.paths['figs'], 'idt_refused_points.yaml')
    if os.path.isfile(path):
        os.remove(path)
    return adapter, path


# Two refused points of five: 780 K and 800 K ignite after the 1 s horizon. One reactor per temperature.
REFUSAL_LIMIT_GRID = [780.0, 800.0, 1200.0, 1400.0, 1600.0]
REFUSAL_LIMIT_LIST = [{'reactor': 0, 'T': 780.0, 'P': 10.0, 'phi': 1.0, 'refusal_name': 'BELOW_RADICAL_FLOOR',
                       'refusal': 'peak under MIN_RADICAL_PEAK_MOLE_FRACTION', 'horizon_ended': True},
                      {'reactor': 1, 'T': 800.0, 'P': 10.0, 'phi': 1.0, 'refusal_name': 'LATE_INDEX',
                       'refusal': 'steepest rise in the last 9 samples', 'horizon_ended': True}]


def test_refusal_limit_above_the_share_passes_and_lists_the_refused_points():
    """Two of five points refused under a limit of 0.5: the run passes, and the file lists exactly these two."""
    adapter, path = _refusal_limit_adapter(REFUSAL_LIMIT_GRID, limit=0.5)
    adapter.simulate()
    idts = [adapter.reactor_idt_dict[r][1.0][10.0][T] for r, T in enumerate(REFUSAL_LIMIT_GRID)]
    assert [idt is None for idt in idts] == [True, True, False, False, False]
    assert read_yaml_file(path) == {'points': 5, 'refused': 2, 'max_idt_refusal_fraction': 0.5,
                                    'refused_points': REFUSAL_LIMIT_LIST}


def test_refusal_limit_below_the_share_fails_after_the_list_is_written():
    """
    Two of five points refused over a limit of 0.3: the run fails with one line that holds both counts, the limit,
    the key that sets it and the path of the list, which is there. Without output files the run fails as well.
    """
    adapter, path = _refusal_limit_adapter(REFUSAL_LIMIT_GRID, limit=0.3)
    with pytest.raises(RuntimeError) as error:
        adapter.simulate()
    message = str(error.value)
    assert '2 of 5' in message and '0.3' in message and '\n' not in message
    assert 'sensitivity.max_idt_refusal_fraction' in message and path in message
    report = read_yaml_file(path)
    assert (report['points'], report['refused'], report['max_idt_refusal_fraction']) == (5, 2, 0.3)
    assert report['refused_points'] == REFUSAL_LIMIT_LIST

    os.remove(path)
    with pytest.raises(RuntimeError) as error:
        adapter.simulate_idt_for_all_reactors(save_yaml=False, save_fig=False)
    assert '2 of 5' in str(error.value) and path not in str(error.value)
    assert not os.path.exists(path)


def test_a_run_stopped_by_the_refusal_limit_says_so_in_the_log():
    """The error that stops the run is in ``t3.log`` too, once: both counts and the path of the list."""
    adapter, path = _refusal_limit_adapter(REFUSAL_LIMIT_GRID, limit=0.3)
    adapter.logger.verbose = 20
    with pytest.raises(RuntimeError) as error:
        adapter.simulate()
    with open(adapter.logger.log_file) as f:
        errors = [line for line in f.read().splitlines() if line.startswith('ERROR:')]
    assert errors == [f'ERROR: {error.value}']
    assert '2 of 5' in errors[0] and path in errors[0]


def test_refusal_limit_equal_to_the_share_passes():
    """The limit is the largest share that is accepted: one refused point of two at a limit of 0.5 does not fail."""
    adapter, path = _refusal_limit_adapter([800.0, 1600.0], limit=0.5)
    adapter.simulate()
    report = read_yaml_file(path)
    assert report['refused'] / report['points'] == report['max_idt_refusal_fraction'] == 0.5


def test_refusal_limit_with_no_refused_point():
    """With no refused point the file is there with an empty list; a run with no point at all does not fail either."""
    adapter, path = _refusal_limit_adapter([1600.0], limit=0)
    adapter.simulate()
    assert read_yaml_file(path) == {'points': 1, 'refused': 0, 'max_idt_refusal_fraction': 0, 'refused_points': []}
    with patch.object(adapter, 'detect_idt_for_all_reactors', return_value=(dict(), dict())):
        assert adapter.simulate_idt_for_all_reactors() == dict()
    assert read_yaml_file(path)['points'] == 0


def test_refusal_limit_does_not_count_perturbed_runs():
    """At a limit of 0, ``worker`` still returns the refusal of its perturbed run as data and raises nothing."""
    adapter, path = _refusal_limit_adapter([800.0, 1600.0], limit=0)
    os.makedirs(adapter.paths['SA'], exist_ok=True)
    result = worker(('kinetics', 0), adapter.paths['cantera annotated'], adapter.paths['SA'], adapter.t3,
                    adapter.paths, adapter.rmg, adapter.logger, atol=adapter.atol, rtol=adapter.rtol)
    assert result.perturbed is True
    assert result.refusals == {(0, 1.0, 10.0, 800.0): (Refusal.LATE_INDEX, True)}
    assert result.idt[1][1.0][10.0][1600.0] is not None
    assert not os.path.exists(path)


@pytest.mark.parametrize('sa_method', ['adjoint', 'brute_force'])
def test_a_run_goes_on_when_every_point_is_refused(sa_method, tmp_path):
    """
    T3's main loop on the reduced CH4 model at 780 and 800 K, where no point ignites within the 1 s horizon. RMG, the
    flux diagrams and, for brute force, the pool and ``worker`` are stand-ins; the simulation, the sensitivity method,
    the comparison with an experiment and the choice of parameters are real. None of them may raise. ``t3.log`` says
    twice that no IDT point was computed: at the simulation, and between the reaction summary and the footer.
    """
    exp_path = tmp_path / 'experiment.yaml'
    exp_path.write_text(yaml.safe_dump({'citation': 'One point',
                                        'data': [{'T': 800, 'P': 10, 'phi': 1.0, 'idt': 1.5}]}))
    adapter = _ch4_phi1_adapter('max_dOHdt', [780.0, 800.0], idt_sa_method=sa_method, save_sa_yaml=True, adapter=None,
                                global_observables=['IDT'], experimental_idt_path=str(exp_path))
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.t3, t3.rmg = adapter.t3, adapter.rmg
    # The main loop reads keys that the input schema fills in.
    t3.rmg['species'] = [RMGSpecies(**species).model_dump() for species in t3.rmg['species']]
    t3.t3['options']['max_T3_iterations'] = 4
    t3.logger.verbose = 20
    chosen = list()

    def choose_parameters():
        chosen.append(t3.determine_params_based_on_sa_idt())
        assert chosen[-1] == (list(), list())
        return False

    def refused_worker(task, *args, **kwargs):
        return WorkerResult(idt={0: {1.0: {10.0: {780.0: None}}}, 1: {1.0: {10.0: {800.0: None}}}},
                            refusals={(0, 1.0, 10.0, 780.0): (Refusal.BELOW_RADICAL_FLOOR, True),
                                      (1, 1.0, 10.0, 800.0): (Refusal.LATE_INDEX, True)}, perturbed=True)

    t3.restart = lambda: (4, False, False)  # (iteration_start, run_rmg_at_start, restart_rmg)
    t3._generate_flux_diagrams = lambda: None
    t3.determine_species_and_reactions_to_calculate = choose_parameters
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _InlineExecutor), \
            patch('t3.simulate.cantera_idt.worker', refused_worker):
        t3.execute()
    assert len(chosen) == 1
    comparison = read_yaml_file(os.path.join(t3.paths['SA'], 'idt_comparison.yaml'))
    assert (comparison['n_points'], comparison['n_matched']) == (1, 0)
    refused_points_path = os.path.join(t3.paths['figs'], 'idt_refused_points.yaml')
    refused_points = read_yaml_file(refused_points_path)
    assert (refused_points['points'], refused_points['refused']) == (2, 2)
    with open(t3.logger.log_file) as f:
        log = f.read()
    text = 'No IDT point was computed'
    assert log.count(text) == 2
    assert log.index('Running a simulation using CanteraIDT') < log.index(text) < log.index(' IDT SA')
    assert log.index('Reactions Summary:') < log.rindex(text) < log.index('Total T3 execution time')
    lines = [line for line in log.splitlines() if text in line]
    assert all('any of the 2 IDT working points' in line and refused_points_path in line for line in lines)


def test_refused_points_are_summarized_once_in_the_log(caplog):
    """
    Two of five points refused at the default limit: one warning in ``t3.log`` with the counts and the list's path.
    An adapter without a T3 logger gives the same warning through Python's logging.
    """
    def simulate_and_read_warnings(temperatures: list[float]) -> tuple[CanteraIDT, list[str]]:
        adapter = _ch4_phi1_adapter('max_dOHdt', temperatures)
        adapter.logger.verbose = 20
        adapter.simulate()
        with open(adapter.logger.log_file) as f:
            return adapter, [line for line in f.read().splitlines() if line.startswith('WARNING:') and 'IDT' in line]

    adapter, warnings = simulate_and_read_warnings(REFUSAL_LIMIT_GRID)
    assert len(warnings) == 1
    assert '2 of 5' in warnings[0]
    assert os.path.join(adapter.paths['figs'], 'idt_refused_points.yaml') in warnings[0]
    adapter.logger = None
    with caplog.at_level(logging.WARNING, logger='t3.simulate.cantera_idt'):
        adapter.simulate()
    assert len([message for message in _sa_warnings(caplog) if '2 of 5' in message]) == 1
    _, warnings = simulate_and_read_warnings([1600.0])
    assert warnings == list()


def test_a_cold_grid_does_not_stop_the_run_by_default():
    """
    Stoichiometric n-heptane at 0.5 bar does not ignite within 1 s at the three lowest of these temperatures. That is a
    right answer, so without the key the run goes on, also when the ``sensitivity`` block did not pass the schema.
    """
    adapter = _idt_grid_adapter(3, ('n-heptane', 'CCCCCCC'), [727.4611, 1390.0990])
    adapter.rmg['reactors'][0].update({'T': [727.4611, 798.8620, 854.7945, 1187.3150, 1390.0990], 'P': 0.5})
    adapter.simulate()
    assert [detection.refusal is not None for detection in adapter.detections.values()] == [True] * 3 + [False] * 2

    adapter.t3['sensitivity'].pop('max_idt_refusal_fraction')
    without_key = CanteraIDT(t3=adapter.t3, rmg=adapter.rmg, paths=adapter.paths, logger=adapter.logger)
    assert without_key.max_idt_refusal_fraction == 1


def _heptane_half_bar_trace(t: float) -> tuple[float | None, ct.SolutionArray]:
    """Return the production IDT and the trace of stoichiometric n-heptane/air at 0.5 bar and ``t`` K."""
    adapter = _idt_grid_adapter(3, ('n-heptane', 'CCCCCCC'), [t, t])
    phis, (x,) = adapter.get_concentration_combinations()
    point = dict(r=0, t=t, p=0.5, x=x, phi=phis[0], infile=adapter.paths['cantera annotated'], save_fig=False)
    idt = adapter.simulate_idt_for_a_point(**point)
    return idt, adapter.simulate_idt_for_a_point(return_time_history=True, **point)


def test_two_stage_trace_reports_the_main_ignition():
    """
    n-Heptane at 1474 K and 0.5 bar heats in two steps: dT/dt falls to a third of its first peak near 0.16 ms, 90 K up,
    before the main rise, which passes +400 K at 0.315 ms. The IDT, 0.321 ms, must be that of the main rise.
    """
    idt, trace = _heptane_half_bar_trace(1474.0157)
    rise = trace.T - trace.T[0]
    window = slice(int(np.argmax(rise >= 2)), int(np.argmax(rise >= 400)))
    rate = (np.diff(trace.T) / np.diff(trace.t))[window]
    share_of_peak = rate / np.maximum.accumulate(rate)
    assert share_of_peak[rise[window] >= 20].min() < 0.5
    assert 2.9e-4 < idt < 3.5e-4


def test_early_radical_burst_is_not_the_ignition():
    """
    n-Heptane at 1315 K and 0.5 bar: OH peaks at 0.035 ms while the mixture cools, falls to a tenth of that, and
    peaks again in the ignition, which passes +400 K at 3.74 ms. The IDT, 3.75 ms, must not be that of the burst.
    """
    idt, trace = _heptane_half_bar_trace(1315.2225)
    oh = np.asarray(trace.X[:, trace.species_index('OH(6)')])
    burst = int(np.argmax(np.where(trace.t < 1e-4, oh, 0)))
    ignition = int(np.argmax(trace.T >= trace.T[0] + 400))
    assert trace.T[burst] < trace.T[0]
    assert oh[burst:ignition].min() < 0.2 * oh[burst]
    assert 3.4e-3 < idt < 4.1e-3


def _idt_adapter_classes(base: type = CanteraIDT) -> list[type]:
    """Return ``base`` and every subclass of it, at any depth, that importing ``t3.simulate`` defines."""
    importlib.import_module('t3.simulate')
    return [base] + [cls for subclass in base.__subclasses__() for cls in _idt_adapter_classes(subclass)]


def _brute_force_submits(adapter: CanteraIDT, fail_once: tuple | None = None) -> list[tuple]:
    """
    Run the brute-force SA with a pool that runs nothing, and return every ``(fn, args, kwargs)`` it submits.

    Args:
        adapter (CanteraIDT): The adapter, after its base run.
        fail_once (tuple, optional): A task whose first submit fails, so that it is submitted again as a retry.
    """
    submits = list()

    class _TaskRecordingExecutor(_RecordingExecutor):
        def submit(self, fn, *args, **kwargs):
            first = args[0] not in [args_[0] for _, args_, _ in submits]
            submits.append((fn, args, kwargs))
            future = cf.Future()
            if first and args[0] == fail_once:
                future.set_exception(RuntimeError('Simulated worker failure'))
            else:
                future.set_result(WorkerResult(idt=dict(), refusals=dict(), perturbed=False))
            return future

    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _TaskRecordingExecutor):
        adapter.get_sa_coefficients()
    return submits


@pytest.mark.parametrize('adapter_class', _idt_adapter_classes())
def test_zero_perturbation_worker_idt_equals_base_idt(adapter_class):
    """
    With a perturbation of zero, ``worker`` returns the base IDT at every working point, for every adapter class
    that inherits the brute-force SA. It is called with the arguments the SA submits, without the process pool.
    """
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1000, 1200, 1600], adapter_class=adapter_class)
    adapter.delta_h = adapter.delta_k = 0
    adapter.simulate()
    base = adapter.reactor_idt_dict[0][1.0][10.0]
    assert len(base) == 3 and [idt for idt in base.values() if idt is None or not math.isfinite(idt)] == []
    submits = {args[0]: (fn, args, kwargs) for fn, args, kwargs in _brute_force_submits(adapter)}
    differences = dict()
    for task in [('kinetics', 0), ('thermo', 0)]:
        fn, args, kwargs = submits[task]
        assert fn is worker and kwargs['delta_h'] == kwargs['delta_k'] == 0
        result = fn(*args, **kwargs)
        assert result.perturbed is True and result.refusals == dict()
        for t, idt in result.idt[0][1.0][10.0].items():
            differences[(*task, t)] = idt / base[t] - 1
    assert len(differences) == 6
    assert {key: diff for key, diff in differences.items() if not math.isfinite(diff) or abs(diff) >= 1e-6} == dict()


@pytest.mark.parametrize('adapter_class', _idt_adapter_classes())
def test_brute_force_submits_carry_the_adapter_class_through_pickle(adapter_class):
    """Every submit, the retry with a halved delta included, still names the caller's class after a pickle round trip."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1600, 1600], adapter_class=adapter_class)
    adapter.simulate()
    task = ('kinetics', 0)
    submits = [pickle.loads(pickle.dumps(submit)) for submit in _brute_force_submits(adapter, fail_once=task)]
    assert len(submits) == adapter.num_ct_species + adapter.num_ct_reactions + 1
    assert [kwargs['delta_k'] for _, args, kwargs in submits if args[0] == task] == [DELTA_K, DELTA_K / 2]
    assert [args[0] for _, args, kwargs in submits if kwargs.get('adapter_class') is not adapter_class] == []


def test_worker_defaults_to_cantera_idt():
    """Called without ``adapter_class``, ``worker`` integrates in ``CanteraIDT``'s constant-volume reactor."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1600, 1600])
    adapter.simulate()
    os.makedirs(adapter.paths['SA'], exist_ok=True)
    result = worker(('kinetics', 0), adapter.paths['cantera annotated'], adapter.paths['SA'], adapter.t3,
                    adapter.paths, adapter.rmg, adapter.logger, delta_k=0, atol=adapter.atol, rtol=adapter.rtol)
    assert result.idt[0][1.0][10.0][1600.0] == pytest.approx(adapter.reactor_idt_dict[0][1.0][10.0][1600.0], rel=1e-6)


@pytest.mark.parametrize('adapter_class', _idt_adapter_classes())
def test_simulate_logs_the_class_that_runs(adapter_class, capsys):
    """The line ``simulate()`` logs at its start names the class of the adapter, not the class that defines it."""
    adapter = _idt_grid_adapter(4, ('methane', 'C'), [1600, 1600], adapter_class=adapter_class)
    capsys.readouterr()
    adapter.simulate()
    lines = [line for line in capsys.readouterr().out.splitlines() if line.startswith('Running a simulation')]
    assert lines == [f'Running a simulation using {adapter_class.__name__}...']


def _sa_warnings(caplog) -> list[str]:
    """Return the messages of the WARNING records ``t3.simulate.cantera_idt`` emitted."""
    return [record.getMessage() for record in _radical_floor_warnings(caplog)]


def test_compute_idt_sa_reports_dropped_and_unperturbed_coefficients(caplog):
    """
    Two igniting points and two kinetics tasks: task 0's perturbed trace at 1100 K was refused (late index, horizon
    ended), and task 1 could not be perturbed. ``dropped`` must hold all three misses with their reasons, and the
    tally must count 1 reported, 1 dropped and 2 unperturbed, which sum to 2 tasks x 2 points. With 3 of 4
    coefficients missing, the reliability warning fires.
    """
    reactor_idt_dict = {0: {1.0: {10.0: {1000.0: 1.0, 1100.0: 0.5, 1200.0: None}}}}
    perturbed = {'thermo': {'IDT': dict()},
                 'kinetics': {'IDT': {0: {0: {1.0: {10.0: {1000.0: 1.1, 1100.0: None, 1200.0: None}}}}, 1: dict()}}}
    late = (Refusal.LATE_INDEX, True)
    refusals = {'thermo': dict(), 'kinetics': {0: {(0, 1.0, 10.0, 1100.0): late, (0, 1.0, 10.0, 1200.0): late},
                                               1: dict()}}
    nominal = {(0, 1.0, 10.0, 1200.0): Detection(index=None, refusal=Refusal.LATE_INDEX, horizon_ended=True,
                                                 watched='OH(6)', peak=1e-10)}
    dropped = dict()
    sa = compute_idt_sa(reactor_idt_dict, perturbed, delta_k=0.05, refusals=refusals, dropped=dropped)
    assert len(dropped) == 2
    assert dropped == {(0, 1.0, 10.0, 1000.0): [('kinetics', 1, 'unperturbed')],
                       (0, 1.0, 10.0, 1100.0): [('kinetics', 0, late), ('kinetics', 1, 'unperturbed')]}
    assert sa['kinetics']['IDT'][0][1.0][10.0][1000.0] == pytest.approx({0: 2.0})

    tasks = {'total': 2, 'returned': 2, 'failed': 0, 'retried': 0, 'unperturbed': 1}
    report = summarize_brute_force_sa(sa, dropped, reactor_idt_dict, nominal, tasks, max_idt=1.0)
    assert report['coefficients'] == {'reported': 1, 'dropped': 1, 'unperturbed': 2}
    assert sum(report['coefficients'].values()) == tasks['returned'] * 2
    assert report['points_without_nominal_idt'] == [{'reactor': 0, 'phi': 1.0, 'P': 10.0, 'T': 1200.0,
                                                     'refusal': Refusal.LATE_INDEX.value, 'horizon_ended': True}]
    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        log_brute_force_sa_report(report)
    messages = [record.getMessage() for record in caplog.records]
    assert 'SA completed: 2/2 tasks returned (0 failed, 0 retried, 1 unperturbed).' in messages
    assert any(m.startswith('SA coefficients: 1 reported, 1 dropped, 2 unperturbed; 1 of 3 points') for m in messages)
    warnings = _sa_warnings(caplog)
    assert len(warnings) == 2
    assert 'T=1100.0 K' in warnings[0] and '1 of 2 coefficients dropped' in warnings[0]
    assert 'raise sensitivity.max_idt' in warnings[0]
    assert 'SA results may be unreliable' in warnings[1] and '3/4' in warnings[1]


def test_brute_force_sa_writes_its_report(caplog):
    """
    The brute-force path end to end, with the pool replaced by an in-process executor and the worker by a stub
    (the real pool needs a socket the sandbox refuses): 800 K has no nominal IDT (horizon ended), and at 1600 K
    kinetics task 0 is refused and thermo task 0 is unperturbed. The report file holds the tally, and the tally
    is consistent: reported + dropped + unperturbed = tasks returned x igniting points. Under 10 % missing, no
    reliability warning.
    """
    adapter = _ch4_phi1_adapter('max_dOHdt', [800.0, 1600.0], idt_sa_method='brute_force', save_sa_yaml=True)
    adapter.simulate()
    nominal = adapter.reactor_idt_dict
    # A later production grid run at another horizon (800 K ignites at 2 s) must not replace the nominal reasons.
    adapter.simulate_idt_for_all_reactors(save_yaml=False, save_fig=False, max_idt=2.0)

    def stub_worker(task, *args, **kwargs):
        if task == ('thermo', 0):
            return WorkerResult(idt=dict(), refusals=dict(), perturbed=False)
        idt = {r: {phi: {p: {t: None if (task == ('kinetics', 0) and t == 1600.0) or idt is None else idt * 1.01
                             for t, idt in p_data.items()} for p, p_data in phi_data.items()}
                   for phi, phi_data in r_data.items()} for r, r_data in nominal.items()}
        refusals = {(0, 1.0, 10.0, 800.0): (Refusal.LATE_INDEX, True)}
        if task == ('kinetics', 0):
            refusals[(1, 1.0, 10.0, 1600.0)] = (Refusal.HORIZON_ENDED, True)
        return WorkerResult(idt=idt, refusals=refusals, perturbed=True)

    class _InProcessExecutor(_RecordingExecutor):
        def submit(self, fn, *args, **kwargs):
            future = cf.Future()
            future.set_result(fn(*args, **kwargs))
            return future

    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _InProcessExecutor), \
            patch('t3.simulate.cantera_idt.worker', stub_worker), \
            caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        adapter._get_sa_coefficients_brute_force()
    report = read_yaml_file(adapter.paths['SA IDT report'])
    n_tasks = adapter.num_ct_species + adapter.num_ct_reactions
    assert report['tasks'] == {'total': n_tasks, 'returned': n_tasks, 'failed': 0, 'retried': 0, 'unperturbed': 1}
    assert report['coefficients'] == {'reported': n_tasks - 2, 'dropped': 1, 'unperturbed': 1}
    assert sum(report['coefficients'].values()) == report['tasks']['returned'] * 1
    assert report['points_without_nominal_idt'] == [{'reactor': 0, 'phi': 1.0, 'P': 10.0, 'T': 800.0,
                                                     'refusal': Refusal.LATE_INDEX.value, 'horizon_ended': True}]
    assert report['dropped_by_point'] == [{'reactor': 1, 'phi': 1.0, 'P': 10.0, 'T': 1600.0, 'dropped': 1,
                                           'unperturbed': 1, 'of': n_tasks,
                                           'reasons': {Refusal.HORIZON_ENDED.value: 1}, 'horizon_ended': 1}]
    warnings = [m for m in _sa_warnings(caplog) if 'Brute-force SA' in m or 'unreliable' in m]
    assert len(warnings) == 1 and 'T=1600.0 K' in warnings[0]


def _nh3_forward_adapter(T, P, phis) -> CanteraIDT:
    """Build a forward-SA, ``max_radical_dt`` adapter on the NH3 test model (iteration 0) for one reactor."""
    t3 = run_minimal(project_directory=TEST_DIR_IDT)
    t3.iteration = 0
    t3.set_paths()
    t3.rmg['reactors'] = [{'type': 'gas batch constant T P', 'T': T, 'P': P, 'termination_rate_ratio': 0.01}]
    t3.rmg['species'] = [{'label': 'NH3', 'smiles': 'N', 'concentration': 0, 'role': 'fuel',
                          'equivalence_ratios': phis},
                         {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
                         {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'}]
    t3.t3['sensitivity']['idt_criterion'] = 'max_radical_dt'
    t3.t3['sensitivity']['idt_sa_method'] = 'forward'
    t3.t3['sensitivity']['save_sa_yaml'] = True
    return _make_idt_adapter(t3)


def _detection_only_forward_point(adapter: CanteraIDT):
    """
    Return a stand-in for ``adapter._simulate_idt_forward_sa`` that integrates the point and runs the real
    detection on its trace, but registers no sensitivity parameter, so it returns no coefficient. On the NH3 model
    (1,074 parameters) the real call takes about 4 minutes per point; the reporting under test needs only the
    detection. ``test_forward_sa_reports_a_non_igniting_median`` drives the real call end to end.
    """
    def detection_only(r, t, p, x, phi, infile, energy='on', max_idt=None, sa_observable=None):
        time_history = adapter._integrate_point(t=t, p=p, x=x, infile=infile, energy=energy, max_idt=max_idt)
        detection = find_idt_index(time_history, radical_label=adapter._select_idt_radical(time_history),
                                   criterion=adapter.idt_criterion)
        idt = None if detection.index is None else float(time_history.t[detection.index])
        return idt, dict(), dict(), detection
    return detection_only


def test_forward_sa_reports_a_point_read_at_another_species_ignition(caplog):
    """
    NH3, 1500 K, 1 bar, phi in {0.5, 1.0}, ``max_radical_dt``: the median point (phi = 1.0) prescans OH(27), which
    the forward SA path holds as the reactor's observable. At phi = 0.5 the point's own pick is NO(14), which
    outpeaks OH in the lean mixture, so that row says how OH(27) moves in time at NO(14)'s ignition time. Both points
    ignite (counted first); the row is kept, one info line names the point, one warning per reactor carries the
    count, and the run report records the observable and each point's ``idt_species``. The sensitivity extraction
    is skipped (see ``_detection_only_forward_point``); the prescan, detection and reporting are real.
    """
    adapter = _nh3_forward_adapter(1500, 1, [0.5, 1.0])
    with patch.object(adapter, '_simulate_idt_forward_sa', side_effect=_detection_only_forward_point(adapter)), \
            caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        adapter.get_sa_coefficients()
    report = read_yaml_file(adapter.paths['SA IDT report'])
    (reactor,) = report['reactors']
    assert reactor['igniting'] == 2
    assert reactor['observable'] == 'OH(27)'
    species = {point['phi']: point['idt_species'] for point in reactor['points']}
    assert species == {0.5: 'NO(14)', 1.0: 'OH(27)'}
    assert reactor['mismatched'] == 1
    assert sorted(phi for _, phi, _ in _sa_entries_at(adapter.idt_sa_dict, 0, 1500.0)) == [0.5, 0.5, 1.0, 1.0]
    lines = [record.getMessage() for record in caplog.records if 'ignition located by' in record.getMessage()]
    assert len(lines) == 1 and 'phi=0.5' in lines[0] and 'NO(14)' in lines[0] and 'OH(27)' in lines[0]
    warnings = [m for m in _sa_warnings(caplog) if m.startswith('Forward SA, reactor 0:')]
    assert len(warnings) == 1 and 'at 1 of 2 igniting points' in warnings[0]


def test_forward_sa_reports_a_non_igniting_median(caplog):
    """
    Reduced CH4 on [790, 809.5, 830] K, ``max_radical_dt``: the median 809.5 K does not ignite, so the prescan
    holds CH3OO(26); the only igniting point, 830 K, locates its ignition by OH(6). The real forward call runs
    end to end: the row is kept with real coefficients, and the info line, the warning and the report say so.
    """
    adapter = _ch4_phi1_adapter('max_radical_dt', [800.0], save_sa_yaml=True)
    adapter.rmg['reactors'][0]['T'] = [790.0, 809.5, 830.0]
    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        adapter.get_sa_coefficients()
    (reactor,) = read_yaml_file(adapter.paths['SA IDT report'])['reactors']
    assert reactor['igniting'] == 1
    assert reactor['observable'] == 'CH3OO(26)'
    assert [(point['T'], point['idt_species']) for point in reactor['points'] if point['refusal'] is None] == \
        [(830.0, 'OH(6)')]
    assert reactor['mismatched'] == 1
    assert any(v != 0 for v in adapter.idt_sa_dict['kinetics']['IDT'][0][1.0][10.0][830.0].values())
    lines = [record.getMessage() for record in caplog.records if 'ignition located by' in record.getMessage()]
    assert len(lines) == 1 and 'T=830.0 K' in lines[0]
    warnings = [m for m in _sa_warnings(caplog) if m.startswith('Forward SA, reactor 0:')]
    assert len(warnings) == 1 and 'at 1 of 1 igniting points' in warnings[0]


class _InlineExecutor(_RecordingExecutor):
    """Runs every submitted task in this process, and hands an exception to the future as the real pool does."""

    def submit(self, fn, *args, **kwargs):
        future = cf.Future()
        try:
            future.set_result(fn(*args, **kwargs))
        except RuntimeError as e:
            future.set_exception(e)
        return future


def _run_brute_force(adapter: CanteraIDT, worker_function=worker) -> tuple[dict, dict, list]:
    """
    Run the brute-force SA of an already simulated adapter in this process.

    Args:
        adapter (CanteraIDT): The adapter; ``simulate()`` was called on it.
        worker_function: What the executor runs in place of ``worker``.

    Returns:
        tuple[dict, dict, list]: The untruncated coefficients and the report, both as written to disk, and one
        ``(kind, index, T)`` for every perturbed integration.
    """
    integrate, integrations = CanteraIDT._integrate_point, list()

    def spy(self, *args, **kwargs):
        kind, index = os.path.basename(kwargs['infile']).removesuffix('.yaml').split('_')
        integrations.append((kind, int(index), kwargs['t']))
        return integrate(self, *args, **kwargs)

    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _InlineExecutor), \
            patch('t3.simulate.cantera_idt.worker', worker_function), \
            patch.object(CanteraIDT, '_integrate_point', spy):
        adapter._get_sa_coefficients_brute_force()
    return read_yaml_file(adapter.paths['SA IDT dict']), read_yaml_file(adapter.paths['SA IDT report']), integrations


def _top_rop_adapter(temperatures: list[float], reactions: int | None = None, species: int | None = None,
                     simulate: bool = True, **sensitivity) -> CanteraIDT:
    """
    Build a brute-force adapter on the reduced CH4 model (31 species, 299 reactions), and simulate it unless told not
    to. Extra keyword arguments are set in the ``sensitivity`` block.
    """
    adapter = _ch4_phi1_adapter('max_dOHdt', temperatures, idt_sa_method='brute_force', save_sa_yaml=True,
                                idt_sa_top_rop_reactions=reactions, idt_sa_top_rop_species=species, **sensitivity)
    if simulate:
        adapter.simulate()
    return adapter


def _unperturbed_worker(task, *args, **kwargs) -> WorkerResult:
    """A worker that integrates nothing, for the tests that read only the selection or the task list."""
    return WorkerResult(idt=dict(), refusals=dict(), perturbed=False)


def _coefficients_by_point(sa_dict: dict, token: str) -> dict:
    """Return ``{T: {index: coefficient}}`` over all reactors of a one-pressure, one-φ coefficient dictionary."""
    return {T: coefficients for r_data in sa_dict[token]['IDT'].values() for phi_data in r_data.values()
            for p_data in phi_data.values() for T, coefficients in p_data.items()}


def _chosen_by_point(report: dict, kind: str) -> dict:
    """Return ``{T: [index, ...]}`` of the report's selection block, for ``kind`` ``'reactions'`` or ``'species'``."""
    assert 'selection' in report, 'the report holds no selection block'
    return {point['T']: [entry['index'] for entry in point[kind]] for point in report['selection']['points']}


@functools.lru_cache(maxsize=None)
def _full_brute_force() -> tuple[dict, dict, list]:
    """The full brute-force run at 1200 and 1600 K with neither key set, shared by the tests that compare with it."""
    return _run_brute_force(_top_rop_adapter([1200.0, 1600.0]))


def _independent_fluxes(adapter: CanteraIDT, T: float, sample: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """
    Return the signed net rates of progress at one point's ignition sample (or at ``sample``), and each species' sum
    of their absolute values over the reactions Cantera's stoichiometric matrices list it in.
    """
    _, (x,) = adapter.get_concentration_combinations()
    trace = adapter._integrate_point(t=T, p=10.0, x=x, infile=adapter.paths['cantera annotated'])
    index = find_idt_index(trace, radical_label='OH(6)').index if sample is None else sample
    model = ct.Solution(infile=adapter.paths['cantera annotated'])
    model.TPX = trace.T[index], trace.P[index], trace.X[index]
    takes_part = (model.reactant_stoich_coeffs + model.product_stoich_coeffs) > 0
    rates = model.net_rates_of_progress
    return rates, takes_part @ np.abs(rates)


def test_top_rop_ranking():
    """
    Reactions rank by |net rate of progress|, and species by its sum over their reactions, at the ignition sample of
    each point. The five species of the model with no flux (four inerts and CH3CH2OO) come last, by index.
    """
    adapter = _top_rop_adapter([1200.0, 1600.0], reactions=20, species=31)
    _, report, _ = _run_brute_force(adapter, _unperturbed_worker)
    reactions, species = _chosen_by_point(report, 'reactions'), _chosen_by_point(report, 'species')
    assert set(reactions) == set(species) == {1200.0, 1600.0}
    for T in (1200.0, 1600.0):
        rates, fluxes = _independent_fluxes(adapter, T)
        assert reactions[T] == sorted(range(299), key=lambda i: (-abs(rates[i]), i))[:20]
        assert species[T] == sorted(range(31), key=lambda i: (-fluxes[i], i))
        assert np.flatnonzero(fluxes == 0).tolist() == [0, 1, 2, 7, 25]
        assert species[T][-5:] == [0, 1, 2, 7, 25]
        # The case can tell a signed ranking and a ranking at the end of the trace from the right one.
        assert reactions[T] != sorted(range(299), key=lambda i: (-rates[i], i))[:20]
        last, _ = _independent_fluxes(adapter, T, sample=-1)
        assert reactions[T] != sorted(range(299), key=lambda i: (-abs(last[i]), i))[:20]

    point = report['selection']['points'][0]
    assert (point['reactor'], point['phi'], point['P'], point['T']) == (0, 1.0, 10.0, 1200.0)
    assert point['reactions'][0] == {'index': 14, 'equation': adapter.model.reaction(14).equation}
    assert point['species'][0] == {'index': 5, 'name': 'H(3)'}
    assert report['selection']['idt_sa_top_rop_reactions'] == 20
    assert report['selection']['idt_sa_top_rop_species'] == 31


def test_top_rop_species_without_flux_is_never_chosen_first():
    """With 26 of 31 species, exactly the five species with no flux are left out."""
    _, report, _ = _run_brute_force(_top_rop_adapter([1600.0], reactions=0, species=26), _unperturbed_worker)
    assert set(range(31)) - set(_chosen_by_point(report, 'species')[1600.0]) == {0, 1, 2, 7, 25}


def test_top_rop_species_are_not_weighted_by_stoichiometry():
    """In an O + H2O2 mixture H2O2 takes part in more flux than OH, but H2O2 <=> 2 OH counted twice puts OH first."""
    adapter = _ch4_phi1_adapter('max_dOHdt', [1600.0], idt_sa_method='brute_force', idt_sa_top_rop_species=1)
    model = ct.Solution(infile=adapter.paths['cantera annotated'])
    model.TPX = 1500, 1e6, 'O(7):0.01, H2O2(10):0.01, N2:0.98'
    weighted = (model.reactant_stoich_coeffs + model.product_stoich_coeffs) @ np.abs(model.net_rates_of_progress)
    assert model.species_names[int(np.argmax(weighted))] == 'OH(6)'
    trace = ct.SolutionArray(model, extra='t')
    trace.append(model.state, t=0.0)
    assert adapter._rank_parameters_by_rop(trace, 0)['thermo'] == [model.species_index('H2O2(10)')]


def test_top_rop_at_or_above_all_equals_the_full_run():
    """N equal to the number of reactions and above the number of species keeps every coefficient, bit for bit."""
    full, _, full_integrations = _full_brute_force()
    sa, report, integrations = _run_brute_force(_top_rop_adapter([1200.0, 1600.0], reactions=299, species=100))
    assert {T: len(chosen) for T, chosen in _chosen_by_point(report, 'reactions').items()} == {1200.0: 299, 1600.0: 299}
    assert {T: len(chosen) for T, chosen in _chosen_by_point(report, 'species').items()} == {1200.0: 31, 1600.0: 31}
    assert report['coefficients']['not_selected'] == 0
    assert report['coefficients']['reported'] == (31 + 299) * 2
    assert sa == full
    assert sorted(integrations) == sorted(full_integrations)
    print(f'N at or above all: {len(integrations)} integrations against {len(full_integrations)} with no key; '
          f'{report["coefficients"]["reported"]} coefficients, all equal')


def test_top_rop_reactions_equal_the_full_run_and_run_only_where_chosen():
    """
    Five reactions at 1200 and at 1600 K, no species. Reaction 15 is chosen at 1200 K only and reaction 135 at 1600 K
    only, so each runs at one point, and is 'not selected' (never 'unperturbed') at the other.
    """
    adapter = _top_rop_adapter([1200.0, 1600.0], reactions=5, species=0)
    sa, report, integrations = _run_brute_force(adapter)
    full, _, full_integrations = _full_brute_force()
    coefficients, full_coefficients = (_coefficients_by_point(d, 'kinetics') for d in (sa, full))
    assert {T: len(c) for T, c in coefficients.items()} == {1200.0: 5, 1600.0: 5}
    for T, by_index in coefficients.items():
        for index, coefficient in by_index.items():
            print(f'T={T} K, reaction {index}: {coefficient!r} chosen run, {full_coefficients[T][index]!r} full run')
            assert coefficient == full_coefficients[T][index]
    assert all(not c for c in _coefficients_by_point(sa, 'thermo').values())

    chosen = _chosen_by_point(report, 'reactions')
    assert {T: set(c) for T, c in coefficients.items()} == {T: set(c) for T, c in chosen.items()}
    assert 15 in chosen[1200.0] and 15 not in chosen[1600.0]
    assert 135 in chosen[1600.0] and 135 not in chosen[1200.0]
    # One integration per selected pair, at the point that holds it.
    assert sorted(integrations) == sorted(('kinetics', index, T) for T, indices in chosen.items() for index in indices)
    print(f'{len(integrations)} integrations against {len(full_integrations)} with no key')

    assert report['tasks'] == {'total': 6, 'returned': 6, 'failed': 0, 'retried': 0, 'unperturbed': 0}
    assert report['coefficients'] == {'reported': 10, 'dropped': 0, 'unperturbed': 0, 'not_selected': 650}
    assert sum(report['coefficients'].values()) == (31 + 299) * 2
    assert report['dropped_by_point'] == []


def test_top_rop_failed_retried_and_dropped_pairs(caplog):
    """
    Among the reactions chosen at 1200 and 1600 K, 14 fails for good, 15 (chosen at 1200 K only) fails once, and 28 is
    refused at 1200 K. The retry covers 1200 K only, and the two pairs lost with task 14 complete the report's sum.
    Both warnings count selected pairs and submitted tasks only.
    """
    adapter = _top_rop_adapter([1200.0, 1600.0], reactions=5, species=0)
    attempts = list()

    def failing_worker(task, *args, **kwargs):
        attempts.append(task)
        if task == ('kinetics', 14) or (task == ('kinetics', 15) and attempts.count(task) == 1):
            raise RuntimeError('Simulated worker failure')
        result = worker(task, *args, **kwargs)
        if task == ('kinetics', 28):
            result.idt[0][1.0][10.0][1200.0] = None
            result.refusals[(0, 1.0, 10.0, 1200.0)] = (Refusal.LATE_INDEX, False)
        return result

    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        sa, report, integrations = _run_brute_force(adapter, failing_worker)
    assert [T for kind, index, T in integrations if (kind, index) == ('kinetics', 15)] == [1200.0]
    assert 15 in _coefficients_by_point(sa, 'kinetics')[1200.0]
    assert report['tasks'] == {'total': 6, 'returned': 5, 'failed': 1, 'retried': 2, 'unperturbed': 0}
    assert report['coefficients'] == {'reported': 7, 'dropped': 1, 'unperturbed': 0, 'not_selected': 650}
    lost = sum(14 in chosen for chosen in _chosen_by_point(report, 'reactions').values())
    assert lost == 2
    assert sum(report['coefficients'].values()) + lost == (31 + 299) * 2
    (point,) = report['dropped_by_point']
    assert (point['T'], point['dropped'], point['unperturbed'], point['of']) == (1200.0, 1, 0, 4)
    warnings = _sa_warnings(caplog)
    assert any('1 of 4 coefficients dropped' in message for message in warnings)
    assert any('SA results may be unreliable' in message and '1/6' in message for message in warnings)
    assert any('SA results may be unreliable' in message and '1/8' in message for message in warnings)


@pytest.mark.parametrize('reactions, species, expected', [(None, 2, ('all', 2)), (3, None, (3, 'all')),
                                                          (0, None, (0, 'all')), (0, 0, (0, 0))])
def test_top_rop_one_kind_unrestricted_or_off(reactions, species, expected, caplog):
    """A kind left at None is not restricted and reads 'all' in the report; a kind at 0 has no task and no choice."""
    adapter = _top_rop_adapter([1600.0], reactions=reactions, species=species)
    tasks = list()

    def recording_worker(task, *args, **kwargs):
        tasks.append(task)
        return _unperturbed_worker(task)

    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        _, report, _ = _run_brute_force(adapter, recording_worker)
    counts = tuple(sum(kind == token for kind, _ in tasks) for token in ('kinetics', 'thermo'))
    assert counts == tuple(n if n is not None else n_all for n, n_all in ((reactions, 299), (species, 31)))
    (point,) = report['selection']['points']
    assert tuple(point[kind] if point[kind] == 'all' else len(point[kind]) for kind in ('reactions', 'species')) \
        == expected
    assert report['coefficients'] == {'reported': 0, 'dropped': 0, 'unperturbed': sum(counts),
                                      'not_selected': 330 - sum(counts)}


def test_top_rop_none_leaves_the_task_list_and_the_report_as_they_were(caplog):
    """With neither key set, every parameter is one unrestricted task, in order, and the report gains no key."""
    adapter = _top_rop_adapter([800.0, 1600.0])
    calls = list()

    def recording_worker(task, *args, **kwargs):
        calls.append((task, kwargs.get('points')))
        return _unperturbed_worker(task)

    with caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        _, report, _ = _run_brute_force(adapter, recording_worker)
    assert calls == [(('thermo', i), None) for i in range(31)] + [(('kinetics', i), None) for i in range(299)]
    assert set(report) == {'method', 'max_idt', 'tasks', 'points', 'coefficients', 'points_without_nominal_idt',
                           'dropped_by_point'}
    assert report['coefficients'] == {'reported': 0, 'dropped': 0, 'unperturbed': 330}
    assert report['dropped_by_point'][0]['of'] == 330
    assert not any('not selected' in record.getMessage() for record in caplog.records)


def test_top_rop_skips_a_point_that_did_not_ignite():
    """
    One reactor at 800, 1200 and 1600 K: 800 K does not ignite by the 1 s horizon, so nothing is re-run there, for
    the unrestricted species either. A later grid run to 2 s, where 800 K ignites, does not replace the selection.
    """
    adapter = _top_rop_adapter([800.0], reactions=1)
    adapter.rmg['reactors'][0]['T'] = [800.0, 1200.0, 1600.0]
    adapter.simulate()
    later = adapter.simulate_idt_for_all_reactors(save_yaml=False, save_fig=False, max_idt=2.0)
    assert later[0][1.0][10.0][800.0] is not None
    sa, report, integrations = _run_brute_force(adapter)
    assert {T for _, _, T in integrations} == {1200.0, 1600.0}
    assert len(integrations) == (31 + 1) * 2
    assert [point['T'] for point in report['selection']['points']] == [1200.0, 1600.0]
    assert _coefficients_by_point(sa, 'thermo')[800.0] == {}
    assert [point['T'] for point in report['points_without_nominal_idt']] == [800.0]
    assert report['coefficients'] == {'reported': 64, 'dropped': 0, 'unperturbed': 0, 'not_selected': 298 * 2}


@pytest.mark.parametrize('reactions, species', [(2, 0), (0, 0)])
def test_top_rop_holds_when_the_ignition_delays_were_set_from_outside(reactions, species, caplog):
    """
    An adapter that was handed its ignition delays never chose its parameters. The limit must hold all the same: the
    points are simulated again, one warning says so, and the choice is the one an ordinary run makes.
    """
    simulated = _top_rop_adapter([1600.0], reactions=reactions, species=species)
    adapter = _top_rop_adapter([1600.0], reactions=reactions, species=species, simulate=False)
    adapter.reactor_idt_dict = simulated.reactor_idt_dict
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _InlineExecutor), \
            patch('t3.simulate.cantera_idt.worker', _unperturbed_worker), \
            caplog.at_level(logging.INFO, logger='t3.simulate.cantera_idt'):
        adapter._get_sa_coefficients_brute_force()
    report = read_yaml_file(adapter.paths['SA IDT report'])
    assert report['tasks']['total'] == reactions + species
    assert simulated.sa_selection is not None and adapter.sa_selection == simulated.sa_selection
    assert {T: len(chosen) for T, chosen in _chosen_by_point(report, 'reactions').items()} == {1600.0: reactions}
    assert {T: len(chosen) for T, chosen in _chosen_by_point(report, 'species').items()} == {1600.0: species}
    warnings = [message for message in _sa_warnings(caplog) if 'simulates the points again' in message]
    assert len(warnings) == 1
    print(warnings[0])


class _ForbiddenPool:
    """Stands in for ``ProcessPoolExecutor`` in a run that must not open one."""

    def __init__(self, *args, **kwargs):
        raise AssertionError('a process pool was opened')


def test_one_sa_worker_runs_in_this_process():
    """
    With ``max_sa_workers: 1`` no process pool is opened. Each coefficient equals that of the full run, and the input
    that a pool would pickle for each task is unchanged after the tasks shared it.
    """
    adapter = _top_rop_adapter([1200.0, 1600.0], reactions=3, species=1, max_sa_workers=1)
    shared = copy.deepcopy((adapter.t3, adapter.rmg, adapter.paths))
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _ForbiddenPool):
        adapter.get_sa_coefficients()
    assert (adapter.t3, adapter.rmg, adapter.paths) == shared
    assert [name for name in os.listdir(adapter.paths['SA']) if name.startswith(('thermo_', 'kinetics_'))] == []
    # The full run writes to the same paths, so this run's files are read first.
    sa, report = read_yaml_file(adapter.paths['SA IDT dict']), read_yaml_file(adapter.paths['SA IDT report'])
    full, _, _ = _full_brute_force()
    for token, number in (('kinetics', 3), ('thermo', 1)):
        coefficients, full_coefficients = (_coefficients_by_point(d, token) for d in (sa, full))
        assert {T: len(c) for T, c in coefficients.items()} == {1200.0: number, 1600.0: number}
        for T, by_index in coefficients.items():
            assert by_index == {index: full_coefficients[T][index] for index in by_index}
    assert (report['coefficients']['reported'], report['tasks']['failed']) == (8, 0)


class _NoSemaphorePool:
    """A process pool on a machine without semaphores, as in some containers: it cannot be made."""

    def __init__(self, max_workers=None):
        raise OSError(38, 'Function not implemented')


class _RefusedPool(_RecordingExecutor):
    """A process pool that cannot start its workers: the first ``submit`` raises, as in a sandbox."""

    def submit(self, fn, *args, **kwargs):
        raise PermissionError(1, 'Operation not permitted')


class _DyingPool(_RecordingExecutor):
    """A process pool whose workers die: the tasks it has fail, and it takes no task after that."""

    def __init__(self, max_workers=None):
        super().__init__(max_workers=max_workers)
        self.tasks = list()

    def submit(self, fn, *args, **kwargs):
        if args[0] in self.tasks:
            raise BrokenProcessPool('a child process terminated abruptly')
        self.tasks.append(args[0])
        future = cf.Future()
        future.set_exception(BrokenProcessPool('a child process terminated abruptly'))
        return future


class _ClosedPipePool(_RecordingExecutor):
    """A process pool whose fork server closes the pipe while the pool starts a worker."""

    def submit(self, fn, *args, **kwargs):
        raise EOFError('unexpected EOF')


class _NoThreadPool(_RecordingExecutor):
    """A process pool on a machine at its limit of threads: it cannot start the thread that serves its workers."""

    def submit(self, fn, *args, **kwargs):
        raise RuntimeError("can't start new thread")


class _UnjoinablePool(_NoThreadPool):
    """The same pool, with what Python's own does at the end of its block: it joins the thread that never started."""

    def __exit__(self, *exc_info):
        raise RuntimeError('cannot join thread before it is started')


class _PoolDyingInTheRetries(_RecordingExecutor):
    """A process pool in which each task fails once by itself, and whose workers die while it runs the retries."""

    def __init__(self, max_workers=None):
        super().__init__(max_workers=max_workers)
        self.tasks = list()

    def submit(self, fn, *args, **kwargs):
        retry = args[0] in self.tasks
        self.tasks.append(args[0])
        future = cf.Future()
        future.set_exception(BrokenProcessPool('a child process terminated abruptly') if retry
                             else ValueError('Simulated worker failure'))
        return future


@pytest.mark.parametrize('pool, cause', [(_NoSemaphorePool, 'Function not implemented'),
                                         (_RefusedPool, 'Operation not permitted'),
                                         (_ClosedPipePool, 'unexpected EOF'),
                                         (_NoThreadPool, "can't start new thread"),
                                         (_DyingPool, 'a child process terminated abruptly'),
                                         (_PoolDyingInTheRetries, 'a child process terminated abruptly')])
def test_an_unusable_process_pool_is_named_in_the_log(pool, cause):
    """The error that stops the run is in ``t3.log`` too, once: the cause, and the setting that needs no pool."""
    adapter = _top_rop_adapter([1600.0], reactions=2, species=0, max_sa_workers=2)
    adapter.logger.verbose = 20
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', pool), pytest.raises(RuntimeError) as error:
        adapter.get_sa_coefficients()
    with open(adapter.logger.log_file) as f:
        errors = [line for line in f.read().splitlines() if line.startswith('ERROR:')]
    assert errors == [f'ERROR: {error.value}']
    assert cause in errors[0] and 'sensitivity.max_sa_workers to 1' in errors[0]
    assert cause in str(error.value.__cause__)


def test_a_pool_that_also_fails_at_its_shutdown_is_named_in_the_log():
    """An error at the end of the pool's block does not hide the first one: it is in ``t3.log`` and in the traceback."""
    adapter = _top_rop_adapter([1600.0], reactions=2, species=0, max_sa_workers=2)
    adapter.logger.verbose = 20
    with patch('t3.simulate.cantera_idt.cf.ProcessPoolExecutor', _UnjoinablePool), \
            pytest.raises(RuntimeError, match='cannot join thread') as error:
        adapter.get_sa_coefficients()
    with open(adapter.logger.log_file) as f:
        errors = [line for line in f.read().splitlines() if line.startswith('ERROR:')]
    assert errors == [f'ERROR: {error.value.__context__}'] and "can't start new thread" in errors[0]


def _real_pool_refusal() -> str | None:
    """
    Run one harmless task in a real process pool. Return the refusal when the machine does not permit a pool (a
    ``PermissionError``), and ``None`` when the task ran. Any other error, a time-out included, is raised.
    """
    try:
        with cf.ProcessPoolExecutor(max_workers=1) as executor:
            try:
                executor.submit(os.getpid).result(timeout=120)
            except TimeoutError:
                executor.kill_workers()  # Leaving the block waits for the workers, so a hung one would hang the test.
                raise
    except PermissionError as e:
        return repr(e)
    return None


def _require_real_pool() -> None:
    """
    When the machine refuses a process pool, fail the calling test in a hosted run, which sets ``CI``, and skip it
    elsewhere.
    """
    refusal = _real_pool_refusal()
    if refusal is None:
        return
    message = f'this machine refuses a process pool: {refusal}'
    if os.environ.get('CI'):
        pytest.fail(message)
    pytest.skip(message)


def test_top_rop_through_the_real_process_pool():
    """
    Three reactions at 1200 and at 1600 K, no species, with nothing patched: each task and the points it is restricted
    to are pickled into a worker process, and every coefficient equals that of the full run.
    """
    _require_real_pool()
    adapter = _top_rop_adapter([1200.0, 1600.0], reactions=3, species=0, max_sa_workers=2)
    adapter._get_sa_coefficients_brute_force()
    # The full run writes to the same paths, so this run's files are read first.
    sa, report = read_yaml_file(adapter.paths['SA IDT dict']), read_yaml_file(adapter.paths['SA IDT report'])
    full, _, _ = _full_brute_force()
    coefficients, full_coefficients = (_coefficients_by_point(d, 'kinetics') for d in (sa, full))
    assert {T: len(c) for T, c in coefficients.items()} == {1200.0: 3, 1600.0: 3}
    for T, by_index in coefficients.items():
        for index, coefficient in by_index.items():
            print(f'T={T} K, reaction {index}: {coefficient!r} pool run, {full_coefficients[T][index]!r} full run')
            assert coefficient == full_coefficients[T][index]
    assert report['coefficients']['reported'] == 6
    assert report['tasks']['failed'] == 0


@pytest.mark.parametrize('ci, outcome', [('true', pytest.fail.Exception), (None, pytest.skip.Exception)])
def test_a_refused_pool_fails_in_a_hosted_run_and_skips_elsewhere(ci, outcome, monkeypatch):
    """
    A skip in a hosted run would leave the job green with the real pool never tried. Both outcomes are caught here,
    because a skip that got past ``pytest.raises`` would skip this test instead of failing it.
    """
    if ci is None:
        monkeypatch.delenv('CI', raising=False)
    else:
        monkeypatch.setenv('CI', ci)
    refusal = "PermissionError(1, 'no pool on this machine')"
    monkeypatch.setattr(sys.modules[__name__], '_real_pool_refusal', lambda: refusal)
    with pytest.raises((pytest.fail.Exception, pytest.skip.Exception)) as raised:
        _require_real_pool()
    assert raised.type is outcome
    assert refusal in str(raised.value)
