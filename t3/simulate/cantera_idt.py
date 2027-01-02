"""
Cantera Simulator Adapter module for ignition delay time (IDT) calculations.

Models the post-reflected-shock state of a shock tube as a closed, adiabatic,
constant-volume batch reactor (``IdealGasReactor``). Also serves as the base
class for :class:`CanteraRCM`, which overrides the reactor type to
constant-pressure for rapid compression machine experiments,
preserving other IDT capabilities developed here.
"""

import concurrent.futures as cf
import logging
import math
import os
import traceback
from collections.abc import Callable
from concurrent.futures.process import BrokenProcessPool
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from functools import partial
from typing import Any

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import ScalarFormatter

from arc.common import read_yaml_file, save_yaml_file
from arc.constants import R

from t3.chem import T3Species
from t3.common import (SA_ATOL_ENERGY_ON, SA_ATOL_ENERGY_ON_MAY_CRAWL, convert_pressure_to_bar, convert_temperature_to_kelvin,
                       convert_time_to_seconds, determine_concentrations_by_equivalence_ratios, remove_numeric_parentheses)
from t3.logger import Logger
from t3.pdep.chebyshev import ChebyshevFit
from t3.simulate.adapter import SimulateAdapter
from t3.simulate.cantera_base import (Refusal, _is_late_index, _steepest_rise_index, expand_pressures, expand_temperatures,
                                     find_steepest_heating, match_species_label)
from t3.simulate.factory import register_simulate_adapter
from t3.utils.cantera_network import (SolverStoppedError, changed_model, check_run_moves, check_solver_progress,
                                      counting_samples, load_model, no_thermo_report, run_with_second_try, slope_counts,
                                      solver_step)

py_logger = logging.getLogger(__name__)

DELTA_H = 0.1  # +/- 0.1 kJ/mol enthalpy perturbation for thermo brute-force SA (default, overridable via schema)
DELTA_K = 0.05  # *(1 + 5%) rate-coefficient perturbation for kinetics brute-force SA (default, overridable via schema)
# Brute-force SA is flagged unreliable above this share of failed tasks, and above this share of missing coefficients.
SA_UNRELIABLE_FRACTION = 0.1
# Smallest peak mole fraction of the watched radical that counts as a radical pool (0.1 ppm). Below it the
# radical is initiation residue, not an ignition; a fuel diluted to 0.02 % still ignites with ~1 ppm OH.
MIN_RADICAL_PEAK_MOLE_FRACTION = 1e-7
# The end of a forward run with sensitivities (idt_sa_end_slope). The run without them gave the ignition time before; the
# two runs take other steps, so the first number says when that time counts as reached, and the second one how far the
# steepest rise of this run may be from it.
KNOWN_IDT_REACHED = 1e-3
KNOWN_IDT_AGREES = 0.01
# The smallest size of d ln(observable) / d ln(time) at the ignition by which T3 divides the sensitivities of a forward
# run, to get those of the ignition delay. A changed parameter does not only move the trace in time, and the rest of its
# effect on the observable is divided by the slope too: with a smaller one it could be a large part of the result. The
# bound is just under 0.095, the smallest slope at which the result was compared with a reference calculation.
MIN_OBSERVABLE_SLOPE = 0.09
# The slopes on each side of the steepest one that give the time of the steepest rise (find_time_of_steepest_rise).
SLOPES_BESIDE = 2
# The temperature rise of a run, on which an ignition time taken from a species has to lie: it starts and ends where the
# temperature first reaches these parts of its way from the first value to the highest one, and each of the two times
# has this factor as a margin (is_on_temperature_rise).
HEATING_START = 0.01
HEATING_END = 0.99
HEATING_MARGIN = 1.05
# The highest value of an experiment's target is a peak if a species falls again by more than this many times the
# relative tolerance of the solver, as a part of its rise. At a flat end the noise falls by about three times the
# tolerance; this was measured for the tolerances of the range below. Outside it, the fall has to be more than the
# fixed part. A highest value that is no such peak has to come within the margin above after the end of the target's
# own rise, at HEATING_END of it (find_event_fault).
PEAK_FALL_OVER_RTOL = 1000
PEAK_FALL_RTOL_RANGE = (1e-9, 1e-6)
PEAK_FALL_OUTSIDE_RANGE = 0.1
# A species that rises by less than this many times the absolute tolerance has no time by its highest value.
MIN_RISE_OVER_ATOL = 1000
# An ignition whose run got less hot than this part of the rise at full reaction may be the first of two stages, with
# the end of the run between them. The point then runs again to this many times the end, and each time further by the
# same factor, at most this many times. The search ends if the ignition time stays within the last number and is that of
# the same species, or moves to one of a run that reached the first number.
PARTIAL_REACTION = 0.5
LONGER_RUN_FACTOR = 10
MAX_LONGER_RUNS = 2
LONGER_RUN_AGREES = 0.01
# Atomic numbers of element labels RMG mechanisms may declare and that Cantera's Element() rejects (T, Ci, Oi, X),
# plus D, which Cantera 3.2 resolves as deuterium. get_atomic_number() asks Cantera first and reads this map only
# for a label Cantera rejects; any other rejected label raises. Tripwire: no species composition in T3's test
# data uses a mapped label (only Ar, C, H, He, N, Ne and O appear), so the map does not fire on anything shipped
# here. It exists so an isotope- or site-labelled mechanism gets a defined electron count, not a CanteraError.
NONSTANDARD_ELEMENT_ATOMIC_NUMBERS = {'D': 1, 'T': 1, 'Ci': 6, 'Oi': 8, 'X': 0}
# Refused rather than resolved: Cantera reads 'Ni' as nickel (Z = 28), while a mechanism naming isotopic nitrogen
# in the Ci/Oi style would mean Z = 7. The readings differ in parity, so either guess could silently move a
# species into or out of the odd-electron filter of max_radical_dt. No test mechanism declares 'Ni'.
AMBIGUOUS_ELEMENT_LABELS = ('Ni',)
# Logged once per sensitivity analysis when the input file asks for idt_sa_method: adjoint.
ADJOINT_DEPRECATION_WARNING = ('idt_sa_method: adjoint is a deprecated alias of forward. Cantera runs forward '
                               'sensitivity analysis here, whose cost grows with the number of reactions and species. '
                               'Use idt_sa_method: forward.')
EA_UNIT_CONVERSION = {'J/mol': 1, 'kJ/mol': 1e+3, 'cal/mol': 4.184, 'kcal/mol': 4.184e+3}
P_UNIT_CONVERSION = {'bar': 1, 'atm': 1.01325, 'Pa': 1e-5}


@dataclass(frozen=True)
class Detection:
    """
    The shared detection's verdict on one trace, returned as data so that each caller reports it at its own
    frequency: once per point on the production path, never per perturbation inside a brute-force SA worker.

    Attributes:
        index (int | None): The ignition sample's index in the trace; ``None`` exactly when ``refusal`` is set. The
            steepest rise begins at this sample, and the ignition time is near it, see :func:`_ignition_time`.
        refusal (Refusal | None): The clause that voided the trace, or ``None`` when it ignited.
        horizon_ended (bool): The trace ended while the mixture was still heating: the steepest temperature
            rise falls in the trace's last samples (the late-index rule applied to T) and the final temperature
            is above the initial one. Computed from T under every criterion, see :func:`trace_ended_heating`.
        watched (str | None): The species the criterion watched; ``None`` under ``max_dTdt``.
        peak (float | None): The watched species' peak mole fraction; ``None`` under ``max_dTdt`` and when the
            trace was refused before the species was read.
        passed_over (int): The number of samples whose slope does not count because the solver stood still there
            (:func:`t3.utils.cantera_network.slope_counts`).
        stall_was_steepest (bool): One of them has a steeper rise of the watched quantity than every sample that
            counts, so without the rule it would have been taken for the steepest rise.
        second_try_atol (float | None): The absolute tolerance of the run if it is a second try, after the solver
            stopped with an error or stood still (:func:`t3.utils.cantera_network.run_with_second_try`); ``None`` if the
            first one came to its end.
        highest_rise (float | None): The highest temperature of the run over the one at its start, K. This and the next
            one are set for an ignition of the nominal run only.
        part_of_full_reaction (float | None): ``highest_rise`` as a part of the rise at full reaction, see
            :meth:`CanteraIDT._part_of_full_reaction`; ``None`` if that is not known.
        max_idt (float | None): The end of the run that the ignition is of, seconds, if it is not the first run of the
            point.
        runs (tuple[dict, ...]): If the first run of the point reached under :data:`PARTIAL_REACTION`, all its runs in
            their order: the end, the ignition time and the part of full reaction of each. The last two are ``None``
            for a run whose detection refused the trace, and for one with ``solver_stopped``. Empty if the first run
            was enough.
        independent_of_end (bool | None): If the point has longer runs, whether they show that its time does not depend
            on the end of the run, see :meth:`CanteraIDT._run_longer`. It is not a check that the time is that of an
            ignition. ``None`` if there are none.
        observable_slope (float | None): For an ignition in a forward run with sensitivities, d ln(observable) /
            d ln(time) there, see :func:`log_slope`. The observable is the one whose sensitivities were read, which need
            not be ``watched``. ``None`` for any other run.
    """
    index: int | None
    refusal: Refusal | None
    horizon_ended: bool
    watched: str | None
    peak: float | None
    passed_over: int = 0
    stall_was_steepest: bool = False
    second_try_atol: float | None = None
    highest_rise: float | None = None
    part_of_full_reaction: float | None = None
    max_idt: float | None = None
    runs: tuple[dict, ...] = ()
    independent_of_end: bool | None = None
    observable_slope: float | None = None

    def __post_init__(self):
        """Hold the record's one invariant: an index or a refusal, never both and never neither."""
        if (self.index is None) == (self.refusal is None):
            raise ValueError(f'A Detection carries an index or a refusal, exactly one; got index={self.index!r}, '
                             f'refusal={self.refusal!r}.')

    @property
    def slope_is_unusable(self) -> bool:
        """
        Whether there is an :attr:`observable_slope`, but its size is under :data:`MIN_OBSERVABLE_SLOPE` or it is not a
        finite number. Its sign does not matter: a falling observable shows a shift in time as a rising one does.
        """
        return self.observable_slope is not None \
            and not MIN_OBSERVABLE_SLOPE <= abs(self.observable_slope) < math.inf  # Also true if it is not a number.


@dataclass(frozen=True)
class WorkerResult:
    """
    What one brute-force SA task returns from its worker process: the perturbed IDTs, and what was refused and why.
    It crosses the process boundary as the return value, so no log record has to.

    Attributes:
        idt (dict): The perturbed model's ``reactor_idt_dict[r][φ][P][T]``; empty when ``perturbed`` is False.
        refusals (dict): ``(r, φ, P, T) -> (Refusal, horizon_ended)`` for every point the detection refused.
        perturbed (bool): Whether the parameter could be perturbed at all; False means no point was simulated.
        second_tries (dict): ``(r, φ, P, T) -> atol`` for every point whose run is a second try, see
            :attr:`Detection.second_try_atol`.
    """
    idt: dict
    refusals: dict
    perturbed: bool
    second_tries: dict = field(default_factory=dict)


class AmbiguousSpeciesError(ValueError):
    """A species ``label`` that several model species share; ``matches`` holds their full names."""

    def __init__(self, message: str, label: str = '', matches: list[str] | None = None):
        super().__init__(message)
        self.label = label
        self.matches = matches or list()


class CanteraIDT(SimulateAdapter):
    """
    CanteraIDT is a SimulateAdapter that runs ignition-delay-time (IDT) simulations
    mimicking a shock tube experiment. It uses Cantera's ``IdealGasReactor``
    (closed, adiabatic, constant-volume) to model the post-reflected-shock state.
    Optionally followed by a brute-force or forward sensitivity analysis
    that perturbs each species' enthalpy and each reaction's rate coefficient.

    Args:
        t3 (dict): The ``T3.t3`` block (input yaml or API).
        rmg (dict): The ``T3.rmg`` block (input yaml or API).
        paths (dict): The ``T3.paths`` dictionary.
        logger (Logger): A T3 ``Logger`` instance.
        atol (float): The user's absolute integration tolerance. A tighter one can be used, see :meth:`resolve_atol`.
        rtol (float): Relative integration tolerance.
        observable_list (Optional[list]): Currently unused; the IDT itself is the observable.
        sa_atol (float, optional): Absolute SA tolerance. ``None``: the adapter's own.
        sa_rtol (float): Relative SA tolerance.
        global_observables (Optional[List[str]]): Forwarded global observables (e.g. ``['IDT']``).
    """

    default_sa_atol = SA_ATOL_ENERGY_ON
    sa_atol_may_crawl = SA_ATOL_ENERGY_ON_MAY_CRAWL
    energy_on = True
    gas_only = True
    takes_ranged_amounts = False

    def __init__(self,
                 t3: dict,
                 rmg: dict,
                 paths: dict,
                 logger: Logger,
                 atol: float = 1e-16,
                 rtol: float = 1e-8,
                 observable_list: list | None = None,
                 sa_atol: float | None = None,
                 sa_rtol: float = 1e-4,
                 global_observables: list[str] | None = None,
                 ):
        self.t3 = t3
        self.rmg = rmg
        self.paths = paths
        self.logger = logger
        self.given_atol = atol
        self.atol = self.resolve_atol(atol)
        self.rtol = rtol
        self.sa_atol = self.resolve_sa_atol(sa_atol)
        self.sa_rtol = sa_rtol
        self.observable_list = observable_list or list()
        self.global_observables = global_observables

        self.model: ct.Solution | None = None
        self.cantera_simulation = None
        self.reactor_idt_dict: dict | None = None
        self.inert_list = ['He', 'Ne', 'Ar', 'Kr', 'Xe', 'N2']
        self.inert_index_list: list[int] = list()
        self.spc_identifier_lookup: dict[str, int] = dict()
        self.rxn_identifier_lookup: dict[str, int] = dict()
        self.num_ct_reactions: int | None = None
        self.num_ct_species: int | None = None
        self.species_names_without_indices: list[str] = list()
        self.idt_sa_dict: dict = dict()
        self.experimental_smiles_lookup: dict[str, str | None] = dict()
        self.experimental_smiles_advice: dict[str, str] = dict()  # What to do about a SMILES that is not mapped.
        # The detection of every point of the nominal run (simulate()), keyed by (r, φ, P, T).
        self.detections: dict[tuple, Detection] = dict()
        # What simulate() logged on the refused points of the nominal run, None when no point was refused.
        self.refusal_summary: str | None = None
        # What simulate() logged on the points of the nominal run that ran to a later end, None when there was none.
        self.partial_ignition_summary: str | None = None
        # The parameters brute-force SA perturbs at each point that ignited in the nominal run, by descending rate of
        # progress: sa_selection[(r, φ, P, T)][token] = [index, ...]. None when neither idt_sa_top_rop key is set,
        # and until simulate() has run.
        self.sa_selection: dict[tuple, dict[str, list[int]]] | None = None
        # The tolerance of the last prescan if it was a second try, see _prescan_radical().
        self.prescan_second_try_atol: float | None = None
        # Whether this adapter runs one task of a brute-force SA: it logs no second try, the parent reports them all.
        self.is_sa_worker = False

        sensitivity = self.t3.get('sensitivity', {})
        self.idt_criterion = sensitivity.get('idt_criterion', 'max_dOHdt')
        self.idt_sa_method = sensitivity.get('idt_sa_method', 'brute_force')
        self.idt_sa_end_slope = sensitivity.get('idt_sa_end_slope', 0.1)
        self.idt_sa_top_rop = {'thermo': sensitivity.get('idt_sa_top_rop_species', None),
                               'kinetics': sensitivity.get('idt_sa_top_rop_reactions', None)}
        self.delta_h = sensitivity.get('delta_h', DELTA_H)
        self.delta_k = sensitivity.get('delta_k', DELTA_K)
        self.adaptive_perturbation = sensitivity.get('adaptive_perturbation', False)
        self.experimental_idt_path = sensitivity.get('experimental_idt_path', None)
        # The integration horizon of every IDT trace, seconds: production, brute-force and forward SA, prescan.
        self.max_idt = sensitivity.get('max_idt', 1.0)
        # The largest share of refused working points of the nominal run that is accepted.
        self.max_idt_refusal_fraction = sensitivity.get('max_idt_refusal_fraction', 1.0)

        self.set_up()
        self.radical_label = self.determine_radical_label()

    def set_up(self):
        """
        Read the Cantera input file and populate the model-derived attributes.
        """
        self.model = load_model(self.paths['cantera annotated'], report=True,
                                iteration_folder=self.paths.get('iteration'), logger=self.logger)
        self.num_ct_reactions = len(self.model.reactions())
        self.num_ct_species = len(self.model.species())
        self.inert_index_list = [i for i, s in enumerate(self.model.species()) if s.name in self.inert_list]
        self.spc_identifier_lookup = {spc.name: i for i, spc in enumerate(self.model.species())}
        self.rxn_identifier_lookup = {rxn.equation: i for i, rxn in enumerate(self.model.reactions())}
        self.species_names_without_indices = [remove_numeric_parentheses(self.model.species()[i].name)
                                              for i in range(self.num_ct_species)]

    def _horizon(self, max_idt: float | None) -> float:
        """
        Resolve an integration horizon: an explicit ``max_idt`` wins, ``None`` means ``sensitivity.max_idt``.

        Args:
            max_idt (float | None): The horizon a caller passed, seconds.
        """
        return self.max_idt if max_idt is None else max_idt

    def _point_horizon(self, key: tuple) -> float:
        """
        Return the end of the run that gave the ignition time of a point in :meth:`simulate`, seconds: that of a longer
        run, or else :attr:`max_idt`. All runs for the sensitivities of the point go to this end.

        Args:
            key (tuple): The point as ``(r, φ, P, T)``.
        """
        detection = self.detections.get(key)
        return self.max_idt if detection is None or detection.max_idt is None else detection.max_idt

    def simulate(self):
        """
        Simulate the mechanism and compute ignition delay times for every working point.
        If points were refused, one warning gives their number and the file that lists them (:attr:`refusal_summary`).
        So does one for the points that ran to a later end (:attr:`partial_ignition_summary`).
        """
        if self.logger is not None:
            self.logger.info(f'Running a simulation using {type(self).__name__}...')
        self.report_atol()
        self.warn_of_constant_species()
        unused = [key for key in ('T_list', 'P_list') if (self.t3.get('sensitivity') or dict()).get(key)]
        if unused and self.logger is not None:
            self.logger.warning(f'The ignition times are computed at the temperatures and pressures of the reactors, '
                                f'and not at the {" and the ".join(unused)} of the sensitivity block.')
        equivalence_ratios, mixtures = self.get_concentration_combinations()
        if equivalence_ratios is None:
            self.report_mixture(self._given_mixture())
        else:
            for equivalence_ratio, mixture in zip(equivalence_ratios, mixtures):
                self.report_mixture(mixture, of=f' at the equivalence ratio {equivalence_ratio}')
        detections: dict[tuple, Detection] = dict()
        selection = dict() if any(top is not None for top in self.idt_sa_top_rop.values()) else None
        self.reactor_idt_dict = self.simulate_idt_for_all_reactors(save_yaml=True, max_idt=self.max_idt,
                                                                   detections=detections, selection=selection)
        self.detections = detections
        self.sa_selection = selection
        self.refusal_summary = self._summarize_refused_points()
        self.partial_ignition_summary = self._summarize_partial_ignitions()
        for summary in (self.refusal_summary, self.partial_ignition_summary):
            if summary is not None:
                # T3's logger writes t3.log, the log a user reads; py_logger reaches it only while T3 runs.
                (self.logger or py_logger).warning(summary)

    @property
    def refused_points_path(self) -> str:
        """The path of the file that lists the refused points."""
        return os.path.join(self.paths['figs'], 'idt_refused_points.yaml')

    def _summarize_refused_points(self) -> str | None:
        """
        Return one line on the refused points of the nominal run: their number and the file that lists them.
        ``None`` when no point was refused.
        """
        points = len(self.detections)
        refused = sum(detection.refusal is not None for detection in self.detections.values())
        if not refused:
            return None
        if refused == points:
            return (f'No IDT point was computed: no ignition was detected at any of the {points} IDT working points. '
                    f'They are listed in {self.refused_points_path}.')
        return (f'No ignition was detected at {refused} of {points} IDT working points; they have no IDT. '
                f'They are listed in {self.refused_points_path}.')

    def _summarize_partial_ignitions(self) -> str | None:
        """
        Return one line on the points of the nominal run that ran to a later end (:meth:`_run_longer`): their number,
        what the longer runs showed, each point whose time can depend on the end of the run, and the file that lists
        them all. ``None`` when there is no such point.
        """
        partial_points = {key: detection for key, detection in self.detections.items() if detection.runs}
        if not partial_points:
            return None
        dependent = [f'reactor {r}, T={T} K, P={P} bar, phi={phi}'
                     for (r, phi, P, T), detection in partial_points.items() if not detection.independent_of_end]
        moved = sum(detection.independent_of_end and detection.max_idt is not None
                    for detection in partial_points.values())
        stayed = len(partial_points) - len(dependent) - moved
        return (f'The run of {len(partial_points)} of {len(self.detections)} IDT working points ended with under '
                f'{PARTIAL_REACTION:g} of the temperature rise at full reaction, so its IDT could be that of the first '
                f'of two stages. T3 ran these points again to later ends. Of their IDTs, {moved} moved, {stayed} '
                f'stayed, and {len(dependent)} can depend on the end of the run'
                f'{": " + "; ".join(dependent) if dependent else ""}. '
                f'They are listed in {self.refused_points_path}. A larger sensitivity.max_idt saves the longer runs.')

    def _describe_partial_ignitions(self, detections: dict[tuple, Detection]) -> list[dict]:
        """
        Return one entry for each point that ran to a later end: its condition and :func:`describe_longer_runs`.

        Args:
            detections (dict): The detection of every working point, keyed by ``(r, φ, P, T)``.
        """
        return [{'reactor': r, 'T': T, 'P': P, 'phi': phi, **describe_longer_runs(detection)}
                for (r, phi, P, T), detection in detections.items() if detection.runs]

    def simulate_idt_for_all_reactors(self,
                                      save_yaml: bool = True,
                                      save_fig: bool = True,
                                      energy: str = 'on',
                                      max_idt: float | None = None,
                                      detections: dict | None = None,
                                      selection: dict | None = None,
                                      ) -> dict:
        """
        Simulate every (reactor, T, P, φ) working point and return a nested IDT dictionary.

        This is the production entry point: it reports each point's detection once (see
        :func:`report_detection`). A brute-force SA worker calls the silent
        :meth:`detect_idt_for_all_reactors` instead.

        The expansion of T / P / φ depends on the reactor's ``idt_mode``:

        - ``'matrix'`` (default): full Cartesian product T_list × P_list × φ_list.
        - ``'row'``: index-aligned tuples (T[i], P[i], φ[i]). All three lists must
          share the same length.

        Args:
            save_yaml (bool): Whether to dump the resulting dict to ``figs/idt_dict.yaml``, and the refused points
                to ``figs/idt_refused_points.yaml`` (written with an empty list when there are none).
            save_fig (bool): Whether to draw IDT(1000/T) plots.
            energy (str): Cantera reactor energy mode (``'on' / 'off' / 'off after ignition'``).
            max_idt (float, optional): Hard upper bound on simulation time, seconds; ``sensitivity.max_idt``
                (:attr:`max_idt`) when omitted.
            detections (dict, optional): Filled, when given, with each point's :class:`Detection` keyed by
                ``(r, φ, P, T)``. :meth:`simulate` passes it so that the nominal IDTs and their detections are
                set together.
            selection (dict, optional): Filled, when given, as :attr:`sa_selection`; passed by :meth:`simulate` only.

        Returns:
            dict: ``reactor_idt_dict[r][φ][P][T] = idt_seconds`` (or ``None`` on failure).

        Raises:
            RuntimeError: If the share of refused points is above ``sensitivity.max_idt_refusal_fraction``. The
                files are written first.
        """
        max_idt = self._horizon(max_idt)
        reactor_idt_dict, point_detections = self.detect_idt_for_all_reactors(save_fig=save_fig, energy=energy,
                                                                              max_idt=max_idt, selection=selection)
        for (r, phi, P, T), detection in point_detections.items():
            report_detection(detection, point=f'reactor {r}, T={T} K, P={P} bar, phi={phi}', max_idt=max_idt)
        if detections is not None:
            detections.update(point_detections)
        refused_points_path = None
        if save_yaml:
            os.makedirs(self.paths['figs'], exist_ok=True)
            save_yaml_file(os.path.join(self.paths['figs'], 'idt_dict.yaml'), reactor_idt_dict)
            refused_points_path = self.refused_points_path
            save_yaml_file(refused_points_path, self._describe_refused_points(point_detections))
        self._check_refused_share(point_detections, refused_points_path)
        return reactor_idt_dict

    def _describe_refused_points(self, detections: dict[tuple, Detection]) -> dict:
        """
        Return the content of ``idt_refused_points.yaml``: the number of points, of refused points, the limit in
        use, and per refused point its condition (T in K, P in bar, φ keyed as in the IDT dict) and its reason.
        If the solver stood still at a sample of any point, refused or not, ``stalled_points`` lists each such point
        with the number of its samples that were passed over; at a point that is not listed there was none.
        In the same way, ``second_tries`` lists each point whose run is a second try, with the absolute tolerance of it,
        and ``partial_ignitions`` each point that ran to a later end, with its runs.

        Args:
            detections (dict): The detection of every working point, keyed by ``(r, φ, P, T)``.
        """
        refused_points = [{'reactor': r, 'T': T, 'P': P, 'phi': phi,
                           'refusal_name': detection.refusal.name,
                           'refusal': detection.refusal.value,
                           'horizon_ended': detection.horizon_ended}
                          for (r, phi, P, T), detection in detections.items() if detection.refusal is not None]
        content = {'points': len(detections), 'refused': len(refused_points),
                   'max_idt_refusal_fraction': self.max_idt_refusal_fraction, 'refused_points': refused_points}
        stalled_points = [{'reactor': r, 'T': T, 'P': P, 'phi': phi, **describe_stall(detection)}
                          for (r, phi, P, T), detection in detections.items() if detection.passed_over]
        if stalled_points:
            content['stalled_points'] = stalled_points
        second_tries = [{'reactor': r, 'T': T, 'P': P, 'phi': phi, **describe_second_try(detection.second_try_atol)}
                        for (r, phi, P, T), detection in detections.items() if detection.second_try_atol is not None]
        if second_tries:
            content['second_tries'] = second_tries
        partial_ignitions = self._describe_partial_ignitions(detections)
        if partial_ignitions:
            content['partial_ignitions'] = partial_ignitions
        return content

    def _check_refused_share(self, detections: dict[tuple, Detection], refused_points_path: str | None) -> None:
        """
        Fail the simulation when the share of refused points is above :attr:`max_idt_refusal_fraction`.

        Args:
            detections (dict): The detection of every working point, keyed by ``(r, φ, P, T)``.
            refused_points_path (str | None): The file that lists the refused points, ``None`` if none was written.
        """
        refused = sum(detection.refusal is not None for detection in detections.values())
        if refused and refused / len(detections) > self.max_idt_refusal_fraction:
            listed = f' The refused points are listed in {refused_points_path}.' if refused_points_path else ''
            message = (f'No ignition was detected at {refused} of {len(detections)} IDT working points, above the limit '
                       f'of {self.max_idt_refusal_fraction} set by sensitivity.max_idt_refusal_fraction.{listed}')
            # The error stops T3, so t3.log has to say why before it is raised.
            (self.logger or py_logger).error(message)
            raise RuntimeError(message)

    def detect_idt_for_all_reactors(self,
                                    save_fig: bool = True,
                                    energy: str = 'on',
                                    max_idt: float | None = None,
                                    points: set | None = None,
                                    selection: dict | None = None,
                                    horizons: dict | None = None,
                                    radicals: dict | None = None,
                                    ) -> tuple[dict, dict]:
        """
        Simulate every working point, as :meth:`simulate_idt_for_all_reactors` does, without logging any
        detection: the caller reports. The brute-force SA worker uses this, since it reruns the whole grid once
        per perturbed parameter.

        Args:
            save_fig (bool): Whether to draw IDT(1000/T) plots.
            energy (str): Cantera reactor energy mode.
            max_idt (float, optional): Hard upper bound on simulation time, seconds; :attr:`max_idt` when omitted.
            points (set, optional): The ``(r, φ, P, T)`` keys to simulate; every working point when omitted. A
                point left out has no entry in either returned dict.
            selection (dict, optional): Filled, when given, as :attr:`sa_selection`.
            horizons (dict, optional): The end of the run, seconds, of each ``(r, φ, P, T)`` that does not run to
                ``max_idt``.
            radicals (dict, optional): The species to watch at each ``(r, φ, P, T)`` that it holds. At any other point
                the criterion chooses.

        Returns:
            tuple[dict, dict]: ``reactor_idt_dict[r][φ][P][T]`` (the IDT in seconds, or ``None``), and the
            :class:`Detection` of each point keyed by ``(r, φ, P, T)``, with φ keyed as in the IDT dict
            (``0`` when the reactor has no equivalence ratios).
        """
        max_idt = self._horizon(max_idt)
        infile = self.paths['cantera annotated']
        equivalence_ratios, concentration_combinations = self.get_concentration_combinations()
        reactor_idt_dict: dict = dict()
        detections: dict[tuple, Detection] = dict()
        for r, reactor in enumerate(self.rmg['reactors']):
            T_list, P_list = get_t_and_p_lists(reactor)
            mode = reactor.get('idt_mode', 'matrix')
            combinations = self._build_combinations(
                r=r,
                T_list=T_list,
                P_list=P_list,
                equivalence_ratios=equivalence_ratios,
                concentration_combinations=concentration_combinations,
                infile=infile,
                save_fig=save_fig,
                energy=energy,
                max_idt=max_idt,
                mode=mode,
            )
            idt_dict: dict = dict()
            for *args, end in combinations:
                (_, T, P, _, phi, *_) = args
                key_phi = phi if phi is not None else 0
                key = (r, key_phi, P, T)
                if points is not None and key not in points:
                    continue
                end = (horizons or dict()).get(key, end)
                idt, detection = self._detect_point(*args, end, selection=selection,
                                                    radical=(radicals or dict()).get(key))
                idt_dict.setdefault(key_phi, {}).setdefault(P, {})[T] = idt
                detections[key] = detection
            if len(T_list) >= 3 and save_fig:
                plot_idt_vs_temperature(idt_dict, figs_path=self.paths['figs'], reactor_index=r)
            reactor_idt_dict[r] = idt_dict
        return reactor_idt_dict, detections

    def _given_mixture(self) -> dict:
        """The amounts of the input, keyed by the Cantera species names."""
        return {self._get_mixture_species_label(spc['label']): spc['concentration']
                for spc in self.rmg['species'] if spc['concentration']}

    def _build_combinations(self,
                            r: int,
                            T_list: list[float],
                            P_list: list[float],
                            equivalence_ratios: list[float] | None,
                            concentration_combinations: list[dict] | None,
                            infile: str,
                            save_fig: bool,
                            energy: str,
                            max_idt: float,
                            mode: str,
                            ) -> list[tuple]:
        """
        Expand T / P / φ into the list of working points to simulate. Without equivalence ratios, the mixture is
        that of the input amounts, keyed by the Cantera species names.
        """
        if equivalence_ratios is None or concentration_combinations is None:
            x = self._given_mixture()
            return [(r, T, P, x, None, infile, save_fig, energy, max_idt)
                    for T in T_list for P in P_list]

        if mode == 'row':
            n = len(equivalence_ratios)
            if not (len(T_list) == len(P_list) == n):
                raise ValueError(
                    f"Reactor {r} uses idt_mode='row' but T_list (len {len(T_list)}), "
                    f"P_list (len {len(P_list)}) and equivalence_ratios (len {n}) "
                    f"do not all share the same length.")
            return [(r, T_list[i], P_list[i], concentration_combinations[i],
                     equivalence_ratios[i], infile, save_fig, energy, max_idt)
                    for i in range(n)]

        # default: full cartesian
        return [(r, T, P, X, equivalence_ratios[idx], infile, save_fig, energy, max_idt)
                for T in T_list
                for P in P_list
                for idx, X in enumerate(concentration_combinations)]

    def simulate_idt_for_a_point(self,
                                 r: int,
                                 t: float,
                                 p: float,
                                 x: dict,
                                 phi: float | None,
                                 infile: str,
                                 save_fig: bool = True,
                                 energy: str = 'on',
                                 max_idt: float | None = None,
                                 apparatus: str | None = None,
                                 return_time_history: bool = False,
                                 ) -> float | ct.SolutionArray | None:
        """
        Simulate one reactor at fixed (T, P, X) and return its IDT in seconds.

        Every criterion integrates to ``max_idt``: the IDT is the argmax of a
        derivative, a global property of the trace, so no stop taken from a
        partial trace can know it has passed ignition. A point that does not
        ignite within ``max_idt`` returns ``None``, and its detection is
        reported once (see :func:`report_detection`).

        The optional ``apparatus`` and ``return_time_history`` arguments serve
        versioned experimental points. When omitted, this method follows the
        existing adapter/subclass reactor and global IDT-criterion behavior.
        With ``return_time_history=True`` the full trace is returned instead of
        an IDT, with the initial state prepended at ``t = 0``.

        ``max_idt`` defaults to ``sensitivity.max_idt`` (:attr:`max_idt`).
        """
        max_idt = self._horizon(max_idt)
        if return_time_history:
            # An experimental point: if its run fails, this point is refused, and T3 goes on with the next one.
            return self._integrate_point(t=t, p=p, x=x, infile=infile, energy=energy, max_idt=max_idt,
                                         apparatus=apparatus, prepend_initial_state=True, stops_t3=False)
        idt, detection = self._detect_point(r, t, p, x, phi, infile, save_fig, energy, max_idt, apparatus)
        report_detection(detection, point=f'reactor {r}, T={t} K, P={p} bar, phi={phi}', max_idt=max_idt)
        return idt

    def _run_with_second_try(self,
                             run: Callable[[float], Any],
                             point: str,
                             stops_t3: bool = True,
                             ) -> tuple[Any, float | None]:
        """
        Make a run at :attr:`atol`, with one second try if the solver stops with an error or stands still:
        :func:`t3.utils.cantera_network.run_with_second_try`.

        Args:
            run (Callable): Makes the whole run at the absolute tolerance that it is given.
            point (str): The condition, for the log and the error.
            stops_t3 (bool): Whether T3 stops if the second try fails. Else the log has a warning in place of the error.

        Returns:
            tuple[Any, float | None]: What ``run`` returned, and the tolerance of the second try, ``None`` if there was none.
        """
        return run_with_second_try(run, self.atol, point, stops_t3=stops_t3,
                                   logger=None if self.is_sa_worker else self.logger or py_logger)

    def _integrate_point(self,
                         t: float,
                         p: float,
                         x: dict,
                         infile: str,
                         energy: str = 'on',
                         max_idt: float | None = None,
                         apparatus: str | None = None,
                         prepend_initial_state: bool = False,
                         point: str | None = None,
                         stops_t3: bool = True,
                         ) -> ct.SolutionArray:
        """
        Integrate one reactor at fixed (T, P, X) to ``max_idt`` and return the trace. If it is that of a second try
        (:meth:`_run_with_second_try`), ``meta`` of the trace has its tolerance as ``second_try_atol``; a slice of the trace has not.

        Args:
            t (float): Initial temperature, K.
            p (float): Initial pressure, bar.
            x (dict): Initial mole fractions keyed by Cantera species name.
            infile (str): The Cantera model.
            energy (str): Cantera reactor energy mode.
            max_idt (float, optional): The integration horizon, seconds; must be finite. :attr:`max_idt` when
                omitted.
            apparatus (str, optional): The experimental apparatus, see :meth:`_create_experimental_reactor`.
            prepend_initial_state (bool): Whether to prepend the exact initial state at ``t = 0``, as
                versioned extrapolated criteria need for their baseline.
            point (str, optional): The working point, for the log and the error of a second try; T and P when omitted.
            stops_t3 (bool): Whether T3 stops if the second try fails, see :meth:`_run_with_second_try`.
        """
        max_idt = self._horizon(max_idt)
        if not math.isfinite(max_idt):
            raise ValueError(f'max_idt must be a finite integration horizon, got {max_idt!r}')

        def run(atol: float) -> ct.SolutionArray:
            model = load_model(infile)
            model.TPX = t, p * 1e5, x
            reactor = self._create_experimental_reactor(model, apparatus, energy)
            net = ct.ReactorNet([reactor])
            net.atol, net.rtol = atol, self.rtol
            net.atol_sensitivity, net.rtol_sensitivity = self.sa_atol, self.sa_rtol
            time_history = ct.SolutionArray(model, extra='t')
            if prepend_initial_state:
                time_history.append(reactor.thermo.state, t=0.0)
            t_, step_times = 0.0, list()
            while t_ < max_idt:
                with solver_step():
                    t_ = net.step()
                time_history.append(reactor.thermo.state, t=t_)
                step_times.append(t_)
                check_run_moves(step_times, reactor.T, reactor.thermo.P)
            return time_history

        time_history, second_try_atol = self._run_with_second_try(run, point or f'T={t} K, P={p} bar', stops_t3)
        time_history.meta = describe_second_try(second_try_atol)
        return time_history

    def _detect_point(self,
                      r: int,
                      t: float,
                      p: float,
                      x: dict,
                      phi: float | None,
                      infile: str,
                      save_fig: bool = True,
                      energy: str = 'on',
                      max_idt: float | None = None,
                      apparatus: str | None = None,
                      selection: dict | None = None,
                      radical: str | None = None,
                      ) -> tuple[float | None, Detection]:
        """
        Integrate one working point and run the shared detection on its trace, logging no detection. If the run ended
        with under :data:`PARTIAL_REACTION` of the full reaction, the point runs again to later ends
        (:meth:`_run_longer`).

        Takes the arguments of :meth:`simulate_idt_for_a_point`, in the order of a
        :meth:`_build_combinations` tuple. When ``selection`` is given and the point ignited, the point's
        :meth:`_rank_parameters_by_rop` is stored in it under ``(r, φ, P, T)``, while the trace exists. It and the
        figure are of the run whose time is taken. When ``radical`` is given, the runs of the point watch this species.

        Returns:
            tuple[float | None, Detection]: The IDT in seconds (``None`` when refused) and the detection.
        """
        fig_name = (f'R{r}_{phi}_{p:.2f}_bar_{t:.2f}_K.png'
                    if phi is not None else f'R{r}_{p:.2f}_bar_{t:.2f}_K.png')
        run = partial(self._run_and_detect, t, p, x, infile, energy, apparatus,
                      f'reactor {r}, T={t} K, P={p} bar, phi={phi}', radical=radical)
        first_end = self._horizon(max_idt)
        time_history, idt, detection = run(first_end, fig_name=fig_name if save_fig else None)
        if detection.part_of_full_reaction is not None and detection.part_of_full_reaction < PARTIAL_REACTION:
            time_history, idt, detection = self._run_longer(run, first_end, time_history, idt, detection)
            if save_fig and detection.max_idt is not None:  # Another run than the one in the figure.
                detect_idt(time_history=time_history, radical_label=detection.watched, criterion=self.idt_criterion,
                           figs_path=self.paths['figs'], fig_name=fig_name)
        if selection is not None and detection.index is not None:
            selection[(r, phi if phi is not None else 0, p, t)] = \
                self._rank_parameters_by_rop(time_history, detection.index)
        return idt, detection

    def _run_and_detect(self,
                        t: float,
                        p: float,
                        x: dict,
                        infile: str,
                        energy: str,
                        apparatus: str | None,
                        point: str,
                        max_idt: float,
                        fig_name: str | None = None,
                        stops_t3: bool = True,
                        radical: str | None = None,
                        ) -> tuple[ct.SolutionArray, float | None, Detection]:
        """
        Make one run of a working point, for :meth:`_detect_point`.

        Args:
            t (float): Initial temperature, K.
            p (float): Initial pressure, bar.
            x (dict): Initial mole fractions keyed by Cantera species name.
            infile (str): The Cantera model.
            energy (str): Cantera reactor energy mode. Only with ``'on'`` is there a part of full reaction.
            apparatus (str | None): The experimental apparatus, see :meth:`_create_experimental_reactor`.
            point (str): The working point, for the log and the error of a second try.
            max_idt (float): The end of the run, seconds.
            fig_name (str, optional): The file name of the figure; no figure when omitted.
            stops_t3 (bool): Whether T3 stops if the second try fails, see :meth:`_run_with_second_try`.
            radical (str, optional): The species to watch. When omitted, the criterion chooses it on the trace.

        Returns:
            tuple[ct.SolutionArray, float | None, Detection]: The trace, the IDT in seconds (``None`` when refused), and
            the detection. That of an ignition has the part of full reaction, but not in a brute-force SA worker.
        """
        time_history = self._integrate_point(t=t, p=p, x=x, infile=infile, energy=energy, max_idt=max_idt,
                                             apparatus=apparatus, point=point, stops_t3=stops_t3)
        idt, detection = detect_idt(time_history=time_history,
                                    radical_label=radical or self._select_idt_radical(time_history),
                                    criterion=self.idt_criterion,
                                    figs_path=self.paths['figs'],
                                    fig_name=fig_name,
                                    )
        detection = replace(detection, second_try_atol=time_history.meta.get('second_try_atol'))
        if detection.index is not None and energy == 'on' and not self.is_sa_worker:
            highest_rise, part = self._part_of_full_reaction(time_history, t, p, x, infile, apparatus)
            detection = replace(detection, highest_rise=highest_rise, part_of_full_reaction=part)
        return time_history, idt, detection

    def _part_of_full_reaction(self,
                               time_history: ct.SolutionArray,
                               t: float,
                               p: float,
                               x: dict,
                               infile: str,
                               apparatus: str | None = None,
                               ) -> tuple[float, float | None]:
        """
        Return how hot a run got, K above its start, and what part this is of the rise at full reaction. That is the
        chemical equilibrium of the starting mixture at what the reactor of the run holds constant: the enthalpy and the
        pressure, or the internal energy and the volume.

        The part is ``None``, with one info line, if Cantera does not find the equilibrium or if it is not above the
        start.

        Args:
            time_history (ct.SolutionArray): The trace.
            t (float): Initial temperature, K.
            p (float): Initial pressure, bar.
            x (dict): Initial mole fractions keyed by Cantera species name.
            infile (str): The Cantera model.
            apparatus (str, optional): The experimental apparatus, see :meth:`_create_experimental_reactor`.
        """
        highest_rise = float(np.max(time_history.T)) - t
        model = load_model(infile)
        model.TPX = t, p * 1e5, x
        # By the reactor itself, since a child class can have another one. Cantera's name of each type that holds the
        # pressure says so.
        held = 'HP' if 'ConstPressure' in self._create_experimental_reactor(model, apparatus).type else 'UV'
        try:
            model.equilibrate(held)
            full_rise = model.T - t
            why = f'the equilibrium is {full_rise:g} K from the start'
        except ct.CanteraError as e:
            full_rise, why = 0.0, f'Cantera did not find the equilibrium: {" ".join(str(e).replace("*", " ").split())}'
        if not full_rise > 0:
            py_logger.info(f'The part of full reaction at T={t} K, P={p} bar is not known, since {why}')
            return highest_rise, None
        return highest_rise, highest_rise / full_rise

    def _run_longer(self,
                    run: Callable[[float], tuple[ct.SolutionArray, float | None, Detection]],
                    first_end: float,
                    time_history: ct.SolutionArray,
                    idt: float,
                    detection: Detection,
                    ) -> tuple[ct.SolutionArray, float, Detection]:
        """
        Look whether the ignition time of a point depends on the end of the run, if its first run ended with under
        :data:`PARTIAL_REACTION` of the full reaction. The time can be that of the first of two stages, or the right one
        of a mixture that gives its heat slowly, e.g. in much nitrogen.

        The point runs again to later ends, at most :data:`MAX_LONGER_RUNS` times. If such a run gives the time that is
        held, by the same species, the search ends. If it gives another time, or that of another species, which
        ``max_radical_dt`` can choose in it, that one is held, and the search ends if this run reached
        :data:`PARTIAL_REACTION`. A run that the detection refuses, or whose solver stops or stands still in two tries,
        changes nothing: there is a time already, so it does not end T3. If no run ends the search, the time can depend
        on the end of the run.

        A time that stays does not depend on the end of the run. This alone does not make it that of an ignition. The
        detection of each run looks whether its time lies on its temperature rise.

        Args:
            run (Callable): Makes a run of the point to the end that it is given, see :meth:`_run_and_detect`.
            first_end (float): The end of the first run, seconds.
            time_history (ct.SolutionArray): The trace of the first run.
            idt (float): The ignition time of the first run, seconds.
            detection (Detection): The detection of the first run.

        Returns:
            tuple[ct.SolutionArray, float, Detection]: The trace, the ignition time and the detection of the run whose
            time is taken. The detection has all runs, and what they show of the time.
        """
        runs = [{'max_idt': first_end, 'idt': idt, 'part_of_full_reaction': detection.part_of_full_reaction}]
        independent_of_end = False
        for i in range(1, MAX_LONGER_RUNS + 1):
            end = first_end * LONGER_RUN_FACTOR ** i
            try:
                longer_history, longer_idt, longer = run(end, stops_t3=False)
            except SolverStoppedError:
                (self.logger or py_logger).info(f'This was a longer run, to {end:g} s, of a point that has an ignition '
                                                f'time already, so T3 goes on.')
                runs.append({'max_idt': end, 'idt': None, 'part_of_full_reaction': None, 'solver_stopped': True})
                continue
            part = longer.part_of_full_reaction
            runs.append({'max_idt': end, 'idt': longer_idt, 'part_of_full_reaction': part})
            if longer_idt is None:
                continue
            if longer.watched == detection.watched and abs(longer_idt - idt) <= LONGER_RUN_AGREES * idt:
                independent_of_end = True
                break
            time_history, idt, detection = longer_history, longer_idt, replace(longer, max_idt=end)
            if part is not None and part >= PARTIAL_REACTION:
                independent_of_end = True
                break
        return time_history, idt, replace(detection, runs=tuple(runs), independent_of_end=independent_of_end)

    def _rank_parameters_by_rop(self, time_history: ct.SolutionArray, index: int) -> dict[str, list[int]]:
        """
        Return the parameters that carry the most flux at one sample of a trace, the largest first.

        Reactions rank by ``|net rate of progress|``. Species rank by its sum over the reactions that hold them as a
        reactant or a product, each reaction counted once whatever the stoichiometry; a third-body collider is
        neither. On a tie the lower index wins. Each list is cut at the kind's ``idt_sa_top_rop`` value.

        Args:
            time_history (ct.SolutionArray): The trace.
            index (int): The sample, the ignition one (:attr:`Detection.index`).

        Returns:
            dict[str, list[int]]: The species indices under ``'thermo'``, the reaction indices under ``'kinetics'``.
        """
        reaction_flux = np.abs(time_history[index].net_rates_of_progress)
        species_flux = np.zeros(self.num_ct_species)
        for flux, reaction in zip(reaction_flux, self.model.reactions()):
            for label in set(reaction.reactants) | set(reaction.products):
                species_flux[self.spc_identifier_lookup[label]] += flux
        return {token: np.argsort(-flux, kind='stable')[:self.idt_sa_top_rop[token]].tolist()
                for token, flux in (('thermo', species_flux), ('kinetics', reaction_flux))}

    def _create_reactor(self, model: ct.Solution, energy: str = 'on'):
        """Create the Cantera reactor for IDT simulation. Subclasses override this."""
        return ct.IdealGasReactor(model, energy=energy, clone=False)

    def _create_experimental_reactor(self,
                                     model: ct.Solution,
                                     apparatus: str | None,
                                     energy: str = 'on'):
        """Create the requested experimental reactor, or preserve adapter defaults."""
        apparatus = getattr(apparatus, 'value', apparatus)
        if apparatus is None:
            return self._create_reactor(model, energy)
        if apparatus == 'shock tube':
            return ct.IdealGasReactor(model, energy=energy, clone=False)
        if apparatus == 'rapid compression machine':
            return ct.IdealGasConstPressureReactor(model, energy=energy, clone=False)
        raise ValueError(f'Unknown experimental apparatus: {apparatus!r}')

    def determine_radical_label(self) -> str | None:
        """
        Pick a radical species label used for IDT detection at init time.

        - ``max_dOHdt`` (default): prefer OH, fall back to H if OH is
          absent from the mechanism.
        - ``max_dTdt``: not radical-based, returns None.
        - ``max_radical_dt``: returns the same OH/H fallback as a safety
          net; the actual per-simulation selection of the
          highest-peak-concentration radical (among non-inert species
          with ≤3 heavy atoms) happens later in :meth:`_find_best_radical`.
        """
        if self.idt_criterion == 'max_dTdt':
            return None
        h, oh = None, None
        for i, species in enumerate(self.species_names_without_indices):
            if species.lower() == 'oh':
                oh = self.model.species()[i].name
            if species.lower() == 'h':
                h = self.model.species()[i].name
            if oh is not None:
                break
        if self.idt_criterion == 'max_dOHdt':
            return oh or h
        # max_radical_dt: defer to simulation-time selection, but set a default fallback
        return oh or h

    def _select_idt_radical(self, time_history: ct.SolutionArray) -> str | None:
        """
        Return the species the IDT criterion watches on this trace.

        - ``max_dTdt``: ``None`` (not radical-based).
        - ``max_dOHdt``: the init-time label from :meth:`determine_radical_label`.
        - ``max_radical_dt``: the species :meth:`_find_best_radical` selects on
          ``time_history``, falling back to the init-time label if it selects none.

        The production path (:meth:`simulate_idt_for_a_point`) and the
        forward SA path (:meth:`_simulate_idt_forward_sa`) both call this,
        so they hand the shared detection the same species.

        Args:
            time_history (ct.SolutionArray): The full trace.
        """
        if self.idt_criterion == 'max_dTdt':
            return None
        if self.idt_criterion == 'max_radical_dt':
            return self._find_best_radical(time_history) or self.radical_label
        return self.radical_label

    def _find_best_radical(self, time_history: ct.SolutionArray) -> str | None:
        """
        Return the species ``max_radical_dt`` watches on this trace, by the rule named R1.

        R1: among candidates that are non-inert and have at most 3 heavy atoms, keep
        those with an odd electron count (``Σ Z(element) × stoichiometry − charge``,
        see :func:`get_electron_count`) and return the one with the highest peak mole
        fraction. Returns ``None`` if no species survives the filter.

        What R1 is not:

        - **Not a spin test.** An odd electron count implies an open shell, but not
          the converse: atomic O and triplet CH2 have even electron counts and are
          excluded, though both are radicals. The filter keeps the oxidiser (O2, 16
          electrons) and closed-shell products out of the ranking; it does not test
          multiplicity.
        - **Not a new criterion.** ``max_dOHdt`` does not call this method.
        - **Not a heuristic to tune.** No weighting, no tie-break beyond peak mole
          fraction, no threshold constant.

        Measured limit: on the methane and heptane grids in T3's test data, R1 picks
        an OH species at every igniting point. On the ammonia grid the pick follows
        the mixture: ``NO`` at an equivalence ratio of 0.5, where NO outpeaks OH, and
        ``OH`` at 1.0. Where the pick is ``NO``, ``max_radical_dt`` and the default
        ``max_dOHdt`` report different delays (1500 K, 1 bar: 1.9026 ms against
        1.9034 ms).

        Args:
            time_history (ct.SolutionArray): The full trace.

        Raises:
            ValueError: If a candidate's composition holds an element label that
                :func:`get_atomic_number` cannot resolve.
        """
        best_label, best_peak = None, 0.0
        mole_fractions = time_history.X  # Read once: each X access copies the whole history.
        for label in self._radical_candidates():
            conc = np.asarray(mole_fractions[:, time_history.species_index(label)], dtype=np.float64)
            peak = float(np.max(conc))
            if peak > best_peak:
                best_peak = peak
                best_label = label
        if best_label is not None:
            py_logger.debug(f'Auto-selected IDT radical: {best_label} (peak conc: {best_peak:.2e})')
        return best_label

    def _radical_candidates(self) -> list[str]:
        """
        Return the species that rule R1 of :meth:`_find_best_radical` ranks, in the model's order: non-inert, at most
        3 heavy atoms, an odd electron count.
        """
        candidates = list()
        for i, spc in enumerate(self.model.species()):
            if i in self.inert_index_list:
                continue
            heavy = sum(v for el, v in spc.composition.items() if el not in ('H', 'He', 'Ar', 'Ne', 'Kr', 'Xe'))
            if heavy > 3:
                continue
            if get_electron_count(spc) % 2 == 0:
                continue
            candidates.append(spc.name)
        return candidates

    def _watchable_species(self) -> list[str]:
        """
        Return every species that :meth:`_select_idt_radical` can return, whatever the trace: none under ``max_dTdt``,
        the init-time label under ``max_dOHdt``, and the candidates of R1 with that label under ``max_radical_dt``.
        """
        if self.idt_criterion == 'max_dTdt':
            return list()
        labels = self._radical_candidates() if self.idt_criterion == 'max_radical_dt' else list()
        if self.radical_label is not None and self.radical_label not in labels:
            labels.append(self.radical_label)
        return labels

    def _prescan_radical(self,
                         infile: str,
                         T: float,
                         P: float,
                         X: dict,
                         energy: str = 'on',
                         max_idt: float | None = None,
                         ) -> str | None:
        """
        Run a quick simulation (no SA) at a single condition to identify the
        best radical for ``max_radical_dt``. Returns the radical label, or
        ``None`` if no suitable radical is found. ``max_idt`` defaults to
        :attr:`max_idt`, the horizon of the points the prescan stands for.
        The tolerance of a second try is kept in :attr:`prescan_second_try_atol`.
        """
        time_history = self._integrate_point(t=T, p=P, x=X, infile=infile, energy=energy, max_idt=max_idt,
                                             point=f'T={T} K, P={P} bar, in the run that picks the radical')
        self.prescan_second_try_atol = time_history.meta.get('second_try_atol')
        if len(time_history.t) < 2:
            return self.radical_label
        radical = self._find_best_radical(time_history)
        return radical or self.radical_label

    def get_cantera_species_label(self, rmg_label: str) -> str | None:
        """
        Look up the Cantera species name (which usually carries an ``(N)`` suffix) for an RMG label.
        A full Cantera name wins. ``None`` when no species matches, an :class:`AmbiguousSpeciesError` when several do.
        """
        matches = match_species_label(rmg_label, self.model.species_names)
        if len(matches) > 1:
            raise AmbiguousSpeciesError(f"Ambiguous species label '{rmg_label}' matches multiple model species: "
                                        f"{matches}. Use the full Cantera name including the index suffix.",
                                        label=rmg_label, matches=matches)
        return matches[0] if matches else None

    def _get_mixture_species_label(self, rmg_label: str) -> str:
        """Look up the Cantera name of a species that has an amount in the mixture; it must be in the model."""
        cantera_label = self.get_cantera_species_label(rmg_label)
        if cantera_label is None:
            raise ValueError(f"Species '{rmg_label}' not found in the Cantera model. "
                             f"Available species: {self.model.species_names}")
        return cantera_label

    def get_concentration_combinations(self) -> tuple[list[float] | None, list[dict] | None]:
        """
        Build the per-φ concentration dictionaries that drive each IDT simulation.

        Uses the new ``determine_concentrations_by_equivalence_ratios`` API which returns::

            {'equivalence_ratios': [φ1, φ2, ...],
             'concentrations': {<species_label>: [c_at_φ1, c_at_φ2, ...], ...}}

        Returns:
            (equivalence_ratios, concentration_combinations) — both ``None`` if no fuel
            with ``equivalence_ratios`` is declared. Each entry of
            ``concentration_combinations`` is a dict keyed by **Cantera** species name
            (with the ``(N)`` suffix) suitable for assigning to ``model.TPX``.

        Raises:
            ValueError: If two input entries with a role or an amount stand for one model species.
        """
        # Checked before the mixture is built: its columns are keyed by the label, so a repeated label is lost there.
        seen: set[str] = set()
        for spc in self.rmg['species']:
            if spc.get('role') is None and not spc.get('concentration'):
                continue
            label = spc['label']
            matches = match_species_label(label, self.model.species_names)
            key = matches[0] if len(matches) == 1 else label
            if key in seen:
                target = f" for the model species '{matches[0]}'" if len(matches) == 1 else ''
                raise ValueError(f"The input species label '{label}' gives a second input entry{target}. "
                                 f"A species may have only one input entry.")
            seen.add(key)
        objects = determine_concentrations_by_equivalence_ratios(species=self.rmg['species'])
        if objects is None:
            return None, None
        equivalence_ratios = objects['equivalence_ratios']
        per_species_columns = objects['concentrations']
        concentration_combinations: list[dict] = list()
        for i in range(len(equivalence_ratios)):
            concentration_dict: dict[str, float] = dict()
            for label, column in per_species_columns.items():
                if column[i]:
                    concentration_dict[self._get_mixture_species_label(label)] = column[i]
            # Inerts that are NOT in the role-driven mixture (e.g. trace bath gas) still
            # need to be included verbatim.
            role_labels = set(per_species_columns.keys())
            for spc in self.rmg['species']:
                if spc['label'] in role_labels:
                    continue
                if spc.get('role') is not None:
                    continue
                if spc.get('concentration'):
                    concentration_dict[self._get_mixture_species_label(spc['label'])] = spc['concentration']
            concentration_combinations.append(concentration_dict)
        return equivalence_ratios, concentration_combinations

    def get_sa_coefficients(self) -> dict | None:
        """
        Run the IDT sensitivity analysis. Dispatches to forward or brute-force based on
        ``self.idt_sa_method``; ``adjoint`` is a deprecated alias of ``forward`` and logs
        :data:`ADJOINT_DEPRECATION_WARNING`. Tuning knobs (``top_SA_species``, ``top_SA_reactions``,
        ``max_sa_workers``, and whether to dump YAML) are read from
        ``self.t3['sensitivity']`` — no kwargs.

        The full SA result is dumped to ``paths['SA IDT dict']`` and the pruned top-X result
        to ``paths['SA IDT dict top X']`` whenever ``save_yaml`` (from the sensitivity block,
        defaults to True) is truthy.
        """
        if self.idt_sa_method == 'adjoint':
            (self.logger or py_logger).warning(ADJOINT_DEPRECATION_WARNING)
        if self.idt_sa_method in ('forward', 'adjoint'):
            return self._get_sa_coefficients_forward()
        return self._get_sa_coefficients_brute_force()

    def _sa_opts(self) -> tuple[int, int, int, bool]:
        """Read the SA tuning knobs from ``self.t3['sensitivity']``."""
        sens = self.t3.get('sensitivity', {}) or {}
        return (int(sens.get('top_SA_species', 10)),
                int(sens.get('top_SA_reactions', 10)),
                int(sens.get('max_sa_workers', 24)),
                bool(sens.get('save_sa_yaml', True)))

    def _sa_executor(self, max_workers: int) -> cf.Executor:
        """Return what runs the brute-force tasks: a process pool, or this process if ``max_workers`` is 1."""
        if max_workers == 1:
            return _InProcessExecutor()
        try:
            return cf.ProcessPoolExecutor(max_workers=max_workers)
        except (OSError, NotImplementedError) as e:
            raise self._pool_error(max_workers, e) from e

    def _pool_error(self, max_workers: int, cause: Exception) -> RuntimeError:
        """Log that the process pool cannot be used, and return the error to raise: it stops T3, so t3.log says why."""
        message = (f'The brute-force IDT sensitivity analysis could not use a pool of {max_workers} worker processes: '
                   f'{cause!r}. Set sensitivity.max_sa_workers to 1 to run it without a pool.')
        (self.logger or py_logger).error(message)
        return RuntimeError(message)

    def _get_sa_coefficients_brute_force(self) -> dict | None:
        """
        Brute-force IDT sensitivity analysis: for every species enthalpy and every
        reaction rate coefficient, perturb the loaded mechanism in memory and re-run all working
        points in a worker process, or in this process if ``max_sa_workers`` is 1. Then
        collapse to ``dlnIDT / dX`` coefficients and keep only the top ``top_SA_*`` of each.
        With an ``idt_sa_top_rop_*`` key set, a parameter is re-run only at the points whose
        :attr:`sa_selection` holds it, and not at all if none does.
        Only :meth:`simulate` makes that selection, so it is called when a key is set and there is none,
        also when the ignition delays are already there.
        Under ``max_radical_dt``, all runs of a point watch the species that the nominal run chose there
        (:meth:`_held_radicals`).
        """
        top_SA_species, top_SA_reactions, max_workers, save_yaml = self._sa_opts()
        if self.logger is not None:
            where = f'using {max_workers} workers' if max_workers > 1 else 'in this process'
            self.logger.info(f'Running brute-force IDT SA {where}...')
        limited = any(top is not None for top in self.idt_sa_top_rop.values())
        selection_missing = limited and self.sa_selection is None
        if selection_missing and self.reactor_idt_dict:
            py_logger.warning('Brute-force IDT SA is limited by idt_sa_top_rop_reactions or idt_sa_top_rop_species, but '
                              'the ignition delays at hand did not come from simulate(), so no parameters were chosen. '
                              'T3 simulates the points again to choose them, and replaces these ignition delays.')
        if selection_missing or not self.reactor_idt_dict:
            self.simulate()

        # Adaptive perturbation: scale delta_h relative to |H298|
        delta_h = self.delta_h
        delta_k = self.delta_k
        if self.adaptive_perturbation:
            py_logger.info('Adaptive perturbation sizing enabled')

        sa_dict: dict[str, dict[str, dict]] = {'thermo': {'IDT': dict()}, 'kinetics': {'IDT': dict()}}
        # sa_refusals[token][index][(r, φ, P, T)] = (Refusal, horizon_ended), stored with sa_dict's entry.
        sa_refusals: dict[str, dict[int, dict]] = {'thermo': dict(), 'kinetics': dict()}
        sa_second_tries: dict[tuple, dict] = dict()  # WorkerResult.second_tries of each task that has any.
        tasks = ([('thermo', i) for i in range(self.num_ct_species)]
                 + [('kinetics', i) for i in range(self.num_ct_reactions)])
        task_points: dict[tuple, set] | None = None  # The points each task re-runs; None is all points for all tasks.
        if self.sa_selection is not None:
            task_points = dict()
            for point, chosen in self.sa_selection.items():
                for token, indices in chosen.items():
                    for index in indices:
                        task_points.setdefault((token, index), set()).add(point)
            tasks = [task for task in tasks if task in task_points]
        horizons = {point: detection.max_idt for point, detection in self.detections.items()
                    if detection.max_idt is not None}
        radicals = self._held_radicals()
        if self.idt_criterion == 'max_radical_dt' and not self.detections:
            (self.logger or py_logger).warning(
                'The ignition delay times do not come from simulate(), so it is not known which species max_radical_dt '
                'watched. In the brute-force IDT sensitivities each run chooses its own, and a step between two '
                'species can pass for a sensitivity.')
        os.makedirs(self.paths['SA'], exist_ok=True)

        total_tasks = len(tasks)
        succeeded, failed, retried, unperturbed = 0, 0, 0, 0
        # Actual perturbation magnitude applied per (kind, index) task, so the SA
        # normalization matches the perturbation even when it varies (adaptive
        # per-species sizing, or a halved delta on retry).
        task_deltas: dict[tuple, float] = dict()

        # The future of each task that was submitted, in the first and in the second pass: (task, delta_h, delta_k).
        future_to_task: dict[cf.Future, tuple] = dict()
        retry_future_to_task: dict[cf.Future, tuple] = dict()
        with self._sa_executor(max_workers) as executor, _cancel_on_error(future_to_task, retry_future_to_task):
            # Compute per-species adaptive delta_h if enabled
            adaptive_delta_h_map: dict[int, float] = dict()
            if self.adaptive_perturbation:
                for i in range(self.num_ct_species):
                    h298 = get_h298(self.model, i)
                    adaptive_delta_h_map[i] = max(delta_h, 0.001 * abs(h298))

            def _submit(task_, dh_, dk_):
                try:
                    return executor.submit(worker,
                                           task_,
                                           self.paths['cantera annotated'],
                                           self.t3,
                                           self.paths,
                                           self.rmg,
                                           self.logger,
                                           max_idt=self.max_idt,
                                           delta_h=dh_,
                                           delta_k=dk_,
                                           atol=self.atol,
                                           rtol=self.rtol,
                                           sa_atol=self.sa_atol,
                                           sa_rtol=self.sa_rtol,
                                           adapter_class=type(self),
                                           points=None if task_points is None else task_points[task_],
                                           horizons=horizons,
                                           radicals=radicals,
                                           )
                except (OSError, EOFError, RuntimeError) as e:  # Of the pool only: a task's own is in its future.
                    raise self._pool_error(max_workers, e) from e

            for task in tasks:
                kind, index = task
                task_delta_h = adaptive_delta_h_map.get(index, delta_h) if kind == 'thermo' else delta_h
                task_delta_k = delta_k
                future_to_task[_submit(task, task_delta_h, task_delta_k)] = (task, task_delta_h, task_delta_k)

            # First pass: collect results, defer retries so the pool stays saturated.
            to_retry: list[tuple] = list()
            for future in cf.as_completed(future_to_task):
                task, task_delta_h, task_delta_k = future_to_task[future]
                try:
                    result = future.result()
                    sa_dict[task[0]]['IDT'][task[1]] = result.idt
                    sa_refusals[task[0]][task[1]] = result.refusals
                    succeeded += 1
                    unperturbed += not result.perturbed
                    if result.second_tries:
                        sa_second_tries[task] = result.second_tries
                    task_deltas[task] = task_delta_h if task[0] == 'thermo' else task_delta_k
                except Exception as e:
                    py_logger.warning(f"Task {task} failed: {e}. Scheduling retry with halved perturbation.")
                    to_retry.append((task, task_delta_h, task_delta_k))

            # Second pass: re-submit all failures at once, then harvest as they complete.
            for task, task_delta_h, task_delta_k in to_retry:
                kind, _ = task
                retry_delta_h = task_delta_h / 2 if kind == 'thermo' else task_delta_h
                retry_delta_k = task_delta_k / 2 if kind == 'kinetics' else task_delta_k
                retry_future_to_task[_submit(task, retry_delta_h, retry_delta_k)] = (task, retry_delta_h, retry_delta_k)
                retried += 1

            for future in cf.as_completed(retry_future_to_task):
                task, retry_delta_h, retry_delta_k = retry_future_to_task[future]
                try:
                    result = future.result()
                    sa_dict[task[0]]['IDT'][task[1]] = result.idt
                    sa_refusals[task[0]][task[1]] = result.refusals
                    succeeded += 1
                    unperturbed += not result.perturbed
                    if result.second_tries:
                        sa_second_tries[task] = result.second_tries
                    task_deltas[task] = retry_delta_h if task[0] == 'thermo' else retry_delta_k
                except BrokenProcessPool as e2:
                    raise self._pool_error(max_workers, e2) from e2
                except Exception as e2:
                    failed += 1
                    if self.logger is not None:
                        self.logger.error(f"Task {task} permanently failed after retry:\n{e2}\n"
                                          f"{traceback.format_exc()}")

        if total_tasks > 0 and failed / total_tasks > SA_UNRELIABLE_FRACTION:
            py_logger.warning(f"SA results may be unreliable (>{SA_UNRELIABLE_FRACTION:.0%} failures: "
                              f"{failed}/{total_tasks} = {100 * failed / total_tasks:.1f}%)")

        dropped: dict = dict()
        idt_sa_dict_all = compute_idt_sa(reactor_idt_dict=self.reactor_idt_dict,
                                         perturbed_idt_dict=sa_dict,
                                         delta_h=delta_h,
                                         delta_k=delta_k,
                                         task_deltas=task_deltas,
                                         refusals=sa_refusals,
                                         dropped=dropped,
                                         task_points=task_points,
                                         )
        report = summarize_brute_force_sa(idt_sa_dict=idt_sa_dict_all,
                                          dropped=dropped,
                                          reactor_idt_dict=self.reactor_idt_dict,
                                          nominal_detections=self.detections,
                                          tasks={'total': total_tasks, 'returned': succeeded, 'failed': failed,
                                                 'retried': retried, 'unperturbed': unperturbed},
                                          max_idt=self.max_idt,
                                          selection=self.sa_selection,
                                          returned_tasks=set(task_deltas),
                                          num_parameters=self.num_ct_species + self.num_ct_reactions,
                                          )
        if self.sa_selection is not None:
            report['selection'] = self._describe_sa_selection()
        if radicals:
            report['idt_species'] = [{'reactor': r, 'phi': phi, 'P': P, 'T': T, 'species': species}
                                     for (r, phi, P, T), species in radicals.items()]
        partial_ignitions = self._describe_partial_ignitions(self.detections)
        if partial_ignitions:
            report['partial_ignitions'] = partial_ignitions
        if sa_second_tries:
            report['second_tries'] = self._describe_sa_second_tries(sa_second_tries)
            (self.logger or py_logger).warning(
                f"{report['second_tries']['runs']} runs of the brute-force IDT SA are second tries with atol = "
                f"{report['second_tries']['second_try_atol']:g}, since the solver stopped with an error or stood still "
                f"with atol = {self.atol:g}. "
                f"Their parameters: {', '.join(entry['parameter'] for entry in report['second_tries']['parameters'])}.")
        log_brute_force_sa_report(report)
        self.idt_sa_dict = get_top_sa_coefficients(idt_sa_dict=idt_sa_dict_all,
                                                   top_species=top_SA_species,
                                                   top_reactions=top_SA_reactions)
        if save_yaml:
            save_yaml_file(path=self.paths['SA IDT dict'], content=idt_sa_dict_all)
            save_yaml_file(path=self.paths['SA IDT dict top X'], content=self.idt_sa_dict)
            save_yaml_file(path=self.paths['SA IDT report'], content=report)
        return self.idt_sa_dict

    def _held_radicals(self) -> dict[tuple, str]:
        """
        Return the species that all runs of the brute-force SA watch at each point ``(r, φ, P, T)``: the one whose time
        the nominal run took there by ``max_radical_dt``. A changed parameter can move the highest peak to another
        species, and the step between the times of the two would pass for a sensitivity.

        A point that did not ignite has no entry. The dict is empty under another criterion, since that one watches the
        same quantity in each run, and if the ignition times did not come from :meth:`simulate`.
        """
        if self.idt_criterion != 'max_radical_dt':
            return dict()
        return {point: detection.watched for point, detection in self.detections.items() if detection.index is not None}

    def _describe_sa_selection(self) -> dict:
        """
        Return the report's ``selection`` block: both key values, and per ignited point the chosen reactions and
        species, the largest rate of progress first, or ``'all'`` for a kind that is not restricted.
        """
        top_species, top_reactions = self.idt_sa_top_rop['thermo'], self.idt_sa_top_rop['kinetics']
        points = list()
        for (r, phi, p, t), chosen in self.sa_selection.items():
            points.append({'reactor': r, 'phi': phi, 'P': p, 'T': t,
                           'reactions': 'all' if top_reactions is None else
                           [{'index': i, 'equation': self.model.reaction(i).equation} for i in chosen['kinetics']],
                           'species': 'all' if top_species is None else
                           [{'index': i, 'name': self.model.species(i).name} for i in chosen['thermo']]})
        return {'idt_sa_top_rop_reactions': top_reactions, 'idt_sa_top_rop_species': top_species, 'points': points}

    def _describe_sa_second_tries(self, second_tries: dict[tuple, dict]) -> dict:
        """
        Return the report's ``second_tries`` block: the number of runs that are second tries, their absolute tolerance, and the
        changed parameter of each one with the number of its runs.

        Args:
            second_tries (dict): :attr:`WorkerResult.second_tries` of each task ``(token, index)`` that has any.
        """
        parameters = [{'kind': token, 'index': index,
                       'parameter': self.model.species(index).name if token == 'thermo' else self.model.reaction(index).equation,
                       'runs': len(second_tries[(token, index)])} for token, index in sorted(second_tries)]
        (atol,) = {atol for tries in second_tries.values() for atol in tries.values()}  # All tasks have the same first tolerance.
        return {'runs': sum(entry['runs'] for entry in parameters), 'second_try_atol': atol, 'parameters': parameters}

    def _simulate_idt_forward_sa(self,
                                 r: int,
                                 t: float,
                                 p: float,
                                 x: dict,
                                 phi: float | None,
                                 infile: str,
                                 energy: str = 'on',
                                 max_idt: float | None = None,
                                 sa_observable: str | None = None,
                                 ) -> tuple[float | None, dict, dict, Detection]:
        """
        Run a single IDT simulation with Cantera's built-in forward sensitivity analysis, and turn the sensitivities of
        the observable at the ignition sample into those of the ignition delay.

        At the ignition a changed parameter p mostly moves the whole trace in time. To first order, then::

            d ln(IDT) / d p = -(d ln(observable) / d p) / (d ln(observable) / d ln(time))

        with both taken at the ignition sample, though the ignition time itself lies between the samples
        (:func:`_ignition_time`). The division is by the slope of the observable whose sensitivities were
        read, also where another species located the ignition. The conversion is exact only for a pure shift of the
        trace in time; T3's tests compare it with the delays of changed models. If the observable hardly changes at the
        ignition (:attr:`Detection.slope_is_unusable`), nothing is divided and the point gets no coefficient.

        Args:
            sa_observable: The species or ``'temperature'`` whose sensitivity is
                extracted at each time step. If ``None``, determined automatically
                from ``self.idt_criterion`` and ``self.radical_label``.
            max_idt: The integration horizon, seconds; :attr:`max_idt` when omitted, the
                horizon of the production path.

        The ignition sample is located by :func:`find_idt_index`, the same detection
        (with the same guards) that :func:`compute_idt` applies on the production path,
        so this path cannot report an ignition that the production path voids. Until the trace
        is complete, only the coefficients at the samples it can still select are kept, one row
        per watchable series (:class:`SteepestRiseRows`).

        If :meth:`simulate` has found the ignition of this point, the run ends before ``max_idt``: when it has reached
        that time, its steepest rise so far lies there, and the slope of the watched series has fallen below
        :attr:`idt_sa_end_slope` of the steepest one. The known time is needed, since a cool flame gives a rise of its own
        before the ignition. The ignition sample is then the steepest rise of the same series, and the guards, which need
        the rest of the trace, are not asked again: the point has passed them. The samples at which the solver stood
        still are counted in this run, up to its end. A point that the guards refused is not run: its detection says
        why, and names neither a second try nor samples that were passed over, since those are of the run without
        sensitivities.

        Returns:
            (idt, kinetics_sa, thermo_sa, detection) where kinetics_sa and thermo_sa are dicts
            mapping parameter index to the coefficient of the ignition delay, in the units of
            :func:`compute_idt_sa`: d ln(IDT) / d ln(k), and d ln(IDT) / dH with H in kJ/mol. detection is the
            :class:`Detection` of the point's trace. When any guard of :func:`find_idt_index`
            voids the point, returns ``(None, {}, {}, detection)``: no coefficient is reported,
            neither a real one nor a zero. With an unusable slope, returns ``(idt, {}, {}, detection)``.
            The caller gives both kinds of points no entry and reports why.

        Raises:
            RuntimeError: If Cantera cannot give a coefficient. Parameters count from 0, the reactions first and
                then the species; steps count from 0.
            SolverStalledError: If the run stands still, or crawls after the ignition, see :func:`check_solver_progress`.
            SolverStoppedError: If the solver stops with an error, and in the second try too, see :meth:`_run_with_second_try`.
        """
        max_idt = self._horizon(max_idt)
        known_idt, known = self._known_ignition(r, t, p, phi, energy, max_idt)
        if known is not None and known.refusal is not None:
            # There is no run with sensitivities, and a second try and passed samples are those of the run without them.
            return None, dict(), dict(), replace(known, passed_over=0, stall_was_steepest=False, second_try_atol=None)
        watches_temperature = self.idt_criterion == 'max_dTdt'
        watchable = self._watchable_species()
        series = 0 if known is None or watches_temperature else watchable.index(known.watched)
        point = f'reactor {r}, T={t} K, P={p} bar, phi={phi}'
        observable = self._forward_observable(sa_observable)
        run = partial(self._integrate_forward_sa, t, p, x, infile, energy, max_idt, observable, watchable, series,
                      known_idt)
        (time_history, rows, ended), second_try_atol = self._run_with_second_try(run, f'{point}, in the run with sensitivities')
        n_reactions, n_species = time_history.n_reactions, time_history.n_species

        radical = self._select_idt_radical(time_history)
        if ended:
            # The guards were passed by the run without sensitivities, but the stalls are those of this run, up to its end.
            trace = time_history.T if watches_temperature else time_history.X[:, time_history.species_index(watchable[series])]
            passed_over, stall_was_steepest = _find_stalls(time_history.t, trace)
            detection = replace(known, index=int(rows.indices[series]), passed_over=passed_over,
                                stall_was_steepest=stall_was_steepest)
        else:
            detection = find_idt_index(time_history, radical_label=radical, criterion=self.idt_criterion)
        detection = replace(detection, second_try_atol=second_try_atol)  # Of this run, whatever the known one had.
        if detection.index is None:
            return None, dict(), dict(), detection

        idt_idx = detection.index
        idt = _ignition_time(time_history, detection)
        values = time_history.T if observable == 'temperature' \
            else time_history.X[:, time_history.species_index(observable)]
        slope = log_slope(time_history.t, values, idt_idx)
        detection = replace(detection, observable_slope=slope)
        if ended:
            (self.logger or py_logger).info(f'Forward IDT SA at {point}: ignition at {idt:.6g} s, the run ended at '
                                            f'{time_history.t[-1]:.6g} s, {len(time_history.t) - 1 - idt_idx} steps after the ignition.')
        elif known is not None and abs(idt - known_idt) > KNOWN_IDT_AGREES * known_idt:
            (self.logger or py_logger).warning(
                f'Forward IDT SA at {point}: the steepest rise is at {idt:.6g} s, over {KNOWN_IDT_AGREES:.0%} from the ignition '
                f'time of the run without sensitivities, {known_idt:.6g} s. The run went to max_idt = {max_idt:g} s.')
        if detection.slope_is_unusable:
            return idt, dict(), dict(), detection

        sa_at_idt = rows.row(idt_idx) / -slope
        sa_at_idt[n_reactions:] *= 1e6  # Cantera's are per J/kmol, T3's per kJ/mol.
        kinetics_sa: dict[int, float] = dict()
        thermo_sa: dict[int, float] = dict()
        for j in range(n_reactions):
            if abs(sa_at_idt[j]) > 1e-20:
                kinetics_sa[j] = float(sa_at_idt[j])
        for j in range(n_species):
            if abs(sa_at_idt[n_reactions + j]) > 1e-20:
                thermo_sa[j] = float(sa_at_idt[n_reactions + j])

        return idt, kinetics_sa, thermo_sa, detection

    def _integrate_forward_sa(self,
                              t: float,
                              p: float,
                              x: dict,
                              infile: str,
                              energy: str,
                              max_idt: float,
                              obs_name: str,
                              watchable: list[str],
                              series: int,
                              known_idt: float | None,
                              atol: float,
                              ) -> tuple[ct.SolutionArray, SteepestRiseRows, bool]:
        """
        Integrate one point with sensitivities from its start, for :meth:`_simulate_idt_forward_sa`, which says when it ends.

        Args:
            t (float): Initial temperature, K.
            p (float): Initial pressure, bar.
            x (dict): Initial mole fractions keyed by Cantera species name.
            infile (str): The Cantera model.
            energy (str): Cantera reactor energy mode.
            max_idt (float): The integration horizon, seconds.
            obs_name (str): The species, or ``'temperature'``, whose sensitivities are read.
            watchable (list[str]): The species of the watched series; empty if the temperature is the one series.
            series (int): The series of the known ignition, by its place.
            known_idt (float | None): The known ignition time, seconds; ``None``: the run goes to ``max_idt``.
            atol (float): The absolute tolerance of this run.

        Returns:
            tuple[ct.SolutionArray, SteepestRiseRows, bool]: The trace, the coefficients at the steepest rise of each series, and
            whether the run ended after the known ignition.
        """
        model = load_model(infile)
        model.TPX = t, p * 1e5, x
        reactor = self._create_reactor(model, energy)
        net = ct.ReactorNet([reactor])
        net.atol, net.rtol = atol, self.rtol
        net.atol_sensitivity, net.rtol_sensitivity = self.sa_atol, self.sa_rtol

        n_reactions = len(model.reactions())
        n_species = len(model.species())

        # Register sensitivity parameters: all reactions and all species enthalpies
        for i in range(n_reactions):
            reactor.add_sensitivity_reaction(i)
        for i in range(n_species):
            reactor.add_sensitivity_species_enthalpy(i)

        time_history = ct.SolutionArray(model, extra='t')
        watches_temperature = self.idt_criterion == 'max_dTdt'
        watched_indices = [model.species_index(label) for label in watchable]
        rows = SteepestRiseRows(n_series=1 if watches_temperature else len(watched_indices))

        time_, step, times, temperatures = 0.0, 0, list(), list()
        while time_ < max_idt:
            with solver_step():
                time_ = net.step()
            times.append(time_)
            temperatures.append(reactor.T)
            time_history.append(reactor.thermo.state, t=time_)
            # Extract SA for the observable at this time step
            n_params = n_reactions + n_species
            sa_row = np.zeros(n_params)
            for j in range(n_params):
                try:
                    sa_row[j] = net.sensitivity(obs_name, j)
                except (ct.CanteraError, IndexError) as e:
                    raise RuntimeError(f'Could not read the sensitivity of {obs_name} to parameter {j} at step {step}, '
                                       f't = {time_:g} s: {e}') from e
            values = np.array([reactor.thermo.T]) if watches_temperature else reactor.thermo.X[watched_indices]
            rows.update(time_, values, sa_row)
            step += 1
            if known_idt is not None and time_ >= known_idt * (1 - KNOWN_IDT_REACHED) \
                    and abs(times[rows.indices[series]] - known_idt) <= KNOWN_IDT_AGREES * known_idt \
                    and rows.last_slope_share(series) < self.idt_sa_end_slope:
                return time_history, rows, True
            check_solver_progress(times, temperatures, reactor.thermo.P, self.sa_atol, end=max_idt, logger=self.logger)
        return time_history, rows, False

    def _known_ignition(self,
                        r: int,
                        t: float,
                        p: float,
                        phi: float | None,
                        energy: str,
                        max_idt: float,
                        ) -> tuple[float | None, Detection | None]:
        """
        Return the ignition time and the :class:`Detection` that :meth:`simulate` found for a point, for the end of the
        forward run with sensitivities. The time is ``None`` for a point that the detection refused.

        Both are ``None``, and the run goes to ``max_idt``, if :attr:`idt_sa_end_slope` is ``None``, if the ignition times
        did not come from :meth:`simulate`, or if it ran the point another way, e.g. to another end
        (:meth:`_point_horizon`).

        Args:
            r (int): The reactor index.
            t (float): Initial temperature, K.
            p (float): Initial pressure, bar.
            phi (float | None): The equivalence ratio, ``None`` if the reactor has none.
            energy (str): Cantera reactor energy mode; :meth:`simulate` has it on.
            max_idt (float): The integration horizon, seconds.
        """
        key_phi = phi if phi is not None else 0
        detection = self.detections.get((r, key_phi, p, t))
        if self.idt_sa_end_slope is None or detection is None or energy != 'on' \
                or max_idt != self._point_horizon((r, key_phi, p, t)):
            return None, None
        return self.reactor_idt_dict[r][key_phi][p][t], detection

    def _forward_observable(self, sa_observable: str | None) -> str:
        """
        Return the observable whose sensitivities the forward SA path extracts: ``sa_observable`` when given,
        else ``'temperature'`` under ``max_dTdt``, else the init-time radical label.

        Args:
            sa_observable (str | None): The observable a caller holds for the reactor, e.g. the prescan's pick.
        """
        if sa_observable is not None:
            return sa_observable
        if self.idt_criterion == 'max_dTdt':
            return 'temperature'
        return self.radical_label or 'temperature'

    def _get_sa_coefficients_forward(self) -> dict | None:
        """
        Run forward (Cantera built-in) IDT sensitivity analysis. A single simulation per
        condition gives the sensitivities of the observable at t=IDT, and :meth:`_simulate_idt_forward_sa`
        turns them into the coefficients of the ignition delay, in the units of the brute-force path.

        A working point where no ignition is detected (``_simulate_idt_forward_sa``
        returns ``None``) is skipped with one info log line: it gets no entry under its
        temperature, rather than an entry of zero coefficients. This matches the
        brute-force path, where :func:`compute_idt_sa` skips a point whose nominal IDT
        is ``None``. Stopping instead would void SA for every other point of the reactor
        because one point (typically a low temperature) did not ignite within the horizon.
        An igniting point where the observable changes too slowly to say how the ignition moves
        (:attr:`Detection.slope_is_unusable`) gets no entry either; one warning per reactor names
        these points and their slopes.

        One observable is held per reactor (under ``max_radical_dt``, the prescan's pick at
        the median point). A point whose own pick differs still locates its ignition by its own
        pick: its coefficients say how the trace of the held observable moves in time at another
        species' ignition time. Each such point logs
        one info line, and each reactor with any logs one warning carrying their count.
        The run report ``SA/sa_idt_report.yaml`` records each reactor's observable and what its
        coefficients are, each point's ``idt_species`` and, if it ignited, its ``observable_slope``,
        and the runs of a point that ran to a later end.

        Raises:
            RuntimeError: If there are igniting points, and none of them in any reactor has coefficients. The files in
                ``SA/`` are written before.
        """
        top_SA_species, top_SA_reactions, _, save_yaml = self._sa_opts()
        if self.logger is not None:
            self.logger.info(f'Running forward IDT SA using {type(self).__name__}, sensitivity atol = {self.sa_atol:g}...')
        if not self.reactor_idt_dict:
            self.simulate()

        infile = self.paths['cantera annotated']
        equivalence_ratios, concentration_combinations = self.get_concentration_combinations()

        idt_sa_dict: dict = {'thermo': {'IDT': dict()}, 'kinetics': {'IDT': dict()}}
        report: dict = {'method': 'forward', 'max_idt': self.max_idt, 'reactors': list()}

        for r, reactor in enumerate(self.rmg['reactors']):
            T_list, P_list = get_t_and_p_lists(reactor)
            mode = reactor.get('idt_mode', 'matrix')

            idt_sa_dict['thermo']['IDT'][r] = dict()
            idt_sa_dict['kinetics']['IDT'][r] = dict()

            # Build the working-point list through the shared expander so the
            # row-mode length guard and matrix/row logic match simulate().
            combinations = self._build_combinations(
                r=r,
                T_list=T_list,
                P_list=P_list,
                equivalence_ratios=equivalence_ratios,
                concentration_combinations=concentration_combinations,
                infile=infile,
                save_fig=False,
                energy='on',
                max_idt=self.max_idt,  # unpacked away below; each point gets max_idt explicitly
                mode=mode,
            )
            points = [(T, P, X, phi) for (_, T, P, X, phi, *_) in combinations]

            # For max_radical_dt, run a quick prescan simulation at the median
            # condition to identify the best radical before the SA loop.
            sa_observable, prescan_second_try = None, dict()
            if self.idt_criterion == 'max_radical_dt' and points:
                mid = len(points) // 2
                T_mid, P_mid, X_mid, phi_mid = points[mid]
                mid_key = (r, phi_mid if phi_mid is not None else 0, P_mid, T_mid)
                sa_observable = self._prescan_radical(infile=infile, T=T_mid, P=P_mid, X=X_mid,
                                                      max_idt=self._point_horizon(mid_key))
                py_logger.info(f'Forward SA: prescan selected radical "{sa_observable}" '
                               f'at T={T_mid} K, P={P_mid} bar')
                if self.prescan_second_try_atol is not None:
                    prescan_second_try = {'prescan_second_try_atol': self.prescan_second_try_atol}
            observable = self._forward_observable(sa_observable)
            reactor_report = {'reactor': r, 'observable': observable,
                              'coefficients': f'd ln(IDT) / d p, by conversion from {observable} at the ignition '
                                              f'sample',
                              'igniting': 0, 'mismatched': 0, **prescan_second_try, 'points': list()}
            report['reactors'].append(reactor_report)

            without_coefficients = list()
            for T, P, X, phi in points:
                key_phi = phi if phi is not None else 0
                nominal = self.detections.get((r, key_phi, P, T))
                partial_ignition = {'partial_ignition': describe_longer_runs(nominal)} \
                    if nominal is not None and nominal.runs else dict()
                end = self._point_horizon((r, key_phi, P, T))
                idt, kin_sa, thermo_sa, detection = self._simulate_idt_forward_sa(
                    r=r, t=T, p=P, x=X, phi=phi, infile=infile, max_idt=end,
                    sa_observable=sa_observable,
                )
                reactor_report['points'].append({'phi': key_phi, 'P': P, 'T': T, 'idt': idt,
                                                 'idt_species': detection.watched,
                                                 'refusal': None if detection.refusal is None else detection.refusal.value,
                                                 'horizon_ended': detection.horizon_ended,
                                                 **describe_stall(detection),
                                                 **describe_second_try(detection.second_try_atol),
                                                 **partial_ignition})
                if idt is None:
                    horizon = (f'; the trace ended while the mixture was still heating at max_idt = {end:g} s, '
                               f'raise sensitivity.max_idt' if detection.horizon_ended else '')
                    py_logger.info(f'Forward SA: no ignition detected for reactor {r} at T={T} K, '
                                   f'P={P} bar, phi={phi} ({describe_refusal(detection)}{horizon}); point skipped')
                    continue
                reactor_report['igniting'] += 1
                reactor_report['points'][-1]['observable_slope'] = detection.observable_slope
                if detection.watched is not None and detection.watched != observable:
                    reactor_report['mismatched'] += 1
                    py_logger.info(f'Forward SA, reactor {r}, T={T} K, P={P} bar, phi={phi}: ignition located by '
                                   f'{detection.watched}; how it moves in time is read from {observable} at that time.')
                if detection.slope_is_unusable:
                    without_coefficients.append(f'T={T} K, P={P} bar, phi={phi}: {detection.observable_slope:.3g}')
                    continue

                for token, sa_data in [('kinetics', kin_sa), ('thermo', thermo_sa)]:
                    sa_node = idt_sa_dict[token]['IDT'][r]
                    sa_node.setdefault(key_phi, {}).setdefault(P, {}).setdefault(T, {})
                    sa_node[key_phi][P][T].update(sa_data)
            if without_coefficients:
                (self.logger or py_logger).warning(
                    f"Forward SA, reactor {r}: no coefficients at {len(without_coefficients)} of "
                    f"{reactor_report['igniting']} igniting points, so T3 cannot tell what these ignition delays are "
                    f"sensitive to. {observable} does not show there how the ignition moves: d ln({observable}) / "
                    f"d ln(t) has to be a finite number with a size of at least {MIN_OBSERVABLE_SLOPE:g}. It is, at "
                    f"{'; '.join(without_coefficients)}.")
            if reactor_report['mismatched']:
                py_logger.warning(f"Forward SA, reactor {r}: at {reactor_report['mismatched']} of "
                                  f"{reactor_report['igniting']} igniting points the ignition was located by another "
                                  f"species than the held observable {observable}; their coefficients say how "
                                  f"{observable} moves in time at that species' ignition time (see the info lines"
                                  f"{' and SA/sa_idt_report.yaml' if save_yaml else ''}).")

        self.idt_sa_dict = get_top_sa_coefficients(idt_sa_dict=idt_sa_dict,
                                                   top_species=top_SA_species,
                                                   top_reactions=top_SA_reactions)
        if save_yaml:
            os.makedirs(self.paths['SA'], exist_ok=True)
            save_yaml_file(path=self.paths['SA IDT dict'], content=idt_sa_dict)
            save_yaml_file(path=self.paths['SA IDT dict top X'], content=self.idt_sa_dict)
            save_yaml_file(path=self.paths['SA IDT report'], content=report)
        n_igniting = sum(reactor_report['igniting'] for reactor_report in report['reactors'])
        if n_igniting and not any(idt_sa_dict['kinetics']['IDT'].values()):
            listed = f" Their slopes are listed in {self.paths['SA IDT report']}." if save_yaml else ''
            message = (f'The forward IDT SA gave no coefficients at any of the {n_igniting} igniting points, so T3 '
                       f'cannot pick what to calculate by the ignition delay. This does not mean that nothing is '
                       f'sensitive.{listed} Use sensitivity.idt_sa_method: brute_force, or another '
                       f'sensitivity.idt_criterion.')
            # The error stops T3, so t3.log has to say why before it is raised.
            (self.logger or py_logger).error(message)
            raise RuntimeError(message)
        return self.idt_sa_dict

    def _map_experimental_composition(self, composition) -> tuple[dict | None, str | None]:
        """Map SMILES mole fractions through T3 species identity to Cantera labels."""
        mapped: dict[str, float] = dict()
        for entry in composition:
            if entry.smiles in self.experimental_smiles_lookup:
                cantera_label = self.experimental_smiles_lookup[entry.smiles]
                if cantera_label is None:
                    return None, entry.smiles
                mapped[cantera_label] = mapped.get(cantera_label, 0.0) + entry.mole_fraction
                continue
            try:
                query = T3Species(label=entry.smiles, smiles=entry.smiles)
            except Exception:
                self.experimental_smiles_lookup[entry.smiles] = None
                return None, entry.smiles

            cantera_label, absent_label = None, None
            for species_dict in self.rmg.get('species', []):
                descriptor = next((key for key in ('smiles', 'inchi', 'adjlist') if species_dict.get(key)), None)
                if descriptor is None:
                    continue
                try:
                    candidate = T3Species(label=species_dict['label'],
                                          **{descriptor: species_dict[descriptor]})
                    is_match = query.mol.is_isomorphic(candidate.mol)
                except Exception:
                    continue
                if is_match:
                    # Outside the try: an ambiguous label is an error, not an unmappable species.
                    cantera_label = self.get_cantera_species_label(species_dict['label'])
                    if cantera_label is not None:
                        break
                    absent_label = species_dict['label']

            if cantera_label is None:
                self.experimental_smiles_advice[entry.smiles] = (
                    ' No species of the T3 input has this structure. Add it to the species of the T3 input.'
                    if absent_label is None else
                    f' The T3 input gives this structure the label {absent_label!r}, but the model has no species of '
                    f'that label.')
                self.experimental_smiles_lookup[entry.smiles] = None
                return None, entry.smiles
            self.experimental_smiles_lookup[entry.smiles] = cantera_label
            mapped[cantera_label] = mapped.get(cantera_label, 0.0) + entry.mole_fraction
        return mapped, None

    def _experimental_target_trace(self,
                                   time_history: ct.SolutionArray,
                                   target: str,
                                   ) -> tuple[np.ndarray | None, str | None]:
        """Return the exact requested target trace without any species proxy fallback."""
        target = getattr(target, 'value', target)
        if target == 'pressure':
            return np.asarray(time_history.P, dtype=np.float64), None
        if target == 'temperature':
            return np.asarray(time_history.T, dtype=np.float64), None
        species_label = self.get_cantera_species_label(target)
        if species_label is None:
            return None, target
        index = time_history.species_index(species_label)
        return np.asarray(time_history.X[:, index], dtype=np.float64), None

    def _simulate_rcm_volume_history(self, point, composition: dict, reactive: bool = True,
                                    sample_times=None) -> ct.SolutionArray:
        """
        Return the trace of :meth:`_integrate_rcm_volume_history`, with ``meta`` as in :meth:`_integrate_point` if it is that of a
        second try.
        """
        T = convert_temperature_to_kelvin(point.initial_temperature.value, point.initial_temperature.units)
        P = convert_pressure_to_bar(point.initial_pressure.value, point.initial_pressure.units)
        history, second_try_atol = self._run_with_second_try(
            partial(self._integrate_rcm_volume_history, point, composition, reactive, sample_times),
            f'T={T} K, P={P} bar, with a volume history{"" if reactive else ", in the run without chemistry"}',
            stops_t3=False)  # The point is refused then, and T3 goes on with the next one.
        history.meta = describe_second_try(second_try_atol)
        return history

    def _integrate_rcm_volume_history(self, point, composition: dict, reactive: bool, sample_times, atol: float) -> ct.SolutionArray:
        """Drive an RCM reactor through each linear-volume segment and a constant-volume tail.

        The time axis can start anywhere, also before zero. A reactive run whose solver stands still ends with an error
        (:func:`check_run_moves`); the reference runs go by advance(), whose steps Cantera limits.
        A unit-area wall has velocity minus the forward volume slope. Keeping each
        segment's slope constant until its boundary, then reinitializing CVODE,
        prevents internal integration steps from smearing slope discontinuities.
        Reactive runs record each adaptive integration step throughout the horizon.
        A step crossing a segment boundary is discarded and replayed from its
        starting state with advance(), stopping exactly at that boundary. Reference
        runs advance to the reactive sample times and the same segment boundaries,
        avoiding interpolation errors in the chemical-heating comparison.
        """
        times, volumes = (np.asarray(values, dtype=np.float64)
                          for values in point.volume_history.to_si())
        compression_time = point.volume_history.end_of_compression
        horizon = point.volume_history_horizon
        model = load_model(self.paths['cantera annotated'])
        model.TPX = (convert_temperature_to_kelvin(point.initial_temperature.value, point.initial_temperature.units),
                     convert_pressure_to_bar(point.initial_pressure.value, point.initial_pressure.units) * 1e5,
                     composition)
        reactor = ct.IdealGasReactor(model, energy='on', volume=volumes[0], clone=False)
        reactor.chemistry_enabled = reactive
        reservoir = ct.Reservoir(model, clone=False)
        wall = ct.Wall(reservoir, reactor, A=1.0, velocity=0.0)
        network = ct.ReactorNet([reactor])
        network.atol, network.rtol = atol, self.rtol
        network.initial_time = times[0]
        history = ct.SolutionArray(model, extra=['t', 'volume'])
        history.append(reactor.thermo.state, t=times[0], volume=reactor.volume)
        boundaries = np.unique(np.concatenate((times, [compression_time, horizon])))
        samples = (None if sample_times is None else
                   np.unique(np.concatenate((boundaries, np.asarray(sample_times, dtype=np.float64)))))
        step_times = list()
        for start, end in zip(boundaries, boundaries[1:]):
            segment = int(np.searchsorted(times, start, side='right') - 1)
            velocity = (-(volumes[segment + 1] - volumes[segment]) / (times[segment + 1] - times[segment])
                        if start < times[-1] else 0.0)
            wall.velocity = velocity
            network.max_time_step = (min(end - start, min(volumes[segment:segment + 2]) / (2.0 * abs(velocity)))
                                     if velocity else end - start)
            network.reinitialize()
            if samples is not None:
                first = np.searchsorted(samples, start, side='right')
                last = np.searchsorted(samples, end, side='right')
                for sample in samples[first:last]:
                    with solver_step():
                        network.advance(float(sample))
                    history.append(reactor.thermo.state, t=float(sample), volume=reactor.volume)
                continue
            while network.time < end:
                previous_time = network.time
                previous_state = reactor.thermo.state
                previous_volume = reactor.volume
                with solver_step():
                    sample = network.step()
                if sample > end:
                    reactor.thermo.state = previous_state
                    reactor.volume = previous_volume
                    reactor.syncState()
                    tolerance = 8.0 * np.spacing(max(abs(end), abs(previous_time)))
                    if end - previous_time <= tolerance:
                        reactor.volume -= velocity * (end - previous_time)
                        network.initial_time = float(end)
                    else:
                        network.initial_time = previous_time
                        with solver_step():
                            network.advance(float(end))
                    sample = end
                history.append(reactor.thermo.state, t=float(sample), volume=reactor.volume)
                step_times.append(float(sample))
                check_run_moves(step_times, reactor.T, reactor.thermo.P, start=float(times[0]))
        return history

    @staticmethod
    def _rcm_has_chemical_heating(times, trace, temperatures, reference_temperatures, criterion_type) -> bool:
        """Require at least 1 K of chemical heating at the defining target event.

        The chemistry-disabled run carries exactly the same mechanical compression
        and expansion. Its subtraction rejects pressure peaks caused solely by the
        wall rather than chemistry.
        Extrapolated criteria are checked at their slope peak, not at the earlier
        baseline intersection where chemical heating has not yet developed.
        """
        criterion_type = getattr(criterion_type, 'value', criterion_type)
        if len(times) < 3:
            return False
        if criterion_type == '1/2 max':
            event = compute_source_defined_idt(times, trace, criterion_type)
            if event is None:
                return False
            excess = float(np.interp(event, times, temperatures - reference_temperatures))
            return math.isfinite(excess) and excess > 1.0
        peak = int(np.argmax(_counting_gradient(times, trace) if criterion_type in
                             ('d/dt max', 'd/dt max extrapolated') else trace))
        excess = float(temperatures[peak] - reference_temperatures[peak])
        return math.isfinite(excess) and excess > 1.0

    def _compare_versioned_experiment(self, exp: dict) -> dict:
        """
        Validate and score version-1 experimental points independently.

        A compared point without a volume history whose run reached under :data:`PARTIAL_REACTION` of the full reaction
        gets a mark, ``partial_ignition``, and a warning. It does not run longer, and its time stays.
        """
        # Local import avoids schema -> simulate factory -> adapter import cycles.
        from t3.schema import ExperimentalIDTFile, ExperimentalIDTRefusalReason

        parsed = ExperimentalIDTFile.model_validate(exp)
        comparisons: list[dict] = list()
        log_errors: list[float] = list()
        refusals: dict[str, int] = dict()
        ambiguous_names: dict[str, list[str]] = dict()

        def refuse_ambiguous(error: AmbiguousSpeciesError, advice: str) -> None:
            """Refuse the current point for a name that several model species share, and log it."""
            reason = ExperimentalIDTRefusalReason.ambiguous_species.value
            detail = f'Several model species have the base name {error.label!r}: {error.matches}. {advice}'
            comparison['refusal'] = {'reason': reason, 'detail': detail}
            refusals[reason] = refusals.get(reason, 0) + 1
            comparisons.append(comparison)
            ambiguous_names[error.label] = error.matches
            py_logger.error(f'Experimental IDT point {len(comparisons)} is refused ({reason}). {detail}')

        for point, raw_point in zip(parsed.points, exp['points']):
            criterion = raw_point['ignition_definition']
            experimental_idt = convert_time_to_seconds(point.idt.value, point.idt.units)
            comparison = {
                'temperature': raw_point.get('temperature'),
                'pressure': raw_point.get('pressure'),
                'composition': raw_point['composition'],
                'apparatus': raw_point['apparatus'],
                'idt_exp': experimental_idt,
                'uncertainty': raw_point.get('uncertainty'),
                'idt_sim': None,
                'criterion': criterion,
                'source': raw_point['source'],
                'log10_error': None,
                'refusal': None,
            }
            if point.volume_history is not None:
                comparison.update({key: raw_point[key] for key in
                                   ('volume_history', 'initial_temperature', 'initial_pressure')})

            try:
                mapped_composition, unmapped_smiles = self._map_experimental_composition(point.composition)
            except AmbiguousSpeciesError as error:
                refuse_ambiguous(error, f'In the T3 input, change the label {error.label!r} of this composition '
                                        f'species to the one of these names that it stands for.')
                continue
            if unmapped_smiles is not None:
                reason = ExperimentalIDTRefusalReason.unmappable_species.value
                comparison['refusal'] = {
                    'reason': reason,
                    'detail': f'Could not map SMILES {unmapped_smiles!r} to a model species.'
                              f'{self.experimental_smiles_advice.get(unmapped_smiles, "")}',
                }
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            target = point.ignition_definition.target.value
            try:
                target_absent = (target not in ('pressure', 'temperature')
                                 and self.get_cantera_species_label(target) is None)
            except AmbiguousSpeciesError as error:
                refuse_ambiguous(error, 'An ignition target takes no index, so it cannot name one of them.')
                continue
            if target_absent:
                reason = ExperimentalIDTRefusalReason.target_species_absent.value
                comparison['refusal'] = {
                    'reason': reason,
                    'detail': f'Target species {target!r} is absent from the model.',
                }
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            try:
                if point.volume_history is not None:
                    time_history = self._simulate_rcm_volume_history(point, mapped_composition)
                    reference_history = self._simulate_rcm_volume_history(point, mapped_composition, reactive=False,
                                                                          sample_times=time_history.t)
                    run_meta = time_history.meta  # A slice of a trace has none.
                    comparison.update({**reference_history.meta, **run_meta})
                    post_compression = time_history.t >= point.volume_history.end_of_compression
                    time_history = time_history[post_compression]
                    reference_temperatures = reference_history.T[post_compression]
                    detection_times = time_history.t - point.volume_history.end_of_compression
                else:
                    temperature = convert_temperature_to_kelvin(point.temperature.value, point.temperature.units)
                    pressure = convert_pressure_to_bar(point.pressure.value, point.pressure.units)
                    end = max(self.max_idt, 10.0 * experimental_idt)
                    time_history = self.simulate_idt_for_a_point(
                        r=0,
                        t=temperature,
                        p=pressure,
                        x=mapped_composition,
                        phi=None,
                        infile=self.paths['cantera annotated'],
                        save_fig=False,
                        max_idt=end,
                        apparatus=point.apparatus,
                        return_time_history=True,
                    )
                    run_meta = time_history.meta
                    comparison.update(run_meta)
                    detection_times = time_history.t
                trace, _ = self._experimental_target_trace(time_history, target)
                passed_over, stall_was_steepest = _find_stalls(detection_times, trace)
                if passed_over:
                    comparison.update({'samples_passed_over': passed_over, 'stall_was_steepest': stall_was_steepest})
                simulated_idt = compute_source_defined_idt(
                    detection_times,
                    trace,
                    point.ignition_definition.type,
                )
            except (ct.CanteraError, IndexError, TypeError, ValueError) as error:
                if point.volume_history is not None:
                    reason = ExperimentalIDTRefusalReason.simulation_failed.value
                    comparison['refusal'] = {'reason': reason, 'detail': str(error)}
                    refusals[reason] = refusals.get(reason, 0) + 1
                    comparisons.append(comparison)
                    continue
                simulated_idt = None
                simulation_detail = str(error)
            else:
                simulation_detail = 'The target trace did not yield a positive finite ignition delay.'

            if (point.volume_history is not None
                    and (simulated_idt is None or simulated_idt <= 0
                         or not self._rcm_has_chemical_heating(detection_times, trace, time_history.T,
                                                              reference_temperatures,
                                                              point.ignition_definition.type))):
                reason = ExperimentalIDTRefusalReason.ignition_not_resolved.value
                comparison['refusal'] = {
                    'reason': reason,
                    'detail': 'no ignition within horizon: no chemically heated target event was resolved.',
                }
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            # The solver chooses the samples, and most of them are just after the ignition, so the end of a run is its last three
            # samples and not a share of them. Not so for the criterion 'max' without a volume history: at the flat end of a run
            # the noise of the solver decides where the maximum is, and with three samples a time far after the ignition could pass.
            end_is_three_samples = (point.volume_history is not None
                                    or point.ignition_definition.type.value != 'max')
            if (simulated_idt is not None
                    and not source_defined_idt_is_resolved(
                        detection_times,
                        trace,
                        point.ignition_definition.type,
                        target,
                        adaptive_sampling=end_is_three_samples,
                    )):
                reason = ExperimentalIDTRefusalReason.ignition_not_resolved.value
                comparison['refusal'] = {
                    'reason': reason,
                    'detail': 'The target event was not resolved before the integration horizon.',
                }
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            if simulated_idt is None or not math.isfinite(simulated_idt) or simulated_idt <= 0:
                reason = ExperimentalIDTRefusalReason.simulation_failed.value
                comparison['refusal'] = {'reason': reason, 'detail': simulation_detail}
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            # With a volume history, all of these are of the trace after the compression. The absolute tolerance is that
            # of the run, which is a tighter one if it was a second try.
            fault = find_event_fault(simulated_idt, detection_times, trace, time_history.T,
                                     point.ignition_definition.type, target,
                                     rtol=self.rtol, atol=run_meta.get('second_try_atol', self.atol))
            if fault is not None:
                reason = ExperimentalIDTRefusalReason.event_apart_from_heating.value
                comparison['refusal'] = {'reason': reason, 'detail': fault}
                refusals[reason] = refusals.get(reason, 0) + 1
                comparisons.append(comparison)
                continue

            if point.volume_history is None:  # With one, the compression heats the mixture too.
                highest_rise, part = self._part_of_full_reaction(
                    time_history, temperature, pressure, mapped_composition, self.paths['cantera annotated'],
                    point.apparatus)
                comparison.update({'highest_rise': highest_rise, 'part_of_full_reaction': part})
                if part is not None and part < PARTIAL_REACTION:
                    comparison['partial_ignition'] = True
                    (self.logger or py_logger).warning(
                        f'Experimental IDT point {len(comparisons) + 1} (T={temperature:g} K, P={pressure:g} bar): the '
                        f'run to {end:g} s ended with {part:.2g} of the temperature rise at full reaction, so the '
                        f'ignition in it could be the first of two stages. A larger sensitivity.max_idt would show it.')

            log_error = math.log10(simulated_idt / experimental_idt)
            comparison['idt_sim'] = simulated_idt
            comparison['log10_error'] = log_error
            log_errors.append(log_error)
            comparisons.append(comparison)

        if not parsed.points:
            py_logger.error('Experimental IDT comparison: no point compared, the file holds no point.')
        elif not log_errors:
            counts = ', '.join(f'{reason}: {count}' for reason, count in refusals.items())
            names = f' Ambiguous species names: {ambiguous_names}' if ambiguous_names else ''
            py_logger.error(f'Experimental IDT comparison: no point compared, all {len(parsed.points)} points are '
                            f'refused ({counts}).{names}')
        rmse_log = float(np.sqrt(np.mean(np.asarray(log_errors) ** 2))) if log_errors else None
        return {
            'version': parsed.version,
            'status': 'compared' if log_errors else 'no point compared',
            'n_points': len(parsed.points),
            'n_matched': len(log_errors),
            'n_refused': sum(refusals.values()),
            'refusals_by_reason': refusals,
            'rmse_log': rmse_log,
            'points': comparisons,
        }

    def compare_with_experiment(self, exp_data_path: str) -> dict:
        """
        Load experimental IDT data from a YAML file and compare with simulated values.

        A file without a ``version`` marker retains the legacy nearest-grid
        behavior and global criterion. Its format is::

            citation: "Author et al., Journal (Year)"
            data:
              - {T: 1000, P: 10, phi: 1.0, idt: 2.3e-3}
              - ...

        T is K, P is bar, and IDT is seconds. Version 1 instead simulates every
        point directly and validates this format::

            version: 1
            points:
              - temperature: {value: 1200, units: K}
                pressure: {value: 10, units: bar}
                composition:
                  - {smiles: C, mole_fraction: 0.095057}
                  - {smiles: "[O][O]", mole_fraction: 0.190114}
                  - {smiles: "N#N", mole_fraction: 0.714829}
                apparatus: shock tube
                ignition_definition: {target: temperature, type: d/dt max}
                idt: {value: 2.5, units: ms}
                uncertainty: {value: 0.2, units: ms}
                source: {doi: 10.0000/example, record: "Table 2, point 17"}

        Apparatus is ``shock tube`` (constant volume) or ``rapid compression
        machine`` (constant pressure post-compression state). Targets are
        pressure, temperature, OH, OH*, CH, or CH*, with no proxy substitution.
        Each trace is integrated for at least ``sensitivity.max_idt`` (one second
        by default) and at least ten times its measured delay, so long-delay
        source points are not silently cut at the horizon. A target event that has not peaked or
        settled by that horizon is returned as a typed refusal rather than a
        truncated IDT.
        ``1/2 max`` is the first crossing of half of the rise, from the first
        value of the target to its peak. ``d/dt max extrapolated`` intersects
        the maximum-slope tangent with the initial target value. See
        :func:`compute_source_defined_idt` for the numerical definition.

        Returns:
            A comparison dictionary. Legacy files retain all existing keys.
            Versioned files also report typed refusal counts and per-point
            criterion/source metadata, and a ``status``: ``compared``, or
            ``no point compared`` when no point was scored.
        """
        exp = read_yaml_file(exp_data_path)
        if 'version' in exp:
            return self._compare_versioned_experiment(exp)
        if not self.reactor_idt_dict:
            self.simulate()
        citation = exp.get('citation', 'unknown')
        points = exp.get('data', [])

        comparisons: list = list()
        log_errors: list = list()

        for pt in points:
            exp_T, exp_P = float(pt['T']), float(pt['P'])
            exp_phi = float(pt.get('phi', 0))
            exp_idt = float(pt['idt'])

            # Find nearest simulated point
            best_sim_idt = None
            best_dist = float('inf')
            for reactor_data in self.reactor_idt_dict.values():
                for phi, phi_data in reactor_data.items():
                    for P, p_data in phi_data.items():
                        for T, idt in p_data.items():
                            if idt is None:
                                continue
                            dist = ((T - exp_T) / exp_T) ** 2 + ((P - exp_P) / exp_P) ** 2
                            if exp_phi > 0:
                                dist += ((phi - exp_phi) / exp_phi) ** 2
                            if dist < best_dist:
                                best_dist = dist
                                best_sim_idt = idt

            if best_sim_idt is not None and exp_idt > 0 and best_sim_idt > 0:
                log_err = math.log10(best_sim_idt / exp_idt)
                log_errors.append(log_err)
                comparisons.append({
                    'T': exp_T, 'P': exp_P, 'phi': exp_phi,
                    'idt_exp': exp_idt, 'idt_sim': best_sim_idt,
                    'log10_error': log_err,
                })
            else:
                comparisons.append({
                    'T': exp_T, 'P': exp_P, 'phi': exp_phi,
                    'idt_exp': exp_idt, 'idt_sim': None,
                    'log10_error': None,
                })

        rmse_log = float(np.sqrt(np.mean(np.array(log_errors) ** 2))) if log_errors else None
        n_matched = len(log_errors)

        result = {
            'citation': citation,
            'n_points': len(points),
            'n_matched': n_matched,
            'rmse_log': rmse_log,
            'points': comparisons,
        }

        if rmse_log is not None:
            py_logger.info(f"Experimental comparison ({citation}): "
                           f"{n_matched}/{len(points)} points matched, "
                           f"RMSE(log10) = {rmse_log:.3f}")
        else:
            py_logger.error(f"Experimental comparison ({citation}): no matched points (0 of {len(points)}).")

        return result

    def get_idt_by_T(self) -> dict:
        """
        Return the IDT(T) curve already computed by ``simulate()``.
        Format: ``{'idt': [...], 'idt_index': [...]}`` with one entry per condition.
        """
        if not self.reactor_idt_dict:
            return {'idt': list(), 'idt_index': list()}
        idts: list[float] = list()
        for reactor_data in self.reactor_idt_dict.values():
            for phi_data in reactor_data.values():
                for p_data in phi_data.values():
                    for _, idt in p_data.items():
                        if idt is not None:
                            idts.append(idt)
        return {'idt': idts, 'idt_index': list(range(len(idts)))}


class _InProcessExecutor(cf.Executor):
    """Runs each task in this process when it is submitted, for a brute-force SA with one worker."""

    def submit(self, fn, /, *args, **kwargs) -> cf.Future:
        future = cf.Future()
        try:
            future.set_result(fn(*args, **kwargs))
        except Exception as e:
            future.set_exception(e)
        return future


@contextmanager
def _cancel_on_error(*submitted: dict[cf.Future, tuple]):
    """
    If anything leaves the block, also a ``SystemExit`` of a task or a Ctrl-C, cancel the tasks that no worker has yet,
    and let it go on. A pool runs all its tasks before it closes, so without this T3 would stop only after the last one.

    Args:
        submitted (dict): Dictionaries with the futures of the tasks as keys. The block fills them.
    """
    try:
        yield
    except BaseException:
        for futures in submitted:
            for future in futures:
                future.cancel()
        raise


def worker(task: tuple,
           model_path: str,
           t3: dict,
           paths: dict,
           rmg: dict,
           logger: Logger,
           max_idt: float = 1.0,
           delta_h: float = DELTA_H,
           delta_k: float = DELTA_K,
           atol: float = 1e-16,
           rtol: float = 1e-8,
           sa_atol: float | None = None,
           sa_rtol: float = 1e-4,
           adapter_class: type[CanteraIDT] = CanteraIDT,
           points: set | None = None,
           horizons: dict | None = None,
           radicals: dict | None = None,
           ) -> WorkerResult:
    """
    Worker function (must be picklable for ProcessPoolExecutor) that perturbs a single
    parameter in memory, in each model that its temporary ``adapter_class`` adapter loads, and
    returns the IDT dictionary for that perturbation with the refusal of every point
    the detection voided, as a :class:`WorkerResult`. It logs no detection: it reruns
    the whole grid once per parameter, and the parent tallies the refusals once per run.

    The integration tolerances are passed through so the perturbed run uses the same
    ``atol``/``rtol`` as the baseline run; otherwise the finite-difference SA
    ``(IDT_pert - IDT) / (IDT * delta)`` would be biased by differing integrator accuracy. Only a second try, after the
    solver stopped with an error or stood still, has a tighter ``atol``; ``second_tries`` of the result lists such
    points.

    ``adapter_class`` is the class of the adapter that submits the task, so that the perturbed
    run uses the same reactor type as the baseline run. It defaults to ``CanteraIDT`` and must
    be importable by its qualified name, to pickle.

    ``points`` holds the ``(r, φ, P, T)`` keys to rerun, the whole grid when ``None``.

    ``horizons`` maps such a key to the end of the point's run, seconds, where the time of the baseline is that of a run
    to another end than ``max_idt``. A perturbed run is made once, to this end, whatever part of the full reaction it
    reaches.

    ``radicals`` maps such a key to the species that the baseline watched there, see :meth:`CanteraIDT._held_radicals`.
    If this species gives no time in the perturbed run, the point is refused.
    """
    if not isinstance(task, tuple) or len(task) != 2:
        raise ValueError(f'Task must be a tuple of length 2, got: {task}')
    kind, index = task
    if kind == 'thermo':
        change = partial(perturb_enthalpy, species_index=index, delta_h=delta_h)
    elif kind == 'kinetics':
        change = partial(perturb_reaction_rate_coefficient, reaction_index=index, delta_k=delta_k)
    else:
        raise ValueError(f'Unknown task type {kind}')
    with no_thermo_report():  # The nominal run has reported on the thermo already.
        # Once on a model of its own, to see and log a form that cannot be changed.
        if not change(load_model(model_path), logger=logger):
            return WorkerResult(idt=dict(), refusals=dict(), perturbed=False)
        with changed_model(change):
            ct_idt_adapter = adapter_class(t3=t3, paths={**paths, 'cantera annotated': model_path}, rmg=rmg,
                                           logger=logger, atol=atol, rtol=rtol, sa_atol=sa_atol, sa_rtol=sa_rtol)
            ct_idt_adapter.is_sa_worker = True
            idt_dict, detections = ct_idt_adapter.detect_idt_for_all_reactors(save_fig=False, energy='on',
                                                                              max_idt=max_idt, points=points,
                                                                              horizons=horizons, radicals=radicals)
    refusals = {key: (detection.refusal, detection.horizon_ended)
                for key, detection in detections.items() if detection.refusal is not None}
    second_tries = {key: detection.second_try_atol for key, detection in detections.items()
                    if detection.second_try_atol is not None}
    return WorkerResult(idt=idt_dict, refusals=refusals, perturbed=True, second_tries=second_tries)


def get_atomic_number(label: str) -> int:
    """
    Return the atomic number an element label in a species composition stands for.

    Cantera's element table is asked first. Only a label Cantera rejects is read from
    ``NONSTANDARD_ELEMENT_ATOMIC_NUMBERS``; anything else it rejects raises rather than
    being guessed (a trailing ``i`` is not a safe isotope marker: ``Si`` is silicon).
    A label in ``AMBIGUOUS_ELEMENT_LABELS`` raises before Cantera is asked.

    Args:
        label (str): The element label, as in ``ct.Species.composition``.

    Raises:
        ValueError: If the label is ambiguous or cannot be resolved.
    """
    if label in AMBIGUOUS_ELEMENT_LABELS:
        raise ValueError(f'Element label {label!r} is ambiguous: Cantera reads it as nickel (Z = 28), while a '
                         f'mechanism may mean isotopic nitrogen (Z = 7). Cannot count electrons.')
    try:
        return ct.Element(label).atomic_number
    except ct.CanteraError:
        if label in NONSTANDARD_ELEMENT_ATOMIC_NUMBERS:
            return NONSTANDARD_ELEMENT_ATOMIC_NUMBERS[label]
        raise ValueError(f'Cannot resolve element label {label!r} to an atomic number: Cantera rejects it and '
                         f'NONSTANDARD_ELEMENT_ATOMIC_NUMBERS does not map it.') from None


def get_electron_count(species: ct.Species) -> int:
    """
    Return a species' electron count, ``Σ Z(element) × stoichiometry − charge``.

    Args:
        species (ct.Species): The species.

    Raises:
        ValueError: If an element label in its composition cannot be resolved
            (see :func:`get_atomic_number`).
    """
    electrons = sum(get_atomic_number(label) * count for label, count in species.composition.items())
    return round(electrons - species.charge)


def _find_stalls(times: np.ndarray, values: np.ndarray) -> tuple[int, bool]:
    """
    Return the number of samples at which the solver stood still, and whether one of them has a steeper rise of ``values`` than
    every sample that counts.

    Args:
        times (np.ndarray): The sample times, at least two.
        values (np.ndarray): The sampled quantity, one value per time.
    """
    stalled = ~counting_samples(times)
    if not stalled.any():
        return 0, False
    with np.errstate(divide='ignore', invalid='ignore'):
        slopes = np.diff(values) / np.diff(times)
    index = _steepest_rise_index(times, values)
    steepest = 0 if index is None else slopes[index]
    return int(np.count_nonzero(stalled)), bool(np.any(slopes[stalled[:-1]] > steepest))


def find_time_of_steepest_rise(times: np.ndarray, values: np.ndarray, index: int) -> float:
    """
    Return the time of the steepest rise of ``values``, between the samples too.

    The solver chooses other steps in each run, so the time of the steepest sample moves by up to a step from run to
    run. A brute-force sensitivity divides such a move by the small change of its parameter, and takes it for an effect.
    So the time is the vertex of a parabola through the slope of the steepest interval and those of up to
    :data:`SLOPES_BESIDE` intervals on each side. Each slope belongs to the middle of its interval. A slope at which the
    solver stood still is left out (:func:`t3.utils.cantera_network.slope_counts`). The time never leaves the range of
    the middles that are used. With under three slopes, or a parabola without a highest point, it is the middle of the
    steepest interval.

    Args:
        times (np.ndarray): The sample times.
        values (np.ndarray): The sampled quantity, one value per time.
        index (int): The sample at the start of the steepest interval, see :func:`_steepest_rise_index`.
    """
    first = max(index - SLOPES_BESIDE, 0)
    used = first + np.flatnonzero(counting_samples(times)[:-1][first:index + SLOPES_BESIDE + 1])
    middle = float(times[index] + times[index + 1]) / 2
    if len(used) < 3:
        return middle
    middles = (times[used] + times[used + 1]) / 2
    slopes = (values[used + 1] - values[used]) / (times[used + 1] - times[used])
    scale = middles[-1] - middles[0]
    curvature, slope, _ = np.polyfit((middles - middle) / scale, slopes / np.max(np.abs(slopes)), 2)
    if not curvature < 0:  # Also true if it is not a number.
        return middle
    return float(np.clip(middle - slope / (2 * curvature) * scale, middles[0], middles[-1]))


def _ignition_time(time_history: ct.SolutionArray, detection: Detection) -> float:
    """
    Return the ignition time of a trace, seconds: that of the steepest rise of the quantity that the detection watched.

    Args:
        time_history (ct.SolutionArray): The trace, with a ``t`` extra column.
        detection (Detection): The detection of an ignition on this trace.
    """
    watched = time_history.T if detection.watched is None \
        else time_history.X[:, time_history.species_index(detection.watched)]
    return find_time_of_steepest_rise(time_history.t, watched, detection.index)


def _counting_gradient(times: np.ndarray, values: np.ndarray) -> np.ndarray:
    """
    Return ``np.gradient`` of ``values`` over ``times``, and minus infinity at each sample at which the solver stood still.

    Args:
        times (np.ndarray): The sample times, at least two.
        values (np.ndarray): The sampled quantity, one value per time.
    """
    with np.errstate(divide='ignore', invalid='ignore'):
        slopes = np.gradient(values, times)
    return np.where(counting_samples(times), slopes, -np.inf)


def log_slope(times: np.ndarray, values: np.ndarray, index: int) -> float:
    """
    Return d ln(value) / d ln(time) at a sample. It is taken from the tangent there, by the samples on both sides
    (:func:`_counting_gradient`): the difference over the step to the next sample is off where the slope changes fast.

    Args:
        times (np.ndarray): The sample times, at least two.
        values (np.ndarray): The sampled quantity, one value per time.
        index (int): The sample.

    Returns:
        float: The slope. It is not a finite number if the value is zero, or if the solver stood still at the sample.
    """
    with np.errstate(divide='ignore', invalid='ignore'):
        return float(_counting_gradient(times, values)[index] * times[index] / np.float64(values[index]))


class SteepestRiseRows:
    """
    Follows several series sample by sample and keeps, for each, the coefficients read at its steepest rise so far, so
    that the coefficients of every other sample can go.

    The steepest rise is the one of :func:`_steepest_rise_index`: the slope between samples ``i`` and ``i + 1`` belongs
    to ``i``, the first maximum wins, a NaN wins over any number, and a slope at which the solver stood still does not count.
    Until there is a slope that counts, ``indices`` is 0 and ``rows`` is empty.

    Args:
        n_series (int): The number of series; with 0, nothing is kept.

    Attributes:
        indices (np.ndarray): For each series, the sample of its steepest rise so far.
        rows (dict[int, np.ndarray]): The coefficients at the samples in ``indices``, and at no other.
    """

    def __init__(self, n_series: int):
        self.indices: np.ndarray = np.zeros(n_series, dtype=int)
        self.rows: dict[int, np.ndarray] = dict()
        self._slopes: np.ndarray | None = None  # The steepest slope of each series so far.
        self._last_slopes: np.ndarray | None = None  # The last slope of each series that counts.
        # The last sample: its index, time, values and row.
        self._last: tuple[int, float, np.ndarray, np.ndarray] | None = None
        self._last_step = np.inf  # The time between the last sample and the one before it.

    def update(self, time: float, values: np.ndarray, row: np.ndarray) -> None:
        """
        Add one sample. The arrays are kept as they are, not copied, so the caller must not change them afterwards.

        Args:
            time (float): The time of the sample.
            values (np.ndarray): The value of each series.
            row (np.ndarray): The coefficients read at the sample.
        """
        if self._last is None:
            self._last = (0, time, values, row)
            return
        last_index, last_time, last_values, last_row = self._last
        self._last = (last_index + 1, time, values, row)
        last_step, self._last_step = self._last_step, time - last_time
        if not slope_counts(last_time, last_step, self._last_step):
            return
        slopes = (values - last_values) / self._last_step
        self._last_slopes = slopes
        if self._slopes is None:
            self._slopes = slopes
            steeper = np.ones(len(slopes), dtype=bool)
        else:
            steeper = (slopes > self._slopes) | (np.isnan(slopes) & ~np.isnan(self._slopes))
        if steeper.any():
            self._slopes = np.where(steeper, slopes, self._slopes)
            self.indices[steeper] = last_index
            self.rows[last_index] = last_row
            self.rows = {index: self.rows[index] for index in set(self.indices.tolist())}

    def last_slope_share(self, series: int) -> float:
        """
        Return the last slope of a series as a part of its steepest one: 1 while it still gets steeper, negative while the
        series falls, and infinite if it has not risen yet.

        Args:
            series (int): The series, by its place in the values.
        """
        if self._slopes is None or not self._slopes[series] > 0:
            return math.inf
        return float(self._last_slopes[series] / self._slopes[series])

    def row(self, index: int) -> np.ndarray:
        """
        Return the coefficients kept for a sample.

        Args:
            index (int): The sample.

        Raises:
            RuntimeError: If no series has its steepest rise there.
        """
        if index not in self.rows:
            raise RuntimeError(f'No row was kept for sample {index}; the kept samples are {sorted(self.rows)}.')
        return self.rows[index]


def _first_time_at_part_of_rise(times: np.ndarray, values: np.ndarray, part: float) -> float:
    """
    Return the first time at which a trace reaches a part of its rise, on the line between two samples.

    Args:
        times (np.ndarray): The sample times.
        values (np.ndarray): The sampled quantity, one value per time. It rises from the first value to the highest one.
        part (float): The part of the rise, from 0 to 1.
    """
    level = values[0] + part * (np.max(values) - values[0])
    upper = int(np.argmax(values >= level))
    if upper == 0:
        return float(times[0])
    lower = upper - 1
    fraction = (level - values[lower]) / (values[upper] - values[lower])
    return float(times[lower] + fraction * (times[upper] - times[lower]))


def is_on_temperature_rise(time: float, times: np.ndarray, temperatures: np.ndarray) -> bool:
    """
    Whether a time lies on the temperature rise of its trace: not before the first time at :data:`HEATING_START` of the
    rise, and not after the first one at :data:`HEATING_END` of it, each with the margin :data:`HEATING_MARGIN`. The
    rise goes from the first temperature to the highest one. On a trace that is never hotter than at its start, no time
    does.

    A rise of any height counts, since a thin mixture can ignite with a few kelvin. A time on the rise can still be far
    from the steepest heating.

    Args:
        time (float): The time, on the axis of ``times``.
        times (np.ndarray): The sample times.
        temperatures (np.ndarray): The temperature, one value per time.
    """
    if not np.max(temperatures) > temperatures[0]:
        return False
    start = _first_time_at_part_of_rise(times, temperatures, HEATING_START) / HEATING_MARGIN
    end = _first_time_at_part_of_rise(times, temperatures, HEATING_END) * HEATING_MARGIN
    return start <= time <= end


def find_event_fault(time: float,
                     times: np.ndarray,
                     values: np.ndarray,
                     temperatures: np.ndarray,
                     criterion_type: str,
                     target: str,
                     rtol: float,
                     atol: float,
                     ) -> str | None:
    """
    Say why the time that an experiment's criterion gives on a trace is not one of the ignition, or return ``None``.

    - ``max``: the highest value has to be a peak and not a sample of a flat end, where the noise of the solver decides
      which one is the highest. It is accepted if it comes within :data:`HEATING_MARGIN` of the first time at
      :data:`HEATING_END` of the target's own rise, or if a species falls after it by more than
      :data:`PEAK_FALL_OVER_RTOL` times ``rtol``, as a part of that rise. For an ``rtol`` outside
      :data:`PEAK_FALL_RTOL_RANGE`, that part is :data:`PEAK_FALL_OUTSIDE_RANGE`. A species whose whole rise is less
      than :data:`MIN_RISE_OVER_ATOL` times ``atol`` has no time.
    - each criterion on a species: the event has to lie on the temperature rise (:func:`is_on_temperature_rise`). It is
      the time itself, also for ``1/2 max``, whose peak can come long after the heat. For ``d/dt max extrapolated``,
      whose time is a crossing before the rise, it is the steepest sample.

    Args:
        time (float): The time that :func:`compute_source_defined_idt` gives for the trace.
        times (np.ndarray): The sample times.
        values (np.ndarray): The target, one value per time.
        temperatures (np.ndarray): The temperature, one value per time.
        criterion_type (str): The criterion, see :func:`compute_source_defined_idt`.
        target (str): The target of the experiment.
        rtol (float): The relative tolerance of the solver in the run that made the trace.
        atol (float): The absolute tolerance of the solver in this run.
    """
    criterion_type, target = getattr(criterion_type, 'value', criterion_type), getattr(target, 'value', target)
    is_species = target not in ('pressure', 'temperature')
    if criterion_type == 'max':
        peak = int(np.argmax(values))
        rise = values[peak] - values[0]
        if is_species and rise < MIN_RISE_OVER_ATOL * atol:
            return (f'The mole fraction of {target} rises by {rise:.3g} only, less than {MIN_RISE_OVER_ATOL} times the '
                    f'absolute tolerance of the solver, {atol:g}, so its highest value can be noise of the solver.')
        lowest_rtol, highest_rtol = PEAK_FALL_RTOL_RANGE
        part = PEAK_FALL_OVER_RTOL * rtol if lowest_rtol <= rtol <= highest_rtol else PEAK_FALL_OUTSIDE_RANGE
        falls = is_species and values[peak] - np.min(values[peak:]) > part * rise
        if not falls and time > HEATING_MARGIN * _first_time_at_part_of_rise(times, values, HEATING_END):
            return (f'The highest value of the {target}, at {time:.4g} s, is on a flat end of the run, where the noise '
                    f'of the solver sets its time.')
    if not is_species:
        return None
    event = compute_source_defined_idt(times, values, 'd/dt max') if criterion_type == 'd/dt max extrapolated' else time
    if not is_on_temperature_rise(event, times, temperatures):
        return f'The event of {target}, at {event:.4g} s, is not on the temperature rise of the run.'
    return None


def trace_ended_heating(time_history: ct.SolutionArray) -> bool:
    """
    Whether a trace ended while the mixture was still heating, so the integration horizon cut it short.

    True when the steepest temperature rise falls within the trace's last samples (the late-index rule of
    ``max_dTdt``, applied to T whatever the criterion) **and** the final temperature is above the initial one.
    A completed ignition puts the steepest temperature rise at the ignition, not at the end of the window.
    The second condition keeps a flat or cooling trace, whose dT/dt argmax is integrator noise, from counting.

    Blind under ``energy='off'``: the temperature is held, so it never rises and this is always False. No IDT
    call site integrates with ``energy='off'``.
    Also blind to a horizon that ends between two heat-release stages: the first stage's steepest rise sits
    mid-trace, so this is False. :meth:`CanteraIDT._run_longer` runs such a point again to a later end. Other callers,
    e.g. the plain adapters, still take that stage for the ignition.

    Args:
        time_history (ct.SolutionArray): The trace, with a ``t`` extra column.

    Returns:
        bool: False for a trace of fewer than two samples, and for one at whose every sample the solver stood still.
    """
    times, temperatures = time_history.t, time_history.T
    if len(times) < 2:
        return False
    index = _steepest_rise_index(times, temperatures)
    return bool(index is not None and _is_late_index(index, times, temperatures) and temperatures[-1] > temperatures[0])


def find_idt_index(time_history: ct.SolutionArray,
                   radical_label: str | None = None,
                   criterion: str = 'max_dOHdt',
                   ) -> Detection:
    """
    Locate the ignition sample of a trace, or report which clause voided it.

    This is the single IDT detection of the module: :func:`compute_idt` (the production
    path, whose result brute-force SA also reads) and the forward SA path both
    call it, so every path applies the same guards to the same trace. It logs nothing:
    the caller reports the returned record at the caller's own frequency.

    Args:
        time_history (ct.SolutionArray): The trace, with a ``t`` extra column.
        radical_label (str, optional): The species watched by the radical criteria.
        criterion (str): ``'max_dTdt'``; any other value is treated as a radical
            criterion (``'max_dOHdt'``, ``'max_radical_dt'``).

    Returns:
        Detection: The ignition sample's index, or the first clause that voids the point,
        in this order:

        - every criterion: fewer than two samples.
        - ``max_dTdt``: the solver stood still at every sample; the steepest rise falls
          within the last 9 samples (late index); it falls before 1e-12 s; the
          temperature at that sample is under 50 K above the initial one.
        - radical criteria: no radical label; an all-zero trace; the solver stood still
          at every sample; late index; before 1e-12 s; the peak is under 100 times the
          first sample (growth clause); the peak mole fraction is under ``MIN_RADICAL_PEAK_MOLE_FRACTION`` (radical floor);
          the trace ended while the mixture was still heating (``horizon_ended``); the
          steepest rise is not on the temperature rise (:func:`is_on_temperature_rise`). The
          last but one is physical and independent of the watched species: a completed
          ignition puts the steepest temperature rise at the ignition, not at the end of
          the window, so a radical peak found on such a trace precedes the ignition
          (780 K reduced CH4 under ``max_radical_dt``: CH3OO at 0.232 s, against a true
          ignition at 2.827 s). The last one refuses an event of the radicals alone: in
          99.9 % argon, OH rises with the hydrogen still there and the gas no hotter.

        ``horizon_ended`` is computed on every trace of two or more samples, under every criterion.
        The slopes at which the solver stood still are passed over, and the guards judge the steepest
        of the others. In the last 9 samples, a stall counts as one sample (:func:`_is_late_index`).
    """
    times = time_history.t
    watched = None if criterion == 'max_dTdt' else radical_label
    if len(times) < 2:
        return Detection(index=None, refusal=Refusal.FEW_SAMPLES, horizon_ended=False, watched=watched, peak=None)
    horizon_ended = trace_ended_heating(time_history)
    passed_over, stall_was_steepest = _find_stalls(times, time_history.T)

    def refused(refusal: Refusal, peak: float | None = None) -> Detection:
        return Detection(index=None, refusal=refusal, horizon_ended=horizon_ended, watched=watched, peak=peak,
                         passed_over=passed_over, stall_was_steepest=stall_was_steepest)

    if criterion == 'max_dTdt':
        idt_index, refusal = find_steepest_heating(times, time_history.T)
        if refusal is not None:
            return refused(refusal)
        return Detection(index=idt_index, refusal=None, horizon_ended=horizon_ended, watched=None, peak=None,
                         passed_over=passed_over, stall_was_steepest=stall_was_steepest)

    if radical_label is None:
        return refused(Refusal.NO_RADICAL_LABEL)
    concentration = np.asarray(time_history.X[:, time_history.species_index(radical_label)], dtype=np.float64)
    if all(c == 0 for c in concentration):
        return refused(Refusal.ALL_ZERO, peak=0.0)
    passed_over, stall_was_steepest = _find_stalls(times, concentration)
    idt_index = _steepest_rise_index(times, concentration)
    peak = float(max(concentration))
    if idt_index is None:
        return refused(Refusal.STALLED, peak=peak)
    if _is_late_index(idt_index, times, concentration):
        return refused(Refusal.LATE_INDEX, peak=peak)
    if float(times[idt_index]) < 1e-12:
        return refused(Refusal.BEFORE_1E_12_S, peak=peak)
    if peak < concentration[0] * 100:
        return refused(Refusal.NO_GROWTH, peak=peak)
    if peak < MIN_RADICAL_PEAK_MOLE_FRACTION:
        return refused(Refusal.BELOW_RADICAL_FLOOR, peak=peak)
    if horizon_ended:
        return refused(Refusal.HORIZON_ENDED, peak=peak)
    if not is_on_temperature_rise(float(times[idt_index]), times, time_history.T):
        return refused(Refusal.APART_FROM_HEATING, peak=peak)
    return Detection(index=idt_index, refusal=None, horizon_ended=horizon_ended, watched=watched, peak=peak,
                     passed_over=passed_over, stall_was_steepest=stall_was_steepest)


def describe_stall(detection: Detection) -> dict:
    """
    Return what the record of a point says on the samples that were passed over; empty when there are none.

    Args:
        detection (Detection): The detection of the point.
    """
    if not detection.passed_over:
        return dict()
    return {'samples_passed_over': detection.passed_over, 'stall_was_steepest': detection.stall_was_steepest}


def describe_second_try(atol: float | None) -> dict:
    """
    Return what the record of a run says on its second try; empty when there was none.

    Args:
        atol (float | None): The absolute tolerance of the second try, see :attr:`Detection.second_try_atol`.
    """
    return dict() if atol is None else {'second_try_atol': atol}


def describe_longer_runs(detection: Detection) -> dict:
    """
    Return what the record of a point that ran to a later end says on it: all its runs, whether its ignition time moved
    from that of the first one, and whether that time is independent of the end of the run.

    Args:
        detection (Detection): The detection of the point, with :attr:`Detection.runs`.
    """
    return {'runs': [dict(run) for run in detection.runs], 'moved': detection.max_idt is not None,
            'independent_of_end': detection.independent_of_end}


def describe_refusal(detection: Detection) -> str:
    """
    Return the one-clause account of a refused detection that log lines carry.

    The radical floor keeps the wording its warning has always had (the watched species, its peak and the
    floor); any other clause reads ``<watched> refused: <clause>``.

    Args:
        detection (Detection): A refused detection (``detection.refusal`` is set).
    """
    if detection.refusal is Refusal.BELOW_RADICAL_FLOOR:
        return (f'{detection.watched} peaks at mole fraction {detection.peak:.3g}, below the radical floor '
                f'MIN_RADICAL_PEAK_MOLE_FRACTION = {MIN_RADICAL_PEAK_MOLE_FRACTION:.0e}')
    return f'{detection.watched or "temperature"} refused: {detection.refusal.value}'


def report_detection(detection: Detection, point: str, max_idt: float) -> None:
    """
    Log a production-path detection: the caller-side reporting that replaced the detection's own warning.

    Called once per working point by :meth:`CanteraIDT.simulate_idt_for_a_point` and
    :meth:`CanteraIDT.simulate_idt_for_all_reactors`, never inside a brute-force SA worker. At most one
    warning per point:

    - a refused trace that ended while the mixture was still heating: the horizon in use, the clause that
      refused it, and the advice to raise ``sensitivity.max_idt``;
    - otherwise, a trace refused by the radical floor, since a very dilute mixture can truly ignite below it.

    Any other refusal logs one info line; an ignition logs nothing. A point at which samples were passed over because the
    solver stood still logs one more info line.

    Args:
        detection (Detection): The detection of one working point.
        point (str): The working point, for the message (``'T=800.0 K, P=10.0 bar, phi=1.0'``).
        max_idt (float): The integration horizon the trace was run to, seconds.
    """
    if detection.passed_over:
        steepest = ' One of them had the steepest rise of the trace.' if detection.stall_was_steepest else ''
        py_logger.info(f'The solver stood still at {point}: {detection.passed_over} samples were passed over in the search '
                       f'for the ignition.{steepest}')
    if detection.refusal is not None and detection.horizon_ended:
        clause = '' if detection.refusal is Refusal.HORIZON_ENDED else f'; {describe_refusal(detection)}'
        py_logger.warning(f'No ignition within max_idt = {max_idt:g} s at {point}: the trace ended while the '
                          f'mixture was still heating (steepest temperature rise at the horizon{clause}). '
                          f'Raise sensitivity.max_idt to resolve this point.')
    elif detection.refusal is Refusal.BELOW_RADICAL_FLOOR:
        py_logger.warning(f'No ignition reported at {point}: {describe_refusal(detection)}. '
                          f'A very dilute mixture can ignite with a smaller radical pool.')
    elif detection.refusal is not None:
        py_logger.info(f'No ignition reported at {point}: {describe_refusal(detection)}.')


def compute_idt(time_history: ct.SolutionArray,
                radical_label: str | None = None,
                criterion: str = 'max_dOHdt',
                figs_path: str | None = None,
                fig_name: str | None = None,
                ) -> float | None:
    """
    Find the IDT using the specified criterion. Returns ``None`` if the trajectory
    looks degenerate (no real ignition). It logs nothing; :func:`detect_idt` also
    returns the :class:`Detection` that says why a point has no IDT.

    Criteria:
        - ``max_dOHdt``: time of maximum d[OH]/dt; falls back to d[H]/dt
          if OH is absent from the mechanism.
        - ``max_radical_dt``: auto-detect the highest-concentration small
          radical, use max d[radical]/dt.
        - ``max_dTdt``: time of maximum dT/dt.
    """
    return detect_idt(time_history=time_history, radical_label=radical_label, criterion=criterion,
                      figs_path=figs_path, fig_name=fig_name)[0]


def detect_idt(time_history: ct.SolutionArray,
               radical_label: str | None = None,
               criterion: str = 'max_dOHdt',
               figs_path: str | None = None,
               fig_name: str | None = None,
               ) -> tuple[float | None, Detection]:
    """
    Run the shared detection on a trace, find the time of the steepest rise there, and optionally plot the trace.

    The detection itself, with all its guards, is :func:`find_idt_index`.

    Args:
        time_history (ct.SolutionArray): The trace, with a ``t`` extra column.
        radical_label (str, optional): The species watched by the radical criteria.
        criterion (str): The IDT criterion, see :func:`compute_idt`.
        figs_path (str, optional): The figures directory; with ``fig_name``, the trace is plotted under its
            ``IDTs`` subdirectory.
        fig_name (str, optional): The figure's file name.

    Returns:
        tuple[float | None, Detection]: The IDT in seconds (``None`` when the detection refused the trace) and
        the detection record.
    """
    if figs_path is not None:
        figs_path = os.path.join(figs_path, 'IDTs')
        os.makedirs(figs_path, exist_ok=True)
    times = time_history.t
    detection = find_idt_index(time_history, radical_label=radical_label, criterion=criterion)
    if detection.index is None:
        return None, detection
    idt_index = detection.index
    idt = _ignition_time(time_history, detection)

    if criterion == 'max_dTdt':
        if figs_path is not None and fig_name is not None:
            T_data = time_history.T
            fig, ax = plt.subplots()
            try:
                ax.plot(times, T_data)
                ax.plot(idt, np.interp(idt, times, T_data), 'o')
                ax.set_xlabel('Time (s)')
                ax.set_ylabel('Temperature (K)')
                ax.set_title(f'IDT = {idt:.2e} s (max dT/dt)')
                ax.xaxis.set_major_formatter(ScalarFormatter(useMathText=True))
                ax.xaxis.get_major_formatter().set_scientific(True)
                fig.savefig(os.path.join(figs_path, fig_name))
            except (AttributeError, ValueError) as e:
                py_logger.debug(f'IDT plot failed: {e}')
            finally:
                plt.close(fig)
        return idt, detection

    # max_dOHdt or max_radical_dt: use radical concentration
    if figs_path is not None and fig_name is not None:
        concentration = np.asarray(time_history.X[:, time_history.species_index(radical_label)], dtype=np.float64)
        idt_index_dc_dt = idt_index
        idt_index_c = int(np.argmax(concentration))
        fig, ax = plt.subplots()
        try:
            ax.plot(times, concentration)
            ax.plot(idt, np.interp(idt, times, concentration), 'o')
            ax.set_xlabel('Time (s)')
            ax.set_ylabel(f'[{radical_label}]')
            ax.set_title(f'IDT = {idt:.2e} s')
            ax.xaxis.set_major_formatter(ScalarFormatter(useMathText=True))
            ax.xaxis.get_major_formatter().set_scientific(True)
            if times[idt_index_c] > times[idt_index_dc_dt] * 2.5:
                x_min = min(times[idt_index_dc_dt] * 0.8, times[idt_index_c] * 0.1)
                x_max = max(times[idt_index_dc_dt] * 1.2, times[idt_index_c] * 1.5)
                if times[idt_index_dc_dt] < x_max * 0.05:
                    x_min = 0
            else:
                x_min, x_max = times[idt_index_dc_dt] * 0.8, times[idt_index_dc_dt] * 1.2
            ax.set_xlim(x_min, x_max)
            fig.savefig(os.path.join(figs_path, fig_name))
        except (AttributeError, ValueError) as e:
            py_logger.debug(f'IDT plot failed: {e}')
        finally:
            plt.close(fig)
    return idt, detection


def compute_source_defined_idt(times,
                               values,
                               criterion_type: str,
                               ) -> float | None:
    """
    Locate ignition on an experimental source target trace.

    ``'1/2 max'`` is the first, linearly interpolated time at which the
    trace reaches half of its rise, midway between its first value and its
    peak. An experiment that means half of the highest value itself is then
    compared with something else, unless the target starts at zero. ``'d/dt max
    extrapolated'`` is the time where the tangent at the sample with the
    maximum numerical slope intersects the pre-ignition baseline, defined as
    the target's initial value. Species target traces are mole fractions;
    pressure and temperature retain Cantera's native Pa and K units.
    A slope at which the solver stood still does not count
    (:func:`t3.utils.cantera_network.slope_counts`).

    Args:
        times: Trace times in seconds, which never fall and are not all the same.
        values: Target values at the corresponding times.
        criterion_type: One of ``d/dt max``, ``max``, ``1/2 max``, or
            ``d/dt max extrapolated``.

    Returns:
        The ignition time in seconds, or ``None`` for a degenerate trace.
    """
    criterion_type = getattr(criterion_type, 'value', criterion_type)
    times_array = np.asarray(times, dtype=np.float64)
    values_array = np.asarray(values, dtype=np.float64)
    if (times_array.ndim != 1
            or values_array.ndim != 1
            or len(times_array) != len(values_array)
            or len(times_array) < 2
            or not np.all(np.isfinite(times_array))
            or not np.all(np.isfinite(values_array))
            or np.any(np.diff(times_array) < 0)
            or times_array[0] == times_array[-1]):
        return None

    peak_index = int(np.argmax(values_array))
    if criterion_type == 'max':
        return float(times_array[peak_index])

    if criterion_type == '1/2 max':
        threshold = 0.5 * float(values_array[0] + values_array[peak_index])
        rising_values = values_array[:peak_index + 1]
        crossings = np.flatnonzero(rising_values >= threshold)
        if not len(crossings):
            return None
        upper = int(crossings[0])
        if upper == 0:
            return float(times_array[0])
        lower = upper - 1
        value_delta = values_array[upper] - values_array[lower]
        if value_delta == 0:
            return float(times_array[upper])
        fraction = (threshold - values_array[lower]) / value_delta
        return float(times_array[lower] + fraction * (times_array[upper] - times_array[lower]))

    slopes = _counting_gradient(times_array, values_array)
    slope_index = int(np.argmax(slopes))
    slope = float(slopes[slope_index])  # Minus infinity if no slope counts.
    if not math.isfinite(slope) or slope <= 0:
        return None
    if criterion_type == 'd/dt max':
        return float(times_array[slope_index])
    if criterion_type == 'd/dt max extrapolated':
        baseline = float(values_array[0])
        intersection = times_array[slope_index] - (values_array[slope_index] - baseline) / slope
        if not math.isfinite(intersection):
            return None
        return float(intersection)
    raise ValueError(f'Unknown source-defined IDT criterion type: {criterion_type!r}')


def source_defined_idt_is_resolved(times,
                                   values,
                                   criterion_type: str,
                                   target: str,
                                   adaptive_sampling: bool = False,
                                   ) -> bool:
    """Return whether a source-defined target event is complete within its trace.

    With ``adaptive_sampling``, the end of the trace is its final three samples, plus a
    time-normalized end rate for a boundary peak's settled-tail check. A fixed sample
    count can cover only a fraction of a millisecond when solver steps cluster at the
    horizon, despite the trace still rising. Without it, the end is the last tenth of the
    samples, at least three. The solver chooses the samples of every trace, also of one
    without a volume history, and the last tenth of them can begin just after the ignition.
    The end rate is read at the last samples at which the solver did not stand still. For ``max`` and ``1/2 max``, the
    trace ends at the last sample at which the time moved: a solver that stands still after it shows nothing more.
    """
    criterion_type = getattr(criterion_type, 'value', criterion_type)
    target = getattr(target, 'value', target)
    times_array = np.asarray(times, dtype=np.float64)
    values_array = np.asarray(values, dtype=np.float64)
    if len(times_array) < 3 or len(times_array) != len(values_array):
        return False
    if criterion_type in ('max', '1/2 max'):
        moved = np.flatnonzero(slope_counts(times_array, np.append(np.inf, np.diff(times_array)), np.inf))
        times_array, values_array = times_array[:moved[-1] + 1], values_array[:moved[-1] + 1]
        if len(times_array) < 3:
            return False

    span = float(np.ptp(values_array))
    minimum_span = (max(abs(float(values_array[0])), 1.0) * 1e-6
                    if target in ('pressure', 'temperature') else 1e-12)
    if not math.isfinite(span) or span <= minimum_span:
        return False

    tail_length = 3 if adaptive_sampling else max(3, len(values_array) // 10)
    tail = values_array[-tail_length:]
    plateau_tolerance = max(span * 1e-3, np.finfo(float).eps)
    peak_index = int(np.argmax(values_array))
    if criterion_type in ('max', '1/2 max'):
        if adaptive_sampling and peak_index == len(values_array) - 1:
            trace_duration = float(times_array[-1] - times_array[0])
            if not math.isfinite(trace_duration) or trace_duration <= 0:
                return False
            slopes = _counting_gradient(times_array, values_array)
            slopes = slopes[slopes > -np.inf]
            if not len(slopes):
                return False
            tail_slope = float(np.max(np.abs(slopes[-tail_length:])))
            return (float(np.ptp(tail)) <= plateau_tolerance
                    and tail_slope * trace_duration <= plateau_tolerance)
        return peak_index < len(values_array) - 1 or float(np.ptp(tail)) <= plateau_tolerance

    slopes = _counting_gradient(times_array, values_array)
    slope_index = int(np.argmax(slopes))
    peak_slope = abs(float(slopes[slope_index]))
    slopes = slopes[slopes > -np.inf]
    if not len(slopes):
        return False
    tail_slope = float(np.max(np.abs(slopes[-tail_length:])))
    return slope_index < len(values_array) - tail_length and tail_slope <= max(peak_slope * 0.1,
                                                                                np.finfo(float).eps)


def get_t_and_p_lists(reactor: dict,
                      num_t_points: int = 25,
                      ) -> tuple[list[float], list[float]]:
    """
    Expand the reactor's ``T`` and ``P`` fields into explicit numeric lists.

    A scalar stays a 1-element list. In the default (``'matrix'``) mode a 2-element list
    is treated as a min/max range and expanded (T linearly in 1/T, P logarithmically),
    while a longer list is taken verbatim. In ``idt_mode='row'`` every list is taken
    verbatim (no range expansion) so that T / P / equivalence_ratios stay index-aligned.
    """
    as_range = reactor.get('idt_mode', 'matrix') != 'row'
    return (expand_temperatures(reactor['T'], num_t_points=num_t_points, as_range=as_range),
            expand_pressures(reactor['P'], as_range=as_range))


def plot_idt_vs_temperature(idt_dict: dict,
                            figs_path: str,
                            reactor_index: int = 0,
                            exp_data: dict | None = None,
                            ) -> None:
    """
    Plot ``IDT(1000/T)`` per φ and pressure condition. If ``exp_data`` is provided,
    overlay it and only plot the φ/P combinations that appear in it.
    ``idt_dict`` is the nested dict ``{φ: {P: {T: idt}}}`` produced by ``simulate_idt_for_all_reactors``.
    """
    figs_path = os.path.join(figs_path, 'IDT_vs_T')
    os.makedirs(figs_path, exist_ok=True)
    for phi, phi_data in idt_dict.items():
        if exp_data is not None and phi not in exp_data:
            continue
        for p, phi_p_data in phi_data.items():
            if exp_data is not None and p not in exp_data[phi]:
                continue
            fig_name = f'R{reactor_index}_{phi}_{p:.2f}_bar.png'
            fig, ax = plt.subplots()
            try:
                sim_data = {t: v for t, v in phi_p_data.items() if v is not None}
                ax.set_xlabel('1000/T (1/K)')
                ax.set_ylabel('IDT (s)')
                ax.set_title(f'IDT vs. 1000/T, phi = {phi}, P = {p:.2f} bar')
                # Sort by temperature so the line is monotonic in 1000/T. Use ax.plot
                # (not ax.scatter) so the markers are actually connected by a line.
                sorted_temps = sorted(sim_data.keys())
                ax.plot([1000 / t for t in sorted_temps], [sim_data[t] for t in sorted_temps],
                        label='simulation', color='blue', marker='o', linestyle='-')
                ax.set_yscale('log')
                if exp_data is not None:
                    ax.scatter([1000 / t for t in exp_data[phi][p].keys()],
                               list(exp_data[phi][p].values()),
                               label='experiment', color='orange', marker='D')
                ax.legend(loc='lower right')
                fig.savefig(os.path.join(figs_path, fig_name))
            except (AttributeError, ValueError, TypeError) as e:
                py_logger.debug(f'IDT vs T plot failed: {e}')
            finally:
                plt.close(fig)


def perturb_enthalpy(model: ct.Solution,
                     species_index: int,
                     logger: Logger | None = None,
                     delta_h: float = DELTA_H,
                     ) -> bool:
    """
    Add ``delta_h`` (kJ/mol) to the enthalpy of one species of a loaded model, at all temperatures.
    Returns ``False``, and changes nothing, if the species' thermo is not in NASA7 form.

    NASA7 polynomials store enthalpy in dimensionless form: ``H(T)/(R*T)``.
    The 6th coefficient (``a6``) of each of the two temperature ranges is the
    integration constant with units of K (effectively ``H_ref / R``). To shift
    enthalpy by ``delta_h`` kJ/mol we convert to J/mol (``* 1e3``) then divide by
    ``R`` to match the dimensionless convention: ``a6 += delta_h * 1e3 / R``.
    """
    species = model.species(species_index)
    thermo = species.thermo
    if type(thermo) is not ct.NasaPoly2:
        if logger is not None:
            logger.warning(f"Species '{species.name}' does not use the expected NASA "
                           f"polynomials format for thermo, not perturbing it.")
        return False
    coefficients = thermo.coeffs  # The switch temperature, 7 of the high range, 7 of the low range.
    coefficients[[6, 13]] += delta_h * 1e3 / R
    species.thermo = ct.NasaPoly2(thermo.min_temp, thermo.max_temp, thermo.reference_pressure, coefficients)
    model.modify_species(species_index, species)
    return True


def perturb_reaction_rate_coefficient(model: ct.Solution,
                                      reaction_index: int,
                                      logger: Logger | None = None,
                                      delta_k: float = DELTA_K,
                                      ) -> bool:
    """
    Multiply the rate coefficient of one reaction of a loaded model by ``(1 + delta_k)``, forward and reverse, at all
    temperatures and pressures. Handles Arrhenius / three-body, falloff, PLOG, and Chebyshev forms.
    Returns ``False``, and changes nothing, for any other form.
    """
    reaction = model.reaction(reaction_index)
    data = reaction.input_data
    if 'A' not in data.get('rate-constant', dict()) \
            and data.get('type') not in ('falloff', 'pressure-dependent-Arrhenius', 'Chebyshev'):
        if logger is not None:
            logger.warning(f"Reaction '{reaction.equation}' does not use a recognized "
                           f"rate expression, not perturbing it.")
        return False
    model.set_multiplier(1 + delta_k, reaction_index)
    return True


def compute_idt_sa(reactor_idt_dict: dict,
                   perturbed_idt_dict: dict,
                   delta_h: float = DELTA_H,
                   delta_k: float = DELTA_K,
                   task_deltas: dict[tuple, float] | None = None,
                   refusals: dict | None = None,
                   dropped: dict | None = None,
                   task_points: dict[tuple, set] | None = None,
                   ) -> dict:
    """
    Convert raw perturbed-IDT samples into normalized SA coefficients:

    - kinetics: ``dln(IDT)/dln(k_i) = (IDT_pert - IDT) / (IDT * delta_k)`` (dimensionless)
    - thermo:   ``dln(IDT)/dH = (IDT_pert - IDT) / (IDT * delta_h)`` (mol/kJ)

    Each coefficient is normalized by the **actual** perturbation magnitude used for
    that parameter. When ``task_deltas`` is provided it maps ``(token, index)`` to the
    delta that was actually applied (which can differ from ``delta_h``/``delta_k`` when
    adaptive per-species sizing is on or when a failed task was retried with a halved
    perturbation); the scalar ``delta_h``/``delta_k`` are used as the fallback.

    A point whose nominal IDT is ``None`` gets no coefficient at all. At a point with a nominal IDT,
    a task yields no coefficient when the detection refused its perturbed trace, or when the parameter
    could not be perturbed (the task's IDT dict is empty). When ``dropped`` is given, each such miss is
    recorded in it as ``dropped[(r, phi, P, T)]`` += ``(token, index, reason)``, where ``reason`` is
    ``'unperturbed'`` or the worker's ``(Refusal, horizon_ended)`` read from
    ``refusals[token][index][(r, phi, P, T)]`` (``None`` if ``refusals`` does not hold it).

    When ``task_points`` is given, it maps ``(token, index)`` to the ``(r, phi, P, T)`` points the task was selected
    for. At any other point the pair was not selected: it is no miss, so it is not recorded in ``dropped``.

    Returns a dict shaped ``{kind: {'IDT': {r: {phi: {P: {T: {param_index: coeff}}}}}}}``.
    """
    idt_sa_dict: dict = dict()
    for token in ('thermo', 'kinetics'):
        idt_sa_dict[token] = {'IDT': dict()}
        for r, reactor_idt_data in reactor_idt_dict.items():
            idt_sa_dict[token]['IDT'][r] = dict()
            for phi, phi_data in reactor_idt_data.items():
                idt_sa_dict[token]['IDT'][r][phi] = dict()
                for p, p_data in phi_data.items():
                    idt_sa_dict[token]['IDT'][r][phi][p] = dict()
                    for t, idt in p_data.items():
                        idt_sa_dict[token]['IDT'][r][phi][p][t] = dict()
                        if idt is None or idt == 0:
                            continue
                        for index, perturbed_idt_data in perturbed_idt_dict[token]['IDT'].items():
                            if task_points is not None and (r, phi, p, t) not in task_points.get((token, index), ()):
                                continue
                            try:
                                perturbed_idt_value = perturbed_idt_data[r][phi][p][t]
                            except (KeyError, TypeError):
                                if dropped is not None:
                                    dropped.setdefault((r, phi, p, t), list()).append((token, index, 'unperturbed'))
                                continue
                            if perturbed_idt_value is None:
                                if dropped is not None:
                                    reason = ((refusals or dict()).get(token, dict()).get(index, dict())
                                              .get((r, phi, p, t)))
                                    dropped.setdefault((r, phi, p, t), list()).append((token, index, reason))
                                continue
                            delta_idt = perturbed_idt_value - idt
                            base_delta = delta_k if token == 'kinetics' else delta_h
                            delta = task_deltas.get((token, index), base_delta) if task_deltas else base_delta
                            sa_coeff = delta_idt / (idt * delta)
                            idt_sa_dict[token]['IDT'][r][phi][p][t][index] = sa_coeff
    return idt_sa_dict


def summarize_brute_force_sa(idt_sa_dict: dict,
                             dropped: dict,
                             reactor_idt_dict: dict,
                             nominal_detections: dict,
                             tasks: dict,
                             max_idt: float,
                             selection: dict | None = None,
                             returned_tasks: set | None = None,
                             num_parameters: int | None = None,
                             ) -> dict:
    """
    Build the brute-force SA run report: what was computed, what is missing, and why.

    Every returned task can yield one coefficient per point with a nominal IDT, so
    ``reported + dropped + unperturbed == tasks['returned'] × points with a nominal IDT``. A coefficient is
    *dropped* when the detection refused the perturbed trace, and *unperturbed* when the task's parameter
    could not be perturbed.

    With a ``selection``, ``coefficients`` gains ``not_selected`` and, over all parameters and all points that ignited
    in the nominal run, ``reported + dropped + unperturbed + not_selected + lost == num_parameters × ignited points``.
    Each term counts (parameter, point) pairs:

    - ``reported``: the coefficients in ``idt_sa_dict``;
    - ``dropped`` and ``unperturbed``: the entries of ``dropped``, by reason; all are selected pairs;
    - ``not_selected``: at each ignited point, the parameters its selection does not hold, whether they ran at
      another point or were not submitted at all;
    - ``lost``: the selected points of each task that failed for good. The report does not hold this term, only the
      number of such tasks, ``tasks['failed']``.

    Args:
        idt_sa_dict (dict): :func:`compute_idt_sa`'s result.
        dropped (dict): The ``dropped`` channel :func:`compute_idt_sa` filled.
        reactor_idt_dict (dict): The nominal ``reactor_idt_dict[r][φ][P][T]``.
        nominal_detections (dict): The nominal run's :class:`Detection` per ``(r, φ, P, T)``; a point missing
            from it is reported with an unknown reason.
        tasks (dict): The task counts: ``total``, ``returned``, ``failed``, ``retried``, ``unperturbed``.
        max_idt (float): The integration horizon of the run, seconds.
        selection (dict, optional): :attr:`CanteraIDT.sa_selection`; ``None`` when no parameter was left out.
        returned_tasks (set, optional): The ``(token, index)`` of every returned task; needed with ``selection``, for
            each point's ``of``: the tasks that were selected for that point and returned.
        num_parameters (int, optional): The number of species and reactions; needed with ``selection``.

    Returns:
        dict: The report, as written to ``SA/sa_idt_report.yaml``. Plain types only.
    """
    reported = sum(len(coefficients) for token in ('thermo', 'kinetics')
                   for r_data in idt_sa_dict[token]['IDT'].values() for phi_data in r_data.values()
                   for p_data in phi_data.values() for coefficients in p_data.values())
    points, no_nominal_idt = 0, list()
    for r, r_data in reactor_idt_dict.items():
        for phi, phi_data in r_data.items():
            for p, p_data in phi_data.items():
                for t, idt in p_data.items():
                    points += 1
                    if idt is None:
                        detection = nominal_detections.get((r, phi, p, t))
                        known = detection is not None and detection.refusal is not None
                        no_nominal_idt.append({'reactor': r, 'phi': phi, 'P': p, 'T': t,
                                               'refusal': detection.refusal.value if known else None,
                                               'horizon_ended': detection.horizon_ended if known else None})
    dropped_by_point, n_dropped, n_unperturbed = list(), 0, 0
    for (r, phi, p, t), entries in dropped.items():
        reasons, horizon_ended, unperturbed = dict(), 0, 0
        for _, _, reason in entries:
            if reason == 'unperturbed':
                unperturbed += 1
                continue
            clause = reason[0].value if reason is not None and reason[0] is not None else 'reason not recorded'
            reasons[clause] = reasons.get(clause, 0) + 1
            horizon_ended += bool(reason is not None and reason[1])
        n_dropped += sum(reasons.values())
        n_unperturbed += unperturbed
        of = tasks['returned'] if selection is None else \
            sum((token, index) in returned_tasks
                for token, indices in selection[(r, phi, p, t)].items() for index in indices)
        dropped_by_point.append({'reactor': r, 'phi': phi, 'P': p, 'T': t, 'dropped': sum(reasons.values()),
                                 'unperturbed': unperturbed, 'of': of, 'reasons': reasons,
                                 'horizon_ended': horizon_ended})
    coefficients = {'reported': reported, 'dropped': n_dropped, 'unperturbed': n_unperturbed}
    if selection is not None:
        coefficients['not_selected'] = sum(num_parameters - sum(len(indices) for indices in chosen.values())
                                           for chosen in selection.values())
    return {'method': 'brute_force',
            'max_idt': max_idt,
            'tasks': dict(tasks),
            'points': points,
            'coefficients': coefficients,
            'points_without_nominal_idt': no_nominal_idt,
            'dropped_by_point': dropped_by_point,
            }


def log_brute_force_sa_report(report: dict) -> None:
    """
    Log a brute-force SA report at the frequency of the run, never of the perturbation: one task line, one
    coefficient line, one warning per working point that lost a coefficient to a refusal, and one warning when
    more than ``SA_UNRELIABLE_FRACTION`` of the coefficients are missing. A pair that was not selected is neither
    missing nor part of the total.

    Args:
        report (dict): :func:`summarize_brute_force_sa`'s report.
    """
    tasks, coefficients = report['tasks'], report['coefficients']
    py_logger.info(f"SA completed: {tasks['returned']}/{tasks['total']} tasks returned ({tasks['failed']} failed, "
                   f"{tasks['retried']} retried, {tasks['unperturbed']} unperturbed).")
    no_idt = report['points_without_nominal_idt']
    reasons = '; '.join(f"T={point['T']} K: {point['refusal']}{', horizon ended' if point['horizon_ended'] else ''}"
                        for point in no_idt)
    not_selected = f", {coefficients['not_selected']} not selected" if 'not_selected' in coefficients else ''
    py_logger.info(f"SA coefficients: {coefficients['reported']} reported, {coefficients['dropped']} dropped, "
                   f"{coefficients['unperturbed']} unperturbed{not_selected}; {len(no_idt)} of {report['points']} "
                   f"points have no nominal IDT{f' ({reasons})' if no_idt else ''}.")
    for point in report['dropped_by_point']:
        if not point['dropped']:
            continue
        clauses = '; '.join(f'{clause} {count}' for clause, count in point['reasons'].items())
        advice = '; raise sensitivity.max_idt' if point['horizon_ended'] else ''
        py_logger.warning(f"Brute-force SA at reactor {point['reactor']}, T={point['T']} K, P={point['P']} bar, "
                          f"phi={point['phi']}: {point['dropped']} of {point['of']} coefficients dropped ({clauses}; "
                          f"horizon ended {point['horizon_ended']}){advice}.")
    missing = coefficients['dropped'] + coefficients['unperturbed']
    total = coefficients['reported'] + missing
    if total > 0 and missing / total > SA_UNRELIABLE_FRACTION:
        py_logger.warning(f'SA results may be unreliable (>{SA_UNRELIABLE_FRACTION:.0%} of coefficients missing: '
                          f'{missing}/{total} = {100 * missing / total:.1f}%, {coefficients["dropped"]} dropped and '
                          f'{coefficients["unperturbed"]} unperturbed).')


def get_top_sa_coefficients(idt_sa_dict: dict,
                            top_species: int = 10,
                            top_reactions: int = 10,
                            ) -> dict:
    """
    Keep only the top-N (by absolute value) sensitivity coefficients per
    (kind, reactor, phi, P, T) tuple.
    """
    top_sa_dict: dict = dict()
    for token in ('thermo', 'kinetics'):
        n = top_species if token == 'thermo' else top_reactions
        top_sa_dict[token] = {'IDT': dict()}
        for r, reactor_idt_data in idt_sa_dict[token]['IDT'].items():
            top_sa_dict[token]['IDT'][r] = dict()
            for phi, phi_data in reactor_idt_data.items():
                top_sa_dict[token]['IDT'][r][phi] = dict()
                for p, p_data in phi_data.items():
                    top_sa_dict[token]['IDT'][r][phi][p] = dict()
                    for t, idt_data in p_data.items():
                        top_indices = sorted(idt_data, key=lambda x: abs(idt_data[x]), reverse=True)[:n]
                        top_sa_dict[token]['IDT'][r][phi][p][t] = {idx: idt_data[idx] for idx in top_indices}
    return top_sa_dict


def get_h298(model: ct.Solution, species_index: int) -> float:
    """
    Standard enthalpy of formation at 298 K for one species, in kJ/mol.
    """
    model.TP = 298, 1e5
    return model.standard_enthalpies_RT[species_index] * ct.gas_constant * 298 / 1e6


def calculate_arrhenius_rate_coefficient(A: float, n: float, Ea: float, T: float, Ea_units: str) -> float:
    """
    Standard ``k(T) = A * T^n * exp(-Ea / (R T))``. ``Ea`` is given in ``Ea_units``.
    """
    if Ea_units not in EA_UNIT_CONVERSION:
        raise ValueError(f"Unsupported Ea units: {Ea_units}")
    return A * (T ** n) * math.exp(-1 * (Ea * EA_UNIT_CONVERSION[Ea_units]) / (R * T))


def calculate_troe_rate_coefficient(reaction_data: dict, T: float, P: float, Ea_units: str) -> float:
    """
    Troe (or Lindemann if no Troe params) falloff rate coefficient.
    """
    high_params = reaction_data['high-P-rate-constant']
    low_params = reaction_data['low-P-rate-constant']
    k0 = calculate_arrhenius_rate_coefficient(A=low_params['A'], n=low_params['b'],
                                              Ea=low_params['Ea'], T=T, Ea_units=Ea_units)
    kinf = calculate_arrhenius_rate_coefficient(A=high_params['A'], n=high_params['b'],
                                                Ea=high_params['Ea'], T=T, Ea_units=Ea_units)
    C = P / (R * T * 10)  # bath gas concentration in mol/cm^3
    Pr = k0 * C / kinf
    F = 1.0
    if 'Troe' in reaction_data:
        troe_params = reaction_data['Troe']
        alpha = troe_params.get('A', 0.0)
        T1 = troe_params.get('T1', 1e+30)
        T2 = troe_params.get('T2', 1e+30)
        T3 = troe_params.get('T3', 1e-30)
        Fcent = (1 - alpha) * math.exp(-T / T3) + alpha * math.exp(-T / T1)
        Fcent += math.exp(-T2 / T) if T2 != 0.0 else 0.0
        c = -0.4 - 0.67 * math.log10(Fcent)
        n_param = 0.75 - 1.27 * math.log10(Fcent)
        d = 0.14
        F = 10.0 ** (math.log10(Fcent) /
                     (1 + ((math.log10(Pr) + c) / (n_param - d * (math.log10(Pr) + c))) ** 2))
    return kinf * (Pr / (1 + Pr)) * F


def calculate_plog_rate_coefficient(reaction_data: dict, T: float, P: float, Ea_units: str) -> float:
    """
    PLOG (pressure-dependent piecewise Arrhenius) rate coefficient at ``(T, P)``.
    Clamps to the boundary rate if ``P`` falls outside the tabulated range.
    """
    rate_constants = reaction_data['rate-constants']
    n_entries = len(rate_constants)
    # Boundary clamping: return lowest/highest tabulated rate if P is out of range
    p_first = get_pressure_from_cantera(rate_constants[0]['P'])
    p_last = get_pressure_from_cantera(rate_constants[-1]['P'])
    if P <= p_first:
        return calculate_arrhenius_rate_coefficient(A=rate_constants[0]['A'], n=rate_constants[0]['b'],
                                                    Ea=rate_constants[0]['Ea'], T=T, Ea_units=Ea_units)
    if P >= p_last:
        return calculate_arrhenius_rate_coefficient(A=rate_constants[-1]['A'], n=rate_constants[-1]['b'],
                                                    Ea=rate_constants[-1]['Ea'], T=T, Ea_units=Ea_units)
    # Find the bracketing pressure interval
    i = 0
    for i in range(n_entries - 1):
        p_low = get_pressure_from_cantera(rate_constants[i]['P'])
        p_high = get_pressure_from_cantera(rate_constants[i + 1]['P'])
        if p_low <= P <= p_high:
            break
    k_low = calculate_arrhenius_rate_coefficient(A=rate_constants[i]['A'],
                                                 n=rate_constants[i]['b'],
                                                 Ea=rate_constants[i]['Ea'],
                                                 T=T, Ea_units=Ea_units)
    k_high = calculate_arrhenius_rate_coefficient(A=rate_constants[i + 1]['A'],
                                                  n=rate_constants[i + 1]['b'],
                                                  Ea=rate_constants[i + 1]['Ea'],
                                                  T=T, Ea_units=Ea_units)
    if P == p_low:
        return k_low
    if P == p_high:
        return k_high
    return k_low * 10 ** (math.log10(P / p_low) / math.log10(p_high / p_low) * math.log10(k_high / k_low))


def calculate_chebyshev_rate_coefficient(reaction_data: dict, T: float, P: float) -> float:
    """
    Chebyshev rate coefficient at ``(T, P)``.

    Args:
        reaction_data (dict): A Cantera YAML Chebyshev reaction entry.
        T (float): The temperature, in K.
        P (float): The pressure, in bar.

    Returns:
        float: The rate coefficient, in the entry's own units.

    Raises:
        ChebyshevRangeError: If ``(T, P)`` lies outside the entry's temperature or pressure range.
    """
    fit = ChebyshevFit(coeffs=reaction_data['data'],
                       t_min=reaction_data['temperature-range'][0],
                       t_max=reaction_data['temperature-range'][1],
                       p_min=get_pressure_from_cantera(reaction_data['pressure-range'][0]),
                       p_max=get_pressure_from_cantera(reaction_data['pressure-range'][1]))
    return 10 ** fit.log10_k(T, P)


def get_pressure_from_cantera(p: str) -> float:
    """
    Parse a Cantera pressure string (e.g. ``"1 atm"``) and return the value in bar.
    """
    p_units = p.split()[1]
    p_factor = P_UNIT_CONVERSION[p_units]
    return float(p.split()[0]) * p_factor


def get_rate_coefficient(reaction_data: dict,
                         T: float,
                         P: float | None = 1,
                         Ea_units: str = 'J/mol',
                         ) -> float:
    """
    Compute the rate coefficient at ``(T, P)`` for any supported reaction expression
    (Arrhenius / three-body, falloff, PLOG, Chebyshev).
    """
    rate_info = reaction_data.get('rate-constant', {})
    if (('A' in rate_info and 'b' in rate_info and 'Ea' in rate_info and len(rate_info) == 3)
            or reaction_data.get('type') == 'three-body'):
        return calculate_arrhenius_rate_coefficient(A=rate_info['A'], n=rate_info['b'],
                                                    Ea=rate_info['Ea'], T=T, Ea_units=Ea_units)
    if reaction_data.get('type') == 'falloff':
        return calculate_troe_rate_coefficient(reaction_data, T, P, Ea_units)
    if reaction_data.get('type') == 'pressure-dependent-Arrhenius':
        return calculate_plog_rate_coefficient(reaction_data, T, P, Ea_units)
    if reaction_data.get('type') == 'Chebyshev':
        return calculate_chebyshev_rate_coefficient(reaction_data, T, P)
    raise ValueError("Unsupported reaction type or missing parameters.")


def get_Ea_units(path: str) -> str:
    """
    Read the activation-energy units declared at the top of a Cantera YAML file
    (defaults to ``'kcal/mol'`` if the file omits the ``units`` block).
    """
    content = read_yaml_file(path)
    units = content.get('units', {})
    Ea_units = units.get('activation-energy', 'kcal/mol')
    if Ea_units not in ('J/mol', 'kJ/mol', 'cal/mol', 'kcal/mol'):
        raise ValueError(f"Unsupported Ea units: {Ea_units} read from file {path}")
    return Ea_units


register_simulate_adapter("CanteraIDT", CanteraIDT)
