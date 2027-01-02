"""
Cantera Simulator Base Adapter module.
Contains shared logic for all Cantera batch reactor adapters.

Subclasses need only set ``cantera_reactor_type`` and implement
``create_reactor`` (and optionally override ``get_idt_by_T``).
This makes it straightforward for users to create a new adapter for a
different reactor configuration.
"""

import logging
import math
import cantera as ct
import numpy as np
from abc import abstractmethod
from collections.abc import Iterator
from decimal import Decimal
from enum import Enum
from functools import partial

from t3.common import (convert_termination_time_to_seconds, format_mixture, get_observable_label_from_header,
                       get_parameter_from_header, remove_numeric_parentheses)
from t3.logger import Logger
from t3.simulate.adapter import SimulateAdapter
from t3.utils.cantera_network import (SolverStalledError, SolverStandsStillError, SolverStoppedError, check_run_moves,
                                      check_solver_progress, counting_samples, load_model, run_with_second_try,
                                      slope_counts, step_within)
from t3.utils.fix_cantera import fix_cantera
from t3.utils.rmg_shim import generate_cantera_conditions, GenericData


def expand_temperatures(T: float | list[float],
                        num_t_points: int = 25,
                        as_range: bool = True,
                        ) -> list[float]:
    """
    Expand a reactor ``T`` field into an explicit list of temperatures.

    A scalar becomes a 1-element list. When ``as_range`` is set, a 2-element list is a
    (min, max) range interpolated linearly in 1/T, with one point per 10 K, at least 2
    and at most ``num_t_points`` points. Any other list is taken verbatim, in order.

    Args:
        T (float | list[float]): The reactor temperature(s).
        num_t_points (int, optional): The maximal number of points in an expanded range.
        as_range (bool, optional): Whether a 2-element list is a range rather than two values.

    Returns:
        list[float]: The temperatures, in the units given.
    """
    if isinstance(T, (int, float)):
        T_list = [float(T)]
    elif len(T) == 2 and as_range:
        n = min(int(abs(T[1] - T[0]) / 10), num_t_points)
        n = max(n, 2)
        inverse_ts = np.linspace(1 / T[1], 1 / T[0], num=n)
        T_list = [1 / inverse_t for inverse_t in inverse_ts[::-1]]
    else:
        T_list = [float(t) for t in T]
    return [float(t) for t in T_list]


def expand_pressures(P: float | list[float],
                     as_range: bool = True,
                     ) -> list[float]:
    """
    Expand a reactor ``P`` field into an explicit list of pressures.

    A scalar becomes a 1-element list. When ``as_range`` is set, a 2-element list is a
    (min, max) range expanded to three log-spaced points. Any other list is taken
    verbatim, in order.

    Args:
        P (float | list[float]): The reactor pressure(s).
        as_range (bool, optional): Whether a 2-element list is a range rather than two values.

    Returns:
        list[float]: The pressures, in the units given.
    """
    if isinstance(P, (int, float)):
        P_list = [float(P)]
    elif len(P) == 2 and as_range:
        log_p = np.linspace(math.log10(P[0]), math.log10(P[1]), num=3)
        P_list = [10 ** p for p in log_p]
    else:
        P_list = [float(p) for p in P]
    return [float(p) for p in P_list]


def match_species_label(label: str, species_names: list[str]) -> list[str]:
    """
    Return the full Cantera names in ``species_names`` that an input ``label`` matches: the label alone when it is
    itself a full name, else every name that equals the label without its RMG index suffix.
    """
    if label in species_names:
        return [label]
    return [name for name in species_names if remove_numeric_parentheses(name) == label]


class Refusal(str, Enum):
    """
    Why a search for the ignition reports none for a trace.

    One member per distinct clause. ``STALLED``, ``LATE_INDEX``, ``BEFORE_1E_12_S`` and ``SMALL_RISE`` are the clauses of
    :func:`find_steepest_heating`. In the shared detection of the ignition adapters,
    :func:`t3.simulate.cantera_idt.find_idt_index`, ``FEW_SAMPLES``, ``STALLED``, ``LATE_INDEX`` and ``BEFORE_1E_12_S`` serve
    every criterion, ``SMALL_RISE`` serves ``max_dTdt`` only, and the other members serve the radical criteria
    (``max_dOHdt``, ``max_radical_dt``). A refusal is the clause that voided the trace first, in the order
    in which they are checked; a later clause may also hold.

    ``HORIZON_ENDED`` and ``APART_FROM_HEATING`` are the radical criteria's last clauses. The first: the trace ended
    while the mixture was still heating (:func:`t3.simulate.cantera_idt.trace_ended_heating`). Under ``max_dTdt`` such
    a trace is already refused as ``LATE_INDEX``. The second: the steepest rise of the species is not on the temperature
    rise of the trace (:func:`t3.simulate.cantera_idt.is_on_temperature_rise`), so it is an event of the radicals alone.
    """
    FEW_SAMPLES = 'fewer than two samples'
    SMALL_RISE = 'temperature rise under 50 K'
    NO_RADICAL_LABEL = 'no radical label'
    ALL_ZERO = 'all-zero trace'
    STALLED = 'the solver stood still at every sample'
    LATE_INDEX = 'steepest rise in the last 9 samples'
    BEFORE_1E_12_S = 'steepest rise before 1e-12 s'
    NO_GROWTH = 'peak under 100 times the first sample'
    BELOW_RADICAL_FLOOR = 'peak under MIN_RADICAL_PEAK_MOLE_FRACTION'
    HORIZON_ENDED = 'trace ended while the mixture was still heating'
    APART_FROM_HEATING = 'steepest rise of the species outside the temperature rise'


def _steepest_rise_index(times: np.ndarray, values: np.ndarray) -> int | None:
    """
    Return the index of the steepest rise of ``values`` over ``times``: the argmax of the forward difference
    quotient over the samples that count, or ``None`` if the solver stood still at every one
    (:func:`t3.utils.cantera_network.slope_counts`) or if there is one sample alone.

    Args:
        times (np.ndarray): The sample times.
        values (np.ndarray): The sampled quantity, one value per time.
    """
    counting = np.flatnonzero(counting_samples(times)[:-1])
    if not len(counting):
        return None
    return int(counting[np.argmax(np.diff(values)[counting] / np.diff(times)[counting])])


def _is_late_index(index: int, times: np.ndarray, values: np.ndarray) -> bool:
    """
    The late-index rule: whether a trace has fewer than 10 samples from its steepest rise on, that one included.

    Samples between which the solver stood still are one sample here, however many they are, so only the steps over
    which it moved are counted. ``index`` is never at a stall, but the steepest rise can be: if the last samples of a
    run are all at stalls, ``index`` is far before its end. So the trace is judged from the later of the two.

    Args:
        index (int): The steepest-rise index that :func:`_steepest_rise_index` found.
        times (np.ndarray): The sample times.
        values (np.ndarray): The sampled quantity, one value per time.
    """
    steps = np.diff(times)
    moved = np.flatnonzero(slope_counts(times[:-1], np.inf, steps))
    steepest = moved[np.argmax(np.diff(values)[moved] / steps[moved])]
    return 1 + np.count_nonzero(moved >= max(index, steepest)) < 10


def find_steepest_heating(times: np.ndarray, temperatures: np.ndarray) -> tuple[int | None, Refusal | None]:
    """
    Find the steepest rise of the temperature, and judge whether it is an ignition. All adapters that take an ignition time
    from the temperature use this one rule.

    Args:
        times (np.ndarray): The sample times.
        temperatures (np.ndarray): The temperature in K, one value per time.

    Returns:
        tuple[int | None, Refusal | None]: The sample of the steepest rise, ``None`` if no slope counts; and the first clause
        that says that it is no ignition, or ``None`` if it is one: no slope counts, the steepest rise is in the last
        9 samples, it is before 1e-12 s, or the temperature there is under 50 K above the first one.
    """
    index = _steepest_rise_index(times, temperatures)
    if index is None:
        return None, Refusal.STALLED
    if _is_late_index(index, times, temperatures):
        return index, Refusal.LATE_INDEX
    if float(times[index]) < 1e-12:
        return index, Refusal.BEFORE_1E_12_S
    if temperatures[index] - temperatures[0] < 50:
        return index, Refusal.SMALL_RISE
    return index, None


class CanteraBase(SimulateAdapter):
    """
    Base class for Cantera batch reactor simulation adapters.

    All shared functionality (setup, integration, SA extraction, equilibrium,
    half-life) lives here.  Concrete subclasses only need to:

    1. Set the class attribute ``cantera_reactor_type`` to the appropriate
       Cantera reactor type string.
    2. Set ``default_sa_atol`` and ``sa_atol_may_crawl``, and ``energy_on`` if
       the energy equation is on, see
       :class:`t3.simulate.adapter.SimulateAdapter`.
    3. Implement ``create_reactor()`` to return the desired ``ct.Reactor``.
    4. Optionally override ``get_idt_by_T()`` (the default computes
       max dT/dt; constant-T reactors should return empty lists).

    Args:
        t3 (dict): The T3.t3 attribute, which is a dictionary containing the t3 block from the input yaml or API.
        rmg (dict): The T3.rmg attribute, which is a dictionary containing the rmg block from the input yaml or API.
        paths (dict): The T3.paths attribute, which is a dictionary containing relevant paths.
        logger (Logger): Instance of T3's Logger class.
        atol (float): The user's absolute tolerance. With the energy on, a tighter one can be used, see :meth:`resolve_atol`.
        rtol (float): The relative tolerance used when integrating.
        observable_list (Optional[list]): Species used for SA. Entries are species labels as strings. Example: ['OH']
        sa_atol (float, optional): The absolute tolerance used when performing sensitivity analysis. ``None``: the adapter's own.
        sa_rtol (float, optional): The relative tolerance used when performing sensitivity analysis.
        global_observables (Optional[List[str]]): List of global observables ['IDT', 'ESR', 'SL'] used by Cantera adapters.

    Attributes:
        all_data (list): List containing the following RMG GenericData objects grouped as a tuple:
                         time, data_list, reaction_sensitivity_data, thermodynamic_sensitivity_data
        atol (float): The absolute tolerance used when integrating.
        cantera_reactor_type (str): String specifying the type of Cantera reactor to use.
        cantera_simulation (ct.ReactorNet): Cantera reactor net object.
        conditions (list): List whose entries are reaction conditions for simulation.
        given_atol (float): The user's absolute tolerance.
        global_observables (List[str]): List of global observables ['IDT', 'ESR', 'SL'] used by Cantera adapters.
        inert_list (list): List of possible inert species in the model.
        inert_index_list (list): List of indices corresponding to the inert species present in the model.
        initialconds (dict): Key is the Cantera species. Value is the amount that the input gives, which may be a range.
                             The mixture of each condition is its ``mol_frac``.
        logger (Logger): Instance of T3's Logger class.
        model (ct.Solution): Cantera solution object for the mechanism.
        num_ct_reactions (int): Number of reactions in the model.
        num_ct_species (int): Number of species in the model.
        observable_list (list): Species used for SA. Entries are species labels as strings. Example: ['OH']
        paths (dict): The T3.paths attribute, which is a dictionary containing relevant paths.
        rmg (dict): The T3.rmg attribute, which is a dictionary containing the rmg block from the input yaml or API.
        rtol (float): The relative tolerance used when integrating.
        rxn_identifier_lookup (dict): Keys are reactions (str). Values are index in the model.
        second_tries (dict): The index of each condition whose results are those of a second try, see
                             :func:`t3.utils.cantera_network.run_with_second_try`, and the absolute tolerance of that try.
        sa_atol (float): The absolute tolerance with which each simulation with sensitivity analysis begins.
        sa_rtol (float): The relative tolerance used when performing sensitivity analysis.
        sa_second_try (dict, optional): What :meth:`simulate` did after a run with SA that crawled or stood still, see
                                        :class:`t3.simulate.adapter.SimulateAdapter`.
        sensitive_species (list): List of sensitive species. Entries are strings that include the RMG index.
        spc_identifier_lookup (dict): Keys are species (str). Values are index in the model.
        t3 (dict): The T3.t3 attribute, which is a dictionary containing the t3 block from the input yaml or API.
    """

    cantera_reactor_type: str = ''
    gas_only = True
    needs_termination_time = True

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
        self.observable_list = observable_list or list()
        self.sa_atol = self.resolve_sa_atol(sa_atol)
        self.sa_rtol = sa_rtol
        self.global_observables = global_observables

        # initialize other attributes
        self.sensitive_species = list()
        self.initialconds = dict()
        self.all_data = list()
        self.second_tries: dict[int, float] = dict()

        self.model = None
        self.cantera_simulation = None
        self.conditions = list()
        self.inert_list = ['He', 'Ne', 'Ar', 'Kr', 'Xe', 'N2']
        self.inert_index_list = list()

        self.num_ct_reactions = None
        self.num_ct_species = None

        self.set_up()

    @abstractmethod
    def create_reactor(self):
        """
        Create and return the Cantera reactor object.
        Called after ``self.model`` state (TPX or TDX) has been set.

        Returns:
            A Cantera reactor object (e.g., ct.IdealGasReactor, ct.IdealGasConstPressureReactor).
        """
        pass

    def set_up(self):
        """
        Read in the Cantera input file and set up the empty attributes initialized in the init method.
        Each reactor of :meth:`expand_reactors` is one condition, up to its own termination time.
        The reactor conditions are converted to SI here (P from bar to Pa, termination time to s),
        since the condition objects carry SI values only.
        """
        fix_cantera(self.paths['cantera annotated'])
        self.model = load_model(self.paths['cantera annotated'], report=True,
                                iteration_folder=self.paths.get('iteration'), logger=self.logger)
        self.num_ct_reactions = len(self.model.reactions())
        self.num_ct_species = len(self.model.species())

        # create list of indices of the inerts
        for i, species in enumerate(self.model.species()):
            if species.name in self.inert_list:
                self.inert_index_list.append(i)

        self.spc_identifier_lookup = {}
        for i, spc in enumerate(self.model.species()):
            self.spc_identifier_lookup[spc.name] = i

        self.rxn_identifier_lookup = {}
        for i, rxn in enumerate(self.model.reactions()):
            self.rxn_identifier_lookup[rxn.equation] = i

        # set initial conditions and find any species for SA
        names = dict()
        for input_species in self.rmg['species']:
            label = input_species['label']
            matches = match_species_label(label, self.model.species_names)
            if len(matches) == 0:
                raise ValueError(
                    f"Species '{label}' not found in the Cantera model. "
                    f"Available species: {[s.name for s in self.model.species()]}")
            if len(matches) > 1:
                raise ValueError(
                    f"Ambiguous species label '{label}' matches multiple model species: "
                    f"{matches}. "
                    f"Use the full Cantera name including the index suffix.")
            if matches[0] in self.initialconds:
                raise ValueError(f"The input species label '{label}' gives a second input entry for the model "
                                 f"species '{matches[0]}'. A species may have only one input entry.")
            self.initialconds[matches[0]] = input_species['concentration']
            names[label] = matches[0]

            if label in self.observable_list:
                self.sensitive_species.append(matches[0])

        self.warn_of_constant_species()
        for reactor in self.expand_reactors():
            reaction_time = convert_termination_time_to_seconds(reactor['termination_time'])
            mol_frac = {names[spc['label']]: spc['concentration'] for spc in reactor['species_list']}
            self.conditions.extend(generate_cantera_conditions(
                reactor_type_list=[self.cantera_reactor_type], reaction_time_list=([reaction_time], 's'),
                mol_frac_list=[mol_frac], T0_list=([reactor['T']], 'K'), P0_list=([reactor['P'] * 1e5], 'Pa')))

    def generate_conditions(self,
                            reactor_type_list: list[tuple],
                            reaction_time_list: list[tuple],
                            mol_frac_list: list[dict],
                            T0_list: tuple | None = None,
                            P0_list: tuple | None = None,
                            V0_list: tuple | None = None,
                            ):
        """
        Saves all the reaction conditions.

        Args:
            reactor_type_list (list): A list of strings specifying the type of supported Cantera reactor:
                                      IdealGasReactor: A constant volume, zero-dimensional reactor for ideal gas mixtures
                                      IdealGasConstPressureReactor: A homogeneous, constant pressure, zero-dimensional reactor
                                                                    for ideal gas mixtures
            reaction_time_list (tuple): A tuple object giving the ([list of reaction times], units)
            mol_frac_list (list): A list of molfrac dictionaries with species object keys
                               and mole fraction values

            To specify the system for an ideal gas, 2 of the following 3 parameters must be defined:
                T0_list (tuple): A tuple giving the ([list of initial temperatures], units)
                P0_list (tuple): A tuple giving the ([list of initial pressures], units)
                V0_list (tuple): A tuple giving the ([list of initial specific volumes], units)

        Raises:
            ValueError: If both pressures and specific volumes are given.
        """
        if P0_list is not None and V0_list is not None:
            raise ValueError('A condition takes a pressure or a specific volume beside its temperature, not both.')
        self.conditions = generate_cantera_conditions(reactor_type_list,
                                                      reaction_time_list,
                                                      mol_frac_list,
                                                      T0_list,
                                                      P0_list,
                                                      V0_list,
                                                      )

    def _get_initial_state(self, condition):
        """
        Extract T0, P0, V0 from a condition object.

        Args:
            condition: A Cantera condition object.

        Returns:
            Tuple of (T0, P0, V0) where exactly one of P0 or V0 is None.
        """
        T0 = condition.T0.value_si
        try:
            V0 = condition.V0.value_si
            P0 = None
        except AttributeError:
            P0 = condition.P0.value_si
            V0 = None
        return T0, P0, V0

    def reinitialize_simulation(self,
                                T0=None,
                                P0=None,
                                X0=None,
                                V0=None,
                                ):
        """
        Re-initializes the cantera solution object (self.model) and cantera reactor object (self.cantera_reactor).
        This method is called at the start of other methods in this class.

        Args:
            T0 (float): Initial temperature in Kelvin.
            P0 (float): Initial pressure in Pascals.
            X0 (dict): Initial mole fractions.
            V0 (float): Initial specific volume in m^3/kg.
        """
        # assign initial conditions
        if V0 is None:
            self.model.TPX = T0, P0, X0
        elif P0 is None:
            self.model.TDX = T0, 1 / V0, X0

        self.cantera_reactor = self.create_reactor()
        # Run this individual condition as a simulation
        self.cantera_simulation = ct.ReactorNet([self.cantera_reactor])

        # set simulation tolerance
        self.cantera_simulation.atol = self.atol
        self.cantera_simulation.rtol = self.rtol

        if self.sensitive_species:
            # Add all the reactions as part of SA
            for i in range(self.num_ct_reactions):
                self.cantera_reactor.add_sensitivity_reaction(i)
            # add all species enthalpies as part of SA
            for i in range(self.num_ct_species):
                self.cantera_reactor.add_sensitivity_species_enthalpy(i)
            # Set the tolerances for the sensitivity coefficients
            self.cantera_simulation.atol_sensitivity = self.sa_atol
            self.cantera_simulation.rtol_sensitivity = self.sa_rtol

    def integrate(self, condition) -> Iterator[None]:
        """
        Integrate the reactor network of one condition: a generator that yields at each sample to store.
        The samples are the solver's own steps, and the last one is at the reaction time.
        A subclass overrides it to end by another rule than the reaction time.

        Args:
            condition: A Cantera condition object.
        """
        end = condition.reaction_time.value_si
        while self.cantera_simulation.time < end:
            step_within(self.cantera_simulation, end)
            yield

    def simulate(self):
        """
        Simulate the mechanism and store all results to the all_data attribute.
        If one condition ends with an error, ``all_data`` is empty.
        With the energy on, a condition at which the solver stops with an error, or stands still without SA, gets one
        second try at a tighter tolerance, see :func:`t3.utils.cantera_network.run_with_second_try` and
        :attr:`second_tries`.
        With the energy on, a condition whose run with SA stands still, or crawls after its ignition, runs once more
        from its start with the absolute tolerance of the coefficients times ``atol_second_try_factor``. All later
        conditions of this simulation run at that tolerance too, and there is no third one. :attr:`sa_atol` stays as it
        is, so the next simulation begins with it.

        Raises:
            SolverStalledError: If a run with SA stands still or crawls (:func:`check_solver_progress`) and may not run
                again at a looser tolerance, or if the solver stops with an error, twice, at the looser one.
            SolverStandsStillError: If a run without SA at a given temperature stands still (:func:`check_run_moves`).
            SolverStoppedError: If the solver stops, or stands still, in the second try too.
        """
        if self.sensitive_species:
            self.logger.info(f'Running a simulation with SA using {self.__class__.__name__}, '
                             f'sensitivity atol = {self.sa_atol:g}...')
        else:
            self.logger.info(f'Running a simulation using {self.__class__.__name__}...')
        self.report_atol()
        self.report_mixture(self.initialconds)

        self.all_data, self.second_tries, self.sa_second_try = list(), dict(), None
        all_data, second_tries, sa_second_try = list(), dict(), None
        sa_atol = self.sa_atol
        for i, condition in enumerate(self.conditions):
            result = None
            try:
                result = self._run_condition(condition, sa_atol)
            except SolverStalledError as e:
                if not self._may_run_looser(sa_atol):
                    raise
                # As decimal numbers, since 1e-6 * 100 is not 1e-4.
                sa_atol = float(Decimal(str(sa_atol)) * Decimal(str(self.t3['sensitivity']['atol_second_try_factor'])))
                sa_second_try = {'atol': sa_atol, 'first_atol': self.sa_atol,
                                 'from_condition': self._describe_condition(condition),
                                 'conditions': f'{len(self.conditions) - i} of {len(self.conditions)}'}
                self.logger.warning(f'{e} T3 makes this run once more from its start, with sensitivity '
                                    f'atol = {sa_atol:g}, and so all later conditions of this simulation. '
                                    f'The condition: {self._describe_condition(condition)}.')
            if result is None:  # Not in the except block, where the error still holds the data of the first run.
                result = self._run_condition(condition, sa_atol)
            condition_data, second_try_atol = result
            if second_try_atol is not None:
                second_tries[i] = second_try_atol
            all_data.append(condition_data)
        self.all_data, self.second_tries, self.sa_second_try = all_data, second_tries, sa_second_try

    def _may_run_looser(self, sa_atol: float) -> bool:
        """
        Whether a run with SA that stands still or crawls at ``sa_atol`` runs again at a looser tolerance: once in a
        simulation, and with the energy on only. At a given temperature the default is tight on purpose, and a looser
        one can change the ranking.
        """
        return self.energy_on and sa_atol == self.sa_atol

    def _run_condition(self, condition, sa_atol: float) -> tuple[tuple[GenericData, list, list, list], float | None]:
        """
        Simulate one condition, with the energy on also in a second try after an error of the solver, see
        :meth:`simulate`.

        Args:
            condition: A Cantera condition object.
            sa_atol (float): The absolute tolerance of the sensitivity coefficients.

        Returns:
            tuple[tuple[GenericData, list, list, list], float | None]: The entry of the condition in :attr:`all_data`,
            and the absolute tolerance of the second try after an error of the solver, ``None`` if there was none.
        """
        run = partial(self._simulate_condition, condition, sa_atol=sa_atol)
        if not self.energy_on:
            try:
                return run(self.atol), None
            except SolverStandsStillError as e:
                # The error stops T3, so its log has to say why.
                self.logger.error(f'{e} The condition: {self._describe_condition(condition)}.')
                raise
        try:
            return run_with_second_try(run, self.atol, self._describe_condition(condition), self.logger)
        except SolverStoppedError as e:
            if sa_atol == self.sa_atol:
                raise
            raise SolverStalledError(f'The simulation with sensitivity analysis crawled or stood still, and failed at '
                                     f'the looser sensitivity atol = {sa_atol:g} too. {e}') from e

    def _simulate_condition(self, condition, atol: float, sa_atol: float) -> tuple[GenericData, list, list, list]:
        """
        Simulate one condition from its start.

        Args:
            condition: A Cantera condition object.
            atol (float): The absolute tolerance of this run.
            sa_atol (float): The absolute tolerance of its sensitivity coefficients.

        Returns:
            tuple[GenericData, list, list, list]: The entry of the condition in :attr:`all_data`.
        """
        species_names_list = [species.name for species in self.model.species()]
        species_indices = [self.model.species_index(name) for name in species_names_list]

        # Set Cantera simulation conditions
        T0, P0, V0 = self._get_initial_state(condition)
        self.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
        if atol != self.atol:
            self.cantera_simulation.atol = atol
        if sa_atol != self.sa_atol:
            self.cantera_simulation.atol_sensitivity = sa_atol

        # Initialize the variables to be saved
        times = []
        temperature = []
        pressure = []
        species_data = []
        kinetic_sensitivity_data = []
        thermo_sensitivity_data = []

        for _ in self.integrate(condition):
            times.append(self.cantera_simulation.time)
            temperature.append(self.cantera_reactor.T)
            pressure.append(self.cantera_reactor.thermo.P)
            # Index the full mole-fraction array rather than cantera's multi-species
            # __getitem__, which calls ndarray.resize() and trips numpy 2.x refcheck.
            species_data.append(self.cantera_reactor.thermo.X[species_indices])

            if self.sensitive_species:
                check_solver_progress(times, temperature, pressure[-1], sa_atol,
                                      end=condition.reaction_time.value_si if self.energy_on else None,
                                      logger=self.logger, runs_again=self._may_run_looser(sa_atol))
                kin_sa, thermo_sa = self.get_present_coefficients(condition)
                kinetic_sensitivity_data.append(kin_sa.ravel())
                thermo_sensitivity_data.append(thermo_sa.ravel())
            else:
                check_run_moves(times, temperature[-1], pressure[-1])

        # Convert species_data and sensitivity data to numpy arrays
        species_data = np.array(species_data)
        kinetic_sensitivity_data = np.array(kinetic_sensitivity_data)
        thermo_sensitivity_data = np.array(thermo_sensitivity_data)

        # Re-save data into generic data objects
        time = GenericData(label='Time',
                           data=times,
                           units='s')
        temperature = GenericData(label='Temperature',
                                  data=temperature,
                                  units='K')
        pressure = GenericData(label='Pressure',
                               data=pressure,
                               units='Pa')
        condition_data = [temperature, pressure]

        for index, species in enumerate(self.model.species()):
            species_generic_data = GenericData(label=species.name,
                                               species=species,
                                               data=species_data[:, index],
                                               index=index,
                                               )
            condition_data.append(species_generic_data)

        # save kinetic data as generic data object
        reaction_sensitivity_data = []
        for index, species in enumerate(self.sensitive_species):
            for j in range(self.num_ct_reactions):
                reaction_sensitivity_generic_data = GenericData(
                    label='dln[{0}]/dln[k{1}]: {2}'.format(species, j + 1, self.model.reactions()[j]),
                    species=species,
                    reaction=self.model.reactions()[j],
                    data=kinetic_sensitivity_data[:, self.num_ct_reactions * index + j],
                    index=j + 1,
                )
                reaction_sensitivity_data.append(reaction_sensitivity_generic_data)

        # save thermo data as generic data object
        thermodynamic_sensitivity_data = []
        for index, species in enumerate(self.sensitive_species):
            for j in range(self.num_ct_species):
                thermo_sensitivity_generic_data = GenericData(
                    label='dln[{0}]/dH[{1}]'.format(species, self.model.species()[j].name),
                    species=species,
                    data=thermo_sensitivity_data[:, self.num_ct_species * index + j],
                    index=j + 1,
                )
                thermodynamic_sensitivity_data.append(thermo_sensitivity_generic_data)

        return time, condition_data, reaction_sensitivity_data, thermodynamic_sensitivity_data

    def get_present_coefficients(self, condition) -> tuple[np.ndarray, np.ndarray]:
        """
        The sensitivity coefficients of the mole fractions of the sensitive species at the present time of the simulation.
        Cantera gives those of the mass fractions. From them, over the species i that are not inert:
        d ln x_k = d ln w_k - sum_i (d ln w_i) * x_i.

        Args:
            condition: A Cantera condition object.

        Returns:
            tuple[np.ndarray, np.ndarray]: The coefficients to the rates and to the enthalpies, one row per sensitive species.
        """
        mass_frac_sa = self.cantera_simulation.sensitivities()
        if condition.reactor_type == 'IdealGasReactor':
            # Rows: mass, volume, internal energy/temperature, then species
            mass_frac_sa = mass_frac_sa[3:, :]
        elif condition.reactor_type == 'IdealGasConstPressureReactor':
            # Rows: mass, enthalpy/temperature, then species
            mass_frac_sa = mass_frac_sa[2:, :]
        else:
            raise NotImplementedError(
                f'Reactor type {condition.reactor_type!r} is not supported for SA. '
                f'Supported: IdealGasReactor, IdealGasConstPressureReactor.')

        # Weight each species row by its current mole fraction
        mass_frac_sa *= self.cantera_reactor.thermo.X[:, np.newaxis]

        # Non-inert correction (vectorized sum over non-inert species)
        non_inert_mask = np.ones(self.num_ct_species, dtype=bool)
        non_inert_mask[self.inert_index_list] = False

        if not np.all(np.isfinite(mass_frac_sa)):
            logging.getLogger(__name__).warning(
                'NaN/inf detected in mass fraction SA matrix — check for numerical issues')
        correction = mass_frac_sa[non_inert_mask].sum(axis=0)

        n_parameters = self.num_ct_reactions + self.num_ct_species
        raw = np.array([[self.cantera_simulation.sensitivity(species, j) for j in range(n_parameters)]
                        for species in self.sensitive_species])
        return tuple(np.split(raw - correction, [self.num_ct_reactions], axis=1))

    def get_mole_fractions(self, condition_index: int, times: list[float]) -> np.ndarray:
        """
        Run one condition again, the state alone, with the model as it is now, for a finite difference.
        The reactor and the network are built anew; the stored results of :meth:`simulate` stay.
        The tolerances are tighter than those of :meth:`simulate`: the mole fractions of two runs differ by as little as 1e-6,
        and with the energy on the change of a parameter can be as small as 1e-7.

        Args:
            condition_index (int): The index of the condition.
            times (list[float]): The times in seconds, ascending.

        Returns:
            np.ndarray: The mole fractions, one row per time and one column per species.
        """
        condition = self.conditions[condition_index]
        T0, P0, V0 = self._get_initial_state(condition)
        sensitive_species, self.sensitive_species = self.sensitive_species, list()
        try:
            self.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
        finally:
            self.sensitive_species = sensitive_species
        atol, rtol = (1e-28, 1e-11) if self.energy_on else (1e-22, 1e-10)
        self.cantera_simulation.atol = min(self.atol, atol)
        self.cantera_simulation.rtol = min(self.rtol, rtol)
        mole_fractions = list()
        for time in times:
            self.cantera_simulation.advance(time)
            mole_fractions.append(self.cantera_reactor.thermo.X)
        return np.array(mole_fractions)

    def get_sa_coefficients(self):
        """
        Obtain the SA coefficients.

        Returns:
             sa_dict (dict): Keys are ``'time'``, ``'kinetics'``, ``'thermo'``.
                             Each value is a **list** (one entry per simulation condition).

                             ``sa_dict['time'][i]``      – time array for condition *i*.
                             ``sa_dict['kinetics'][i]``   – dict mapping observable label →
                                                            {reaction_index (int): coeff array}.
                             ``sa_dict['thermo'][i]``     – dict mapping observable label →
                                                            {species_name (str): coeff array}.
        """
        sa_dict = {'kinetics': [], 'thermo': [], 'time': []}

        for condition_data in self.all_data:
            time, data_list, reaction_sensitivity_data, thermodynamic_sensitivity_data = condition_data
            sa_dict['time'].append(time.data)

            condition_kinetics = dict()
            for rxn in reaction_sensitivity_data:
                observable_label = get_observable_label_from_header(rxn.label)
                if observable_label not in condition_kinetics:
                    condition_kinetics[observable_label] = dict()
                parameter = get_parameter_from_header(rxn.label)
                parameter = int(parameter[1:])
                condition_kinetics[observable_label][parameter] = rxn.data
            sa_dict['kinetics'].append(condition_kinetics)

            condition_thermo = dict()
            for spc in thermodynamic_sensitivity_data:
                observable_label = get_observable_label_from_header(spc.label)
                if observable_label not in condition_thermo:
                    condition_thermo[observable_label] = dict()
                parameter = get_parameter_from_header(spc.label)
                condition_thermo[observable_label][parameter] = spc.data
            sa_dict['thermo'].append(condition_thermo)

        return sa_dict

    def get_idt_by_T(self):
        """
        Finds the ignition point by approximating dT/dt as a first order forward difference
        and then finds the point of maximum slope. A slope at which the solver stood still does not count
        (:func:`t3.utils.cantera_network.slope_counts`).

        A mixture that did not ignite within the run has no ignition time: :func:`find_steepest_heating` judges the
        steepest rise as it does for the ignition adapters. The log gets one warning for such a condition, with the
        reason. A mixture so dilute that it ignites with a rise under 50 K is refused too.

        Returns:
            idt_dict (dict): Dictionary whose keys are 'idt' and 'idt_index' and whose values are lists of
                             the ignition delay time in seconds (the time of the sample after the steepest rise)
                             and the index of the steepest rise respectively; both are None for a condition that
                             did not ignite, and, without a warning, for one that has no slope that counts.
        """
        idt_dict = {'idt': list(),
                    'idt_index': list(),
                    }
        for i, (time, data_list, _, _) in enumerate(self.all_data):
            index, refusal = find_steepest_heating(np.asarray(time.data), np.asarray(data_list[0].data))
            if refusal is not None:
                if index is not None:
                    self._warn_of_no_ignition(self.conditions[i], data_list, index, refusal)
                index = None
            idt_dict['idt_index'].append(index)
            idt_dict['idt'].append(None if index is None else time.data[index + 1])

        return idt_dict

    def _describe_condition(self, condition) -> str:
        """
        The temperature and the pressure (or the specific volume) at the start of a condition, for the log. If the input
        has a range of amounts, so that the conditions differ in their mixture, also the mixture, in mole fractions.
        """
        T0, P0, V0 = self._get_initial_state(condition)
        text = f'T = {T0:g} K, ' + (f'P = {P0 / 1e5:g} bar' if V0 is None else f'V = {V0:g} m^3/kg')
        if any(isinstance(amount, (list, tuple)) for amount in self.initialconds.values()):
            total = sum(condition.mol_frac.values())
            text += f', {format_mixture({name: amount / total for name, amount in condition.mol_frac.items()})}'
        return text

    def _warn_of_no_ignition(self, condition, data_list: list[GenericData], index: int, refusal: Refusal) -> None:
        """
        Say in the log why a condition has no ignition time, and how much is left of the species of the starting mixture that has the
        largest amount, inert gases and O2 not counted.

        Args:
            condition: A Cantera condition object.
            data_list (list[GenericData]): The temperature, the pressure and the mole fraction of each species over the run.
            index (int): The sample of the steepest temperature rise.
            refusal (Refusal): Why it is no ignition.
        """
        rise = data_list[0].data[index] - data_list[0].data[0]
        message = (f'{self.__class__.__name__} gives no ignition time at {self._describe_condition(condition)}: {refusal.value}. '
                   f'The temperature at the steepest rise is {rise:.4g} K above the start')
        reactants = {name: x for name, x in condition.mol_frac.items()
                     if x and remove_numeric_parentheses(name) not in self.inert_list
                     and self.model.species(name).composition != {'O': 2}}
        if reactants:
            name = max(reactants, key=reactants.get)
            # In a closed reactor the amount goes with the mass fraction; the mole fraction moves with the number of moles too.
            weights = dict(zip(self.model.species_names, self.model.molecular_weights))
            start = reactants[name] / sum(x * weights[species] for species, x in condition.mol_frac.items() if x)
            fractions = {species.label: species.data[-1] for species in data_list[2:]}
            left = fractions[name] / sum(x * weights[species] for species, x in fractions.items()) / start
            message += f'; {left:.5g} of {name} is left at the end of the run'
        self.logger.warning(f'{message}.')

    def find_equilibrium(self,
                         constrained_state_vars: str,
                         ):
        """
        Args:
            constrained_state_vars (str): One of the following options supported by Cantera:
                                           'TP','TV','HP','SP','SV','UV'

        Returns:
              equilibrium_dictionaries (list[dict]): List whose entries are the mole fraction dictionaries of the
                                                     equilibrated model.
        """
        equilibrium_dictionaries = list()
        for condition in self.conditions:
            T0, P0, V0 = self._get_initial_state(condition)
            self.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
            self.model.equilibrate(constrained_state_vars)
            equilibrium_dictionaries.append(self.model.mole_fraction_dict())

        return equilibrium_dictionaries

    def get_t50(self,
                species: str,
                criteria: str | None = 'mass_frac',
                ):
        """
        Finds the half-life in seconds of the given species on either a mole fraction or mass fraction basis. Uses the
        initial conditions and reactor type when the class was initialized.

        Args:
            species (str): Cantera species name
            criteria (str): 'mol_frac' (50% reduction in X) or 'mass_frac' (50% reduction in Y)

        Returns:
            t50_list (list): List whose entries are the time [sec] of 50% conversion from initial amount.

        Raises:
            SolverStandsStillError: If the solver stands still, see :func:`check_run_moves`. There is no second try.
        """
        t50_list = list()
        spc_index = self.spc_identifier_lookup[species]

        for condition in self.conditions:
            T0, P0, V0 = self._get_initial_state(condition)
            self.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
            if criteria == 'mol_frac':
                x0 = self.model.X[spc_index]
            elif criteria == 'mass_frac':
                x0 = self.model.mass_fraction_dict()[species]
            else:
                raise ValueError(f'Invalid criteria: {criteria}')

            found, times = False, list()
            for _ in self.integrate(condition):
                times.append(self.cantera_simulation.time)
                check_run_moves(times, self.cantera_reactor.T, self.cantera_reactor.thermo.P)
                if criteria == 'mol_frac':
                    x1 = self.model.X[spc_index]
                else:
                    x1 = self.model.mass_fraction_dict()[species]

                if x1 < x0 * 0.5:
                    found = True
                    break
            t50_list.append(self.cantera_simulation.time if found
                            else condition.reaction_time.value_si)

        return t50_list
