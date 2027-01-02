"""
t3 utils cantera_network module

What the simulate adapters and the flux diagrams share on loading a Cantera model and on stepping a ``ReactorNet``.
"""

import contextlib
import gc
import logging
import math
import os
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field
from decimal import Decimal
from typing import Any

import cantera as ct
import numpy as np

from t3.common import save_yaml_file
from t3.logger import Logger

py_logger = logging.getLogger(__name__)

# The jumps of cp/R, h/RT and s/R at the switch temperature of a species, see join_thermo().
THERMO_JUMP_FLOOR = 1e-10  # Up to here the two ranges meet already.
THERMO_JUMP_LIMIT = 1e-2  # From here on the data of the species has a fault, which T3 does not hide.

# A solver step under this part of the time is a stall, see slope_counts(). In the 2,000 traces of T3's ignition tests the
# smallest step within five samples of an ignition is 4e-11 of its time.
STALL_LIMIT = 1e-12

# The criterion for the steady state of a stirred reactor, see steady_state_samples().
STEADY_STATE_RTOL = 1e-6
STEADY_STATE_MIN_MOLE_FRACTION = 1e-9
STEADY_STATE_MIN_RESIDENCE_TIMES = 5
STEADY_STATE_MAX_RESIDENCE_TIMES = 100
# The same for a species whose sensitivity coefficients were asked for: its own mole fraction if it is under the minimum above, where
# 1e-6 of it is often the noise of the solver, and its coefficients, as a part of the largest one. This one counts as at least 0.01,
# the default SA_threshold: a species with smaller ones, e.g. an inert one, gives T3 nothing to choose.
STEADY_STATE_TRACE_RTOL = 1e-4
STEADY_STATE_COEFFICIENT_RTOL = 1e-3
STEADY_STATE_MIN_LARGEST_COEFFICIENT = 0.01

# A run stands still when this many steps in a row move the time by no more than this part of the time since the start.
STALL_STEPS = 500
STALL_FRACTION = 1e-9
# A run with sensitivities and the energy on crawls when this many steps in a row change the temperature by less than
# CRAWL_MAX_CHANGE (K), it is over CRAWL_MIN_RISE (K) above its start, and at the pace of these steps it has more than
# CRAWL_MAX_STEPS_LEFT to its end.
CRAWL_STEPS = 5000
CRAWL_MAX_CHANGE = 1.0
CRAWL_MIN_RISE = 400.0
CRAWL_MAX_STEPS_LEFT = 1e6

# The second try after an error of the solver has the absolute tolerance of the first one over this, see run_with_second_try().
SECOND_TRY_DIVISOR = 100


class NoSteadyStateError(RuntimeError):
    """A stirred reactor did not come to a steady state."""


class SolverStalledError(RuntimeError):
    """
    In a run with sensitivities, the solver goes on taking steps, but the time does not move, or so little that the run
    would not come to its end. A closed reactor with the energy on has a second try at a looser tolerance of the
    coefficients, see :meth:`t3.simulate.cantera_base.CanteraBase.simulate`; the error then says that this one failed
    too.
    """


class SolverStandsStillError(ct.CanteraError):
    """
    In a run without sensitivities, the solver goes on taking steps, but the time does not move. It counts as an error
    of a solver step, see :func:`run_with_second_try`.
    """
    from_solver_step = True


class SolverStoppedError(ct.CanteraError):
    """The solver ended a run with an error, or stood still in it, and in the second try at a tighter tolerance too."""


@contextlib.contextmanager
def solver_step() -> Iterator[None]:
    """
    Take the steps of the solver in this context, so that :func:`run_with_second_try` can tell an error of a step from any other
    ``ct.CanteraError``, e.g. of a mixture with a species that is not in the model. The error gets a mark and goes on as it is.
    """
    try:
        yield
    except ct.CanteraError as e:
        e.from_solver_step = True
        raise


def run_with_second_try(run: Callable[[float], Any],
                        atol: float,
                        point: str,
                        logger: logging.Logger | Logger | None,
                        stops_t3: bool = True,
                        ) -> tuple[Any, float | None]:
    """
    Make a run, and if a step of the solver ends with an error, or the solver stands still (:func:`check_run_moves`),
    make it once more from its start at a tighter absolute tolerance. Any other error goes through, and so does a
    :class:`SolverStalledError`.

    Args:
        run (Callable): Makes the whole run, from the loading or the setting of the mixture on, at the absolute tolerance that it is
            given, and takes its steps in :func:`solver_step`. What it returns is all that is kept of it.
        atol (float): The absolute tolerance of the first try.
        point (str): The condition with T and P, for the log and the error.
        logger (Logger | None): Gets one warning for a second try, and the error if it fails. ``None``: no lines.
        stops_t3 (bool, optional): Whether T3 stops if the second try fails. If the caller catches the error and goes
            on, the log gets a warning that says so in place of the error.

    Returns:
        tuple[Any, float | None]: What ``run`` returned, and the tolerance of the second try, ``None`` if there was none.

    Raises:
        SolverStoppedError: If a step of the second try ends with an error, or the solver stands still in it, too.
    """
    def what_happened(error: ct.CanteraError) -> str:
        return 'stood still' if isinstance(error, SolverStandsStillError) else 'stopped with an error'

    try:
        return run(atol), None
    except ct.CanteraError as e:
        if not getattr(e, 'from_solver_step', False):
            raise
        first = what_happened(e)
    second_atol = float(Decimal(str(atol)) / SECOND_TRY_DIVISOR)  # As a decimal number, since 1e-20 / 100 is not 1e-22.
    if logger is not None:
        logger.warning(f'The solver {first} at {point}, with atol = {atol:g}. T3 makes this run once more from its '
                       f'start, with atol = {second_atol:g}.')
    try:
        return run(second_atol), second_atol
    except ct.CanteraError as e:
        if not getattr(e, 'from_solver_step', False):
            raise
        second = what_happened(e)
        message = (f'The solver {first} at {point}, with atol = {atol:g} and {"again" if second == first else second} '
                   f'with atol = {second_atol:g}. No results are taken from this run. The error of the solver: '
                   f'{" ".join(str(e).replace("*", " ").split())}')
        if logger is not None and stops_t3:
            logger.error(message)  # The error stops T3, so its log has to say why.
        elif logger is not None:
            logger.warning(f'T3 goes on without this run. {message}')
        raise SolverStoppedError(message) from e


def _stands_still(times: Sequence[float], start: float = 0.0) -> bool:
    """
    Whether the last ``STALL_STEPS`` steps of a run moved the time by no more than ``STALL_FRACTION`` of the time since
    its start. So a run that never leaves its start stands still too.

    Args:
        times (Sequence[float]): The time after each solver step so far, in seconds.
        start (float, optional): The time at which the run started, in seconds.
    """
    return len(times) > STALL_STEPS and times[-1] - times[-1 - STALL_STEPS] <= STALL_FRACTION * (times[-1] - start)


def check_run_moves(times: Sequence[float], temperature: float, pressure: float, start: float = 0.0) -> None:
    """
    End a run without sensitivities that stands still, see :func:`_stands_still`. Call it after each solver step.
    For a run with sensitivities, there is :func:`check_solver_progress`.

    Args:
        times (Sequence[float]): The time after each solver step so far, in seconds.
        temperature (float): The present temperature in K.
        pressure (float): The present pressure in Pa.
        start (float, optional): The time at which the run started, in seconds.

    Raises:
        SolverStandsStillError: If the run stands still. The log gets no line here: with a second try, the run goes on.
    """
    if _stands_still(times, start):
        raise SolverStandsStillError(
            f'The simulation stands still at t = {times[-1]:.10g} s, T = {temperature:.2f} K, '
            f'P = {pressure / 1e5:.4g} bar, after {len(times)} solver steps: the last {STALL_STEPS} of them moved the '
            f'time by no more than {STALL_FRACTION:g} of the time since the start.')


def check_solver_progress(times: list[float],
                          temperatures: list[float],
                          pressure: float,
                          sa_atol: float,
                          end: float | None = None,
                          logger: Logger | None = None,
                          runs_again: bool = False,
                          ) -> None:
    """
    End a run with sensitivities that stands still, or that crawls after its ignition. Call it after each solver step.

    Args:
        times (list[float]): The time after each solver step so far, in seconds. The run started at 0.
        temperatures (list[float]): The temperature after each solver step so far, in K. The first one stands for the start.
        pressure (float): The present pressure in Pa.
        sa_atol (float): The absolute tolerance of the sensitivity coefficients.
        end (float, optional): The end of the run in seconds, for a run with the energy on. ``None`` for a given temperature,
            which has no ignition to crawl after.
        logger (Logger, optional): T3's logger. The error ends the simulation, so the log has to say why.
        runs_again (bool, optional): Whether the caller makes this run once more. The log gets no error line here then.

    Raises:
        SolverStalledError: If the run stands still, see :func:`_stands_still`, or if it crawls, see ``CRAWL_STEPS``.
    """
    if _stands_still(times):
        # One known cause is a jump in a species' thermo that is over the limit of join_thermo().
        what = 'stands still'
        why = f'the last {STALL_STEPS} of them moved the time by no more than {STALL_FRACTION:g} of it'
    elif end is not None and len(times) > CRAWL_STEPS and temperatures[-1] - temperatures[0] > CRAWL_MIN_RISE \
            and abs(temperatures[-1] - temperatures[-1 - CRAWL_STEPS]) < CRAWL_MAX_CHANGE \
            and (end - times[-1]) * CRAWL_STEPS > CRAWL_MAX_STEPS_LEFT * (times[-1] - times[-1 - CRAWL_STEPS]):
        what = 'crawls after the ignition'
        steps_left = (end - times[-1]) * CRAWL_STEPS / (times[-1] - times[-1 - CRAWL_STEPS])
        why = f'at the pace of the last {CRAWL_STEPS} of them, {steps_left:.3g} more steps are left to its end at {end:g} s'
    else:
        return
    message = (f'The simulation with sensitivity analysis {what} at t = {times[-1]:.10g} s, T = {temperatures[-1]:.2f} K, '
               f'P = {pressure / 1e5:.4g} bar, with sensitivity atol = {sa_atol:g}, after {len(times)} solver steps: {why}. '
               f'No sensitivity coefficients are taken from this run. A looser atol in the sensitivity block may let it pass.')
    if not runs_again:
        (logger or py_logger).error(message)
    raise SolverStalledError(message)


@dataclass
class JoinedThermo:
    """
    What :func:`join_thermo` did to a model.

    Attributes:
        joined (int): The number of species whose two ranges were joined.
        left_alone (int): The number of species with nothing to join: the ranges meet already, or the thermo is not a NASA7
            of two ranges.
        over_limit (list[dict]): The species that were not joined because a jump is ``THERMO_JUMP_LIMIT`` or more: the
            name, the switch temperature in K and the jumps of cp/R, h/RT and s/R, the high range minus the low one.
    """
    joined: int = 0
    left_alone: int = 0
    over_limit: list[dict] = field(default_factory=list)


def join_thermo(model: ct.Solution) -> JoinedThermo:
    """
    Make the two NASA7 ranges of each species meet at their switch temperature, in memory.

    A fit leaves small jumps of cp, h and s there, at which a solver with a tight tolerance can fail or stand still. The low
    range stays as it is. The high range gets a new constant term of cp and new integration constants of h and s.

    Args:
        model (ct.Solution): The model; it is changed.

    Returns:
        JoinedThermo: How many species were joined, and which ones were not because their jumps are too large.
    """
    result = JoinedThermo()
    for i, species in enumerate(model.species()):
        thermo = species.thermo
        if type(thermo) is not ct.NasaPoly2:
            result.left_alone += 1
            continue
        coefficients = thermo.coeffs  # The switch temperature, 7 of the high range, 7 of the low range.
        T = float(coefficients[0])
        a = coefficients[1:8] - coefficients[8:15]
        powers = T ** np.arange(5)
        cp = float(a[:5] @ powers)
        h = float(a[:5] @ (powers / np.arange(1, 6)) + a[5] / T)
        s = float(a[0] * math.log(T) + a[1:5] @ (powers[1:] / np.arange(1, 5)) + a[6])
        largest = max(abs(cp), abs(h), abs(s))
        if largest <= THERMO_JUMP_FLOOR:
            result.left_alone += 1
        elif largest < THERMO_JUMP_LIMIT:
            coefficients[1] -= cp
            coefficients[6] -= (h - cp) * T
            coefficients[7] -= s - cp * math.log(T)
            species.thermo = ct.NasaPoly2(thermo.min_temp, thermo.max_temp, thermo.reference_pressure, coefficients)
            model.modify_species(i, species)
            result.joined += 1
        else:
            result.over_limit.append({'species': species.name, 'switch_temperature': T, 'cp_R': cp, 'h_RT': h, 's_R': s})
    return result


# The (model file, iteration folder) pairs that load_model() has reported on, and whether it reports at all.
_reported_thermo: set[tuple[str, str | None]] = set()
_report_thermo = True


@contextlib.contextmanager
def no_thermo_report() -> Iterator[None]:
    """Keep :func:`load_model` from reporting, for the models that a sensitivity analysis loads to change them."""
    global _report_thermo
    before, _report_thermo = _report_thermo, False
    try:
        yield
    finally:
        _report_thermo = before


# What load_model() does to each model that it loads, see changed_model().
_model_change: Callable[[ct.Solution], Any] | None = None


@contextlib.contextmanager
def changed_model(change: Callable[[ct.Solution], Any]) -> Iterator[None]:
    """
    Make :func:`load_model` apply ``change`` to each model that it loads in this context, and to no other. No file is
    written: Cantera keeps the contents of each model file that it has read until the process ends.

    Args:
        change (Callable): Changes the model that it is given, in memory. What it returns is not used.
    """
    global _model_change
    before, _model_change = _model_change, change
    try:
        yield
    finally:
        _model_change = before


def _report_joined_thermo(path: str, result: JoinedThermo, iteration_folder: str | None, logger: Logger | None) -> None:
    """
    Tell the user what :func:`join_thermo` did, once for each model file and iteration: an info line, a warning if a species
    is over the limit, and the file ``thermo_jumps.yaml`` in the iteration folder, if there is such a folder.

    Args:
        path (str): The path to the model file.
        result (JoinedThermo): What was done.
        iteration_folder (str | None): The folder of the iteration.
        logger (Logger | None): T3's logger.
    """
    key = (os.path.abspath(path), iteration_folder)
    if not _report_thermo or key in _reported_thermo:
        return
    _reported_thermo.add(key)
    listed = ''
    if iteration_folder is not None and os.path.isdir(iteration_folder):
        record_path = os.path.join(iteration_folder, 'thermo_jumps.yaml')
        save_yaml_file(f'{record_path}.tmp', {'model': path, 'joined': result.joined, 'left_alone': result.left_alone,
                                              'limit': THERMO_JUMP_LIMIT, 'over_limit': result.over_limit})
        os.replace(f'{record_path}.tmp', record_path)
        listed = f' Listed in {record_path}.'
    logger = logger or py_logger
    logger.info(f'The two NASA7 ranges of the species in {path} were joined for {result.joined}, left alone for '
                f'{result.left_alone}, and are over the limit for {len(result.over_limit)}.{listed}')
    if result.over_limit:
        species = '; '.join(f'{entry["species"]} at {entry["switch_temperature"]:g} K: cp/R {entry["cp_R"]:.2g}, '
                            f'h/RT {entry["h_RT"]:.2g}, s/R {entry["s_R"]:.2g}' for entry in result.over_limit)
        logger.warning(f'The two NASA7 ranges of {len(result.over_limit)} species in {path} miss each other by '
                       f'{THERMO_JUMP_LIMIT:g} or more at the switch temperature. T3 uses them as they are; check their '
                       f'thermo data. The jumps: {species}.')


def load_model(path: str,
               report: bool = False,
               iteration_folder: str | None = None,
               logger: Logger | None = None,
               **kwargs,
               ) -> ct.Solution:
    """
    Load a Cantera model from a file, after the models that T3 has finished with are freed, and join the two ranges of the
    thermo of its species (:func:`join_thermo`). In the context of :func:`changed_model`, the change is made after that.
    The file is not changed.

    Args:
        path (str): The path to the Cantera YAML model file.
        report (bool, optional): Whether to tell the user about the joining, once for each model file and iteration.
        iteration_folder (str, optional): The folder of the iteration, for the file that lists the jumps over the limit.
        logger (Logger, optional): T3's logger, for the report.
        **kwargs: Passed on to ``ct.Solution``, e.g. ``name``, the phase to load.

    Returns:
        ct.Solution: The model.
    """
    gc.collect()  # A ct.Solution is in a reference cycle, and Python's collector counts objects, not bytes: it runs too late.
    model = ct.Solution(path, **kwargs)
    result = join_thermo(model)
    if report:
        _report_joined_thermo(path, result, iteration_folder, logger)
    if _model_change is not None:
        _model_change(model)
    return model


def slope_counts(time: float | np.ndarray,
                 step_before: float | np.ndarray,
                 step_after: float | np.ndarray,
                 ) -> bool | np.ndarray:
    """
    Whether the slope at a sample counts in a search for the steepest rise, or the solver stood still there.

    A solver that stands still, e.g. at a jump in the thermo, takes steps that are zero or next to it, and any rise over such a
    step looks steeper than an ignition. So a slope counts if the smaller of the steps before and after its sample is above
    zero and at least ``STALL_LIMIT`` times the time of the sample.

    Args:
        time (float | np.ndarray): The time of the sample.
        step_before (float | np.ndarray): The time since the sample before it; infinite for the first sample.
        step_after (float | np.ndarray): The time to the sample after it; infinite for the last sample.
    """
    smaller = np.minimum(np.abs(step_before), np.abs(step_after))
    return (smaller > 0) & (smaller >= STALL_LIMIT * np.abs(time))


def counting_samples(times: np.ndarray) -> np.ndarray:
    """
    For each sample of a trace, whether its slope counts, see :func:`slope_counts`.

    Args:
        times (np.ndarray): The sample times.
    """
    steps = np.diff(times)
    return slope_counts(times, np.append(np.inf, steps), np.append(steps, np.inf))


@solver_step()
def step_within(network: ct.ReactorNet, end: float) -> None:
    """
    Take one solver step, or go to ``end`` exactly if the step would pass it.

    The steps are those of ``network.step()``: the solver interpolates inside its last step to get the state and the
    sensitivities at ``end``, so the end time has no effect on the steps before it.

    Args:
        network (ct.ReactorNet): The reactor network.
        end (float): The time in seconds that must not be passed; after the present time.
    """
    # The solver takes the size of its first step from the target time, at most a tenth of it. network.step() has a target 1 s
    # ahead, so this has it too.
    target = end if network.time else 1.0
    max_steps, network.max_steps = network.max_steps, 1
    try:
        network.advance(target)
    except ct.CanteraError as e:
        if 'Maximum number of timesteps' not in str(e):  # The solver failed; its time is the one it tried last.
            raise
        # The one step that was allowed did not reach the target. The solver is there, now take its state to the reactors.
        network.advance(min(network.time, end))
    finally:
        network.max_steps = max_steps


def check_residence_time(residence_time: float) -> None:
    """
    Refuse a residence time with which a stirred reactor has no end that it could come to.

    Args:
        residence_time (float): The residence time in seconds.

    Raises:
        ValueError: If it is not a finite number above zero, or if ``STEADY_STATE_MAX_RESIDENCE_TIMES`` times it is not finite.
    """
    if not (residence_time > 0 and math.isfinite(STEADY_STATE_MAX_RESIDENCE_TIMES * residence_time)):
        raise ValueError(f'Invalid residence time: {residence_time}. It has to be a finite number of seconds above zero, and so has '
                         f'{STEADY_STATE_MAX_RESIDENCE_TIMES} times it, the longest run to a steady state.')


def steady_state_samples(network: ct.ReactorNet,
                         phase: ct.Solution,
                         residence_time: float,
                         logger: Logger | None = None,
                         asked_species: Sequence[int] = (),
                         get_coefficients: Callable[[], tuple[np.ndarray, np.ndarray]] | None = None,
                         ) -> Iterator[None]:
    """
    Take a stirred reactor to its steady state, sample by sample: a generator that yields after each one.

    The reactor is at its steady state when in one whole residence time no mole fraction above
    ``STEADY_STATE_MIN_MOLE_FRACTION`` moved by more than ``STEADY_STATE_RTOL`` of it. The range over all samples of that
    time counts, so an oscillation is no steady state whatever its period. The last sample is at a whole number of
    residence times, at least ``STEADY_STATE_MIN_RESIDENCE_TIMES``.

    The sensitivity coefficients of a trace may still move then by more than their own size. So for each species whose
    coefficients were asked for, its mole fraction, if it is not above that minimum, may have moved by at most
    ``STEADY_STATE_TRACE_RTOL`` of it, and each of its coefficients by at most ``STEADY_STATE_COEFFICIENT_RTOL`` of the largest
    one from the end of the residence time before to the end of this one. The rates and the enthalpies have each their own
    largest one, which counts as at least ``STEADY_STATE_MIN_LARGEST_COEFFICIENT``, over RT for the enthalpies.

    Args:
        network (ct.ReactorNet): The network of the reactor, at time 0.
        phase (ct.Solution): The content of the reactor.
        residence_time (float): The residence time in seconds.
        logger (Logger, optional): T3's logger. The error stops T3, so its log has to say why.
        asked_species (Sequence[int], optional): The indices in ``phase`` of the species whose coefficients were asked for.
        get_coefficients (Callable, optional): Returns the coefficients of the mole fractions of these species at the present time,
            to the rates and to the enthalpies (in kmol/J), one row per species each. Needed with ``asked_species``.

    Raises:
        NoSteadyStateError: If there is no steady state after ``STEADY_STATE_MAX_RESIDENCE_TIMES``.
    """
    coefficients = None
    for n in range(1, STEADY_STATE_MAX_RESIDENCE_TIMES + 1):
        lowest = highest = phase.X
        while network.time < n * residence_time:
            step_within(network, n * residence_time)
            lowest, highest = np.minimum(lowest, phase.X), np.maximum(highest, phase.X)
            yield
        if len(asked_species) and n >= STEADY_STATE_MIN_RESIDENCE_TIMES - 1:
            before, coefficients = coefficients, get_coefficients()
        if n < STEADY_STATE_MIN_RESIDENCE_TIMES:
            continue
        what_moves = _what_moves(phase, lowest, highest)
        if what_moves is None and len(asked_species):
            what_moves = _what_moves_of_asked_species(phase, asked_species, lowest, highest, before, coefficients)
        if what_moves is None:
            return
    message = (f'The stirred reactor has no steady state after {STEADY_STATE_MAX_RESIDENCE_TIMES} residence times of '
               f'{residence_time:g} s at T = {phase.T:.2f} K, P = {phase.P / 1e5:.4g} bar. {what_moves}. No results are taken '
               f'from this run.')
    (logger or py_logger).error(message)
    raise NoSteadyStateError(message)


def _what_moves(phase: ct.Solution, lowest: np.ndarray, highest: np.ndarray) -> str | None:
    """
    Say which mole fraction still moved the most in a residence time, see :func:`steady_state_samples`.

    Args:
        phase (ct.Solution): The content of the reactor.
        lowest (np.ndarray): The lowest mole fraction of each species in this time.
        highest (np.ndarray): The highest one.

    Returns:
        str | None: A sentence without its full stop, or ``None`` if all of them stood still.
    """
    considered = highest > STEADY_STATE_MIN_MOLE_FRACTION
    moved = np.where(considered, highest - lowest, 0) / np.where(considered, highest, 1)
    if moved.max() <= STEADY_STATE_RTOL:
        return None
    return (f'The mole fraction of {phase.species_names[moved.argmax()]} still moves the most, by {moved.max():.3g} of it in the '
            f'last residence time; the limit is {STEADY_STATE_RTOL:g}')


def _what_moves_of_asked_species(phase: ct.Solution,
                                 asked_species: Sequence[int],
                                 lowest: np.ndarray,
                                 highest: np.ndarray,
                                 before: tuple[np.ndarray, np.ndarray],
                                 coefficients: tuple[np.ndarray, np.ndarray],
                                 ) -> str | None:
    """
    Say what still moved of the species whose sensitivity coefficients were asked for, see :func:`steady_state_samples`.

    Args:
        phase (ct.Solution): The content of the reactor.
        asked_species (Sequence[int]): Their indices in ``phase``.
        lowest (np.ndarray): The lowest mole fraction of each species of the phase in the last residence time.
        highest (np.ndarray): The highest one.
        before (tuple[np.ndarray, np.ndarray]): Their coefficients to the rates and to the enthalpies at its start.
        coefficients (tuple[np.ndarray, np.ndarray]): The same at its end.

    Returns:
        str | None: A sentence without its full stop, or ``None`` if all of it stood still.
    """
    # "not <=", so that a value that is not a number does not pass for one that stands still.
    for i in asked_species:
        largest = max(abs(lowest[i]), abs(highest[i]))  # The noise of the solver can be below zero.
        moved = (highest[i] - lowest[i]) / largest if largest else 0.0
        if highest[i] <= STEADY_STATE_MIN_MOLE_FRACTION and not moved <= STEADY_STATE_TRACE_RTOL:
            return (f'The mole fraction of {phase.species_names[i]}, which was asked for, still moves, by {moved:.3g} of it in the '
                    f'last residence time; the limit is {STEADY_STATE_TRACE_RTOL:g} for a trace')
    units = (1.0, 1 / (ct.gas_constant * phase.T))
    for kind, unit, values_before, values in zip(('rates', 'enthalpies'), units, before, coefficients):
        for i, row_before, row in zip(asked_species, values_before, values):
            # Without reactions, the row of the rates is empty: nothing in it moves.
            largest = np.maximum(np.abs(row).max(initial=0.0), STEADY_STATE_MIN_LARGEST_COEFFICIENT * unit)
            moved = np.abs(row - row_before).max(initial=0.0) / largest
            if not moved <= STEADY_STATE_COEFFICIENT_RTOL:
                return (f'The sensitivity coefficients of {phase.species_names[i]} to the {kind} still move, by {moved:.3g} of the '
                        f'largest one in the last residence time; the limit is {STEADY_STATE_COEFFICIENT_RTOL:g}')
    return None
