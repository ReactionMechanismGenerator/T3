"""
t3 utils cantera_network module

What the simulate adapters and the flux diagrams share on loading a Cantera model and on stepping a ``ReactorNet``.
"""

import gc
import logging
from collections.abc import Iterator

import cantera as ct
import numpy as np

from t3.logger import Logger

py_logger = logging.getLogger(__name__)

# The criterion for the steady state of a stirred reactor, see steady_state_samples().
STEADY_STATE_RTOL = 1e-6
STEADY_STATE_MIN_MOLE_FRACTION = 1e-9
STEADY_STATE_MIN_RESIDENCE_TIMES = 5
STEADY_STATE_MAX_RESIDENCE_TIMES = 100


class NoSteadyStateError(RuntimeError):
    """A stirred reactor did not come to a steady state."""


def load_model(path: str, **kwargs) -> ct.Solution:
    """
    Load a Cantera model from a file, after the models that T3 has finished with are freed.

    Args:
        path (str): The path to the Cantera YAML model file.
        **kwargs: Passed on to ``ct.Solution``, e.g. ``name``, the phase to load.

    Returns:
        ct.Solution: The model.
    """
    gc.collect()  # A ct.Solution is in a reference cycle, and Python's collector counts objects, not bytes: it runs too late.
    return ct.Solution(path, **kwargs)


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


def steady_state_samples(network: ct.ReactorNet,
                         phase: ct.Solution,
                         residence_time: float,
                         logger: Logger | None = None,
                         ) -> Iterator[None]:
    """
    Take a stirred reactor to its steady state, sample by sample: a generator that yields after each one.

    The reactor is at its steady state when in one whole residence time no mole fraction above
    ``STEADY_STATE_MIN_MOLE_FRACTION`` moved by more than ``STEADY_STATE_RTOL`` of it. The range over all samples of that
    time counts, so an oscillation is no steady state whatever its period. The last sample is at a whole number of
    residence times, at least ``STEADY_STATE_MIN_RESIDENCE_TIMES``.

    Args:
        network (ct.ReactorNet): The network of the reactor, at time 0.
        phase (ct.Solution): The content of the reactor.
        residence_time (float): The residence time in seconds.
        logger (Logger, optional): T3's logger. The error stops T3, so its log has to say why.

    Raises:
        NoSteadyStateError: If there is no steady state after ``STEADY_STATE_MAX_RESIDENCE_TIMES``.
    """
    for n in range(1, STEADY_STATE_MAX_RESIDENCE_TIMES + 1):
        lowest = highest = phase.X
        while network.time < n * residence_time:
            step_within(network, n * residence_time)
            lowest, highest = np.minimum(lowest, phase.X), np.maximum(highest, phase.X)
            yield
        considered = highest > STEADY_STATE_MIN_MOLE_FRACTION
        moved = np.where(considered, highest - lowest, 0) / np.where(considered, highest, 1)
        if n >= STEADY_STATE_MIN_RESIDENCE_TIMES and moved.max() <= STEADY_STATE_RTOL:
            return
    message = (f'The stirred reactor has no steady state after {STEADY_STATE_MAX_RESIDENCE_TIMES} residence times of '
               f'{residence_time:g} s at T = {phase.T:.2f} K, P = {phase.P / 1e5:.4g} bar. The mole fraction of '
               f'{phase.species_names[moved.argmax()]} still moves the most, by {moved.max():.3g} of it in the last '
               f'residence time; the limit is {STEADY_STATE_RTOL:g}. No results are taken from this run.')
    (logger or py_logger).error(message)
    raise NoSteadyStateError(message)
