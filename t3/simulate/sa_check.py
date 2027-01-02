"""
The choice of the most sensitive parameters, and a check of their coefficients that does not trust the solver.

The solver's sensitivity coefficients can be wrong with no error and no warning, while its mole fractions are right.
The check runs the same reactor without sensitivities, with one chosen parameter changed up and down, and compares the
central finite difference with the coefficient. It reports the number of mismatches and changes nothing itself. After a
first try T3 takes the coefficients all the same; after a second try at a looser tolerance, a mismatch means that it
takes none.

With the energy on, two things differ. A change of a rate by 1 % moves an ignition by more than its own width, so the step is
the smaller, the larger the coefficients are. And all coefficients in the front of an ignition share one factor, how far the
front has moved, which a tiny difference in time changes; so the coefficients are compared after each is divided by the
leading one of its condition, and so are the finite differences. That one is compared too, also if T3 chose it for
another condition or not at all. Divided by itself it is always right, so only the others show that it is wrong: if it
would be alone, the next one is compared too, and if that is not possible, it counts as not checked. An error that all
coefficients have in common is not seen then.
"""

import math
import time
from contextlib import contextmanager
from dataclasses import dataclass, replace

import cantera as ct
import numpy as np

from t3.logger import Logger
from t3.simulate.adapter import SimulateAdapter
from t3.simulate.cantera_idt import DELTA_H

RATE_STEP = math.log(1.01)  # The change in ln(k) of a rate coefficient, up and down.
ENTHALPY_STEP = DELTA_H * 1e6  # The change of a species' enthalpy, J/kmol.
# With the energy on, a step changes ln(x) by about this much for the largest coefficient of the observable, and it is not
# smaller than this fraction of the full step: 1e-7 for ln(k), 1e-6 kJ/mol for an enthalpy.
LARGEST_CHANGE = 0.01
SMALLEST_STEP_FRACTION = 1e-7 / RATE_STEP
MISMATCH_FRACTION = 0.1  # A mismatch differs by more than this fraction, of the finite difference and of the threshold.
GAS_CONSTANT = ct.gas_constant / 1e3  # J/(mol K)


@dataclass(frozen=True)
class SAParameter:
    """
    One entry of a ranking: a parameter at one condition.

    Attributes:
        parameter (int | str): The reaction number, from 1, or the species label.
        max_sa (float): The largest absolute coefficient over the times of the condition.
        condition (int): The index of the condition.
        time_index (int): The index of the time at which the coefficient is the largest.
    """
    parameter: int | str
    max_sa: float
    condition: int
    time_index: int


@dataclass(frozen=True)
class SACheck:
    """
    The comparison of one coefficient with its finite difference.

    Attributes:
        observable (str): The species whose mole fraction responds.
        entry (SAParameter): The chosen parameter, or the leading or the next one of a condition.
        is_rate (bool): Whether it is a rate coefficient, else an enthalpy.
        time (float): The time in seconds.
        coefficient (float): The solver's coefficient.
        finite_difference (float): The finite difference in the same unit.
        step (float): The change of the parameter, in ln(k) or in J/kmol.
        leading (tuple[float, float], optional): The coefficient and the finite difference of the leading parameter of the
            observable at the condition, by which the two are divided before they are compared; ``None`` at a given
            temperature.
    """
    observable: str
    entry: SAParameter
    is_rate: bool
    time: float
    coefficient: float
    finite_difference: float
    step: float
    leading: tuple[float, float] | None = None

    @property
    def scaled_coefficient(self) -> float:
        """The coefficient as it is compared."""
        return self.coefficient if self.leading is None else self.coefficient / self.leading[0]

    @property
    def scaled_finite_difference(self) -> float:
        """The finite difference as it is compared."""
        return self.finite_difference if self.leading is None else self.finite_difference / self.leading[1]


def get_top_sa_parameters(section: list[dict],
                          top: int,
                          threshold: float | None = None,
                          ) -> dict[str, list[SAParameter]]:
    """
    Rank the parameters of each observable by their largest absolute coefficient, and take the first ones.

    Args:
        section (list[dict]): The ``'kinetics'`` or the ``'thermo'`` list of an SA dictionary, one entry per condition.
        top (int): The number of entries to take per observable.
        threshold (float, optional): Leave out the entries that are not above this value.

    Returns:
        dict[str, list[SAParameter]]: The entries of each observable, the largest first. A parameter has one entry, that
        of the condition at which its coefficient is the largest; at equal values, that of the first of these conditions.
    """
    entries: dict[str, list[SAParameter]] = dict()
    for condition, condition_data in enumerate(section):
        for observable, coefficients in condition_data.items():
            for parameter, values in coefficients.items():
                entry = SAParameter(parameter=parameter,
                                    max_sa=max(values.max(), abs(values.min())),
                                    condition=condition,
                                    time_index=int(np.argmax(np.abs(values))))
                entries.setdefault(observable, list()).append(entry)
    top_parameters = dict()
    for observable, observable_entries in entries.items():
        ranking = sorted((entry for entry in observable_entries if threshold is None or entry.max_sa > threshold),
                         key=lambda entry: entry.max_sa, reverse=True)
        largest: dict[int | str, SAParameter] = dict()
        for entry in ranking:
            largest.setdefault(entry.parameter, entry)
        top_parameters[observable] = list(largest.values())[:top]
    return top_parameters


@contextmanager
def scaled_rate(model: ct.Solution, index: int, factor: float):
    """Multiply one rate coefficient, forward and reverse, inside the ``with`` block."""
    original = model.multiplier(index)
    model.set_multiplier(original * factor, index)
    try:
        yield
    finally:
        model.set_multiplier(original, index)


@contextmanager
def shifted_enthalpy(model: ct.Solution, index: int, delta_h: float):
    """Add ``delta_h`` (J/kmol) to the enthalpy of one species with NASA7 thermo inside the ``with`` block."""
    original = model.species(index)
    thermo = original.thermo
    coeffs = thermo.coeffs.copy()
    coeffs[[6, 13]] += delta_h / 1e3 / GAS_CONSTANT  # The sixth coefficient of each of the two polynomials.
    shifted = ct.Species(original.name, original.composition, original.charge, original.size)
    shifted.thermo = ct.NasaPoly2(thermo.min_temp, thermo.max_temp, thermo.reference_pressure, coeffs)
    model.modify_species(index, shifted)
    try:
        yield
    finally:
        model.modify_species(index, original)


def _add_the_leading(section: list[dict], observable: str, entries: list[SAParameter]) -> list[SAParameter]:
    """
    Add the leading parameter of each condition of ``entries``, if it is not among them. The step and the scale of a
    condition follow from it, and it may be chosen for another condition, or not at all. If no other one with a
    coefficient above 0 is compared at the condition, add the next one too: it shows if the leading one is wrong. One of
    0, e.g. that of an inert species, stays 0 whatever it is divided by, and shows nothing.

    Args:
        section (list[dict]): The ``'kinetics'`` or the ``'thermo'`` list of an SA dictionary, one entry per condition.
        observable (str): The observable.
        entries (list[SAParameter]): The chosen parameters of the observable.

    Returns:
        list[SAParameter]: The entries, and then the added ones.
    """
    added = list()
    for condition in sorted({entry.condition for entry in entries}):
        compared = [entry for entry in entries if entry.condition == condition]
        coefficients = {observable: section[condition][observable]}
        # The threshold of 0 leaves out a coefficient that is not a number.
        for rank, entry in enumerate(get_top_sa_parameters([coefficients], top=2, threshold=0)[observable]):
            entry = replace(entry, condition=condition)
            is_needed = rank == 0 or sum(other.max_sa > 0 for other in compared) < 2
            if is_needed and entry not in compared:
                compared.append(entry)
                added.append(entry)
    return entries + added


def _get_step(is_rate: bool, entries: list[SAParameter], energy_on: bool) -> float:
    """
    Get the change of the parameters of one observable at one condition, in ln(k) or in J/kmol.

    Args:
        is_rate (bool): Whether the parameters are rate coefficients, else enthalpies.
        entries (list[SAParameter]): The parameters of the observable that are compared at the condition.
        energy_on (bool): Whether the reactor's temperature follows its energy.
    """
    full_step = RATE_STEP if is_rate else ENTHALPY_STEP
    largest = max(entry.max_sa for entry in entries)
    if not energy_on or not largest > 0:
        return full_step
    return min(max(LARGEST_CHANGE / largest, SMALLEST_STEP_FRACTION * full_step), full_step)


def _get_finite_differences(adapter: SimulateAdapter,
                            condition: int,
                            parameter: int | str,
                            step: float,
                            times: list[float],
                            ) -> np.ndarray | None:
    """
    Get d ln(x) / d ln(k), or d ln(x) / dH in the solver's unit (kmol/J), for all species at the given times.

    Args:
        adapter (SimulateAdapter): The adapter whose reactor to run, without sensitivities.
        condition (int): The index of the condition.
        parameter (int | str): The reaction number, from 1, or the species label.
        step (float): The change of the parameter, up and down, in ln(k) or in J/kmol.
        times (list[float]): The times, ascending.

    Returns:
        np.ndarray | None: One row per time, one column per species; ``None`` if the species' thermo is not NASA7, or if the
        solver fails.
    """
    model = adapter.model
    if isinstance(parameter, str):
        index = model.species_index(parameter)
        if not isinstance(model.species(index).thermo, ct.NasaPoly2):
            return None
        changes = [shifted_enthalpy(model, index, sign * step) for sign in (1, -1)]
    else:
        changes = [scaled_rate(model, parameter - 1, math.exp(sign * step)) for sign in (1, -1)]
    mole_fractions = list()
    for change in changes:
        with change:
            try:
                mole_fractions.append(adapter.get_mole_fractions(condition, times))
            except ct.CanteraError:  # E.g. at a jump in a species' thermo that is over the limit of join_thermo().
                return None
    with np.errstate(divide='ignore', invalid='ignore'):
        return (np.log(mole_fractions[0]) - np.log(mole_fractions[1])) / (2 * step)


def _divide_by_the_leading(checks: list[SACheck]) -> tuple[list[SACheck], int]:
    """
    Set the ``leading`` pair of each check: the two values of the largest coefficient that the check has for the same
    observable, condition and kind of parameter. If that is the only one with a number and a usable finite difference,
    nothing can show that it is wrong, and it is left out.

    Args:
        checks (list[SACheck]): The comparisons, without their ``leading`` pair.

    Returns:
        tuple[list[SACheck], int]: The comparisons with their ``leading`` pair, and the number of those left out.
    """
    groups: dict[tuple, list[SACheck]] = dict()
    for check in checks:
        groups.setdefault((check.observable, check.entry.condition, check.is_rate), list()).append(check)
    scaled, left_out = list(), 0
    for group in groups.values():
        usable = [check for check in group if check.coefficient and math.isfinite(check.coefficient)
                  and check.finite_difference and math.isfinite(check.finite_difference)]
        leading = max(usable, key=lambda check: check.entry.max_sa, default=None)
        pair = None if leading is None else (leading.coefficient, leading.finite_difference)
        if len(usable) == 1:
            group.remove(leading)
            left_out += 1
        scaled.extend(replace(check, leading=pair) for check in group)
    return scaled, left_out


def compare_with_finite_differences(adapter: SimulateAdapter,
                                    sa_dict: dict,
                                    sensitivity: dict,
                                    ) -> tuple[list[SACheck], int]:
    """
    Compare the coefficient of each chosen parameter, at the time of its largest value, with a central finite difference.

    Args:
        adapter (SimulateAdapter): The adapter that gave ``sa_dict``.
        sa_dict (dict): The SA dictionary.
        sensitivity (dict): The ``sensitivity`` block of the T3 input.

    Returns:
        tuple[list[SACheck], int]: One entry per chosen parameter and observable, and the number of those that are not
        checked and have no entry: those without a finite difference, and, with the energy on, those with no other one
        to be compared with. With the energy on, the leading parameter of each condition at which one was chosen counts
        as chosen too, and so does the next one if the leading one would be alone.
    """
    chosen = {'kinetics': get_top_sa_parameters(sa_dict['kinetics'], sensitivity['top_SA_reactions'],
                                                sensitivity['SA_threshold']),
              'thermo': get_top_sa_parameters(sa_dict['thermo'], sensitivity['top_SA_species'])}
    # One pair of runs serves all observables that chose the parameter at the condition, if they have the same step.
    runs: dict[tuple, list] = dict()
    for section, by_observable in chosen.items():
        for observable, entries in by_observable.items():
            if adapter.energy_on:
                entries = _add_the_leading(sa_dict[section], observable, entries)
            for entry in entries:
                same_condition = [other for other in entries if other.condition == entry.condition]
                step = _get_step(section == 'kinetics', same_condition, adapter.energy_on)
                runs.setdefault((section, entry.condition, entry.parameter, step), list()).append((observable, entry))
    checks, not_checked = list(), 0
    for (section, condition, parameter, step), requests in runs.items():
        condition_times = sa_dict['time'][condition]
        times = sorted({float(condition_times[entry.time_index]) for _, entry in requests})
        differences = _get_finite_differences(adapter, condition, parameter, step, times)
        if differences is None:
            not_checked += len(requests)
            continue
        for observable, entry in requests:
            t = float(condition_times[entry.time_index])
            checks.append(SACheck(
                observable=observable, entry=entry, is_rate=section == 'kinetics', time=t, step=step,
                coefficient=float(sa_dict[section][condition][observable][parameter][entry.time_index]),
                finite_difference=float(differences[times.index(t), adapter.model.species_index(observable)])))
    if adapter.energy_on:
        checks, left_out = _divide_by_the_leading(checks)
        not_checked += left_out
    return checks, not_checked


def find_mismatches(checks: list[SACheck], sa_threshold: float) -> list[SACheck]:
    """
    Get the coefficients that differ from their finite differences, the worst first.

    A mismatch differs by more than a tenth of the finite difference and by more than a tenth of ``sa_threshold``. An
    enthalpy coefficient has another unit and no threshold: its second limit is a tenth of the smallest one above 0, or, if
    the coefficients are divided by the leading one, a tenth of ``sa_threshold`` again. A finite difference that is not a
    number is a mismatch.
    """
    enthalpy_values = [check.entry.max_sa for check in checks if not check.is_rate and check.entry.max_sa > 0]
    excesses = list()
    for check in checks:
        if check.is_rate:
            floor = sa_threshold if check.leading is None else sa_threshold / abs(check.leading[0])
        else:
            floor = min(enthalpy_values, default=0.0) if check.leading is None else sa_threshold
        limit = MISMATCH_FRACTION * max(abs(check.scaled_finite_difference), floor)
        difference = abs(check.scaled_coefficient - check.scaled_finite_difference)
        if not difference <= limit:
            excesses.append((difference / limit if limit and math.isfinite(difference) else math.inf, check))
    return [check for _, check in sorted(excesses, key=lambda item: item[0], reverse=True)]


def check_sa_coefficients(adapter: SimulateAdapter,
                          sa_dict: dict,
                          sensitivity: dict,
                          logger: Logger,
                          ) -> int | None:
    """
    Check the coefficients of the chosen parameters and log the result: one line, and one warning if there is a mismatch.
    ``sa_dict`` is not changed. The adapter's reactor is built anew, its results stay.

    Args:
        adapter (SimulateAdapter): The adapter that gave ``sa_dict``.
        sa_dict (dict): The SA dictionary.
        sensitivity (dict): The ``sensitivity`` block of the T3 input.
        logger (Logger): T3's logger.

    Returns:
        int | None: The number of mismatches, ``None`` if no coefficient was checked.
    """
    name = type(adapter).__name__
    if not adapter.supports_sa_check:
        logger.info(f'The sensitivity coefficients of {name} are not checked against finite differences.')
        return None
    start = time.perf_counter()
    checks, not_checked = compare_with_finite_differences(adapter, sa_dict, sensitivity)
    mismatches = find_mismatches(checks, sensitivity['SA_threshold'])
    seconds = time.perf_counter() - start
    logger.info(f'Checked {len(checks)} sensitivity coefficients of {name} against finite differences: '
                f'{len(mismatches)} mismatches, {f"{not_checked} not checked, " if not_checked else ""}'
                f'{seconds:.2f} seconds.')
    if mismatches:
        worst = mismatches[0]
        parameter = worst.entry.parameter
        label = f'k{parameter}, {adapter.model.reaction(parameter - 1).equation}' if worst.is_rate else f'H({parameter})'
        scaled = '' if worst.leading is None else (f' (divided by those of the leading parameter: '
                                                   f'{worst.scaled_coefficient:.4g} and {worst.scaled_finite_difference:.4g})')
        logger.warning(f'{len(mismatches)} of the {len(checks)} sensitivity coefficients that were checked differ from '
                       f'their finite differences, so the choice of species and reactions may be wrong. The worst one: '
                       f'{worst.observable} to {label}, at {worst.time:.4g} s: the coefficient is {worst.coefficient:.4g}, '
                       f'the finite difference is {worst.finite_difference:.4g}{scaled}. A tighter sensitivity atol may '
                       f'repair it.')
    return len(mismatches) if checks else None
