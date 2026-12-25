"""
t3 pdep chebyshev module

Evaluate an Arkane Chebyshev k(T, P) fit inside its own fitted range, and measure how closely the
fit reproduces the master-equation (ME) table it was fitted to.

A Chebyshev polynomial evaluated outside [Tmin, Tmax] x [Pmin, Pmax] neither clamps nor fails: the
recurrence diverges, with no fixed sign, and ``rmgpy`` checks no bound. So T3 refuses such an
evaluation (:class:`ChebyshevRangeError`) instead of returning a number.

Arkane prints, above every ``pdepreaction(...)`` in an ME ``output.py``, the k(T, P) table the fit
was made from. :func:`measure_fit_agreement` compares each published fit against that table, node by
node, in log10 space. This module imports no ``rmgpy``/``arkane``.
"""

import math
import re
from dataclasses import dataclass

# The largest on-grid |log10 k_fit - log10 k_ME| (decades) T3 accepts from an explorer ME solve: a
# factor of 2, the tolerance the downstream comparisons use.
MAX_FIT_ERROR_LOG10 = 0.30

# Arkane prints table pressures with four significant figures, so a node can sit up to 5e-4
# (relative) outside the bound it was placed on.
TABLE_RELATIVE_PRECISION = 5.0e-4

_TEMPERATURE_TO_K = {'K': 1.0}
_PRESSURE_TO_BAR = {'bar': 1.0, 'Pa': 1.0e-5, 'kPa': 1.0e-2, 'MPa': 10.0, 'atm': 1.01325,
                    'torr': 1.01325 / 760.0}

_TABLE_HEADER_RE = re.compile(r'^#\s+T / P\s+(.+)$')
_TABLE_RULE_RE = re.compile(r'^#\s+=+[\s=]*$')


class ChebyshevRangeError(ValueError):
    """A Chebyshev rate evaluation requested outside the (T, P) range the fit was made over."""


@dataclass(frozen=True)
class ChebyshevFit:
    """
    One Chebyshev k(T, P) fit, in RMG's convention: log10 k = sum_ij c_ij phi_i(T~) phi_j(P~), with
    T~ mapped onto [-1, 1] in 1/T and P~ in log10 P.

    Args:
        coeffs (tuple): The coefficients, one row per temperature degree, one column per pressure
                        degree.
        t_min (float): The fit's lower temperature bound, in K.
        t_max (float): The fit's upper temperature bound, in K.
        p_min (float): The fit's lower pressure bound, in bar.
        p_max (float): The fit's upper pressure bound, in bar.
    """
    coeffs: tuple
    t_min: float
    t_max: float
    p_min: float
    p_max: float

    def __post_init__(self):
        rows = tuple(tuple(row) for row in self.coeffs)
        if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
            raise ValueError(f'Chebyshev coefficients must be a non-empty rectangular array, got '
                             f'{self.coeffs!r}.')
        if not all(_is_finite_number(c) for row in rows for c in row):
            raise ValueError(f'Chebyshev coefficients must all be finite numbers, got {self.coeffs!r}.')
        bounds = (self.t_min, self.t_max, self.p_min, self.p_max)
        if not all(_is_finite_number(b) and b > 0 for b in bounds) \
                or not self.t_min < self.t_max or not self.p_min < self.p_max:
            raise ValueError(f'Chebyshev range must satisfy 0 < Tmin < Tmax and 0 < Pmin < Pmax, got '
                             f'T {self.t_min}-{self.t_max} K, P {self.p_min}-{self.p_max} bar.')
        object.__setattr__(self, 'coeffs', rows)

    @classmethod
    def from_kinetics_params(cls, params: dict) -> 'ChebyshevFit':
        """
        Build a fit from the ``kinetics_params`` of a parsed ``Chebyshev(...)`` call
        (``t3.pdep.parser.PDepArkaneReaction.kinetics_params``).

        Args:
            params (dict): Must carry ``coeffs`` and the four bounds as ``(value, unit)`` pairs.

        Returns:
            ChebyshevFit: The fit, with temperatures in K and pressures in bar.

        Raises:
            ValueError: If a field is missing, a unit is unknown, or the fit is unusable.
        """
        missing = [key for key in ('coeffs', 'Tmin', 'Tmax', 'Pmin', 'Pmax') if key not in params]
        if missing:
            raise ValueError(f'Chebyshev kinetics lack {missing}; cannot build a fit.')
        return cls(coeffs=params['coeffs'],
                   t_min=_to_unit(params['Tmin'], _TEMPERATURE_TO_K, 'Tmin'),
                   t_max=_to_unit(params['Tmax'], _TEMPERATURE_TO_K, 'Tmax'),
                   p_min=_to_unit(params['Pmin'], _PRESSURE_TO_BAR, 'Pmin'),
                   p_max=_to_unit(params['Pmax'], _PRESSURE_TO_BAR, 'Pmax'))

    def log10_k(self, temperature: float, pressure: float, rtol: float = 0.0) -> float:
        """
        Evaluate log10 k at one condition inside the fitted range.

        Args:
            temperature (float): The temperature, in K.
            pressure (float): The pressure, in bar.
            rtol (float, optional): Relative slack admitted at each bound, for conditions that only
                                    rounding puts outside it. An admitted condition is evaluated
                                    AT the bound, never beyond it.

        Returns:
            float: log10 k, in the fit's own ``kunits``.

        Raises:
            ChebyshevRangeError: If the condition lies outside [Tmin, Tmax] x [Pmin, Pmax].
            ValueError: If the condition is not a positive finite number.
        """
        temperature = _require_within(temperature, self.t_min, self.t_max, rtol, 'T', 'K', self)
        pressure = _require_within(pressure, self.p_min, self.p_max, rtol, 'P', 'bar', self)
        reduced_t = ((2.0 / temperature - 1.0 / self.t_min - 1.0 / self.t_max)
                     / (1.0 / self.t_max - 1.0 / self.t_min))
        reduced_p = ((2.0 * math.log10(pressure) - math.log10(self.p_min) - math.log10(self.p_max))
                     / (math.log10(self.p_max) - math.log10(self.p_min)))
        reduced_t = min(1.0, max(-1.0, reduced_t))
        reduced_p = min(1.0, max(-1.0, reduced_p))
        return sum(c * _chebyshev_polynomial(i, reduced_t) * _chebyshev_polynomial(j, reduced_p)
                   for i, row in enumerate(self.coeffs) for j, c in enumerate(row))

    def describe_range(self) -> str:
        """Return the fitted range as ``'T a-b K, P c-d bar'``."""
        return f'T {self.t_min:g}-{self.t_max:g} K, P {self.p_min:g}-{self.p_max:g} bar'


@dataclass(frozen=True)
class RateTable:
    """
    One k(T, P) table Arkane printed into an ME ``output.py``.

    Args:
        temperatures (tuple): The table's temperatures, in K.
        pressures (tuple): The table's pressures, in bar.
        rates (tuple): One row of k per temperature, one column per pressure.
        published (bool): Whether the table is followed by a live ``pdepreaction(...)``, rather
                          than by the commented-out duplicate Arkane writes for a reverse reaction.
    """
    temperatures: tuple
    pressures: tuple
    rates: tuple
    published: bool


@dataclass(frozen=True)
class FitAgreement:
    """
    How closely one published Chebyshev fit reproduces its own ME table.

    Args:
        reaction_index (int): The index of the reaction among the parsed ``pdepreaction`` entries.
        max_abs_delta_log10_k (float): The largest |log10 k_fit - log10 k_ME| over the table.
        temperature (float): Where that maximum sits: temperature, in K.
        pressure (float): Where that maximum sits: pressure, in bar.
        node_count (int): The number of table nodes compared.
        fit_range (str): The fit's range, from :meth:`ChebyshevFit.describe_range`.
    """
    reaction_index: int
    max_abs_delta_log10_k: float
    temperature: float
    pressure: float
    node_count: int
    fit_range: str


def parse_arkane_rate_tables(output_path: str) -> list:
    """
    Read the k(T, P) tables Arkane prints, as comments, above each pdep net reaction.

    Args:
        output_path (str): The ME job's ``output.py``.

    Returns:
        list: The :class:`RateTable` entries, in file order.

    Raises:
        ValueError: If a table is truncated, a row does not match its header, or a table has no
                    temperature row or no pressure column.
    """
    with open(output_path, 'r') as f:
        lines = f.read().splitlines()
    tables, i = [], 0
    while i < len(lines):
        header = _TABLE_HEADER_RE.match(lines[i])
        if header is None:
            i += 1
            continue
        pressures = tuple(float(v) for v in header.group(1).split())
        i += 1
        if i < len(lines) and _TABLE_RULE_RE.match(lines[i]):
            i += 1
        temperatures, rates = [], []
        while i < len(lines) and not _TABLE_RULE_RE.match(lines[i]):
            values = lines[i].lstrip('#').split()
            if len(values) != len(pressures) + 1:
                raise ValueError(f"Malformed k(T,P) table row in '{output_path}' line {i + 1}: "
                                 f"{lines[i]!r} (expected a temperature and {len(pressures)} rates).")
            temperatures.append(float(values[0]))
            rates.append(tuple(float(v) for v in values[1:]))
            i += 1
        if i >= len(lines):
            raise ValueError(f"Truncated k(T,P) table in '{output_path}': no closing rule.")
        if not temperatures or not pressures:
            raise ValueError(f"Empty k(T,P) table in '{output_path}': {len(temperatures)} temperature "
                             f"row(s) and {len(pressures)} pressure column(s).")
        i += 1
        following = next((line for line in lines[i:] if line.strip()), '')
        tables.append(RateTable(temperatures=tuple(temperatures), pressures=pressures,
                                rates=tuple(rates), published=following.startswith('pdepreaction(')))
    return tables


def measure_fit_agreement(output_path: str, reactions) -> list:
    """
    Compare every published Chebyshev fit in an ME ``output.py`` against its own ME table.

    Tables pair with the parsed reactions in file order, published tables only. Non-Chebyshev
    reactions are skipped; a file with no Chebyshev reaction has nothing to measure.

    Args:
        output_path (str): The ME job's ``output.py``.
        reactions: The ``PDepArkaneReaction`` entries parsed from the same file.

    Returns:
        list: One :class:`FitAgreement` per Chebyshev reaction.

    Raises:
        ChebyshevRangeError: If a table node lies outside its fit's range.
        ValueError: If tables and reactions do not pair one-to-one, a fit is unusable, or a table
                    rate is not a positive finite number.
    """
    if not any(reaction.kinetics_type == 'Chebyshev' for reaction in reactions):
        return []
    published = [table for table in parse_arkane_rate_tables(output_path) if table.published]
    if len(published) != len(reactions):
        raise ValueError(f"'{output_path}' has {len(published)} published k(T,P) table(s) for "
                         f"{len(reactions)} pdepreaction(...) entries; cannot pair each fit with the "
                         f"ME table it was fitted to.")
    agreements = []
    for index, (reaction, table) in enumerate(zip(reactions, published)):
        if reaction.kinetics_type != 'Chebyshev':
            continue
        fit = ChebyshevFit.from_kinetics_params(reaction.kinetics_params)
        if not any(row and table.pressures for _, row in zip(table.temperatures, table.rates)):
            raise ValueError(f"Reaction #{index} in '{output_path}': no ME table rate to compare its "
                             f"Chebyshev fit with.")
        worst = (-1.0, None, None)
        for temperature, row in zip(table.temperatures, table.rates):
            for pressure, rate in zip(table.pressures, row):
                if not _is_finite_number(rate) or rate <= 0:
                    raise ValueError(f"Reaction #{index} in '{output_path}': ME table rate {rate!r} at "
                                     f"{temperature:g} K, {pressure:g} bar is not a positive finite "
                                     f"number.")
                delta = abs(fit.log10_k(temperature, pressure, rtol=TABLE_RELATIVE_PRECISION)
                            - math.log10(rate))
                if delta > worst[0]:
                    worst = (delta, temperature, pressure)
        agreements.append(FitAgreement(reaction_index=index, max_abs_delta_log10_k=worst[0],
                                       temperature=worst[1], pressure=worst[2],
                                       node_count=len(table.temperatures) * len(table.pressures),
                                       fit_range=fit.describe_range()))
    return agreements


def _require_within(value: float, low: float, high: float, rtol: float, name: str, unit: str,
                    fit: ChebyshevFit) -> float:
    """Return ``value`` clamped into [low, high] if it lies within ``rtol`` of it; refuse otherwise."""
    if not _is_finite_number(value) or value <= 0:
        raise ValueError(f'{name} = {value!r} {unit} is not a positive finite number.')
    if value < low * (1.0 - rtol) or value > high * (1.0 + rtol):
        raise ChebyshevRangeError(
            f'Refusing to evaluate a Chebyshev rate at {name} = {value:g} {unit}: outside the fitted '
            f'range ({fit.describe_range()}). A Chebyshev fit diverges outside the range it was '
            f'fitted over; widen the fit instead of extrapolating it.')
    return min(high, max(low, value))


def _chebyshev_polynomial(n: int, x: float) -> float:
    """Return the degree-``n`` Chebyshev polynomial of the first kind at ``x``."""
    if n == 0:
        return 1.0
    previous, current = 1.0, x
    for _ in range(1, n):
        previous, current = current, 2.0 * x * current - previous
    return current


def _to_unit(quantity, factors: dict, name: str) -> float:
    """Convert a ``(value, unit)`` pair with ``factors`` (unit -> multiplier)."""
    if not isinstance(quantity, (tuple, list)) or len(quantity) != 2:
        raise ValueError(f'Chebyshev {name} must be a (value, unit) pair, got {quantity!r}.')
    value, unit = quantity
    if unit not in factors:
        raise ValueError(f'Chebyshev {name} has unit {unit!r}; expected one of {sorted(factors)}.')
    if not _is_finite_number(value):
        raise ValueError(f'Chebyshev {name} must be a finite number, got {value!r}.')
    return float(value) * factors[unit]


def _is_finite_number(value) -> bool:
    """Whether ``value`` is a finite real number (``bool`` excluded)."""
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)
