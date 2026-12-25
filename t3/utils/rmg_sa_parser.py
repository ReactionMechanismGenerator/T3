"""
Utility for parsing RMG sensitivity analysis CSV files into T3's
standardized per-condition sa_dict format.

RMG SA CSV files have the naming convention::

    sensitivity_{reactor_index}_SPC_{species_index}.csv

Column headers follow the format::

    Time(s), dln[Obs(ID)]/dln[k#], ..., dln[Obs(ID)]/dG[Spc(ID)], ...

This module converts these CSV files into the sa_dict structure used by
all T3 simulate adapters, without requiring rmgpy.
"""

import csv
import os
import re

import numpy as np

from t3.common import get_chem_to_rmg_rxn_index_map


# Regex for the name of an SA file: sensitivity_{reactor_index}_SPC_{species_index}.csv
# RMG uses the species index -1 for a species without an index.
_FILE_NAME_RE = re.compile(r'sensitivity_(\d+)_SPC_(-?\d+)\.csv')

# Regex for parsing SA column headers.
# Matches: dln[ObsLabel(ID)]/dln[k123]  or  dln[ObsLabel(ID)]/dG[SpcLabel(ID)]
_HEADER_RE = re.compile(
    r'^dln\[(?P<obs>[^\]]+)\]'    # numerator: dln[Obs(ID)]
    r'/d(?P<kind>ln|G)'           # denominator type: dln or dG
    r'\[(?P<param>[^\]]+)\]$'     # parameter: k123 or SpcLabel(ID)
)


def _strip_rmg_index(label: str) -> str:
    """Strip trailing RMG index ``(ID)`` from a species label.

    Examples::

        'OH(4)'   -> 'OH'
        'H2O'     -> 'H2O'
        'O(T)(5)' -> 'O(T)'
    """
    if '(' in label and label.endswith(')'):
        return label.rsplit('(', 1)[0]
    return label


def parse_rmg_sa_csv(csv_path: str) -> tuple[list[float], dict[str, dict[int, list[float]]], dict[str, dict[str, list[float]]]]:
    """Parse a single RMG SA CSV file.

    Args:
        csv_path: Path to a ``sensitivity_*.csv`` file.

    Returns:
        A 3-tuple ``(time, kinetics, thermo)`` where:
        - *time* is a list of floats (time points in seconds).
        - *kinetics* maps ``observable_label -> {reaction_index: [values]}``.
        - *thermo* maps ``observable_label -> {species_label: [values]}``.
    """
    time_data: list[float] = []
    kinetics: dict[str, dict[int, list[float]]] = {}
    thermo: dict[str, dict[str, list[float]]] = {}

    with open(csv_path, 'r', newline='') as fh:
        reader = csv.reader(fh)
        headers = next(reader)

        # Identify the time column and SA columns
        time_col: int | None = None
        sa_columns: list[tuple[int, str, str, str]] = []  # (col_idx, obs_label, kind, param_raw)

        for col_idx, header in enumerate(headers):
            header = header.strip()
            if 'time' in header.lower():
                time_col = col_idx
                continue
            m = _HEADER_RE.match(header)
            if m:
                obs_label = _strip_rmg_index(m.group('obs'))
                kind = 'kinetics' if m.group('kind') == 'ln' else 'thermo'
                param_raw = m.group('param')
                sa_columns.append((col_idx, obs_label, kind, param_raw))

        # Read rows
        for row in reader:
            if not row or not row[0].strip():
                continue
            if time_col is not None:
                time_data.append(float(row[time_col]))
            for col_idx, obs_label, kind, param_raw in sa_columns:
                value = float(row[col_idx])
                if kind == 'kinetics':
                    # param_raw is e.g. 'k10' -> extract integer 10
                    try:
                        rxn_idx = int(param_raw.lstrip('k'))
                    except ValueError:
                        continue
                    kinetics.setdefault(obs_label, {}).setdefault(rxn_idx, []).append(value)
                else:
                    spc_label = _strip_rmg_index(param_raw)
                    thermo.setdefault(obs_label, {}).setdefault(spc_label, []).append(value)

    return time_data, kinetics, thermo


def parse_rmg_sa_csvs(solver_dir: str) -> dict:
    """Parse all RMG SA CSV files in a solver directory.

    Args:
        solver_dir: Path to the ``solver/`` directory containing
                    ``sensitivity_*.csv`` files.

    Returns:
        A raw dict with the key ``'conditions'``: a list with one entry per
        condition (reactor), in numeric order, each a dict with keys
        ``'time'``, ``'kinetics'``, ``'thermo'``.  Kinetics keys are
        RMG 1-based reaction indices (int).

    Raises:
        ValueError: If the condition of a sensitivity file cannot be told
                    from its name.
    """
    if not os.path.isdir(solver_dir):
        return {'conditions': []}

    paths_by_condition: dict[int, list[str]] = {}
    for csv_file in sorted(os.listdir(solver_dir)):
        if 'sensitivity' not in csv_file or not csv_file.endswith('.csv'):
            continue
        match = _FILE_NAME_RE.fullmatch(csv_file)
        if match is None:
            raise ValueError(f'Cannot tell the condition of the sensitivity file {csv_file} in {solver_dir}, '
                             f'expected a name like sensitivity_<condition>_SPC_<species index>.csv')
        paths_by_condition.setdefault(int(match.group(1)), []).append(os.path.join(solver_dir, csv_file))

    return {'conditions': [_parse_condition_csvs(paths_by_condition[condition])
                           for condition in sorted(paths_by_condition)]}


def _parse_condition_csvs(csv_paths: list[str]) -> dict:
    """Parse and merge the RMG SA CSV files of a single condition, one per observable."""
    result: dict[str, dict] = {'time': [], 'kinetics': {}, 'thermo': {}}

    time_set = False
    for csv_path in csv_paths:
        time_data, kinetics, thermo = parse_rmg_sa_csv(csv_path)

        if not time_set and time_data:
            result['time'] = time_data
            time_set = True

        # Merge kinetics
        for obs, params in kinetics.items():
            if obs not in result['kinetics']:
                result['kinetics'][obs] = {}
            result['kinetics'][obs].update(params)

        # Merge thermo
        for obs, params in thermo.items():
            if obs not in result['thermo']:
                result['thermo'][obs] = {}
            result['thermo'][obs].update(params)

    return result


def rmg_sa_csvs_to_sa_dict(solver_dir: str,
                            chem_annotated_path: str | None = None,
                            ) -> dict:
    """Parse RMG SA CSVs and return a standardized per-condition sa_dict.

    This is the main entry point for converting RMG CSV output into the
    format used by ``T3.sa_dict`` and understood by
    ``sa_dict_to_yaml`` / ``sa_dict_from_yaml``.

    Args:
        solver_dir: Path to the ``solver/`` directory containing
                    ``sensitivity_*.csv`` files.
        chem_annotated_path: Optional path to ``chem_annotated.inp``.
                             When provided, RMG reaction indices in the
                             CSV headers are mapped to Chemkin indices.

    Returns:
        A dict with keys ``'time'``, ``'kinetics'``, ``'thermo'``,
        each value being a list with one entry per condition.
    """
    # Optionally remap reaction indices from RMG numbering to Chemkin numbering
    rmg_to_chem: dict[int, int] = {}
    if chem_annotated_path and os.path.isfile(chem_annotated_path):
        chem_to_rmg = get_chem_to_rmg_rxn_index_map(chem_annotated_path)
        rmg_to_chem = {v: k for k, v in chem_to_rmg.items()}

    sa_dict: dict[str, list] = {'time': [], 'kinetics': [], 'thermo': []}
    for condition in parse_rmg_sa_csvs(solver_dir)['conditions']:
        sa_dict['time'].append(np.array(condition['time']))
        sa_dict['kinetics'].append({obs: {rmg_to_chem.get(idx, idx): np.array(v) for idx, v in params.items()}
                                    for obs, params in condition['kinetics'].items()})
        sa_dict['thermo'].append({obs: {spc: np.array(v) for spc, v in params.items()}
                                  for obs, params in condition['thermo'].items()})
    return sa_dict
