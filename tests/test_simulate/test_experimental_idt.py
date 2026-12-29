"""Tests for versioned, per-point experimental IDT comparisons."""

import copy
import logging
import math
import os
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from unittest import mock

import cantera as ct
import numpy as np
import pytest
import yaml
from pydantic import ValidationError

from t3.schema import ExperimentalIDTFile, RMGSpecies
from t3.simulate.cantera_idt import (CanteraIDT, compute_source_defined_idt,
                                     source_defined_idt_is_resolved)
from t3.common import SIMULATE_TEST_DATA_BASE_PATH, convert_time_to_seconds


TEST_DIR_IDT = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test')


def _point() -> dict:
    """Return a minimal valid version-1 experimental point."""
    return {
        'temperature': {'value': 1200.0, 'units': 'K'},
        'pressure': {'value': 10.0, 'units': 'bar'},
        'composition': [
            {'smiles': 'C', 'mole_fraction': 0.095057},
            {'smiles': '[O][O]', 'mole_fraction': 0.190114},
            {'smiles': 'N#N', 'mole_fraction': 0.714829},
        ],
        'apparatus': 'shock tube',
        'ignition_definition': {'target': 'temperature', 'type': 'd/dt max'},
        'idt': {'value': 2.5, 'units': 'ms'},
        'uncertainty': {'value': 0.2, 'units': 'ms'},
        'source': {'doi': '10.0000/example', 'record': 'Table 2, point 17'},
    }


def _adapter() -> CanteraIDT:
    """Construct the reduced methane adapter used by per-point integration tests."""
    model = os.path.join(TEST_DIR_IDT, 'iteration_4', 'RMG', 'cantera_from_ck', 'chem_annotated.yaml')
    rmg = {'species': [
        {'label': 'methane', 'smiles': 'C', 'concentration': 0, 'role': 'fuel',
         'equivalence_ratios': [1.0]},
        {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0, 'role': 'oxidizer'},
        {'label': 'N2', 'smiles': 'N#N', 'concentration': 0, 'role': 'diluent'},
    ]}
    return CanteraIDT(t3={}, rmg=rmg, paths={'cantera annotated': model, 'figs': None}, logger=None)


def _rcm_history_point() -> dict:
    """Use the repository methane mechanism with a synthetic compression stroke."""
    point = _point()
    point.update({
        'apparatus': 'rapid compression machine',
        'initial_temperature': {'value': 1100.0, 'units': 'K'},
        'initial_pressure': {'value': 2.0, 'units': 'bar'},
        'temperature': {'value': 1400.0, 'units': 'K'},
        'pressure': {'value': 5.0, 'units': 'bar'},
        'idt': {'value': 10.0, 'units': 'ms'},
        'volume_history': {
            'time': {'values': [0.0, 1.0, 2.0, 20.0], 'units': 'ms'},
            'volume': {'values': [100.0, 75.0, 50.0, 50.0], 'units': 'cm3'},
        },
    })
    return point


def _parsed_rcm_point(point=None):
    """Validate a history-driven point for physics tests."""
    return ExperimentalIDTFile.model_validate({'version': 1, 'points': [point or _rcm_history_point()]}).points[0]


def test_rcm_volume_history_schema_accepts_units_and_initial_states():
    point = _rcm_history_point()
    point['volume_history']['compression_time'] = {'value': 2000.0, 'units': 'us'}
    parsed = _parsed_rcm_point(point)
    times, volumes = parsed.volume_history.to_si()
    assert times == [0.0, 0.001, 0.002, 0.02]
    assert volumes == pytest.approx([1e-4, 7.5e-5, 5e-5, 5e-5])
    assert parsed.volume_history.end_of_compression == 0.002
    assert parsed.initial_temperature.value == 1100.0
    assert parsed.temperature.value == 1400.0


def test_rcm_volume_history_schema_allows_absent_compressed_state_labels():
    point = _rcm_history_point()
    del point['temperature']
    del point['pressure']

    parsed = _parsed_rcm_point(point)

    assert parsed.temperature is None
    assert parsed.pressure is None


@pytest.mark.parametrize('field', ['temperature', 'pressure'])
def test_history_free_point_requires_compressed_state_labels(field):
    point = _point()
    del point[field]

    with pytest.raises(ValidationError, match='temperature and pressure are required without a volume_history'):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


@pytest.mark.parametrize('mutation, message', [
    ({'time': {'values': [0.0], 'units': 's'}, 'volume': {'values': [1.0], 'units': 'm3'}}, 'at least two'),
    ({'time': {'values': [0.0, 1.0], 'units': 's'}}, 'equal length'),
    ({'time': {'values': [0.0, 1.0, 1.0, 2.0], 'units': 's'}}, 'strictly increasing'),
    ({'time': {'values': [0.0, 2.0, 1.0, 3.0], 'units': 's'}}, 'strictly increasing'),
    ({'time': {'values': [0.0, math.inf, 2.0, 3.0], 'units': 's'}}, 'finite'),
    ({'time': {'values': [0.0, math.nan, 2.0, 3.0], 'units': 's'}}, 'finite'),
    ({'volume': {'values': [1.0, 0.0, 0.5, 0.5], 'units': 'L'}}, 'greater than zero'),
    ({'volume': {'values': [1.0, -1.0, 0.5, 0.5], 'units': 'L'}}, 'greater than zero'),
    ({'volume': {'values': [1.0, math.inf, 0.5, 0.5], 'units': 'L'}}, 'finite'),
    ({'volume': {'values': [1.0, math.nan, 0.5, 0.5], 'units': 'L'}}, 'finite'),
    ({'volume': {'values': [1.0, 5e-324, 0.5, 0.5], 'units': 'cm3'}}, 'greater than zero'),
    ({'time': {'values': [0.0, 5e-324, 1.0, 2.0], 'units': 'us'}}, 'strictly increasing'),
    ({'time': {'values': [0.0, 1.0, 2.0, 3.0], 'units': 'minutes'}}, 's'),
    ({'volume': {'values': [1.0, 0.75, 0.5, 0.5], 'units': 'mm3'}}, 'm3'),
    ({'compression_time': {'value': math.inf, 'units': 's'}}, 'finite'),
    ({'compression_time': {'value': 21.0, 'units': 'ms'}}, 'within the history'),
    ({'compression_time': {'value': -1.0, 'units': 'ms'}}, 'within the history'),
    ({'time': {'values': [-1e308, 0.0, 1.0, 1e308], 'units': 's'}}, 'horizon.*finite'),
    ({'time': {'values': [-1e308, 1e308, 1e308, 1e308], 'units': 's'}}, 'strictly increasing'),
    ({'volume': {'values': [1.0, 1e308, 0.5, 0.5], 'units': 'm3'}}, 'slopes.*finite'),
])
def test_rcm_volume_history_schema_rejects_invalid_history(mutation, message):
    point = _rcm_history_point()
    point['volume_history'].update(mutation)
    with pytest.raises(ValidationError, match=message):
        _parsed_rcm_point(point)


def test_rcm_volume_history_schema_rejects_shock_tube():
    point = _rcm_history_point()
    point['apparatus'] = 'shock tube'
    with pytest.raises(ValidationError, match='only.*rapid compression machine'):
        _parsed_rcm_point(point)


@pytest.mark.parametrize('field', ['initial_temperature', 'initial_pressure'])
def test_rcm_volume_history_schema_requires_initial_state(field):
    point = _rcm_history_point()
    del point[field]
    with pytest.raises(ValidationError, match='initial_temperature and initial_pressure'):
        _parsed_rcm_point(point)


@pytest.mark.parametrize('time_units, time_factor', [('s', 1.0), ('ms', 1000.0), ('us', 1e6)])
@pytest.mark.parametrize('volume_units, volume_factor', [('m3', 1.0), ('cm3', 1e6), ('L', 1000.0)])
def test_rcm_volume_history_schema_converts_all_units(time_units, time_factor, volume_units, volume_factor):
    point = _rcm_history_point()
    point['volume_history']['time'] = {'values': [0.0, 0.002 * time_factor], 'units': time_units}
    point['volume_history']['volume'] = {'values': [1e-4 * volume_factor, 5e-5 * volume_factor], 'units': volume_units}
    times, volumes = _parsed_rcm_point(point).volume_history.to_si()
    assert times == pytest.approx([0.0, 0.002])
    assert volumes == pytest.approx([1e-4, 5e-5])


def test_rcm_volume_history_schema_compression_time_overrides_minimum():
    point = _rcm_history_point()
    point['volume_history']['compression_time'] = {'value': 1.0, 'units': 'ms'}
    assert _parsed_rcm_point(point).volume_history.end_of_compression == 0.001
    del point['volume_history']['compression_time']
    assert _parsed_rcm_point(point).volume_history.end_of_compression == 0.002


@pytest.mark.parametrize('time_values, compression_time, accepted', [
    ([2**52, 2**52 + 2, 2**52 + 4], 2**52 + 4, False),
    ([0.0, 2.0, 4.0], 4.0, True),
])
def test_rcm_volume_history_schema_rejects_unrepresentable_horizon(
        time_values, compression_time, accepted):
    point = _rcm_history_point()
    point['idt'] = {'value': 10.0, 'units': 'ms'}
    point['volume_history']['time'] = {'values': time_values, 'units': 's'}
    point['volume_history']['volume']['values'] = [100.0, 75.0, 50.0]
    point['volume_history']['compression_time'] = {'value': compression_time, 'units': 's'}
    if accepted:
        _parsed_rcm_point(point)
    else:
        with pytest.raises(ValidationError, match='horizon.*post-compression window'):
            _parsed_rcm_point(point)


@pytest.mark.parametrize('field', ['initial_temperature', 'initial_pressure'])
def test_rcm_volume_history_schema_rejects_initial_state_without_history(field):
    point = _point()
    point[field] = _rcm_history_point()[field]
    with pytest.raises(ValidationError, match='require a volume_history'):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


@pytest.mark.parametrize('pressure', [
    {'value': 1e308, 'units': 'atm'},
    {'value': 5e-324, 'units': 'Pa'},
])
def test_rcm_volume_history_schema_checks_initial_pressure_in_si(pressure):
    point = _rcm_history_point()
    point['initial_pressure'] = pressure
    with pytest.raises(ValidationError, match='initial_pressure converted to Pa'):
        _parsed_rcm_point(point)


def test_rcm_volume_history_schema_validates_existing_versioned_files():
    root = Path(__file__).resolve().parents[2]
    validated = []
    for folder in ('examples', 'tests'):
        for path in (root / folder).rglob('*.yaml'):
            with path.open() as stream:
                data = yaml.safe_load(stream)
            if isinstance(data, dict) and data.get('version') == 1 and 'points' in data:
                ExperimentalIDTFile.model_validate(data)
                validated.append(path)
    assert root / 'examples/idt_with_experiment/experimental_idt_v1.yaml' in validated


def test_versioned_example_compositions_are_configured_in_example_input():
    """Every versioned example composition SMILES is present in its input species."""
    root = Path(__file__).resolve().parents[2]
    with (root / 'examples/idt_with_experiment/experimental_idt_v1.yaml').open() as stream:
        experimental = yaml.safe_load(stream)
    with (root / 'examples/idt_with_experiment/input.yml').open() as stream:
        configured = yaml.safe_load(stream)

    configured_smiles = {species['smiles'] for species in configured['rmg']['species']}
    example_smiles = {
        species['smiles']
        for point in experimental['points']
        for species in point['composition']
    }
    assert example_smiles <= configured_smiles


def test_rcm_volume_history_nonreactive_isentropic_compression():
    adapter = _adapter()
    point = _rcm_history_point()
    point['composition'] = [{'smiles': 'N#N', 'mole_fraction': 1.0}]
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture, reactive=False)
    gas = ct.Solution(adapter.paths['cantera annotated'])
    gas.TPX = 1100.0, 2e5, mixture
    initial_entropy, initial_density = gas.entropy_mass, gas.density
    gas.SV = initial_entropy, 1.0 / (2.0 * initial_density)
    compression_index = int(np.flatnonzero(np.isclose(history.t, 0.002, atol=1e-14))[0])
    assert history.T[compression_index] == pytest.approx(gas.T, rel=0.005)
    assert history.P[compression_index] == pytest.approx(gas.P, rel=0.005)
    assert history.volume[compression_index] == pytest.approx(5e-5, rel=1e-6)
    assert history.T[0] == 1100.0
    assert history.P[0] == pytest.approx(2e5)
    assert history.volume == pytest.approx(np.interp(history.t, [0.0, 0.001, 0.002, 0.02],
                                                    [1e-4, 7.5e-5, 5e-5, 5e-5]), rel=1e-6)
    assert history.t[-1] == pytest.approx(0.102)
    assert history.volume[-1] == pytest.approx(5e-5, rel=1e-6)


def test_rcm_volume_history_integrates_through_long_history_end():
    adapter = _adapter()
    point = _rcm_history_point()
    point['idt'] = {'value': 1.0, 'units': 'ms'}
    point['composition'] = [{'smiles': 'N#N', 'mole_fraction': 1.0}]
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    assert history.t[-1] == 0.02


def test_rcm_volume_history_reactive_ignition_is_relative_to_compression():
    adapter = _adapter()
    parsed = _parsed_rcm_point()
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    mask = history.t >= parsed.volume_history.end_of_compression
    expected = compute_source_defined_idt(history.t[mask] - 0.002, history.T[mask], 'd/dt max')
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [_rcm_history_point()]})
    assert result['n_matched'] == 1
    assert result['points'][0]['idt_sim'] == pytest.approx(expected, rel=1e-9)
    assert result['points'][0]['temperature'] == {'value': 1400.0, 'units': 'K'}
    assert result['points'][0]['pressure'] == {'value': 5.0, 'units': 'bar'}
    assert expected > 0
    assert np.max(history.T) > 2000


def test_rcm_volume_history_simulates_without_compressed_state_labels():
    adapter = _adapter()
    point = _rcm_history_point()
    del point['temperature']
    del point['pressure']

    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})

    assert result['n_matched'] == 1
    assert result['points'][0]['idt_sim'] > 0
    assert result['points'][0]['temperature'] is None
    assert result['points'][0]['pressure'] is None


def test_rcm_volume_history_ignition_does_not_depend_on_time_origin():
    adapter = _adapter()
    point = _rcm_history_point()
    original = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    point['volume_history']['time']['values'] = [5.0, 6.0, 7.0, 25.0]
    shifted = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert original['n_matched'] == shifted['n_matched'] == 1
    # An input that differs in its last digit alone moves this time by some 1e-6, since the solver then takes other steps.
    assert shifted['points'][0]['idt_sim'] == pytest.approx(original['points'][0]['idt_sim'], rel=1e-4)


def test_rcm_volume_history_long_tail_does_not_hide_fast_ignition():
    adapter = _adapter()
    point = _rcm_history_point()
    original = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    point['volume_history']['time']['values'][-1] = 2000.0
    extended = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert original['n_matched'] == extended['n_matched'] == 1
    assert extended['points'][0]['idt_sim'] == pytest.approx(original['points'][0]['idt_sim'], rel=0.005)


def _dense_rcm_ignition_delay(adapter, point, event_start, event_end):
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    samples = np.unique(np.concatenate((parsed.volume_history.to_si()[0],
                                        [parsed.volume_history.end_of_compression, parsed.volume_history_horizon],
                                        np.linspace(event_start, event_end, 5001))))
    history = adapter._simulate_rcm_volume_history(parsed, mixture, sample_times=samples)
    mask = (history.t >= event_start) & (history.t <= event_end)
    return compute_source_defined_idt(history.t[mask] - parsed.volume_history.end_of_compression,
                                     history.T[mask], 'd/dt max')


def test_rcm_volume_history_resolves_ignition_between_long_delay_grid_samples():
    adapter = _adapter()
    point = _rcm_history_point()
    point['initial_temperature']['value'] = 1000.0
    point['idt'] = {'value': 10.0, 'units': 's'}
    expected = _dense_rcm_ignition_delay(adapter, point, 0.002, 0.052)
    assert 0.004 < expected < 0.008
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert result['n_matched'] == 1
    assert result['points'][0]['idt_sim'] == pytest.approx(expected, rel=0.05)


def test_rcm_volume_history_resolves_late_ignition_between_history_grid_samples():
    adapter = _adapter()
    point = _rcm_history_point()
    point['initial_temperature']['value'] = 800.0
    point['volume_history']['compression_time'] = {'value': 0.002, 'units': 's'}
    point['volume_history']['time'] = {'values': [0.0, 0.002, 6.0, 6.001, 9.0], 'units': 's'}
    point['volume_history']['volume']['values'] = [100.0, 99.0, 99.0, 20.0, 20.0]
    expected = _dense_rcm_ignition_delay(adapter, point, 6.001, 6.041)
    late_stroke_delay = 6.001 - 0.002
    assert 0.0002 < expected - late_stroke_delay < 0.0004
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert result['n_matched'] == 1
    actual = result['points'][0]['idt_sim']
    assert actual == pytest.approx(expected, rel=0.05)
    assert actual - late_stroke_delay == pytest.approx(expected - late_stroke_delay, rel=0.05)


@pytest.mark.parametrize('units, factor', [('s', 1.0), ('ms', 1000.0), ('us', 1e6)])
def test_rcm_volume_history_duration_limit_is_validated_in_si(units, factor):
    point = _rcm_history_point()
    point['volume_history']['time'] = {
        'values': [factor, 1.001 * factor, 1.002 * factor, 11.000001 * factor], 'units': units,
    }
    with pytest.raises(ValidationError, match='volume_history duration.*no greater than 10 s'):
        _parsed_rcm_point(point)
    point['volume_history']['time']['values'][-1] = 11.0 * factor
    point['idt'] = {'value': 10.0, 'units': 's'}
    parsed = _parsed_rcm_point(point)
    assert parsed.volume_history.to_si()[0][-1] == 11.0
    assert parsed.volume_history_horizon == parsed.volume_history.end_of_compression + 10.0


def test_rcm_volume_history_large_history_uses_adaptive_steps(monkeypatch):
    adapter = _adapter()
    point = _rcm_history_point()
    point['composition'] = [{'smiles': 'N#N', 'mole_fraction': 1.0}]
    point['volume_history']['time'] = {'values': np.linspace(0.0, 0.02, 10000).tolist(), 'units': 's'}
    point['volume_history']['volume'] = {'values': np.linspace(100.0, 50.0, 10000).tolist(), 'units': 'cm3'}
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)

    def reject_fixed_grid(*args, **kwargs):
        raise AssertionError('RCM integration must sample adaptive steps, not a fixed linspace grid')

    monkeypatch.setattr('t3.simulate.cantera_idt.np.linspace', reject_fixed_grid)
    started = perf_counter()
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    reference = adapter._simulate_rcm_volume_history(parsed, mixture, reactive=False, sample_times=history.t)
    elapsed = perf_counter() - started
    assert elapsed < 30.0, f'Two 10,000-point runs exceeded the 30 s budget: {elapsed:.3f} s'
    assert np.array_equal(history.t, reference.t)
    assert np.all(np.isin(parsed.volume_history.to_si()[0], history.t))
    assert history.t[-1] == parsed.volume_history_horizon


def test_rcm_volume_history_half_max_mechanical_crossing_is_not_ignition():
    adapter = _adapter()
    point = _rcm_history_point()
    point['initial_temperature']['value'] = 900.0
    point['volume_history']['compression_time'] = {'value': 2.0, 'units': 'ms'}
    point['volume_history']['time']['values'] = [0.0, 1.0, 2.0, 2.002, 2.004, 20.0]
    point['volume_history']['volume']['values'] = [100.0, 75.0, 50.0, 30.0, 50.0, 50.0]
    point['ignition_definition'] = {'target': 'pressure', 'type': '1/2 max'}
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    assert np.max(history.T) > 2000.0
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert result['points'][0]['idt_sim'] is None
    assert 'no ignition within horizon' in result['points'][0]['refusal']['detail']


def test_rcm_volume_history_simulation_errors_remain_typed_failures(monkeypatch):
    adapter = _adapter()

    def fail_simulation(*args, **kwargs):
        raise ValueError('RCM integration failed')

    monkeypatch.setattr(adapter, '_simulate_rcm_volume_history', fail_simulation)
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [_rcm_history_point()]})
    assert result['points'][0]['refusal'] == {'reason': 'simulation failed', 'detail': 'RCM integration failed'}
    assert result['points'][0]['idt_sim'] is None


@pytest.mark.parametrize('criterion', ['d/dt max', 'd/dt max extrapolated', 'max', '1/2 max'])
def test_rcm_volume_history_chemical_guard_uses_defining_peak(criterion):
    times = np.asarray([0.0, 0.1, 0.2, 0.3, 0.4])
    target = np.asarray([1.0, 1.0, 2.0, 10.0, 8.0])
    reference = np.full(5, 1000.0)
    heated = reference + np.asarray([0.0, 0.0, 3.0, 10.0, 8.0])
    assert CanteraIDT._rcm_has_chemical_heating(times, target, heated, reference, criterion)
    assert not CanteraIDT._rcm_has_chemical_heating(times, target, reference, reference, criterion)
    assert not CanteraIDT._rcm_has_chemical_heating(times[:2], target[:2], heated[:2], reference[:2], criterion)


def test_rcm_volume_history_mechanical_pressure_peak_is_not_ignition():
    adapter = _adapter()
    point = _rcm_history_point()
    point['composition'] = [{'smiles': 'N#N', 'mole_fraction': 1.0}]
    point['ignition_definition']['target'] = 'pressure'
    point['volume_history']['time']['values'] = [0.0, 2.0, 2.4, 2.6, 3.0, 4.0, 20.0]
    point['volume_history']['volume']['values'] = [100.0, 50.0, 70.0, 55.0, 70.0, 70.0, 70.0]
    point['volume_history']['compression_time'] = {'value': 2.0, 'units': 'ms'}
    parsed = _parsed_rcm_point(point)
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter._simulate_rcm_volume_history(parsed, mixture)
    mask = history.t >= 0.002
    mechanical_delay = compute_source_defined_idt(history.t[mask] - 0.002, history.P[mask], 'd/dt max')
    assert 0.0004 < mechanical_delay < 0.0006
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert result['points'][0]['idt_sim'] is None
    assert result['points'][0]['refusal']['reason'] == 'ignition not resolved'
    assert 'no ignition within horizon' in result['points'][0]['refusal']['detail']


def test_rcm_volume_history_free_result_matches_existing_path_exactly():
    adapter = _adapter()
    point = _point()
    point['apparatus'] = 'rapid compression machine'
    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]}).points[0]
    assert parsed.volume_history is None
    mixture, _ = adapter._map_experimental_composition(parsed.composition)
    history = adapter.simulate_idt_for_a_point(
        r=0, t=1200.0, p=10.0, x=mixture, phi=None, infile=adapter.paths['cantera annotated'],
        save_fig=False, max_idt=1.0, apparatus='rapid compression machine', return_time_history=True,
    )
    expected = compute_source_defined_idt(history.t, history.T, 'd/dt max')
    result = adapter._compare_versioned_experiment({'version': 1, 'points': [point]})
    assert result['points'][0]['idt_sim'] == expected


def test_versioned_experimental_idt_schema_accepts_explicit_point():
    """The versioned schema accepts a complete, normalized mole-fraction point."""
    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [_point()]})

    assert parsed.version == 1
    assert parsed.points[0].idt.units == 'ms'
    assert parsed.points[0].source.record == 'Table 2, point 17'


@pytest.mark.parametrize('idt', [
    {'value': 1e308, 'units': 's'},
    {'value': 11, 'units': 's'},
])
def test_versioned_experimental_idt_schema_rejects_idt_over_ten_seconds(idt):
    """The versioned schema bounds converted experimental IDTs to ten seconds."""
    point = _point()
    point['idt'] = idt

    with pytest.raises(ValidationError, match='10 s'):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


def test_versioned_experimental_idt_schema_accepts_idt_at_ten_seconds():
    """The ten-second IDT limit is inclusive and conversion respects units."""
    point = _point()
    point['idt'] = {'value': 10000, 'units': 'ms'}

    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})

    assert parsed.points[0].idt.value == 10000


@pytest.mark.parametrize('temperature', [
    {'value': -273.15, 'units': 'degC'},
    {'value': -300, 'units': 'degC'},
    {'value': 0, 'units': 'K'},
])
def test_versioned_experimental_idt_schema_rejects_nonpositive_kelvin(temperature):
    """Temperature validation occurs after conversion to Kelvin."""
    point = _point()
    point['temperature'] = temperature

    with pytest.raises(ValidationError, match='Kelvin'):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


def test_versioned_experimental_idt_schema_accepts_zero_celsius():
    """Zero Celsius is a valid positive Kelvin temperature."""
    point = _point()
    point['temperature'] = {'value': 0, 'units': 'degC'}

    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})

    assert parsed.points[0].temperature.value == 0


@pytest.mark.parametrize('idt', [
    {'value': 5e-324, 'units': 'us'},
    {'value': 5e-324, 'units': 'micro-s'},
    {'value': 1e-322, 'units': 'ms'},
])
def test_versioned_experimental_idt_schema_rejects_idt_underflowing_to_zero(idt):
    """A positive subnormal IDT that converts to exactly zero seconds is rejected.

    ``Field(gt=0)`` on the raw value cannot catch this: the unit factor is applied
    afterwards, and ``5e-324 * 1e-6`` underflows to ``0.0``. Such a point used to
    validate cleanly and then divide by zero at the ``math.log10(simulated_idt /
    experimental_idt)`` comparison.
    """
    # Pin the fixture to the state the guard defends against. Without these two assertions a
    # value that stays non-zero after conversion -- 1e-320 ms is 1e-323, not 0.0 -- would make
    # this test silently exercise nothing.
    assert idt['value'] > 0, 'the fixture must be positive, or Field(gt=0) is what rejects it'
    assert convert_time_to_seconds(idt['value'], idt['units']) == 0.0, \
        'the fixture must underflow to exactly zero seconds, or it tests the wrong guard'

    point = _point()
    point['idt'] = idt

    with pytest.raises(ValidationError, match='greater than 0 s'):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


def test_versioned_experimental_idt_schema_accepts_smallest_representable_idt():
    """The lower bound is on the converted value, so a tiny-but-representable IDT still validates."""
    point = _point()
    point['idt'] = {'value': 1e-3, 'units': 'us'}

    parsed = ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})

    assert parsed.points[0].idt.value == 1e-3


def test_simulate_idt_for_a_point_rejects_nonfinite_horizon():
    """The integration horizon must be finite before reactor integration starts."""
    with pytest.raises(ValueError, match='finite integration horizon'):
        _adapter().simulate_idt_for_a_point(
            r=0,
            t=1200.0,
            p=10.0,
            x={'CH4': 0.1, 'O2': 0.2, 'N2': 0.7},
            phi=None,
            infile='not-a-real-file.yaml',
            max_idt=math.inf,
        )


@pytest.mark.parametrize(
    ('mutation', 'message'),
    [
        (lambda point: point.__setitem__('temperature', {'value': 1200.0}), 'units'),
        (lambda point: point['ignition_definition'].__setitem__('target', 'CH2O'), 'target'),
        (lambda point: point['ignition_definition'].__setitem__('type', 'onset'), 'type'),
        (lambda point: point.__setitem__('composition', []), 'at least one species'),
        (lambda point: point['composition'].append(copy.deepcopy(point['composition'][0])), 'must be unique'),
        (lambda point: point['composition'][0].__setitem__('mole_fraction', 0.5), 'must sum to 1.0'),
        (lambda point: point['temperature'].__setitem__('value', math.inf), 'finite'),
        (lambda point: point['temperature'].__setitem__('value', math.nan), 'finite'),
        (lambda point: point['pressure'].__setitem__('value', math.inf), 'finite'),
        (lambda point: point['pressure'].__setitem__('value', math.nan), 'finite'),
        (lambda point: point['idt'].__setitem__('value', math.inf), 'finite'),
        (lambda point: point['idt'].__setitem__('value', math.nan), 'finite'),
        (lambda point: point['uncertainty'].__setitem__('value', math.inf), 'finite'),
        (lambda point: point['uncertainty'].__setitem__('value', math.nan), 'finite'),
        (lambda point: point['composition'][0].__setitem__('mole_fraction', math.inf), 'finite'),
        (lambda point: point['composition'][0].__setitem__('mole_fraction', math.nan), 'finite'),
    ],
)
def test_versioned_experimental_idt_schema_rejects_invalid_fields(mutation, message):
    """Missing units and unknown source criteria fail validation, not simulation."""
    point = _point()
    mutation(point)

    with pytest.raises(ValidationError, match=message):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [point]})


@pytest.mark.parametrize(
    ('criterion_type', 'expected'),
    [
        ('d/dt max', 2.0),
        ('d/dt max extrapolated', 1.5),
    ],
)
def test_pressure_trace_derivative_criteria_have_hand_known_answers(criterion_type, expected):
    """A piecewise pressure trace has max slope at 2 s and baseline tangent at 1.5 s."""
    times = [0.0, 1.0, 2.0, 3.0, 4.0]
    pressure = [1.0, 1.0, 2.0, 5.0, 5.0]

    assert compute_source_defined_idt(times, pressure, criterion_type) == pytest.approx(expected)


@pytest.mark.parametrize(
    ('criterion_type', 'expected'),
    [
        ('max', 3.0),
        ('1/2 max', 2.0),
    ],
)
def test_temperature_trace_peak_criteria_have_hand_known_answers(criterion_type, expected):
    """The peak is 4 at 3 s, and half of the rise, from 0 to 4, is reached at exactly 2 s."""
    times = [0.0, 1.0, 2.0, 3.0, 4.0]
    temperature = [0.0, 1.0, 2.0, 4.0, 3.0]

    assert compute_source_defined_idt(times, temperature, criterion_type) == pytest.approx(expected)


def test_source_defined_criterion_refuses_degenerate_trace_and_unknown_type():
    """Trace validation and unknown criteria fail explicitly."""
    assert compute_source_defined_idt([0.0], [1.0], 'max') is None
    with pytest.raises(ValueError, match='Unknown source-defined'):
        compute_source_defined_idt([0.0, 1.0], [0.0, 1.0], 'onset')


@pytest.mark.parametrize('criterion_type', ['d/dt max', 'd/dt max extrapolated'])
def test_derivative_criterion_requires_post_ignition_resolution(criterion_type):
    """A continuing ramp is truncated, while a trace with a decayed slope is resolved."""
    times = [0, 1, 2, 3, 4, 5, 6, 7]

    assert not source_defined_idt_is_resolved(times, [300, 301, 302, 303, 304, 305, 306, 307],
                                              criterion_type, 'temperature')
    assert source_defined_idt_is_resolved(times, [300, 300, 310, 400, 500, 500, 500, 500],
                                          criterion_type, 'temperature')


def test_adaptive_derivative_criterion_accepts_declining_pressure_after_ignition():
    """A post-ignition pressure decline does not invalidate an interior slope peak."""
    times = [0, 1, 2, 3, 4, 5, 6]
    pressure = [1.0, 1.0, 2.0, 20.0, 19.5, 19.0, 18.5]

    assert source_defined_idt_is_resolved(
        times, pressure, 'd/dt max', 'pressure', adaptive_sampling=True,
    )


@pytest.mark.parametrize('criterion_type', ['max', '1/2 max'])
def test_peak_criterion_requires_peak_or_plateau_within_trace(criterion_type):
    """A boundary peak is truncated, while an interior plateau resolves the source criterion."""
    times = [0, 1, 2, 3, 4]

    assert not source_defined_idt_is_resolved(times, [1, 2, 3, 4, 5], criterion_type, 'pressure')
    assert source_defined_idt_is_resolved(times, [1, 2, 5, 5, 5], criterion_type, 'pressure')


@pytest.mark.parametrize('criterion_type', ['max', '1/2 max'])
def test_adaptive_peak_criterion_rejects_clustered_still_rising_tail(criterion_type):
    """A clustered adaptive tail does not resolve a trace that is still rising."""
    times = [0.0, 0.2, 0.5, 0.9, 0.9998, 0.9999, 1.0]
    temperature = [600.0 + 1500.0 * time for time in times]

    assert not source_defined_idt_is_resolved(
        times, temperature, criterion_type, 'temperature', adaptive_sampling=True,
    )


def test_adaptive_peak_criterion_accepts_clustered_tail_after_plateau():
    """Clustered adaptive samples resolve when the trace plateau spans elapsed time."""
    times = [0.0, 0.2, 0.5, 0.8, 0.9, 0.9998, 0.9999, 1.0]
    temperature = [600.0, 900.0, 1300.0, 2100.0, 2100.0, 2100.0, 2100.0, 2100.0]

    assert source_defined_idt_is_resolved(
        times, temperature, 'max', 'temperature', adaptive_sampling=True,
    )


def test_fixed_grid_peak_criterion_keeps_sample_tail_behavior():
    """Fixed-grid traces retain their existing sample-count tail behavior."""
    times = [0, 1, 2, 3, 4]

    assert not source_defined_idt_is_resolved(
        times, [1, 2, 3, 4, 5], 'max', 'pressure', adaptive_sampling=False,
    )
    assert source_defined_idt_is_resolved(
        times, [1, 2, 5, 5, 5], 'max', 'pressure', adaptive_sampling=False,
    )


def test_versioned_shock_tube_comparison_scores_point_and_refuses_excited_targets(tmp_path):
    """A direct shock-tube point is finite; absent OH* and CH* are typed refusals."""
    points = [_point()]
    for target in ('pressure', 'OH'):
        matched = copy.deepcopy(points[0])
        matched['ignition_definition']['target'] = target
        points.append(matched)
    for target in ('OH*', 'CH*'):
        refused = copy.deepcopy(points[0])
        refused['ignition_definition']['target'] = target
        points.append(refused)
    path = tmp_path / 'experimental.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': points}))

    result = _adapter().compare_with_experiment(str(path))

    assert result['n_points'] == 5
    assert result['n_matched'] == 3
    assert result['n_refused'] == 2
    assert result['refusals_by_reason'] == {'target species absent': 2}
    assert math.isfinite(result['points'][0]['idt_sim'])
    assert result['points'][0]['criterion'] == points[0]['ignition_definition']
    assert result['points'][0]['source'] == points[0]['source']
    assert result['points'][3]['refusal']['reason'] == 'target species absent'
    assert result['points'][4]['refusal']['reason'] == 'target species absent'


def test_versioned_comparison_refuses_unmappable_species(tmp_path):
    """A structurally valid SMILES absent from configured/model species is refused per point."""
    point = _point()
    point['composition'] = [{'smiles': '[Xe]', 'mole_fraction': 1.0}]
    path = tmp_path / 'unmappable.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': [point, copy.deepcopy(point)]}))

    result = _adapter().compare_with_experiment(str(path))

    assert result['n_matched'] == 0
    assert result['refusals_by_reason'] == {'unmappable species': 2}
    assert result['points'][0]['refusal']['reason'] == 'unmappable species'
    assert '[Xe]' in result['points'][0]['refusal']['detail']


def _adapter_with_twins(tmp_path, *names: str) -> CanteraIDT:
    """
    Construct the reduced methane adapter on a model that also holds, for each full name such as ``OH(6)``,
    a copy without reactions named ``OH(906)``, so that two model species share the base name.
    """
    adapter = _adapter()
    model = yaml.safe_load(Path(adapter.paths['cantera annotated']).read_text())
    for name in names:
        twin = copy.deepcopy(next(species for species in model['species'] if species['name'] == name))
        twin['name'] = name.replace('(', '(90')
        model['species'].append(twin)
        model['phases'][0]['species'].append(twin['name'])
    path = tmp_path / 'twins.yaml'
    path.write_text(yaml.safe_dump(model, sort_keys=False))
    return CanteraIDT(t3={}, rmg=adapter.rmg, paths={'cantera annotated': str(path), 'figs': None}, logger=None)


def _heptane_adapter(oxygen_label: str) -> CanteraIDT:
    """Construct an adapter on the C7H16 model, which holds both ``O2(2)`` and ``O2(877)``."""
    model = os.path.join(TEST_DIR_IDT, 'iteration_3', 'RMG', 'cantera_from_ck', 'chem_annotated.yaml')
    species = [{'label': 'n-heptane', 'smiles': 'CCCCCCC'}, {'label': oxygen_label, 'smiles': '[O][O]'},
               {'label': 'H2O2', 'smiles': 'OO'}, {'label': 'N2', 'smiles': 'N#N'}]
    rmg = {'species': [RMGSpecies(**entry).model_dump() for entry in species]}
    return CanteraIDT(t3={}, rmg=rmg, paths={'cantera annotated': model, 'figs': None}, logger=None)


def _heptane_point(oxidizer: str) -> dict:
    """Return a point with n-heptane and the given oxidizer SMILES."""
    point = _point()
    point['composition'] = [{'smiles': 'CCCCCCC', 'mole_fraction': 0.05}, {'smiles': oxidizer, 'mole_fraction': 0.2},
                            {'smiles': 'N#N', 'mole_fraction': 0.75}]
    return point


def _compare(adapter: CanteraIDT, tmp_path, points: list[dict]) -> dict:
    """Compare the adapter with a version-1 file of the given points."""
    path = tmp_path / 'points.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': points}))
    return adapter.compare_with_experiment(str(path))


def _shock_tube_points(criterion: str, conditions: list[tuple[float, float]]) -> list[dict]:
    """Return one point for each temperature and pressure [bar], for a criterion on the temperature."""
    points = list()
    for temperature, pressure in conditions:
        point = _point()
        point['temperature']['value'], point['pressure']['value'] = temperature, pressure
        point['ignition_definition']['type'] = criterion
        points.append(point)
    return points


@pytest.mark.parametrize('criterion, expected', [('d/dt max', [6.684e-3, 3.385e-3, 1.794e-3, 0.9761e-3, 0.5402e-3]),
                                                 ('d/dt max extrapolated', None)])
def test_ignition_time_long_before_the_end_is_compared(tmp_path, criterion, expected):
    """Points that ignite within 7 ms of a run of 1 s are compared, though most samples are just after the ignition."""
    conditions = [(temperature, 40.0) for temperature in (1000.0, 1050.0, 1100.0, 1150.0, 1200.0)]
    result = _compare(_adapter(), tmp_path, _shock_tube_points(criterion, conditions))
    assert [point['refusal'] for point in result['points']] == [None] * 5
    if expected is not None:
        assert [point['idt_sim'] for point in result['points']] == pytest.approx(expected, rel=1e-3)


def test_ignition_time_at_a_tight_tolerance_is_compared(tmp_path):
    """At an absolute tolerance of 1e-20 the samples stand even closer together after the ignition: 14 of 14 points are compared."""
    conditions = [(1000.0 + 50.0 * i, pressure) for pressure in (10.0, 40.0) for i in range(7)]
    made = _adapter()
    adapter = CanteraIDT(t3={}, rmg=made.rmg, paths=made.paths, logger=None, atol=1e-20)
    result = _compare(adapter, tmp_path, _shock_tube_points('d/dt max', conditions))
    refused = [condition for condition, point in zip(conditions, result['points']) if point['refusal'] is not None]
    assert refused == [] and result['n_matched'] == 14


@pytest.mark.parametrize('make_point, stand_in, marked', [(_point, None, False), (_point, 0.3, True),
                                                          (_rcm_history_point, 0.3, False)],
                         ids=['whole_ignition', 'part_of_0.3', 'volume_history'])
def test_first_stage_mark_of_an_experimental_point(tmp_path, monkeypatch, make_point, stand_in, marked):
    """
    The record of a point has the part of full reaction, and under a half of it a mark, with one warning in T3's log. A
    point with a volume history has none of it, since its compression heats it too.
    """
    adapter = _adapter()
    adapter.logger = mock.MagicMock()
    if stand_in is not None:
        monkeypatch.setattr(adapter, '_part_of_full_reaction', lambda *args: (500.0, stand_in))
    result = _compare(adapter, tmp_path, [make_point()])
    (record,) = result['points']
    assert record['refusal'] is None and result['rmse_log'] == abs(record['log10_error'])
    assert record.get('partial_ignition') is (True if marked else None)
    if make_point is _rcm_history_point:
        assert 'highest_rise' not in record and 'part_of_full_reaction' not in record
    elif stand_in is None:
        assert record.get('part_of_full_reaction') == pytest.approx(1, abs=0.02) and record['highest_rise'] > 1000
    else:
        assert (record['highest_rise'], record['part_of_full_reaction']) == (500.0, stand_in)
    warnings = [call.args[0] for call in adapter.logger.warning.call_args_list]
    assert len(warnings) == marked
    if marked:
        assert 'point 1 ' in warnings[0] and 'first of two stages' in warnings[0]
        assert 'sensitivity.max_idt' in warnings[0]


def test_first_stage_mark_of_an_experimental_point_whose_run_ended_too_early(tmp_path):
    """
    The run of a point ends at 0.3 ms, between the two stages. The time is that of the first one, as before, and one run
    is made: the comparison only marks it.
    """
    point = _point()
    point['temperature']['value'], point['idt'] = 1300.0, {'value': 0.01, 'units': 'ms'}
    point['ignition_definition'] = {'target': 'OH', 'type': 'd/dt max'}
    adapter = _adapter()
    adapter.logger, adapter.max_idt = mock.MagicMock(), 3e-4
    with mock.patch.object(adapter, '_integrate_point', side_effect=adapter._integrate_point) as integrate:
        (record,) = _compare(adapter, tmp_path, [point])['points']
    assert integrate.call_count == 1
    assert record['refusal'] is None and record['idt_sim'] == pytest.approx(1.27e-4, rel=0.02)
    assert record.get('partial_ignition') is True and record['part_of_full_reaction'] < 0.05
    ((line,),) = [call.args for call in adapter.logger.warning.call_args_list]
    assert 'to 0.0003 s' in line


def _compare_trace(tmp_path, monkeypatch, history: ct.SolutionArray, criterion: str) -> dict:
    """Compare one point whose simulation returns the given trace, and return its record."""
    adapter = _adapter()
    monkeypatch.setattr(adapter, 'simulate_idt_for_a_point', lambda **kwargs: history)
    return _compare(adapter, tmp_path, _shock_tube_points(criterion, [(1200.0, 10.0)]))['points'][0]


def test_ignition_time_of_a_run_cut_in_the_ignition_is_refused(tmp_path, monkeypatch):
    """A run that ends at its steepest rise, or five samples after it, did not show that this is the ignition."""
    adapter = _adapter()
    mixture = {'methane(1)': 0.095057, 'O2(2)': 0.190114, 'N2': 0.714829}
    history = adapter.simulate_idt_for_a_point(r=0, t=1200.0, p=10.0, x=mixture, phi=None, infile=adapter.paths['cantera annotated'],
                                               save_fig=False, max_idt=1.0, apparatus='shock tube', return_time_history=True)
    steepest = int(np.argmax(np.gradient(history.T, history.t)))
    assert history.t[steepest] == pytest.approx(2.62e-3, rel=1e-2) and len(history.t) > steepest + 100
    for criterion in ('d/dt max', 'd/dt max extrapolated', '1/2 max'):
        for more_samples in (0, 5):
            point = _compare_trace(tmp_path, monkeypatch, history[:steepest + 1 + more_samples], criterion)
            assert point['refusal']['reason'] == 'ignition not resolved', (criterion, more_samples)
            assert point['idt_sim'] is None


@pytest.mark.parametrize('criterion, expected', [('max', None), ('1/2 max', 1.0502e-3)])
def test_ignition_time_of_a_trace_whose_last_samples_are_far_apart(tmp_path, monkeypatch, criterion, expected):
    """
    A made-up trace, highest at its last sample: 40 samples, of which the last three are flat and the last four are not.
    For half of the rise, at 1650 K, the end is the last three samples. For the maximum itself it is the last tenth, so
    that its time, 1 s, is refused.
    """
    times = np.concatenate((np.linspace(0, 1e-3, 20), np.linspace(1.1e-3, 1e-2, 17), [0.95, 0.975, 1.0]))
    temperatures = np.concatenate((np.full(20, 300.0), np.linspace(2990.0, 2995.0, 17), [2999.99, 2999.995, 3000.0]))
    history = ct.SolutionArray(ct.Solution(_adapter().paths['cantera annotated']), len(times), extra={'t': times})
    history.TPX = temperatures, 1e6, {'N2': 1.0}
    point = _compare_trace(tmp_path, monkeypatch, history, criterion)
    if expected is None:
        assert point['refusal']['reason'] == 'ignition not resolved'
    else:
        assert point['refusal'] is None and point['idt_sim'] == pytest.approx(expected, rel=1e-4)


def _errors(caplog) -> list[str]:
    """Return the messages that the IDT adapter's module logged at error level."""
    # Select by number: another package may rename a level for the whole process.
    return [record.getMessage() for record in caplog.records
            if record.name == 't3.simulate.cantera_idt' and record.levelno == logging.ERROR]


def test_ambiguous_composition_species_refuses_its_point_only(tmp_path, caplog):
    """A SMILES whose label matches two model species refuses its point; the H2O2 point is still compared."""
    result = _compare(_heptane_adapter('O2'), tmp_path, [_heptane_point('[O][O]'), _heptane_point('OO')])

    refused, sound = result['points']
    assert refused['refusal']['reason'] == 'ambiguous species'
    for text in ("'O2'", "'O2(2)'", "'O2(877)'"):
        assert text in refused['refusal']['detail']
    assert refused['idt_sim'] is None
    assert sound['refusal'] is None
    assert math.isfinite(sound['idt_sim']) and math.isfinite(sound['log10_error'])
    assert (result['n_matched'], result['n_refused']) == (1, 1)
    assert result['refusals_by_reason'] == {'ambiguous species': 1}
    assert result['status'] == 'compared'
    errors = _errors(caplog)
    assert len(errors) == 1
    assert 'point 1' in errors[0] and refused['refusal']['detail'] in errors[0]


def test_full_name_as_the_input_label_resolves_an_ambiguous_composition(tmp_path):
    """The remedy of the refusal works: a full name is a label the T3 input takes, and the point is compared."""
    refused = _compare(_heptane_adapter('O2'), tmp_path, [_heptane_point('[O][O]')])['points'][0]
    assert 'In the T3 input, change the label' in refused['refusal']['detail']

    adapter = _heptane_adapter('O2(2)')
    point = _compare(adapter, tmp_path, [_heptane_point('[O][O]')])['points'][0]
    assert point['refusal'] is None
    assert math.isfinite(point['log10_error'])
    assert adapter.experimental_smiles_lookup['[O][O]'] == 'O2(2)'


def test_ambiguous_ignition_target_refuses_its_point_only(tmp_path, caplog):
    """A target that two model species share refuses its point; the temperature point is still compared."""
    ambiguous = _point()
    ambiguous['ignition_definition']['target'] = 'OH'
    adapter = _adapter_with_twins(tmp_path, 'OH(6)')
    result = _compare(adapter, tmp_path, [ambiguous, _point()])

    refused, sound = result['points']
    detail = refused['refusal']['detail']
    assert refused['refusal']['reason'] == 'ambiguous species'
    for text in ("'OH'", "'OH(6)'", "'OH(906)'"):
        assert text in detail
    # A target with an index is refused by the schema, so the text must not ask for one.
    assert 'cannot name one of them' in detail
    assert 'full name' not in detail.lower() and 'full cantera name' not in detail.lower()
    ambiguous['ignition_definition']['target'] = 'OH(6)'
    with pytest.raises(ValidationError):
        ExperimentalIDTFile.model_validate({'version': 1, 'points': [ambiguous]})
    assert sound['refusal'] is None
    assert math.isfinite(sound['idt_sim']) and math.isfinite(sound['log10_error'])
    assert result['refusals_by_reason'] == {'ambiguous species': 1}
    assert result['status'] == 'compared'
    errors = _errors(caplog)
    assert len(errors) == 1
    assert 'point 1' in errors[0] and detail in errors[0]


def test_experiment_with_only_ambiguous_points_says_no_point_compared(tmp_path, caplog):
    """When ambiguity refuses every point, the result says so and one more error line names the names."""
    by_target = _point()
    by_target['ignition_definition']['target'] = 'OH'
    by_target['composition'] = [{'smiles': 'C', 'mole_fraction': 0.1}, {'smiles': 'N#N', 'mole_fraction': 0.9}]
    adapter = _adapter_with_twins(tmp_path, 'OH(6)', 'O2(2)')
    result = _compare(adapter, tmp_path, [_point(), by_target])

    assert result['status'] == 'no point compared'
    assert (result['n_matched'], result['n_refused'], result['rmse_log']) == (0, 2, None)
    assert result['refusals_by_reason'] == {'ambiguous species': 2}
    errors = _errors(caplog)
    assert len(errors) == 3
    summary = [message for message in errors if 'no point compared' in message]
    assert len(summary) == 1
    for text in ("'O2'", "'O2(2)'", "'O2(902)'", "'OH'", "'OH(6)'", "'OH(906)'"):
        assert text in summary[0]


def _unmappable_point() -> dict:
    """Return a point whose one species, xenon, is in no model of this file."""
    point = _point()
    point['composition'] = [{'smiles': '[Xe]', 'mole_fraction': 1.0}]
    return point


def test_experiment_refused_for_mixed_reasons_says_no_point_compared(tmp_path, caplog):
    """When different reasons refuse every point, one error line gives each reason's count and the ambiguous name."""
    result = _compare(_adapter_with_twins(tmp_path, 'O2(2)'), tmp_path, [_point(), _unmappable_point()])

    assert result['status'] == 'no point compared'
    assert result['refusals_by_reason'] == {'ambiguous species': 1, 'unmappable species': 1}
    summary = [message for message in _errors(caplog) if 'no point compared' in message]
    assert len(summary) == 1
    for text in ('2 points', 'ambiguous species: 1', 'unmappable species: 1', "'O2'", "'O2(2)'", "'O2(902)'"):
        assert text in summary[0]


def test_experiment_refused_without_ambiguity_says_no_point_compared(tmp_path, caplog):
    """The error line does not depend on ambiguity, and without one it names no ambiguous species."""
    result = _compare(_adapter(), tmp_path, [_unmappable_point(), _unmappable_point()])

    assert result['status'] == 'no point compared'
    summary = [message for message in _errors(caplog) if 'no point compared' in message]
    assert len(summary) == 1
    assert '2 points' in summary[0] and 'unmappable species: 2' in summary[0]
    assert 'ambiguous' not in summary[0].lower()


def test_versioned_file_without_points_logs_an_error(tmp_path, caplog):
    """A version-1 file that holds no point compares nothing, and one error line says so."""
    result = _compare(_adapter(), tmp_path, [])

    assert result == {'version': 1, 'status': 'no point compared', 'n_points': 0, 'n_matched': 0, 'n_refused': 0,
                      'refusals_by_reason': {}, 'rmse_log': None, 'points': []}
    assert _errors(caplog) == ['Experimental IDT comparison: no point compared, the file holds no point.']


def _compare_unversioned(tmp_path, simulated: dict, data: list[dict]) -> dict:
    """Compare a file without a version with the simulated IDTs of one reactor, keyed by temperature, at 10 bar."""
    path = tmp_path / 'unversioned.yaml'
    path.write_text(yaml.safe_dump({'citation': 'Legacy et al., 2024', 'data': data}))
    adapter = _adapter()
    adapter.reactor_idt_dict = {0: {1.0: {10.0: simulated}}}
    return adapter.compare_with_experiment(str(path))


def test_unversioned_file_without_a_match_logs_an_error(tmp_path, caplog):
    """When no point of an unversioned file is matched, one error line gives the citation and the count of points."""
    for simulated, measured in (({}, 0.002), ({1000.0: 0.001}, 0.0)):
        caplog.clear()
        point = {'T': 1000.0, 'P': 10.0, 'phi': 1.0}
        result = _compare_unversioned(tmp_path, simulated, [{**point, 'idt': measured}] * 2)

        assert result == {'citation': 'Legacy et al., 2024', 'n_points': 2, 'n_matched': 0, 'rmse_log': None,
                          'points': [{**point, 'idt_exp': measured, 'idt_sim': None, 'log10_error': None}] * 2}
        assert _errors(caplog) == ['Experimental comparison (Legacy et al., 2024): no matched points (0 of 2).']


def test_unversioned_file_without_points_logs_an_error(tmp_path, caplog):
    """An unversioned file that holds no point leaves the same error line, with the count 0."""
    result = _compare_unversioned(tmp_path, {1000.0: 0.001}, [])

    assert result == {'citation': 'Legacy et al., 2024', 'n_points': 0, 'n_matched': 0, 'rmse_log': None, 'points': []}
    assert _errors(caplog) == ['Experimental comparison (Legacy et al., 2024): no matched points (0 of 0).']


def _mixture_point(fractions: dict[str, float]) -> dict:
    """Return a point with the given mole fractions by SMILES."""
    point = _point()
    point['composition'] = [{'smiles': smiles, 'mole_fraction': fraction} for smiles, fraction in fractions.items()]
    return point


def _refusal_detail(adapter: CanteraIDT, tmp_path, smiles: str, fractions: dict[str, float]) -> str:
    """Compare two points of one mixture, check that both are refused for ``smiles`` alike, and return the detail."""
    points = _compare(adapter, tmp_path, [_mixture_point(fractions), _mixture_point(fractions)])['points']
    for point in points:
        assert point['refusal'] is not None, (f"{smiles!r} ran as {adapter.experimental_smiles_lookup[smiles]!r}: "
                                              f"idt_sim {point['idt_sim']}, log10_error {point['log10_error']}")
        assert point['refusal']['reason'] == 'unmappable species'
        assert repr(smiles) in point['refusal']['detail']
        assert point['idt_sim'] is None and point['log10_error'] is None
    assert points[0]['refusal'] == points[1]['refusal']
    return points[0]['refusal']['detail']


@pytest.mark.parametrize('smiles, fractions', [
    ('CO', {'CO': 0.05, 'C': 0.05, '[O][O]': 0.175, 'N#N': 0.725}),
    ('O', {'O': 0.05, 'C': 0.09, '[O][O]': 0.18, 'N#N': 0.68}),
], ids=['methanol', 'water'])
def test_species_that_is_not_in_the_input_is_refused(tmp_path, smiles, fractions):
    """Methanol is not the model's ``CO(12)`` and water is not its ``O(7)``: the text says to add the species."""
    detail = _refusal_detail(_adapter(), tmp_path, smiles, fractions)
    assert 'Add it to the species of the T3 input' in detail


def test_input_species_whose_label_is_not_in_the_model_is_refused(tmp_path):
    """Methanol that the input labels ``MeOH`` is refused for that label, and is not to be added to the input."""
    adapter = _adapter()
    adapter.rmg['species'].append({'label': 'MeOH', 'smiles': 'CO', 'concentration': 0})
    detail = _refusal_detail(adapter, tmp_path, 'CO', {'CO': 0.05, 'C': 0.05, '[O][O]': 0.175, 'N#N': 0.725})
    assert "'MeOH'" in detail and 'the model has no species of that label' in detail
    assert 'Add it' not in detail


@pytest.mark.parametrize('label, smiles, name', [
    ('methane', 'C', 'methane(1)'), ('CO', '[C-]#[O+]', 'CO(12)'), ('H2O', 'O', 'H2O(8)')])
def test_input_species_is_mapped_by_its_structure(label, smiles, name):
    """A species of the input is found by its structure and gets the model name of its label."""
    adapter = _adapter()
    if label != 'methane':
        adapter.rmg['species'].append({'label': label, 'smiles': smiles, 'concentration': 0})
    composition = [SimpleNamespace(smiles=smiles, mole_fraction=1.0)]
    assert adapter._map_experimental_composition(composition) == ({name: 1.0}, None)


def test_versioned_rcm_point_uses_post_compression_constant_pressure_reactor(tmp_path):
    """An RCM point is simulated directly at its post-compression state."""
    point = _point()
    point['apparatus'] = 'rapid compression machine'
    path = tmp_path / 'rcm.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': [point]}))

    result = _adapter().compare_with_experiment(str(path))

    assert result['n_matched'] == 1
    assert math.isfinite(result['points'][0]['idt_sim'])
    assert result['points'][0]['apparatus'] == 'rapid compression machine'


def test_versioned_point_reports_typed_unresolved_ignition(tmp_path):
    """A constant-pressure RCM half-maximum at t=0 is not counted as matched."""
    point = _point()
    point['apparatus'] = 'rapid compression machine'
    point['ignition_definition'] = {'target': 'pressure', 'type': '1/2 max'}
    path = tmp_path / 'degenerate-rcm.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'points': [point]}))

    result = _adapter().compare_with_experiment(str(path))

    assert result['n_matched'] == 0
    assert result['refusals_by_reason'] == {'ignition not resolved': 1}
    assert result['points'][0]['refusal']['reason'] == 'ignition not resolved'


def test_unversioned_comparison_preserves_official_main_result_shape_and_values(tmp_path):
    """A golden official/main legacy result remains byte-for-byte equal as Python data."""
    path = tmp_path / 'legacy.yaml'
    path.write_text(yaml.safe_dump({
        'citation': 'Legacy et al., 2024',
        'data': [{'T': 1001, 'P': 10, 'phi': 1.0, 'idt': 0.002}],
    }))
    adapter = _adapter()
    adapter.reactor_idt_dict = {0: {1.0: {10.0: {1000.0: 0.001}}}}

    result = adapter.compare_with_experiment(str(path))

    assert result == {
        'citation': 'Legacy et al., 2024',
        'n_points': 1,
        'n_matched': 1,
        'rmse_log': 0.3010299956639812,
        'points': [{
            'T': 1001.0,
            'P': 10.0,
            'phi': 1.0,
            'idt_exp': 0.002,
            'idt_sim': 0.001,
            'log10_error': -0.3010299956639812,
        }],
    }
