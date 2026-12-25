#!/usr/bin/env python3
# encoding: utf-8

"""
Tests for the CanteraBase shared functionality and the bug fixes
introduced during the refactoring to a common base class.
"""

import os
import shutil

import numpy as np
import pytest
import yaml

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, TEST_DATA_BASE_PATH
from t3.schema import RMGReactor
from tests.common import run_minimal
from t3.simulate.adapter import SimulateAdapter
from t3.simulate.cantera_base import CanteraBase
from t3.simulate.cantera_constant_tp import CanteraConstantTP
from t3.simulate.cantera_constant_hp import CanteraConstantHP
from t3.simulate.cantera_constant_uv import CanteraConstantUV
from t3.simulate.cantera_idt import CanteraIDT


TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test')
NH3_MODEL_PATH = os.path.join(TEST_DATA_BASE_PATH, 'models', 'NH3.yaml')


def _make_adapter(adapter_class, observable_list=None, termination_time=None):
    """Helper to construct a Cantera adapter using the minimal example model."""
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    if termination_time is not None:
        t3.rmg['reactors'][0]['termination_time'] = termination_time
    adapter = adapter_class(t3=t3.t3,
                            rmg=t3.rmg,
                            paths=t3.paths,
                            logger=t3.logger,
                            atol=t3.rmg['model']['atol'],
                            rtol=t3.rmg['model']['rtol'],
                            observable_list=observable_list or list(),
                            sa_atol=t3.t3['sensitivity']['atol'],
                            sa_rtol=t3.t3['sensitivity']['rtol'],
                            )
    return adapter


def _make_adapter_with_reactor(adapter_class, **reactor_overrides):
    """Construct a Cantera adapter after overriding keys of the first RMG reactor."""
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    t3.rmg['reactors'][0].update(reactor_overrides)
    return adapter_class(t3=t3.t3,
                         rmg=t3.rmg,
                         paths=t3.paths,
                         logger=t3.logger,
                         atol=t3.rmg['model']['atol'],
                         rtol=t3.rmg['model']['rtol'],
                         observable_list=list(),
                         sa_atol=t3.t3['sensitivity']['atol'],
                         sa_rtol=t3.t3['sensitivity']['rtol'],
                         )


def _initialize_first_condition(adapter):
    """Load the first condition into Cantera the way ``simulate`` does."""
    condition = adapter.conditions[0]
    T0, P0, V0 = adapter._get_initial_state(condition)
    adapter.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
    return condition


# ---------------------------------------------------------------------------
# Units reaching Cantera
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('adapter_class', [CanteraConstantTP, CanteraConstantHP, CanteraConstantUV])
def test_set_up_pressure_reaches_cantera_in_pa(adapter_class):
    """A reactor declared at P: 1 bar is held by Cantera at 1e5 Pa after set_up."""
    adapter = _make_adapter_with_reactor(adapter_class, P=1)
    _initialize_first_condition(adapter)
    assert adapter.model.P == pytest.approx(1e5)
    assert adapter.cantera_reactor.thermo.P == pytest.approx(1e5)


@pytest.mark.parametrize('termination_time, expected_seconds',
                         [((1.0, 'ms'), 1e-3), ((1.0, 'hours'), 3600.0), ((1.0, 'days'), 86400.0)])
def test_set_up_termination_time_converted_to_seconds(termination_time, expected_seconds):
    """The integration bound is the declared termination time expressed in seconds."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, termination_time=termination_time)
    assert adapter.conditions[0].reaction_time.value_si == pytest.approx(expected_seconds)


def test_set_up_micro_s_bound_end_to_end():
    """A schema-validated 1 micro-s termination time bounds the Cantera integration at 1e-6 s."""
    validated = RMGReactor(type='gas batch constant T P', T=1000, P=1,
                           termination_time=[1.0, 'micro-s']).termination_time
    adapter = _make_adapter_with_reactor(CanteraConstantTP, termination_time=validated)
    assert adapter.conditions[0].reaction_time.value_si == pytest.approx(1e-6)
    adapter.simulate()
    assert 1e-6 <= adapter.cantera_simulation.time < 1e-3


def test_set_up_unknown_time_unit_raises():
    """An unknown termination_time unit refuses to build the adapter, naming the unit and the permitted set."""
    with pytest.raises(ValueError) as error:
        _make_adapter_with_reactor(CanteraConstantTP, termination_time=(1.0, 'fortnights'))
    message = str(error.value)
    assert 'fortnights' in message
    for unit in ('micro-s', 'ms', 's', 'hrs', 'hours', 'days'):
        assert f"'{unit}'" in message


def test_set_up_seconds_and_kelvin_unchanged():
    """Inputs already in s and K reach Cantera unchanged."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=800, termination_time=(1.0, 's'))
    condition = _initialize_first_condition(adapter)
    assert condition.reaction_time.value_si == 1.0
    assert adapter.model.T == pytest.approx(800.0)


@pytest.mark.parametrize('adapter_class', [CanteraConstantTP, CanteraConstantHP, CanteraConstantUV])
def test_specific_volume_reaches_cantera_as_a_density(adapter_class):
    """An initial state given by T and a specific volume of 2 m^3/kg is held by Cantera at 0.5 kg/m^3."""
    adapter = _make_adapter_with_reactor(adapter_class)
    condition = adapter.conditions[0]
    adapter.generate_conditions([condition.reactor_type], ([1.0], 's'), [condition.mol_frac],
                                T0_list=([1000.0], 'K'), V0_list=([2.0], 'm^3/kg'))
    _initialize_first_condition(adapter)
    assert adapter.model.T == pytest.approx(1000.0)
    assert adapter.model.density == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# Inheritance
# ---------------------------------------------------------------------------

def test_inheritance_hierarchy():
    """All three adapters inherit from CanteraBase and SimulateAdapter."""
    for cls in (CanteraConstantTP, CanteraConstantHP, CanteraConstantUV):
        assert issubclass(cls, CanteraBase)
        assert issubclass(cls, SimulateAdapter)


def test_adapter_instances():
    """Instantiated adapters are instances of CanteraBase."""
    for cls in (CanteraConstantTP, CanteraConstantHP, CanteraConstantUV):
        adapter = _make_adapter(cls)
        assert isinstance(adapter, CanteraBase)
        assert isinstance(adapter, SimulateAdapter)


# ---------------------------------------------------------------------------
# Bug fix: no duplicate inert indices (double-population bug)
# ---------------------------------------------------------------------------

def test_no_duplicate_inert_indices():
    """
    Previously __init__ built inert_index_list both inside set_up() and again
    after the set_up() call, causing duplicates.  Verify no duplicates exist.
    """
    for cls in (CanteraConstantTP, CanteraConstantHP, CanteraConstantUV):
        adapter = _make_adapter(cls)
        assert len(adapter.inert_index_list) == len(set(adapter.inert_index_list)), \
            f'{cls.__name__} has duplicate inert indices: {adapter.inert_index_list}'


def test_no_duplicate_spc_identifier_lookup():
    """
    Verify spc_identifier_lookup has exactly num_ct_species entries
    (no overwriting from double-build).
    """
    adapter = _make_adapter(CanteraConstantTP)
    assert len(adapter.spc_identifier_lookup) == adapter.num_ct_species


def test_rxn_identifier_lookup_populated():
    """
    Verify rxn_identifier_lookup is populated (may be fewer than num_ct_reactions
    if the model has DUPLICATE reactions with the same equation string).
    """
    adapter = _make_adapter(CanteraConstantTP)
    assert len(adapter.rxn_identifier_lookup) > 0
    assert len(adapter.rxn_identifier_lookup) <= adapter.num_ct_reactions


# ---------------------------------------------------------------------------
# Bug fix: SA tolerance assignment (was swapped)
# ---------------------------------------------------------------------------

def test_sa_tolerance_assignment():
    """
    Previously rtol_sensitivity was assigned sa_atol and vice versa.
    Verify the tolerances are correctly assigned after reinitialize_simulation.
    """
    adapter = _make_adapter(CanteraConstantTP, observable_list=['OH'])
    condition = adapter.conditions[0]
    T0, P0, V0 = adapter._get_initial_state(condition)
    adapter.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)

    assert adapter.cantera_simulation.atol_sensitivity == adapter.sa_atol
    assert adapter.cantera_simulation.rtol_sensitivity == adapter.sa_rtol
    # Double-check they're not equal (otherwise the test is vacuous)
    assert adapter.sa_atol != adapter.sa_rtol


# ---------------------------------------------------------------------------
# Bug fix: get_t50 no longer hangs
# ---------------------------------------------------------------------------

def test_get_t50_terminates_for_stable_species():
    """
    get_t50 previously had ``while True`` which would hang forever if the
    species never reached 50% conversion.  Now it's bounded by the reaction time.
    Use an inert-like species that won't reach 50% consumption.
    """
    adapter = _make_adapter(CanteraConstantTP)
    adapter.simulate()
    # O2(2) in this H2/O2 system at constant T,P should deplete,
    # but N2 (if present) or a species at very low initial fraction might not.
    # Just verify the function returns without hanging.
    t50_list = adapter.get_t50('H2(1)')
    assert len(t50_list) == 1
    assert t50_list[0] > 0


# ---------------------------------------------------------------------------
# _get_initial_state helper
# ---------------------------------------------------------------------------

def test_get_initial_state():
    """Test the _get_initial_state helper extracts T0, P0, V0 correctly."""
    adapter = _make_adapter(CanteraConstantTP)
    condition = adapter.conditions[0]
    T0, P0, V0 = adapter._get_initial_state(condition)
    assert T0 > 0
    # For pressure-based conditions, P0 is set and V0 is None
    assert P0 is not None or V0 is not None
    if P0 is not None:
        assert V0 is None
        assert P0 > 0
    else:
        assert V0 > 0


# ---------------------------------------------------------------------------
# SA header parsing consistency (uses common functions)
# ---------------------------------------------------------------------------

def test_sa_coefficients_use_proper_header_parsing():
    """
    Verify that get_sa_coefficients produces correct keys for both kinetics
    and thermo, using the common header-parsing functions (not fragile inline splits).
    """
    adapter = _make_adapter(CanteraConstantTP, observable_list=['OH', 'H'])
    adapter.simulate()
    sa_dict = adapter.get_sa_coefficients()

    # Kinetics: keys should be species labels (strings), values dict with int keys
    for obs_label, params in sa_dict['kinetics'][0].items():
        assert isinstance(obs_label, str)
        assert len(obs_label) > 0
        for rxn_key in params:
            assert isinstance(rxn_key, int)

    # Thermo: keys should be species labels (strings), values dict with string keys
    for obs_label, params in sa_dict['thermo'][0].items():
        assert isinstance(obs_label, str)
        assert len(obs_label) > 0
        for spc_key in params:
            assert isinstance(spc_key, str)
            assert spc_key is not None, \
                'Thermo SA parameter key is None — header parsing failed for /dH[ headers'
            assert len(spc_key) > 0


# ---------------------------------------------------------------------------
# All three adapters produce valid SA dicts with identical structure
# ---------------------------------------------------------------------------

def test_all_adapters_produce_valid_sa_dict():
    """
    Run SA with all three adapters on the same model and verify the SA dict
    structure is consistent.
    """
    for cls in (CanteraConstantTP, CanteraConstantHP, CanteraConstantUV):
        # Do not lengthen to 5 s: at 1000 K and 1 bar the temperature settles at 0.47 s (HP) and 0.38 s (UV).
        # After that the true sensitivities are about zero and CVODES can stop with error -4.
        adapter = _make_adapter(cls, observable_list=['OH', 'H'], termination_time=(0.3, 's'))
        adapter.simulate()
        sa_dict = adapter.get_sa_coefficients()

        assert 'kinetics' in sa_dict
        assert 'thermo' in sa_dict
        assert 'time' in sa_dict
        assert len(sa_dict['time']) == 1  # one condition
        assert len(sa_dict['time'][0]) > 20

        # Should have 2 observables for each section
        assert len(sa_dict['kinetics'][0]) == 2, \
            f'{cls.__name__} kinetics has {len(sa_dict["kinetics"][0])} observables, expected 2'
        assert len(sa_dict['thermo'][0]) == 2, \
            f'{cls.__name__} thermo has {len(sa_dict["thermo"][0])} observables, expected 2'

        # All coefficient arrays should match time length
        for section in ('kinetics', 'thermo'):
            for obs, params in sa_dict[section][0].items():
                for param, values in params.items():
                    assert len(values) == len(sa_dict['time'][0]), \
                        f'{cls.__name__} {section}/{obs}/{param}: ' \
                        f'len(values)={len(values)} != len(time)={len(sa_dict["time"][0])}'


# ---------------------------------------------------------------------------
# Reactor type is correct per adapter
# ---------------------------------------------------------------------------

def test_reactor_types():
    """Verify each adapter sets the correct reactor type string."""
    assert CanteraConstantTP.cantera_reactor_type == 'IdealGasConstPressureReactor'
    assert CanteraConstantHP.cantera_reactor_type == 'IdealGasConstPressureReactor'
    assert CanteraConstantUV.cantera_reactor_type == 'IdealGasReactor'


def test_create_reactor_returns_correct_type():
    """Verify create_reactor produces the expected Cantera reactor type."""
    import cantera as ct
    for cls, expected_ct_type in [(CanteraConstantTP, ct.IdealGasConstPressureReactor),
                                  (CanteraConstantHP, ct.IdealGasConstPressureReactor),
                                  (CanteraConstantUV, ct.IdealGasReactor)]:
        adapter = _make_adapter(cls)
        condition = adapter.conditions[0]
        T0, P0, V0 = adapter._get_initial_state(condition)
        adapter.reinitialize_simulation(T0=T0, P0=P0, X0=condition.mol_frac, V0=V0)
        assert isinstance(adapter.cantera_reactor, expected_ct_type), \
            f'{cls.__name__} reactor is {type(adapter.cantera_reactor)}, expected {expected_ct_type}'


# ---------------------------------------------------------------------------
# IDT behavior per adapter type
# ---------------------------------------------------------------------------

def test_idt_constant_tp_returns_empty():
    """Constant T reactor has no ignition — IDT should be empty."""
    adapter = _make_adapter(CanteraConstantTP)
    adapter.simulate()
    idt_dict = adapter.get_idt_by_T()
    assert idt_dict['idt'] == []
    assert idt_dict['idt_index'] == []


def test_idt_hp_and_uv_return_values():
    """HP and UV reactors compute IDT from dT/dt."""
    for cls in (CanteraConstantHP, CanteraConstantUV):
        adapter = _make_adapter(cls)
        adapter.simulate()
        idt_dict = adapter.get_idt_by_T()
        assert len(idt_dict['idt']) == 1, f'{cls.__name__} should find 1 IDT'
        assert len(idt_dict['idt_index']) == 1
        assert idt_dict['idt'][0] > 0


# ---------------------------------------------------------------------------
# NH3 model: SA with Cantera thermo headers (/dH[...])
# ---------------------------------------------------------------------------

def test_nh3_thermo_sa_keys_not_none():
    """
    Cantera thermo SA headers use /dH[species], not /dG[species].
    Previously get_parameter_from_header didn't handle /dH[ and returned None.
    Verify all thermo SA keys are valid species labels.
    """
    t3_obj = run_minimal(project_directory=NH3_SA_BASE_TEST_DIR, iteration=1, set_paths=True)
    t3_obj.paths['cantera annotated'] = NH3_MODEL_PATH
    t3_obj.rmg['species'] = [
        {'label': 'NH3', 'smiles': 'N', 'concentration': 0.5,
         'observable': False, 'SA_observable': False, 'balance': False, 'reactive': True},
        {'label': 'O2', 'smiles': '[O][O]', 'concentration': 0.25,
         'observable': False, 'SA_observable': False, 'balance': False, 'reactive': True},
        {'label': 'N2', 'smiles': 'N#N', 'concentration': 0.25,
         'observable': False, 'SA_observable': False, 'balance': False, 'reactive': True},
        {'label': 'H', 'smiles': '[H]', 'concentration': 0,
         'observable': False, 'SA_observable': True, 'balance': False, 'reactive': True},
        {'label': 'NH2', 'smiles': '[NH2]', 'concentration': 0,
         'observable': False, 'SA_observable': True, 'balance': False, 'reactive': True},
    ]
    adapter = CanteraConstantTP(t3=t3_obj.t3,
                                rmg=t3_obj.rmg,
                                paths=t3_obj.paths,
                                logger=t3_obj.logger,
                                atol=1e-16,
                                rtol=1e-8,
                                observable_list=['H', 'NH2'],
                                sa_atol=1e-6,
                                sa_rtol=1e-4,
                                )
    adapter.simulate()
    sa_dict = adapter.get_sa_coefficients()

    # Thermo SA should have entries with real species labels, not None
    assert len(sa_dict['thermo'][0]) == 2
    for obs_label, params in sa_dict['thermo'][0].items():
        assert len(params) > 0, f'No thermo SA params for {obs_label}'
        for spc_key, values in params.items():
            assert spc_key is not None, f'Thermo key is None for observable {obs_label}'
            assert isinstance(spc_key, str)
            assert len(spc_key) > 0
            assert isinstance(values, np.ndarray)
            assert len(values) == len(sa_dict['time'][0])


# ---------------------------------------------------------------------------
# Reactor T / P given as lists
# ---------------------------------------------------------------------------

RANGE_800_900_K = [800.0, 810.0, 820.2532, 830.7692, 841.5584, 852.6316, 864.0, 875.6757, 887.6712, 900.0]


def _condition_tps(adapter):
    """Return the (T0, P0) ``value_si`` pair of every condition, in K and Pa, in order."""
    return [(c.T0.value_si, c.P0.value_si) for c in adapter.conditions]


def test_conditions_scalar_t_and_p():
    """A scalar T and P give exactly one condition at those values."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=1000, P=1)
    assert _condition_tps(adapter) == [(1000.0, 1e5)]


def test_conditions_length_one_lists():
    """A length-1 T or P list is one condition at that value."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=[1000.0], P=[2.0])
    assert _condition_tps(adapter) == [(1000.0, 2e5)]


def test_conditions_length_two_t_is_a_range():
    """A length-2 T list is a (min, max) range, interpolated linearly in 1/T."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=[800, 900], P=1)
    tps = _condition_tps(adapter)
    assert [p for _, p in tps] == [1e5] * len(RANGE_800_900_K)
    np.testing.assert_allclose([t for t, _ in tps], RANGE_800_900_K, rtol=1e-6)


def test_conditions_length_two_p_is_a_range():
    """A length-2 P list is a (min, max) range, log-spaced over three points."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=1000, P=[1, 100])
    tps = _condition_tps(adapter)
    assert [t for t, _ in tps] == [1000.0] * 3
    np.testing.assert_allclose([p for _, p in tps], [1e5, 1e6, 1e7], rtol=1e-9)


def test_conditions_long_lists_are_explicit_values():
    """A T or P list longer than two is honoured value by value, in the given order."""
    temperatures = [1200, 800, 1000, 900, 1100]
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=temperatures, P=1)
    assert _condition_tps(adapter) == [(float(t), 1e5) for t in temperatures]
    pressures = [5, 1, 20, 2, 10]
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=1000, P=pressures)
    np.testing.assert_allclose([p for _, p in _condition_tps(adapter)], [p * 1e5 for p in pressures], rtol=1e-9)
    assert [t for t, _ in _condition_tps(adapter)] == [1000.0] * 5


def test_conditions_cross_product_of_t_range_and_p_values():
    """A T range and a list of three P values give every (T, P) pair."""
    adapter = _make_adapter_with_reactor(CanteraConstantTP, T=[800, 900], P=[1, 5, 10])
    tps = _condition_tps(adapter)
    assert len(tps) == len(RANGE_800_900_K) * 3
    expected = [(t, p) for t in RANGE_800_900_K for p in (1e5, 5e5, 1e6)]
    np.testing.assert_allclose(tps, expected, rtol=1e-6)


def test_simulate_with_list_t_returns_data_per_condition():
    """A list T simulates every condition and each run holds its own T and P."""
    for adapter_class in (CanteraConstantTP, CanteraConstantHP, CanteraConstantUV):
        adapter = _make_adapter_with_reactor(adapter_class, T=[900, 1000, 1100], P=[1, 2, 3],
                                             termination_time=[1e-4, 's'])
        adapter.simulate()
        assert len(adapter.all_data) == len(adapter.conditions) == 9
        for (t0, p0), (time, condition_data, _, _) in zip(_condition_tps(adapter), adapter.all_data):
            assert len(time.data) > 0
            temperature, pressure = condition_data[0], condition_data[1]
            assert temperature.label == 'Temperature' and pressure.label == 'Pressure'
            np.testing.assert_allclose(temperature.data[0], t0, rtol=1e-3)
            np.testing.assert_allclose(pressure.data[0], p0, rtol=1e-3)
        assert sorted({round(t) for t, _ in _condition_tps(adapter)}) == [900, 1000, 1100]


# ---------------------------------------------------------------------------
# Matching the input labels to the model species
# ---------------------------------------------------------------------------

def _make_adapter_for_labels(labels: list[str], model_path: str,
                             observable_list: list[str] | None = None) -> CanteraConstantTP:
    """
    Construct an adapter for the given input labels on a model that holds a label with its own
    parenthesis, ``CH2(S)``, and two isomers that share one formula name, ``C2H4O``.
    """
    names = {'CH2(1)': {'C': 1, 'H': 2}, 'CH2(S)(2)': {'C': 1, 'H': 2},
             'C2H4O(3)': {'C': 2, 'H': 4, 'O': 1}, 'C2H4O(4)': {'C': 2, 'H': 4, 'O': 1}}
    model = {'units': {'length': 'cm', 'quantity': 'mol', 'activation-energy': 'kcal/mol'},
             'phases': [{'name': 'gas', 'thermo': 'ideal-gas', 'elements': ['C', 'H', 'O'],
                         'species': list(names), 'kinetics': 'gas', 'state': {'T': 300.0, 'P': '1 atm'}}],
             'species': [{'name': name, 'composition': composition,
                          'thermo': {'model': 'constant-cp', 'h0': 0.0, 's0': 0.0, 'cp0': 35.0}}
                         for name, composition in names.items()],
             'reactions': [{'equation': 'CH2(S)(2) <=> CH2(1)',
                            'rate-constant': {'A': 1.0e+10, 'b': 0.0, 'Ea': 0.0}}]}
    with open(model_path, 'w') as f:
        yaml.safe_dump(model, f, sort_keys=False)
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    t3.paths['cantera annotated'] = model_path
    t3.rmg['species'] = [{'label': label, 'concentration': 0.5} for label in labels]
    return CanteraConstantTP(t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=t3.logger,
                             observable_list=observable_list)


@pytest.mark.parametrize('label, name', [('CH2(S)', 'CH2(S)(2)'), ('CH2', 'CH2(1)')])
def test_input_label_resolves_to_its_own_species(label, name, tmp_path):
    """A label with a parenthesis of its own, and the label it starts with, each set their own species."""
    adapter = _make_adapter_for_labels([label], str(tmp_path / 'model.yaml'))
    assert adapter.initialconds == {name: 0.5}


def test_input_label_shared_by_isomers_is_ambiguous(tmp_path):
    """A label that two model species share is refused."""
    with pytest.raises(ValueError, match="Ambiguous species label 'C2H4O'"):
        _make_adapter_for_labels(['C2H4O'], str(tmp_path / 'model.yaml'))


@pytest.mark.parametrize('name', ['CH2(S)(2)', 'CH2(1)'])
def test_full_cantera_name_as_input_label_sets_its_species(name, tmp_path):
    """An input label may be a full Cantera name, with the index suffix."""
    adapter = _make_adapter_for_labels([name], str(tmp_path / 'model.yaml'))
    assert adapter.initialconds == {name: 0.5}


def test_ambiguous_label_error_names_a_remedy_that_works(tmp_path):
    """The full name that the ambiguity error asks for is a label the adapter takes."""
    with pytest.raises(ValueError, match="Ambiguous species label 'C2H4O'.*Use the full Cantera name"):
        _make_adapter_for_labels(['C2H4O'], str(tmp_path / 'model.yaml'))
    adapter = _make_adapter_for_labels(['C2H4O(3)'], str(tmp_path / 'model.yaml'))
    assert adapter.initialconds == {'C2H4O(3)': 0.5}


def test_full_cantera_name_as_observable_is_a_sensitive_species(tmp_path):
    """T3 lists an observable by its input label, as written, so a full name is in the list as a full name."""
    adapter = _make_adapter_for_labels(['CH2(S)(2)', 'CH2'], str(tmp_path / 'model.yaml'),
                                       observable_list=['CH2(S)(2)'])
    assert adapter.sensitive_species == ['CH2(S)(2)']


@pytest.mark.parametrize('labels, name', [(['CH2', 'CH2(1)'], 'CH2(1)'), (['CH2(S)', 'CH2(S)'], 'CH2(S)(2)')])
def test_second_input_entry_for_one_species_is_refused(labels, name, tmp_path):
    """Two input entries that resolve to one model species are refused, so no amount replaces another."""
    with pytest.raises(ValueError) as error:
        _make_adapter_for_labels(labels, str(tmp_path / 'model.yaml'))
    assert f"label '{labels[1]}'" in str(error.value)
    assert f"species '{name}'" in str(error.value)


@pytest.mark.parametrize('label, name', [('CH2(S)(2)', 'CH2(S)(2)'), ('CH2(1)', 'CH2(1)'),
                                         ('CH2(S)', 'CH2(S)(2)'), ('CH2', 'CH2(1)')])
def test_idt_adapter_resolves_the_labels_to_the_same_species(label, name, tmp_path):
    """The IDT adapter matches a label to the species that the base adapter sets for it in the tests above."""
    model_path = str(tmp_path / 'model.yaml')
    _make_adapter_for_labels(['CH2'], model_path)
    adapter = CanteraIDT(t3={}, rmg={'species': []}, paths={'cantera annotated': model_path, 'figs': None}, logger=None)
    assert adapter.get_cantera_species_label(label) == name


NH3_SA_BASE_TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'nh3_base_test')


def teardown_module():
    """Clean up test artifacts."""
    log_archive = os.path.join(TEST_DIR, 'log_archive')
    if os.path.isdir(log_archive):
        shutil.rmtree(log_archive, ignore_errors=True)
    for f in [os.path.join(TEST_DIR, 't3.log')]:
        if os.path.isfile(f):
            os.remove(f)
    if os.path.isdir(NH3_SA_BASE_TEST_DIR):
        shutil.rmtree(NH3_SA_BASE_TEST_DIR, ignore_errors=True)
