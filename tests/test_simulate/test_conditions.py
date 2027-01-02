#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_conditions module

The conditions that the simulations run for the ranges, the lists and the reactors of the input, and the inputs that
are refused before RMG runs, since a simulation or RMG cannot run them.
"""

import os
from unittest import mock

import pytest

from arc.common import read_yaml_file

from t3.common import EXAMPLES_BASE_PATH, SIMULATE_TEST_DATA_BASE_PATH
from t3.main import T3
from t3.schema import InputBase, RMGReactor, T3Options
from t3.simulate import cantera_pfr
from t3.simulate.cantera_constant_hp import CanteraConstantHP
from t3.simulate.cantera_constant_tp import CanteraConstantTP
from t3.simulate.cantera_constant_uv import CanteraConstantUV
from t3.simulate.cantera_idt import CanteraIDT
from t3.simulate.cantera_jsr import CanteraJSR
from t3.simulate.cantera_pfr import CanteraPFR
from t3.simulate.cantera_pfr_t_profile import CanteraPFRTProfile
from t3.simulate.rmg_constant_tp import RMGConstantTP
from tests.common import run_minimal

TEST_DIR = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_simulator_test')
GAS, LIQUID = 'gas batch constant T P', 'liquid batch constant T V'
BATCH = [CanteraConstantTP, CanteraConstantHP, CanteraConstantUV, CanteraJSR, CanteraPFR, CanteraPFRTProfile]
pytestmark = pytest.mark.usefixtures('own_folders')


def _make(adapter_class, *reactors, options=None, amounts=None, constant=(), observables=None, **sensitivity):
    """An adapter on the minimal model for the given reactors, with a logger that keeps its calls."""
    t3 = run_minimal(project_directory=TEST_DIR)
    t3.set_paths()
    t3.t3['options'] = T3Options(**(options or dict())).model_dump()
    t3.t3['sensitivity'].update(sensitivity)
    t3.rmg['reactors'] = [RMGReactor(**{'type': GAS, 'termination_time': (1e-4, 's'), **reactor}).model_dump()
                          for reactor in reactors]
    for spc in t3.rmg['species']:
        spc['concentration'] = (amounts or dict()).get(spc['label'], spc['concentration'])
        spc['constant'] = spc['label'] in constant
    return adapter_class(t3=t3.t3, rmg=t3.rmg, paths=t3.paths, logger=mock.Mock(),
                         observable_list=observables or list())


def _points(adapter):
    """The (T in K, P in bar) of each condition, in order."""
    return [(pytest.approx(condition.T0.value_si), pytest.approx(condition.P0.value_si / 1e5))
            for condition in adapter.conditions]


def _lines(adapter, level):
    """The lines that the adapter wrote into the log of T3 at the given level."""
    return [call.args[0] for call in getattr(adapter.logger, level).call_args_list]


# ---------------------------------------------------------------------------
# The conditions of the input
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('adapter_class', BATCH)
@pytest.mark.parametrize('options, expected', [
    (dict(), [(t, p) for t in (800, 1150, 1500) for p in (1, 10 ** 0.5, 10)]),
    (dict(num_sa_per_temperature_range=5, num_sa_per_pressure_range=1),
     [(t, 10 ** 0.5) for t in (800, 975, 1150, 1325, 1500)]),
], ids=['default', 'given'])
def test_the_options_give_the_number_of_conditions(adapter_class, options, expected):
    """A range has three points by default, else as many as the options say: even in T, and in the logarithm of P."""
    adapter = _make(adapter_class, dict(T=[800, 1500], P=[1, 10]), options=options)
    assert _points(adapter) == expected


@pytest.mark.parametrize('adapter_class', BATCH)
def test_each_reactor_of_the_input_is_simulated_to_its_own_time(adapter_class):
    """All reactors of the input are simulated, and not the first one alone."""
    adapter = _make(adapter_class, dict(T=1000, P=1), dict(T=1200, P=10, termination_time=(2, 'ms')))
    assert _points(adapter) == [(1000, 1), (1200, 10)]
    assert [condition.reaction_time.value_si for condition in adapter.conditions] == pytest.approx([1e-4, 2e-3])


@pytest.mark.parametrize('adapter_class', BATCH)
def test_the_lists_of_the_sensitivity_block_are_the_points(adapter_class):
    """Two values of a list are two points and no range. The point outside of the range of the reactor is named."""
    adapter = _make(adapter_class, dict(T=[800, 1500], P=[1, 10]), T_list=[900, 1100], P_list=[2, 20])
    assert _points(adapter) == [(t, p) for t in (900, 1100) for p in (2, 20)]
    (warning,) = _lines(adapter, 'warning')
    assert 'P_list' in warning and '[20' in warning


@pytest.mark.parametrize('temperatures, sensitivity, expected', [
    ((1000, 1200), dict(T_list=[900.0]), [(900, 1)]),
    ((1000, 1000), dict(), [(1000, 1), (1000, 1)]),
], ids=['made equal by a list', 'equal in the input'])
def test_two_reactors_that_a_list_makes_equal_are_one(temperatures, sensitivity, expected):
    """Reactors that a list makes equal run once. Two that the user wrote as equal run twice, as with RMGConstantTP."""
    adapter = _make(CanteraConstantTP, *(dict(T=temperature, P=1) for temperature in temperatures), **sensitivity)
    assert _points(adapter) == expected


def test_a_pressure_list_is_not_used_where_no_reactor_has_a_pressure():
    """A liquid reactor keeps its volume, and the log says that the list is not used."""
    adapter = _make(RMGConstantTP, dict(type=LIQUID, T=[300, 400], P=None, V=1), P_list=[2, 20])
    reactors = adapter.generate_rmg_reactors_for_simulation()['reactors']
    assert [(reactor['T'], reactor['V'], 'P' in reactor) for reactor in reactors] == [
        (temperature, 1, False) for temperature in (300, 350, 400)]
    assert any('P_list' in line and 'not used' in line for line in _lines(adapter, 'warning'))


@pytest.mark.parametrize('together, expected', [
    (True, [(0.3, 0.2), (0.6, 0.3)]),
    (False, [(0.3, 0.2), (0.3, 0.3), (0.6, 0.2), (0.6, 0.3)]),
], ids=['together', 'each'])
def test_a_range_of_amounts_gives_its_mixtures(together, expected):
    """Ranges of H2 and O2 with two points each, which lie inside of the range (see get_interval())."""
    adapter = _make(CanteraConstantTP, dict(T=1000, P=1), amounts={'H2': (0.0, 0.9), 'O2': (0.1, 0.4)},
                    options=dict(num_sa_per_concentration_range=2, modify_concentration_ranges_together=together))
    found = [(condition.mol_frac['H2(1)'], condition.mol_frac['O2(2)']) for condition in adapter.conditions]
    assert found == [pytest.approx(pair) for pair in expected]


@pytest.mark.parametrize('adapter_class', [*BATCH, 'chain'], ids=lambda c: c if isinstance(c, str) else c.__name__)
def test_each_mixture_of_a_range_gives_the_state_of_its_own_run(adapter_class, monkeypatch):
    """A range of H2 gives the same mole fractions at the end as three inputs with one amount each."""
    if adapter_class == 'chain':
        monkeypatch.setattr(cantera_pfr, 'METHOD', 'chain')
        adapter_class = CanteraPFR
    reactor, h2 = dict(T=1300, P=1, termination_time=(1e-3, 's')), (0.3, 0.45, 0.6)

    def last_states(amount):
        adapter = _make(adapter_class, reactor, amounts={'H2': amount})
        adapter.simulate()
        return [[species.data[-1] for species in data[2:]] for _, data, _, _ in adapter.all_data]

    of_range = last_states((h2[0], h2[-1]))
    singles = [last_states(amount)[0] for amount in h2]
    assert len(of_range) == 3
    for found, single in zip(of_range, singles):
        assert found == pytest.approx(single, rel=1e-6, abs=1e-15)
    assert singles[0] != pytest.approx(singles[2], rel=1e-2)


def test_each_mixture_of_a_range_gives_its_own_sensitivities():
    """The coefficients of OH for a range of H2 are those of three inputs with one amount each."""
    def coefficients(amount):
        adapter = _make(CanteraConstantTP, dict(T=1300, P=1), amounts={'H2': amount}, observables=['OH'])
        adapter.simulate()
        return [{key: values[-1] for key, values in condition['OH(4)'].items()}
                for condition in adapter.get_sa_coefficients()['kinetics']]

    of_range = coefficients((0.3, 0.6))
    singles = [coefficients(amount)[0] for amount in (0.3, 0.45, 0.6)]
    assert of_range == [pytest.approx(single, rel=1e-3, abs=1e-9) for single in singles]


def test_all_batch_simulations_have_the_conditions_of_rmgs(caplog):
    """
    Two reactors, one with ranges and one with a list of temperatures: the same conditions in the same order. Amounts
    that are relative to each other are not warned of, since there is no range of them.
    """
    reactors, amounts = [dict(T=[800, 1500], P=[2, 10]), dict(T=[900, 1000, 1100], P=1)], {'H2': 1, 'O2': 3.5}
    of_rmg = _make(RMGConstantTP, *reactors, amounts=amounts).generate_rmg_reactors_for_simulation()['reactors']
    of_cantera = _make(CanteraConstantTP, *reactors, amounts=amounts)
    assert _points(of_cantera) == [(reactor['T'], reactor['P']) for reactor in of_rmg]
    assert len(of_rmg) == 12
    assert not [record for record in caplog.records if 'sum to' in record.getMessage()]


def test_a_condition_is_named_with_its_mixture_if_they_differ():
    """With a range of amounts the temperature and the pressure do not tell two conditions apart."""
    adapter = _make(CanteraConstantTP, dict(T=1000, P=1), amounts={'H2': (0.3, 0.6)})
    texts = [adapter._describe_condition(condition) for condition in adapter.conditions]
    assert len(set(texts)) == 3 and all('H2(1)' in text for text in texts)
    adapter = _make(CanteraConstantTP, dict(T=1000, P=1))
    assert adapter._describe_condition(adapter.conditions[0]) == 'T = 1000 K, P = 1 bar'


def test_a_condition_with_a_pressure_and_a_volume_is_refused():
    """Two of T, P and V give the state. With all three, the pressure would be dropped."""
    adapter = _make(CanteraConstantTP, dict(T=1000, P=1))
    with pytest.raises(ValueError, match='not both'):
        adapter.generate_conditions(['IdealGasReactor'], ([1], 's'), [{'H2(1)': 1}],
                                    ([1000], 'K'), ([1e5], 'Pa'), ([1], 'm^3/kg'))


# ---------------------------------------------------------------------------
# What the log says
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('adapter_class', [CanteraConstantTP, CanteraIDT])
@pytest.mark.parametrize('constant', [(), ('O2',)])
def test_a_constant_species_is_named(adapter_class, constant):
    """One warning names the adapter and the species that the input holds constant, which reacts in the simulation."""
    adapter = _make(adapter_class, dict(T=1300, P=1), constant=constant)
    adapter.simulate()
    warnings = [line for line in _lines(adapter, 'warning') if 'constant' in line]
    assert len(warnings) == len(constant)
    assert all('O2' in line and adapter_class.__name__ in line for line in warnings)


@pytest.mark.parametrize('lists', [dict(), dict(T_list=[900, 1100]), dict(T_list=[900], P_list=[2])])
def test_the_ignition_times_name_the_lists_that_they_do_not_use(lists):
    """The points are those of the reactors, and one warning names each list of the input."""
    adapter = _make(CanteraIDT, dict(T=1300, P=1), **lists)
    adapter.simulate()
    points = [(p, t) for by_p in adapter.reactor_idt_dict[0].values() for p, by_t in by_p.items() for t in by_t]
    assert points == [(1, 1300)]
    warnings = [line for line in _lines(adapter, 'warning') if '_list' in line]
    assert len(warnings) == bool(lists)
    assert all(key in line for line in warnings for key in lists)


def test_a_plug_flow_with_a_temperature_profile_names_its_mixture():
    """The log has the mixture once, as for the other adapters."""
    adapter = _make(CanteraPFRTProfile, dict(T=1000, P=1))
    adapter.simulate()
    assert sum('mixture of this simulation' in line for line in _lines(adapter, 'info')) == 1


# ---------------------------------------------------------------------------
# Inputs that the simulations or RMG cannot run
# ---------------------------------------------------------------------------

def _input(example, change):
    """The validated input of an example of T3 after a change."""
    content = read_yaml_file(os.path.join(EXAMPLES_BASE_PATH, example, 'input.yml'))
    change(content)
    return InputBase(**content)


def _set(sensitivity=None, reactor=None, species=None, drop=()):
    """A change of the sensitivity block, of the first reactor, without the keys to drop, and of the first species."""
    def change(content):
        content['t3']['sensitivity'].update(sensitivity or dict())
        content['rmg']['reactors'][0].update(reactor or dict())
        for key in drop:
            del content['rmg']['reactors'][0][key]
        content['rmg']['species'][0].update(species or dict())
    return change


def _with_ratios(ar=3.76):
    """H2 / O2 by equivalence ratios, with a range for the amount of H2 in RMG, and argon with an amount of its own."""
    def change(content):
        content['t3']['sensitivity']['global_observables'] = ['IDT']
        by_label = {spc['label']: spc for spc in content['rmg']['species']}
        by_label['H2'].update(role='fuel', equivalence_ratios=[0.5, 1.0], concentration=[0.3, 0.6])
        by_label['O2'].update(role='oxidizer')
        content['rmg']['species'].append(dict(label='Ar', smiles='[Ar]', reactive=False, concentration=ar))
    return change


H2_RANGE = dict(concentration=[0.3, 0.6])
BY_CONVERSION = dict(termination_conversion={'H2': 0.5})


@pytest.mark.parametrize('example, change, words', [
    ('liquid_phase', _set(dict(adapter='CanteraConstantTP')), ['CanteraConstantTP', 'liquid', 'RMGConstantTP']),
    ('liquid_phase', _set(dict(adapter='CanteraIDT')), ['CanteraIDT', 'liquid']),
    ('liquid_phase', _set(dict(global_observables=['IDT'])), ['CanteraIDT', 'liquid']),
    ('minimal', _set(dict(adapter='CanteraJSR'), BY_CONVERSION, drop=['termination_time']),
     ['CanteraJSR', 'termination_time']),
    ('minimal', _set(dict(global_observables=['IDT']), species=H2_RANGE), ['CanteraIDT', 'H2', 'equivalence_ratios']),
    ('minimal', _set(dict(adapter='CanteraIDT'), species=H2_RANGE), ['CanteraIDT', 'H2', 'equivalence_ratios']),
    ('minimal', _set(dict(adapter='CanteraRCM'), species=H2_RANGE), ['CanteraRCM', 'H2', 'equivalence_ratios']),
    ('minimal', _with_ratios(ar=[1, 2]), ['CanteraIDT', 'range for: Ar.']),
], ids=['liquid', 'liquid IDT', 'liquid IDT too', 'no time', 'range for IDT', 'range, IDT adapter',
        'range, RCM adapter', 'range beside the roles'])
def test_an_input_that_a_simulation_cannot_run_is_refused(example, change, words):
    """The error names the adapter and what is wrong."""
    with pytest.raises(ValueError) as e:
        _input(example, change)
    assert all(word in str(e.value) for word in words)


@pytest.mark.parametrize('example, change', [
    ('liquid_phase', _set()),
    ('minimal', _set(dict(adapter='RMGConstantTP'), BY_CONVERSION, drop=['termination_time'])),
    ('minimal', _set(dict(adapter=None, global_observables=['IDT']), BY_CONVERSION, drop=['termination_time'])),
    ('minimal', _set(species=H2_RANGE)),
    ('ranged_conditions', _set()),
    ('minimal', _with_ratios()),
], ids=['liquid', 'no time, RMG', 'no time, IDT', 'range', 'example', 'range of a species with a role'])
def test_an_input_that_the_simulations_can_run_is_accepted(example, change):
    """A limit of one adapter does not stop an input for another one."""
    assert _input(example, change).rmg.reactors


def _only_observable(key, **sensitivity):
    """A change of the sensitivity block, with OH as the only observable species, by the given key, or with none."""
    def change(content):
        content['t3']['sensitivity'].update(sensitivity)
        for spc in content['rmg']['species']:
            spc.pop('SA_observable', None)
            if key is not None and spc['label'] == 'OH':
                spc[key] = True
    return change


@pytest.mark.parametrize('global_observables', [None, ['IDT']], ids=['alone', 'with IDT'])
@pytest.mark.parametrize('key', ['observable', 'SA_observable'])
@pytest.mark.parametrize('adapter', ['CanteraIDT', 'CanteraRCM'])
def test_an_ignition_adapter_with_an_observable_species_is_refused(adapter, key, global_observables):
    """The error names the adapter and the species, and both ways out."""
    with pytest.raises(ValueError, match=rf"{adapter} computes.* species: OH\. .*another adapter.*: \['IDT'\]"):
        _input('minimal', _only_observable(key, adapter=adapter, global_observables=global_observables))


@pytest.mark.parametrize('adapter, global_observables, key, warned', [
    ('CanteraIDT', None, None, True),
    ('CanteraRCM', None, None, True),
    ('CanteraIDT', ['IDT'], None, False),
    ('CanteraRCM', ['idt'], None, False),
    ('CanteraConstantUV', None, 'SA_observable', False),
    ('CanteraConstantUV', None, None, False),
])
def test_an_ignition_adapter_that_nothing_asks_for_is_named(tmp_path, adapter, global_observables, key, warned):
    """One warning says that no sensitivity analysis is made. Every other input stays without it."""
    content = read_yaml_file(os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'input.yml'))
    _only_observable(key, adapter=adapter, global_observables=global_observables)(content)
    with mock.patch('t3.logger.Logger.warning') as warning:
        T3(project='test', project_directory=str(tmp_path), rmg=content['rmg'], t3=content['t3'])
    lines = [call.args[0] for call in warning.call_args_list if 'no sensitivity analysis is made' in call.args[0]]
    assert len(lines) == warned
    assert all(adapter in line for line in lines)


def _amounts(h2, o2, n2, balance=True):
    """A change of the amounts of H2, O2 and N2, and of whether N2 is the balance species."""
    def change(content):
        by_label = {spc['label']: spc for spc in content['rmg']['species']}
        for label, amount in (('H2', h2), ('O2', o2), ('N2', n2)):
            by_label[label]['concentration'] = amount
        by_label['N2']['balance'] = balance
    return change


@pytest.mark.parametrize('h2, o2, n2', [
    ([0.1, 0.67], [0.1, 0.33], 0.57),
    ([0.1, 0.67], 0.33, 0.5),
], ids=['two ranges', 'one range'])
def test_ranges_wider_than_the_balance_species_are_refused(h2, o2, n2):
    """The widths of all ranges count together."""
    with pytest.raises(ValueError, match=r'wide together.*N2 as the balance species'):
        _input('ranged_conditions', _amounts(h2, o2, n2))


@pytest.mark.parametrize('h2, o2, n2, balance', [
    ([0.1, 0.28], [0.05, 0.15], 0.57, True),
    ([1, 1.75], 3.5, 13.16, True),
    ([0.25, 0.75], 0.25, 0.5, True),
    (1, 3.5, 0.1, True),
    ([0.1, 0.67], [0.1, 0.33], 0.57, False),
], ids=['narrow', 'relative amounts', 'just as wide', 'no range', 'no balance species'])
def test_ranges_no_wider_than_the_balance_species_are_accepted(h2, o2, n2, balance):
    """The widths count and not the amounts, and only beside a balance species."""
    assert _input('ranged_conditions', _amounts(h2, o2, n2, balance)).rmg.species
