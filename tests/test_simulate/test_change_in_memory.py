#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_change_in_memory module

A task of the brute-force SA changes one parameter in memory, in each model that it loads, and writes no model file. The
reference is a changed model file, which this module makes by itself.
"""

import math
import os
from contextlib import contextmanager
from unittest import mock

import cantera as ct
import numpy as np
import pytest
import yaml
from arc.common import read_yaml_file

from t3.simulate import cantera_idt
from t3.simulate.cantera_idt import CanteraIDT, perturb_enthalpy, perturb_reaction_rate_coefficient, worker
from t3.utils.cantera_network import load_model, no_thermo_report
from tests.test_simulate.test_held_radical import NH3_IDT_MODEL, _nh3_in_air
from tests.test_simulate.test_model_memory import _resident_memory
from tests.test_simulate.test_sensitivity_accuracy import CH4_MIX, CH4_MODEL, _make_adapter, _make_t3

DELTA_H, DELTA_K = 0.1, 0.05
# The mixture, T [K], P [bar] and the end of the run [s] of the one point of each model.
POINTS = {CH4_MODEL: (CH4_MIX, 1300, 10, 1e-2), NH3_IDT_MODEL: (_nh3_in_air(1.0), 1800, 10, 1e-3)}
BOTH_MODELS = pytest.mark.parametrize('model', [CH4_MODEL, NH3_IDT_MODEL], ids=['methane', 'ammonia'])
# The forms of a rate that both models have.
FORMS = {'ArrheniusRate', 'ArrheniusRate three-body', 'ArrheniusRate duplicate', 'TroeRate', 'LindemannRate',
         'PlogRate', 'ChebyshevRate'}
# Forms that neither model has.
RARE_FORMS = """
- {equation: A (+M) <=> B (+M), type: falloff, low-P-rate-constant: {A: 1.0e+15, b: 0.0, Ea: 1000.0},
   high-P-rate-constant: {A: 1.0e+10, b: 0.5, Ea: 2000.0}, SRI: {A: 0.54, B: 201.0, C: 1024.0}}
- {equation: B (+M) <=> C (+M), type: falloff, low-P-rate-constant: {A: 1.0e+15, b: 0.0, Ea: 1000.0},
   high-P-rate-constant: {A: 1.0e+10, b: 0.5, Ea: 2000.0}, Tsang: {A: 0.95, B: -1.0e-04}}
- {equation: A <=> C, type: Blowers-Masel, rate-constant: {A: 1.0e+10, b: 0.5, Ea0: 20000.0, w: 400000.0}}
"""
REFUSED_FORM = """
- {equation: N2 (+M) <=> steady (+M), type: chemically-activated, low-P-rate-constant: {A: 1.0e+10, b: 0.0, Ea: 1000.0},
   high-P-rate-constant: {A: 1.0e+05, b: 0.5, Ea: 2000.0}}
"""


def _change_rate(content, index, delta=DELTA_K):
    """Multiply the rate of one reaction by ``1 + delta`` in the numbers of a model file."""
    reaction = content['reactions'][index]
    if 'A' in reaction.get('rate-constant', dict()):
        rates = [reaction['rate-constant']]
    elif reaction['type'] == 'falloff':
        rates = [reaction['low-P-rate-constant'], reaction['high-P-rate-constant']]
    elif reaction['type'] == 'pressure-dependent-Arrhenius':
        rates = reaction['rate-constants']
    else:
        assert reaction['type'] == 'Chebyshev'
        reaction['data'][0][0] += math.log10(1 + delta)
        return
    for rate in rates:
        rate['A'] *= 1 + delta


def _change_enthalpy(content, index):
    """Add 0.1 kJ/mol to the enthalpy of one species in the numbers of a model file."""
    for coefficients in content['species'][index]['thermo']['data']:
        coefficients[5] += DELTA_H * 1e6 / ct.gas_constant


def _write(content, path):
    """Write a model file. Returns its path."""
    path.write_text(yaml.dump(content, sort_keys=False, Dumper=getattr(yaml, 'CSafeDumper', yaml.SafeDumper)))
    return str(path)


def _forms(gas):
    """The form of each reaction by a name, with a mark for a third body and for a duplicate."""
    names = list()
    for reaction in gas.reactions():
        name = type(reaction.rate).__name__
        if name == 'ArrheniusRate' and reaction.third_body is not None:
            name += ' three-body'
        names.append(f'{name} duplicate' if reaction.duplicate else name)
    return names


def _simulated_adapter(tmp_path, model, method='CanteraIDT', **sensitivity):
    """An IDT adapter after its unperturbed run of the one point of the model."""
    mix, T, P, end = POINTS[model]
    sensitivity = {'idt_sa_method': 'brute_force', 'max_sa_workers': 1, 'max_idt': end, **sensitivity}
    adapter = _make_adapter(_make_t3(tmp_path, model, mix, T=T, P=P, **sensitivity), method=method)
    adapter.simulate()
    os.makedirs(adapter.paths['SA'], exist_ok=True)
    return adapter


def _rerun(adapter, task):
    """The result of T3's worker for one task."""
    return worker(task, adapter.paths['cantera annotated'], adapter.t3, adapter.paths, adapter.rmg, adapter.logger,
                  max_idt=adapter.max_idt, atol=adapter.atol, rtol=adapter.rtol, adapter_class=type(adapter))


def _only_time(idt):
    """The one ignition delay of a nested IDT dictionary."""
    while isinstance(idt, dict):
        (idt,) = idt.values()
    return idt


@contextmanager
def _integrated_models(**reactor_arguments):
    """
    Yields a list that gets one entry for each solver that is made in this context: the type of its reactor, and the
    multipliers and the thermo coefficients of the model that the reactor holds. Each reactor is made with
    ``reactor_arguments``, whatever T3 asks for.
    """
    found, make_network = list(), ct.ReactorNet

    def network(reactors):
        (reactor,) = reactors
        phase = reactor.phase
        found.append((type(reactor).__name__, [phase.multiplier(i) for i in range(phase.n_reactions)],
                      np.array([species.thermo.coeffs for species in phase.species()])))
        return make_network(reactors)

    def maker(cls):
        return lambda *args, **kwargs: cls(*args, **{**kwargs, **reactor_arguments})

    with mock.patch.object(ct, 'ReactorNet', network), \
            mock.patch.object(ct, 'IdealGasReactor', maker(ct.IdealGasReactor)), \
            mock.patch.object(ct, 'IdealGasConstPressureReactor', maker(ct.IdealGasConstPressureReactor)):
        yield found


def _assert_one_change(model, task, multipliers, coefficients):
    """The one parameter of the task is changed, and every other one is that of the unchanged model."""
    kind, index = task
    unchanged = load_model(model)
    expected_multipliers = np.ones(unchanged.n_reactions)
    expected_coefficients = np.array([species.thermo.coeffs for species in unchanged.species()])
    if kind == 'kinetics':
        expected_multipliers[index] = 1 + DELTA_K
    else:
        expected_coefficients[index, [6, 13]] += DELTA_H * 1e6 / ct.gas_constant
    np.testing.assert_allclose(multipliers, expected_multipliers, rtol=1e-12)
    np.testing.assert_allclose(coefficients, expected_coefficients, rtol=1e-12)


@BOTH_MODELS
def test_change_in_memory_is_that_of_a_changed_file_for_each_rate(tmp_path, model):
    """
    Every reaction, forward and reverse, for each form that the model has. Each reaction has a change of another size,
    so the one of a duplicate cannot pass for that of the other one of its pair.
    """
    content, in_memory = read_yaml_file(model), ct.Solution(model)
    deltas = DELTA_K * (1 + np.arange(in_memory.n_reactions) / in_memory.n_reactions)
    for i, delta in enumerate(deltas.tolist()):
        _change_rate(content, i, delta)
        changed = perturb_reaction_rate_coefficient(in_memory, i, delta_k=delta)
        assert changed is True
    from_file, unchanged = ct.Solution(_write(content, tmp_path / 'changed.yaml')), ct.Solution(model)
    assert FORMS <= set(_forms(unchanged))
    for T, P in ((700, 1), (1200, 10), (2200, 40)):
        for gas in (in_memory, from_file, unchanged):
            gas.TPX = T, P * 1e5, np.ones(gas.n_species)
        for name in ('forward_rate_constants', 'reverse_rate_constants'):
            np.testing.assert_allclose(getattr(in_memory, name), getattr(from_file, name), rtol=1e-12)
            np.testing.assert_allclose(getattr(in_memory, name), (1 + deltas) * getattr(unchanged, name), rtol=1e-12)


@BOTH_MODELS
def test_change_in_memory_is_that_of_a_changed_file_for_each_enthalpy(tmp_path, model):
    """Every species, under and above its switch temperature: h moves by 0.1 kJ/mol, and cp and s stay."""
    content, in_memory = read_yaml_file(model), ct.Solution(model)
    for i in range(in_memory.n_species):
        _change_enthalpy(content, i)
        changed = perturb_enthalpy(in_memory, i)
        assert changed is True
    from_file, unchanged = ct.Solution(_write(content, tmp_path / 'changed.yaml')), ct.Solution(model)
    for new, reference, old in zip(in_memory.species(), from_file.species(), unchanged.species()):
        switch = old.thermo.coeffs[0]
        for T in (400, switch - 50, switch + 50, 2500):
            assert new.thermo.h(T) == pytest.approx(reference.thermo.h(T), abs=1)  # J/kmol
            assert new.thermo.h(T) - old.thermo.h(T) == pytest.approx(1e5, rel=1e-4)
            assert (new.thermo.cp(T), new.thermo.s(T)) == (old.thermo.cp(T), old.thermo.s(T))


def test_change_in_memory_for_rate_forms_of_no_test_model(tmp_path):
    """Falloff by SRI and by Tsang, and a Blowers-Masel rate: as in a changed file, forward and reverse."""
    species = [{'name': name, 'composition': {'H': 2},
                'thermo': {'model': 'NASA7', 'temperature-ranges': [200.0, 1000.0, 3000.0],
                           'data': [[3.5, 0, 0, 0, 0, h, 1.0], [3.5, 0, 0, 0, 0, h, 1.0]]}}
               for name, h in (('A', 0.0), ('B', -500.0), ('C', -900.0))]
    path = _write({'units': {'length': 'cm', 'quantity': 'mol', 'activation-energy': 'J/mol'},
                   'phases': [{'name': 'gas', 'thermo': 'ideal-gas', 'elements': ['H'], 'species': ['A', 'B', 'C'],
                               'kinetics': 'gas'}],
                   'species': species, 'reactions': yaml.safe_load(RARE_FORMS)}, tmp_path / 'unchanged.yaml')
    content, in_memory = read_yaml_file(path), ct.Solution(path)
    for i in range(3):
        _change_rate(content, i)
        changed = perturb_reaction_rate_coefficient(in_memory, i)
        assert changed is True
    from_file, unchanged = ct.Solution(_write(content, tmp_path / 'changed.yaml')), ct.Solution(path)
    assert _forms(from_file) == ['SriRate', 'TsangRate', 'BlowersMaselRate']
    for T, P in ((700, 1), (1200, 10), (2200, 40)):
        for gas in (in_memory, from_file, unchanged):
            gas.TPX = T, P * 1e5, 'A:1, B:1, C:1'
        for name in ('forward_rate_constants', 'reverse_rate_constants'):
            np.testing.assert_allclose(getattr(in_memory, name), getattr(from_file, name), rtol=1e-12)
            np.testing.assert_allclose(getattr(in_memory, name), 1.05 * getattr(unchanged, name), rtol=1e-12)


@BOTH_MODELS
def test_change_in_memory_gives_the_coefficients_of_a_changed_file(tmp_path, model, capsys):
    """
    The two reactions of each form with the most flux at the ignition, and five species: the coefficients of the
    ignition delay are within 0.0001 of those from a changed file. The largest difference of each form is printed.
    """
    adapter = _simulated_adapter(tmp_path / 'memory', model, idt_sa_top_rop_reactions=2000, idt_sa_top_rop_species=5)
    unchanged = _only_time(adapter.reactor_idt_dict)
    (ranked,) = adapter.sa_selection.values()
    forms = _forms(adapter.model)
    by_form = {form: [i for i in ranked['kinetics'] if forms[i] == form][:2] for form in sorted(set(forms))}
    tasks = [(form, ('kinetics', i)) for form, indices in by_form.items() for i in indices]
    tasks += [('enthalpy', ('thermo', i)) for i in ranked['thermo']]
    differences = {form: 0.0 for form, _ in tasks}
    for form, (kind, index) in tasks:
        change, delta = (_change_rate, DELTA_K) if kind == 'kinetics' else (_change_enthalpy, DELTA_H)
        coefficient = (_only_time(_rerun(adapter, (kind, index)).idt) / unchanged - 1) / delta
        content = read_yaml_file(model)
        change(content, index)
        path = _write(content, tmp_path / f'{kind}_{index}.yaml')
        with no_thermo_report():
            from_file = CanteraIDT(t3=adapter.t3, rmg=adapter.rmg, paths={**adapter.paths, 'cantera annotated': path},
                                   logger=adapter.logger, atol=adapter.atol, rtol=adapter.rtol)
        from_file.is_sa_worker = True
        idt, _ = from_file.detect_idt_for_all_reactors(save_fig=False, max_idt=adapter.max_idt)
        reference = (_only_time(idt) / unchanged - 1) / delta
        differences[form] = max(differences[form], abs(coefficient - reference))
    with capsys.disabled():
        print()
        for form, difference in differences.items():
            print(f'{len(forms)} reactions, {form}: largest difference of a coefficient {difference:.1e}')
    assert FORMS | {'enthalpy'} <= set(differences)
    assert max(differences.values()) < 1e-4, differences


@pytest.mark.parametrize('clone', [False, True])
@pytest.mark.parametrize('method, reactor', [('CanteraIDT', 'IdealGasReactor'),
                                             ('CanteraRCM', 'IdealGasConstPressureReactor')])
def test_change_in_memory_is_in_the_model_that_the_reactor_integrates(tmp_path, method, reactor, clone):
    """
    A rate and an enthalpy, read from the reactor of the solver, also if Cantera gives the reactor a copy of the model,
    as it does by itself after version 3.2. That copy fails for the isotope elements that RMG writes, so the model is
    without them here.
    """
    content = read_yaml_file(CH4_MODEL)
    del content['elements']
    content['phases'][0]['elements'] = ['H', 'C', 'O', 'N', 'Ne', 'Ar', 'He']
    path = _write(content, tmp_path / 'model.yaml')
    with mock.patch.dict(POINTS, {path: POINTS[CH4_MODEL]}):
        adapter = _simulated_adapter(tmp_path / 'run', path, method=method)
    for task in (('kinetics', 1), ('thermo', 6)):
        with _integrated_models(clone=clone) as found:
            result = _rerun(adapter, task)
        assert result.perturbed is True
        assert _only_time(result.idt) != _only_time(adapter.reactor_idt_dict)
        ((name, multipliers, coefficients),) = found
        assert name == reactor
        _assert_one_change(path, task, multipliers, coefficients)


def test_change_in_memory_is_in_the_second_try_of_a_run(tmp_path):
    """The solver stops once, so the run is made twice: both models have the change."""
    adapter = _simulated_adapter(tmp_path, CH4_MODEL)
    step, stopped = cantera_idt.solver_step, list()

    def stopping_once():
        if not stopped:
            stopped.append(True)
            error = ct.CanteraError('stopped by the test')
            error.from_solver_step = True
            raise error
        return step()

    task = ('kinetics', 1)
    with _integrated_models() as found, mock.patch.object(cantera_idt, 'solver_step', stopping_once):
        result = _rerun(adapter, task)
    assert len(result.second_tries) == 1
    assert len(found) == 2
    for _, multipliers, coefficients in found:
        _assert_one_change(CH4_MODEL, task, multipliers, coefficients)


def test_change_in_memory_is_not_left_behind(tmp_path):
    """
    A rate, another rate, an enthalpy and a rate again, in one process: each rerun has its own change alone, and leaves
    no file in the folder of the SA. The model that is loaded after them has no change.
    """
    adapter = _simulated_adapter(tmp_path, CH4_MODEL)
    tasks = [('kinetics', 1), ('kinetics', 2), ('thermo', 6), ('kinetics', 3)]
    before = load_model(CH4_MODEL)
    with _integrated_models() as found:
        for task in tasks:
            _rerun(adapter, task)
            assert os.listdir(adapter.paths['SA']) == list()
    assert len(found) == len(tasks)
    for task, (_, multipliers, coefficients) in zip(tasks, found):
        _assert_one_change(CH4_MODEL, task, multipliers, coefficients)
    after = load_model(CH4_MODEL)
    assert {after.multiplier(i) for i in range(after.n_reactions)} == {1.0}
    for old, new in zip(before.species(), after.species()):
        np.testing.assert_array_equal(new.thermo.coeffs, old.thermo.coeffs)


def test_change_in_memory_is_not_left_behind_by_a_rerun_that_fails(tmp_path):
    """The model that is loaded after a rerun that ended with an error has no change."""
    adapter = _simulated_adapter(tmp_path, CH4_MODEL)
    with mock.patch.object(CanteraIDT, 'detect_idt_for_all_reactors', side_effect=RuntimeError('by the test')), \
            pytest.raises(RuntimeError, match='by the test'):
        _rerun(adapter, ('kinetics', 1))
    after = load_model(CH4_MODEL)
    assert {after.multiplier(i) for i in range(after.n_reactions)} == {1.0}


def test_change_in_memory_refuses_the_forms_that_it_does_not_know(tmp_path):
    """A chemically activated reaction and a constant heat capacity: no rerun, and one warning each."""
    content = read_yaml_file(CH4_MODEL)
    n_reactions, n_species = len(content['reactions']), len(content['species'])
    content['reactions'] += yaml.safe_load(REFUSED_FORM)
    content['species'].append({'name': 'steady', 'composition': {'N': 2},
                               'thermo': {'model': 'constant-cp', 'h0': 0.0, 's0': 2e5, 'cp0': 3e4}})
    content['phases'][0]['species'].append('steady')
    del content['phases'][0]['transport']  # The new species has no data for it.
    path = _write(content, tmp_path / 'model.yaml')
    with mock.patch.dict(POINTS, {path: POINTS[CH4_MODEL]}):
        adapter = _simulated_adapter(tmp_path / 'run', path)
    refused = {('kinetics', n_reactions): "Reaction 'N2 (+M) <=> steady (+M)' does not use a recognized rate "
                                          "expression, not perturbing it.",
               ('thermo', n_species): "Species 'steady' does not use the expected NASA polynomials format for thermo, "
                                      "not perturbing it."}
    for task, warning in refused.items():
        adapter.logger = mock.MagicMock()
        with mock.patch.object(CanteraIDT, 'detect_idt_for_all_reactors', return_value=(dict(), dict())) as rerun:
            result = _rerun(adapter, task)
        assert rerun.call_count == 0
        assert (result.perturbed, result.idt, result.refusals) == (False, dict(), dict())
        assert [call.args for call in adapter.logger.warning.call_args_list] == [(warning,)]


@pytest.mark.skipif(not os.path.isfile('/proc/self/status'), reason='no /proc/self/status to read the memory from')
def test_change_in_memory_leaves_no_model_in_the_memory(tmp_path):
    """30 more reruns of the ammonia model. With a changed file for each one, about 65 MiB would stay in the process."""
    adapter = _simulated_adapter(tmp_path, NH3_IDT_MODEL)
    for i in range(5):
        _rerun(adapter, ('kinetics', i))
    after_five = _resident_memory()
    for i in range(5, 35):
        _rerun(adapter, ('kinetics', i))
    growth = _resident_memory() - after_five
    assert growth < 20, f'{growth:.1f} MiB more after 30 more reruns'
