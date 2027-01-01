#!/usr/bin/env python3

"""
t3 tests test_mixture_amounts module

A mixture may be described by species roles and equivalence ratios. The ratios set the mixtures of
the ignition delay only, RMG reads the amounts. These tests hold the two descriptions together.
"""

import copy
import os

import pytest
import yaml
from pydantic import ValidationError

from t3.common import SIMULATE_TEST_DATA_BASE_PATH, determine_concentrations_by_equivalence_ratios, t3_path
from t3.main import T3
from t3.schema import RMG, InputBase
from t3.simulate.cantera_idt import CanteraIDT

METHANE_MODEL = os.path.join(SIMULATE_TEST_DATA_BASE_PATH, 'cantera_idt_test', 'iteration_4', 'RMG', 'cantera_from_ck',
                             'chem_annotated.yaml')

# Per molecule of n-octane, stoichiometric combustion takes 12.5 O2, and air brings 3.76 N2 per O2.
AMOUNTS_PHI_HALF = {'n_octane': 1, 'O2': 25, 'N2': 94}
AMOUNTS_PHI_ONE = {'n_octane': 1, 'O2': 12.5, 'N2': 47}
LINE_PHI_HALF = 'equivalence ratio 0.5: n_octane: 1, O2: 25, N2: 94'
LINE_PHI_ONE = 'equivalence ratio 1.0: n_octane: 1, O2: 12.5, N2: 47'


def get_species(amounts: dict) -> list[dict]:
    """
    Get an n-octane / O2 / N2 mixture with roles.

    Args:
        amounts (dict): Keys are species labels, values are amounts. A species with no key gets no amount.

    Returns:
        list[dict]: The species entries of an RMG block.
    """
    species = [{'label': 'n_octane', 'smiles': 'CCCCCCCC', 'role': 'fuel', 'equivalence_ratios': [0.5, 1.0]},
               {'label': 'O2', 'smiles': '[O][O]', 'role': 'oxidizer'},
               {'label': 'N2', 'smiles': 'N#N', 'role': 'diluent', 'reactive': False}]
    for spc in species:
        if spc['label'] in amounts:
            spc['concentration'] = amounts[spc['label']]
    return species


def get_rmg(species: list[dict]) -> dict:
    """
    Get a minimal RMG block with the given species.

    Args:
        species (list[dict]): The species entries.

    Returns:
        dict: The RMG block.
    """
    return {'database': {'thermo_libraries': ['primaryThermoLibrary'], 'kinetics_libraries': []},
            'species': copy.deepcopy(species),
            'reactors': [{'type': 'gas batch constant T P', 'T': 1000.0, 'P': 1.0, 'termination_time': [5.0, 's']}],
            'model': {'core_tolerance': [0.01]}}


def run_t3_init(project_directory: str, species: list[dict], global_observables: list[str] | None) -> str:
    """
    Start T3 without executing it.

    Args:
        project_directory (str): The project directory.
        species (list[dict]): The species entries.
        global_observables (list[str], optional): The requested global observables.

    Returns:
        str: The content of the T3 log file.
    """
    T3(project='mixture_amounts',
       project_directory=project_directory,
       t3={'sensitivity': {'global_observables': global_observables}},
       rmg=get_rmg(species))
    with open(os.path.join(project_directory, 't3.log')) as f:
        return f.read()


@pytest.mark.parametrize('missing', ['O2', 'N2', 'n_octane'], ids=['oxidizer', 'diluent', 'fuel'])
def test_a_role_species_without_an_amount_is_refused(missing):
    """Test that the refusal names the species and gives the amounts of each equivalence ratio"""
    amounts = {label: amount for label, amount in AMOUNTS_PHI_ONE.items() if label != missing}
    with pytest.raises(ValidationError) as e:
        InputBase(project='mixture_amounts', rmg=get_rmg(get_species(amounts)))
    lines = [line.strip() for line in e.value.errors()[0]['msg'].splitlines()]
    assert f"without an amount ('concentration' is 0): {missing}." in lines[0]
    assert LINE_PHI_HALF in lines
    assert LINE_PHI_ONE in lines


def test_the_refusal_stays_if_the_amounts_cannot_be_computed():
    """Test that an input is refused also if T3 has no amounts to suggest, and that the reason is given"""
    species = get_species({'n_octane': 1})
    species[0]['smiles'] = 'CCS'  # the stoichiometry covers C/H/N/O only
    with pytest.raises(ValidationError) as e:
        RMG(**get_rmg(species))
    message = e.value.errors()[0]['msg']
    assert "without an amount ('concentration' is 0): O2, N2." in message
    assert 'not C/H/N/O' in message


def test_t3_refuses_before_any_job(tmp_path):
    """Test that T3 raises at its start, before it makes the project folder"""
    project_directory = str(tmp_path / 'project')
    with pytest.raises(ValueError, match='without an amount'):
        T3(project='mixture_amounts',
           project_directory=project_directory,
           rmg=get_rmg(get_species({'n_octane': 1})))
    assert not os.path.exists(project_directory)


@pytest.mark.parametrize('species', [
    get_species(AMOUNTS_PHI_ONE),
    [{'label': 'n_octane', 'smiles': 'CCCCCCCC', 'concentration': 1}, {'label': 'O2', 'smiles': '[O][O]'}],
    get_species({**AMOUNTS_PHI_ONE, 'O2': [12.5, 25]}),
    get_species(AMOUNTS_PHI_ONE) + [{'label': 'OH', 'smiles': '[OH]', 'observable': True}],
], ids=['all_amounts', 'no_roles', 'range', 'observable_without_a_role'])
def test_what_stays_allowed(species):
    """Test inputs which the refusal must not touch"""
    rmg = RMG(**get_rmg(species))
    assert [spc.label for spc in rmg.species] == [spc['label'] for spc in species]


@pytest.mark.parametrize('factor', [1, 2])
def test_amounts_that_fit_a_ratio_are_named(tmp_path, factor):
    """Test that amounts of one ratio, also if scaled, give one info line and no warning"""
    amounts = {label: factor * amount for label, amount in AMOUNTS_PHI_ONE.items()}
    log = run_t3_init(str(tmp_path), get_species(amounts), ['IDT'])
    assert 'WARNING' not in log
    lines = [line for line in log.splitlines() if 'fit the equivalence ratio' in line]
    assert len(lines) == 1
    assert 'fit the equivalence ratio 1.0 ' in lines[0]


def test_amounts_that_fit_no_ratio_give_one_warning(tmp_path):
    """Test that T3 goes on, with one warning that holds the given mixture and those of the ratios"""
    log = run_t3_init(str(tmp_path), get_species({'n_octane': 1, 'O2': 5, 'N2': 18.8}), ['IDT'])
    assert log.count('WARNING') == 1
    warning = [line.strip() for line in log.split('WARNING')[1].splitlines()]
    assert 'given amounts: n_octane: 1, O2: 5, N2: 18.8' in warning
    assert LINE_PHI_HALF in warning
    assert LINE_PHI_ONE in warning


@pytest.mark.parametrize('fuel_smiles, oxygen, reason, warnings', [
    ('CCCCCCCC', [12.5, 25], 'range', 1),
    ('CCS', 12.5, 'not C/H/N/O', 0),
], ids=['range', 'no_stoichiometry'])
def test_amounts_that_cannot_be_compared_are_reported(tmp_path, fuel_smiles, oxygen, reason, warnings):
    """Test that T3 says in one info line that it compared nothing. Of a range it warns too, see the next test"""
    species = get_species({**AMOUNTS_PHI_ONE, 'O2': oxygen})
    species[0]['smiles'] = fuel_smiles
    log = run_t3_init(str(tmp_path), species, ['IDT'])
    assert log.count('WARNING') == warnings
    lines = [line for line in log.splitlines() if 'were not compared' in line]
    assert len(lines) == 1
    assert reason in lines[0]


MEAN = 'For n_octane the mean of its range is taken, 1.5.'
NOT_USED = ('is not used: the amount follows from the fuel, the equivalence ratio and, for a diluent, its '
            'diluent_to_oxidizer_ratio.')


@pytest.mark.parametrize('ranges, sensitivity, words', [
    ({'n_octane': [1, 2]}, {'global_observables': ['IDT']}, [MEAN]),
    ({'O2': [12.5, 25], 'N2': [47, 94]}, {'global_observables': ['IDT']}, [f'The range of O2, N2 {NOT_USED}']),
    ({'n_octane': [1, 2], 'O2': [12.5, 25]}, {'global_observables': ['IDT']}, [MEAN, f'The range of O2 {NOT_USED}']),
    ({'n_octane': [1, 2]}, {'adapter': 'CanteraIDT'}, [MEAN]),
    ({'n_octane': [1, 2]}, {'adapter': 'CanteraRCM'}, [MEAN]),
    ({'n_octane': [1, 2]}, {'adapter': 'CanteraConstantTP'}, []),
    ({'n_octane': [1, 2]}, {'global_observables': None}, []),
], ids=['fuel', 'oxidizer_and_diluent', 'fuel_and_oxidizer', 'by_idt', 'by_rcm', 'by_constant_tp', 'no_ignition'])
def test_a_range_that_the_ignition_times_do_not_use_is_named(tmp_path, ranges, sensitivity, words):
    """Test that one warning says what the ignition delay times take in the place of each range, if they are computed"""
    species = get_species({**AMOUNTS_PHI_ONE, **ranges}) + [{'label': 'OH', 'smiles': '[OH]', 'observable': True}]
    rmg = get_rmg(species)
    T3(project='mixture_amounts', project_directory=str(tmp_path), t3={'sensitivity': sensitivity}, rmg=rmg)
    with open(os.path.join(str(tmp_path), 't3.log')) as f:
        warnings = f.read().split('WARNING')[1:]
    assert len(warnings) == bool(words)
    if words:
        line = warnings[0].splitlines()[0]
        assert all(word in line for word in words)
        assert ('mean' in line, 'not used' in line) == (MEAN in words, words[-1] != MEAN)


def test_the_ignition_times_take_what_the_warning_says(tmp_path):
    """Test that CanteraIDT takes the mean that the warning names for the fuel, and nothing of the other two ranges"""
    species = [{'label': 'methane', 'smiles': 'C', 'role': 'fuel', 'equivalence_ratios': [0.5, 1.0],
                'concentration': [1, 2]},
               {'label': 'O2', 'smiles': '[O][O]', 'role': 'oxidizer', 'concentration': [3, 9]},
               {'label': 'N2', 'smiles': 'N#N', 'role': 'diluent', 'concentration': [7, 30], 'reactive': False,
                'diluent_to_oxidizer_ratio': 2}]
    t3 = T3(project='mixture_amounts', project_directory=str(tmp_path),
            t3={'sensitivity': {'global_observables': ['IDT']}}, rmg=get_rmg(species))
    with open(os.path.join(str(tmp_path), 't3.log')) as f:
        log = f.read()
    assert 'For methane the mean of its range is taken, 1.5. The range of O2, N2 is not used' in log
    adapter = CanteraIDT(t3=t3.t3, rmg=t3.rmg, logger=t3.logger, atol=1e-16, rtol=1e-8,
                         paths={'cantera annotated': METHANE_MODEL, 'figs': str(tmp_path)})
    assert adapter.get_concentration_combinations() == ([0.5, 1.0], [
        {'methane(1)': 1.5, 'O2(2)': 6.0, 'N2': 12.0}, {'methane(1)': 1.5, 'O2(2)': 3.0, 'N2': 6.0}])


def test_nothing_is_compared_without_an_ignition_delay(tmp_path):
    """Test that the amounts are not compared if no ignition delay is asked for"""
    log = run_t3_init(str(tmp_path), get_species({'n_octane': 1, 'O2': 5, 'N2': 18.8}), None)
    assert 'WARNING' not in log
    assert 'equivalence ratio ' not in log


def test_the_documentation_example_has_amounts():
    """Test that the example of species roles in the input reference is a mixture that RMG can use"""
    with open(os.path.join(t3_path, 'docs', 'input_reference.md')) as f:
        lines = f.read().splitlines()
    assert lines.count('  # species:') == 1
    example = list()
    for line in lines[lines.index('  # species:'):]:
        if not line.startswith('  # '):
            break
        example.append(line[len('  # '):])
    species = yaml.safe_load('\n'.join(example))['species']
    assert {'fuel', 'oxidizer', 'diluent'} == {spc['role'] for spc in species}

    rmg = RMG(**get_rmg(species)).model_dump()
    amounts = {spc['label']: spc['concentration'] for spc in rmg['species'] if spc['role'] is not None}
    assert all(amount > 0 for amount in amounts.values()), amounts
    mixtures = determine_concentrations_by_equivalence_ratios(rmg['species'])
    index = mixtures['equivalence_ratios'].index(1.0)
    assert amounts == pytest.approx({label: column[index] for label, column in mixtures['concentrations'].items()})
