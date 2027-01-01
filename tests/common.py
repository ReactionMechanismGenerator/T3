"""
t3 tests common module
"""

import copy
import os
import shutil

from arc.common import read_yaml_file
from arc.molecule.molecule import Molecule

from t3.common import EXAMPLES_BASE_PATH
from t3.main import T3


def run_minimal(project_directory: str,
                project: str | None = None,
                iteration: int | None = None,
                set_paths: bool = False,
                ) -> T3:
    """
    A helper function for running the minimal example.

    Args:
        project_directory (str): The per-test project directory.
        project (str, optional): The project name.
        iteration (int, optional): The iteration number.
        set_paths (bool, optional): Whether to set the paths.

    Returns:
        T3: The T3 object.
    """
    minimal_input = os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'input.yml')
    input_dict = read_yaml_file(path=minimal_input)
    input_dict['verbose'] = 10
    input_dict['project_directory'] = project_directory
    if project is not None:
        input_dict['project'] = project
    if 't3' in input_dict and 'sensitivity' in input_dict['t3']:
        input_dict['t3']['sensitivity']['adapter'] = 'CanteraConstantTP'
    t3 = T3(**input_dict)
    t3.iteration = iteration or 0
    if set_paths:
        t3.set_paths()
    return t3


def pass_as_arcs_scheduler(species: list, reactions: list) -> list[tuple[list[str], list[str]]]:
    """
    Do with the species and reactions that T3 gives to ARC what ARC does first: the loop over ``self.rxn_list`` in
    ``Scheduler.__init__()`` of ``arc/scheduler.py``, from "1. Update the ARCReaction object" to
    ``rxn.check_charge_balance()``. ARC's check says nothing of a side that has no species at all, so this function
    checks by itself that no species of either side is missing, and that no two species have one label.

    Args:
        species (list): The species for ARC.
        reactions (list): The reactions for ARC. They are not changed.

    Returns:
        list[tuple[list[str], list[str]]]: The labels of the reactants and of the products that ARC finds, per reaction.
    """
    labels = [spc.label for spc in species]
    assert len(labels) == len(set(labels)), f'ARC wants one species per label, got {labels}'
    sides = list()
    for reaction in reactions:
        rxn = copy.copy(reaction)
        rxn.r_species = [spc for spc in species if spc.label in rxn.reactants]
        rxn.p_species = [spc for spc in species if spc.label in rxn.products]
        rxn.check_attributes()
        rxn.check_charge_balance()
        found = [spc.label for spc in rxn.r_species], [spc.label for spc in rxn.p_species]
        assert (set(found[0]), set(found[1])) == (set(rxn.reactants), set(rxn.products)), \
            f'ARC does not get all species of {rxn.label}'
        sides.append(found)
    return sides


def isomorphic_smiles(smiles_1: str,
                      smiles_2: str,
                      ) -> bool:
    """
    Check whether two SMILES strings represent isomorphic molecules.

    Args:
        smiles_1: A SMILES string.
        smiles_2: A SMILES string.

    Returns:
        bool: Whether the two SMILES strings represent isomorphic molecules.
    """
    mol_1 = Molecule(smiles=smiles_1)
    mol_2 = Molecule(smiles=smiles_2)
    return mol_1.is_isomorphic(mol_2)


def check_expected_generated_radicals(radicals: list, expected_radicals: list):
    """
    A helper function for testing the generator.
    
    Checks that:
    1. The number of expected radicals matches the number of unique SMILES generated
    2. All generated radicals have SMILES that match at least one expected SMILES
    """
    # Check unique SMILES count matches expected count
    unique_smiles = set([rad[1] for rad in radicals])
    assert len(expected_radicals) == len(unique_smiles), \
        f"Expected {len(expected_radicals)} unique SMILES, got {len(unique_smiles)}"

    # Check all generated radicals have matching SMILES in expected
    for rad_tuple in radicals:
        assert any(isomorphic_smiles(rad_tuple[1], expected_rad_tuple[1]) for expected_rad_tuple in expected_radicals), \
            f"Generated SMILES {rad_tuple[1]} not found in expected radicals"


def almost_equal(a: float,
                 b: float,
                 places: int = 4,
                 ratio: float | None = None,
                 ) -> bool:
    """
    A helper function for testing almost equal assertions.

    Args:
        a (float): The first number.
        b (float): The second number.
        places (int, optional): The number of decimal places to round to. Default is 4.
        ratio (float, optional): The ratio between the two numbers. Default is None.
    """
    if ratio is not None:
        return abs(a - b) / abs(a) < ratio
    return round(abs(a - b), places) == 0


def copy_model(model_path: str, name: str = '') -> str:
    """
    Copy a model to a temporary location.

    Args:
        model_path (str): The path to the model to copy.
        name (str, optional): A unique name for the copied model in addition to "temp_".

    Returns:
        str: The path to the copied model.
    """
    model_path = os.path.abspath(model_path)
    model_name = os.path.basename(model_path)
    model_dir = os.path.dirname(model_path)
    name = f'{name}_' if name else ''
    new_model_path = os.path.join(model_dir, f'temp_{name}' + model_name)
    shutil.copyfile(model_path, new_model_path)
    return new_model_path
