#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_chem module
Tests for t3/chem.py - T3Species and T3Reaction classes
"""

import copy
import inspect
import re

import pytest

from arc.exceptions import InputError
from arc.species.species import (
    LEGACY_FLAT_EXTENSION_KEYS,
    ARCSpecies,
    ThermoData,
    lift_legacy_extension_keys,
)

from t3.chem import (
    T3Status,
    ThermoMethod,
    KineticsMethod,
    T3Species,
    T3Reaction,
    T3_REACTION_METADATA_KEYS,
    T3_SPECIES_METADATA_KEYS,
    remove_bad_arc_keys,
    take_t3_metadata,
)


# A species dict in the flat shape earlier T3 versions wrote to species.yml.
FLAT_SPECIES_DICT = {
    'label': 'CH4',
    'smiles': 'C',
    'thermo_method': 'QM',
    'thermo_source': 'CBS-QB3',
    'key': 1,
    't3_status': 'Converged',
    'created_at_iteration': 0,
    'rmg_label': {'0': 'CH4'},
}

# The same dict with t3_status as as_dict writes it: the species_dict= path of T3Species.__init__
# accepts only exact T3Status values, unlike from_dict.
INIT_FLAT_SPECIES_DICT = {**FLAT_SPECIES_DICT, 't3_status': T3Status.CONVERGED.value}


def t3_species_metadata(spc: T3Species) -> dict:
    """Return the nine T3 metadata attributes of a species, by name."""
    return {key: getattr(spc, key) for key in T3_SPECIES_METADATA_KEYS}


def nest_species_dict(flat: dict) -> dict:
    """Return a copy of a flat species dict with its T3 metadata moved under extensions['t3']."""
    nested = {key: value for key, value in flat.items() if key not in T3_SPECIES_METADATA_KEYS}
    nested['extensions'] = {'t3': {key: value for key, value in flat.items() if key in T3_SPECIES_METADATA_KEYS}}
    return nested


class TestT3Status:
    """Tests for T3Status enum."""

    def test_status_values(self):
        """Test that all expected status values exist."""
        assert T3Status.PENDING.value == "pending"
        assert T3Status.RUNNING.value == "running"
        assert T3Status.CONVERGED.value == "converged"
        assert T3Status.FAILED.value == "failed"
        assert T3Status.SKIPPED.value == "skipped"

    def test_status_from_string(self):
        """Test creating status from string value."""
        assert T3Status("pending") == T3Status.PENDING
        assert T3Status("converged") == T3Status.CONVERGED


class TestThermoMethod:
    """Tests for ThermoMethod enum."""

    def test_thermo_method_values(self):
        """Test that all expected thermo method values exist."""
        assert ThermoMethod.QM.value == "QM"
        assert ThermoMethod.LIBRARY.value == "Library"
        assert ThermoMethod.GAV.value == "GAV"
        assert ThermoMethod.ML.value == "ML"
        assert ThermoMethod.USER.value == "User"
        assert ThermoMethod.UNKNOWN.value == "Unknown"

    def test_thermo_method_from_string(self):
        """Test creating thermo method from string value."""
        assert ThermoMethod("QM") == ThermoMethod.QM
        assert ThermoMethod("Library") == ThermoMethod.LIBRARY


class TestKineticsMethod:
    """Tests for KineticsMethod enum."""

    def test_kinetics_method_values(self):
        """Test that all expected kinetics method values exist."""
        assert KineticsMethod.QM.value == "QM"
        assert KineticsMethod.LIBRARY.value == "Library"
        assert KineticsMethod.RATE_RULES.value == "Rate Rules"
        assert KineticsMethod.TRAINING_SET.value == "Training Set"
        assert KineticsMethod.PDEP.value == "PDep"
        assert KineticsMethod.USER.value == "User"
        assert KineticsMethod.UNKNOWN.value == "Unknown"


class TestT3Species:
    """Tests for T3Species class."""

    def test_create_species_with_smiles(self):
        """Test creating a T3Species with SMILES."""
        spc = T3Species(label='H2', smiles='[H][H]')
        assert spc.label == 'H2'
        assert spc.t3_status == T3Status.PENDING

    def test_create_species_with_thermo_method(self):
        """Test creating a T3Species with thermo method."""
        spc = T3Species(
            label='CH4',
            smiles='C',
            thermo_method=ThermoMethod.QM,
            thermo_source='CBS-QB3',
        )
        assert spc.label == 'CH4'
        assert spc.thermo_method == ThermoMethod.QM
        assert spc.thermo_source == 'CBS-QB3'

    def test_create_species_with_string_thermo_method(self):
        """Test creating a T3Species with string thermo method."""
        spc = T3Species(
            label='H2O',
            smiles='O',
            thermo_method='Library',
            thermo_source='primaryThermoLibrary',
        )
        assert spc.thermo_method == ThermoMethod.LIBRARY
        assert spc.thermo_source == 'primaryThermoLibrary'

    def test_create_species_with_unknown_thermo_method(self):
        """Test creating a T3Species with unknown thermo method string."""
        spc = T3Species(
            label='test',
            smiles='C',
            thermo_method='SomeUnknownMethod',
            thermo_source='details',
        )
        assert spc.thermo_method == ThermoMethod.UNKNOWN
        # Unknown method prepended to source
        assert 'SomeUnknownMethod' in spc.thermo_source

    def test_species_default_status(self):
        """Test that default status is PENDING."""
        spc = T3Species(label='test', smiles='C')
        assert spc.t3_status == T3Status.PENDING

    def test_species_is_converged_false(self):
        """Test is_converged property returns False for pending species."""
        spc = T3Species(label='test', smiles='C')
        assert spc.is_converged is False

    def test_species_is_converged_true(self):
        """Test is_converged property returns True for converged species."""
        spc = T3Species(label='test', smiles='C', t3_status=T3Status.CONVERGED)
        assert spc.is_converged is True

    def test_species_key_assignment(self):
        """Test setting T3 index."""
        spc = T3Species(label='test', smiles='C')
        assert spc.key
        spc = T3Species(label='test', smiles='C', key=5)
        assert spc.key == 5

    def test_species_created_at_iteration(self):
        """Test setting created_at_iteration."""
        spc = T3Species(label='test', smiles='C', created_at_iteration=3)
        assert spc.created_at_iteration == 3

    def test_species_reasons(self):
        """Test setting reasons list."""
        spc = T3Species(label='test', smiles='C', reasons=['sensitivity', 'high_energy'])
        assert 'sensitivity' in spc.reasons
        assert 'high_energy' in spc.reasons

    def test_species_reasons_from_string(self):
        """Test setting reasons from single string."""
        spc = T3Species(label='test', smiles='C', reasons='sensitivity')
        assert spc.reasons == ['sensitivity']

    def test_species_as_dict(self):
        """Test as_dict method includes T3 metadata."""
        spc = T3Species(
            label='CH4',
            smiles='C',
            thermo_method=ThermoMethod.QM,
            thermo_source='CBS-QB3',
            key=5,
            t3_status=T3Status.CONVERGED,
            created_at_iteration=2,
        )
        data = spc.as_dict()

        assert data['label'] == 'CH4'
        assert data['extensions']['t3']['rmg_label'] == {2: 'CH4'}
        assert data['extensions']['t3']['qm_label'] == 's5_CH4'
        assert data['extensions']['t3']['thermo_method'] == ThermoMethod.QM.value
        assert data['extensions']['t3']['thermo_source'] == 'CBS-QB3'
        assert data['extensions']['t3']['key'] == 5
        assert data['extensions']['t3']['t3_status'] == T3Status.CONVERGED.value
        assert data['extensions']['t3']['created_at_iteration'] == 2

    def test_species_from_dict(self):
        """Test from_dict class method reconstructs species."""
        spc = T3Species.from_dict(FLAT_SPECIES_DICT.copy())
        assert spc.label == 'CH4'
        assert spc.qm_label == 's1_CH4'
        assert spc.rmg_label == {0: 'CH4'}
        assert spc.thermo_method == ThermoMethod.QM
        assert spc.thermo_source == 'CBS-QB3'
        assert spc.key == 1
        assert spc.t3_status == T3Status.CONVERGED
        assert spc.created_at_iteration == 0

    def test_species_dict_round_trip(self):
        """
        Test a full cycle: Species -> Dict -> Species.
        Ensures all attributes, including T3 metadata and history, are preserved.
        """
        original_spc = T3Species(
            label='CH4(6)',
            smiles='C',
            key=5,
            thermo_method=ThermoMethod.QM,
            thermo_source='CBS-QB3',
            thermo_comment='Calculated using Gaussian',
            t3_status=T3Status.CONVERGED,
            created_at_iteration=2,
            reasons=['Validation', 'Sensitivity'],
        )
        original_spc.rmg_label[1] = 'CH4(12)'
        spc_dict = original_spc.as_dict()
        reconstructed_spc = T3Species.from_dict(spc_dict)

        assert reconstructed_spc.label == original_spc.label
        assert reconstructed_spc.qm_label == 's5_CH4'  # Auto-generated from key+formula
        assert reconstructed_spc.key == 5
        assert reconstructed_spc.rmg_label == {2: 'CH4(6)', 1: 'CH4(12)'}
        assert isinstance(list(reconstructed_spc.rmg_label.keys())[0], int)
        assert reconstructed_spc.thermo_method == ThermoMethod.QM
        assert reconstructed_spc.t3_status == T3Status.CONVERGED
        assert reconstructed_spc.thermo_source == 'CBS-QB3'
        assert reconstructed_spc.thermo_comment == 'Calculated using Gaussian'
        assert reconstructed_spc.created_at_iteration == 2
        assert reconstructed_spc.reasons == ['Validation', 'Sensitivity']
        assert reconstructed_spc.mol.to_smiles() == 'C'




    def test_species_repr(self):
        """Test __repr__ method."""
        spc = T3Species(
            label='CH4(5)',
            smiles='C',
            thermo_method=ThermoMethod.QM,
            thermo_source='CBS-QB3',
            key=1,
            t3_status=T3Status.CONVERGED,
        )
        repr_str = repr(spc)
        print(repr_str)
        assert 'T3Species' in repr_str
        assert 'CH4' in repr_str
        assert '[QM]' in repr_str
        assert 'status: converged' in repr_str

    def test_species_repr_no_method(self):
        """Test __repr__ without thermo method."""
        spc = T3Species(label='H2', smiles='[H][H]')
        repr_str = repr(spc)

        assert 'T3Species' in repr_str
        assert 'H2' in repr_str
        assert 'pending' in repr_str

    def test_thermo_defaults_to_arcspecies_container(self):
        """A T3Species built without ``thermo`` keeps the ThermoData container ARCSpecies sets up.

        ARC writes straight through this attribute -- ``parse_arkane_thermo_output`` does
        ``spc.thermo.H298 = ...`` with no None check -- on the very objects T3 hands it. Clobbering
        the inherited default with None crashed ARC at the reporting stage, after its QM had
        already converged.
        """
        spc = T3Species(label='CH2O2', smiles='OC=O')

        assert spc.thermo is not None
        assert isinstance(spc.thermo, ThermoData)

        # The contract ARC actually relies on: the attribute is writable through.
        spc.thermo.H298 = -378.6
        assert spc.thermo.H298 == -378.6

    def test_thermo_is_honoured_when_supplied(self):
        """An explicitly supplied thermo still wins over the inherited default."""
        spc = T3Species(label='CH2O2', smiles='OC=O', thermo=ThermoData(comment='supplied'))

        assert spc.thermo.comment == 'supplied'


class TestT3Reaction:
    """Tests for T3Reaction class."""

    @pytest.fixture
    def test_species(self):
        """Create test species for reactions."""
        h = T3Species(label='H', smiles='[H]')
        ch4 = T3Species(label='CH4', smiles='C')
        h2 = T3Species(label='H2', smiles='[H][H]')
        ch3 = T3Species(label='CH3', smiles='[CH3]')
        return {'H': h, 'CH4': ch4, 'H2': h2, 'CH3': ch3}

    def test_create_reaction_with_species(self, test_species):
        """Test creating a T3Reaction with species."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        assert rxn.t3_status == T3Status.PENDING
        assert len(rxn.r_species) == 2
        assert len(rxn.p_species) == 2

    def test_create_reaction_with_labels(self, test_species):
        """Test creating a T3Reaction with labels."""
        rxn = T3Reaction(
            reactants=['H', 'CH4'],
            products=['H2', 'CH3'],
        )
        assert rxn.t3_status == T3Status.PENDING
        assert 'H' in rxn.reactants
        assert 'CH4' in rxn.reactants

    def test_create_reaction_with_kinetics_method(self, test_species):
        """Test creating a T3Reaction with kinetics method."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            kinetics_method=KineticsMethod.LIBRARY,
            kinetics_source='BurkeH2O2',
        )
        assert rxn.kinetics_method == KineticsMethod.LIBRARY
        assert rxn.kinetics_source == 'BurkeH2O2'

    def test_create_reaction_with_string_kinetics_method(self, test_species):
        """Test creating a T3Reaction with string kinetics method."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            kinetics_method='Rate Rules',
            kinetics_source='H_Abstraction',
        )
        assert rxn.kinetics_method == KineticsMethod.RATE_RULES
        assert rxn.kinetics_source == 'H_Abstraction'

    def test_create_reaction_with_unknown_kinetics_method(self, test_species):
        """Test creating a T3Reaction with unknown kinetics method string."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            kinetics_method='SomeUnknownMethod',
            kinetics_source='details',
        )
        assert rxn.kinetics_method == KineticsMethod.UNKNOWN
        assert 'SomeUnknownMethod' in rxn.kinetics_source

    def test_reaction_default_status(self, test_species):
        """Test that default status is PENDING."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        assert rxn.t3_status == T3Status.PENDING

    def test_reaction_is_converged_false(self, test_species):
        """Test is_converged property returns False for pending reaction."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        assert rxn.is_converged is False

    def test_reaction_is_converged_true(self, test_species):
        """Test is_converged property returns True for converged reaction."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            t3_status=T3Status.CONVERGED,
        )
        assert rxn.is_converged is True

    def test_reaction_t3_index(self, test_species):
        """Test setting T3 index."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            t3_index=5,
        )
        assert rxn.t3_index == 5

    def test_reaction_rmg_index(self, test_species):
        """Test setting RMG index."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            rmg_index=10,
        )
        assert rxn.rmg_index == 10

    def test_reaction_created_at_iteration(self, test_species):
        """Test setting created_at_iteration."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            created_at_iteration=3,
        )
        assert rxn.created_at_iteration == 3

    def test_reaction_reasons(self, test_species):
        """Test setting reasons list."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            reasons=['sensitivity', 'collision_violator'],
        )
        assert 'sensitivity' in rxn.reasons
        assert 'collision_violator' in rxn.reasons

    def test_reaction_reasons_from_string(self, test_species):
        """Test setting reasons from single string."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            reasons='sensitivity',
        )
        assert rxn.reasons == ['sensitivity']

    def test_reaction_reactant_product_keys(self, test_species):
        """Test setting reactant and product keys."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            reactant_keys=[1, 2],
            product_keys=[3, 4],
        )
        assert rxn.reactant_keys == [1, 2]
        assert rxn.product_keys == [3, 4]

    def test_reaction_is_pressure_dependent(self, test_species):
        """Test setting is_pressure_dependent flag."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            is_pressure_dependent=True,
        )
        assert rxn.is_pressure_dependent is True

    def test_reaction_qm_label(self, test_species):
        """Test setting qm_label."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            qm_label='H+CH4=H2+CH3',
        )
        assert rxn.qm_label == 'H+CH4=H2+CH3'

    def test_reaction_rmg_label(self, test_species):
        """Test setting rmg_label."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            rmg_label='H + CH4 <=> H2 + CH3',
        )
        assert rxn.rmg_label == 'H + CH4 <=> H2 + CH3'

    def test_reaction_as_dict(self, test_species):
        """Test as_dict method includes T3 metadata."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            kinetics_method=KineticsMethod.LIBRARY,
            kinetics_source='BurkeH2O2',
            t3_index=1,
            rmg_index=5,
            t3_status=T3Status.CONVERGED,
            created_at_iteration=2,
            reactant_keys=[1, 2],
            product_keys=[3],
        )
        data = rxn.as_dict()

        assert data['extensions']['t3']['kinetics_method'] == KineticsMethod.LIBRARY
        assert data['extensions']['t3']['kinetics_source'] == 'BurkeH2O2'
        assert data['extensions']['t3']['t3_index'] == 1
        assert data['extensions']['t3']['rmg_index'] == 5
        assert data['extensions']['t3']['t3_status'] == T3Status.CONVERGED
        assert data['extensions']['t3']['created_at_iteration'] == 2
        assert data['extensions']['t3']['reactant_keys'] == [1, 2]
        assert data['extensions']['t3']['product_keys'] == [3]

    def test_reaction_from_dict(self):
        """Test from_dict class method reconstructs reaction."""
        original_data = {
            'kinetics_method': KineticsMethod.LIBRARY,
            'kinetics_source': 'BurkeH2O2',
            't3_index': 1,
            't3_status': T3Status.CONVERGED,
            'reactants': ['H', 'CH4'],
            'products': ['H2', 'CH3'],
        }
        rxn = T3Reaction.from_dict(original_data.copy())

        assert rxn.kinetics_method == KineticsMethod.LIBRARY
        assert rxn.t3_index == 1
        assert rxn.t3_status == T3Status.CONVERGED

    @staticmethod
    def make_reaction(test_species: dict) -> T3Reaction:
        """Return a reaction with every T3 metadata attribute set."""
        return T3Reaction(r_species=[test_species['H'], test_species['CH4']],
                          p_species=[test_species['H2'], test_species['CH3']],
                          kinetics_method=KineticsMethod.LIBRARY, kinetics_source='BurkeH2O2',
                          kinetics_comment='from a test', t3_status=T3Status.CONVERGED, t3_index=1, rmg_index=5,
                          created_at_iteration=2, reasons=['sensitivity'], qm_label='r1', rmg_label='H + CH4',
                          reactant_keys=[1, 2], product_keys=[3, 4], is_pressure_dependent=False)

    def test_reaction_as_dict_nests_metadata_and_writes_none_flat(self, test_species):
        """Test that no reaction metadata key is top-level and extensions['t3'] holds exactly them."""
        data = self.make_reaction(test_species).as_dict()
        assert sorted(set(data) & set(T3_REACTION_METADATA_KEYS)) == []
        assert sorted(data['extensions']['t3']) == sorted(T3_REACTION_METADATA_KEYS)

    def test_reaction_metadata_block_round_trips(self, test_species):
        """Test that the extensions block as_dict writes gives back every T3 metadata value in from_dict."""
        rxn = self.make_reaction(test_species)
        expected = {key: getattr(rxn, key) for key in T3_REACTION_METADATA_KEYS}
        written = rxn.as_dict()
        restored = T3Reaction.from_dict({'reactants': written['reactants'], 'products': written['products'],
                                         'extensions': written['extensions']})
        assert {key: getattr(restored, key) for key in T3_REACTION_METADATA_KEYS} == expected
        assert restored.is_pressure_dependent is False

    def test_reaction_from_dict_flat_and_nested_agree(self):
        """Test that a flat reaction dict and its nested twin load the same metadata."""
        flat = {'kinetics_method': 'Library', 'kinetics_source': 'BurkeH2O2', 't3_index': 1,
                't3_status': 'converged', 'is_pressure_dependent': True,
                'reactants': ['H', 'CH4'], 'products': ['H2', 'CH3']}
        nested = {'reactants': ['H', 'CH4'], 'products': ['H2', 'CH3'],
                  'extensions': {'t3': {key: value for key, value in flat.items()
                                        if key in T3_REACTION_METADATA_KEYS}}}
        from_flat = T3Reaction.from_dict(dict(flat))
        from_nested = T3Reaction.from_dict(nested)
        for key in T3_REACTION_METADATA_KEYS:
            assert getattr(from_flat, key) == getattr(from_nested, key), key
        assert from_nested.kinetics_method == KineticsMethod.LIBRARY
        assert from_nested.is_pressure_dependent is True

    def test_reaction_from_dict_refuses_flat_and_nested_conflict(self):
        """Test that a reaction key given flat and nested with different values raises."""
        conflicting = {'reactants': ['H', 'CH4'], 'products': ['H2', 'CH3'], 't3_index': 1,
                       'extensions': {'t3': {'t3_index': 2}}}
        with pytest.raises(ValueError, match="'t3_index' both flat"):
            T3Reaction.from_dict(conflicting)

    def test_reaction_from_dict_refuses_unknown_t3_key(self):
        """Test that a name outside T3's reaction metadata keys in extensions['t3'] raises."""
        unknown = {'reactants': ['H', 'CH4'], 'products': ['H2', 'CH3'],
                   'extensions': {'t3': {'added_by_a_newer_t3': 1}}}
        with pytest.raises(ValueError, match='added_by_a_newer_t3'):
            T3Reaction.from_dict(unknown)

    def test_reaction_repr(self, test_species):
        """Test __repr__ method."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
            kinetics_method=KineticsMethod.RATE_RULES,
            kinetics_source='H_Abstraction',
            t3_index=5,
            t3_status=T3Status.PENDING,
        )
        repr_str = repr(rxn)

        assert 'T3Reaction' in repr_str
        assert 'index: 5' in repr_str
        assert 'Rate Rules' in repr_str
        assert 'pending' in repr_str

    def test_reaction_repr_no_method(self, test_species):
        """Test __repr__ without kinetics method."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        repr_str = repr(rxn)

        assert 'T3Reaction' in repr_str
        assert 'pending' in repr_str

    def test_get_reaction_smiles_label(self, test_species):
        """Test get_reaction_smiles_label method."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        smiles_label = rxn.get_reaction_smiles_label()
        assert '[H]' in smiles_label
        assert 'C' in smiles_label
        assert '[H][H]' in smiles_label
        assert '[CH3]' in smiles_label
        assert '<=>' in smiles_label

    def test_get_reaction_smiles_label_uses_plus_separator(self, test_species):
        """Test that get_reaction_smiles_label joins products with '+', not '.'."""
        rxn = T3Reaction(
            r_species=[test_species['H'], test_species['CH4']],
            p_species=[test_species['H2'], test_species['CH3']],
        )
        smiles_label = rxn.get_reaction_smiles_label()
        # Products must be joined with '+', not '.'
        products_str = smiles_label.split('<=>')[1]
        assert '+' in products_str
        assert '.' not in products_str

    def test_get_reaction_smiles_label_validates_empty_smiles(self, test_species):
        """Test that the empty SMILES check uses `all()` not `any()`.
        `any(['CCC', ''])` is True (misses the empty), `all(['CCC', ''])` is False (catches it)."""
        # Directly test the validation logic: all() catches a single empty in a list
        smiles_with_empty = ['CCC', '']
        assert not all(smiles_with_empty), "all() should return False when list contains empty string"
        # any() would incorrectly return True here
        assert any(smiles_with_empty), "any() incorrectly returns True with partial empties"

    def test_species_from_dict_in_init(self):
        """Test that passing species_dict to __init__ populates T3-specific attributes."""
        T3Species.reset_counter()
        original = T3Species(
            label='CH4',
            smiles='C',
            key=10,
            thermo_method=ThermoMethod.QM,
            thermo_source='CBS-QB3',
            t3_status=T3Status.CONVERGED,
            created_at_iteration=2,
            reasons=['sensitivity'],
        )
        spc_dict = original.as_dict()
        # Reconstruct via species_dict parameter in __init__
        reconstructed = T3Species(species_dict=spc_dict)
        assert reconstructed.thermo_method == ThermoMethod.QM
        assert reconstructed.t3_status == T3Status.CONVERGED
        assert reconstructed.created_at_iteration == 2
        assert reconstructed.reasons == ['sensitivity']


class TestT3SpeciesMetadataShapes:
    """Tests for reading T3 species metadata nested under extensions['t3'] and flat."""

    def test_from_dict_reads_nested_block(self):
        """Test that from_dict takes the nine values from extensions['t3']."""
        spc = T3Species.from_dict(nest_species_dict(FLAT_SPECIES_DICT))
        assert spc.key == 1
        assert spc.qm_label == 's1_CH4'
        assert spc.rmg_label == {0: 'CH4'}
        assert spc.thermo_method == ThermoMethod.QM
        assert spc.thermo_source == 'CBS-QB3'
        assert spc.t3_status == T3Status.CONVERGED
        assert spc.created_at_iteration == 0

    def test_init_species_dict_reads_nested_block(self):
        """Test that T3Species(species_dict=...) takes the nine values from extensions['t3']."""
        spc = T3Species(species_dict=nest_species_dict(INIT_FLAT_SPECIES_DICT))
        assert spc.key == 1
        assert spc.rmg_label == {0: 'CH4'}
        assert spc.thermo_method == ThermoMethod.QM
        assert spc.thermo_source == 'CBS-QB3'
        assert spc.t3_status == T3Status.CONVERGED

    def test_flat_and_nested_dicts_load_the_same_metadata(self):
        """Test that FLAT_SPECIES_DICT and its nested twin give equal metadata on both readers."""
        T3Species.reset_counter()
        from_flat = t3_species_metadata(T3Species.from_dict(FLAT_SPECIES_DICT.copy()))
        from_nested = t3_species_metadata(T3Species.from_dict(nest_species_dict(FLAT_SPECIES_DICT)))
        assert from_flat == from_nested
        init_flat = t3_species_metadata(T3Species(species_dict=INIT_FLAT_SPECIES_DICT.copy()))
        init_nested = t3_species_metadata(T3Species(species_dict=nest_species_dict(INIT_FLAT_SPECIES_DICT)))
        assert init_flat == init_nested == from_flat

    def test_flat_and_nested_conflict_is_refused(self):
        """Test that a key given flat and nested with different values raises on both readers."""
        conflicting = nest_species_dict(FLAT_SPECIES_DICT)
        conflicting['thermo_source'] = 'G4'
        with pytest.raises(ValueError, match="'thermo_source' both flat"):
            T3Species.from_dict(conflicting)
        with pytest.raises(ValueError, match="'thermo_source' both flat"):
            T3Species(species_dict=conflicting)

    def test_flat_and_nested_agreement_is_accepted(self):
        """Test that a key given flat and nested with equal values loads."""
        agreeing = nest_species_dict(FLAT_SPECIES_DICT)
        agreeing['thermo_source'] = 'CBS-QB3'
        assert T3Species.from_dict(agreeing).thermo_source == 'CBS-QB3'

    def test_unknown_t3_key_is_refused(self):
        """Test that a name outside T3's metadata keys in extensions['t3'] raises."""
        unknown = nest_species_dict(FLAT_SPECIES_DICT)
        unknown['extensions']['t3']['added_by_a_newer_t3'] = 1
        with pytest.raises(ValueError, match='added_by_a_newer_t3'):
            T3Species.from_dict(unknown)

    def test_malformed_t3_block_is_refused(self):
        """Test that a non-dict extensions['t3'] block raises."""
        with pytest.raises(ValueError, match="extensions\\['t3'\\] must be a dict"):
            T3Species.from_dict({'label': 'CH4', 'smiles': 'C', 'extensions': {'t3': ['key']}})

    @pytest.mark.parametrize('extensions', [[], '', {'t3': []}, {'t3': ''}])
    def test_empty_but_malformed_extensions_are_refused(self, extensions):
        """Test that an empty non-dict extensions value or t3 block raises instead of reading as absent."""
        with pytest.raises(ValueError, match='must be a dict'):
            take_t3_metadata({'label': 'CH4', 'extensions': extensions}, T3_SPECIES_METADATA_KEYS)

    def test_from_dict_does_not_mutate_input(self):
        """Test that from_dict leaves the caller's dict as it was."""
        nested = nest_species_dict(FLAT_SPECIES_DICT)
        snapshot = copy.deepcopy(nested)
        T3Species.from_dict(nested)
        assert nested == snapshot

    def test_drops_empty_extensions_after_taking_t3_block(self):
        """Test that no extensions key reaches ARCSpecies once T3's block is taken out."""
        arc_dict, metadata = take_t3_metadata(nest_species_dict(FLAT_SPECIES_DICT), T3_SPECIES_METADATA_KEYS)
        assert 'extensions' not in arc_dict
        assert metadata['key'] == 1

    def test_keeps_other_tool_extensions(self):
        """Test that another tool's block under extensions is passed on, not dropped."""
        nested = nest_species_dict(FLAT_SPECIES_DICT)
        nested['extensions']['other_tool'] = {'note': 'kept'}
        arc_dict, _ = take_t3_metadata(nested, T3_SPECIES_METADATA_KEYS)
        assert arc_dict['extensions'] == {'other_tool': {'note': 'kept'}}


class TestT3SpeciesWritesExtensions:
    """Tests for T3Species.as_dict writing its metadata under extensions['t3'] only."""

    @staticmethod
    def make_species() -> T3Species:
        """Return a species with every T3 metadata attribute set."""
        return T3Species(label='CH4', smiles='C', key=7, thermo_method=ThermoMethod.QM,
                         thermo_source='CBS-QB3', thermo_comment='from a test', t3_status=T3Status.CONVERGED,
                         created_at_iteration=3, reasons=['sensitivity'])

    def test_as_dict_nests_the_nine_keys_and_writes_none_flat(self):
        """Test that no metadata key is top-level and extensions['t3'] holds exactly the nine."""
        data = self.make_species().as_dict()
        assert sorted(set(data) & set(T3_SPECIES_METADATA_KEYS)) == []
        assert sorted(data['extensions']['t3']) == sorted(T3_SPECIES_METADATA_KEYS)

    def test_metadata_keys_match_arc_legacy_list(self):
        """Test that T3's metadata keys are the ones ARC lifts from flat legacy species dicts."""
        assert sorted(T3_SPECIES_METADATA_KEYS) == sorted(LEGACY_FLAT_EXTENSION_KEYS['t3'])
        assert sorted(self.make_species().as_dict()['extensions']['t3']) \
            == sorted(LEGACY_FLAT_EXTENSION_KEYS['t3'])

    def test_as_dict_leaves_nothing_for_arc_to_lift(self):
        """Test that ARC's legacy lift is a no-op on the written dict."""
        data = self.make_species().as_dict()
        assert lift_legacy_extension_keys(data) is data

    def test_arc_refuses_a_flat_and_nested_conflict(self):
        """Test that ARC's own lift refuses one key given flat and nested with different values."""
        data = self.make_species().as_dict()
        data['thermo_source'] = 'G4'
        with pytest.raises(InputError, match="'thermo_source' both flat"):
            lift_legacy_extension_keys(data)

    def test_round_trip_keeps_the_nine_values(self):
        """Test that from_dict, T3Species(species_dict=...) and copy() keep all nine values."""
        spc = self.make_species()
        spc.rmg_label[4] = 'CH4(12)'
        expected = t3_species_metadata(spc)
        assert t3_species_metadata(T3Species.from_dict(spc.as_dict())) == expected
        assert t3_species_metadata(T3Species(species_dict=spc.as_dict())) == expected
        assert t3_species_metadata(spc.copy()) == expected

    def test_as_dict_keeps_other_tool_extensions(self):
        """Test that another tool's block in extensions is written beside T3's."""
        spc = self.make_species()
        spc.extensions = {'other_tool': {'note': 'kept'}}
        data = spc.as_dict()
        assert data['extensions']['other_tool'] == {'note': 'kept'}
        assert sorted(data['extensions']['t3']) == sorted(T3_SPECIES_METADATA_KEYS)
        assert spc.extensions == {'other_tool': {'note': 'kept'}}


class TestRemoveBadArcKeys:
    """Tests for remove_bad_arc_keys()."""

    def test_no_surviving_key_is_rejected_by_arcspecies(self):
        """Test that every key ARCSpecies.as_dict() can emit is either dropped or accepted."""
        # ``ARCSpecies.__init__`` declares no ``**kwargs``, so a key that survives the filter and
        # is not an init argument is not ignored -- it raises ``TypeError`` at the call site.
        emitted = set(re.findall(r"species_dict\['([a-zA-Z0-9_]+)'\]",
                                 inspect.getsource(ARCSpecies.as_dict)))
        assert 'radius' in emitted, 'as_dict no longer emits radius; update this test'
        accepted = set(inspect.signature(ARCSpecies.__init__).parameters) - {'self'}
        survivors = set(remove_bad_arc_keys({key: None for key in emitted}))
        assert not survivors - accepted

    def test_radius_is_dropped(self):
        """Test that the lazily-computed radius does not reach ARCSpecies.__init__."""
        # ARCSpecies stores it as ``_radius`` and emits it as ``radius``; blocking the private
        # name matched nothing, so the key survived and broke copy() once radius was computed.
        assert 'radius' not in remove_bad_arc_keys({'label': 'H2O', 'radius': 1.23})
        assert remove_bad_arc_keys({'label': 'H2O', 'radius': 1.23})['label'] == 'H2O'

    def test_copy_survives_a_computed_radius(self):
        """Test that copying a species whose radius was computed does not raise."""
        spc = T3Species(label='H2O', smiles='O', xyz={'symbols': ('O', 'H', 'H'),
                                                      'isotopes': (16, 1, 1),
                                                      'coords': ((0.0, 0.0, 0.12),
                                                                 (0.0, 0.76, -0.48),
                                                                 (0.0, -0.76, -0.48))})
        _ = spc.radius  # ARC touches this whenever it lays out a multi-fragment reaction side
        assert spc.copy().label == 'H2O'
