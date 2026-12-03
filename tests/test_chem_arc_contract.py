#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_chem_arc_contract module
Tests that T3Species metadata matches the extensions contract in ARC's arc.species.species:
ARC's legacy-lift list and function, and ARC storing other tools' extensions blocks.

These tests import ARC's legacy-lift API at module level on purpose. Where the installed ARC
predates that API, this file fails to collect, loudly, and tests/test_chem.py still runs.
"""

import pytest

from arc.exceptions import InputError
from arc.species.species import LEGACY_FLAT_EXTENSION_KEYS, lift_legacy_extension_keys

from t3.chem import T3Status, ThermoMethod, T3Species, T3_SPECIES_METADATA_KEYS


def make_species() -> T3Species:
    """Return a species with every T3 metadata attribute set."""
    return T3Species(label='CH4', smiles='C', key=7, thermo_method=ThermoMethod.QM,
                     thermo_source='CBS-QB3', thermo_comment='from a test', t3_status=T3Status.CONVERGED,
                     created_at_iteration=3, reasons=['sensitivity'])


class TestT3SpeciesArcContract:
    """Tests for T3Species.as_dict against ARC's legacy-lift contract."""

    def test_metadata_keys_match_arc_legacy_list(self):
        """Test that T3's metadata keys are the ones ARC lifts from flat legacy species dicts."""
        assert sorted(T3_SPECIES_METADATA_KEYS) == sorted(LEGACY_FLAT_EXTENSION_KEYS['t3'])
        assert sorted(make_species().as_dict()['extensions']['t3']) \
            == sorted(LEGACY_FLAT_EXTENSION_KEYS['t3'])

    def test_as_dict_leaves_nothing_for_arc_to_lift(self):
        """Test that ARC's legacy lift is a no-op on the written dict."""
        data = make_species().as_dict()
        assert lift_legacy_extension_keys(data) is data

    def test_arc_refuses_a_flat_and_nested_conflict(self):
        """Test that ARC's own lift refuses one key given flat and nested with different values."""
        data = make_species().as_dict()
        data['thermo_source'] = 'G4'
        with pytest.raises(InputError, match="'thermo_source' both flat"):
            lift_legacy_extension_keys(data)

    def test_as_dict_keeps_other_tool_extensions(self):
        """Test that another tool's block in extensions is written beside T3's."""
        spc = make_species()
        spc.extensions = {'other_tool': {'note': 'kept'}}
        data = spc.as_dict()
        assert data['extensions']['other_tool'] == {'note': 'kept'}
        assert sorted(data['extensions']['t3']) == sorted(T3_SPECIES_METADATA_KEYS)
        assert spc.extensions == {'other_tool': {'note': 'kept'}}
