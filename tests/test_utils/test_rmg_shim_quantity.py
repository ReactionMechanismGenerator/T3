#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_utils test_rmg_shim_quantity module
"""

import re

import pytest

from t3.utils.rmg_shim import generate_cantera_conditions


def _generate_condition(argument, value, units):
    """Generate the one condition in which ``argument`` is given as ``value`` in ``units``."""
    arguments = {'reaction_time_list': ([1.0], 's'), argument: ([value], units)}
    conditions = generate_cantera_conditions(reactor_type_list=['IdealGasReactor'], mol_frac_list=[{}], **arguments)
    assert len(conditions) == 1
    return conditions[0]


@pytest.mark.parametrize('argument, units, attribute',
                         [('reaction_time_list', 's', 'reaction_time'),
                          ('T0_list', 'K', 'T0'),
                          ('P0_list', 'Pa', 'P0'),
                          ('V0_list', 'm^3/kg', 'V0')])
def test_each_argument_accepts_its_si_unit(argument, units, attribute):
    """An argument given in its own SI unit stands in the condition with its value and unit."""
    quantity = getattr(_generate_condition(argument, 2.5, units), attribute)
    assert quantity.value_si == 2.5
    assert quantity.units == units


@pytest.mark.parametrize('argument, units',
                         [('reaction_time_list', 'ms'), ('reaction_time_list', 'hours'), ('reaction_time_list', 'K'),
                          ('T0_list', 'Pa'), ('T0_list', 'm^3/kg'), ('T0_list', None),
                          ('P0_list', 'bar'), ('P0_list', 'atm'), ('P0_list', 'K'),
                          ('V0_list', 'm^3'), ('V0_list', 'Pa')])
def test_each_argument_refuses_any_other_unit(argument, units):
    """An argument in any unit but its own is refused, SI or not, and the error names the unit."""
    with pytest.raises(ValueError, match=re.escape(f'got units {units!r}')):
        _generate_condition(argument, 2.5, units)
