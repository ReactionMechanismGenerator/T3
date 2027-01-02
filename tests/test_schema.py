#!/usr/bin/env python3

"""
schema test module
"""

import copy
import os

import pytest
from pydantic import ValidationError

from arc.common import read_yaml_file

from t3.common import EXAMPLES_BASE_PATH, METHOD_MAP, TEST_DATA_BASE_PATH
from t3.schema import (IDTCriterionEnum,
                       IDTSAMethodEnum,
                       T3Options,
                       T3Sensitivity,
                       T3Uncertainty,
                       RMG,
                       RMGDatabase,
                       RMGSpecies,
                       RMGReactor,
                       RMGModel,
                       RMGOptions,
                       RMGPDep,
                       RMGSpeciesConstraints,
                       QM,
                       InputBase,
                       PESLoopConfig,
                       PESSection,
                       PESQMSection,
                       )

# define a long quote of length 444 characters to test constraints on string length
quote = 'Lorem ipsum dolor sit amet, consectetur adipiscing elit, sed do eiusmod tempor incididunt ut labore et ' \
        'dolore magna aliqua. Ut enim ad minim veniam, quis nostrud exercitation ullamco laboris nisi ut aliquip ' \
        'ex ea commodo consequat. Duis aute irure dolor in reprehenderit in voluptate velit esse cillum dolore eu ' \
        'fugiat nulla pariatur. Excepteur sint occaecat cupidatat non proident, sunt in culpa qui officia deserunt ' \
        'mollit anim id est laborum'


def test_t3_options_schema():
    """Test creating an instance of T3Options"""
    t3_options = T3Options(flux_adapter='RMG',
                           profiles_adapter='RMG',
                           collision_violators_thermo=False,
                           collision_violators_rates=False,
                           all_core_species=False,
                           all_core_reactions=False,
                           fit_missing_GAV=False,
                           max_T3_iterations=5,
                           max_RMG_exceptions_allowed=5,
                           max_RMG_walltime='00:02:00:00',
                           max_T3_walltime='01:00:00:00',
                           library_name='T3_library'
                           )
    assert t3_options.flux_adapter == 'RMG'
    assert t3_options.profiles_adapter == 'RMG'
    assert t3_options.collision_violators_thermo is False
    assert t3_options.collision_violators_rates is False
    assert t3_options.all_core_species is False
    assert t3_options.all_core_reactions is False
    assert t3_options.fit_missing_GAV is False
    assert t3_options.max_T3_iterations == 5
    assert t3_options.max_RMG_exceptions_allowed == 5
    assert t3_options.max_RMG_walltime == '00:02:00:00'
    assert t3_options.max_T3_walltime == '01:00:00:00'
    assert t3_options.library_name == 'T3_library'
    assert t3_options.shared_library_name is None

    with pytest.raises(ValidationError):
        # check that flux_adapter is constrained to at most 255 characters
        T3Options(flux_adapter=quote)

    with pytest.raises(ValidationError):
        # check that profiles_adapter is constrained to at most 255 characters
        T3Options(profiles_adapter=quote)

    with pytest.raises(ValidationError):
        # check that max_T3_iterations is > 0
        T3Options(max_T3_iterations=0)

    with pytest.raises(ValidationError):
        # check that max_RMG_exceptions_allowed is >= 0
        T3Options(max_RMG_exceptions_allowed=-1)

    with pytest.raises(ValidationError):
        # check that max_RMG_walltime is in the expected format
        T3Options(max_RMG_walltime='05-02:00:00')

    with pytest.raises(ValidationError):
        # check that max_T3_walltime is in the expected format
        T3Options(max_T3_walltime='05-02:00:00')

    with pytest.raises(ValidationError):
        # check that library_name is constrained to at most 255 characters
        T3Options(library_name=quote)

    with pytest.raises(ValidationError):
        # check that library_name is constrained to valid characters
        T3Options(library_name='lib name with spaces')

    with pytest.raises(ValidationError):
        # check that shared_library_name is constrained to valid characters
        T3Options(shared_library_name='lib@name')


def test_max_rmg_walltime_default():
    """The default of the RMG time budget is a visible 6 hours; no limit has to be asked for."""
    assert T3Options().max_RMG_walltime == '00:06:00:00'
    assert T3Options(max_RMG_walltime='00:00:00:00').max_RMG_walltime == '00:00:00:00'


@pytest.mark.parametrize('text', ['', '5', '02:00:00', 'x00:02:00:00', '00:02:00:00x', '1:00:02:00:00',
                                  '-1:02:00:00', '00:02:00:00\n'])
def test_max_rmg_walltime_refuses_a_text_that_is_not_a_time(text):
    """The whole text has to be 'DD:HH:MM:SS', not only a part of it."""
    with pytest.raises(ValidationError):
        T3Options(max_RMG_walltime=text)


def test_t3options_flux_diagram_defaults():
    from t3.schema import T3Options
    opts = T3Options()
    assert opts.generate_flux_diagrams is True
    assert opts.flux_diagrams_with_images is True
    assert opts.flux_diagram_reactors is None


def test_t3options_flux_diagram_reactors_accepts_valid():
    from t3.schema import T3Options
    assert T3Options(flux_diagram_reactors=2).flux_diagram_reactors == 2
    assert T3Options(flux_diagram_reactors=[1, 3]).flux_diagram_reactors == [1, 3]
    assert T3Options(flux_diagram_reactors='all').flux_diagram_reactors == 'all'


def test_t3options_flux_diagram_reactors_rejects_bad():
    import pytest
    from pydantic import ValidationError
    from t3.schema import T3Options
    for bad in ['first', 0, -1, [0], [1, 0]]:
        with pytest.raises(ValidationError):
            T3Options(flux_diagram_reactors=bad)


def test_t3options_flux_diagram_reactors_rejects_bool():
    """bool must be rejected (not silently coerced to int) whether scalar or in a list."""
    import pytest
    from pydantic import ValidationError
    from t3.schema import T3Options
    for bad in [True, False, [True]]:
        with pytest.raises(ValidationError):
            T3Options(flux_diagram_reactors=bad)


@pytest.mark.parametrize('entry', ['ESR', 'esr', 'SL', 'sl'])
def test_a_global_observable_that_is_not_implemented_is_refused(entry):
    """The extinction strain rate and the laminar flame speed are known by name, but T3 does not compute them."""
    assert T3Sensitivity(global_observables=['IDT']).global_observables == ['IDT']
    for entries in ([entry], ['IDT', entry]):
        with pytest.raises(ValidationError, match=f'"{entry}" is not implemented'):
            T3Sensitivity(global_observables=entries)


def test_t3_sensitivity_schema():
    """Test creating an instance of T3Sensitivity"""
    t3_sensitivity = T3Sensitivity(adapter='CanteraConstantTP',
                                   atol=1e-6,
                                   rtol=1e-4,
                                   global_observables=None,
                                   SA_threshold=0.01,
                                   pdep_SA_threshold=0.001,
                                   pdep_min_delta_ln_k=1e-3,
                                   ME_methods=['CSE', 'MSC'],
                                   top_SA_species=10,
                                   top_SA_reactions=10
                                   )
    assert t3_sensitivity.adapter == 'CanteraConstantTP'
    assert t3_sensitivity.atol == 1e-6
    assert t3_sensitivity.rtol == 1e-4
    assert t3_sensitivity.global_observables is None
    assert t3_sensitivity.SA_threshold == 0.01
    assert t3_sensitivity.pdep_SA_threshold == 0.001
    assert t3_sensitivity.pdep_min_delta_ln_k == 1e-3
    assert t3_sensitivity.ME_methods == ['CSE', 'MSC']
    assert t3_sensitivity.top_SA_species == 10
    assert t3_sensitivity.top_SA_reactions == 10
    assert t3_sensitivity.max_sa_workers == 24  # default

    assert t3_sensitivity.max_idt == 1.0  # default IDT integration horizon, seconds
    assert T3Sensitivity(max_idt=2.5).max_idt == 2.5
    for bad_max_idt in (0, -1.0, float('inf'), float('nan')):
        with pytest.raises(ValidationError):
            T3Sensitivity(max_idt=bad_max_idt)

    # adapter may now be None (idt-style sweeps don't need a SA adapter)
    t3_sensitivity_no_adapter = T3Sensitivity(adapter=None, max_sa_workers=8)
    assert t3_sensitivity_no_adapter.adapter is None
    assert t3_sensitivity_no_adapter.max_sa_workers == 8

    with pytest.raises(ValidationError):
        # max_sa_workers must be >= 1
        T3Sensitivity(max_sa_workers=0)

    with pytest.raises(ValidationError):
        # check that adapter is constrained to at most 255 characters
        T3Sensitivity(adapter=quote)

    with pytest.raises(ValidationError):
        # check that given adapter is supported and registered properly
        T3Sensitivity(adapter='RMG')

    with pytest.raises(ValidationError):
        # check that atol is constrained to > 0
        T3Sensitivity(atol=0)

    with pytest.raises(ValidationError):
        # check that atol is constrained to < 1e-1
        T3Sensitivity(atol=1)

    with pytest.raises(ValidationError):
        # check that rtol is constrained to > 0
        T3Sensitivity(rtol=0)

    with pytest.raises(ValidationError):
        # check that rtol is constrained to < 1e-1
        T3Sensitivity(rtol=1)

    with pytest.raises(ValidationError):
        # check that entries in global_observables have at least 2 characters
        T3Sensitivity(global_observables='a')

    with pytest.raises(ValidationError):
        # check that entries in global_observables have at most 3 characters
        T3Sensitivity(global_observables='abcd')

    with pytest.raises(ValidationError):
        # check that SA_threshold is constrained to > 0
        T3Sensitivity(SA_threshold=0)

    with pytest.raises(ValidationError):
        # check that SA_threshold is constrained to < 0.5
        T3Sensitivity(SA_threshold=1)

    with pytest.raises(ValidationError):
        # check that pdep_SA_threshold is constrained to > 0
        T3Sensitivity(pdep_SA_threshold=0)

    with pytest.raises(ValidationError):
        # check that pdep_SA_threshold is constrained to < 0.5
        T3Sensitivity(pdep_SA_threshold=1)

    with pytest.raises(ValidationError):
        # check that entries in ME_methods have at least 2 characters
        T3Sensitivity(ME_methods='a')

    with pytest.raises(ValidationError):
        # check that entries in ME_methods have at most 3 characters
        T3Sensitivity(ME_methods='abcd')

    with pytest.raises(ValidationError):
        # check that top_SA_species is constrained to >= 0
        T3Sensitivity(top_SA_species=-1)

    with pytest.raises(ValidationError):
        # check that top_SA_reactions is constrained to >= 0
        T3Sensitivity(top_SA_reactions=-1)


def test_max_idt_refusal_fraction():
    """The largest share of refused IDT working points: 1 (never fails) by default, any finite number from 0 to 1."""
    assert T3Sensitivity().max_idt_refusal_fraction == 1
    for fraction in (0, 0.35, 1):
        assert T3Sensitivity(max_idt_refusal_fraction=fraction).max_idt_refusal_fraction == fraction
    for bad_fraction in (-0.01, 1.01, float('inf'), float('nan')):
        with pytest.raises(ValidationError):
            T3Sensitivity(max_idt_refusal_fraction=bad_fraction)


def test_idt_sa_end_slope():
    """Where a forward IDT run with sensitivities ends: 0.1 by default, above 0 and below 1, None runs to max_idt."""
    assert T3Sensitivity().idt_sa_end_slope == 0.1
    for slope in (1e-3, 0.5, None):
        assert T3Sensitivity(idt_sa_end_slope=slope).idt_sa_end_slope == slope
    for bad_slope in (0, 1, -0.1, 1.5, float('inf'), float('nan')):
        with pytest.raises(ValidationError):
            T3Sensitivity(idt_sa_end_slope=bad_slope)


def test_idt_criterion_enum():
    """Test IDTCriterionEnum values, defaults, and validation."""
    assert IDTCriterionEnum.max_dOHdt.value == 'max_dOHdt'
    assert IDTCriterionEnum.max_dTdt.value == 'max_dTdt'
    assert IDTCriterionEnum.max_radical_dt.value == 'max_radical_dt'

    # Default
    s = T3Sensitivity()
    assert s.idt_criterion == IDTCriterionEnum.max_dOHdt

    # Accept all valid values (both enum members and plain strings)
    for val in ('max_dOHdt', 'max_dTdt', 'max_radical_dt'):
        s = T3Sensitivity(idt_criterion=val)
        assert s.idt_criterion.value == val

    # Serializes to plain string
    d = T3Sensitivity(idt_criterion='max_dTdt').model_dump()
    assert d['idt_criterion'] == 'max_dTdt'
    assert isinstance(d['idt_criterion'], str)

    # Rejects invalid criterion
    with pytest.raises(ValidationError):
        T3Sensitivity(idt_criterion='invalid_criterion')


def test_idt_sa_method_enum():
    """Test IDTSAMethodEnum values, defaults, and validation."""
    assert IDTSAMethodEnum.brute_force.value == 'brute_force'
    assert IDTSAMethodEnum.forward.value == 'forward'
    assert IDTSAMethodEnum.adjoint.value == 'adjoint'

    # Accept all valid values
    for val in ('brute_force', 'forward', 'adjoint'):
        s = T3Sensitivity(idt_sa_method=val)
        assert s.idt_sa_method.value == val

    # Serializes to plain string
    d = T3Sensitivity(idt_sa_method='forward').model_dump()
    assert d['idt_sa_method'] == 'forward'
    assert isinstance(d['idt_sa_method'], str)

    # Default
    s = T3Sensitivity()
    assert s.idt_sa_method == IDTSAMethodEnum.brute_force

    # Rejects invalid method
    with pytest.raises(ValidationError):
        T3Sensitivity(idt_sa_method='finite_difference')


@pytest.mark.parametrize('key', ['idt_sa_top_rop_reactions', 'idt_sa_top_rop_species'])
def test_t3_sensitivity_idt_sa_top_rop(key):
    """
    The top-rate-of-progress keys default to None, accept strict integers >= 0, and refuse the forward method, also
    under its deprecated name ``adjoint``.
    """
    assert getattr(T3Sensitivity(), key) is None
    for value in (None, 0, 5):
        assert getattr(T3Sensitivity(**{key: value}), key) == value
        assert getattr(T3Sensitivity(**{key: value, 'idt_sa_method': 'brute_force'}), key) == value
    for value in (True, False, -1, 2.0, '5'):
        with pytest.raises(ValidationError) as error:
            T3Sensitivity(**{key: value})
        assert [entry['loc'] for entry in error.value.errors()] == [(key,)]
        assert error.value.errors()[0]['type'] != 'extra_forbidden'
    for method in ('forward', 'adjoint'):
        for value in (0, 5):
            with pytest.raises(ValidationError, match=f'{key}.*idt_sa_method: {method}'):
                T3Sensitivity(**{key: value, 'idt_sa_method': method})
        assert T3Sensitivity(**{key: None, 'idt_sa_method': method}).idt_sa_method == IDTSAMethodEnum(method)


def test_t3_sensitivity_save_sa_yaml():
    """save_sa_yaml is an accepted field, defaults to True, and can be disabled."""
    assert T3Sensitivity().save_sa_yaml is True
    assert T3Sensitivity(save_sa_yaml=False).save_sa_yaml is False


def test_t3_sensitivity_pdep_qm_budget():
    """pdep_QM_max_transition_states / pdep_QM_max_networks default to None (no limit),
    accept a positive int, and reject zero/negative ints."""
    s = T3Sensitivity()
    assert s.pdep_QM_max_transition_states is None
    assert s.pdep_QM_max_networks is None
    # defaults of the other sensitivity settings are unaffected
    assert s.pdep_SA_threshold == 0.001
    assert s.pdep_min_delta_ln_k == 1e-3
    assert s.ME_methods == ['CSE', 'MSC']

    s = T3Sensitivity(pdep_QM_max_transition_states=5, pdep_QM_max_networks=2)
    assert s.pdep_QM_max_transition_states == 5
    assert s.pdep_QM_max_networks == 2

    with pytest.raises(ValidationError):
        # check that pdep_QM_max_transition_states is constrained to > 0
        T3Sensitivity(pdep_QM_max_transition_states=0)

    with pytest.raises(ValidationError):
        # check that pdep_QM_max_transition_states rejects negative values
        T3Sensitivity(pdep_QM_max_transition_states=-1)

    with pytest.raises(ValidationError):
        # check that pdep_QM_max_networks is constrained to > 0
        T3Sensitivity(pdep_QM_max_networks=0)

    with pytest.raises(ValidationError):
        # check that pdep_QM_max_networks rejects negative values
        T3Sensitivity(pdep_QM_max_networks=-1)


def test_t3_sensitivity_pdep_qm_budget_rejects_bool():
    """pdep_QM_max_transition_states / pdep_QM_max_networks must reject True/False outright.
    ``bool`` is an ``int`` subclass, so before ``strict=True`` was added, e.g.
    ``pdep_QM_max_networks=True`` validated silently as 1 -- a YAML ``pdep_QM_max_networks: true``
    would have silently capped a run at one network per iteration instead of raising a clear
    configuration error. A plain positive int must still be accepted, so the strictness added to
    catch bools does not also catch legitimate int input."""
    with pytest.raises(ValidationError):
        T3Sensitivity(pdep_QM_max_transition_states=True)

    with pytest.raises(ValidationError):
        T3Sensitivity(pdep_QM_max_transition_states=False)

    with pytest.raises(ValidationError):
        T3Sensitivity(pdep_QM_max_networks=True)

    with pytest.raises(ValidationError):
        T3Sensitivity(pdep_QM_max_networks=False)

    # a plain positive int is still accepted for both fields
    s = T3Sensitivity(pdep_QM_max_transition_states=4, pdep_QM_max_networks=3)
    assert s.pdep_QM_max_transition_states == 4
    assert s.pdep_QM_max_networks == 3
def test_me_methods_are_normalized_to_the_canonical_method_map_keys():
    """A case-insensitively ACCEPTED ME method must come back out as a ``METHOD_MAP`` key.

    The validator has always compared ``entry.lower()`` against the three method names, so
    ``ME_methods: ['cse']`` in a user's YAML validates -- deliberately, and consistently with
    ``global_observables`` beside it, which its consumers do read case-insensitively
    (``t3/main.py``: ``go.lower() == 'idt'``). Nothing downstream of ``ME_methods`` is:
    ``t3.utils.writer.rewrite_arkane_method_line`` looks the method up in the uppercase-keyed
    ``METHOD_MAP``, and ``t3/main.py`` also uses the string verbatim as a directory name, as the
    ``method`` recorded in the SA cache sidecar, and as ``requested_me_methods`` provenance.

    Accepting a spelling and then handing it on unchanged is what turned a lowercase entry into a
    bare ``KeyError: 'cse'`` from inside the writer -- which the ``(OSError, ValueError)`` handler
    around the write call does not catch, so it ended the whole T3 run with a traceback naming
    neither the input file nor the field that was wrong.
    """
    for entry, canonical in (('cse', 'CSE'), ('Cse', 'CSE'), ('CSE', 'CSE'), ('msc', 'MSC'),
                             ('mSc', 'MSC'), ('MSC', 'MSC'), ('rs', 'RS'), ('Rs', 'RS')):
        assert T3Sensitivity(ME_methods=[entry]).ME_methods == [canonical]

    # Order is preserved: it is the order the methods are tried in, and the first one whose
    # output can be read wins, so reordering the list would silently change which solve is used.
    assert T3Sensitivity(ME_methods=['msc', 'cse']).ME_methods == ['MSC', 'CSE']


def test_every_accepted_me_method_is_a_key_the_writer_can_look_up():
    """Over-refusal guard and drift guard in one, read off ``METHOD_MAP`` rather than hardcoded.

    Every method the writer knows must validate, and whatever the validator returns must be a key
    the writer can look up. If a fourth master-equation method is ever added to ``METHOD_MAP``,
    this fails until the schema accepts it too -- which is the direction that matters, since the
    schema is the thing a user reads to learn what they are allowed to ask for.
    """
    for key in METHOD_MAP:
        for spelling in (key, key.lower(), key.capitalize()):
            validated = T3Sensitivity(ME_methods=[spelling]).ME_methods
            assert validated == [key]
            assert validated[0] in METHOD_MAP


def test_the_normalized_me_methods_are_what_a_model_dump_hands_to_main():
    """Normalizing only reaches the writer if it survives the dump the way ``main`` does it.

    ``T3.main`` never touches ``T3Sensitivity`` directly. It builds the whole
    ``InputBase(project=..., t3=..., rmg=..., qm=...)`` from a parsed YAML input file, dumps it,
    and then reads ``self.t3['sensitivity']['ME_methods']`` out of the resulting nested dict
    (``t3/main.py:373``, ``:391``). Pinning ``T3Sensitivity(...).model_dump()`` alone would not
    show that the sub-model's validator runs when the field arrives as a plain dict nested two
    levels down inside a parent model, which is the only way it ever actually arrives.
    """
    input_dict = read_yaml_file(path=os.path.join(EXAMPLES_BASE_PATH, 'pressure_dependence', 'input.yml'))
    assert input_dict['t3']['sensitivity']['ME_methods'] == ['CSE', 'MSC'], \
        'fixture precondition: the example is written in upper case'
    input_dict['t3']['sensitivity']['ME_methods'] = ['cse', 'msc']

    schema = InputBase(project=input_dict['project'],
                       project_directory=TEST_DATA_BASE_PATH,
                       t3=input_dict['t3'],
                       rmg=input_dict['rmg'],
                       verbose=20,
                       ).model_dump()
    assert schema['t3']['sensitivity']['ME_methods'] == ['CSE', 'MSC']

    # ``model_dump(exclude_unset=True)`` is built alongside it in main and is written back out as
    # the run's own input file, so it must not re-emit the un-normalized spelling either.
    excluded = InputBase(project=input_dict['project'],
                         project_directory=TEST_DATA_BASE_PATH,
                         t3=input_dict['t3'],
                         rmg=input_dict['rmg'],
                         verbose=20,
                         ).model_dump(exclude_unset=True)
    assert excluded['t3']['sensitivity']['ME_methods'] == ['CSE', 'MSC']


def test_me_methods_repetition_is_caught_regardless_of_case():
    """``['CSE', 'cse']`` is one method spelled two ways, not two methods.

    Worth pinning across the normalization change: with the entries canonicalized, a repetition
    check written against the raw strings would stop seeing these two as the same method.
    """
    with pytest.raises(ValidationError):
        T3Sensitivity(ME_methods=['CSE', 'cse'])

    with pytest.raises(ValidationError):
        T3Sensitivity(ME_methods=['CSE', 'CSE'])

    with pytest.raises(ValidationError):
        T3Sensitivity(ME_methods=['MSC', 'CSE', 'Msc'])


def test_me_methods_still_refuses_a_method_that_is_not_a_method():
    """Normalizing the case must not quietly turn the check into no check at all."""
    for bad in ('XYZ', 'ab', 'C S', 'cs'):
        with pytest.raises(ValidationError):
            T3Sensitivity(ME_methods=[bad])

    with pytest.raises(ValidationError):
        T3Sensitivity(ME_methods=[])



def test_t3_uncertainty_schema():
    """Test creating an instance of T3Uncertainty"""
    t3_uncertainty = T3Uncertainty(adapter=None,
                                   local_analysis=False,
                                   global_analysis=False,
                                   correlated=True,
                                   local_number=10,
                                   global_number=5,
                                   termination_time=None,
                                   PCE_run_time=1800,
                                   PCE_error_tolerance=None,
                                   PCE_max_evals=None,
                                   logx=False
                                   )
    assert t3_uncertainty.adapter is None
    assert t3_uncertainty.local_analysis is False
    assert t3_uncertainty.global_analysis is False
    assert t3_uncertainty.correlated is True
    assert t3_uncertainty.local_number == 10
    assert t3_uncertainty.global_number == 5
    assert t3_uncertainty.termination_time is None
    assert t3_uncertainty.PCE_run_time == 1800
    assert t3_uncertainty.PCE_error_tolerance is None
    assert t3_uncertainty.PCE_max_evals is None
    assert t3_uncertainty.logx is False

    with pytest.raises(ValidationError):
        # check that adapter is constrained to at most 255 characters
        T3Uncertainty(adapter=quote)

    with pytest.raises(ValidationError):
        # check that local_number is constrained to > 0
        T3Uncertainty(local_number=0)

    with pytest.raises(ValidationError):
        # check that global_number is constrained to > 0
        T3Uncertainty(global_number=0)

    with pytest.raises(ValidationError):
        # check that termination_time is in the expected format
        T3Uncertainty(termination_time='05-02:00:00')

    with pytest.raises(ValidationError):
        # check that PCE_run_time is constrained to > 0
        T3Uncertainty(PCE_run_time=0)

    with pytest.raises(ValidationError):
        # check that PCE_max_evals is constrained to > 0
        T3Uncertainty(PCE_max_evals=0)


def test_rmg_database_schema():
    """Test creating an instance of RMGDatabase"""
    rmg_database = RMGDatabase(thermo_libraries=['BurkeH2O2', 'DFT_QCI_thermo', 'primaryThermoLibrary', 'CBS_QB3_1dHR'],
                               kinetics_libraries=['BurkeH2O2inN2', 'NOx2018', 'Klippenstein_Glarborg2016'],
                               transport_libraries=['PrimaryTransportLibrary', 'OneDMinN2', 'NOx2018', 'GRI-Mech'],
                               seed_mechanisms=list(),
                               kinetics_depositories='default',
                               kinetics_families='default',
                               kinetics_estimator='rate rules'
                               )
    assert rmg_database.thermo_libraries == ['BurkeH2O2', 'DFT_QCI_thermo', 'primaryThermoLibrary', 'CBS_QB3_1dHR']
    assert rmg_database.kinetics_libraries == ['BurkeH2O2inN2', 'NOx2018', 'Klippenstein_Glarborg2016']
    assert rmg_database.transport_libraries == ['PrimaryTransportLibrary', 'OneDMinN2', 'NOx2018', 'GRI-Mech']
    assert rmg_database.seed_mechanisms == list()
    assert rmg_database.kinetics_depositories == 'default'
    assert rmg_database.kinetics_families == 'default'
    assert rmg_database.kinetics_estimator == 'rate rules'
    assert rmg_database.chemistry_sets is None
    assert rmg_database.use_low_credence_libraries is False


def test_rmg_species_schema():
    """Test creating an instance of RMGSpecies"""
    rmg_species = RMGSpecies(label='N2',
                             smiles='N#N',
                             inchi='1S/N2/c1-2',
                             adjlist="""
1 N u0 p1 c0 {2,T}
2 N u0 p1 c0 {1,T}
""",
                             reactive=False,
                             observable=False,
                             SA_observable=False,
                             UA_observable=False,
                             constant=True,
                             balance=True,
                             solvent=False,
                             seed_all_rads=['radical', 'alkoxyl', 'peroxyl'],
                             )
    assert rmg_species.label == 'N2'
    assert rmg_species.concentration == 1  # automatically set if not specified
    assert rmg_species.smiles == 'N#N'
    assert rmg_species.inchi == '1S/N2/c1-2'
    # adjlist must be in the same column as adjlist above
    assert rmg_species.adjlist == """
1 N u0 p1 c0 {2,T}
2 N u0 p1 c0 {1,T}
"""
    assert rmg_species.reactive is False
    assert rmg_species.observable is False
    assert rmg_species.SA_observable is False
    assert rmg_species.UA_observable is False
    assert rmg_species.constant is True
    assert rmg_species.balance is True
    assert rmg_species.solvent is False
    assert rmg_species.seed_all_rads == ['radical', 'alkoxyl', 'peroxyl']

    rmg_species = RMGSpecies(label='H2O',
                             concentration=[0.203, 0.502],
                             smiles='O',
                             )
    assert rmg_species.concentration == (0.203, 0.502)

    with pytest.raises(ValidationError):
        # check that concentration is constrained to >= 0
        RMGSpecies(concentration=-1)

    with pytest.raises(ValidationError):
        # test RadicalTypeEnum
        RMGSpecies(label='N2',
                   concentration=1,
                   smiles='N#N',
                   inchi='1S/N2/c1-2',
                   adjlist="""
        1 N u0 p1 c0 {2,T}
        2 N u0 p1 c0 {1,T}
        """,
                   reactive=False,
                   observable=False,
                   SA_observable=False,
                   UA_observable=False,
                   constant=True,
                   balance=True,
                   solvent=False,
                   seed_all_rads=['radical', 'non-supported'],
                   )

    with pytest.raises(ValidationError):
        # check that the concentration of a balance species is not a list
        RMGSpecies(label='H2O',
                   concentration=[0.203, 0.502],
                   smiles='O',
                   balance=True,
                   )

    with pytest.raises(ValidationError):
        # check that concentration cannot be a 3-length tuple
        RMGSpecies(label='H2O',
                   concentration=[0.203, 0.502, 0.809],
                   smiles='O',
                   )

    with pytest.raises(ValidationError):
        # check that concentration cannot be negative
        RMGSpecies(label='H2O',
                   concentration=-0.203,
                   smiles='O',
                   )

    with pytest.raises(ValidationError):
        # check that a concentration range cannot include a negative number
        RMGSpecies(label='H2O',
                   concentration=[0.203, -0.502],
                   smiles='O',
                   )

    with pytest.raises(ValidationError):
        # check that a concentration range does not contain two equal boundaries
        RMGSpecies(label='H2O',
                   concentration=[0.203, 0.203],
                   smiles='O',
                   )

    with pytest.raises(ValidationError):
        # check that species defined with a concentration range cannot be constant
        RMGSpecies(label='H2O',
                   concentration=[0.203, 0.502],
                   smiles='O',
                   constant=True,
                   )


def test_seed_all_rads_serializes_to_plain_strings():
    """
    seed_all_rads (list[RadicalTypeEnum]) must serialize to plain strings so the
    schema dump stays yaml.safe_dump-able (write_t3_input_file dumps the schema).
    Without a serializer the list keeps RadicalTypeEnum members and safe_dump raises.
    """
    import yaml
    d = RMGSpecies(label='X', smiles='C', seed_all_rads=['radical', 'peroxyl']).model_dump()
    assert d['seed_all_rads'] == ['radical', 'peroxyl']
    assert all(type(x) is str for x in d['seed_all_rads'])
    yaml.safe_dump(d)  # must not raise yaml.representer.RepresenterError
    # None passes through unchanged.
    assert RMGSpecies(label='X', smiles='C').model_dump()['seed_all_rads'] is None


def test_rmg_species_role_fields():
    """Test the new fuel/oxidizer/diluent role fields and their cross-field validation."""
    # A valid fuel species with equivalence ratios.
    fuel = RMGSpecies(label='propane',
                      smiles='CCC',
                      role='fuel',
                      equivalence_ratios=[0.5, 1.0, 1.5],
                      concentration=1.0,
                      )
    assert fuel.role == 'fuel'
    assert fuel.equivalence_ratios == [0.5, 1.0, 1.5]

    # A valid oxidizer species with a fraction.
    o2 = RMGSpecies(label='O2', smiles='[O][O]', role='oxidizer', oxidizer_fraction=0.5)
    assert o2.role == 'oxidizer'
    assert o2.oxidizer_fraction == 0.5

    # A valid diluent species with a custom ratio.
    n2 = RMGSpecies(label='N2', smiles='N#N', role='diluent', diluent_to_oxidizer_ratio=3.76)
    assert n2.role == 'diluent'
    assert n2.diluent_to_oxidizer_ratio == 3.76

    # equivalence_ratios is rejected on a non-fuel species.
    with pytest.raises(ValidationError):
        RMGSpecies(label='O2', smiles='[O][O]', role='oxidizer',
                   equivalence_ratios=[1.0])

    # oxidizer_fraction is rejected on a non-oxidizer species.
    with pytest.raises(ValidationError):
        RMGSpecies(label='N2', smiles='N#N', role='diluent', oxidizer_fraction=0.5)

    # diluent_to_oxidizer_ratio is rejected on a non-diluent species.
    with pytest.raises(ValidationError):
        RMGSpecies(label='O2', smiles='[O][O]', role='oxidizer',
                   diluent_to_oxidizer_ratio=3.76)

    # A fuel species without equivalence_ratios is rejected.
    with pytest.raises(ValidationError):
        RMGSpecies(label='propane', smiles='CCC', role='fuel')

    # An invalid role string is rejected.
    with pytest.raises(ValidationError):
        RMGSpecies(label='X', smiles='C', role='catalyst')

    # oxidizer_fraction must be in (0, 1].
    with pytest.raises(ValidationError):
        RMGSpecies(label='O2', smiles='[O][O]', role='oxidizer', oxidizer_fraction=1.5)
    with pytest.raises(ValidationError):
        RMGSpecies(label='O2', smiles='[O][O]', role='oxidizer', oxidizer_fraction=0)


@pytest.mark.parametrize('time', [float('nan'), float('inf'), 0, -1.0])
def test_termination_time_that_is_not_a_finite_time_is_refused(time):
    """The termination time of a reactor is a finite number above zero, however large."""
    with pytest.raises(ValidationError, match='termination_time'):
        RMGReactor(type='gas batch constant T P', T=1000, P=1, termination_time=[time, 's'])
    assert RMGReactor(type='gas batch constant T P', T=1000, P=1, termination_time=[1e307, 's']).termination_time == (1e307, 's')


def test_rmg_reactors_schema():
    """Test creating an instance of RMGReactor"""
    rmg_reactor = RMGReactor(type='gas batch constant T P',
                             T=[800, 1750],
                             P=[1e0, 1e1],
                             termination_conversion={'ethane': 0.2},
                             termination_time=[5, 's'],
                             termination_rate_ratio=0.01,
                             conditions_per_iteration=12
                             )
    assert rmg_reactor.type == 'gas batch constant T P'
    assert rmg_reactor.T == [800, 1750]
    assert rmg_reactor.P == [1e0, 1e1]
    assert rmg_reactor.termination_conversion == {'ethane': 0.2}
    assert rmg_reactor.termination_time == (5, 's')
    assert rmg_reactor.termination_rate_ratio == 0.01
    assert rmg_reactor.conditions_per_iteration == 12

    # test 'micro-s' units in termination_time
    rmg_reactor = RMGReactor(type='gas batch constant T P',
                             T=[800, 1750],
                             P=[1e0, 1e1],
                             termination_conversion={'ethane': 0.2},
                             termination_time=[5, 'micro-s'],
                             termination_rate_ratio=0.01,
                             conditions_per_iteration=12
                             )
    assert rmg_reactor.termination_time == (0.005, 'ms')

    # test 'hrs' units in termination_time
    rmg_reactor = RMGReactor(type='gas batch constant T P',
                             T=[800, 1750],
                             P=[1e0, 1e1],
                             termination_conversion={'ethane': 0.2},
                             termination_time=(5, 'hrs'),
                             termination_rate_ratio=0.01,
                             conditions_per_iteration=12
                             )
    assert rmg_reactor.termination_time == (5, 'hours')

    with pytest.raises(ValidationError):
        # check that scalar T is constrained to > 0
        RMGSpecies(T=0)

    with pytest.raises(ValidationError):
        # check that elements in list T are constrained to > 0
        RMGSpecies(T=[0, 800])

    with pytest.raises(ValidationError):
        # check that scalar P is constrained to > 0
        RMGSpecies(P=0)

    with pytest.raises(ValidationError):
        # check that elements in list P is constrained to > 0
        RMGSpecies(P=[0, 800])

    with pytest.raises(ValidationError):
        # check that values for termination_conversion are constrained to > 0
        RMGSpecies(termination_conversion={'ethane': 0})

    with pytest.raises(ValidationError):
        # check that values for termination_conversion are constrained to < 1
        RMGSpecies(termination_conversion={'ethane': 1})

    with pytest.raises(ValidationError):
        # check wrong units for termination_time
        RMGSpecies(termination_time=[5, 'wrong'])

    with pytest.raises(ValidationError):
        # check that termination_time is constrained to > 0
        RMGSpecies(termination_time=[0, 's'])

    with pytest.raises(ValidationError):
        # check that termination_rate_ratio is constrained to > 0
        RMGSpecies(termination_rate_ratio=0)

    with pytest.raises(ValidationError):
        # check that termination_rate_ratio is constrained to < 1
        RMGSpecies(termination_rate_ratio=1)

    with pytest.raises(ValidationError):
        # check that conditions_per_iteration is constrained to > 0
        RMGSpecies(conditions_per_iteration=0)


@pytest.mark.parametrize('volume', [[1, 10], [1]])
def test_liquid_reactor_refuses_a_volume_range(volume):
    """A volume range of a liquid reactor should be refused, all of its points would be the same RMG run"""
    with pytest.raises(ValidationError, match='RMG takes the volume from the concentrations'):
        RMGReactor(type='liquid batch constant T V', T=300, V=volume)


def test_liquid_reactor_accepts_one_volume_or_none():
    """A liquid reactor may have one volume, or none"""
    assert RMGReactor(type='liquid batch constant T V', T=300, V=1).V == 1
    assert RMGReactor(type='liquid batch constant T V', T=300).V is None


def test_rmg_model_schema():
    """Test creating an instance of RMGModel"""
    rmg_model = RMGModel(core_tolerance=[0.05, 0.01],
                         atol=1e-16,
                         rtol=1e-8,
                         filter_reactions=False,
                         filter_threshold=1e8,
                         tolerance_interrupt_simulation=[0.05, 0.01],
                         min_core_size_for_prune=50,
                         min_species_exist_iterations_for_prune=2,
                         tolerance_keep_in_edge=0.02,
                         maximum_edge_species=1e6,
                         tolerance_thermo_keep_species_in_edge=100,
                         max_num_species=None,
                         tolerance_move_edge_reaction_to_core=None,
                         tolerance_move_edge_reaction_to_core_interrupt=None,
                         dynamics_time_scale=(0.0, 'sec'),
                         max_num_objs_per_iter=1,
                         terminate_at_max_objects=False,
                         ignore_overall_flux_criterion=None,
                         tolerance_branch_reaction_to_core=0.001,
                         branching_index=0.5,
                         branching_ratio_max=1
                         )
    assert rmg_model.core_tolerance == [0.05, 0.01]
    assert rmg_model.atol == 1e-16
    assert rmg_model.rtol == 1e-8
    assert rmg_model.filter_reactions is False
    assert rmg_model.filter_threshold == 1e8
    assert rmg_model.tolerance_interrupt_simulation == [0.05, 0.01]
    assert rmg_model.min_core_size_for_prune == 50
    assert rmg_model.min_species_exist_iterations_for_prune == 2
    assert rmg_model.tolerance_keep_in_edge == 0.02
    assert rmg_model.maximum_edge_species == 1e6
    assert rmg_model.tolerance_thermo_keep_species_in_edge == 100
    assert rmg_model.max_num_species is None
    assert rmg_model.tolerance_move_edge_reaction_to_core is None
    assert rmg_model.tolerance_move_edge_reaction_to_core_interrupt is None
    assert rmg_model.dynamics_time_scale == (0.0, 'sec')
    assert rmg_model.max_num_objs_per_iter == 1
    assert rmg_model.terminate_at_max_objects is False
    assert rmg_model.ignore_overall_flux_criterion is None
    assert rmg_model.tolerance_branch_reaction_to_core == 0.001
    assert rmg_model.branching_index == 0.5
    assert rmg_model.branching_ratio_max == 1

    with pytest.raises(ValidationError):
        # check that scalar core_tolerance is constrained to > 0
        RMGSpecies(core_tolerance=0)

    with pytest.raises(ValidationError):
        # check that scalar core_tolerance is constrained to < 1
        RMGSpecies(core_tolerance=1)

    with pytest.raises(ValidationError):
        # check that elements in list core_tolerance are constrained to > 0
        RMGSpecies(core_tolerance=[0, 0.01])

    with pytest.raises(ValidationError):
        # check that elements in list core_tolerance are constrained to < 1
        RMGSpecies(core_tolerance=[0.05, 1])

    with pytest.raises(ValidationError):
        # check that atol is constrained to > 0
        RMGSpecies(atol=0)

    with pytest.raises(ValidationError):
        # check that atol is constrained to < 1e-1
        RMGSpecies(atol=1)

    with pytest.raises(ValidationError):
        # check that rtol is constrained to > 0
        RMGSpecies(rtol=0)

    with pytest.raises(ValidationError):
        # check that rtol is constrained to < 1e-1
        RMGSpecies(rtol=1)

    with pytest.raises(ValidationError):
        # check that filter_threshold is constrained to > 0
        RMGSpecies(filter_threshold=0)

    with pytest.raises(ValidationError):
        # check that scalar tolerance_interrupt_simulation is constrained to > 0
        RMGSpecies(tolerance_interrupt_simulation=0)

    with pytest.raises(ValidationError):
        # check that elements in list tolerance_interrupt_simulation are constrained to > 0
        RMGSpecies(tolerance_interrupt_simulation=[0, 0.01])

    with pytest.raises(ValidationError):
        # check that min_core_size_for_prune is constrained to > 0
        RMGSpecies(min_core_size_for_prune=0)

    with pytest.raises(ValidationError):
        # check that min_species_exist_iterations_for_prune is constrained to > 0
        RMGSpecies(min_species_exist_iterations_for_prune=0)

    with pytest.raises(ValidationError):
        # check that tolerance_keep_in_edge is constrained to > 0
        RMGSpecies(tolerance_keep_in_edge=0)

    with pytest.raises(ValidationError):
        # check that maximum_edge_species is constrained to > 0
        RMGSpecies(maximum_edge_species=0)

    with pytest.raises(ValidationError):
        # check that tolerance_thermo_keep_species_in_edge is constrained to > 0
        RMGSpecies(tolerance_thermo_keep_species_in_edge=0)

    with pytest.raises(ValidationError):
        # check that max_num_species is constrained to > 0
        RMGSpecies(max_num_species=0)

    with pytest.raises(ValidationError):
        # check that tolerance_move_edge_reaction_to_core is constrained to > 0
        RMGSpecies(tolerance_move_edge_reaction_to_core=0)

    with pytest.raises(ValidationError):
        # check that tolerance_move_edge_reaction_to_core_interrupt is constrained to > 0
        RMGSpecies(tolerance_move_edge_reaction_to_core_interrupt=0)

    with pytest.raises(ValidationError):
        # check that max_num_objs_per_iter is constrained to > 0
        RMGSpecies(max_num_objs_per_iter=0)

    with pytest.raises(ValidationError):
        # check that tolerance_branch_reaction_to_core is constrained to > 0
        RMGSpecies(tolerance_branch_reaction_to_core=0)

    with pytest.raises(ValidationError):
        # check that branching_index is constrained to > 0
        RMGSpecies(branching_index=0)

    with pytest.raises(ValidationError):
        # check that branching_ratio_max is constrained to > 0
        RMGSpecies(branching_ratio_max=0)


def test_rmg_options_schema():
    """Test creating an instance of RMGOptions"""
    rmg_options = RMGOptions(seed_name='Seed',
                             save_edge=True,
                             save_html=False,
                             generate_seed_each_iteration=True,
                             save_seed_to_database=False,
                             units='si',
                             generate_plots=False,
                             save_simulation_profiles=False,
                             verbose_comments=False,
                             keep_irreversible=False,
                             trimolecular_product_reversible=True,
                             save_seed_modulus=-1
                             )
    assert rmg_options.seed_name == 'Seed'
    assert rmg_options.save_edge is True
    assert rmg_options.save_html is False
    assert rmg_options.generate_seed_each_iteration is True
    assert rmg_options.save_seed_to_database is False
    assert rmg_options.units == 'si'
    assert rmg_options.generate_plots is False
    assert rmg_options.save_simulation_profiles is False
    assert rmg_options.verbose_comments is False
    assert rmg_options.keep_irreversible is False
    assert rmg_options.trimolecular_product_reversible is True
    assert rmg_options.save_seed_modulus == -1

    with pytest.raises(ValidationError):
        # check that save_seed_modulus is constrained to > -1
        RMGOptions(save_seed_modulus=-2)


def test_rmg_pdep_schema():
    """Test creating an instance of RMGPDep"""
    rmg_pdep = RMGPDep(method='MSC',
                       max_grain_size=2,
                       max_number_of_grains=250,
                       T=[300, 2500, 10],
                       P=[0.01, 100, 10],
                       interpolation='Chebyshev',
                       T_basis_set=6,
                       P_basis_set=4,
                       max_atoms=16
                       )
    assert rmg_pdep.method == 'MSC'
    assert rmg_pdep.max_grain_size == 2
    assert rmg_pdep.max_number_of_grains == 250
    assert rmg_pdep.T == [300, 2500, 10]
    assert rmg_pdep.P == [0.01, 100, 10]
    assert rmg_pdep.interpolation == 'Chebyshev'
    assert rmg_pdep.T_basis_set == 6
    assert rmg_pdep.P_basis_set == 4
    assert rmg_pdep.max_atoms == 16

    with pytest.raises(ValidationError):
        # check that method has at least 2 characters
        RMGPDep(method='a')

    with pytest.raises(ValidationError):
        # check that method has at most 3 characters
        RMGPDep(method='abcd')

    with pytest.raises(ValidationError):
        # check that max_grain_size is constrained to > 0
        RMGPDep(max_grain_size=0)

    with pytest.raises(ValidationError):
        # check that max_number_of_grains is constrained to > 0
        RMGPDep(max_number_of_grains=0)

    with pytest.raises(ValidationError):
        # check that elements in list T are constrained to > 0
        RMGSpecies(T=[0, 0.01])

    with pytest.raises(ValidationError):
        # check that elements in list P are constrained to > 0
        RMGSpecies(P=[0, 0.01])

    with pytest.raises(ValidationError):
        # check that T_basis_set is constrained to > 0
        RMGPDep(T_basis_set=0)

    with pytest.raises(ValidationError):
        # check that P_basis_set is constrained to > 0
        RMGPDep(P_basis_set=0)

    with pytest.raises(ValidationError):
        # check that max_atoms is constrained to > 0
        RMGPDep(max_atoms=0)


def test_rmg_pdep_requires_an_unreactive_species():
    """
    An RMG input with a pdep block and no unreactive species dies deep inside RMG's network
    generation on ``assert len(bath_gas) > 0`` (rmgpy/rmg/pdep.py:857: the bath gas is every core
    species with ``not spec.reactive``) -- hours into a run, with an AssertionError that names
    nothing the user typed. The schema refuses it at input time instead, naming the fix.
    Originally proposed in PR #60.
    """
    input_dict = read_yaml_file(path=os.path.join(EXAMPLES_BASE_PATH, 'pressure_dependence', 'input.yml'))
    rmg_dict = input_dict['rmg']
    assert any(spec.get('reactive') is False for spec in rmg_dict['species']), \
        "fixture precondition: the pressure_dependence example must declare an inert (reactive: " \
        "false) species -- it enables pdep, so without one it would itself crash RMG's network " \
        "generation"

    # The example as shipped (with its inert species) validates.
    RMG(**rmg_dict)

    # The same input with every species reactive is refused, and the message says why and what to do.
    all_reactive = copy.deepcopy(rmg_dict)
    for spec in all_reactive['species']:
        spec.pop('reactive', None)
    with pytest.raises(ValidationError, match='reactive'):
        RMG(**all_reactive)

    # Without a pdep block, all-reactive species are fine: the rule is about pdep's bath gas
    # requirement, not a general demand for inerts.
    no_pdep = copy.deepcopy(all_reactive)
    del no_pdep['pdep']
    RMG(**no_pdep)


def test_rmg_species_constraints_schema():
    """Test creating an instance of RMGSpeciesConstraints"""
    rmg_pdep = RMGSpeciesConstraints(allowed=['input species', 'seed mechanisms', 'reaction libraries'],
                                     max_C_atoms=30,
                                     max_O_atoms=10,
                                     max_N_atoms=10,
                                     max_Si_atoms=10,
                                     max_S_atoms=10,
                                     max_heavy_atoms=10,
                                     max_radical_electrons=2,
                                     max_singlet_carbenes=1,
                                     max_carbene_radicals=0,
                                     allow_singlet_O2=True
                                     )
    assert rmg_pdep.allowed == ['input species', 'seed mechanisms', 'reaction libraries']
    assert rmg_pdep.max_C_atoms == 30
    assert rmg_pdep.max_O_atoms == 10
    assert rmg_pdep.max_N_atoms == 10
    assert rmg_pdep.max_Si_atoms == 10
    assert rmg_pdep.max_S_atoms == 10
    assert rmg_pdep.max_heavy_atoms == 10
    assert rmg_pdep.max_radical_electrons == 2
    assert rmg_pdep.max_singlet_carbenes == 1
    assert rmg_pdep.max_carbene_radicals == 0
    assert rmg_pdep.allow_singlet_O2 is True

    with pytest.raises(ValidationError):
        # check that max_C_atoms is constrained to >= 0
        RMGPDep(max_C_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_O_atoms is constrained to >= 0
        RMGPDep(max_O_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_N_atoms is constrained to >= 0
        RMGPDep(max_N_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_Si_atoms is constrained to >= 0
        RMGPDep(max_Si_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_S_atoms is constrained to >= 0
        RMGPDep(max_S_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_heavy_atoms is constrained to >= 0
        RMGPDep(max_heavy_atoms=-1)

    with pytest.raises(ValidationError):
        # check that max_radical_electrons is constrained to >= 0
        RMGPDep(max_radical_electrons=-1)

    with pytest.raises(ValidationError):
        # check that max_singlet_carbenes is constrained to >= 0
        RMGPDep(max_singlet_carbenes=-1)

    with pytest.raises(ValidationError):
        # check that max_carbene_radicals is constrained to >= 0
        RMGPDep(max_carbene_radicals=-1)


def test_qm_schema():
    """Test The QM schema"""
    qm = {'adapter': 'ARC', 'arc_specific_key': 'preserved'}
    qm = QM(**qm)
    assert qm.adapter == 'ARC'
    assert qm.species == qm.reactions == list()
    assert qm.arc_specific_key == 'preserved'
    assert not any(level in qm.model_dump() for level in
                   ('opt_level', 'freq_level', 'sp_level', 'irc_level', 'scan_level'))


def test_qm_level_validators_apply_to_the_main_input_path():
    """The main T3 QM path shares PES's level guardrails without becoming strict."""
    input_dict = read_yaml_file(path=os.path.join(EXAMPLES_BASE_PATH, 'pressure_dependence', 'input.yml'))
    levels = ('opt_level', 'freq_level', 'sp_level', 'irc_level', 'scan_level')
    qm = {key: value for key, value in input_dict['qm'].items() if key not in levels}  # This example gives two of them.
    qm.update(arc_specific_key='preserved', level_of_theory='b3lyp/6-31g(d,p)')

    with pytest.raises(ValidationError, match='undashed'):
        InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                  t3=input_dict['t3'], rmg=input_dict['rmg'], qm=dict(
                      qm, opt_level='wb97x-d/def2-tzvp'))

    valid = InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                      t3=input_dict['t3'], rmg=input_dict['rmg'], qm=qm)
    assert valid.qm.arc_specific_key == 'preserved'
    assert valid.qm.level_of_theory == 'b3lyp/6-31g(d,p)'
    assert not any(level in valid.qm.model_dump() for level in levels)

    orca_sp = InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                        t3=input_dict['t3'], rmg=input_dict['rmg'], qm=dict(
                            qm, sp_level='dlpno-ccsd(T)/def2-tzvp'))
    assert orca_sp.qm.sp_level == 'dlpno-ccsd(T)/def2-tzvp'

    with pytest.raises(ValidationError, match='undashed'):
        InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                  t3=input_dict['t3'], rmg=input_dict['rmg'], qm=dict(
                      qm, level_of_theory='wb97x-d/def2-tzvp'))

    with pytest.raises(ValidationError, match="'freq_level' must equal 'opt_level'"):
        InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                  t3=input_dict['t3'], rmg=input_dict['rmg'], qm=dict(
                      qm, opt_level='wb97xd/def2tzvp', freq_level='wb97xd/def2svp',
                      scan_level='wb97xd/def2svp'))


def test_genuine_dunning_levels_are_allowed_on_guarded_fields():
    """A genuine Dunning name keeps its dashes on fields the guard still validates."""
    input_dict = read_yaml_file(path=os.path.join(EXAMPLES_BASE_PATH, 'pressure_dependence', 'input.yml'))
    dunning = 'ccsd(t)-f12/cc-pvtz-f12'

    main = InputBase(project=input_dict['project'], project_directory=TEST_DATA_BASE_PATH,
                     t3=input_dict['t3'], rmg=input_dict['rmg'], qm=dict(
                         input_dict['qm'], opt_level=dunning, freq_level=dunning))
    assert main.qm.opt_level == dunning

    pes = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                        qm={'opt_level': dunning, 'freq_level': dunning,
                            'scan_level': dunning, 'irc_level': dunning})
    assert pes.qm.opt_level == dunning


class TestPESLoopConfig(object):
    """The standalone PES exploration loop's input schema."""

    def test_minimal_valid_config(self):
        """Only pes.network and pes.source are required; everything else has a default."""
        config = PESLoopConfig(pes={'network': '/abs/network1_1.py', 'source': ['HOCHO'],
                                'bath_gas': {'N2': 1.0}})
        assert config.pes.method == 'MSC'
        assert config.qm.opt_level == 'wb97xd/def2tzvp'
        assert config.termination.max_rounds == 5
        assert config.qm.scope == 'sensitive'

    def test_bimolecular_entry_channel_is_accepted(self):
        """An entry channel A + B, not just an isomer source. Arkane's explorer takes both."""
        config = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['HO', 'CHO'], 'bath_gas': {'N2': 1.0}})
        assert config.pes.source == ['HO', 'CHO']

    def test_three_source_species_refused(self):
        """Arkane's explorer accepts a unimolecular or bimolecular source and nothing more, so
        this is refused at validation rather than deep inside Arkane."""
        with pytest.raises(ValidationError, match='1 or 2'):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A', 'B', 'C'], 'bath_gas': {'N2': 1.0}})

    def test_zero_source_species_refused(self):
        with pytest.raises(ValidationError, match='1 or 2'):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': [], 'bath_gas': {'N2': 1.0}})

    def test_a_missing_bath_gas_is_refused(self):
        """There is no bath gas that is right by default. Left optional, a missing one surfaces
        only when PDepExplorerConfig refuses it -- inside run_pes_loop, after the project
        directory, the log file and round_0/ have already been created."""
        with pytest.raises(ValidationError, match='bath_gas'):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A']})

    def test_an_empty_bath_gas_is_refused(self):
        """An empty mapping passes the type check and is exactly as useless as a missing one."""
        with pytest.raises(ValidationError, match='non-empty'):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {}})

    def test_dashed_level_of_theory_refused(self):
        """A dashed level makes ARC miss the cached frequency scale factor and makes Gaussian
        reject the route line. Refuse it here rather than debug it on a cluster."""
        with pytest.raises(ValidationError, match='undashed'):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          qm={'opt_level': 'wb97x-d/def2-tzvp', 'freq_level': 'wb97x-d/def2-tzvp'})

    def test_dashed_sp_level_is_allowed(self):
        """Orca's dashed DLPNO single-point level is preserved on the PES path."""
        config = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                               qm={'sp_level': 'dlpno-ccsd(T)/def2-tzvp'})
        assert config.qm.sp_level == 'dlpno-ccsd(T)/def2-tzvp'

    def test_freq_level_must_equal_opt_level(self):
        """Frequencies must be evaluated at a real minimum of the same surface.

        ``scan_level`` is moved WITH ``freq_level`` deliberately: left at its default it disagrees
        with the mutated ``freq_level``, so the SCAN guard fires instead -- and that message
        contains the substring 'freq_level=', which satisfied a ``match='freq_level'`` even with
        the freq/opt guard deleted. Hence the exact phrase matched below.
        """
        with pytest.raises(ValidationError, match="'freq_level' must equal 'opt_level'"):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          qm={'opt_level': 'wb97xd/def2tzvp', 'freq_level': 'wb97xd/def2svp',
                              'scan_level': 'wb97xd/def2svp'})

    def test_scan_level_must_equal_freq_level(self):
        """So rotors project out correctly."""
        with pytest.raises(ValidationError, match="'scan_level' must equal 'freq_level'"):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          qm={'freq_level': 'wb97xd/def2tzvp', 'scan_level': 'wb97xd/def2svp'})

    def test_irc_level_must_equal_opt_level(self):
        """#10: irc must be evaluated at the same level as opt -- had zero coverage."""
        with pytest.raises(ValidationError, match="'irc_level' must equal 'opt_level'"):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          qm={'opt_level': 'wb97xd/def2tzvp', 'irc_level': 'wb97xd/def2svp'})

    def test_scope_must_be_all_or_sensitive(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}, qm={'scope': 'some'})

    def test_scope_all_is_accepted(self):
        config = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}, qm={'scope': 'all'})
        assert config.qm.scope == 'all'

    def test_max_rounds_must_be_positive(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          termination={'max_rounds': 0})

    def test_max_rounds_rejects_bool(self):
        """bool is a subclass of int, so without strict=True `max_rounds: true` silently means 1."""
        with pytest.raises(ValidationError):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}},
                          termination={'max_rounds': True})

    def test_timeout_is_required_to_be_positive(self):
        """Explorer runtime is unbounded; the timeout is load-bearing, not decorative."""
        with pytest.raises(ValidationError):
            PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}, 'timeout': -1})

    def test_rotors_and_irc_default_off(self):
        """Cost knobs, off by default, turned on per campaign."""
        config = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}})
        assert config.qm.rotors is False
        assert config.qm.irc is False

    def test_reuse_defaults_to_empty(self):
        config = PESLoopConfig(pes={'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}})
        assert config.reuse.from_t3_projects == []


class TestPESSelection(object):
    """What the caller asks the PES loop to compute: ``selection``, a list of labels or ``all``."""

    _PES = {'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}

    @pytest.mark.parametrize('selection', [
        'all', {'transition_states': ['TS2', 'TS1'], 'wells': ['[O]C=O(1)'], 'network': '/abs/labels.py'}])
    def test_selection_accepts_a_list_and_all(self, selection):
        config = PESLoopConfig(pes=self._PES, selection=selection)
        dumped = config.model_dump()
        assert dumped['selection'] == selection
        assert PESLoopConfig(**dumped).model_dump() == dumped

    def test_the_other_list_defaults_to_empty_and_a_repeated_label_counts_once(self):
        config = PESLoopConfig(pes=self._PES, selection={'transition_states': ['TS2', 'TS1', 'TS2']})
        assert config.selection.transition_states == ['TS2', 'TS1']
        assert config.selection.wells == []
        assert config.selection.network is None

    @pytest.mark.parametrize('kwargs, message', [
        ({'selection': {}}, 'names no entry'),
        ({'selection': {'transition_states': [], 'wells': []}}, 'names no entry'),
        ({'selection': {'transition_states': ['']}}, 'at least 1 character'),
        ({'selection': {'transition_state': ['TS1']}}, 'transition_state'),
        ({'selection': {'transition_states': ['TS1']}, 'qm': {'scope': 'sensitive'}}, 'replaces the scope'),
        ({'selection': 'all', 'qm': {'scope': 'sensitive'}}, 'replaces the scope'),
        ({'selection': 'all', 'qm': {'scope': 'distrust'}}, 'replaces the scope'),
        ({'selection': {'transition_states': ['TS1']}, 'qm': {'scope': 'all'}}, 'replaces the scope'),
        ({'qm': {'scope': None}}, 'needs a scope')])
    def test_selection_refuses_empty_unknown_and_conflicting(self, kwargs, message):
        with pytest.raises(ValidationError, match=message):
            PESLoopConfig(pes=self._PES, **kwargs)

    def test_scope_all_is_selection_all(self):
        """``all`` has one meaning, however it is spelled."""
        config = PESLoopConfig(pes=self._PES, qm={'scope': 'all'})
        assert config.selection == 'all'
        assert PESLoopConfig(pes=self._PES, selection='all', qm={'scope': 'all'}).selection == 'all'

    def test_no_selection_leaves_the_scope_alone(self):
        for scope in ('sensitive', 'distrust'):
            config = PESLoopConfig(pes=self._PES, qm={'scope': scope})
            assert config.selection is None
            assert config.qm.scope == scope


class TestPESQMSectionMinDeltaLnK(object):
    """qm.min_delta_ln_k mirrors t3.sensitivity.pdep_min_delta_ln_k: same default, same bounds."""

    def test_default_matches_t3s_in_run_floor(self):
        assert PESQMSection().min_delta_ln_k == 1e-3

    def test_bounds_are_exclusive(self):
        with pytest.raises(ValidationError):
            PESQMSection(min_delta_ln_k=0.0)
        with pytest.raises(ValidationError):
            PESQMSection(min_delta_ln_k=1.0)
        assert PESQMSection(min_delta_ln_k=1e-6).min_delta_ln_k == 1e-6


class TestPESSectionsForbidExtras(object):
    """``extra = "forbid"`` on PESLoopConfig alone only rejects an unknown TOP-LEVEL key --
    pydantic does not propagate a model's config into the nested models its fields declare. A typo
    inside a section was silently discarded and the run proceeded on the schema default, so a user
    who wrote ``qm.max_transition_state_per_round`` (singular) got 10 transition states per round
    and was never told their setting did nothing."""

    _PES = {'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}

    def test_the_singular_typo_that_motivated_this_is_refused(self):
        with pytest.raises(ValidationError, match='max_transition_state_per_round'):
            PESLoopConfig(pes=self._PES, qm={'max_transition_state_per_round': 3})

    def test_an_unknown_pes_key_is_refused(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes=dict(self._PES, bath_gass={'N2': 1.0}))

    def test_an_unknown_qm_key_is_refused(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes=self._PES, qm={'sp_levl': 'wb97xd/def2tzvp'})

    def test_an_unknown_termination_key_is_refused(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes=self._PES, termination={'max_round': 2})

    def test_an_unknown_reuse_key_is_refused(self):
        with pytest.raises(ValidationError):
            PESLoopConfig(pes=self._PES, reuse={'from_t3_project': ['/p']})

    def test_a_valid_config_is_still_accepted(self):
        """The refusal must not be so broad that a correct input file stops validating."""
        config = PESLoopConfig(pes=self._PES, qm={'max_transition_states_per_round': 3},
                               termination={'max_rounds': 2},
                               reuse={'from_t3_projects': ['/p']})
        assert config.qm.max_transition_states_per_round == 3


class TestPESTimeoutIsStrictAndFinite(object):
    """PDepExplorerConfig refuses a bool or a non-finite timeout explicitly -- but only from
    INSIDE run_pes_loop, after the CLI has created the project directory, the log file and
    round_0/. max_rounds already uses strict=True for exactly this reason."""

    _PES = {'network': '/abs/n.py', 'source': ['A'], 'bath_gas': {'N2': 1.0}}

    def test_true_is_not_a_one_second_budget(self):
        """bool is a subclass of int: ``timeout: true`` otherwise validates as 1.0, a one-second
        explorer budget that fails every network, arrived at by a typo."""
        with pytest.raises(ValidationError):
            PESSection(**dict(self._PES, timeout=True))

    def test_positive_infinity_is_refused(self):
        """+inf passes gt=0 and reinstates exactly the unbounded runtime this field bounds."""
        with pytest.raises(ValidationError):
            PESSection(**dict(self._PES, timeout=float('inf')))

    def test_nan_is_refused(self):
        with pytest.raises(ValidationError):
            PESSection(**dict(self._PES, timeout=float('nan')))

    def test_a_plain_yaml_integer_is_still_accepted(self):
        """``timeout: 3600`` is what a user actually writes; strictness must not refuse it."""
        assert PESSection(**dict(self._PES, timeout=3600)).timeout == 3600.0
