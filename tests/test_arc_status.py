#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_arc_status module
"""

import os

import pytest

from arc.common import save_yaml_file

from t3.utils import arc_status
from t3.utils.arc_status import read_arc_failure_causes, read_arc_thermo_marks


def arc_status_entry(job_types: dict, errors: str = '') -> dict:
    """Build one per-species entry in the shape ARC documents for ``output/status.yml``."""
    return {'job_types': job_types,
            'paths': {'geo': '', 'freq': '', 'sp': '', 'composite': ''},
            'conformers': '',
            'isomorphism': '',
            'convergence': False,
            'restart': '',
            'info': '',
            'warnings': '',
            'errors': errors,
            }


def test_absent_status_file(tmp_path):
    """Test that a missing status file maps every label to an unavailable cause"""
    path = os.path.join(tmp_path, 'status.yml')
    causes = read_arc_failure_causes(path=path, labels=['s1', 's2'])
    assert set(causes) == {'s1', 's2'}
    for cause in causes.values():
        assert cause.startswith('cause unavailable: ARC status file not found')


def test_unparseable_status_file(tmp_path):
    """Test that an unparseable status file maps every label to an unavailable cause"""
    path = os.path.join(tmp_path, 'status.yml')
    with open(path, 'w') as f:
        f.write('s1: {job_types: [unclosed\n  :::\n')
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'].startswith('cause unavailable: could not parse ARC status file')


def test_status_file_not_a_mapping(tmp_path):
    """Test that a status file whose top level is not a mapping is reported as unavailable"""
    path = os.path.join(tmp_path, 'status.yml')
    with open(path, 'w') as f:
        f.write('- just\n- a list\n')
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'].startswith('cause unavailable:')
    assert 'not a mapping' in causes['s1']


def test_label_missing_from_status_file(tmp_path):
    """Test that a label without an entry is reported as unavailable"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'other': arc_status_entry({'opt': True})})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'cause unavailable: no entry for s1 in ARC status file'


def test_incomplete_job_types_and_errors(tmp_path):
    """Test that incomplete job types and ARC's errors text are both reported"""
    path = os.path.join(tmp_path, 'status.yml')
    errors = 'Error: ESS troubleshooting attempts exhausted for s1 freq; '
    save_yaml_file(path=path, content={'s1': arc_status_entry({'opt': True, 'freq': False, 'sp': False,
                                                               'rotors': True}, errors=errors)})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'ARC errors: Error: ESS troubleshooting attempts exhausted for s1 freq; ' \
                           'incomplete job types: freq, sp'


def test_entry_with_nothing_recorded(tmp_path):
    """Test an entry with every job type complete and no error text"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': arc_status_entry({'opt': True, 'freq': True})})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'ARC recorded no incomplete job type and no error'


def test_entry_with_unexpected_types(tmp_path):
    """Test that wrong-typed fields inside an entry do not raise"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': {'job_types': ['opt'], 'errors': None}, 's2': 'text'})
    causes = read_arc_failure_causes(path=path, labels=['s1', 's2'])
    assert causes['s1'] == 'cause unavailable: errors and job_types not readable in ARC status file'
    assert causes['s2'] == 'cause unavailable: no entry for s2 in ARC status file'


def test_unreadable_errors_field_is_not_reported_as_no_error(tmp_path):
    """Test that an entry whose fields both have the wrong type is reported as unavailable"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': {'job_types': ['opt'], 'errors': ['SCF failed']}})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'cause unavailable: errors and job_types not readable in ARC status file'


def test_empty_entry_is_not_reported_as_no_error(tmp_path):
    """Test that an entry without any field is reported as unavailable"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': {}})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'cause unavailable: errors and job_types not readable in ARC status file'


def test_only_the_unreadable_field_is_named(tmp_path):
    """Test that a readable field with nothing to report is not named as unreadable"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': {'job_types': {'opt': True}, 'errors': None},
                                       's2': {'job_types': ['opt'], 'errors': ''}})
    causes = read_arc_failure_causes(path=path, labels=['s1', 's2'])
    assert causes['s1'] == 'cause unavailable: errors not readable in ARC status file'
    assert causes['s2'] == 'cause unavailable: job_types not readable in ARC status file'


def test_readable_errors_beside_unreadable_job_types(tmp_path):
    """Test that a readable error text is reported when the job types have the wrong type"""
    path = os.path.join(tmp_path, 'status.yml')
    save_yaml_file(path=path, content={'s1': {'job_types': ['opt'], 'errors': 'SCF failed'}})
    causes = read_arc_failure_causes(path=path, labels=['s1'])
    assert causes['s1'] == 'ARC errors: SCF failed'


def arc_output_record(label: str, **fields) -> dict:
    """Build one record of the ``species`` list of ARC's ``output/output.yml``, without a mark by default."""
    return {'label': label, 'aec_method_mismatch': None, 'conformer_verified': True, 'conformer_verified_cause': None,
            'conformer_change_pending': None, 'statmech_failure': None, **fields}


def test_thermo_marks_missing_file(tmp_path):
    """Test that a missing output file gives no mark and one line that names it"""
    path = os.path.join(tmp_path, 'output.yml')
    marks, thermo_failures, unread = read_arc_thermo_marks(path=path)
    assert marks == dict() and thermo_failures == dict()
    assert f'the file {path} was not found' in unread
    assert '\n' not in unread


@pytest.mark.parametrize('text, reason', [('species: [unclosed\n  :::\n', 'could not parse'),
                                          ('- just\n- a list\n', 'has no list of species'),
                                          ('', 'has no list of species'),
                                          ('species: {s1: {}}\n', 'has no list of species')])
def test_thermo_marks_unreadable_file(tmp_path, text, reason):
    """Test that a file that is no YAML, or has another shape, gives no mark and one line"""
    path = os.path.join(tmp_path, 'output.yml')
    with open(path, 'w') as f:
        f.write(text)
    marks, thermo_failures, unread = read_arc_thermo_marks(path=path)
    assert marks == dict() and thermo_failures == dict()
    assert reason in unread
    assert '\n' not in unread


def test_thermo_marks_malformed_record(tmp_path):
    """Test that a record that is no mapping, or has no label, is named and does not hide the other records"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': ['text', {'conformer_verified': False},
                                                   arc_output_record('s1', conformer_change_pending=2)]})
    marks, _, unread = read_arc_thermo_marks(path=path)
    assert marks == {'s1': 'a lower conformer was found and never judged'}
    assert '2 species record(s)' in unread


@pytest.mark.parametrize('mismatch', [True, 'gfn2 / cbs-qb3', ['gfn2'], {'other': 'keys'}])
def test_thermo_marks_mismatch_of_another_shape(tmp_path, mismatch):
    """Test that a mismatch that is not null and has an unknown shape is still a mark, and names the value"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': [arc_output_record('s1', aec_method_mismatch=mismatch)]})
    marks, _, unread = read_arc_thermo_marks(path=path)
    assert marks == {'s1': f'the energy and the atom energies are of two methods: {mismatch!r}'}
    assert unread is None


def test_thermo_marks_only_the_missing_fields_are_named(tmp_path):
    """Test that a missing field is named and is no mark, while a mark in a field that is there counts"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': [{'label': 's1', 'conformer_verified': False},
                                                   {'label': 's2', 'conformer_verified': None}]})
    marks, _, unread = read_arc_thermo_marks(path=path)
    assert marks == {'s1': 'a lower conformer is known and was not reached'}
    assert 'lack aec_method_mismatch, conformer_change_pending.' in unread


@pytest.mark.parametrize('step, expected', [('thermo', {'s1': 'ARC computed no thermo: Arkane failed'}),
                                            ('e0', dict()),
                                            ('kinetics', dict())])
def test_thermo_marks_failed_step(tmp_path, step, expected):
    """Test that only a failure of the thermo step is a cause, and that it is no mark"""
    path = os.path.join(tmp_path, 'output.yml')
    failure = {'step': step, 'cause': 'Arkane\n failed'}
    save_yaml_file(path=path, content={'species': [arc_output_record('s1', statmech_failure=failure)]})
    assert read_arc_thermo_marks(path=path) == (dict(), expected, None)


def test_thermo_marks_all_at_once(tmp_path):
    """Test that several marks of one species give one text, and that fields without a mark give none"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': [
        arc_output_record('s1', aec_method_mismatch={'sp_method': 'gfn2', 'aec_method': 'cbs-qb3'},
                          conformer_verified=False, conformer_verified_cause='conformer 3 failed',
                          conformer_change_pending=1),
        arc_output_record('s2', conformer_verified=None, conformer_change_pending=0)]})
    marks, thermo_failures, unread = read_arc_thermo_marks(path=path)
    assert marks == {'s1': 'the energy and the atom energies are of two methods: gfn2 and cbs-qb3; '
                           'a lower conformer is known and was not reached: conformer 3 failed; '
                           'a lower conformer was found and never judged'}
    assert thermo_failures == dict()
    assert unread is None


# The text is typed out, since a text taken from the module would follow every change of it.
NO_THERMO_NO_CAUSE = "ARC computed no thermo, cause unknown: ARC's log may name it"


@pytest.mark.parametrize('fields, expected', [
    pytest.param({'converged': True, 'thermo': None}, {'s1': NO_THERMO_NO_CAUSE}, id='no cause'),
    pytest.param({'converged': True, 'thermo': None, 'statmech_failure': {'step': 'thermo', 'cause': 'Arkane failed'}},
                 {'s1': 'ARC computed no thermo: Arkane failed'}, id='a cause'),
    pytest.param({'converged': True, 'thermo': None, 'statmech_failure': {'step': 'e0', 'cause': 'Arkane failed'}},
                 {'s1': NO_THERMO_NO_CAUSE}, id='a cause of another step'),
    pytest.param({'converged': False, 'thermo': None}, dict(), id='not converged'),
    pytest.param({'thermo': None}, dict(), id='convergence not said'),
    pytest.param({'converged': True, 'thermo': {'h298_kj_mol': 1.0}}, dict(), id='thermo with a value'),
    pytest.param({'converged': True}, dict(), id='thermo not said'),
])
def test_no_thermo_is_named(tmp_path, fields, expected):
    """Test that a species that converged and has a thermo of null is named, with the cause that ARC recorded, if any"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': [arc_output_record('s1', **fields)]})
    assert read_arc_thermo_marks(path=path) == (dict(), expected, None)


def test_no_thermo_is_named_in_a_record_without_the_marks(tmp_path):
    """Test the record of an older ARC, which writes neither the marks nor a cause"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'species': [{'label': 's1', 'converged': True, 'thermo': None}]})
    marks, thermo_failures, unread = read_arc_thermo_marks(path=path)
    assert marks == dict()
    assert thermo_failures == {'s1': NO_THERMO_NO_CAUSE}
    assert 'lack aec_method_mismatch, conformer_verified, conformer_change_pending.' in unread


def test_arc_verdict_rate_failures(tmp_path):
    """Test that only a reaction whose record says that it has no rate is named, also beside malformed records"""
    path = os.path.join(tmp_path, 'output.yml')
    save_yaml_file(path=path, content={'reactions': [{'label': 'A <=> B', 'kinetics': None},
                                                     {'label': 'A <=> C', 'kinetics': {'n': 1.0}},
                                                     {'label': 'A <=> D'}, {'kinetics': None}, 'text']})
    assert arc_status.read_arc_rate_failures(path=path) == {'A <=> B': 'ARC computed no rate'}


@pytest.mark.parametrize('text', [None, 'reactions: [unclosed\n  :::\n', '- just\n- a list\n', '', 'species: []\n',
                                  'reactions: {A: {}}\n'])
def test_arc_verdict_rate_failures_unreadable_file(tmp_path, text):
    """Test that a file that is missing, is no YAML, or has another shape names no reaction and does not raise"""
    path = os.path.join(tmp_path, 'output.yml')
    if text is not None:
        with open(path, 'w') as f:
            f.write(text)
    assert arc_status.read_arc_rate_failures(path=path) == dict()
