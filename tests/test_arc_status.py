#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_arc_status module
"""

import os

from arc.common import save_yaml_file

from t3.utils.arc_status import read_arc_failure_causes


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
