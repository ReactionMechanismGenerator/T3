#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_logger module
"""

import datetime
import os
import shutil

import arc

from t3.chem import T3Species, T3Status
from t3.common import TEST_DATA_BASE_PATH, t3_path
import t3.logger as logger


log_project_directory = os.path.join(TEST_DATA_BASE_PATH, 'log_file_testing_dir')


def init_logger(project: str = 'project_name',
                project_directory: str = log_project_directory,
                verbose: int | None = 10,
                t0: datetime.datetime | None = None,
                ) -> logger.Logger:
    """Initialize the logger"""
    if t0 is None:
        t0 = datetime.datetime.now()
    if not os.path.isdir(log_project_directory):
        os.mkdir(log_project_directory)
    return logger.Logger(project=project,
                         project_directory=project_directory,
                         verbose=verbose,
                         t0=t0,
                         )


def test_initialize_logger():
    """Test initializing the logger"""
    try:
        logger_object = init_logger()
        assert isinstance(logger_object, logger.Logger)
        assert logger_object.project == 'project_name'
        assert logger_object.project_directory == log_project_directory
        assert logger_object.verbose == 10
        assert isinstance(logger_object.t0, datetime.datetime)
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def log_messages(logger_object):
    """A helper function for logging dummy messages"""
    logger_object.log('message A')
    logger_object.log('message B', level='debug')
    logger_object.log('message C', level='info')
    logger_object.log('message D', level='warning')
    logger_object.log('message E', level='error')
    logger_object.log('message F', level='always')
    logger_object.log('not logging this line to file', level=None)


def test_log():
    """Test logging messages"""
    logger_object = init_logger(verbose=10)  # debug
    log_messages(logger_object)
    with open(os.path.join(log_project_directory, 't3.log')) as f:
        lines = f.readlines()
    for line in ['message A\n',
                 'message B\n',
                 'message C\n',
                 'WARNING: message D\n',
                 'ERROR: message E\n',
                 'message F\n',
                 ]:
        assert line in lines
    for line in ['not logging this line to file\n',
                 ]:
        assert line not in lines
    shutil.rmtree(log_project_directory, ignore_errors=True)

    logger_object = init_logger(verbose=20)  # info
    log_messages(logger_object)
    with open(os.path.join(log_project_directory, 't3.log')) as f:
        lines = f.readlines()
    for line in ['message A\n',
                 'message C\n',
                 'WARNING: message D\n',
                 'ERROR: message E\n',
                 'message F\n',
                 ]:
        print('*****', line)
        assert line in lines
    for line in ['message B\n',
                 'not logging this line to file\n',
                 ]:
        assert line not in lines
    shutil.rmtree(log_project_directory, ignore_errors=True)

    logger_object = init_logger(verbose=30)  # warning
    log_messages(logger_object)
    with open(os.path.join(log_project_directory, 't3.log')) as f:
        lines = f.readlines()
    for line in [
                 'WARNING: message D\n',
                 'ERROR: message E\n',
                 'message F\n',
                 ]:
        assert line in lines
    for line in ['message A\n',
                 'message B\n',
                 'message C\n',
                 'not logging this line to file\n',
                 ]:
        assert line not in lines
    shutil.rmtree(log_project_directory, ignore_errors=True)


def test_log_header(monkeypatch):
    """The header must report ARC's provenance in the ARC block and T3's in the T3 block.

    The provenance helpers are stubbed to return values keyed on the ``path`` they are called with,
    so the test pins that the ARC block is derived from the imported ARC's path (arc.__file__ and up)
    and the T3 block from T3's path, and that the two cannot be silently swapped. This holds
    regardless of the machine's checkout state, so it survives CI where ARC is a fresh clone.
    """
    arc_path = os.path.dirname(os.path.dirname(os.path.abspath(arc.__file__)))
    commit_by_path = {arc_path: ('arc_head_sha', 'arc_commit_date'),
                      t3_path: ('t3_head_sha', 't3_commit_date')}
    branch_by_path = {arc_path: 'arc_branch', t3_path: 't3_branch'}

    def fake_get_git_commit(path=None):
        return commit_by_path.get(path, ('', ''))

    def fake_get_git_branch(path=None):
        return branch_by_path.get(path, '')

    monkeypatch.setattr(logger, 'get_git_commit', fake_get_git_commit)
    monkeypatch.setattr(logger, 'get_git_branch', fake_get_git_branch)

    try:
        # Logger.__init__ writes the header, so the stubs above must already be in place.
        init_logger(verbose=10)
        with open(os.path.join(log_project_directory, 't3.log')) as f:
            content = f.read()
        # Both blocks are present, in order (T3 first, then ARC).
        assert 'The current git HEAD for T3 is:' in content
        assert 'The current git HEAD for ARC is:' in content
        t3_start = content.index('The current git HEAD for T3 is:')
        arc_start = content.index('The current git HEAD for ARC is:')
        block_end = content.index('Starting project', arc_start)
        t3_block = content[t3_start:arc_start]
        arc_block = content[arc_start:block_end]
        # Each block carries all three of its own fields and none of the other's. Asserting the
        # whole triple both ways is the point: checking only the SHAs would still pass a partial
        # mix-up that got the SHA right and the date or branch wrong.
        for field in ('t3_head_sha', 't3_commit_date', 't3_branch'):
            assert field in t3_block
            assert field not in arc_block
        for field in ('arc_head_sha', 'arc_commit_date', 'arc_branch'):
            assert field in arc_block
            assert field not in t3_block
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def test_log_header_survives_an_arc_without_a_file(monkeypatch):
    """A missing ``arc.__file__`` must degrade to a note, never abort the run.

    ARC imported as a namespace package has ``__file__`` set to None, and ``os.path.abspath(None)``
    raises a TypeError. Raising it from inside the header would kill a multi-hour run over a log
    line, so the header must fall through to its "could not determine" branch instead.
    """
    monkeypatch.setattr(logger.arc, '__file__', None)

    try:
        init_logger(verbose=10)
        with open(os.path.join(log_project_directory, 't3.log')) as f:
            content = f.read()
        assert 'Could not determine the git provenance of ARC' in content
        assert 'arc.__file__ is not set' in content
        # The run carried on: the header still reached its final line.
        assert 'Starting project' in content
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def test_log_max_time_reached():
    """Test logging reaching the maximum walltime"""
    try:
        logger_object = init_logger(verbose=30)  # warning
        logger_object.log_max_time_reached(max_time='01:00:00:00')
        with open(os.path.join(log_project_directory, 't3.log')) as f:
            lines = f.readlines()
        assert 'Terminating T3 due to time limit.\n' in lines
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def capture_log(monkeypatch, logger_object) -> list[str]:
    """Replace ``logger_object.log`` with a recorder and return the list it appends messages to."""
    messages = list()
    monkeypatch.setattr(logger_object, 'log', lambda message, level='info': messages.append(message))
    return messages


def unconverged_species(key: int, status: T3Status, created_at_iteration: int | None = 1) -> T3Species:
    """Build a minimal T3Species with a given key, status and creation iteration."""
    return T3Species(label=f's{key}', qm_label=f's{key}', smiles='C', t3_index=key, t3_status=status,
                     created_at_iteration=created_at_iteration, reasons=['SA observable'])


def test_log_unconverged_reports_each_status(monkeypatch):
    """Test that FAILED, PENDING and SKIPPED entries each print their own status"""
    try:
        logger_object = init_logger()
        messages = capture_log(monkeypatch, logger_object)
        species_dict = {0: unconverged_species(0, T3Status.FAILED),
                        1: unconverged_species(1, T3Status.PENDING),
                        2: unconverged_species(2, T3Status.SKIPPED)}
        logger_object.log_unconverged_species_and_reactions(species_keys=[0, 1, 2],
                                                            species_dict=species_dict,
                                                            reaction_keys=list(),
                                                            reaction_dict=dict(),
                                                            iteration=3)
        lines = {line.split(':')[0]: line for line in messages if line[:1].isdigit()}
        assert 'status: Failed' in lines['0']
        assert 'status: Pending' in lines['1']
        assert 'status: Skipped' in lines['2']
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def test_log_unconverged_names_reporting_and_creation_iteration(monkeypatch):
    """Test that the reported iteration and the creation iteration are printed with distinct labels"""
    try:
        logger_object = init_logger()
        messages = capture_log(monkeypatch, logger_object)
        logger_object.log_unconverged_species_and_reactions(species_keys=[0],
                                                            species_dict={0: unconverged_species(0, T3Status.FAILED)},
                                                            reaction_keys=list(),
                                                            reaction_dict=dict(),
                                                            iteration=3)
        assert '\nThe following species did not converge in iteration 3:' in messages
        species_line = [line for line in messages if line.startswith('0: ')][0]
        assert 'created at iteration 1' in species_line
        assert 'iteration 3' not in species_line
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def test_log_unconverged_labels_reasons_as_selection(monkeypatch):
    """Test that the species' reasons print as the selection reason, not as a failure reason"""
    try:
        logger_object = init_logger()
        messages = capture_log(monkeypatch, logger_object)
        logger_object.log_unconverged_species_and_reactions(species_keys=[0],
                                                            species_dict={0: unconverged_species(0, T3Status.FAILED)},
                                                            reaction_keys=list(),
                                                            reaction_dict=dict(),
                                                            iteration=3)
        species_line = [line for line in messages if line.startswith('0: ')][0]
        assert "selected for QM because: ['SA observable']" in species_line
        assert 'reasons:' not in species_line
    finally:
        shutil.rmtree(log_project_directory, ignore_errors=True)


def teardown_module():
    """Safety net: remove the log project dir even if a test failed mid-run."""
    shutil.rmtree(log_project_directory, ignore_errors=True)
