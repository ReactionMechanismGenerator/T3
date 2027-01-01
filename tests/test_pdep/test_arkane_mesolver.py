#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_pdep test_arkane_mesolver module

Tests the concrete ``ArkaneMESolverAdapter``. The Arkane subprocess itself is never invoked:
``t3.pdep.mesolver.arkane.run_arkane_job`` is monkeypatched with a fake that copies one of the
``tests/data/pdep_me/`` fixtures into place as ``output.py``, mirroring the
``monkeypatch``/``tmp_path`` idiom used in
``tests/test_runners/test_rmg_runner.py::TestRunArkaneJob``.

Fixtures live under ``tests/data/pdep_me/`` and ``tests/data/pdep_network/``; the latter is a
``t3.paths['PDep SA']``/``t3.paths['RMG PDep']`` target elsewhere in the suite and gets
``shutil.rmtree``'d in teardown by other tests (see e.g. ``tests/test_main.py``), so nothing is
ever written INTO those directories here -- only read from. All adapter output is written under
``tmp_path``.
"""

import ast
import os
import shlex
import shutil

import pytest

from t3.common import TEST_DATA_BASE_PATH
from t3.pdep.mesolver.arkane import ArkaneMESolverAdapter
from t3.pdep.mesolver.factory import _registered_mesolver_adapters, mesolver_factory
from t3.utils.writer import METHOD_MAP
from tests.test_pdep.test_me_success import (CONDA_RUN_FAILURE,
                                             CONDA_RUN_FAILURE_REASON,
                                             QUOTED_TRACEBACK_LINES,
                                             TOOL_STDERR_LINES,
                                             TRACEBACK_LINES,
                                             UNDECODABLE_STDERR,
                                             RecordingLogger)

PDEP_ME_DIR = os.path.join(TEST_DATA_BASE_PATH, 'pdep_me')
SUCCESS_OUTPUT = os.path.join(PDEP_ME_DIR, 'success', 'output.py')
SOFT_FAILURE_CSE_OUTPUT = os.path.join(PDEP_ME_DIR, 'soft_failure_cse', 'output.py')

NETWORK_FIXTURE = os.path.join(TEST_DATA_BASE_PATH, 'pdep_network', 'iteration_1', 'RMG', 'pdep',
                               'network1_1.py')
# Networks with the output that a real Arkane wrote for them. The overlapping one has a channel that is a source and
# a product channel at once. Its whole output is no good solve either: the last entry, from that channel to itself,
# has no coefficients.
NETWORK4_1 = os.path.join(os.path.dirname(NETWORK_FIXTURE), 'network4_1.py')
NETWORK4_1_OUTPUT = os.path.join(PDEP_ME_DIR, 'success_multi', 'output.py')
OVERLAPPING_NETWORK = os.path.join(PDEP_ME_DIR, 'overlapping_channels', 'input.py')
OVERLAPPING_OUTPUT = os.path.join(PDEP_ME_DIR, 'overlapping_channels', 'output.py')


def _fake_run_arkane_job_writing(fixture_output_path):
    """
    Build a fake ``run_arkane_job`` that reports success and copies ``fixture_output_path`` into
    ``output_directory`` as ``output.py``, WITHOUT writing any ``stderr.log`` -- reproducing the
    empirically-observed soft-failure case: exit 0, empty stderr, broken payload.
    """
    def _fake(input_file, output_directory, plot=False, logger=None, required_artifact='output.py', timeout=None):
        os.makedirs(output_directory, exist_ok=True)
        shutil.copyfile(fixture_output_path, os.path.join(output_directory, 'output.py'))
        return True
    return _fake


class TestArkaneMESolverAdapterRegistration(object):

    def test_registered_under_arkane(self):
        """ArkaneMESolverAdapter is registered under the 'Arkane' key."""
        assert _registered_mesolver_adapters['Arkane'] is ArkaneMESolverAdapter

    def test_factory_returns_arkane_adapter_instance(self, tmp_path):
        """mesolver_factory(me_solver='Arkane', ...) returns an ArkaneMESolverAdapter instance."""
        output_directory = str(tmp_path / 'out')
        adapter = mesolver_factory(me_solver='Arkane',
                                   network_path=NETWORK_FIXTURE,
                                   output_directory=output_directory,
                                   method='CSE',
                                   )
        assert isinstance(adapter, ArkaneMESolverAdapter)

    def test_supports_ilt_complement_is_true(self):
        """Arkane does not require every network node to be QM-computed."""
        assert ArkaneMESolverAdapter.supports_ilt_complement is True

    def test_factory_allow_ilt_complement_true_succeeds_for_arkane(self, tmp_path):
        """allow_ilt_complement=True is accepted for the Arkane adapter (unlike MESS/Mesmer)."""
        output_directory = str(tmp_path / 'out')
        adapter = mesolver_factory(me_solver='Arkane',
                                   network_path=NETWORK_FIXTURE,
                                   output_directory=output_directory,
                                   method='CSE',
                                   allow_ilt_complement=True,
                                   )
        assert isinstance(adapter, ArkaneMESolverAdapter)
        assert adapter.allow_ilt_complement is True


class TestArkaneMESolverAdapterSetUp(object):

    @pytest.mark.parametrize('shorthand', ['CSE', 'RS', 'MSC'])
    def test_set_up_writes_correct_method_and_no_sensitivity_directive(self, tmp_path, shorthand):
        """set_up() writes the Arkane method string via METHOD_MAP and never injects sensitivity_conditions."""
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method=shorthand,
                                        )
        input_file_path = os.path.join(output_directory, 'input.py')
        assert os.path.isfile(input_file_path)
        with open(input_file_path, 'r') as f:
            content = f.read()
        assert f"method = '{METHOD_MAP[shorthand]}'" in content
        assert 'sensitivity_conditions' not in content
        assert adapter.isomer_labels == ('C1rad(2)',)

    def test_invalid_method_raises_value_error_naming_valid_keys(self, tmp_path):
        """An invalid method raises ValueError naming the valid METHOD_MAP keys."""
        output_directory = str(tmp_path / 'out')
        with pytest.raises(ValueError) as excinfo:
            ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                 output_directory=output_directory,
                                 method='not-a-real-method',
                                 )
        message = str(excinfo.value)
        for key in ('CSE', 'RS', 'MSC'):
            assert key in message


class TestArkaneMESolverAdapterSolve(object):

    def _make_adapter(self, tmp_path):
        output_directory = str(tmp_path / 'out')
        return ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                     output_directory=output_directory,
                                     method='CSE',
                                     )

    def test_solve_returns_true_for_success_fixture(self, tmp_path, monkeypatch):
        """solve() returns True when the run leaves the SUCCESS fixture's content as output.py."""
        adapter = self._make_adapter(tmp_path)
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SUCCESS_OUTPUT))
        assert adapter.solve() is True
        assert adapter.me_success_result.succeeded is True

    def test_stale_stderr_log_does_not_poison_next_run(self, tmp_path, monkeypatch):
        """A stderr.log left behind by a previous failed run must not fail a subsequent good solve.

        Regression this guards: solve() reads ``<output_directory>/stderr.log`` after the run. A
        failed run leaves one behind; if the next run in the same directory writes a clean
        output.py and produces no new stderr, the adapter used to read the OLD stderr.log and
        fail a good solve. The stale file must be deleted before invoking the run, mirroring the
        delete-then-require handling of the artifact itself in run_arkane_job().
        """
        adapter = self._make_adapter(tmp_path)
        stale_stderr_path = os.path.join(adapter.output_directory, 'stderr.log')
        with open(stale_stderr_path, 'w') as f:
            f.write('Traceback (most recent call last):\nrmgpy.exceptions.NetworkError: boom\n')
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SUCCESS_OUTPUT))
        assert adapter.solve() is True
        assert adapter.me_success_result.succeeded is True
        assert not os.path.isfile(stale_stderr_path), \
            'The stale stderr.log should have been deleted before the run was invoked.'

    def test_solve_returns_false_for_soft_failure_cse_fixture(self, tmp_path, monkeypatch):
        """
        The most important test in this module.

        The fake run reports success (return True) and writes NO stderr.log, exactly reproducing
        the empirically-observed Arkane soft failure: exit 0, empty stderr, a syntactically
        perfect pdepreaction(...) block whose Chebyshev coefficients are all None. If solve()
        trusted the subprocess's own report of success, this would return True and silently hand
        back broken kinetics. It must return False.
        """
        adapter = self._make_adapter(tmp_path)
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SOFT_FAILURE_CSE_OUTPUT))
        assert adapter.solve() is False
        assert adapter.me_success_result.succeeded is False
        assert adapter.me_success_result.reasons


class TestArkaneMESolverAdapterStderr(object):
    """A Python traceback and conda's report of a failed command fail a solve; other text is told to the user."""

    @staticmethod
    def _solve(tmp_path, monkeypatch, stderr_lines, fixture_output_path=SUCCESS_OUTPUT):
        """Solve with a fake run that reports success; return the verdict, the adapter and its logger."""
        write_output = _fake_run_arkane_job_writing(fixture_output_path)

        def _fake(input_file, output_directory, **kwargs):
            job_ran = write_output(input_file, output_directory, **kwargs)
            if stderr_lines:
                with open(os.path.join(output_directory, 'stderr.log'), 'w') as f:
                    f.write('\n'.join(stderr_lines) + '\n')
            return job_ran

        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job', _fake)
        logger = RecordingLogger()
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=str(tmp_path / 'out'),
                                        method='CSE',
                                        logger=logger,
                                        )
        succeeded = adapter.solve()
        return succeeded, adapter, logger

    @pytest.mark.parametrize('stderr_lines',
                             [TOOL_STDERR_LINES, QUOTED_TRACEBACK_LINES, ['NetworkError: boom']],
                             ids=['tools', 'quoted_traceback', 'error_line'])
    def test_stderr_text_beside_a_good_run_is_a_warning(self, tmp_path, monkeypatch, stderr_lines):
        """The solve is good, and one warning holds the folder of the run and the whole text."""
        succeeded, adapter, logger = self._solve(tmp_path, monkeypatch, stderr_lines)
        assert succeeded is True, adapter.me_success_result.reasons
        assert adapter.me_success_result.reasons == tuple()
        assert len(logger.warnings) == 1, logger.warnings
        assert '\n'.join(stderr_lines) in logger.warnings[0]
        assert adapter.output_directory in logger.warnings[0]

    def test_stderr_traceback_fails_a_run_with_a_valid_output(self, tmp_path, monkeypatch):
        succeeded, adapter, logger = self._solve(tmp_path, monkeypatch, TOOL_STDERR_LINES + TRACEBACK_LINES)
        assert succeeded is False
        assert len(adapter.me_success_result.reasons) == 1, adapter.me_success_result.reasons
        assert TRACEBACK_LINES[-1] in adapter.me_success_result.reasons[0]
        assert logger.warnings == list()

    def test_stderr_line_that_is_ignored_gives_no_warning(self, tmp_path, monkeypatch):
        succeeded, adapter, logger = self._solve(tmp_path, monkeypatch, TOOL_STDERR_LINES[:1])
        assert succeeded is True, adapter.me_success_result.reasons
        assert logger.warnings == list()

    def test_stderr_text_joins_the_reasons_of_another_failure(self, tmp_path, monkeypatch):
        """Coefficients that are all None fail the solve; the text is a second reason and no warning."""
        succeeded, adapter, logger = self._solve(tmp_path, monkeypatch, TOOL_STDERR_LINES,
                                                 fixture_output_path=SOFT_FAILURE_CSE_OUTPUT)
        reasons = adapter.me_success_result.reasons
        assert succeeded is False
        assert len(reasons) == 2, reasons
        assert any('non-finite' in reason for reason in reasons), reasons
        assert any('PackageNotInstalledError' in reason for reason in reasons), reasons
        assert logger.warnings == list()

    @pytest.mark.parametrize('stderr_lines', [None, TOOL_STDERR_LINES], ids=['empty', 'tools'])
    def test_stderr_text_does_not_excuse_an_unreadable_output(self, tmp_path, monkeypatch, stderr_lines):
        broken_output_path = str(tmp_path / 'broken_output.py')
        with open(broken_output_path, 'w') as f:
            f.write('pdepreaction(reactants=[')
        succeeded, _, logger = self._solve(tmp_path, monkeypatch, stderr_lines,
                                           fixture_output_path=broken_output_path)
        assert succeeded is False
        assert logger.warnings == list()

    @pytest.mark.parametrize('stderr_lines', [[CONDA_RUN_FAILURE], TOOL_STDERR_LINES + [CONDA_RUN_FAILURE]],
                             ids=['alone', 'after_tools'])
    def test_died_run_reported_by_conda_fails_a_run_with_a_valid_output(self, tmp_path, monkeypatch, stderr_lines):
        """The command may have died after it wrote a valid file. One reason says so in words, another has the text."""
        succeeded, adapter, logger = self._solve(tmp_path, monkeypatch, stderr_lines)
        reasons = adapter.me_success_result.reasons
        assert succeeded is False
        assert len(reasons) == 2, reasons
        assert reasons[0] == CONDA_RUN_FAILURE_REASON
        assert CONDA_RUN_FAILURE in reasons[1]
        assert logger.warnings == list()

    @staticmethod
    def _solve_with_a_command_that_dies(tmp_path, monkeypatch, stderr_text):
        """
        Solve through T3's own runner and ARC's own ``run_arkane()``. Only the command that ARC builds is another
        one: it writes a valid ``output.py`` and the text, and exits with 137. ARC's redirections are kept.
        """
        def _command(py_args, cwd=None, env_vars=None, suffix=''):
            script = (f'cp {shlex.quote(SUCCESS_OUTPUT)} output.py; '
                      f'printf %s {shlex.quote(stderr_text)} >&2; '
                      f'exit 137')
            return '\n'.join(['set -euo pipefail',
                              f'cd {shlex.quote(cwd)}',
                              f'bash -c {shlex.quote(script)}{suffix}'])

        monkeypatch.setattr('arc.statmech.arkane.rmg_env_command', _command)
        logger = RecordingLogger()
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=str(tmp_path / 'out'),
                                        method='CSE',
                                        logger=logger,
                                        )
        succeeded = adapter.solve()
        return succeeded, adapter, logger

    def test_died_run_through_the_real_runner_fails_if_conda_reports_it(self, tmp_path, monkeypatch):
        succeeded, adapter, logger = self._solve_with_a_command_that_dies(tmp_path, monkeypatch, CONDA_RUN_FAILURE)
        reasons = adapter.me_success_result.reasons
        assert succeeded is False
        assert len(reasons) == 2, reasons
        assert reasons[0] == CONDA_RUN_FAILURE_REASON
        assert CONDA_RUN_FAILURE in reasons[1]
        assert logger.warnings == list()

    def test_died_run_that_nothing_reports_still_passes(self, tmp_path, monkeypatch):
        """
        A known limit, not a wish: ARC does not pass on the exit status, so T3 does not know that this command died.
        Turn the first assertion around once T3 gets the exit status.
        """
        succeeded, adapter, logger = self._solve_with_a_command_that_dies(tmp_path, monkeypatch, '')
        assert succeeded is True, adapter.me_success_result.reasons
        assert os.path.getsize(os.path.join(adapter.output_directory, 'stderr.log')) == 0
        assert logger.warnings == list()

    def test_undecodable_stderr_beside_a_good_run_is_a_warning(self, tmp_path, monkeypatch):
        """Bytes in stderr.log that are no valid text raise no error; the rest of the text is told."""
        write_output = _fake_run_arkane_job_writing(SUCCESS_OUTPUT)

        def _fake(input_file, output_directory, **kwargs):
            job_ran = write_output(input_file, output_directory, **kwargs)
            with open(os.path.join(output_directory, 'stderr.log'), 'wb') as f:
                f.write(UNDECODABLE_STDERR)
            return job_ran

        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job', _fake)
        logger = RecordingLogger()
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=str(tmp_path / 'out'),
                                        method='CSE',
                                        logger=logger,
                                        )
        succeeded = adapter.solve()
        assert succeeded is True, adapter.me_success_result.reasons
        assert len(logger.warnings) == 1, logger.warnings
        assert 'Fontconfig error: ' in logger.warnings[0]
        assert ' No writable cache directories' in logger.warnings[0]


class TestArkaneMESolverAdapterExpectedReactions(object):
    """
    Tests for the ``expected_reactions`` completeness check.

    Arkane writes output.py entry by entry, so a run that ends early can leave a file in which each
    entry is in order and the rest is missing. Only the number of entries tells. The adapter takes
    that number from the network, unless the caller gives a number or a set of pairs.
    """

    @staticmethod
    def _solve(tmp_path, monkeypatch, network_path, output_path, entries=None, **kwargs):
        """
        Solve with a fake run that reports success and leaves ``output_path``, whole or cut after that many
        whole ``pdepreaction(...)`` entries, as output.py; return the verdict and the adapter.
        """
        if entries is not None:
            with open(output_path, 'r') as f:
                text = f.read()
            ends = [node.end_lineno for node in ast.parse(text).body
                    if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call)
                    and node.value.func.id == 'pdepreaction']
            assert len(ends) > entries
            output_path = str(tmp_path / 'cut_output.py')
            with open(output_path, 'w') as f:
                f.write('\n'.join(text.splitlines()[:ends[entries - 1]]) + '\n')
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job', _fake_run_arkane_job_writing(output_path))
        adapter = ArkaneMESolverAdapter(network_path=network_path,
                                        output_directory=str(tmp_path / 'out'),
                                        method='MSC',
                                        **kwargs)
        succeeded = adapter.solve()
        return succeeded, adapter

    def test_solve_returns_false_when_expected_reactions_not_met(self, tmp_path, monkeypatch):
        """solve() returns False when the output has fewer pdepreactions than expected.

        The SUCCESS fixture contains exactly one pdepreaction; expecting two must fail the
        solve even though the single entry present is perfectly finite.
        """
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method='CSE',
                                        expected_reactions=2,
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SUCCESS_OUTPUT))
        assert adapter.solve() is False
        assert any('Expected 2' in reason for reason in adapter.me_success_result.reasons)

    def test_solve_returns_true_when_expected_reactions_met(self, tmp_path, monkeypatch):
        """solve() returns True when the output meets the expected pdepreaction count."""
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method='CSE',
                                        expected_reactions=1,
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SUCCESS_OUTPUT))
        assert adapter.solve() is True

    def test_factory_passes_expected_reactions_through(self, tmp_path):
        """mesolver_factory() plumbs expected_reactions through to the adapter."""
        output_directory = str(tmp_path / 'out')
        adapter = mesolver_factory(me_solver='Arkane',
                                   network_path=NETWORK_FIXTURE,
                                   output_directory=output_directory,
                                   method='CSE',
                                   expected_reactions=3,
                                   )
        assert adapter.expected_reactions == 3

    @pytest.mark.parametrize('network_path, output_path, entries, implied',
                             [(NETWORK4_1, NETWORK4_1_OUTPUT, 1, 12),
                              (NETWORK4_1, NETWORK4_1_OUTPUT, 11, 12),
                              (OVERLAPPING_NETWORK, OVERLAPPING_OUTPUT, 14, 15)],
                             ids=['1_of_12', '11_of_12', '14_of_15'])
    def test_net_reactions_cut_output_fails_the_solve(self, tmp_path, monkeypatch, network_path, output_path,
                                                      entries, implied):
        """Each entry that is there is in order, so the number of entries is the one reason."""
        succeeded, adapter = self._solve(tmp_path, monkeypatch, network_path, output_path, entries=entries)
        assert succeeded is False
        assert adapter.me_success_result.reasons == (
            f'Expected {implied} pdepreaction(...) entries, found {entries}.',)
        with pytest.raises(RuntimeError):
            adapter.get_k_tp()

    @pytest.mark.parametrize('network_path, output_path, implied',
                             [(NETWORK_FIXTURE, SUCCESS_OUTPUT, 1), (NETWORK4_1, NETWORK4_1_OUTPUT, 12)],
                             ids=['1', '12'])
    def test_net_reactions_whole_output_is_a_good_solve(self, tmp_path, monkeypatch, network_path, output_path,
                                                        implied):
        succeeded, adapter = self._solve(tmp_path, monkeypatch, network_path, output_path)
        assert succeeded is True, adapter.me_success_result.reasons
        assert len(adapter.get_k_tp()) == implied

    def test_net_reactions_too_many_entries_fail_the_solve(self, tmp_path, monkeypatch):
        """The output of a larger network."""
        succeeded, adapter = self._solve(tmp_path, monkeypatch, NETWORK_FIXTURE, NETWORK4_1_OUTPUT)
        assert succeeded is False
        assert adapter.me_success_result.reasons == ('Expected 1 pdepreaction(...) entries, found 12.',)

    def test_net_reactions_given_count_wins_over_the_network(self, tmp_path, monkeypatch):
        succeeded, adapter = self._solve(tmp_path, monkeypatch, NETWORK4_1, NETWORK4_1_OUTPUT, entries=5,
                                         expected_reactions=5)
        assert succeeded is True, adapter.me_success_result.reasons
        succeeded, adapter = self._solve(tmp_path, monkeypatch, NETWORK4_1, NETWORK4_1_OUTPUT, expected_reactions=5)
        assert succeeded is False
        assert adapter.me_success_result.reasons == ('Expected 5 pdepreaction(...) entries, found 12.',)

    def test_net_reactions_given_set_wins_over_the_network(self, tmp_path, monkeypatch):
        pair = (('H(34)', 'C4ene(26)'), ('C4rad(5)',))
        succeeded, adapter = self._solve(tmp_path, monkeypatch, NETWORK4_1, NETWORK4_1_OUTPUT, entries=5,
                                         expected_reactions={pair})
        assert succeeded is True, adapter.me_success_result.reasons

    @pytest.mark.parametrize('given', [0, set()], ids=['zero', 'empty_set'])
    def test_net_reactions_given_value_that_is_falsy_is_kept(self, tmp_path, given):
        """Only a caller that gives nothing gets the count of the network."""
        adapter = mesolver_factory(me_solver='Arkane',
                                   network_path=NETWORK4_1,
                                   output_directory=str(tmp_path / 'out'),
                                   method='MSC',
                                   expected_reactions=given,
                                   )
        assert adapter.expected_reactions == given

    def test_net_reactions_factory_default_counts_by_the_network(self, tmp_path):
        adapter = mesolver_factory(me_solver='Arkane',
                                   network_path=NETWORK4_1,
                                   output_directory=str(tmp_path / 'out'),
                                   method='MSC',
                                   )
        assert adapter.expected_reactions == 12

    def test_net_reactions_network_that_cannot_be_counted_is_refused(self, tmp_path):
        """The adapter is not made, so no run is spent. A given count needs no parsing, and there is no error."""
        with open(NETWORK_FIXTURE, 'r') as f:
            text = f.read()
        assert text.count('    bathGas = {') == 1
        network_path = str(tmp_path / 'network.py')
        with open(network_path, 'w') as f:
            f.write(text.replace('    bathGas = {', '    products = SOME_NAME,\n    bathGas = {'))
        arguments = {'network_path': network_path, 'output_directory': str(tmp_path / 'out'), 'method': 'MSC'}
        with pytest.raises(ValueError, match='products'):
            ArkaneMESolverAdapter(**arguments)
        adapter = ArkaneMESolverAdapter(expected_reactions=1, **arguments)
        assert adapter.expected_reactions == 1


class TestArkaneMESolverAdapterGetKTP(object):

    def test_get_k_tp_raises_before_solve(self, tmp_path):
        """get_k_tp() raises RuntimeError before solve() has been called."""
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method='CSE',
                                        )
        with pytest.raises(RuntimeError):
            adapter.get_k_tp()

    def test_get_k_tp_raises_after_failed_solve(self, tmp_path, monkeypatch):
        """get_k_tp() raises RuntimeError after a failed solve(), never returning broken kinetics silently."""
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method='CSE',
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SOFT_FAILURE_CSE_OUTPUT))
        assert adapter.solve() is False
        with pytest.raises(RuntimeError):
            adapter.get_k_tp()

    def test_get_k_tp_returns_reactions_after_successful_solve(self, tmp_path, monkeypatch):
        """get_k_tp() returns the parsed reactions after a successful solve()."""
        output_directory = str(tmp_path / 'out')
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=output_directory,
                                        method='CSE',
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job',
                            _fake_run_arkane_job_writing(SUCCESS_OUTPUT))
        assert adapter.solve() is True
        reactions = adapter.get_k_tp()
        assert len(reactions) > 0


class TestArkaneMESolverAdapterTimeout(object):

    @staticmethod
    def _recording_fake(calls):
        """Build a fake ``run_arkane_job`` that records its keyword arguments and writes the SUCCESS fixture."""
        def _fake(input_file, output_directory, logger=None, **kwargs):
            calls.append(kwargs)
            shutil.copyfile(SUCCESS_OUTPUT, os.path.join(output_directory, 'output.py'))
            return True
        return _fake

    def test_solve_forwards_the_timeout(self, tmp_path, monkeypatch):
        """The adapter's timeout reaches run_arkane_job."""
        calls = []
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=str(tmp_path / 'out'),
                                        method='CSE',
                                        timeout=120.0,
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job', self._recording_fake(calls))
        assert adapter.solve() is True
        assert calls[0]['timeout'] == 120.0

    def test_solve_default_timeout_is_none(self, tmp_path, monkeypatch):
        """Without a timeout, run_arkane_job receives timeout=None."""
        calls = []
        adapter = ArkaneMESolverAdapter(network_path=NETWORK_FIXTURE,
                                        output_directory=str(tmp_path / 'out'),
                                        method='CSE',
                                        )
        monkeypatch.setattr('t3.pdep.mesolver.arkane.run_arkane_job', self._recording_fake(calls))
        assert adapter.solve() is True
        assert calls[0].get('timeout') is None
