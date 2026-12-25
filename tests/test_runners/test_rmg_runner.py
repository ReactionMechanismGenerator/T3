#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_rmg_runner module
"""

import contextlib
import logging
import os
import shutil
import signal
import subprocess
import sys
import time

import pytest

from t3.common import TEST_DATA_BASE_PATH, EXAMPLES_BASE_PATH
from t3.runners import rmg_runner
from t3.runners.rmg_runner import (_kill_process_group,
                                   rmg_job_converged,
                                   run_arkane_job,
                                   run_rmg_incore,
                                   write_submit_script)


class TestWriteSubmitScript(object):

    def test_minimal_write_submit_script(self):
        """
        Test the write_submit_script() function with minimal input.
        write_submit_script params are set as their default values
        This test will create a job.sh file in the project directory path and the assertion will check if the file exists
        and matches the expected file
        """
        project_directory_path = os.path.join(EXAMPLES_BASE_PATH, "minimal")

        write_submit_script(project_directory_path,
                            cpus=None,
                            memory=None,
                            verbose=None,
                            max_iterations=None,
                            t3_project_name=None)

        expected = f"""#!/bin/bash -l

#PBS -N None_RMG
#PBS -q zeus_long_q
#PBS -l walltime=168:00:00
#PBS -l select=1:ncpus=16
#PBS -o out.txt
#PBS -e err.txt

PBS_O_WORKDIR={project_directory_path}
cd $PBS_O_WORKDIR

conda activate rmg_env

touch initial_time

rmg.py -n 16 input.pyNone

touch final_time

"""

        assert os.path.isfile(os.path.join(project_directory_path, "submit.sh"))
        with open(os.path.join(project_directory_path, "submit.sh"), "r") as f:
            content = f.read()
        assert content == expected

    def test_minimal_project_name_included(self):
        """Test that thew minimal project name is included in the PBS submit script."""
        project_directory_path = os.path.join(EXAMPLES_BASE_PATH, "minimal")
        t3_proj_name = "T3_test_name"
        write_submit_script(project_directory_path,
                            cpus=None,
                            memory=None,
                            verbose=None,
                            max_iterations=None,
                            t3_project_name=t3_proj_name)
        expected_submit = f"""#!/bin/bash -l

#PBS -N {t3_proj_name}_RMG
#PBS -q zeus_long_q
#PBS -l walltime=168:00:00
#PBS -l select=1:ncpus=16
#PBS -o out.txt
#PBS -e err.txt

PBS_O_WORKDIR={project_directory_path}
cd $PBS_O_WORKDIR

conda activate rmg_env

touch initial_time

rmg.py -n 16 input.pyNone

touch final_time

"""

        assert os.path.isfile(os.path.join(project_directory_path, "submit.sh"))
        with open(os.path.join(project_directory_path, "submit.sh"), "r") as f:
            content_submit = f.read()
        assert content_submit == expected_submit

    def test_minimal_parameters_set(self):
        """Test creating a submit script for the minimal example."""
        project_directory_path = os.path.join(EXAMPLES_BASE_PATH, "minimal")

        # To be edited by user if required:
        t3_proj_name = "T3_test_name"
        cpus = 8
        max_iter = "-m 100"
        mem = 16000  # in MB
        #########################################
        write_submit_script(project_directory_path,
                            cpus=cpus,
                            memory=mem,  # in MB
                            verbose="-v 20",
                            max_iterations=max_iter,
                            t3_project_name=t3_proj_name)

        expected_submit = f"""#!/bin/bash -l

#PBS -N T3_test_name_RMG
#PBS -q zeus_long_q
#PBS -l walltime=168:00:00
#PBS -l select=1:ncpus=8
#PBS -o out.txt
#PBS -e err.txt

PBS_O_WORKDIR={project_directory_path}
cd $PBS_O_WORKDIR

conda activate rmg_env

touch initial_time

rmg.py -n 8 input.py-m 100

touch final_time

"""
        assert os.path.isfile(os.path.join(project_directory_path, "submit.sh"))

        with open(os.path.join(project_directory_path, "submit.sh"), "r") as submit_file:
            content_submit = submit_file.read()
        assert content_submit == expected_submit

    def test_write_submit_script_refuses_with_no_local_cluster(self, monkeypatch):
        """With no local cluster software (SUBMIT_FILENAME == ''), write_submit_script must refuse
        with a clear error naming the real condition, rather than joining an empty filename onto the
        project directory and opening the directory itself (the historical IsADirectoryError)."""
        project_directory_path = os.path.join(EXAMPLES_BASE_PATH, "minimal")
        monkeypatch.setattr(rmg_runner, "SUBMIT_FILENAME", "")
        with pytest.raises(ValueError, match="no local cluster software is configured"):
            write_submit_script(project_directory_path,
                                cpus=None,
                                memory=None,
                                verbose=None,
                                max_iterations=None,
                                t3_project_name=None)

    def test_rmg_job_converged(self):
        """Test correctly identifying whether an RMG job converged ot not, and if not which error was received."""
        rmg_folder_1 = os.path.join(TEST_DATA_BASE_PATH, 'rmg_convergence', '1_frag_error')
        converged, error = rmg_job_converged(project_directory=rmg_folder_1)
        assert not converged
        assert error == "AttributeError: 'Fragment' object has no attribute 'count_internal_rotors'"

        rmg_folder_2 = os.path.join(TEST_DATA_BASE_PATH, 'rmg_convergence', '2_converged')
        converged, error = rmg_job_converged(project_directory=rmg_folder_2)
        assert converged
        assert error is None


class TestRMGJobConvergedNewestRun(object):
    """
    Test that ``rmg_job_converged()`` judges only the newest run recorded in ``RMG.log``.
    """

    COMPLETED_RUN = ('RMG execution initiated at Sat Nov  7 08:02:19 2026\n'
                     'Loading transport library...\n'
                     'MODEL GENERATION COMPLETED\n'
                     '\n'
                     'RMG execution terminated at Sat Nov  7 09:10:42 2026\n')
    DEAD_RUN = ('RMG execution initiated at Sat Nov  7 10:00:00 2026\n'
                'Loading transport library...\n')

    def test_banner_of_an_earlier_run_does_not_count(self, tmp_path):
        """A completed run followed by an appended short run that died is not converged, and its error is read."""
        log_path = tmp_path / 'RMG.log'
        log_path.write_text(self.COMPLETED_RUN)
        assert rmg_job_converged(project_directory=str(tmp_path)) == (True, None)
        with open(log_path, 'a') as f:
            f.write(self.DEAD_RUN)
        (tmp_path / 'err.txt').write_text('ValueError: Error in the new run\n')
        assert rmg_job_converged(project_directory=str(tmp_path)) == (False, 'ValueError: Error in the new run')

    @pytest.mark.parametrize('content', ['', DEAD_RUN], ids=['empty', 'short'])
    def test_empty_or_short_log_is_not_converged(self, tmp_path, content):
        """A log with fewer than 10 lines, or none, is not converged and raises nothing."""
        (tmp_path / 'RMG.log').write_text(content)
        assert rmg_job_converged(project_directory=str(tmp_path)) == (False, None)

    @pytest.mark.parametrize('content', [DEAD_RUN + COMPLETED_RUN,
                                         COMPLETED_RUN + 'Saving...\n' * 20,
                                         'MODEL GENERATION COMPLETED\n'],
                             ids=['newest-of-two', 'far-from-the-end', 'no-initiated-line'])
    def test_banner_of_the_newest_run_counts(self, tmp_path, content):
        """The banner counts anywhere in the newest run; a log with no "initiated" line is one run."""
        (tmp_path / 'RMG.log').write_text(content)
        assert rmg_job_converged(project_directory=str(tmp_path)) == (True, None)


class TestQueueTemplateStartsInstalledRMG(object):
    """Test that the queue template starts RMG by the command the ``rmg`` conda package installs."""

    @staticmethod
    def _render(project_directory):
        """Write the submit script as a queued run does; return its content and its one RMG line."""
        write_submit_script(project_directory, cpus=8, max_iterations=' -m 100', t3_project_name='T3_test_name')
        with open(os.path.join(project_directory, rmg_runner.SUBMIT_FILENAME)) as f:
            content = f.read()
        rmg_lines = [line for line in content.splitlines() if ' input.py' in line]
        assert len(rmg_lines) == 1, f'expected one RMG line, got {rmg_lines}'
        return content, rmg_lines[0]

    def test_template_uses_the_package_command(self, tmp_path):
        """The RMG line is the package's command, and no source checkout is named."""
        content, rmg_line = self._render(str(tmp_path))
        assert 'rmgpy_path' not in content
        assert 'RMG-Py' not in content
        assert '/rmg.py' not in content
        assert rmg_line == 'rmg.py -n 8 input.py -m 100'

    def test_template_command_exists_in_rmg_env(self, tmp_path):
        """The command the template starts is an executable in the ``bin`` folder of rmg_env."""
        env_name = 'rmg_env'
        # T3's in-core launcher finds the environment, by name.
        launcher = rmg_runner._rmg_env_shell_script(str(tmp_path), 'printenv CONDA_PREFIX')
        process = subprocess.run(launcher.replace('run -n rmg_env ', f'run -n {env_name} '), shell=True,
                                 executable='/bin/bash', capture_output=True, text=True, timeout=300)
        prefix = process.stdout.strip().splitlines()[-1] if process.stdout.strip() else ''
        if process.returncode != 0 or not os.path.isdir(prefix):
            pytest.skip(f'the conda environment {env_name} was not found')
        content, rmg_line = self._render(str(tmp_path))
        assert f'conda activate {env_name}\n' in content
        command = rmg_line.split(' -n ')[0]
        command_path = os.path.join(prefix, 'bin', command)
        assert os.path.isfile(command_path) and os.access(command_path, os.X_OK), \
            f'{command!r} is not an executable in {os.path.join(prefix, "bin")}'


class TestRunArkaneJob(object):
    """
    Test the run_arkane_job() success gate: it must require that
    ``sensitivity/sa_coefficients.yml`` both exists and was (re)written by the current run,
    not merely that some ``.yml`` file is sitting in ``sensitivity/`` (which could be stale
    output left over from a previous run).
    """

    @staticmethod
    def _write_input_file(tmp_path):
        input_file = tmp_path / 'input.py'
        input_file.write_text("# minimal Arkane input\n")
        return str(input_file)

    def test_fresh_sa_coefficients_file_returns_true(self, tmp_path, monkeypatch):
        """A sensitivity/sa_coefficients.yml written during this run -> True."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')

        def fake_run_arkane(statmech_dir):
            sensitivity_dir = os.path.join(statmech_dir, 'sensitivity')
            os.makedirs(sensitivity_dir, exist_ok=True)
            with open(os.path.join(sensitivity_dir, 'sa_coefficients.yml'), 'w') as f:
                f.write('some: data\n')

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        result = run_arkane_job(input_file=input_file, output_directory=output_directory)
        assert bool(result) is True
        assert result.timed_out is False

    def test_no_sa_coefficients_file_returns_false(self, tmp_path, monkeypatch):
        """Arkane runs without error but never writes sa_coefficients.yml -> False."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')

        def fake_run_arkane(statmech_dir):
            pass  # writes nothing

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        result = run_arkane_job(input_file=input_file, output_directory=output_directory)
        assert bool(result) is False
        assert result.timed_out is False
        assert 'did not produce' in result.reason

    def test_stale_pre_existing_sa_coefficients_file_returns_false(self, tmp_path, monkeypatch):
        """A pre-existing sa_coefficients.yml from a previous run, not rewritten -> deleted, False.

        run_arkane_job() deletes any pre-existing sa_coefficients.yml before invoking Arkane (rather
        than comparing mtimes, which is racy), so a stale file must be gone afterwards, and the job
        must report failure since Arkane never recreated it.
        """
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        sensitivity_dir = os.path.join(output_directory, 'sensitivity')
        os.makedirs(sensitivity_dir, exist_ok=True)
        stale_path = os.path.join(sensitivity_dir, 'sa_coefficients.yml')
        with open(stale_path, 'w') as f:
            f.write('stale: data\n')
        stale_time = time.time() - 3600
        os.utime(stale_path, (stale_time, stale_time))

        def fake_run_arkane(statmech_dir):
            pass  # does not rewrite sa_coefficients.yml

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        assert bool(run_arkane_job(input_file=input_file, output_directory=output_directory)) is False
        assert not os.path.isfile(stale_path), \
            'The stale sa_coefficients.yml should have been deleted before Arkane was invoked.'

    def test_traversal_required_artifact_raises_value_error(self, tmp_path, monkeypatch):
        """A required_artifact that escapes output_directory via '..' raises ValueError.

        Regression this guards: run_arkane_job() deletes the joined artifact path before running
        Arkane, so a traversal value like '../important.yml' used to DELETE a file outside the
        job directory. The path must be confined to output_directory, and the file outside must
        survive untouched.
        """
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        outside_file = tmp_path / 'important.yml'
        outside_file.write_text('precious: data\n')

        def fake_run_arkane(statmech_dir):
            pass  # must never be reached

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        traversal_artifact = os.path.join('..', 'important.yml')
        with pytest.raises(ValueError) as excinfo:
            run_arkane_job(input_file=input_file,
                           output_directory=output_directory,
                           required_artifact=traversal_artifact)
        assert 'important.yml' in str(excinfo.value)
        assert outside_file.is_file(), \
            'The file outside output_directory must not be deleted by a traversal required_artifact.'

    def test_absolute_required_artifact_raises_value_error(self, tmp_path, monkeypatch):
        """An absolute required_artifact is rejected outright with a ValueError naming it.

        Regression this guards: os.path.join(output_directory, <absolute path>) silently discards
        output_directory entirely, so an absolute value pointed the delete-then-require gate at an
        arbitrary filesystem location.
        """
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        absolute_target = tmp_path / 'elsewhere.yml'
        absolute_target.write_text('precious: data\n')

        def fake_run_arkane(statmech_dir):
            pass  # must never be reached

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        with pytest.raises(ValueError) as excinfo:
            run_arkane_job(input_file=input_file,
                           output_directory=output_directory,
                           required_artifact=str(absolute_target))
        assert 'elsewhere.yml' in str(excinfo.value)
        assert absolute_target.is_file(), \
            'The absolute-path target must not be deleted by run_arkane_job().'

    def test_relative_required_artifact_delete_then_require_preserved(self, tmp_path, monkeypatch):
        """A normal relative required_artifact keeps the delete-then-require semantics.

        A stale copy of the artifact is deleted before the run; when Arkane rewrites it the job
        succeeds, and when Arkane does not, the job fails and the stale copy is gone.
        """
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        os.makedirs(output_directory, exist_ok=True)
        artifact_path = os.path.join(output_directory, 'output.py')
        with open(artifact_path, 'w') as f:
            f.write('# stale artifact from a previous run\n')

        def fake_run_arkane_rewriting(statmech_dir):
            with open(os.path.join(statmech_dir, 'output.py'), 'w') as f:
                f.write('# fresh artifact\n')

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane_rewriting)
        assert bool(run_arkane_job(input_file=input_file,
                                   output_directory=output_directory,
                                   required_artifact='output.py')) is True

        with open(artifact_path, 'w') as f:
            f.write('# stale artifact from a previous run\n')

        def fake_run_arkane_writing_nothing(statmech_dir):
            pass

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane_writing_nothing)
        assert bool(run_arkane_job(input_file=input_file,
                                   output_directory=output_directory,
                                   required_artifact='output.py')) is False
        assert not os.path.isfile(artifact_path), \
            'The stale artifact should have been deleted before Arkane was invoked.'

    def test_differently_named_yml_present_returns_false(self, tmp_path, monkeypatch):
        """Some other .yml file in sensitivity/, but no sa_coefficients.yml -> False."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')

        def fake_run_arkane(statmech_dir):
            sensitivity_dir = os.path.join(statmech_dir, 'sensitivity')
            os.makedirs(sensitivity_dir, exist_ok=True)
            with open(os.path.join(sensitivity_dir, 'output.yml'), 'w') as f:
                f.write('some: other data\n')

        monkeypatch.setattr('arc.statmech.arkane.run_arkane', fake_run_arkane)
        assert bool(run_arkane_job(input_file=input_file, output_directory=output_directory)) is False


class TestRunArkaneJobTimeout(object):
    """
    Test run_arkane_job()'s ``timeout`` path: with a deadline, Arkane runs in a separate process
    session that can actually be KILLED (in-process ARC calls cannot be; the subprocess ARC spawns
    exposes no timeout and no PID -- see the design note in run_arkane_job's docstring), and a
    deadline overrun surfaces as a falsy, ``timed_out`` result with a reason -- never as an
    exception, which would destroy the run record the caller is building.
    """

    @staticmethod
    def _write_input_file(tmp_path):
        input_file = tmp_path / 'input.py'
        input_file.write_text("# minimal Arkane input\n")
        return str(input_file)

    def test_overrunning_the_deadline_reports_timed_out_and_kills_the_process(self, tmp_path, monkeypatch):
        """A run overrunning ``timeout`` is killed (whole process group), reaped, and reported as a
        falsy result with ``timed_out`` set and the deadline named in the reason."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        spawned = {}

        def fake_spawn(output_directory):
            proc = subprocess.Popen(['bash', '-c', 'sleep 60'], start_new_session=True)
            spawned['proc'] = proc
            return proc

        monkeypatch.setattr('t3.runners.rmg_runner._spawn_arkane_subprocess', fake_spawn)
        result = run_arkane_job(input_file=input_file, output_directory=output_directory, timeout=0.2)

        assert bool(result) is False
        assert result.timed_out is True
        assert '0.2' in result.reason and 'timed out' in result.reason
        assert spawned['proc'].poll() is not None, \
            'The overrunning process must be dead and reaped, not abandoned to keep writing into ' \
            'a run directory already declared failed.'

    def test_finishing_within_the_deadline_succeeds(self, tmp_path, monkeypatch):
        """A run that writes the required artifact and exits before ``timeout`` reports success --
        the timeout guards the run, it must not fail a run that met it."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')

        def fake_spawn(output_directory):
            artifact_dir = os.path.join(output_directory, 'sensitivity')
            return subprocess.Popen(
                ['bash', '-c', f'mkdir -p "{artifact_dir}" && echo "some: data" > '
                               f'"{os.path.join(artifact_dir, "sa_coefficients.yml")}"'],
                start_new_session=True)

        monkeypatch.setattr('t3.runners.rmg_runner._spawn_arkane_subprocess', fake_spawn)
        result = run_arkane_job(input_file=input_file, output_directory=output_directory, timeout=30)

        assert bool(result) is True
        assert result.timed_out is False

    def test_nonzero_exit_within_the_deadline_reports_failure(self, tmp_path, monkeypatch):
        """A subprocess that dies (nonzero exit) before the deadline is a plain failure, mirroring
        the in-process path's exception handling -- and is NOT labelled a timeout."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')

        def fake_spawn(output_directory):
            return subprocess.Popen(['bash', '-c', 'exit 3'], start_new_session=True)

        monkeypatch.setattr('t3.runners.rmg_runner._spawn_arkane_subprocess', fake_spawn)
        result = run_arkane_job(input_file=input_file, output_directory=output_directory, timeout=30)

        assert bool(result) is False
        assert result.timed_out is False
        assert '3' in result.reason

    @pytest.mark.parametrize('bad_timeout', [0, -5, float('inf'), float('nan'), True, '60'])
    def test_invalid_timeout_is_refused(self, tmp_path, bad_timeout):
        """A timeout that is not a positive finite number is an argument error, refused before any
        side effect (no artifact deletion, no spawn)."""
        input_file = self._write_input_file(tmp_path)
        output_directory = str(tmp_path / 'output')
        with pytest.raises(ValueError, match='timeout'):
            run_arkane_job(input_file=input_file, output_directory=output_directory, timeout=bad_timeout)


def teardown_module():
    """teardown any state that was previously setup with a setup_module method."""
    file_paths = [os.path.join(EXAMPLES_BASE_PATH, 'minimal', 'submit.sh')]
    for file_path in file_paths:
        if os.path.isfile(file_path):
            os.remove(file_path)


def _pid_is_alive(pid: int) -> bool:
    """Whether a process with the given PID currently exists.

    Args:
        pid (int): The PID to check.

    Returns:
        bool: Whether the process exists.
    """
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        # The process exists but is not signalable by this user. That is alive, not dead --
        # reporting it dead here would let _wait_for_death() succeed against a running process,
        # which is the one way these tests could pass while the bug they guard is present.
        pass
    return True


def _wait_for_death(pid: int, timeout: float = 20.0) -> bool:
    """Wait for a PID to disappear.

    Args:
        pid (int): The PID to wait for.
        timeout (float, optional): Max seconds to wait.

    Returns:
        bool: Whether the process is gone.
    """
    deadline = time.time() + timeout
    while time.time() < deadline:
        if not _pid_is_alive(pid):
            return True
        time.sleep(0.1)
    return not _pid_is_alive(pid)


def _wait_for_pid_file(pid_file: str, timeout: float = 20.0) -> int:
    """Wait for a spawned grandchild to write its PID to a file, and return that PID.

    Args:
        pid_file (str): The path of the file the grandchild writes its PID into.
        timeout (float, optional): Max seconds to wait.

    Returns:
        int: The grandchild PID.
    """
    deadline = time.time() + timeout
    while time.time() < deadline:
        if os.path.isfile(pid_file):
            with open(pid_file) as f:
                content = f.read().strip()
            if content.isdigit():
                return int(content)
        time.sleep(0.05)
    raise AssertionError(f'The grandchild process never wrote its PID to {pid_file}')


# A shell one-liner that backgrounds a long-lived grandchild, records its PID, and then blocks.
# This mimics the RMG incore command shape (bash -> micromamba run -> python -> tee), where the
# process that must be killed is not the direct child of the runner.
_GRANDCHILD_SCRIPT = 'sleep 600 & echo $! > "{pid_file}"; wait'


# In the command line of every process of the tests below, so that a leftover can be found.
_STUBBORN_MARKER = 't3-kill-group-test'

# Ignores SIGTERM, and records its PID only after it does.
_STUBBORN_CODE = ('import os, signal, sys, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); '
                  'f = open(sys.argv[1], "w"); f.write(str(os.getpid())); f.close(); time.sleep(600)')

# A wrapper that ends on SIGTERM, with a child in its process group that ignores SIGTERM.
_STUBBORN_CHILD_SCRIPT = f"'{sys.executable}' -c '{_STUBBORN_CODE}' '{{pid_file}}' {_STUBBORN_MARKER} & wait"

# Needs 1 s to end after SIGTERM, and writes its second file as its last act.
_SLOW_CODE = ('import os, signal, sys, time; signal.pthread_sigmask(signal.SIG_BLOCK, [signal.SIGTERM]); '
              'f = open(sys.argv[1], "w"); f.write(str(os.getpid())); f.close(); '
              'signal.sigwait([signal.SIGTERM]); time.sleep(1); '
              'f = open(sys.argv[2], "w"); f.write("done"); f.close()')

# A wrapper that ends on SIGTERM, with a child in its process group that ends in good order after it.
_SLOW_CHILD_SCRIPT = (f"'{sys.executable}' -c '{_SLOW_CODE}' '{{pid_file}}' '{{last_act_file}}' "
                      f"{_STUBBORN_MARKER} & wait")


def _wait_for_group_end(pgid: int, timeout: float = 5.0) -> bool:
    """Wait for a process group to have no member left.

    Args:
        pgid (int): The process group id to wait for.
        timeout (float, optional): Max seconds to wait.

    Returns:
        bool: Whether the group is empty.
    """
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if not rmg_runner._process_group_is_alive(pgid):
            return True
        time.sleep(0.05)
    return not rmg_runner._process_group_is_alive(pgid)


def _list_group(pgid: int) -> str:
    """The process list of a process group, for the test output.

    Args:
        pgid (int): The process group id to list.

    Returns:
        str: One line per member, below a header line.
    """
    lines = subprocess.run(['ps', '-ww', '-eo', 'pgid,pid,ppid,stat,args'],
                           capture_output=True, text=True).stdout.splitlines()
    return '\n'.join(lines[:1] + [line for line in lines[1:] if line.split()[0] == str(pgid)])


def _record_group_signals() -> list[tuple[float, int, int]]:
    """Record every later ``os.killpg()`` call of this Python process, without replacing the function.

    An audit hook cannot be removed, so it stays, and does nothing else, until the test run ends.

    Returns:
        list[tuple[float, int, int]]: Filled as calls are made: the monotonic time, the group id, the signal.
    """
    calls = []

    def hook(event: str, args: tuple) -> None:
        if event == 'os.killpg':
            calls.append((time.monotonic(), *args))

    sys.addaudithook(hook)
    return calls


def _end_group(process: subprocess.Popen) -> None:
    """Kill what is left of a test's own process group, and reap its leader.

    Args:
        process (subprocess.Popen): The group leader.
    """
    with contextlib.suppress(ProcessLookupError):
        os.killpg(process.pid, signal.SIGKILL)
    process.wait()


@pytest.mark.skipif(os.name != 'posix' or shutil.which('bash') is None,
                    reason='needs POSIX process groups, signals and bash')
class TestKillProcessGroup(object):
    """Test that a timed-out RMG run is killed rather than orphaned."""

    def test_kill_process_group_kills_the_grandchild(self, tmp_path):
        """The whole process group dies, not just the direct child.

        Killing only the direct child (the old ``subprocess.run`` behavior) leaves the real RMG
        process running, which is what showed up in CI logs as
        ``Terminate orphan process: pid (20994) (python3.14)``.
        """
        pid_file = str(tmp_path / 'grandchild.pid')
        process = subprocess.Popen(_GRANDCHILD_SCRIPT.format(pid_file=pid_file),
                                   shell=True, executable='/bin/bash', start_new_session=True)
        try:
            grandchild_pid = _wait_for_pid_file(pid_file)
            assert _pid_is_alive(grandchild_pid)
            _kill_process_group(process)
            assert _wait_for_death(process.pid), 'the direct child survived'
            assert _wait_for_death(grandchild_pid), 'the grandchild was orphaned instead of killed'
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()

    def test_process_group_is_alive_tracks_the_group_not_the_child(self):
        """The SIGKILL guard reports a group alive while any member remains, and dead after.

        ``_kill_process_group()`` escalates to SIGKILL only when this returns True, so that it
        never signals a PGID that has already been recycled. It deliberately probes the whole
        group rather than the direct child: the child is a shell wrapper and can exit while the
        process that matters is still running, which is the orphan this module exists to prevent.
        """
        process = subprocess.Popen('sleep 600', shell=True, executable='/bin/bash',
                                   start_new_session=True)
        pgid = os.getpgid(process.pid)
        try:
            assert rmg_runner._process_group_is_alive(pgid)
        finally:
            os.killpg(pgid, signal.SIGKILL)
            process.wait()
        assert not rmg_runner._process_group_is_alive(pgid), 'an empty group reported alive'

    def test_run_rmg_incore_timeout_kills_the_grandchild(self, tmp_path, monkeypatch):
        """``run_rmg_incore()``'s timeout path kills the whole process tree it spawned.

        The command is replaced with a stand-in that backgrounds a grandchild, but every
        ``Popen`` keyword argument the production code passes is preserved, so this exercises the
        real timeout handling rather than a re-implementation of it.
        """
        pid_file = str(tmp_path / 'grandchild.pid')
        recorded_kwargs, spawned = {}, []
        real_popen = subprocess.Popen

        def fake_popen(cmd, **kwargs):
            recorded_kwargs.update(kwargs)
            process = real_popen(_GRANDCHILD_SCRIPT.format(pid_file=pid_file), **kwargs)
            spawned.append(process)
            return process

        monkeypatch.setattr(subprocess, 'Popen', fake_popen)
        # '00:00:00:02' is a 2 second walltime, so the timeout fires while the grandchild lives.
        exception_raised = run_rmg_incore(rmg_input_file_path=str(tmp_path / 'input.py'),
                                          walltime='00:00:00:02')
        monkeypatch.undo()

        assert exception_raised is True
        assert recorded_kwargs.get('start_new_session') is True, \
            'the child must lead its own process group for os.killpg() to reach the whole tree'
        grandchild_pid = _wait_for_pid_file(pid_file)
        assert _wait_for_death(spawned[0].pid), 'the direct child survived the timeout'
        assert _wait_for_death(grandchild_pid), 'the grandchild was orphaned instead of killed'

    def test_kill_process_group_kills_a_child_that_outlives_the_wrapper(self, tmp_path):
        """A child that ignores SIGTERM is killed although the wrapper ends on SIGTERM."""
        pid_file = str(tmp_path / 'child.pid')
        process = subprocess.Popen(_STUBBORN_CHILD_SCRIPT.format(pid_file=pid_file),
                                   shell=True, executable='/bin/bash', start_new_session=True)
        try:
            child_pid = _wait_for_pid_file(pid_file)
            assert os.getpgid(child_pid) == process.pid
            print(f'before the call:\n{_list_group(process.pid)}')
            _kill_process_group(process, grace_period=0.5)
            print(f'after the call:\n{_list_group(process.pid)}')
            assert process.returncode is not None, 'the wrapper was not reaped'
            assert process.poll() is not None
            assert _wait_for_group_end(process.pid), 'the child is alive after the kill of its process group'
        finally:
            _end_group(process)

    def test_kill_process_group_lets_a_child_use_the_rest_of_the_grace_time(self, tmp_path):
        """A child that is still handling SIGTERM when the wrapper ends is left to finish."""
        # Long against the 1 s that the child needs, so that load cannot make the two look the same.
        pid_file, last_act_file, grace_period = str(tmp_path / 'child.pid'), tmp_path / 'last_act', 10
        process = subprocess.Popen(_SLOW_CHILD_SCRIPT.format(pid_file=pid_file, last_act_file=last_act_file),
                                   shell=True, executable='/bin/bash', start_new_session=True)
        try:
            child_pid = _wait_for_pid_file(pid_file)
            assert os.getpgid(child_pid) == process.pid
            calls = _record_group_signals()
            print(f'before the call:\n{_list_group(process.pid)}')
            start = time.monotonic()
            _kill_process_group(process, grace_period=grace_period)
            elapsed = time.monotonic() - start
            print(f'after the call, {elapsed:.3f} s:\n{_list_group(process.pid)}')
            assert process.returncode == -signal.SIGTERM, 'the wrapper did not end on SIGTERM'
            assert last_act_file.is_file(), 'the child was killed while it handled SIGTERM'
            assert [sig for _, pgid, sig in calls if pgid == process.pid and sig] == [signal.SIGTERM]
            assert elapsed < grace_period, 'the full grace time was waited although the group had ended'
            assert not rmg_runner._process_group_is_alive(process.pid)
        finally:
            _end_group(process)

    def test_kill_process_group_kills_a_stubborn_child_at_the_end_of_the_grace_time(self, tmp_path):
        """A child that ignores SIGTERM gets the grace time once: SIGKILL is neither early nor late."""
        pid_file, grace_period = str(tmp_path / 'child.pid'), 3
        process = subprocess.Popen(_STUBBORN_CHILD_SCRIPT.format(pid_file=pid_file),
                                   shell=True, executable='/bin/bash', start_new_session=True)
        try:
            child_pid = _wait_for_pid_file(pid_file)
            assert os.getpgid(child_pid) == process.pid
            calls = _record_group_signals()
            print(f'before the call:\n{_list_group(process.pid)}')
            start = time.monotonic()
            _kill_process_group(process, grace_period=grace_period)
            elapsed = time.monotonic() - start
            print(f'after the call, {elapsed:.3f} s:\n{_list_group(process.pid)}')
            assert process.returncode == -signal.SIGTERM, 'the wrapper did not end on SIGTERM'
            kill_times = [when - start for when, pgid, sig in calls
                          if pgid == process.pid and sig == signal.SIGKILL]
            assert len(kill_times) == 1
            assert kill_times[0] >= grace_period, 'the child was killed before the end of the grace time'
            assert elapsed < 2 * grace_period, 'the grace time was given twice'
            assert not rmg_runner._process_group_is_alive(process.pid)
        finally:
            _end_group(process)

    def test_kill_process_group_reaps_a_wrapper_that_ignores_sigterm(self, tmp_path):
        """A wrapper that needs SIGKILL is reaped by the helper itself."""
        pid_file, grace_period = str(tmp_path / 'wrapper.pid'), 3
        process = subprocess.Popen([sys.executable, '-c', _STUBBORN_CODE, pid_file, _STUBBORN_MARKER],
                                   start_new_session=True)
        try:
            _wait_for_pid_file(pid_file)
            start = time.monotonic()
            _kill_process_group(process, grace_period=grace_period)
            elapsed = time.monotonic() - start
            print(f'after the call, {elapsed:.3f} s:\n{_list_group(process.pid)}')
            # returncode, not poll(): poll() would reap the wrapper itself and hide a missing reap.
            assert process.returncode == -signal.SIGKILL
            assert not rmg_runner._process_group_is_alive(process.pid)
            assert elapsed < 2 * grace_period, 'the grace time was given twice'
        finally:
            _end_group(process)

    @pytest.mark.parametrize('caller', ['rmg', 'arkane'])
    def test_a_timeout_leaves_no_process_of_the_group(self, tmp_path, monkeypatch, caller):
        """Nothing of the group is alive once either caller has reported its timeout."""
        pid_file = str(tmp_path / 'child.pid')
        spawned = []
        real_popen = subprocess.Popen

        def spawn(*args, **kwargs):
            kwargs = kwargs if caller == 'rmg' else {'shell': True, 'start_new_session': True}
            process = real_popen(_STUBBORN_CHILD_SCRIPT.format(pid_file=pid_file),
                                 **{**kwargs, 'executable': '/bin/bash'})
            spawned.append(process)
            _wait_for_pid_file(pid_file)
            return process

        input_path = tmp_path / 'input.py'
        input_path.write_text('# synthetic input\n')
        try:
            if caller == 'rmg':
                monkeypatch.setattr(subprocess, 'Popen', spawn)
                timed_out = run_rmg_incore(rmg_input_file_path=str(input_path), walltime='00:00:00:01')
                monkeypatch.undo()
            else:
                monkeypatch.setattr(rmg_runner, '_spawn_arkane_subprocess', spawn)
                timed_out = run_arkane_job(input_file=str(input_path), output_directory=str(tmp_path),
                                           timeout=0.2).timed_out
            assert timed_out is True
            assert spawned[0].returncode is not None, 'the wrapper was not reaped'
            assert not rmg_runner._process_group_is_alive(spawned[0].pid), 'a process outlived the timeout'
        finally:
            monkeypatch.undo()
            for process in spawned:
                _end_group(process)

    def _time_out_arkane(self, tmp_path, monkeypatch):
        """Run ``run_arkane_job()`` into its timeout, on a wrapper and a child that both end on SIGTERM.

        Args:
            tmp_path (Path): The run directory.
            monkeypatch (MonkeyPatch): Used to replace the Arkane launcher.

        Returns:
            tuple[ArkaneJobResult, subprocess.Popen]: The result, and the wrapper, which is reaped.
        """
        pid_file = str(tmp_path / 'child.pid')
        input_path = tmp_path / 'input.py'
        input_path.write_text('# synthetic input\n')
        spawned = []

        def spawn(output_directory):
            spawned.append(subprocess.Popen(_GRANDCHILD_SCRIPT.format(pid_file=pid_file),
                                            shell=True, executable='/bin/bash', start_new_session=True))
            _wait_for_pid_file(pid_file)
            return spawned[0]

        monkeypatch.setattr(rmg_runner, '_spawn_arkane_subprocess', spawn)
        try:
            result = run_arkane_job(input_file=str(input_path), output_directory=str(tmp_path), timeout=0.2)
        finally:
            for process in spawned:
                _end_group(process)
        print(f'reason: {result.reason}')
        return result, spawned[0]

    def test_a_group_still_present_after_the_last_wait_is_reported(self, tmp_path, monkeypatch, caplog):
        """The helper logs the group id, and the Arkane reason text does not claim that nothing writes.

        No process can be made unkillable here, so the liveness check is replaced: it always answers
        "present". The signals, the waits and their bounds are the real ones.
        """
        monkeypatch.setattr(rmg_runner, '_process_group_is_alive', lambda pgid: True)
        with caplog.at_level(logging.ERROR, logger=rmg_runner.logger.name):
            result, process = self._time_out_arkane(tmp_path, monkeypatch)
        print(f'log: {caplog.messages}')
        assert result.timed_out is True
        assert 'members of the group may still be present and may still write' in result.reason
        assert 'nothing keeps writing' not in result.reason
        errors = [record.getMessage() for record in caplog.records
                  if record.name == rmg_runner.logger.name and record.levelno == logging.ERROR]
        assert len(errors) == 1
        assert str(process.pid) in errors[0] and 'still present' in errors[0]

    def test_a_group_that_is_gone_is_reported_as_gone(self, tmp_path, monkeypatch, caplog):
        """With no member left, the reason text says that nothing writes, and the helper logs no error."""
        with caplog.at_level(logging.ERROR, logger=rmg_runner.logger.name):
            result, process = self._time_out_arkane(tmp_path, monkeypatch)
        print(f'log: {caplog.messages}')
        assert result.timed_out is True
        assert not rmg_runner._process_group_is_alive(process.pid)
        assert result.reason.endswith('so nothing keeps writing into the run directory after this verdict.')
        assert 'may still' not in result.reason
        assert not [record for record in caplog.records if record.name == rmg_runner.logger.name]

    def test_the_arkane_launcher_starts_a_new_session(self, tmp_path, monkeypatch):
        """The real launcher makes its child lead a process group; nothing is started here."""
        calls = []
        monkeypatch.setattr(subprocess, 'Popen', lambda *args, **kwargs: calls.append((args, kwargs)))
        rmg_runner._spawn_arkane_subprocess(output_directory=str(tmp_path))
        monkeypatch.undo()
        assert len(calls) == 1
        assert calls[0][1].get('start_new_session') is True


_RMG_LOG_HEAD = """RMG execution initiated at Sat Nov  7 08:02:19 2026

Loading thermodynamics library from primaryThermoLibrary.py...
Loading kinetics library from primaryH2O2.py...
Adding reaction library primaryH2O2 to model edge...
Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:00:00:23
Enlarging reaction model...
Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:01:05:10
Saving current model core to Chemkin file...
"""

_RMG_LOG_WALLTIME_BLOCK = """MODEL GENERATION TERMINATED

There is not enough time to complete the next iteration before the wall time is reached.
The output model may be incomplete.

The current model core has 616 species and 27494 reactions
The current model edge has 58151 species and 152674 reactions
"""


_RMG_LOG_ENLARGEMENT = """After model enlargement:
    The model core has {species} species and {reactions} reactions
    The model edge has 56 species and 78 reactions
"""

_RMG_LOG_SAVE = """Updating RMG execution statistics...
    Execution time (DD:HH:MM:SS): 00:00:10:00
"""


@pytest.mark.parametrize('log, expected', [
    ('', (None, None)),
    (_RMG_LOG_HEAD, (None, None)),
    (_RMG_LOG_HEAD + _RMG_LOG_ENLARGEMENT.format(species=5, reactions=6), (None, None)),
    (_RMG_LOG_HEAD + _RMG_LOG_ENLARGEMENT.format(species=5, reactions=6) + _RMG_LOG_SAVE
     + _RMG_LOG_ENLARGEMENT.format(species=7, reactions=8), (5, 6)),
    (_RMG_LOG_HEAD + _RMG_LOG_ENLARGEMENT.format(species=5, reactions=6)
     + _RMG_LOG_ENLARGEMENT.format(species=7, reactions=8) + _RMG_LOG_SAVE, (7, 8)),
    (_RMG_LOG_HEAD + _RMG_LOG_WALLTIME_BLOCK, (616, 27494)),
    (_RMG_LOG_HEAD + _RMG_LOG_WALLTIME_BLOCK + _RMG_LOG_SAVE, (616, 27494)),
    (_RMG_LOG_HEAD + _RMG_LOG_WALLTIME_BLOCK + _RMG_LOG_HEAD, (None, None)),
], ids=['empty', 'no size', 'not saved', 'saved, then enlarged', 'last of two before a save', 'own stop',
        'own stop, then the final save', 'only in an earlier run'])
def test_core_size_of_the_last_save(tmp_path, log, expected):
    """The core size is that of the last finished save of the newest run."""
    log_path = tmp_path / 'RMG.log'
    log_path.write_text(log)
    summary = rmg_runner.read_newest_rmg_run(str(log_path))
    assert (summary.core_species, summary.core_reactions) == expected
    assert summary.walltime_stop == rmg_runner.find_rmg_walltime_stop(str(log_path))


@pytest.mark.parametrize('command, stopped_by_t3', [('sleep 600', True), ('exit 1', False), ('true', False)])
def test_rmg_runner_tells_its_timeout_from_a_crash(tmp_path, monkeypatch, command, stopped_by_t3):
    """The bool is the same for a timeout and a crash; only a timeout fills the record."""
    real_popen = subprocess.Popen
    monkeypatch.setattr(rmg_runner, 'local_t3_path', str(tmp_path / '.t3'))
    monkeypatch.setattr(subprocess, 'Popen', lambda cmd, **kwargs: real_popen(command, **kwargs))
    record = rmg_runner.RMGTimeoutRecord()
    exception_raised = rmg_runner.rmg_runner(rmg_input_file_path=str(tmp_path / 'input.py'),
                                             job_log_path=str(tmp_path / 'job.log'),
                                             logger=logging.getLogger('test_rmg_runner'),
                                             rmg_execution_type='incore',
                                             walltime='00:00:00:01',
                                             timeout_record=record,
                                             )
    assert exception_raised is (command != 'true')
    assert (record.timeout_s is not None) is stopped_by_t3


@pytest.mark.parametrize('walltime', [None, '00:00:00:00'])
def test_run_rmg_incore_without_a_limit_sets_no_timer(tmp_path, monkeypatch, walltime):
    """No value and '00:00:00:00' both mean no limit: no hidden number takes their place."""
    timeouts = []

    class FakeProcess(object):
        returncode = 0

        def communicate(self, timeout):
            timeouts.append(timeout)
            return '', ''

    monkeypatch.setattr(subprocess, 'Popen', lambda *args, **kwargs: FakeProcess())
    assert run_rmg_incore(rmg_input_file_path=str(tmp_path / 'input.py'), walltime=walltime) is False
    assert timeouts == [None]


@pytest.mark.parametrize('walltime', ['', '5', '02:00:00', '00:02:00:0x', '-1:02:00:00'])
def test_run_rmg_incore_refuses_a_walltime_it_cannot_read(tmp_path, monkeypatch, walltime):
    """An unreadable text does not become "no limit" in silence, and RMG is not started."""
    started = []
    monkeypatch.setattr(subprocess, 'Popen', lambda *args, **kwargs: started.append(args))
    with pytest.raises(ValueError, match=f"got: '{walltime}'"):
        run_rmg_incore(rmg_input_file_path=str(tmp_path / 'input.py'), walltime=walltime)
    assert started == []


class TestRMGRunnerLocalResubmission(object):
    """
    Test the local-queue re-submit loop of ``rmg_runner()`` against synthetic ``RMG.log``/``err.txt`` fixtures.
    """

    @staticmethod
    def _run(tmp_path, monkeypatch, outcomes):
        """
        Run ``rmg_runner()`` in local mode with each submission writing the next outcome.

        Args:
            tmp_path: The pytest temporary directory holding the RMG project.
            monkeypatch: The pytest monkeypatch fixture.
            outcomes (list): One ``(rmg_log_text, err_text_or_None)`` per submission; the last repeats.

        Returns:
            tuple: The number of submissions and the value ``rmg_runner()`` returned.
        """
        project_directory = tmp_path / 'RMG'
        project_directory.mkdir()
        input_path = project_directory / 'input.py'
        input_path.write_text('# synthetic RMG input\n')
        submissions = []

        def fake_submit(project_directory, **kwargs):
            log_text, err_text = outcomes[min(len(submissions), len(outcomes) - 1)]
            submissions.append(kwargs)
            with open(os.path.join(project_directory, 'RMG.log'), 'w') as f:
                f.write(log_text)
            if err_text is not None:
                with open(os.path.join(project_directory, 'err.txt'), 'w') as f:
                    f.write(err_text)
            return f'job{len(submissions)}'

        monkeypatch.setattr(rmg_runner, 'local_t3_path', str(tmp_path / '.t3'))
        monkeypatch.setattr(rmg_runner, 'run_rmg_in_local_queue', fake_submit)
        monkeypatch.setattr(rmg_runner, 'check_running_jobs_ids', lambda cluster_soft: [])
        exception_raised = rmg_runner.rmg_runner(rmg_input_file_path=str(input_path),
                                                 job_log_path=str(tmp_path / 'job.log'),
                                                 logger=logging.getLogger('test_rmg_runner'),
                                                 rmg_execution_type='local',
                                                 fix_cantera_model=False,
                                                 )
        return len(submissions), exception_raised

    def test_walltime_stop_is_submitted_once(self, tmp_path, monkeypatch):
        """A run RMG stopped at its own wall time is not re-submitted."""
        count, exception_raised = self._run(tmp_path, monkeypatch,
                                            [(_RMG_LOG_HEAD + _RMG_LOG_WALLTIME_BLOCK, None)])
        assert count == 1
        assert exception_raised is True

    def test_crash_with_changing_errors_is_resubmitted_up_to_the_cap(self, tmp_path, monkeypatch):
        """A crash with a new error each time is re-submitted up to MAX_RMG_RUNS_PER_ITERATION."""
        outcomes = [(_RMG_LOG_HEAD, f'ValueError: Error number {i}\n') for i in range(10)]
        count, exception_raised = self._run(tmp_path, monkeypatch, outcomes)
        assert count == rmg_runner.MAX_RMG_RUNS_PER_ITERATION == 5
        assert exception_raised is True

    def test_crash_with_a_repeated_error_stops_after_the_repeat(self, tmp_path, monkeypatch):
        """A crash that repeats the previous run's error stops the loop after the second submission."""
        count, exception_raised = self._run(tmp_path, monkeypatch,
                                            [(_RMG_LOG_HEAD, 'KeyError: Error in the same place\n')])
        assert count == 2
        assert exception_raised is True

    def test_crash_then_walltime_stop_is_resubmitted_once(self, tmp_path, monkeypatch):
        """A crash still re-submits; a wall-time stop in the re-submitted run then ends the loop."""
        outcomes = [(_RMG_LOG_HEAD, 'ValueError: Error number 1\n'),
                    (_RMG_LOG_HEAD + _RMG_LOG_WALLTIME_BLOCK, None),
                    (_RMG_LOG_HEAD, 'ValueError: Error number 3\n')]
        count, _ = self._run(tmp_path, monkeypatch, outcomes)
        assert count == 2
