"""
A "keep alive" runner tool for RMG on a server.
Should be executed locally on the head node using the t3 environment.
"""

import contextlib
import datetime
import logging
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
from dataclasses import dataclass
from typing import TYPE_CHECKING, NamedTuple

from arc.imports import settings as arc_settings
from arc.job.env_run import _pythonpath_lines
from arc.job.local import (_determine_job_id,
                           change_mode,
                           execute_command,
                           parse_running_jobs_ids)

from t3.imports import local_t3_path, settings, submit_scripts
from t3.utils.fix_cantera import fix_cantera

if TYPE_CHECKING:
    from t3.logger import Logger


MEM = settings['rmg_initial_memory'] * 1000  # MB
SLEEP_TIME = 6  # hours
MAX_RMG_RUNS_PER_ITERATION = 5

RMG_LOG_INITIATED_PREFIX = 'RMG execution initiated at '
RMG_LOG_TERMINATED_PREFIX = 'RMG execution terminated at '
RMG_LOG_EXECUTION_TIME_PREFIX = 'Execution time (DD:HH:MM:SS): '
RMG_LOG_WALLTIME_STOP_LINE = 'There is not enough time to complete the next iteration before the wall time is reached.'
RMG_LOG_CORE_SIZE_PATTERN = re.compile(r'The (?P<current>current )?model core has (?P<species>\d+) species '
                                       r'and (?P<reactions>\d+) reactions')
RMG_LOG_ASCTIME_FORMAT = '%a %b %d %H:%M:%S %Y'

RMG_EXECUTION_TYPE = settings['execution_type']['rmg']

# These describe the *local cluster software* (PBS/Slurm/OGE/HTCondor) and are therefore keyed on
# ``cluster_soft`` -- NOT on the RMG execution type. Gating them on ``RMG_EXECUTION_TYPE == 'local'``
# blanked all four to '' on any machine that runs RMG ``incore`` while still having a queue
# configured; the empty ``SUBMIT_FILENAME`` then made ``write_submit_script``/``submit_job`` join an
# empty component onto the project directory and open the directory itself (IsADirectoryError).
#
# These globals describe HOW to talk to a queue, so the only thing that can define them is which
# cluster software is configured -- not which execution type RMG happens to be set to. Deriving
# them from `cluster_soft` keeps them well-formed whenever a queue exists; whether a submit script
# is actually USED is a separate question, answered at each use site (`write_submit_script` /
# `submit_job`), which refuse when no cluster software is configured.
LOCAL_CLUSTER_SOFTWARE = settings['servers']['local'].get('cluster_soft') or ''
if LOCAL_CLUSTER_SOFTWARE:
    SUBMIT_COMMAND = settings['submit_command'][LOCAL_CLUSTER_SOFTWARE]
    CHECK_STATUS_COMMAND = settings['check_status_command'][LOCAL_CLUSTER_SOFTWARE]
    SUBMIT_FILENAME = settings['submit_filenames'][LOCAL_CLUSTER_SOFTWARE]
else:
    SUBMIT_COMMAND = CHECK_STATUS_COMMAND = SUBMIT_FILENAME = ''


def write_submit_script(project_directory: str,
                        cpus: int | None = None,
                        memory: int | None = None,
                        verbose: str | None = None,
                        max_iterations: str | None = None,
                        t3_project_name: str | None = None,
                        ) -> None:
    """
    Write an RMG submit script.

    Args:
        project_directory (str): The full path to the project directory.
        cpus (int, optional): The number of CPUs for an RMG parallelization.
        memory (int, optional): The memory in MB for an RMG run, defaults to ``MEM``.
        verbose (str, optional): Level of verbosity, e.g., ``-v 10``.
        max_iterations (str, optional): Max RMG iterations, e.g., ``-m 100``.
        t3_project_name (str, optional): The T3 project name, used for setting a job name on the server for the RMG run.

    Raises:
        ValueError: If no local cluster software is configured (``SUBMIT_FILENAME`` is empty). A
                    queue submit script is only meaningful for queue-based ('local') RMG execution;
                    refusing here names the real condition instead of joining an empty filename onto
                    ``project_directory`` and opening the directory itself.
    """
    global MEM
    if not SUBMIT_FILENAME:
        raise ValueError(
            "Cannot write an RMG submit script: no local cluster software is configured "
            "(settings['servers']['local']['cluster_soft'] is missing or empty). A submit script is only "
            "meaningful for queue-based ('local') RMG execution; on a queue-less machine set the "
            "RMG execution type to 'incore' instead."
        )
    cpus = cpus or 16
    submit_scripts_content = submit_scripts['rmg'].format(name=f'{t3_project_name}_RMG' or 'T3_RMG',
                                                          cpus=cpus,
                                                          memory=memory or MEM,
                                                          workdir=project_directory,
                                                          max_iterations=max_iterations,
                                                          )
    with open(os.path.join(project_directory, SUBMIT_FILENAME), 'w') as f:
        f.write(submit_scripts_content)
    if 'rmg_job' in submit_scripts.keys():
        # Write an aux submit script, e.g., as required for HTCondor.
        max_iterations = max_iterations or ''
        aux_submit_scripts_content = submit_scripts['rmg_job'].format(cpus=cpus,
                                                                      max_iterations=max_iterations,
                                                                      )
        with open(os.path.join(project_directory, 'job.sh'), 'w') as f:
            f.write(aux_submit_scripts_content)
            change_mode(mode='+x', file_name='job.sh', path=project_directory)


def submit_job(project_directory: str,
               logger: Logger,
               cluster_soft: str,
               memory: int | None = None,
               ) -> tuple[str | None, str | None]:
    """
    Submit an RMG job.

    Args:
        project_directory (str): The job (folder) name.
        logger (Logger): The T3 Logger object instance.
        cluster_soft (str): The server's cluster software.
        memory (int, optional): The memory in MB for an RMG run. Only used for reporting.

    Returns:
        Tuple[Optional[str], Optional[str]]: job_status, job_id
    """
    global MEM
    if not SUBMIT_COMMAND or not SUBMIT_FILENAME:
        raise ValueError(
            "Cannot submit an RMG job: no local cluster software is configured "
            "(settings['servers']['local']['cluster_soft'] is missing or empty). Without it the submit "
            "command would be 'cd dir;  ; cd ..'. Set the RMG execution type to 'incore' on a "
            "queue-less machine."
        )
    job_status = ''
    job_id = 0
    cmd = f"cd {project_directory}; {SUBMIT_COMMAND} {SUBMIT_FILENAME}; cd .."
    stdout, stderr = execute_command(cmd)
    if not len(stdout):
        time.sleep(10)
        stdout, stderr = execute_command(cmd)
    if not len(stdout):
        return None, None
    if len(stderr) > 0 or len(stdout) == 0:
        logger.info(f'Got the following error when trying to submit job {project_directory}:\n{stderr}.')
        job_status = 'errored'
    else:
        job_id = _determine_job_id(stdout=stdout, cluster_soft=cluster_soft.lower())
    m = memory or MEM or 0
    logger.info(f'\nSuccessfully submitted job {project_directory},\n'
                f'job ID = {job_id}, requested memory: {m / 1000:.2f} GB.')
    return job_status, job_id


def check_running_jobs_ids(cluster_soft: str) -> list[str]:
    """
    Check which jobs are still running on the server for this user.

    Args:
        cluster_soft (str): The server's cluster software.

    Returns:
        List(str): List of job IDs.
    """
    stdout = execute_command(CHECK_STATUS_COMMAND)[0]
    running_job_ids = parse_running_jobs_ids(stdout, cluster_soft=cluster_soft.lower())
    return running_job_ids


def newest_rmg_run_completed(path: str) -> bool:
    """
    Determine whether the newest run recorded in an ``RMG.log`` printed ``MODEL GENERATION COMPLETED``.

    Each ``RMG execution initiated at`` line starts a new run, so the banner of an earlier run in an
    appended log does not count. A log without such a line is one run.

    Args:
        path (str): The path to ``RMG.log`` (assumed to exist).

    Returns:
        bool: Whether the newest run completed.
    """
    completed = False
    with open(path, errors='replace') as f:
        for line in f:
            if line.strip().startswith(RMG_LOG_INITIATED_PREFIX):
                completed = False
            elif 'MODEL GENERATION COMPLETED' in line:
                completed = True
    return completed


def rmg_job_converged(project_directory: str) -> tuple[bool, str | None]:
    """
    Determine whether an RMG job has converged.

    Args:
        project_directory (str): The job (folder) name.

    Returns:
        Tuple[bool, Optional[str]]:
            - bool: Whether this RMG run has converged.
            - Optional[str]: The error due to which this RMG run crashed.
    """
    rmg_converged, error = False, None
    rmg_log_path = os.path.join(project_directory, 'RMG.log')
    rmg_err_path = os.path.join(project_directory, 'err.txt')
    if os.path.isfile(rmg_log_path):
        rmg_converged = newest_rmg_run_completed(rmg_log_path)
    if not rmg_converged and os.path.isfile(rmg_err_path):
        with open(rmg_err_path) as f:
            lines = f.readlines()
        for line in lines[::-1]:
            if 'Error' in line:
                error = line.strip()
                break
    return rmg_converged, error


class RMGWalltimeStop(NamedTuple):
    """
    The stop time of an RMG run that stopped at its own wall time.

    RMG writes a ``MODEL GENERATION TERMINATED`` block naming the wall time when it decides there is
    not enough time left for another enlargement. Such a run is terminal: repeating it would spend
    the same wall time again. It is not a normally completed run, so it is reported separately.

    Attributes:
        stopped_at (datetime.datetime): The stop time.
        source (str): Where the stop time was read from: ``'terminated-line'`` (RMG's own
                      ``RMG execution terminated at`` line), ``'execution-time'`` (the run start plus
                      RMG's execution time at its last save), or ``'log-mtime'`` (the modification
                      time of ``RMG.log``).
    """
    stopped_at: datetime.datetime
    source: str


class RMGLogSummary(NamedTuple):
    """
    What the newest run recorded in an ``RMG.log`` says about its end.

    Attributes:
        walltime_stop (Optional[RMGWalltimeStop]): RMG's own wall-time stop, ``None`` if there was none.
        core_species (Optional[int]): The number of core species at RMG's last finished save, ``None`` if not logged.
        core_reactions (Optional[int]): The number of core reactions at that save, ``None`` if not logged.
    """
    walltime_stop: RMGWalltimeStop | None = None
    core_species: int | None = None
    core_reactions: int | None = None


@dataclass
class RMGTimeoutRecord:
    """
    Tells a caller of the RMG runners that T3's own timeout ended the run.

    The runners return ``True`` for a timeout and for a crash alike. A caller that must tell them apart
    passes an instance, and the runner fills it.

    Attributes:
        timeout_s (Optional[int]): The seconds after which T3 stopped RMG, ``None`` if T3 did not stop it.
    """
    timeout_s: int | None = None


def find_rmg_walltime_stop(path: str) -> RMGWalltimeStop | None:
    """
    Find RMG's own wall-time stop in the latest run recorded in an ``RMG.log``.

    Args:
        path (str): The path to ``RMG.log`` (assumed to exist).

    Returns:
        Optional[RMGWalltimeStop]: The wall-time stop, or ``None`` if the latest run did not stop at its wall time.
    """
    return read_newest_rmg_run(path).walltime_stop


def read_newest_rmg_run(path: str) -> RMGLogSummary:
    """
    Read the wall-time stop and the core size of the last save from the latest run recorded in an ``RMG.log``.

    The log is streamed once. Each ``RMG execution initiated at`` line starts a new run, so what an
    earlier run recorded in an appended log does not count. The stop time is RMG's
    ``RMG execution terminated at`` line after the stop if present; otherwise the run start plus the
    last ``Execution time`` RMG logged at a save; otherwise the log's modification time.

    RMG logs ``The model core has`` after each enlargement, before it saves, and ``Execution time`` as
    the last act of a save. So a size counts only once an ``Execution time`` follows it.
    ``The current model core has`` is logged when RMG stops itself, after its last save, and counts as it stands.

    Args:
        path (str): The path to ``RMG.log`` (assumed to exist).

    Returns:
        RMGLogSummary: The wall-time stop and the core size, each ``None`` if the latest run has none.
    """
    initiated_at = terminated_at = last_execution_time = None
    enlarged_core = saved_core = (None, None)
    stopped = False
    with open(path, errors='replace') as f:
        for raw_line in f:
            line = raw_line.strip()
            if line.startswith(RMG_LOG_INITIATED_PREFIX):
                initiated_at = _parse_rmg_asctime(line[len(RMG_LOG_INITIATED_PREFIX):])
                terminated_at = last_execution_time = None
                enlarged_core = saved_core = (None, None)
                stopped = False
            elif line == RMG_LOG_WALLTIME_STOP_LINE:
                stopped = True
            elif line.startswith(RMG_LOG_EXECUTION_TIME_PREFIX):
                saved_core = enlarged_core
                if not stopped:
                    last_execution_time = _parse_dd_hh_mm_ss(line[len(RMG_LOG_EXECUTION_TIME_PREFIX):])
            elif line.startswith(RMG_LOG_TERMINATED_PREFIX) and stopped:
                terminated_at = _parse_rmg_asctime(line[len(RMG_LOG_TERMINATED_PREFIX):])
            elif match := RMG_LOG_CORE_SIZE_PATTERN.fullmatch(line):
                enlarged_core = int(match['species']), int(match['reactions'])
                if match['current']:
                    saved_core = enlarged_core
    if not stopped:
        walltime_stop = None
    elif terminated_at is not None:
        walltime_stop = RMGWalltimeStop(terminated_at, 'terminated-line')
    elif initiated_at is not None and last_execution_time is not None:
        walltime_stop = RMGWalltimeStop(initiated_at + last_execution_time, 'execution-time')
    else:
        walltime_stop = RMGWalltimeStop(datetime.datetime.fromtimestamp(os.path.getmtime(path)), 'log-mtime')
    return RMGLogSummary(walltime_stop, *saved_core)


def _parse_rmg_asctime(text: str) -> datetime.datetime | None:
    """
    Parse a ``time.asctime()`` timestamp as RMG writes it, e.g. ``'Sat Nov  7 08:02:19 2026'``.

    Args:
        text (str): The timestamp text.

    Returns:
        Optional[datetime.datetime]: The parsed time, or ``None`` if the text does not parse.
    """
    try:
        return datetime.datetime.strptime(text.strip(), RMG_LOG_ASCTIME_FORMAT)
    except ValueError:
        return None


def _parse_dd_hh_mm_ss(text: str) -> datetime.timedelta | None:
    """
    Parse a 'DD:HH:MM:SS' duration, e.g. RMG's ``Execution time`` value.

    Args:
        text (str): The duration text.

    Returns:
        Optional[datetime.timedelta]: The duration, or ``None`` if the text does not parse.
    """
    try:
        days, hours, minutes, seconds = (int(part) for part in text.strip().split(':'))
    except ValueError:
        return None
    return datetime.timedelta(days=days, hours=hours, minutes=minutes, seconds=seconds)


# ``max_RMG_walltime`` is one budget with two limits. RMG stops itself a margin before the budget ends and
# then writes its model. T3 kills RMG, and loses the model, a grace time after the budget ends.
RMG_MARGIN_PERCENT = 5  # of the budget: the final save grows with the model, and so with the run time
RMG_MARGIN_FLOOR_S = 600  # RMG looks at the time only between its iterations, and one takes minutes
RMG_MARGIN_CAP_PERCENT = 20  # of the budget: in a short run the floor must not take most of the time
T3_KILL_GRACE_S = 900  # for an RMG run that is late with its last iteration or save; at most the budget itself
RMG_NO_WALLTIME = '00:00:00:00'  # no limit, for T3 and for RMG alike

_KILL_GRACE_PERIOD_S = 10  # seconds to wait after SIGTERM before sending SIGKILL

logger = logging.getLogger(__name__)


def _kill_process_group(process: 'subprocess.Popen', grace_period: float = _KILL_GRACE_PERIOD_S) -> None:
    """Kill a process and every member of its process group, and reap the process.

    The RMG incore command is a shell pipeline (``bash`` -> ``micromamba run`` -> ``python`` ->
    ``tee``), so killing only the direct child leaves the actual RMG process orphaned and still
    running. The child is started with ``start_new_session=True``, which makes it the leader of
    its own process group, so signalling that group reaches the whole tree.

    Every wait is bounded. A group that is still present after the last one is logged as an error.

    Args:
        process (subprocess.Popen): The process to kill, started with ``start_new_session=True``.
        grace_period (float, optional): Max seconds from SIGTERM to SIGKILL, for the whole group.
    """
    pgid = process.pid  # a session leader's; it names the group even after the leader is reaped
    deadline = time.monotonic() + grace_period
    with contextlib.suppress(ProcessLookupError, PermissionError):
        os.killpg(pgid, signal.SIGTERM)
    with contextlib.suppress(subprocess.TimeoutExpired):
        # The grace period expiring is the normal path to SIGKILL below, not an error.
        process.wait(timeout=grace_period)
    # A descendant may still be handling SIGTERM after the wrapper ended: it gets the time left.
    while _process_group_is_alive(pgid) and time.monotonic() < deadline:
        time.sleep(0.05)
    if _process_group_is_alive(pgid):
        with contextlib.suppress(ProcessLookupError, PermissionError):
            os.killpg(pgid, signal.SIGKILL)
        with contextlib.suppress(subprocess.TimeoutExpired):
            process.wait(timeout=_KILL_GRACE_PERIOD_S)
        # SIGKILL is not instant. The bound is for a member stuck in the kernel.
        deadline = time.monotonic() + _KILL_GRACE_PERIOD_S
        while _process_group_is_alive(pgid) and time.monotonic() < deadline:
            time.sleep(0.05)
        if _process_group_is_alive(pgid):
            logger.error(f'Process group {pgid} is still present after SIGKILL and the last wait for its end.')


def _process_group_is_alive(pgid: int) -> bool:
    """Whether any process remains in the given process group.

    Signal 0 performs the permission and existence checks without delivering anything. This is
    checked against the whole *group* rather than against the direct child, because the child is
    a shell wrapper: it can exit while the RMG process it spawned is still running, which is the
    orphan this module exists to prevent. A group that holds only zombies reads as present too.

    Args:
        pgid (int): The process group id to probe.

    Returns:
        bool: Whether the group still has at least one member.
    """
    try:
        os.killpg(pgid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        # The group exists but is not ours to signal -- alive, and SIGKILL will fail harmlessly.
        return True
    return True


def _parse_walltime_to_seconds(walltime: str) -> int:
    """
    Parse a 'DD:HH:MM:SS' walltime string to total seconds. Returns 0 for '00:00:00:00'.

    Raises:
        ValueError: If the text is not of this form. As 0 means no limit, it must not stand for an error.
    """
    match = re.fullmatch(r'(\d+):(\d+):(\d+):(\d+)', walltime)
    if match is None:
        raise ValueError(f"The RMG walltime must be of the form 'DD:HH:MM:SS', got: '{walltime}'")
    days, hours, minutes, seconds = (int(part) for part in match.groups())
    return days * 86400 + hours * 3600 + minutes * 60 + seconds


def _rmg_env_shell_script(project_directory: str, inner_cmd: str) -> str:
    """
    Build the shell script that runs ``inner_cmd`` inside rmg_env from ``project_directory``.

    ``PYTHONPATH`` is set by ARC's own policy (``_pythonpath_lines``), the one ``rmg_env_command``
    applies: unset when ARC's ``RMG_PATH`` is unset (package mode), else that source tree.

    Args:
        project_directory (str): The directory to run in.
        inner_cmd (str): The command to run under rmg_env; it is placed inside double quotes.

    Returns:
        str: A ``bash -lc`` command line.

    Raises:
        ValueError: If ARC's ``RMG_PATH`` needs shell quoting; the script is already single-quoted.
    """
    rmg_path = arc_settings.get('RMG_PATH')
    if rmg_path and shlex.quote(rmg_path) != rmg_path:
        raise ValueError(f"ARC's RMG_PATH {rmg_path!r} needs shell quoting; it cannot be passed to rmg_env.")
    pythonpath_line = '\n'.join(_pythonpath_lines(rmg_path))
    return rf'''bash -lc 'set -uo pipefail
cd "{project_directory}"
{pythonpath_line}
if command -v micromamba >/dev/null 2>&1; then
    micromamba run -n rmg_env bash -c "{inner_cmd}"
elif command -v conda >/dev/null 2>&1 || command -v mamba >/dev/null 2>&1; then
    conda run -n rmg_env bash -c "{inner_cmd}"
else
    echo "Micromamba/Mamba/Conda required" >&2
    exit 1
fi' '''


class RMGTimeLimits(NamedTuple):
    """
    The two limits of an RMG run that follow from its time budget.

    Attributes:
        rmg_walltime (str): The wall time at which RMG stops itself, 'DD:HH:MM:SS'. '00:00:00:00' is no limit.
        kill_timeout_s (Optional[int]): The seconds after which T3 kills an ``incore`` run, ``None`` for no limit.
    """
    rmg_walltime: str
    kill_timeout_s: int | None


def get_rmg_time_limits(walltime: str | None) -> RMGTimeLimits:
    """
    Get RMG's own limit and T3's kill time from the time budget of an RMG run.

    Args:
        walltime (Optional[str]): The budget, 'DD:HH:MM:SS'. ``None`` and '00:00:00:00' mean no limit.

    Returns:
        RMGTimeLimits: The two limits.

    Raises:
        ValueError: If the budget cannot be read.
    """
    budget = 0 if walltime is None else _parse_walltime_to_seconds(walltime)
    if budget == 0:
        return RMGTimeLimits(rmg_walltime=RMG_NO_WALLTIME, kill_timeout_s=None)
    # In hundredths of a second, so that the percentages are exact.
    margin = min(max(100 * RMG_MARGIN_FLOOR_S, RMG_MARGIN_PERCENT * budget), RMG_MARGIN_CAP_PERCENT * budget)
    rmg_limit = max((100 * budget - margin) // 100, 1)  # 0 would mean no limit to RMG
    minutes, seconds = divmod(rmg_limit, 60)
    hours, minutes = divmod(minutes, 60)
    days, hours = divmod(hours, 24)
    return RMGTimeLimits(rmg_walltime=f'{days:02}:{hours:02}:{minutes:02}:{seconds:02}',
                         kill_timeout_s=budget + min(T3_KILL_GRACE_S, budget))


def get_rmg_execution_type(rmg_execution_type: str | None) -> str:
    """
    Get the execution type that an RMG run uses.

    Args:
        rmg_execution_type (Optional[str]): The execution type asked for, ``None`` for the one in the settings.

    Returns:
        str: The execution type, e.g. ``'incore'`` or ``'local'``.
    """
    return rmg_execution_type or RMG_EXECUTION_TYPE


def run_rmg_incore(rmg_input_file_path: str,
                   verbose: int | None = None,
                   max_iterations: int | None = None,
                   walltime: str | None = None,
                   timeout_record: RMGTimeoutRecord | None = None,
                   ) -> bool:
    """
    Run RMG incore under the rmg_env.

    Args:
        rmg_input_file_path (str): The path to the RMG input file.
        max_iterations (int, optional): Max RMG iterations.
        verbose (int, optional): Level of verbosity.
        walltime (str, optional): The time budget in 'DD:HH:MM:SS' format. T3 kills RMG a grace time after it
                                  (see ``get_rmg_time_limits``). ``None`` and '00:00:00:00' mean no limit.
        timeout_record (RMGTimeoutRecord, optional): Filled if T3's timeout ends the run.

    Returns:
        bool: Whether an exception was raised.
    """
    timeout_s = get_rmg_time_limits(walltime).kill_timeout_s
    project_directory = os.path.abspath(os.path.dirname(rmg_input_file_path))
    verbose = f' -v {verbose}' if verbose is not None else ''
    max_iterations = f' -m {max_iterations}' if max_iterations is not None else ''
    script_path = os.path.join(os.path.abspath(os.path.dirname(__file__)), 'rmg_incore_script.py')
    inner_cmd = (f'python {script_path} {rmg_input_file_path}{verbose}{max_iterations} '
                 f'> >(tee -a out.txt) 2> >(tee -a err.txt >&2)')
    shell_script = _rmg_env_shell_script(project_directory, inner_cmd)
    process = subprocess.Popen(shell_script, shell=True, executable='/bin/bash',
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                               start_new_session=True)
    try:
        _, stderr_text = process.communicate(timeout=timeout_s)
        stderr_text = stderr_text or ''
    except subprocess.TimeoutExpired:
        _kill_process_group(process, grace_period=_KILL_GRACE_PERIOD_S)
        with contextlib.suppress(Exception):
            process.communicate(timeout=_KILL_GRACE_PERIOD_S)
        logger.error(f'RMG incore timed out after {timeout_s}s')
        if timeout_record is not None:
            timeout_record.timeout_s = timeout_s
        return True
    if process.returncode != 0:
        logger.error(f'RMG incore exited with code {process.returncode}')
        return True
    if 'RMG threw an exception and did not converge.' in stderr_text:
        return True
    return False


def run_rmg_in_local_queue(project_directory: str,
                           logger: Logger,
                           memory: int | None = None,
                           cpus: int | None = None,
                           max_iterations: int | None = None,
                           restart_rmg: bool = False,
                           verbose: int | None = None,
                           t3_project_name: str | None = None,
                           ):
    """
    Run RMG on the queue of the local server (under the rmg_env).

    Args:
        project_directory (str): The path to the RMG folder.
        logger (Logger): The T3 Logger object instance.
        memory (int, optional): The submit script memory in MB.
        cpus (int, optional): The number of CPUs for an RMG parallelization.
        max_iterations (int, optional): Max RMG iterations.
        restart_rmg (bool, optional): Whether this RMG run should trigger a seed restart.
        verbose (int, optional): Level of verbosity.
        t3_project_name (str, optional): The T3 project name, used for setting a job name on the server for the RMG run.

    Returns:
        Optional[str]: The job ID.
    """
    verbose = f' -v {verbose}' if verbose is not None else ''
    max_iterations = f' -m {max_iterations}' if max_iterations is not None else ''
    write_submit_script(project_directory=project_directory,
                        cpus=cpus or settings['servers']['local']['cpus'],
                        memory=memory,
                        verbose=verbose,
                        max_iterations=max_iterations,
                        t3_project_name=t3_project_name,
                        )

    restart_string = "restartFromSeed(path='seed')"
    rmg_input_path = os.path.join(project_directory, 'input.py')
    with open(rmg_input_path) as f:
        content = f.read()
    seed_path = os.path.join(project_directory, 'seed')
    if restart_rmg:
        backup_rmg_files(project_directory=project_directory)
        if restart_string not in content and os.path.isdir(seed_path) and os.listdir(seed_path):
            if os.path.isfile(os.path.join(project_directory, 'restart_from_seed.py')):
                if os.path.isfile(os.path.join(project_directory, 'input.py')):
                    os.rename(src=os.path.join(project_directory, 'input.py'),
                              dst=os.path.join(project_directory, 'input.py.old'))
                os.rename(src=os.path.join(project_directory, 'restart_from_seed.py'),
                          dst=os.path.join(project_directory, 'input.py'))
            elif os.path.isfile(os.path.join(project_directory, 'input.py')):
                with open(os.path.join(project_directory, 'input.py')) as f:
                    content = f.read()
                with open(os.path.join(project_directory, 'input.py'), 'w') as f:
                    f.write("restartFromSeed(path='seed')\n\n" + content)
    job_status, job_id = submit_job(project_directory=project_directory,
                                    logger=logger,
                                    memory=memory,
                                    cluster_soft=LOCAL_CLUSTER_SOFTWARE,
                                    )
    return job_id


def rmg_runner(rmg_input_file_path: str,
               job_log_path: str,
               logger: Logger,
               memory: int | None = None,
               cpus: int | None = None,
               verbose: int | None = None,
               max_iterations: int | None = None,
               t3_project_name: str | None = None,
               rmg_execution_type: str | None = None,
               restart_rmg: bool = False,
               walltime: str | None = None,
               fix_cantera_model: bool = True,
               timeout_record: RMGTimeoutRecord | None = None,
               ) -> bool:
    """
    Run an RMG job as a subprocess under the rmg_env.

    In ``local`` mode a run that did not converge is re-submitted, up to
    ``MAX_RMG_RUNS_PER_ITERATION`` times, unless RMG stopped it at its own wall time
    (see ``find_rmg_walltime_stop``) or it crashed with the same error as the previous run.

    Args:
        rmg_input_file_path (str): The path to the RMG input file.
        job_log_path (str): The path to the ``job.log`` file created on an HTCondor scheduler.
        logger (Logger): The T3 Logger object instance.
        memory (int, optional): The submit script memory in MB.
        cpus (int, optional): The number of CPUs for an RMG parallelization.
        max_iterations (int, optional): Max RMG iterations.
        verbose (int, optional): Level of verbosity.
        t3_project_name (str, optional): The T3 project name, used for setting a job name on the server for the RMG run.
        rmg_execution_type (str, optional): The RMG execution type (incore or local). Also set via settings.py.
        restart_rmg (bool, optional): Whether to restart RMG from seed.
        walltime (str, optional): The time budget of an ``incore`` run in 'DD:HH:MM:SS' format, see
                                  ``run_rmg_incore``. In ``local`` mode T3 sets no timer.
        fix_cantera_model (bool, optional): Whether to fix the Cantera model file after the RMG run completes.
        timeout_record (RMGTimeoutRecord, optional): Filled if T3's timeout ends an ``incore`` run.

    Returns:
        bool: Whether an exception was raised.
    """
    if not os.path.isdir(local_t3_path):
        os.makedirs(local_t3_path)
    new_memory = memory

    rmg_execution_type = get_rmg_execution_type(rmg_execution_type)
    if rmg_execution_type == 'incore':
        rmg_exception_encountered = run_rmg_incore(rmg_input_file_path=rmg_input_file_path,
                                                   verbose=verbose,
                                                   max_iterations=max_iterations,
                                                   walltime=walltime,
                                                   timeout_record=timeout_record,
                                                   )
        if fix_cantera_model:
            fix_cantera_model_files(rmg_path=os.path.dirname(rmg_input_file_path))
        return rmg_exception_encountered
    elif rmg_execution_type == 'local':
        runner_counter = 0
        rmg_errors = list()
        converged, run_rmg = False, True
        while run_rmg:
            runner_counter += 1
            project_directory = os.path.abspath(os.path.dirname(rmg_input_file_path))
            job_id = run_rmg_in_local_queue(project_directory=project_directory,
                                            logger=logger,
                                            memory=new_memory,
                                            cpus=cpus,
                                            verbose=verbose,
                                            max_iterations=max_iterations,
                                            restart_rmg=restart_rmg,
                                            t3_project_name=t3_project_name,
                                            )
            while job_id in check_running_jobs_ids(cluster_soft=LOCAL_CLUSTER_SOFTWARE):
                time.sleep(120)
            converged, error = rmg_job_converged(project_directory=project_directory)
            rmg_log_path = os.path.join(project_directory, 'RMG.log')
            stopped_at_walltime = os.path.isfile(rmg_log_path) and find_rmg_walltime_stop(rmg_log_path) is not None
            if stopped_at_walltime:
                logger.info('RMG stopped at its own wall time; not re-submitting it.')
            err_path = os.path.join(project_directory, 'err.txt')
            if os.path.isfile(err_path):
                os.rename(err_path, os.path.join(project_directory,
                                                 f'err_{datetime.datetime.now().strftime("%b%d_%Y_%H:%M:%S")}.txt'))
            rmg_errors.append(error)
            if not converged:
                if error is not None:
                    logger.info(f'RMG crashed with the following error:\n{error}')
                new_memory = get_new_memory_for_an_rmg_run(job_log_path,
                                                           logger=logger,
                                                           )
            run_rmg = not converged \
                      and not stopped_at_walltime \
                      and new_memory is not None \
                      and runner_counter < MAX_RMG_RUNS_PER_ITERATION \
                      and not(len(rmg_errors) >= 2 and error is not None and error == rmg_errors[-2])
            restart_rmg = False if error is not None and 'Could not find one or more of the required files/directories ' \
                                                         'for restarting from a seed mechanism' in error else True
        if fix_cantera_model:
            fix_cantera_model_files(rmg_path=os.path.dirname(rmg_input_file_path))
        return not converged
    else:
        logger.warning(f'Expected either "incore" or "local" execution type for RMG, got {rmg_execution_type}.\n'
                       f'Not executing RMG.')
        return True


def get_new_memory_for_an_rmg_run(job_log_path: str,
                                  logger: Logger,
                                  ) -> int | None:
    """
    If an RMG job crashed due to too few or too much memory, compute a new desired memory for the run.
    Note that only on HTCondor there's a cap memory constraint rule that the job must consume at least 20%
    of the allocated memory within the first 30 min of the run, otherwise it is terminated.

    Args:
        job_log_path (str): The path to the ``job.log`` file created on an HTCondor scheduler.
        logger (Logger): The T3 Logger object instance.

    Returns:
        Optional[int]: The recommended memory value in MB.
    """
    global MEM
    new_mem = None
    if os.path.isfile(job_log_path):
        with open(job_log_path) as f:
            lines = f.readlines()
        for line in lines:
            # "Job Is Wasting Memory using less than 20 percent of requested Memory"
            if 'using less than 20 percent of requested' in line:
                mem = None
                for line_ in lines:
                    # 1852  -  MemoryUsage of job (MB)
                    if 'MemoryUsage of job (MB)' in line_:
                        mem = int(line_.split()[0])
                        new_mem = int(mem * 4.5)  # Must be less than mem * 5 to avoid the 20% rule.
                if mem is not None:
                    logger.info(f'RMG job terminated due to 20% memory rule, was {mem / 1000:.2f} GB')
                break
            # "MEMORY EXCEEDED"
            if 'memory exceeded' in line.lower():
                mem = None
                for line_ in lines:
                    # 14361  -  MemoryUsage of job (MB)
                    if 'MemoryUsage of job (MB)' in line_:
                        mem = int(line_.split()[0])
                        new_mem = int(mem * 3)
                if mem is not None:
                    logger.info(f'RMG job terminated since more memory is needed, was {mem / 1000:.2f} GB')
                break
    new_mem = min(new_mem, settings['servers']['local']['max mem'] * 1000) if new_mem is not None else MEM
    logger.info(f'Setting RMG job memory to {new_mem / 1000:.2f} GB')
    return new_mem


def backup_rmg_files(project_directory: str):
    """
    Backup the RMG files before restarting from seed.

    Args:
        project_directory (str): The path to the RMG folder.
    """
    restart_backup_dir = os.path.join(project_directory,
                                      f'restart_backup_{datetime.datetime.now().strftime("%b%d_%Y_%H-%M-%S")}')
    chemkin_folder_path = os.path.join(restart_backup_dir, 'chemkin')
    os.makedirs(chemkin_folder_path, exist_ok=True)
    files = ['RMG.log',
             os.path.join('chemkin', 'chem_annotated.inp'),
             os.path.join('chemkin', 'chem_edge_annotated.inp'),
             ]
    folders = ['pdep']
    for file in files:
        if os.path.exists(os.path.join(project_directory, file)):
            shutil.copy(src=os.path.join(project_directory, file),
                        dst=os.path.join(restart_backup_dir, file))
    for folder in folders:
        if os.path.exists(os.path.join(project_directory, folder)):
            shutil.copytree(src=os.path.join(project_directory, folder),
                            dst=os.path.join(restart_backup_dir, folder))


def fix_cantera_model_files(rmg_path: str) -> None:
    """
    Fix Cantera model files emitted by RMG (resolve mislabeled duplicates, drop
    invalid-rate-coefficient reactions, etc.).

    Args:
        rmg_path (str): The path to the RMG folder.
    """
    fix_cantera(model_path=os.path.join(rmg_path, 'cantera_from_ck', 'chem_annotated.yaml'))
    fix_cantera(model_path=os.path.join(rmg_path, 'cantera_from_ck', 'chem.yaml'))


@dataclass(frozen=True)
class ArkaneJobResult:
    """
    The outcome of ``run_arkane_job``.

    Truth-y exactly when the job succeeded (``__bool__`` below), so every caller that treated the
    old plain-``bool`` return as a truth value keeps working unchanged; what the object adds is the
    DIAGNOSIS a bool could not carry -- most importantly whether a failure was a deadline overrun
    (``timed_out``), which a caller must be able to distinguish from "Arkane ran and failed"
    without parsing a reason string.

    Args:
        succeeded (bool): Whether the job succeeded (produced its required artifact, with no
                          run/timeout failure).
        timed_out (bool): Whether the job overran its ``timeout`` deadline and was killed.
        reason (str, optional): A human-readable diagnosis when ``succeeded`` is False.
    """
    succeeded: bool
    timed_out: bool = False
    reason: str | None = None

    def __bool__(self) -> bool:
        """
        Returns:
            bool: Whether the job succeeded.
        """
        return self.succeeded


# The interpreter script the ``timeout`` path of ``run_arkane_job`` runs in its own process:
# exactly the same ARC entry point (``arc.statmech.arkane.run_arkane``) the in-process path calls,
# so the two paths cannot drift on HOW Arkane is invoked -- only on WHERE (a killable session vs.
# this process).
_ARKANE_SUBPROCESS_SCRIPT = (
    'import sys\n'
    'from arc.statmech.arkane import run_arkane\n'
    'run_arkane(statmech_dir=sys.argv[1])\n'
)

# How long a timed-out Arkane process group is given to exit on SIGTERM before it is SIGKILLed.
_ARKANE_KILL_GRACE_SECONDS = 10


def _spawn_arkane_subprocess(output_directory: str) -> subprocess.Popen:
    """
    Spawn ``arc.statmech.arkane.run_arkane`` in its own interpreter and its own process SESSION.

    ``start_new_session=True`` is the load-bearing part: ARC's ``run_arkane`` shells out through
    ``bash -lc`` and ``conda run`` (arc/statmech/arkane.py), so the actual Arkane interpreter is a
    grandchild -- killing only the direct child would orphan it, still writing into the run
    directory. A fresh session makes the child a process-group leader whose pgid covers every
    descendant, so ``_kill_process_group`` can take the whole tree down at once.

    Kept as a module-level helper (rather than inlined) so tests can substitute a controllable
    process without re-implementing the wait/kill/reap logic under test.

    Args:
        output_directory (str): The directory containing ``input.py``, passed to ``run_arkane``.

    Returns:
        subprocess.Popen: The spawned process (its pid == its pgid, per the new session).
    """
    return subprocess.Popen(
        [sys.executable, '-c', _ARKANE_SUBPROCESS_SCRIPT, output_directory],
        start_new_session=True,
    )


def run_arkane_job(input_file: str,
                   output_directory: str,
                   logger: Logger | None = None,
                   required_artifact: str = os.path.join('sensitivity', 'sa_coefficients.yml'),
                   timeout: float | None = None,
                   ) -> ArkaneJobResult:
    """
    Run an Arkane job.

    With ``timeout=None`` (the default), ARC's ``run_arkane`` is called in-process, exactly as
    before. With a ``timeout``, the SAME ARC entry point runs in its own interpreter in its own
    process session instead, because an in-process call cannot be killed at all: ARC reaches
    ``subprocess.run`` (arc/job/local.py) with no ``timeout=`` and no Popen/PID exposed to any
    caller, and a Python thread cannot be killed either -- an earlier in-adapter attempt to wrap
    the call in a ThreadPoolExecutor could only relabel the outcome while Arkane kept running and
    kept writing into a run directory already declared failed. Spawning the process ourselves is
    what makes a deadline enforceable: on overrun the whole process group (the ``conda run`` bash
    wrapper AND the Arkane interpreter under it) is SIGTERMed, then SIGKILLed, then reaped.

    A deadline overrun is reported as a falsy result with ``timed_out=True`` -- never raised --
    so a caller assembling a run record gets a recordable failure, not an exception that destroys
    the record.

    Args:
        input_file (str): The path to the Arkane input file.
        output_directory (str): The path to the output directory.
        logger (Logger, optional): The logger object.
        required_artifact (str, optional): A path, relative to ``output_directory``, naming the
                                           artifact that Arkane must (re)write for the job to be
                                           considered successful. Deleted before the run (if
                                           present) and required to exist afterward. Defaults to
                                           the SA job's ``sensitivity/sa_coefficients.yml``, so
                                           this is a no-op for all existing callers.
        timeout (float, optional): The wall-clock deadline, in seconds, for the Arkane process.
                                   ``None`` (the default) preserves the historical in-process,
                                   unbounded call.

    Raises:
        ValueError: If ``required_artifact`` is an absolute path, or resolves (after ``..`` and
                    symlink resolution) to a location outside ``output_directory``. The joined
                    path is deleted before the run, so an unconfined value would delete an
                    arbitrary file elsewhere on the filesystem. Also if ``timeout`` is given and
                    is not a positive finite number of seconds -- an unenforceable deadline
                    (zero, negative, inf, nan, or a non-number) silently meaning "no deadline"
                    would be worse than refusing it.

    Returns:
        ArkaneJobResult: The outcome; truthy exactly when the job succeeded, so callers treating
                        it as the historical plain bool keep working.
    """
    from arc.statmech.arkane import run_arkane

    # Checked before ANY side effect (the artifact deletion below), like the required_artifact
    # confinement checks: an invalid deadline is an argument error about this call, not a run
    # outcome. bool is excluded explicitly because it is an int subclass, so timeout=True would
    # otherwise be accepted as a 1-second deadline nobody asked for.
    if timeout is not None:
        if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) \
                or not math.isfinite(timeout) or timeout <= 0:
            raise ValueError(f"The 'timeout' argument must be a positive finite number of seconds, or None "
                             f"for no deadline, got {timeout!r} of type {type(timeout).__name__}.")

    # Confine the artifact path to output_directory BEFORE any side effect: the joined path is
    # deleted below, so a traversal value ('../important.yml') or an absolute value (which makes
    # os.path.join discard output_directory entirely) would otherwise delete a file outside the
    # job directory.
    if os.path.isabs(required_artifact):
        raise ValueError(f"The 'required_artifact' argument must be a path relative to the output "
                         f"directory, got the absolute path '{required_artifact}'.")
    resolved_output_directory = os.path.realpath(output_directory)
    artifact_path = os.path.join(output_directory, required_artifact)
    resolved_artifact_path = os.path.realpath(artifact_path)
    if resolved_artifact_path == resolved_output_directory \
            or os.path.commonpath([resolved_output_directory, resolved_artifact_path]) != resolved_output_directory:
        raise ValueError(f"The 'required_artifact' argument must resolve to a path strictly inside "
                         f"the output directory '{output_directory}', got '{required_artifact}' "
                         f"which resolves to '{resolved_artifact_path}'.")

    # Ensure output directory exists
    if not os.path.exists(output_directory):
        os.makedirs(output_directory)

    # run_arkane expects the input file to be named 'input.py' inside the directory.
    target_input = os.path.join(output_directory, 'input.py')

    if os.path.abspath(input_file) != os.path.abspath(target_input):
        shutil.copyfile(input_file, target_input)

    # Check for success by looking for the required artifact, which is the actual product of a
    # successful Arkane job. Neither output.py nor a stale artifact is evidence of anything: both
    # can survive from a previous run. Rather than relying on a timestamp comparison (racy under
    # coarse filesystem mtime granularity, and meaningless if the clock or filesystem lies),
    # delete any pre-existing file before invoking Arkane and simply require that Arkane itself
    # (re)wrote it. ``artifact_path`` was computed (and confined to ``output_directory``) above.
    if os.path.isfile(artifact_path):
        os.remove(artifact_path)

    if timeout is None:
        try:
            run_arkane(statmech_dir=output_directory)
        except Exception as e:
            reason = f'Arkane run failed with error: {e}'
            if logger:
                logger.error(reason)
            return ArkaneJobResult(succeeded=False, reason=reason)
    else:
        process = _spawn_arkane_subprocess(output_directory=output_directory)
        try:
            process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            _kill_process_group(process, grace_period=_ARKANE_KILL_GRACE_SECONDS)
            reason = (f'Arkane run in {output_directory} timed out after {timeout} s; its process '
                      f'group was killed (SIGTERM, then SIGKILL after {_ARKANE_KILL_GRACE_SECONDS} s) '
                      f'so nothing keeps writing into the run directory after this verdict.')
            if _process_group_is_alive(process.pid):
                reason = (f'Arkane run in {output_directory} timed out after {timeout} s; its process '
                          f'group was sent SIGTERM, then SIGKILL after {_ARKANE_KILL_GRACE_SECONDS} s, but '
                          f'members of the group may still be present and may still write into the run directory.')
            if logger:
                logger.error(reason)
            return ArkaneJobResult(succeeded=False, timed_out=True, reason=reason)
        if process.returncode != 0:
            # Mirrors the in-process path's except-clause: a run that died is a failure regardless
            # of what artifacts it may have left behind. NOT labelled a timeout -- the deadline was
            # met, the process failed on its own.
            reason = f'Arkane run failed (exit status {process.returncode}).'
            if logger:
                logger.error(reason)
            return ArkaneJobResult(succeeded=False, reason=reason)

    if not os.path.isfile(artifact_path):
        reason = f'The Arkane job in {output_directory} did not produce {artifact_path}.'
        if logger:
            logger.error(reason)
        return ArkaneJobResult(succeeded=False, reason=reason)
    return ArkaneJobResult(succeeded=True)


def run_rmg_sa_incore(rmg_input_file_path: str,
                      chemkin_file_path: str,
                      species_dict_path: str,
                      output_path: str,
                      observables: list[str] | None = None,
                      threshold: float = 1e-3,
                      ) -> tuple[bool, str | None]:
    """
    Run RMG Sensitivity Analysis incore under the rmg_env.
    """
    project_directory = os.path.abspath(os.path.dirname(rmg_input_file_path))
    script_path = os.path.join(os.path.abspath(os.path.dirname(__file__)), 'rmg_incore_sa.py')

    rmg_input_file_path = os.path.abspath(rmg_input_file_path)
    chemkin_file_path = os.path.abspath(chemkin_file_path)
    species_dict_path = os.path.abspath(species_dict_path)
    output_path = os.path.abspath(output_path)

    obs_str = ""
    if observables:
        obs_str = f"-obs {' '.join(shlex.quote(o) for o in observables)}"

    inner_cmd = (f'python {script_path} '
                 f'-i {rmg_input_file_path} '
                 f'-c {chemkin_file_path} '
                 f'-d {species_dict_path} '
                 f'-o {output_path} '
                 f'-t {threshold} '
                 f'{obs_str} '
                 f'> >(tee -a sa_out.txt) 2> >(tee -a sa_err.txt >&2)')
    shell_script = _rmg_env_shell_script(project_directory, inner_cmd)

    execute_command(shell_script, shell=True, no_fail=True, executable='/bin/bash')

    if os.path.isfile(output_path):
        return True, None

    error_msg = "Unknown error"
    err_file = os.path.join(project_directory, 'sa_err.txt')
    if os.path.isfile(err_file):
        with open(err_file) as f:
            error_msg = f.read()
    return False, error_msg
