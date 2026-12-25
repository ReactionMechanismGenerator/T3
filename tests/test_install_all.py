#!/usr/bin/env python3

"""
t3 tests test_install_all module

Runs the whole of devtools/install_all.sh with stand-ins for conda, git, make and python, in a folder of
the test, to check that every step runs in order and that a step that fails stops the install. Nothing is
installed: the script gets an environment that is written out in full, with HOME in the test's folder.
"""

import os
import shutil
import subprocess

import pytest

from t3.common import t3_path

SCRIPT_PATH = os.path.join(t3_path, 'devtools', 'install_all.sh')
ARC_URL = 'https://github.com/ReactionMechanismGenerator/ARC'

# One stand-in serves as all four tools. It logs "<folder>: <tool> <arguments>", and fails if this is the
# line of the log that the test chose. The two queries about conda itself are answered, but not logged.
STAND_IN = """#!/bin/sh
call="$(basename "$0") $*"
case "$call" in
    "conda info --base") echo "$STAND_IN_BASE"; exit 0 ;;
    "conda env list") echo "$STAND_IN_ENVS"; exit 0 ;;
esac
echo "$(basename "$PWD"): $call" >> "$STAND_IN_LOG"
if [ "$(wc -l < "$STAND_IN_LOG")" -eq "$STAND_IN_FAIL_AT" ]; then
    echo "stand-in: '$call' fails" >&2
    exit 1
fi
case "$call" in
    "git clone "*) mkdir ARC ;;
esac
exit 0
"""

CALLS = {
    'fresh': [
        'T3: conda env create -f devtools/rmg_env.yml',
        'T3: conda env create -f environment.yml',
        'T3: conda activate t3_env',
        f'code: git clone {ARC_URL}',
        'ARC: conda env create -f environment.yml',
        'ARC: conda activate arc_env',
        'ARC: make install-all',
        'ARC: conda deactivate',
        'T3: conda activate t3_env',
        'T3: python devtools/check_rmg_env.py',
    ],
    'update': [
        'T3: conda env update -n rmg_env -f devtools/rmg_env.yml',
        'T3: conda env update -n t3_env -f environment.yml',
        'T3: conda activate t3_env',
        f'ARC: git pull {ARC_URL}',
        'ARC: conda env update -n arc_env -f environment.yml',
        'ARC: conda activate arc_env',
        'ARC: make install-all',
        'ARC: conda deactivate',
        'T3: conda activate t3_env',
        'T3: python devtools/check_rmg_env.py',
    ],
}

# Call number 8, `conda deactivate`, is not a step of the install.
STEPS = [1, 2, 3, 4, 5, 6, 7, 9, 10]


def _run_install(folder, state, fail_at=0):
    """
    Run a copy of install_all.sh in ``folder`` with stand-in tools.

    Args:
        folder (pathlib.Path): An empty folder.
        state (str): 'fresh' if no environment and no ARC folder is there, 'update' if all of them are.
        fail_at (int): The number of the logged call that fails, 0 for none.

    Returns:
        tuple: The exit code, the output (stdout and stderr together), and the list of logged calls.
    """
    t3_folder = folder / 'code' / 'T3'
    (t3_folder / 'devtools').mkdir(parents=True)
    shutil.copy(SCRIPT_PATH, t3_folder / 'devtools' / 'install_all.sh')
    if state == 'update':
        (folder / 'code' / 'ARC').mkdir()

    profile_folder = folder / 'base' / 'etc' / 'profile.d'
    profile_folder.mkdir(parents=True)
    (profile_folder / 'conda.sh').write_text('conda() { command conda "$@"; }\n')

    tools_folder = folder / 'tools'
    tools_folder.mkdir()
    for tool in ('conda', 'git', 'make', 'python'):
        (tools_folder / tool).write_text(STAND_IN)
        (tools_folder / tool).chmod(0o755)

    home = folder / 'home'
    home.mkdir()
    log = folder / 'calls.log'
    log.touch()

    result = subprocess.run(
        ['/bin/bash', 'devtools/install_all.sh'],
        cwd=t3_folder,
        env={'PATH': f'{tools_folder}:/usr/bin:/bin',
             'HOME': str(home),
             'STAND_IN_BASE': str(folder / 'base'),
             'STAND_IN_ENVS': 'base rmg_env t3_env arc_env' if state == 'update' else 'base',
             'STAND_IN_LOG': str(log),
             'STAND_IN_FAIL_AT': str(fail_at)},
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    return result.returncode, result.stdout, log.read_text().splitlines()


@pytest.mark.parametrize('state', ['fresh', 'update'])
def test_install_runs_every_step(tmp_path, state):
    """With no failure, the ten calls run in order and the install ends well."""
    code, output, calls = _run_install(tmp_path, state)
    assert calls == CALLS[state]
    assert 'No such file' not in output
    assert code == 0


@pytest.mark.parametrize('state', ['fresh', 'update'])
@pytest.mark.parametrize('step', STEPS)
def test_install_stops_at_the_step_that_fails(tmp_path, step, state):
    """A step that fails is the last call, the exit code is not 0, and the last line is the error."""
    code, output, calls = _run_install(tmp_path, state, fail_at=step)
    print(output)  # shown by pytest if the test fails, or with -s
    assert calls == CALLS[state][:step]
    assert code != 0
    assert output.splitlines()[-1].startswith('Error: ')


@pytest.mark.parametrize('state, own_text, other_text', [
    ('fresh', 'clone ARC next to T3', 'git pull'),
    ('update', 'git pull in the ARC folder next to T3', 'clone ARC next to T3'),
])
def test_a_failed_clone_and_a_failed_pull_have_their_own_text(tmp_path, state, own_text, other_text):
    """Each failure is named as what it is, and only a failed pull points to the manual installation."""
    _, output, _ = _run_install(tmp_path, state, fail_at=4)
    print(output)  # shown by pytest if the test fails, or with -rP
    last_line = output.splitlines()[-1]
    assert own_text in last_line
    assert other_text not in output
    assert ('Option 2: Manual installation' in last_line) == (state == 'update')
    # The text must not send a user to a command that can drop their own work.
    for word in ('reset', 'stash', 'checkout', 'rebase', 'force'):
        assert word not in last_line


def test_the_manual_installation_is_in_the_documentation():
    """The heading that the text of a failed pull names is in the installation page."""
    with open(os.path.join(t3_path, 'docs', 'installation.md')) as f:
        assert '### Option 2: Manual installation' in f.read().splitlines()


def test_the_manual_installation_has_the_arc_steps_of_the_script():
    """The page creates arc_env and then runs ARC's own install, as the script does, after rmg_env exists."""
    with open(os.path.join(t3_path, 'docs', 'installation.md')) as f:
        page = f.read().splitlines()
    heading = "#### Create the ARC conda environment and install ARC's tools"
    assert heading in page
    start = page.index(heading)
    assert page.index('#### Create the RMG conda environment') < start

    # Only the code block counts: the text below it names `make install-all` too.
    block_start = page.index('```bash', start)
    block = page[block_start + 1:page.index('```', block_start)]
    assert not any(line.startswith('#') for line in page[start + 1:block_start])  # the block is of this section
    create, install = 'mamba env create -f environment.yml', 'make install-all'
    assert create in block
    assert install in block
    assert block.index(create) < block.index(install)

    with open(SCRIPT_PATH) as f:
        script = f.read()
    assert 'env create -f environment.yml' in script
    assert 'make install-all ||' in script
