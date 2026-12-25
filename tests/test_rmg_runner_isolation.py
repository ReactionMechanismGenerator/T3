#!/usr/bin/env python3

"""
t3 tests test_rmg_runner_isolation module

T3's own rmg_env launch path (run_rmg_incore, run_rmg_sa_incore) must apply ARC's PYTHONPATH policy:
unset in package mode, RMG_PATH in source mode. The real runners are driven against a fake micromamba
that records what PYTHONPATH the child would see.
"""

import stat

import pytest

from t3.runners import rmg_runner

DECOY = '/decoy/site'
UNSET = '<unset>'


@pytest.fixture
def fake_launcher(tmp_path, monkeypatch):
    """Put a fake micromamba first on PATH with a decoy PYTHONPATH; return the record file it writes."""
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    record = tmp_path / 'pythonpath.txt'
    micromamba = bin_dir / 'micromamba'
    micromamba.write_text(f'#!/bin/bash\necho "${{PYTHONPATH-{UNSET}}}" > {record}\n')
    micromamba.chmod(micromamba.stat().st_mode | stat.S_IXUSR)
    home = tmp_path / 'home'
    home.mkdir()
    monkeypatch.setenv('PATH', f'{bin_dir}:/usr/bin:/bin')
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.setenv('PYTHONPATH', DECOY)
    project = tmp_path / 'project'
    project.mkdir()
    return record, project


def _run_both_runners(project):
    """Launch both runners on a dummy input in ``project``."""
    rmg_runner.run_rmg_incore(str(project / 'input.py'))
    yield 'run_rmg_incore'
    rmg_runner.run_rmg_sa_incore(str(project / 'input.py'), str(project / 'chem.inp'),
                                 str(project / 'species_dictionary.txt'), str(project / 'sa.yml'))
    yield 'run_rmg_sa_incore'


def test_both_runners_drop_a_parent_pythonpath_in_package_mode(fake_launcher, monkeypatch):
    """With ARC's RMG_PATH unset, a decoy PYTHONPATH in T3's process does not reach rmg_env."""
    record, project = fake_launcher
    monkeypatch.setitem(rmg_runner.arc_settings, 'RMG_PATH', None)
    for runner in _run_both_runners(project):
        assert record.read_text().strip() == UNSET, runner
        record.unlink()


def test_both_runners_point_pythonpath_at_a_configured_rmg_path(fake_launcher, monkeypatch):
    """With ARC's RMG_PATH set, the child gets exactly that tree, as ARC's own launcher gives it."""
    record, project = fake_launcher
    monkeypatch.setitem(rmg_runner.arc_settings, 'RMG_PATH', '/src/RMG-Py')
    for runner in _run_both_runners(project):
        assert record.read_text().strip() == '/src/RMG-Py', runner
        record.unlink()


@pytest.mark.parametrize('rmg_path', ["/src/it's/RMG-Py", '/src/my code/RMG-Py'])
def test_shell_script_refuses_an_rmg_path_that_breaks_its_quoting(monkeypatch, rmg_path):
    """The script body is single-quoted; an RMG_PATH that shlex would quote would end it early."""
    monkeypatch.setitem(rmg_runner.arc_settings, 'RMG_PATH', rmg_path)
    with pytest.raises(ValueError):
        rmg_runner._rmg_env_shell_script('/project', 'python x.py')
