#!/usr/bin/env python3
# encoding: utf-8

"""
t3 tests test_examples module

What T3's examples and docs give for ARC is what ARC takes.
"""

import copy
import glob
import os

import pytest
import yaml
from arc.common import read_yaml_file
from arc.level import Level
from arc.main import ARC, process_adaptive_levels

from t3.common import EXAMPLES_BASE_PATH

DOCS = os.path.join(os.path.dirname(EXAMPLES_BASE_PATH), 'docs', 'input_reference.md')


def _qm_blocks():
    """The ``qm`` block that T3 hands to ARC, of each example and of the input reference, by the name of its file."""
    blocks = {f'examples/{os.path.basename(os.path.dirname(path))}/input.yml': read_yaml_file(path).get('qm')
              for path in glob.glob(os.path.join(EXAMPLES_BASE_PATH, '*', 'input.yml'))}
    with open(DOCS) as f:
        text = f.read()
    start = text.index('\nqm:\n')
    blocks['docs/input_reference.md'] = yaml.safe_load(text[start:text.index('\n```', start)])['qm']
    return {name: qm for name, qm in sorted(blocks.items()) if qm and qm.get('adapter') == 'ARC'}


QM_BLOCKS = _qm_blocks()
BY_SIZE = [name for name, qm in QM_BLOCKS.items() if 'adaptive_levels' in qm]


def test_examples_are_found():
    """The tests below cover the block of the docs and all examples that use ARC, three of them with levels by size."""
    assert len(QM_BLOCKS) >= 13
    assert BY_SIZE == ['docs/input_reference.md',
                       'examples/pressure_dependence/input.yml',
                       'examples/with_qm/input.yml']


@pytest.mark.parametrize('name', QM_BLOCKS)
def test_examples_give_arguments_that_arc_takes(tmp_path, name):
    """ARC starts from them without an error. The species are left out: T3 makes them itself."""
    qm = copy.deepcopy(QM_BLOCKS[name])
    arguments = {key: value for key, value in qm.items() if key not in ('adapter', 'species')}
    arc = ARC(project='example', project_directory=str(tmp_path), **arguments)
    assert arc.job_types['opt'] and arc.job_types['freq'] and arc.job_types['sp']


@pytest.mark.parametrize('name', BY_SIZE)
def test_examples_give_levels_by_size_that_arc_takes(name):
    """
    ARC reads them, up to the largest species. The geometry and the frequencies have one level in all ranges, the
    configured one: frequencies are right only at the level of the geometry. The single points differ.
    """
    qm = copy.deepcopy(QM_BLOCKS[name])
    levels = process_adaptive_levels(qm['adaptive_levels'])
    configured = Level(repr=qm['opt_level']).as_dict()
    configured_freq = Level(repr=qm['freq_level']).as_dict()
    assert configured_freq == configured
    single_points = list()
    for atom_range, by_job in levels.items():
        level_of = {job: level.as_dict() for jobs, level in by_job.items() for job in jobs}
        assert set(level_of) == {'opt', 'freq', 'sp'}, atom_range
        assert level_of['opt'] == configured, atom_range
        assert level_of['freq'] == configured, atom_range
        single_points.append(str(by_job[('sp',)]))
    assert len(set(single_points)) == len(levels) > 1
