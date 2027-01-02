"""Tests for t3.pdep.pes_selection, on real vendored networks."""

import dataclasses
import os

import pytest

from t3.common import TEST_DATA_BASE_PATH
from t3.pdep.parser import parse_pdep_network_file
from t3.pdep.pes_rounds import split_qm_candidates
from t3.pdep.pes_selection import (AMBIGUOUS_REASON, BARRIERLESS_REASON, KIND_TS, KIND_WELL,
                                   WELL_REASON, SelectionTracker, network_entries,
                                   resolve_selection)
from t3.schema import PESSelectionSection

# Two real explorations of the CHO2 surface, which number the same channels differently.
_FULL = os.path.join(TEST_DATA_BASE_PATH, 'pdep_barrierless_real', 'network0_full_cho2.py')
_REDUCED = os.path.join(TEST_DATA_BASE_PATH, 'pdep_hybrid', 'cho2_round0', 'source_network0_reduced.py')


def _with_a_second_ts_between_the_ends_of(network, ts_label):
    """The network plus ``TS99``, which joins the same two ends as ``ts_label``."""
    twin = dataclasses.replace(network.path_reactions_by_ts()[ts_label][0], label='reaction99',
                               transition_state='TS99')
    return dataclasses.replace(network, path_reactions=network.path_reactions + (twin,))


def test_a_label_follows_its_channel_into_a_renumbered_network():
    """The same channel under two labels in two files resolves to one key."""
    entries = resolve_selection(
        PESSelectionSection(transition_states=['TS1', 'TS4'], wells=['[O]C=O(4)']),
        parse_pdep_network_file(_FULL))
    labels_there = {entry.key: entry.label
                    for entry in network_entries(parse_pdep_network_file(_REDUCED))}
    assert [(entry.label, labels_there[entry.key]) for entry in entries] == \
        [('TS1', 'TS3'), ('TS4', 'TS2'), ('[O]C=O(4)', '[O]C=O(1)')]
    assert str(entries[1]) == 'TS4 ([O]C=O(4) <=> O=[C]O(3))'


def test_an_unknown_label_is_an_error_that_names_it():
    with pytest.raises(ValueError) as raised:
        resolve_selection(PESSelectionSection(transition_states=['TS1', 'TS99'], wells=['[O]C=O(77)']),
                          parse_pdep_network_file(_FULL))
    for text in ("'TS99'", "'[O]C=O(77)'", _FULL):
        assert text in str(raised.value)
    assert "'TS1'" not in str(raised.value)


def test_a_species_that_is_not_an_isomer_is_not_a_well():
    """A species of a two-species channel, and the bath gas."""
    network = parse_pdep_network_file(_FULL)
    assert {'CO2(11)(2)', 'Ar'} <= set(network.species_labels)
    with pytest.raises(ValueError) as raised:
        resolve_selection(PESSelectionSection(wells=['CO2(11)(2)', 'Ar']), network)
    assert "'CO2(11)(2)' is a species but not a well (isomer)" in str(raised.value)
    assert "'Ar' is a species but not a well (isomer)" in str(raised.value)


def test_a_listed_ts_with_no_unique_key_is_an_error():
    """Two transition states between the same ends cannot be told apart by a list."""
    network = _with_a_second_ts_between_the_ends_of(parse_pdep_network_file(_FULL), 'TS4')
    with pytest.raises(ValueError, match='TS4 .*no unique structural key'):
        resolve_selection(PESSelectionSection(transition_states=['TS4']), network)
    unreadable = dataclasses.replace(
        network, species_structures={label: text for label, text in network.species_structures.items()
                                     if label != '[CH]1OO1(11)'})
    with pytest.raises(ValueError, match='TS6 .*no unique structural key'):
        resolve_selection(PESSelectionSection(transition_states=['TS6']), unreadable)


def test_everything_takes_each_ts_with_a_saddle_point_and_each_well():
    network = parse_pdep_network_file(_FULL)
    tracker = SelectionTracker()
    split = split_qm_candidates(network, frozenset())
    tracker.observe(network, split.skipped)
    chosen = tracker.choose(split, retry=False)
    assert [candidate.ts_label for candidate in chosen.candidates] == ['TS1', 'TS2', 'TS4', 'TS6', 'TS7']
    missing = tracker.not_computed(computed=frozenset(), unoffered='not offered')
    assert [(entry.label, entry.kind) for entry in missing] == \
        [(label, KIND_TS) for label in ('TS1', 'TS2', 'TS4', 'TS6', 'TS7')] + \
        [(label, KIND_WELL) for label in ('O=[C]O(3)', '[O]C=O(4)', '[CH]1OO1(11)')]
    assert {entry.reason for entry in missing if entry.kind == KIND_WELL} == {WELL_REASON}
    message = tracker.message(missing)
    assert 'TS3 (H(34)(1) + [O][C]=O(8) <=> O=[C]O(3))' in message, 'a barrierless channel is named'


def test_everything_does_not_send_a_ts_with_no_unique_key_and_names_it():
    network = _with_a_second_ts_between_the_ends_of(parse_pdep_network_file(_FULL), 'TS4')
    tracker = SelectionTracker()
    split = split_qm_candidates(network, frozenset())
    tracker.observe(network, split.skipped)
    chosen = tracker.choose(split, retry=False)
    assert [candidate.ts_label for candidate in chosen.candidates] == ['TS1', 'TS2', 'TS6', 'TS7']
    assert {skip.ts_label for skip in chosen.skipped if skip.classification == 'not_selected'} == \
        {'TS4', 'TS99'}
    assert {entry.label for entry in tracker.not_computed(frozenset(), 'not offered')
            if entry.reason == AMBIGUOUS_REASON} == {'TS4', 'TS99'}


def test_a_listed_barrierless_ts_is_named_with_its_reason():
    network = parse_pdep_network_file(_FULL)
    tracker = SelectionTracker(resolve_selection(PESSelectionSection(transition_states=['TS3']), network))
    split = split_qm_candidates(network, frozenset())
    tracker.observe(network, split.skipped)
    assert tracker.choose(split, retry=False).candidates == ()
    (missing,) = tracker.not_computed(frozenset(), 'not offered')
    assert missing == ('TS3', KIND_TS, 'H(34)(1) + [O][C]=O(8) <=> O=[C]O(3)', BARRIERLESS_REASON)
