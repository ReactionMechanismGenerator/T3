"""
t3 pdep pes_selection module

What a caller asked the PES loop to compute (``selection`` in its input), and what became of it.

A label is a position in one network file: the next exploration may give the same channel another
one. So a requested label is translated once to a structural key, and each round finds its own
labels from the keys. ``SelectionTracker`` holds the requested entries over the rounds.
"""

from collections import Counter
from dataclasses import dataclass
from typing import NamedTuple

from t3.pdep.parser import PDepNetwork, canonical_channel_pair, strip_rmg_index_suffix
from t3.pdep.pes_rounds import (SKIP_BARRIERLESS, SKIP_NO_TRANSITION_STATE, SKIP_NOT_SELECTED,
                                CandidateSplit, SkippedChannel, _canonical_structure,
                                channel_keys_by_ts_label, structural_channel_key)

KIND_TS = 'transition_state'
KIND_WELL = 'well'

WELL_REASON = 'QM of a well by itself is not built yet'
BARRIERLESS_REASON = 'it is barrierless, so there is no saddle point to compute'
AMBIGUOUS_REASON = ('it has no unique structural key (another entry has the same structure or joins '
                    'the same ends, or a species has no readable structure), so its result could not '
                    'be carried to the next round')


class NotComputed(NamedTuple):
    """A selected entry with no QM at the end of a run: ``identity`` is its channel or structure."""
    label: str
    kind: str
    identity: str
    reason: str


@dataclass(frozen=True)
class SelectedEntry:
    """
    One transition state or well of one network file.

    Attributes:
        label (str): Its label in that file.
        kind (str): ``KIND_TS`` or ``KIND_WELL``.
        identity (str): Its channel or structure, for messages.
        key (tuple): ``(kind, structural key, n)``, the same in every file. ``n`` counts the
            entries before it in the file that have the same structural key.
        unique (bool): Whether the structural key names this entry alone.
    """
    label: str
    kind: str
    identity: str
    key: tuple
    unique: bool

    def __str__(self) -> str:
        return f'{self.label} ({self.identity})'


def network_entries(network: PDepNetwork) -> tuple:
    """Every transition state of a path reaction, then every well, as ``SelectedEntry`` objects."""
    found = list()
    carried = channel_keys_by_ts_label(network)
    for ts_label, path_reactions in network.path_reactions_by_ts().items():
        ends = path_reactions[0].reactants, path_reactions[0].products
        key = structural_channel_key(path_reactions[0], network.species_structures) \
            or canonical_channel_pair(*([strip_rmg_index_suffix(label) for label in end] for end in ends))
        found.append((ts_label, KIND_TS, ' <=> '.join(' + '.join(end) for end in ends), key,
                      ts_label in carried))
    adjlists = {label: network.species_structures.get(label) for label in network.isomers}
    structures = {label: _canonical_structure(text) if text else None for label, text in adjlists.items()}
    for label, structure in structures.items():
        found.append((label, KIND_WELL, structure or 'no readable structure',
                      structure or strip_rmg_index_suffix(label),
                      structure is not None and list(structures.values()).count(structure) == 1))
    entries, seen = list(), Counter()
    for label, kind, identity, key, unique in found:
        entries.append(SelectedEntry(label, kind, identity, (kind, key, seen[kind, key]), unique))
        seen[kind, key] += 1
    return tuple(entries)


def resolve_selection(section, network: PDepNetwork) -> tuple:
    """
    Translate the labels of a ``selection`` list through the file the caller read them in.

    Args:
        section (PESSelectionSection): The validated list.
        network (PDepNetwork): The parsed labels file.

    Returns:
        tuple: One ``SelectedEntry`` per label.

    Raises:
        ValueError: If a label is not in the file, is not a well, or has no unique structural key.
            The message names every such label and the file.
    """
    known = {(entry.kind, entry.label): entry for entry in network_entries(network)}
    entries, problems = list(), list()
    for kind, labels in ((KIND_TS, section.transition_states), (KIND_WELL, section.wells)):
        for label in labels:
            entry = known.get((kind, label))
            if entry is not None and entry.unique:
                entries.append(entry)
            elif entry is not None:
                problems.append(f'{entry}: {AMBIGUOUS_REASON}')
            elif kind == KIND_WELL and label in network.species_labels:
                problems.append(f'{label!r} is a species but not a well (isomer) of that network')
            else:
                problems.append(f'{label!r} is not the label of a {kind.replace("_", " ")} there')
    if problems:
        raise ValueError(f'The PES selection does not match the network file {network.path!r}: '
                         f'{"; ".join(problems)}. To get a file with labels, run PES.py '
                         f'--diagram-only and name its "Final network" in selection.network.')
    return tuple(entries)


class SelectionTracker(object):
    """
    The selected entries of one run, and what became of each.

    Args:
        entries (tuple, optional): The entries of a list. ``None`` means everything: each network
            then adds its own transition states with a saddle point, and its wells.
    """

    def __init__(self, entries: tuple | None = None):
        self.everything = entries is None
        self.entries = {entry.key: entry for entry in entries or ()}
        self.offers = Counter()  # key -> how often it was offered to the runner
        self.failed = dict()     # key -> why its last offer gave no QM
        self.here = None         # key -> entry, in the last explored network
        self.blocked = dict()    # key -> why it cannot be sent, in the last explored network
        self.aside = ''          # what 'all' does not count in that network, for the message

    def observe(self, network: PDepNetwork, skipped: tuple) -> None:
        """Take in a freshly explored network and the skips ``split_qm_candidates`` gave for it."""
        self.here = {entry.key: entry for entry in network_entries(network)}
        by_ts = {entry.label: entry for entry in self.here.values() if entry.kind == KIND_TS}
        barrierless = {skip.ts_label for skip in skipped if skip.classification == SKIP_BARRIERLESS}
        self.blocked = {key: AMBIGUOUS_REASON for key, entry in self.here.items() if not entry.unique}
        self.blocked.update({by_ts[label].key: BARRIERLESS_REASON for label in barrierless})
        if not self.everything:
            return
        for key, entry in self.here.items():
            if self.blocked.get(key) != BARRIERLESS_REASON:
                self.entries.setdefault(key, entry)
        no_saddle = [str(by_ts.get(skip.ts_label, skip.label)) for skip in skipped
                     if skip.classification in (SKIP_BARRIERLESS, SKIP_NO_TRANSITION_STATE)]
        ends = [channel[0] for channel in network.product_channels if len(channel) == 1]
        self.aside = (f' Channels with no saddle point to compute: {", ".join(no_saddle)}.' if no_saddle else '') \
            + (f' One-species product channels, which are not wells (a smaller pes.explore_tol can make '
               f'them wells): {", ".join(ends)}.' if ends else '')

    def absent(self) -> tuple:
        """The entries that the last explored network does not hold."""
        return tuple(entry for key, entry in self.entries.items() if key not in self.here)

    def choose(self, split: CandidateSplit, retry: bool) -> CandidateSplit:
        """
        Keep the candidates to offer now, uncut by the cap; the others become skips.

        Args:
            split (CandidateSplit): This round's split, of the network last observed.
            retry (bool): Whether an entry that failed is offered again. It then stands behind
                every entry that was offered less often.

        Returns:
            CandidateSplit: The candidates to offer, and all skips.
        """
        keys = {entry.label: key for key, entry in self.here.items() if entry.kind == KIND_TS}
        candidates, skipped = list(), list(split.skipped)
        for candidate in split.candidates:
            key, label = keys[candidate.ts_label], candidate.path_reaction.label
            if key not in self.entries:
                reason = 'the selection does not name it'
            else:
                reason = self.blocked.get(key) or (None if retry else self.failed.get(key))
            if reason is None:
                candidates.append(candidate)
                continue
            skipped.append(SkippedChannel(
                label=label, ts_label=candidate.ts_label, classification=SKIP_NOT_SELECTED,
                reason=f"'{label}': transition state {candidate.ts_label} is not sent: {reason}."))
        candidates.sort(key=lambda candidate: self.offers[keys[candidate.ts_label]])
        return CandidateSplit(candidates=tuple(candidates), skipped=tuple(skipped))

    def record_offer(self, candidates: tuple, queued) -> None:
        """Note that these candidates were offered. The reason counts only where no QM came of it."""
        keys = {entry.label: key for key, entry in self.here.items() if entry.kind == KIND_TS}
        for candidate in candidates:
            key = keys[candidate.ts_label]
            self.offers[key] += 1
            self.failed[key] = ('its QM did not converge' if candidate.ts_label in queued
                                else 'it was not sent to ARC, because a species of it has no structure')

    def not_computed(self, computed, unoffered: str) -> tuple:
        """
        The selected entries with no QM.

        Args:
            computed: The structural channel keys whose QM is in hand.
            unoffered (str): The reason of an entry that could be sent but never was.

        Returns:
            tuple: One ``NotComputed`` per entry.
        """
        missing = list()
        for key, entry in self.entries.items():
            if entry.kind == KIND_WELL:
                reason = WELL_REASON
            elif key[1] in computed and key[2] == 0:
                continue
            elif key in self.failed or key in self.blocked:
                reason = self.failed.get(key) or self.blocked[key]
            elif self.here is not None and key not in self.here:
                reason = 'the last explored network does not hold it'
            else:
                reason = unoffered
            missing.append(NotComputed(entry.label, entry.kind, entry.identity, reason))
        return tuple(missing)

    def message(self, missing: tuple) -> str:
        """The end message of a run, given what ``not_computed`` returned."""
        listed = '; '.join(f'{entry.label} ({entry.identity}): {entry.reason}' for entry in missing)
        return (f'{len(self.entries) - len(missing)} of {len(self.entries)} selected entries computed.'
                + (f' Not computed: {listed}.' if missing else '') + self.aside
                + ' The QM of a computed transition state reaches the next network as a fitted '
                  'high-pressure rate, and the QM of a well is not computed yet.')
