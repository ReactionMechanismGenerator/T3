"""
Read what ARC recorded about each species: why it failed (``<ARC project>/output/status.yml``), and
whether its thermo may be relied on (``<ARC project>/output/output.yml``). The latter also says for
which reactions ARC has no rate.

The failure causes are for reporting only. The thermo marks also decide whether T3 counts a species
as refined. Nothing here may raise.
"""

import os

import yaml


# The fields of a species record in ARC's output.yml that can mark its thermo as not reliable.
THERMO_MARK_FIELDS = ('aec_method_mismatch', 'conformer_verified', 'conformer_change_pending')
# What is said of a species for which ARC's status.yml names nothing that went wrong.
NOTHING_RECORDED = 'ARC recorded no incomplete job type and no error'
# What is said of a species that converged in ARC and has no thermo, if ARC recorded no failure of the thermo step.
NO_THERMO_WITHOUT_A_CAUSE = "ARC computed no thermo, cause unknown: ARC's log may name it"


def read_arc_failure_causes(path: str,
                            labels: list[str],
                            ) -> dict[str, str]:
    """
    Describe, per ARC species label, what ARC recorded about why the species did not converge.

    ARC writes one entry per label holding, among other keys, ``job_types`` (job type to boolean)
    and ``errors`` (free text). ARC initialises every job type to ``False`` at the start, including
    job types that were never requested (``composite``, ``onedmin``), so ``False`` means
    "not completed", not "failed". ARC's ``errors`` text is the authoritative cause; the incomplete
    job types are reported after it as context.

    The function never raises. A missing, unparseable or wrongly shaped file, or a label without an
    entry, yields a ``'cause unavailable: <why>'`` string for that label.

    Args:
        path (str): The path to ARC's ``output/status.yml``.
        labels (list[str]): The ARC species labels to describe.

    Returns:
        dict[str, str]: A one-line cause description per requested label.
    """
    if not os.path.isfile(path):
        return {label: f'cause unavailable: ARC status file not found at {path}' for label in labels}
    try:
        with open(path, 'r') as f:
            content = yaml.safe_load(f)
    except Exception as e:
        return {label: f'cause unavailable: could not parse ARC status file {path} ({type(e).__name__})'
                for label in labels}
    if not isinstance(content, dict):
        return {label: f'cause unavailable: ARC status file {path} is not a mapping' for label in labels}
    return {label: _describe_entry(label, content.get(label)) for label in labels}


def _describe_entry(label: str,
                    entry: object,
                    ) -> str:
    """
    Describe one ARC ``status.yml`` entry as ARC's errors text followed by the incomplete job types.
    If there is nothing to report, a field that is missing or has the wrong type is named as not readable.

    Args:
        label (str): The ARC species label, used when the entry is missing.
        entry (object): The parsed entry; anything other than a dict counts as missing.

    Returns:
        str: The one-line cause description.
    """
    if not isinstance(entry, dict):
        return f'cause unavailable: no entry for {label} in ARC status file'
    parts, unreadable = list(), list()
    errors = entry.get('errors')
    if not isinstance(errors, str):
        unreadable.append('errors')
    elif errors.strip().rstrip(';').strip():
        parts.append(f'ARC errors: {errors.strip().rstrip(";").strip()}')
    job_types = entry.get('job_types')
    if not isinstance(job_types, dict):
        unreadable.append('job_types')
    else:
        incomplete = sorted(str(job_type) for job_type, done in job_types.items() if done is False)
        if incomplete:
            parts.append(f'incomplete job types: {", ".join(incomplete)}')
    if parts:
        return '; '.join(parts)
    if unreadable:
        return f'cause unavailable: {" and ".join(unreadable)} not readable in ARC status file'
    return NOTHING_RECORDED


def read_arc_thermo_marks(path: str) -> tuple[dict[str, str], dict[str, str], str | None]:
    """
    Read which species ARC marked as having a thermo that is not reliable, and why.

    The function never raises. A file or a field that cannot be read is no mark; the returned text
    names it. ARC versions that do not write these fields at all are thus supported.

    Args:
        path (str): The path to ARC's ``output/output.yml``.

    Returns:
        tuple[dict[str, str], dict[str, str], str | None]:
            - The marks: the causes, joined by ``'; '``, per label of a marked species.
            - The cause per label of a species for which ARC's thermo step failed, or that converged in ARC and has a
              thermo of ``None``. ARC writes this ``None`` also for a species that did not converge: its jobs are the
              cause then, and it is not named here.
            - One line that says what could not be read, ``None`` if everything was read.
    """
    marks, thermo_failures = dict(), dict()
    if not os.path.isfile(path):
        return marks, thermo_failures, _describe_unread_marks(f'the file {path} was not found')
    try:
        with open(path, 'r') as f:
            content = yaml.safe_load(f)
    except Exception as e:
        return marks, thermo_failures, _describe_unread_marks(f'could not parse {path} ({type(e).__name__})')
    records = content.get('species') if isinstance(content, dict) else None
    if not isinstance(records, list):
        return marks, thermo_failures, _describe_unread_marks(f'{path} has no list of species')

    missing_fields, malformed_records = set(), 0
    for record in records:
        if not isinstance(record, dict) or not isinstance(record.get('label'), str):
            malformed_records += 1
            continue
        missing_fields.update(field for field in THERMO_MARK_FIELDS if field not in record)
        causes = _describe_thermo_marks(record)
        if causes:
            marks[record['label']] = '; '.join(causes)
        failure = record.get('statmech_failure')
        if isinstance(failure, dict) and failure.get('step') == 'thermo':
            thermo_failures[record['label']] = _join_cause('ARC computed no thermo', failure.get('cause'))
        elif record.get('converged') is True and 'thermo' in record and record['thermo'] is None:
            thermo_failures[record['label']] = NO_THERMO_WITHOUT_A_CAUSE

    unread = list()
    if missing_fields:
        unread.append(f'species records in {path} lack '
                      f'{", ".join(field for field in THERMO_MARK_FIELDS if field in missing_fields)}')
    if malformed_records:
        unread.append(f'{malformed_records} species record(s) in {path} have no label or are not a mapping')
    return marks, thermo_failures, _describe_unread_marks('; '.join(unread)) if unread else None


def read_arc_rate_failures(path: str) -> dict[str, str]:
    """
    Read for which reactions ARC recorded that it has no rate.

    The function never raises. A file or a record that cannot be read names no reaction.

    Args:
        path (str): The path to ARC's ``output/output.yml``.

    Returns:
        dict[str, str]: A one-line cause per label of a reaction without a rate.
    """
    try:
        with open(path, 'r') as f:
            content = yaml.safe_load(f)
    except Exception:
        return dict()
    records = content.get('reactions') if isinstance(content, dict) else None
    if not isinstance(records, list):
        return dict()
    return {record['label']: 'ARC computed no rate' for record in records
            if isinstance(record, dict) and isinstance(record.get('label'), str)
            and 'kinetics' in record and record['kinetics'] is None}


def _describe_thermo_marks(record: dict) -> list[str]:
    """
    Describe each mark of one species record of ARC's ``output.yml``.

    Args:
        record (dict): The species record.

    Returns:
        list[str]: One cause per mark, empty if the record has no mark.
    """
    causes = list()
    mismatch = record.get('aec_method_mismatch')
    if mismatch is not None:
        if isinstance(mismatch, dict) and 'sp_method' in mismatch and 'aec_method' in mismatch:
            methods = f'{mismatch["sp_method"]} and {mismatch["aec_method"]}'
        else:
            methods = repr(mismatch)
        causes.append(f'the energy and the atom energies are of two methods: {methods}')
    if record.get('conformer_verified') is False:  # None means that nothing checked it, which is no mark.
        causes.append(_join_cause('a lower conformer is known and was not reached',
                                  record.get('conformer_verified_cause')))
    pending = record.get('conformer_change_pending')
    if isinstance(pending, (int, float)) and pending > 0:
        causes.append('a lower conformer was found and never judged')
    return causes


def _join_cause(description: str,
                cause: object,
                ) -> str:
    """
    Add the cause that ARC recorded, if any, to a description, on one line.

    Args:
        description (str): What happened.
        cause (object): The recorded cause; an empty one or ``None`` is left out.

    Returns:
        str: The description with the cause.
    """
    cause = ' '.join(str(cause).split()) if cause is not None else ''
    return f'{description}: {cause}' if cause else description


def _describe_unread_marks(reason: str) -> str:
    """
    Get the line that T3 logs when it could not read all of ARC's thermo marks.

    Args:
        reason (str): What is missing.

    Returns:
        str: The line.
    """
    return f"Could not read all of ARC's marks on the thermo of species: {reason}. " \
           f"What is missing counts as no mark, T3 then goes by ARC's thermo library only."
