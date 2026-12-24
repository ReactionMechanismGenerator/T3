"""
Read ARC's per-species detail file (``<ARC project>/output/status.yml``) for the failure report.

This is a reporting path only: nothing here may raise or influence the T3 workflow.
"""

import os

import yaml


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
    return 'ARC recorded no incomplete job type and no error'
