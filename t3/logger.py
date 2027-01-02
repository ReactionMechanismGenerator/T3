"""
t3 logger module

Using a custom logger to avoid interference with RMG's / ARC's loggers.
"""

import datetime
import logging
import os
import shutil
import time
from collections.abc import Iterator
from contextlib import contextmanager

import arc
from arc.common import get_git_branch, get_git_commit

from t3.common import dict_to_str, t3_path, time_lapse
from t3.version import __version__ as VERSION
from t3.chem import T3Species, T3Reaction, T3Status


class _ModuleMessages(logging.Handler):
    """
    Gives a T3 :class:`Logger` what the modules of T3 write by Python's logging, each message at its level.

    Args:
        logger (Logger): The T3 logger.
    """

    def __init__(self, logger: 'Logger'):
        super().__init__()
        self.logger = logger

    def emit(self, record: logging.LogRecord) -> None:
        """Log one message."""
        levels = ((logging.ERROR, 'error'), (logging.WARNING, 'warning'), (logging.INFO, 'info'))
        level = next((name for number, name in levels if record.levelno >= number), 'debug')
        try:
            self.logger.log(record.getMessage(), level=level)
        except Exception:  # As every handler of Python's logging does: a message that cannot be logged ends no run.
            self.handleError(record)


class Logger(object):
    """
    The T3 Logger class.

    Args:
        project (str): The project name.
        project_directory (str): The project directory path.
        verbose (Optional[int]): The logging level, optional. 10 - debug, 20 - info, 30 - warning.
                                 ``None`` to avoid logging to file.
        t0 (datetime.datetime): Initial time when the project was spawned, stored as a datetime object.

    Attributes:
        project (str): The project name.
        project_directory (str): The project directory path.
        verbose (Optional[int]): The logging level, optional. 10 - debug, 20 - info, 30 - warning.
                                 ``None`` to avoid logging to file.
        t0 (datetime.datetime): Initial time when the project was spawned, stored as a datetime object.
        log_file (str): The path to the log file.
        last_error (str): The text of the last error that was logged, empty if there was none.
    """

    def __init__(self,
                 project: str,
                 project_directory: str,
                 verbose: int | None,
                 t0: datetime.datetime,
                 ):

        self.project = project
        self.project_directory = project_directory
        self.verbose = verbose
        self.t0 = t0
        self.log_file = os.path.join(self.project_directory, 't3.log')
        self.last_error = ''

        if os.path.isfile(self.log_file):
            if not os.path.isdir(os.path.join(os.path.dirname(self.log_file), 'log_archive')):
                os.mkdir(os.path.join(os.path.dirname(self.log_file), 'log_archive'))
            local_time = datetime.datetime.now().strftime("%b%d_%Y_%H:%M:%S")
            log_backup_name = f't3.{local_time}.log'
            shutil.copy(self.log_file, os.path.join(os.path.dirname(self.log_file), 'log_archive', log_backup_name))
            os.remove(self.log_file)

        self.log_header()

    def log(self, message: str, level: str = 'info'):
        """
        Log a message.
    
        Args:
            message (str): The message to be logged.
            level (str, optional): The message level. Controls the prefix and suffix to be added to the message.
                                   Allowed values are: 'info' (default), 'warning', and 'error'.
        """
        if level not in ['info', 'debug', 'warning', 'error', 'always'] and level is not None:
            self.log(f'Got an illegal level argument "{level}"', level='error')
            level = 'info'
        prefix = {'debug': '', 'info': '', 'warning': '\nWARNING: ', 'error': '\n\n\nERROR: ', 'always': ''}
        suffix = {'debug': '', 'info': '', 'warning': '\n', 'error': '\n\n', 'always': ''}
        if isinstance(message, dict):
            message = dict_to_str(message)
        elif not isinstance(message, str):
            message = str(message)
        if level == 'error':
            self.last_error = message
        message = prefix[level] + message + suffix[level] if level is not None else message
        if self.verbose is not None:
            if level == 'debug' and self.verbose <= 10 \
                    or level == 'info' and self.verbose <= 20 \
                    or level == 'warning' and self.verbose <= 30 \
                    or level in ['error', 'always'] \
                    or level is None:
                # print to stdout
                print(message)

                if level is not None:
                    # log to file
                    with open(self.log_file, 'a') as f:
                        f.write(message + '\n')

    @contextmanager
    def module_messages(self) -> Iterator[None]:
        """
        Within this context, also log what the modules of T3 write by Python's logging. Without it, such a warning is
        printed to the error stream only, and an info line nowhere. A message of another package is not taken in.
        With a ``verbose`` of ``None`` nothing is taken in, since nothing would be logged.
        """
        if self.verbose is None:
            yield
            return
        package = logging.getLogger('t3')
        handler, level = _ModuleMessages(self), package.level
        package.addHandler(handler)
        package.setLevel(min(level, self.verbose) if level else self.verbose)
        try:
            yield
        finally:
            package.removeHandler(handler)
            package.setLevel(level)

    def debug(self, message: str):
        """
        Log a debug level message.
        """
        self.log(message=message, level='debug')

    def info(self, message: str):
        """
        Log an info level message.
        """
        self.log(message=message, level='info')

    def warning(self, message: str):
        """
        Log a warning level message.
        """
        self.log(message=message, level='warning')

    def error(self, message: str):
        """
        Log an error level message.
        """
        self.log(message=message, level='error')

    def log_header(self):
        """
        Output a header to the log.
        """
        self.log(f'T3 execution initiated on {time.asctime()}\n\n'
                 f'################################################################\n'
                 f'#                                                              #\n'
                 f'#                  The   Tandem   Tool   (T3)                  #\n'
                 f'#       for automated chemical kinetic model development       #\n'
                 f'#                                                              #\n'
                 f'#                        Version: {VERSION}{" " * (10 - len(VERSION))}                   #\n'
                 f'#                                                              #\n'
                 f'################################################################\n\n',
                 level='always')

        # Extract HEAD git commit from T3
        head, date = get_git_commit(path=t3_path)
        branch_name = get_git_branch(path=t3_path)
        if head != '' and date != '':
            self.log(f'The current git HEAD for T3 is:\n'
                     f'    {head}\n    {date}',
                     level='always')
        if branch_name and branch_name != 'main':
            self.log(f'    (running on the {branch_name} branch)\n',
                     level='always')
        else:
            self.log('\n', level='always')

        # Extract HEAD git commit from ARC, derived from the ARC package actually imported
        # (arc.__file__ and up), so the log records the ARC that ran. Every step here is
        # non-fatal by construction: the helpers return empty strings and never raise, so an ARC
        # installed as a wheel, a missing .git, or an absent git binary logs a note and lets the
        # run continue rather than aborting it. ``__file__`` is read with getattr because a
        # namespace package leaves it None, and os.path.abspath(None) raises a TypeError that
        # would abort the whole run from inside a logging line.
        arc_file = getattr(arc, '__file__', None)
        arc_path = os.path.dirname(os.path.dirname(os.path.abspath(arc_file))) if arc_file else ''
        arc_head, arc_date = get_git_commit(path=arc_path) if arc_path else ('', '')
        arc_branch = get_git_branch(path=arc_path) if arc_path else ''
        if arc_head != '' and arc_date != '':
            self.log(f'The current git HEAD for ARC is:\n'
                     f'    {arc_head}\n    {arc_date}',
                     level='always')
            if arc_branch and arc_branch != 'main':
                self.log(f'    (running on the {arc_branch} branch)\n',
                         level='always')
            else:
                self.log('\n', level='always')
        else:
            self.log(f'Could not determine the git provenance of ARC at '
                     f'{arc_path or "an undeterminable path (arc.__file__ is not set)"}\n',
                     level='always')

        self.log(f'Starting project {self.project}', level='always')

    def log_max_time_reached(self, max_time: str):
        """
        Log that the maximum run time was reached.

        Args:
            max_time (str): The maximum T3 walltime.
        """
        execution_time = time_lapse(self.t0)
        self.log(f'Terminating T3 due to time limit.\n'
                 f'Max time set: {max_time}\n'
                 f'Current run time: {execution_time}\n', level='always')

    def log_footer(self):
        """
        Output a footer to the log.
        """
        execution_time = time_lapse(self.t0)
        self.log(f'\n\n\nTotal T3 execution time: {execution_time}', level='always')
        self.log(f'T3 execution terminated on {time.asctime()}\n', level='always')

    def log_species_to_calculate(self,
                                 species_keys: list[int],
                                 species_dict: dict[int, T3Species],
                                 ):
        """
        Log the species to be calculated.

        Args:
            species_keys (List[int]): The T3 species indices to calculate.
            species_dict (Dict[int, T3Species]): The T3 species dictionary.
        """
        self.log(f'\nSpecies to be calculated ({len(species_keys)}):')
        for key in species_keys:
            self.log(f'{key}: {species_dict[key].qm_label} '
                     f'(reasons: {species_dict[key].reasons})')

    def log_reactions_to_calculate(self,
                                   reaction_keys: list[int],
                                   reaction_dict: dict[int, T3Reaction],
                                   ):
        """
        Log the reactions to be calculated.

        Args:
            reaction_keys (List[int]): The T3 reaction indices to calculate.
            reaction_dict (Dict[int, T3Reaction]): The T3 reactions dictionary.
        """
        self.log(f'\nReactions to be calculated ({len(reaction_keys)}):')
        for key in reaction_keys:
            self.log(f'{key}: {reaction_dict[key].qm_label} '
                     f'(reasons: {reaction_dict[key].reasons})')

    def log_species_summary(self,
                            species_dict: dict[int, T3Species],
                            ):
        """
        Log a summary of the species.

        Args:
            species_dict (Dict[int, T3Species]): The T3 species dictionary.
        """
        self.log('\n\n\nSpecies Summary:\n'
                 '----------------')
        for key, species in species_dict.items():
            smiles = f' "{species.mol.to_smiles()}"' if species.mol else ''
            self.log(f'{key}: {species.qm_label}{smiles} '
                     f'(status: {clean_t3_status(species)})')

    def log_pdep_network_summary(self,
                                 selections: list,
                                 ):
        """
        Log a summary of the PDep network QM-selection decisions.

        Args:
            selections (list): The ``PDepNetworkSelection`` decisions to summarize.
        """
        self.log('\n\n\nPDep Network Summary:\n'
                 '---------------------')
        qualifying = [selection for selection in selections if selection.qualified]
        if not qualifying:
            self.log('No PDep networks qualified for QM refinement.')
            return
        for selection in qualifying:
            strongest = max(selection.uncertain_path_reactions,
                            key=lambda ts: ts.delta_ln_k,
                            default=None)
            evidence = ''
            if strongest is not None:
                comment = strongest.kinetics_comment.splitlines()[0] if strongest.kinetics_comment else ''
                via = f' via {strongest.path_reaction_str}' if strongest.path_reaction_str else ''
                kinetics = f', kinetics: {comment}' if comment else ''
                evidence = (f' (strongest evidence: TS {strongest.ts_label}{via}, '
                           f'delta_ln_k={strongest.delta_ln_k:.3g} at {strongest.condition}{kinetics})')
            self.log(f'{selection.network_id}: {selection.reason()}{evidence}')

    def log_reactions_summary(self,
                              reactions_dict: dict[int, T3Reaction],
                              ):
        """
        Log a summary of the reactions.

        Args:
            reactions_dict (Dict[int, T3Reaction]): The T3 reactions dictionary.
        """
        self.log('\n\nReactions Summary:\n'
                 '------------------')
        for key, reaction in reactions_dict.items():
            self.log(f'{key}: {reaction.qm_label} '
                     f'(status: {reaction.t3_status})')

    def log_missing_sa_summary(self,
                               summaries: dict[int, str],
                               ):
        """
        Log which iterations picked without the sensitivity coefficients of the observables, at any verbosity. Log
        nothing if there are none.

        Args:
            summaries (Dict[int, str]): One line of text per T3 iteration that lacks them.
        """
        self._log_iteration_lines('Picks Without Sensitivity Coefficients', summaries)

    def log_idt_refusals_summary(self,
                                 summaries: dict[int, str],
                                 ):
        """
        Log a summary of the IDT working points without a detected ignition, at any verbosity. Log nothing if there
        are none.

        Args:
            summaries (Dict[int, str]): One line of text per T3 iteration that had such points.
        """
        self._log_iteration_lines('IDT Points Without Ignition', summaries)

    def log_idt_partial_ignitions_summary(self,
                                          summaries: dict[int, str],
                                          ):
        """
        Log a summary of the IDT working points that ran to a later end, since their first run ended far from full
        reaction, at any verbosity. Log nothing if there are none.

        Args:
            summaries (Dict[int, str]): One line of text per T3 iteration that had such points.
        """
        self._log_iteration_lines('IDT Points That Ran to a Later End', summaries)

    def _log_iteration_lines(self,
                             title: str,
                             lines: dict[int, str],
                             ):
        """
        Log a title and one line per T3 iteration, at any verbosity. Log nothing if there is no line.

        Args:
            title (str): The title.
            lines (Dict[int, str]): The line of each T3 iteration that has one.
        """
        if not lines:
            return
        self.log(f'\n\n{title}:\n{"-" * (len(title) + 1)}', level='always')
        for iteration, line in lines.items():
            self.log(f'Iteration {iteration}: {line}', level='always')

    def log_refinement_outcome(self,
                               species_dict: dict[int, T3Species],
                               reactions_dict: dict[int, T3Reaction],
                               ):
        """
        Log which of the species and reactions that T3 asked for were not refined, and why, at any verbosity.
        Also name each species that ARC got again, for a reaction of a later iteration than the one of the species.

        Args:
            species_dict (Dict[int, T3Species]): The T3 species dictionary.
            reactions_dict (Dict[int, T3Reaction]): The T3 reactions dictionary.
        """
        not_refined = [entry for entry in list(species_dict.values()) + list(reactions_dict.values())
                       if entry.t3_status != T3Status.CONVERGED]
        if not_refined:
            lines = [f'Not refined ({len(not_refined)}); RMG uses its own estimate unless the cause says otherwise:']
            for entry in not_refined:
                cause = 'not computed before T3 ended' if entry.t3_status == T3Status.PENDING \
                    else ' '.join(str(entry.status_cause or 'cause unknown').split())
                lines.append(f'{entry.qm_label} (status: {clean_t3_status(entry)}, cause: {cause})')
        elif species_dict or reactions_dict:
            lines = [f'All {len(species_dict)} species and {len(reactions_dict)} reactions '
                     f'that T3 asked for were refined.']
        else:
            lines = ['T3 asked for no species and no reaction.']
        given_again = dict()
        for reaction in reactions_dict.values():
            for key in (reaction.reactant_keys or list()) + (reaction.product_keys or list()):
                if key in species_dict and species_dict[key].created_at_iteration < reaction.created_at_iteration:
                    given_again.setdefault(key, set()).add(reaction.created_at_iteration)
        if given_again:
            lines.append(f'Given to ARC again, for a reaction of a later iteration ({len(given_again)}):')
            for key, iterations in sorted(given_again.items()):
                lines.append(f'{species_dict[key].qm_label} (iteration{"s" if len(iterations) > 1 else ""} '
                             f'{", ".join(str(iteration) for iteration in sorted(iterations))})')
        self.log('\n\n' + '\n'.join(lines), level='always')

    def log_unconverged_species_and_reactions(self,
                                              species_keys: list[int],
                                              species_dict: dict[int, T3Species],
                                              reaction_keys: list[int],
                                              reaction_dict: dict[int, T3Reaction],
                                              iteration: int | None = None,
                                              species_causes: dict[int, str] | None = None,
                                              ):
        """
        Log the unconverged species and reactions.

        Each species line carries the entry's own ``t3_status`` (so failed, pending and skipped
        entries read differently) and, when known, the iteration the species was created at,
        labelled as such to keep it apart from the iteration being reported. ``T3Species.reasons``
        is printed as the selection reason, not as a failure cause.

        Args:
            species_keys (List[int]): The T3 species indices that did not converge.
            species_dict (Dict[int, T3Species]): The T3 species dictionary.
            reaction_keys (List[int]): The T3 reaction indices that did not converge.
            reaction_dict (Dict[int, T3Reaction]): The T3 reactions dictionary.
            iteration (int, optional): The T3 iteration being reported, named in the species heading.
            species_causes (Dict[int, str], optional): A failure cause per species key, as read from
                                                       ARC's ``status.yml``; printed on that species' line.
        """
        if species_keys:
            in_iteration = f' in iteration {iteration}' if iteration is not None else ''
            self.log(f'\nThe following species did not converge{in_iteration}:')
            for key in species_keys:
                species = species_dict[key]
                smiles = f' "{species.mol.to_smiles()}"' if species.mol else ''
                created = f', created at iteration {species.created_at_iteration}' \
                    if species.created_at_iteration is not None else ''
                cause = f', failure cause: {species_causes[key]}' \
                    if species_causes is not None and key in species_causes else ''
                self.log(f'{key}: {species.qm_label}{smiles} '
                         f'(status: {clean_t3_status(species)}{created}{cause}, selected for QM because: {species.reasons})')
        if reaction_keys:
            self.log('\nThe following reactions did not converge:')
            for key in reaction_keys:
                self.log(f'{key}: {reaction_dict[key].qm_label} '
                         f'(reasons: {reaction_dict[key].reasons})')

    def log_args(self, schema: dict):
        """
        Log the arguments used in T3.

        Args:
            schema (dict): All non-default arguments.
        """
        verbose_map = {10: 'debug', 20: 'info', 30: 'warning', None: None}
        schema['verbose'] = verbose_map[schema.get('verbose', 20)]
        self.info(f'\n\nUsing the following arguments:\n\n'
                  f'{dict_to_str(schema)}')


    def _get_converged_and_unconverged_keys(self,
                                            mapping: dict,
                                            ) -> tuple[list[int], list[int]]:
        """
        Get the converged and unconverged keys from a dictionary of species or reactions.

        Args:
            mapping (dict): The dictionary of species or reactions.

        Returns:
            Tuple[List[int], List[int]]: The converged and unconverged keys, respectively.
        """
        converged, unconverged = list(), list()
        for key, obj in mapping.items():
            if obj.t3_status == T3Status.CONVERGED:
                converged.append(key)
            else:
                unconverged.append(key)
        return converged, unconverged


def clean_t3_status(t3_object) -> str:
    """
    Returns a formatted status string for a T3 Species or Reaction.
    Prioritizes the 'SA observable' flag, otherwise cleans the T3Status enum to Title Case.

    Args:
        t3_object (Union[T3Species, T3Reaction]): The object to check.

    Returns:
        str: The cleaned status string (e.g., "SA observable", "Converged").
    """
    status = str(t3_object.t3_status)
    if "T3Status." in status:
        status = status.replace("T3Status.", "")
    return status.title()
