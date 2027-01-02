"""
The tandem tool (T3) for iterative kinetic model generation and refinement

Todo:
    - generate n generations of reactions (circles around the reactants) and get all thermo right
    - parse errors and warnings from the ARC output/status.yml file for failed species
    - modify tolerance interrupt simulation according to tolerance move to core
    - implement Cantera and RMS SA, including global observables
    - determine whether a species should be forbidden or not
    - scan pdep networks and the core, mark non-physical species
    - utilize the uncertainty analysis script
    - SA dict: dump and load for restart, inc. pdep SA
    - Need to instruct ARC which species to save in a thermo library. E.g., when computing a rate coefficient of
      A + OH <=> C + D, we shouldn't store thermo for OH, it's already well-known and our numbers will be inferior.
"""

import ast
import copy
import datetime
import inspect
import os
import re
import shutil
import tempfile
import traceback
from collections import deque
from dataclasses import dataclass
from typing import NamedTuple

import cantera as ct
import yaml

from arc.common import (from_yaml,
                        get_number_with_ordinal_indicator,
                        get_ordinal_indicator,
                        key_by_val,
                        read_yaml_file,
                        save_yaml_file,
                        )
from arc.exceptions import ConverterError, InputError
from arc.main import ARC
from arc.reaction import ARCReaction
from arc.species.species import ARCSpecies, check_label
from arc.species.converter import check_xyz_dict

from t3.chem import T3Species, T3Reaction, T3Status, ThermoMethod
from t3.common import (DATA_BASE_PATH,
                       PROJECTS_BASE_PATH,
                       VALID_CHARS,
                       convert_termination_time_to_seconds,
                       delete_root_rmg_log,
                       determine_concentrations_by_equivalence_ratios,
                       find_matching_equivalence_ratio,
                       format_mixture,
                       format_mixtures_by_equivalence_ratio,
                       get_species_by_label,
                       remove_numeric_parentheses,
                       sa_dict_from_yaml,
                       sa_dict_to_yaml,
                       save_yaml_file as save_yaml_file_ordered,
                       to_chemkin_label,
                       time_lapse,
                       )
from t3.logger import Logger
from t3.pdep.api import save_pdep_budget_record, save_pdep_network_assessments
from t3.pdep.assessment import PDepNetworkAssessment, assessments_record_path
from t3.pdep.barrierless import classify_barrierless
from t3.pdep.budget import apply_pdep_qm_budget, budget_record_path, build_pdep_budget_record
from t3.pdep.cache import (query_rmg_env_rmg_py_version,
                           read_arkane_log_rmg_py_commit,
                           read_arkane_log_rmg_py_version,
                           read_t_grid_clamp_record,
                           validate_sa_cache,
                           write_sa_cache_metadata,
                           )
from t3.pdep.capture import CAPTURE_MANIFEST_FILE_NAME, capture_ts_artifacts, verify_capture
from t3.pdep.discovery import (ARTIFACT_STATUS_MISSING,
                               ARTIFACT_STATUS_USABLE,
                               evaluate_pdep_hybrid,
                               )
from t3.pdep.dof_conformers import extract_dof_conformers
from t3.pdep.hybrid import QMEnergySettings, write_hybrid_network_input_file
from t3.pdep.join import (ARC_TS_LABEL_PREFIX,
                          JOIN_STATUS_ALREADY_PRESENT,
                          JOIN_STATUS_NOT_QUEUED,
                          JOIN_STATUS_QUEUED,
                          TSJoinRecord,
                          arc_ts_label,
                          expected_ts_artifact_path,
                          merge_ts_join_records,
                          read_ts_join_networks,
                          read_ts_join_sidecar,
                          ts_join_sidecar_path,
                          write_ts_join_sidecar,
                          )
from t3.pdep.diagram import T3_PES_DIAGRAM_FILENAME, compute_pes_diagram_data, render_pes_diagram
from t3.pdep.parser import PDepNetwork, parse_pdep_network_e0_file, parse_pdep_network_file
from t3.pdep.reason_codes import (REASON_CODE_STATUS,
                                  REASON_INTERNAL_ERROR,
                                  REASON_NETWORK_DISCOVERY_FAILED,
                                  REASON_NETWORK_INPUT_WRITE_FAILED,
                                  REASON_NETWORK_PARSE_FAILED,
                                  REASON_SA_ALL_METHODS_FAILED,
                                  REASON_SA_OUTPUT_MALFORMED,
                                  REASON_SA_OUTPUT_MISSING,
                                  REASON_SA_OUTPUT_UNREADABLE,
                                  REASON_SA_STRUCTURES_MISSING,
                                  REASON_SPECIES_LABEL_MAPPING_FAILED,
                                  )
from t3.pdep.selector import (CACHE_STATUS_CACHED_VALID,
                              CACHE_STATUS_GENERATED,
                              E0_PERTURBATION_J_PER_MOL,
                              PDepNetworkSelection,
                              resolve_direction_key,
                              select_from_sa_dict_with_diagnostics,
                              select_sensitive_wells,
                              )
from t3.runners.rmg_runner import (RMG_NO_WALLTIME,
                                  ArkaneJobResult,
                                  RMGLogSummary,
                                  RMGTimeoutRecord,
                                  RMGWalltimeStop,
                                  find_rmg_walltime_stop,
                                  get_rmg_execution_type,
                                  get_rmg_time_limits,
                                  newest_rmg_run_completed,
                                  read_newest_rmg_run,
                                  rmg_runner,
                                  run_arkane_job,
                                  )
from t3.schema import InputBase, T3Options
from t3.simulate.adapter import SimulateAdapter
from t3.simulate.factory import _registered_simulate_adapters, simulate_factory
from t3.simulate.sa_check import check_sa_coefficients, get_top_sa_parameters
from t3.utils.cantera_network import SolverStalledError
from t3.utils.fix_cantera import fix_cantera
from t3.utils.arc_status import (NOTHING_RECORDED,
                                 read_arc_failure_causes,
                                 read_arc_rate_failures,
                                 read_arc_thermo_marks,
                                 )
from t3.utils.flux import generate_flux
from t3.utils.libraries import (append_to_rmg_libraries,
                                find_covering_entries,
                                find_covering_thermo,
                                read_kinetics_library_labels,
                                )
from t3.utils.rmg_shim import Entry, parse_rmg_library
from t3.utils.writer import write_pdep_network_file, write_rmg_input_file
from t3.utils.cantera_parser import load_cantera_yaml_file
from t3.utils.uncertainty import is_this_reaction_uncertain


# Version of the ARC finalization marker FORMAT. Bump this whenever finalization gains a step whose
# outputs a restart depends on, so that a marker written by an older finalization (which never
# performed the new step) reads as "not finalized" and the whole finalization is redone -- redoing
# it is recoverable, silently trusting a stale marker is not. Redoing is safe only because EVERY
# step of process_arc_run() is individually idempotent, each for its own reason, not because of any
# single guard: the capture is protected by the authoritative-capture check, the hybrid write is a
# deterministic rewrite from that capture, the ARC-info pass only re-assigns t3_status, the checks of
# ARC's thermo marks and libraries read files that stay and give the same states and causes, and the RMG
# library append skips entries whose label or structure is already in the destination (see
# t3.utils.libraries.append_to_rmg_library, and the idempotency tests in
# tests/test_utils/test_libraries.py). Bumping this version is only safe while that stays true of
# the new step too. The append keeps the entries of the destination, with one exception: in the
# project's own thermo library, an entry that ARC marked in an earlier iteration makes room for a value
# without a mark. A redo finds this value in its place and changes nothing.
# KNOWN LIMITATION: a redo over the marker of an older T3 does not make this exception. The states that it
# finds are those of the same ARC run, so nothing tells it that an entry with another value was a marked one:
# the destination keeps its entry, the new one is dropped, and the state comes from that ARC run alone.
# Before the next bump: a state stored by version 4 may be that of an earlier iteration whose value stayed
# in the library (see T3._keep_earlier_state()), and a redo over its marker would not know that.
# v2: finalization now also writes the hybrid P-dep network inputs; a v1 (unversioned) marker
# predates them.
# v3: finalization now also sets a species whose thermo ARC left out of its library, or marked as not
# reliable, to SKIPPED, and keeps a marked entry out of the shared library; a v2 marker predates this.
# v4: finalization now also sets a reaction whose rate ARC left out of its library to SKIPPED, and stores
# the cause with each species and reaction that is not converged; a v3 marker predates this.
ARC_FINALIZATION_MARKER_VERSION = 4

# Marks "rmg_env has not been asked for its RMG-Py version yet in this run" (None means it was
# asked and could not answer).
_NOT_ASKED = object()
# Leading text of the durable ARC finalization marker. Its presence is what tells a restart that an
# already-terminated ARC run was fully finalized; the content is checked so that an empty or
# truncated file reads as "not finalized" rather than as done. The version token is part of the
# checked prefix (writer and reader share this one constant), so a marker from any OTHER format
# version -- older or newer -- fails the check and finalization is redone rather than skipped. The
# closing parenthesis keeps the match exact: 'v2)' can never prefix-match a hypothetical 'v20)'.
ARC_FINALIZATION_MARKER_TEXT = f'ARC finalization completed (v{ARC_FINALIZATION_MARKER_VERSION})'

# The states of a species that T3 is done with: it is not computed again for its own sake and asks for no further
# iteration. A failed species is among them. T3 gives any of them to ARC again only for a new reaction in which it takes
# part, see T3._queue_species_again().
SETTLED_SPECIES_STATUSES = (T3Status.CONVERGED, T3Status.SKIPPED, T3Status.FAILED)
# The thermo methods that are estimates, for which T3 asks ARC to compute the thermo of a species.
ESTIMATED_THERMO_METHODS = (ThermoMethod.GAV, ThermoMethod.UNKNOWN, ThermoMethod.ML)
# In a reason for computing a species: the user wants no entry of it in ARC's thermo library. The words "no need to
# compute thermo" must not be in it: T3 switches the thermo of a species off by them, see _reasons_switch_thermo_off().
NOT_IN_LIBRARY = 'its thermo is not for the library'


class RMGRunStatus(NamedTuple):
    """
    The state of the RMG run of one T3 iteration, as read from its ``RMG.log``.

    Attributes:
        began (bool): Whether RMG began running.
        terminated (bool): Whether the run is terminal and must not be restarted. True for a run that
                           reached ``MODEL GENERATION COMPLETED`` and for a run that stopped at its wall time.
        walltime_stop (Optional[RMGWalltimeStop]): The stop time if the run stopped at its wall time,
                                                   ``None`` otherwise (including a normally completed run).
    """
    began: bool
    terminated: bool
    walltime_stop: RMGWalltimeStop | None = None


class T3WalltimeExceeded(BaseException):
    """
    Raised by the P-dep SA when ``max_T3_walltime`` runs out before or during a master-equation job.

    Derived from ``BaseException`` so that ``except Exception`` handlers between the P-dep SA and
    ``T3.execute()`` do not catch it.
    """


RMG_STOP_T3_TIMEOUT = 'T3 timeout'
RMG_STOP_RMG_WALLTIME = 'RMG wall time'


class RMGStoppedWithoutModelError(Exception):
    """
    Raised when RMG was stopped before it wrote the Cantera model file that T3 reads.

    Args:
        stop (str): What stopped RMG, ``RMG_STOP_T3_TIMEOUT`` or ``RMG_STOP_RMG_WALLTIME``.
        when (str): When it was stopped, for the message, e.g. ``'after 1200 s'``.
        core_species (Optional[int]): The number of core species at RMG's last save, ``None`` if not known.
        core_reactions (Optional[int]): The number of core reactions at RMG's last save, ``None`` if not known.
        rmg_folder (str): The RMG folder of the iteration.
        model_path (str): The path of the absent model file.
    """

    def __init__(self,
                 stop: str,
                 when: str,
                 core_species: int | None,
                 core_reactions: int | None,
                 rmg_folder: str,
                 model_path: str,
                 ):
        self.stop = stop
        self.core_species = core_species
        self.core_reactions = core_reactions
        self.rmg_folder = rmg_folder
        self.model_path = model_path
        core = 'not known' if core_species is None else f'{core_species} species and {core_reactions} reactions'
        # A restart runs RMG again after T3's timeout, but takes RMG's own stop as final.
        advice = 'raise max_RMG_walltime' if stop == RMG_STOP_T3_TIMEOUT \
            else 'raise max_RMG_walltime and move this folder away, so that a restart runs RMG again'
        super().__init__(f'RMG was stopped by {"T3" if stop == RMG_STOP_T3_TIMEOUT else "its own wall time"} {when} '
                         f'and wrote no model file ({os.path.basename(model_path)}), so T3 does not go on; '
                         f'core size at the last save of RMG: {core}; RMG folder: {rmg_folder}; '
                         f'to get a model, {advice}.')


@dataclass(frozen=True)
class PDepQueueCandidate:
    """
    A qualified P-dep network held back from the QM queue until every network has been evaluated.

    ``determine_species_from_pdep_network()`` evaluates one network per loop pass, but whether a
    network is worth its QM cost is only answerable against the whole field of candidates, not one
    at a time. So the decision is deferred to after the loop, and this carries the three loop-local
    values the queueing step needs and that do not otherwise survive it -- the parsed network, the
    Arkane ``structures`` block, and the file the network was parsed from.

    Attributes:
        network (PDepNetwork): The parsed network.
        selection (PDepNetworkSelection): The qualified decision for this network.
        structures (dict): Network species label -> RMG adjacency list, from the Arkane SA output.
        network_name (str): The network file stem, e.g. ``'network4_2'``.
        network_path (str): The path to the network file that was parsed and examined.
    """
    network: PDepNetwork
    selection: PDepNetworkSelection
    structures: dict
    network_name: str
    network_path: str


@dataclass(frozen=True)
class PDepNetworkAssessmentOutcome:
    """
    Everything one pass of the QM-assessment funnel produced for a single network offer.

    The funnel answers one question -- is this whole network worth refining with QM? -- but the loop
    around it has a second, independent product: species drawn from wells the offering reaction is
    sensitive to. The two have different prerequisites and different lifetimes, so rather than let
    the funnel decide the second question too, it returns what the well analysis would need and the
    caller runs it only if those prerequisites actually survived. ``direction_key`` is the gate:
    it is non-``None`` only when the SA was readable, its ``structures`` block was valid, the species
    labels mapped, and the offering reaction was located in the SA output.

    Attributes:
        assessment (PDepNetworkAssessment): The durable verdict for this offer. Always present --
            every path through the funnel produces one, which is the whole point of it.
        queue_candidate (PDepQueueCandidate, optional): Present only if the network qualified.
        sa_dict (dict, optional): The Arkane sensitivity payload, if it was read and is a mapping.
        labels_map (dict, optional): Network species label -> RMG Chemkin label, if it was built.
        direction_key (str, optional): The key under which ``sa_dict`` holds the offering reaction's
            coefficients, in whichever direction it is stored.
    """
    assessment: 'PDepNetworkAssessment'
    queue_candidate: PDepQueueCandidate | None = None
    sa_dict: dict | None = None
    labels_map: dict | None = None
    direction_key: str | None = None


def _pdep_assessment(reason_code: str,
                     provenance: dict,
                     warnings: list,
                     selection=None,
                     secondary_reason_codes=(),
                     ) -> PDepNetworkAssessment:
    """
    Build one assessment record, deriving the status from the reason code rather than restating it.

    Every construction site in the funnel goes through here so that no site can pair a status with a
    reason code that does not imply it. ``REASON_CODE_STATUS`` already holds that mapping once; the
    record's own validation would catch a disagreement, but only after a caller had invented one.

    Args:
        reason_code (str): The ``t3.pdep.reason_codes`` code naming what happened.
        provenance (dict): The identity and work fields accumulated so far for this offer.
        warnings (list): Human-readable diagnosis gathered along the way.
        selection (PDepNetworkSelection, optional): The selector's record, where there is one.
        secondary_reason_codes (tuple, optional): Further codes that also applied.

    Returns:
        PDepNetworkAssessment: The validated record.
    """
    return PDepNetworkAssessment(status=REASON_CODE_STATUS[reason_code],
                                 reason_code=reason_code,
                                 secondary_reason_codes=tuple(secondary_reason_codes),
                                 selection=selection,
                                 warnings=tuple(warnings),
                                 **provenance)


def _find_network_label(labels_map: dict, spc_label: str) -> str:
    """
    Find the network label for a species, handling ARC label legalization.

    Args:
        labels_map (dict): Network species label -> RMG Chemkin label.
        spc_label (str): The RMG Chemkin label to look up.

    Raises:
        ValueError: If no network label maps to this species.

    Returns:
        str: The network species label.
    """
    try:
        return key_by_val(labels_map, spc_label)
    except ValueError:
        # ARC legalizes '(' -> '[', ')' -> ']'; try reverse lookup with original notation
        original_label = spc_label.replace('[', '(').replace(']', ')')
        if original_label in labels_map:
            return original_label
        raise


def _read_pdep_sa_output(path: str) -> tuple:
    """
    Read an Arkane sensitivity YAML, turning its two documented failures into reason codes.

    Both failures describe the ARTIFACT one master-equation method produced, not the network -- a
    method that reported success and then wrote nothing usable says nothing about whether the next
    method would. So this reports which failure occurred and leaves the decision of what to do next
    to the caller, rather than ending the network here.

    The catches are deliberately narrow. ``InputError`` is what ``arc.common.read_yaml_file`` raises
    for a file that is not there, a YAML/decoding error is what an unparseable one raises, and an
    ``OSError`` is what a present-but-unreadable one raises; anything else coming out of a read is
    not a diagnosis this code has, and must not be dressed up as one.

    ``OSError`` belongs in that list for the same reason ``t3.pdep.cache.validate_sa_cache`` catches
    it: the two run back to back on this path, the cache check having just hashed this very file. A
    file that is unreadable, or unlinked by a concurrent run between the two, is a fact about this
    run's data, and ``sa_output_unreadable`` -- "exists but could not be read" -- is exactly the
    diagnosis for it. Letting it escape instead reaches the outer ``except Exception``, which
    records an ``internal_error`` and re-raises, ending the campaign over one file.

    Args:
        path (str): The sensitivity YAML to read.

    Returns:
        tuple: ``(sa_dict, reason_code, warning)`` -- the loaded payload and ``(None, None)`` on
            success, or ``None`` plus the reason code and a human-readable warning on failure.
    """
    try:
        return read_yaml_file(path), None, None
    except InputError:
        return None, REASON_SA_OUTPUT_MISSING, (f'The PDep sensitivity output {path} does not exist, '
                                                f'although the master-equation job reported success.')
    except (yaml.YAMLError, UnicodeDecodeError) as e:
        return None, REASON_SA_OUTPUT_UNREADABLE, (f'The PDep sensitivity output {path} exists but '
                                                   f'could not be read as YAML: {e}')
    except OSError as e:
        return None, REASON_SA_OUTPUT_UNREADABLE, (f'The PDep sensitivity output {path} exists but '
                                                   f'could not be read: {e}')


def _resolve_pdep_direction_key(selection, sa_dict: dict, network_reaction: str):
    """
    Find the key under which the SA output holds the offering reaction's coefficients.

    The selector resolves this more robustly than an exact string match -- it also handles label
    legalization and a network reaction stored in the opposite direction -- so its resolution is
    re-used when there is one, and the plain lookup is only the fallback for when there is not
    (the network file failed to parse, so the selector never ran).

    Args:
        selection (PDepNetworkSelection, optional): The selector's decision, if it reached one.
        sa_dict (dict): The Arkane sensitivity payload.
        network_reaction (str): The offering reaction in network species labels.

    Returns:
        str, optional: The resolved key, or ``None`` if the reaction is not in the SA output.
    """
    if selection is not None and selection.direction_key is not None:
        return selection.direction_key
    # ``resolve_direction_key`` needs only the SA payload and the reaction string, never the parsed
    # network, so the fallback is the selector's own resolver rather than a plain `in` test. An exact
    # match would silently skip the well analysis for an SA output keyed in the opposite direction or
    # with legalized labels -- the very cases the resolver exists to handle.
    direction_key, _, _ = resolve_direction_key(sa_dict=sa_dict, network_reaction=network_reaction)
    return direction_key


class T3:
    """
    The main T3 class.

    Args:
        project (str): The project name.
        project_directory (str, optional): The project directory. Required through the API, optional through an input
                                           file (will be set to the directory of the input file if not specified).
        verbose (int, optional): The logging level, optional. 10 - debug, 20 - info, 30 - warning, default: 20.
        clean_dir (bool, optional): Whether to delete all existing files (other than input and submit files)
                                    and folders in the project directory prior to execution.
                                    If set to ``True``, the restart feature will not be triggered. Default: ``False``.
        t3 (dict, optional): T3 directives.
        rmg (dict): RMG directives.
        qm (dict, optional): QM directive.

    Attributes:
        project (str): The project name.
        project_directory (str): The project directory. Required through the API, optional through an input file.
        t3 (dict): T3 directives.
        rmg (dict): RMG directives.
        qm (dict, optional): QM directive.
        verbose (int): The logging level.
        t0 (datetime.datetime): Initial time when the project was spawned, stored as a datetime object.
        logger (Logger): The Logger class instance.
        rmg_exceptions_counter (int): Number of times RMG crashed.
        iteration (int): The current iteration number. Iteration 0 is reserved for pre-running ARC,
                         normal iteration numbers begin at 1.
        species (Dict[int, T3Species]): The T3 species dictionary. Keys are T3 species indices.
        reactions (Dict[int, T3Reaction]): The T3 reactions dictionary. Keys are T3 reaction indices.
        paths (dict): Various directory and file paths.
        executed_networks (list): PDep networks for which SA was already executed. Entries are tuples of isomer labels.
        pdep_network_selections (list): Entries are ``PDepNetworkSelection`` decisions of whether each examined
                                        PDep network qualifies for QM refinement.
        pdep_network_assessments (list): Entries are ``PDepNetworkAssessment`` records of what happened to each
                                         examined PDep network, including the ones no decision could be reached
                                         about. Both lists cover one iteration only.
        rmg_walltime_stops (Dict[int, RMGWalltimeStop]): The stop time of every RMG run that stopped at its
                                                         wall time, keyed by T3 iteration. A normally
                                                         completed run has no entry.
        rmg_species (List[T3Species]): Entries are RMG species objects in the model core for a certain T3 iteration.
        rmg_reactions (List[T3Reaction]): Entries are RMG reaction objects in the model core for a certain T3 iteration.
        sa_observables (list): Entries are RMG species labels for the SA observables.
        sa_dict (dict): Dictionary with keys of `kinetics`, `thermo`, and `time`. ``None`` if the simulation of the
                        present iteration gave no coefficients.
        missing_sa_summaries (Dict[int, str]): What the picks lack, keyed by T3 iteration. An iteration has an entry if
                                               T3 went on without the coefficients of the observables.
        idt_refusal_summaries (Dict[int, str]): What was logged on the IDT working points without a detected ignition,
                                                keyed by T3 iteration. An iteration without such points has no entry.
        idt_partial_ignition_summaries (Dict[int, str]): The same for the IDT working points that ran to a later end.
        named_pending_labels (set): The QM labels of the pending species and reactions that a warning of this T3 run
                                    already named.
    """

    def __init__(self,
                 project: str,
                 rmg: dict,
                 t3: dict | None = None,
                 qm: dict | None = None,
                 project_directory: str | None = None,
                 verbose: int = 20,
                 clean_dir: bool = False,
                 ):
        t3 = t3 or {}
        qm = qm or {}
        self.sa_dict = None
        self.sa_dict_idt = None
        self.missing_sa_summaries = dict()
        self.idt_refusal_summaries = dict()
        self.idt_partial_ignition_summaries = dict()
        self.named_pending_labels = set()
        self.sa_observables = list()
        self.t0 = datetime.datetime.now()  # initialize the timer as datetime object

        project_directory = project_directory or os.path.join(PROJECTS_BASE_PATH, project)

        self.schema = InputBase(project=project,
                                project_directory=project_directory,
                                t3=t3,
                                rmg=rmg,
                                qm=qm,
                                verbose=verbose,
                                ).model_dump()

        self.schema_exclude_unset = InputBase(project=project,
                                              project_directory=project_directory,
                                              t3=t3,
                                              rmg=rmg,
                                              qm=qm,
                                              verbose=verbose,
                                              ).model_dump(exclude_unset=True)

        self.project = self.schema['project']
        self.project_directory = self.schema['project_directory']
        self.t3 = self.schema['t3']
        self.rmg = self.schema['rmg']
        self.rmg['database'] = auto_complete_rmg_libraries(database=self.rmg['database'])
        self.qm = self.schema['qm']
        self.verbose = self.schema['verbose']

        if clean_dir and os.path.isdir(self.project_directory):
            self.cleanup()
        if not os.path.isdir(self.project_directory):
            os.makedirs(self.project_directory)

        self.logger = Logger(project=self.project,
                             project_directory=self.project_directory,
                             verbose=self.verbose,
                             t0=self.t0,
                             )
        self.logger.log_args(schema=self.schema_exclude_unset)

        self.rmg_exceptions_counter = 0
        self.rmg_walltime_stops = dict()
        self.iteration = 0
        self.species, self.reactions, self.paths = dict(), dict(), dict()
        self.rmg_species, self.rmg_reactions, self.executed_networks = list(), list(), list()
        self.pdep_network_selections = list()
        self.pdep_network_assessments = list()
        # The network-TS <-> ARC-TS join records accumulated in the current iteration. Reset per
        # iteration alongside the QM queue they describe, since the ARC project directory they are
        # written to is per-iteration.
        self.pdep_ts_join_records = list()
        # The frozen identity of every network the join records reference:
        # network_id -> {source_path, source_sha256, method}. Written to the join sidecar alongside
        # the records, so the post-ARC capture step can vendor the exact network file this
        # iteration's selection examined. Reset per iteration together with the records.
        self.pdep_ts_join_networks = dict()
        # The rmgpy.__version__ rmg_env reports, asked at most once per run (see
        # _rmg_env_rmg_py_version). A sentinel rather than None, since None is a real answer there:
        # "rmg_env could not be asked", which must also be remembered so it is logged only once.
        self._rmg_env_rmg_py_version_memo = _NOT_ASKED

        if self.qm:
            self.check_arc_args()

        if any(self.rmg['model']['core_tolerance'][i + 1] > self.rmg['model']['core_tolerance'][i]
               for i in range(len(self.rmg['model']['core_tolerance']) - 1)):
            self.logger.warning('The RMG tolerances are not in descending order.')
            self.logger.info(f'Got: {self.rmg["model"]["core_tolerance"]}')

        self.compare_amounts_with_equivalence_ratios()
        self.warn_of_ranges_with_equivalence_ratios()
        self.compare_sa_tolerance_with_defaults()
        self.warn_of_an_adapter_that_does_not_run()

    def warn_of_an_adapter_that_does_not_run(self):
        """Log a warning if the adapter computes ignition delay times only, and the input does not ask for them."""
        sensitivity = self.t3['sensitivity']
        if sensitivity is not None and sensitivity['adapter'] in ('CanteraIDT', 'CanteraRCM') \
                and not self._ignition_times_are_asked_for():
            self.logger.warning(f'The simulation adapter {sensitivity["adapter"]} computes ignition delay times only, '
                                f'and the input does not ask for them: no sensitivity analysis is made. To ask for '
                                f"them, give global_observables: ['IDT'].")

    def compare_sa_tolerance_with_defaults(self):
        """
        Log a warning if the user's absolute tolerance of the sensitivity coefficients is looser than the default of an adapter
        that uses it, or so tight that a run of this adapter may crawl. Without a user's value, each adapter takes its own
        default, and there is nothing to compare.
        """
        sensitivity = self.t3['sensitivity']
        if sensitivity is None or sensitivity['atol'] is None:
            return
        atol = sensitivity['atol']
        names = [sensitivity['adapter']] if sensitivity['adapter'] is not None else list()
        if any(go.lower() == 'idt' for go in sensitivity['global_observables'] or list()) and 'CanteraIDT' not in names:
            names.append('CanteraIDT')
        if sensitivity['idt_sa_method'] == 'brute_force':  # The solver gives no coefficients then.
            names = [name for name in names if name not in ('CanteraIDT', 'CanteraRCM')]
        for name in names:
            adapter = _registered_simulate_adapters[name]
            if atol > adapter.default_sa_atol:
                self.logger.warning(f'The atol of the sensitivity block, {atol:g}, is looser than the default of {name}, '
                                    f'{adapter.default_sa_atol:g}. The sensitivity coefficients of trace species can be noise '
                                    f'then, and the choice of species and reactions to calculate may be wrong.')
            elif atol < adapter.sa_atol_may_crawl:
                what = 'may crawl after the ignition; it ends with an error then, if it has no second try at a ' \
                       'looser atol or crawls in that one too' if adapter.energy_on \
                    else 'can take a very long time, and T3 does not end it'
                self.logger.warning(f'The atol of the sensitivity block, {atol:g}, is much tighter than the default of {name}, '
                                    f'{adapter.default_sa_atol:g}. The simulation with sensitivity analysis {what}.')

    def compare_amounts_with_equivalence_ratios(self):
        """
        Log whether the given species amounts are the mixture of one of the equivalence ratios.

        Relevant only if an ignition delay is requested: it is computed for the mixtures of the
        equivalence ratios, with a model that RMG generates for the given amounts. A difference
        may be intended, so it is logged as a warning and T3 goes on.
        """
        sensitivity = self.t3['sensitivity']
        if sensitivity is None or not any(go.lower() == 'idt' for go in sensitivity['global_observables'] or list()):
            return
        species = self.rmg['species']
        given = {spc['label']: spc['concentration'] for spc in species if spc['role'] is not None}
        try:
            mixtures = determine_concentrations_by_equivalence_ratios(species)
        except Exception as e:  # A comparison that cannot be made must not end the run.
            self.logger.info(f'The given amounts were not compared with the equivalence ratios: {e}')
            return
        if mixtures is None:
            return
        if any(isinstance(amount, (list, tuple)) for amount in given.values()):
            self.logger.info(f'The given amounts were not compared with the equivalence ratios, '
                             f'since an amount is a range: {format_mixture(given)}')
            return
        equivalence_ratio = find_matching_equivalence_ratio(species, mixtures)
        if equivalence_ratio is not None:
            self.logger.info(f'The given amounts fit the equivalence ratio {equivalence_ratio} '
                             f'({format_mixture(given)}).')
            return
        self.logger.warning(f'The given amounts fit none of the equivalence ratios.\n'
                            f'RMG generates the model for the given amounts, and the ignition delay is computed '
                            f'for the mixtures of the equivalence ratios.\n'
                            f'  given amounts: {format_mixture(given)}\n'
                            f'{format_mixtures_by_equivalence_ratio(species, mixtures)}')

    def warn_of_ranges_with_equivalence_ratios(self):
        """
        Log a warning if a species with a role has a range of amounts that the ignition delay times do not use.

        The equivalence ratios give their mixtures, from one amount of the fuel: the mean, if the fuel has a range.
        The range of an oxidizer or a diluent is not used at all. A range of a species without a role is refused by
        the schema.
        """
        species = self.rmg['species']
        if not self._ignition_times_are_asked_for() or not any(spc['equivalence_ratios'] for spc in species):
            return
        ranged = {spc['label']: spc for spc in species
                  if spc['role'] is not None and isinstance(spc['concentration'], (list, tuple))}
        if not ranged:
            return
        fuels = [label for label, spc in ranged.items() if spc['role'] == 'fuel']
        others = [label for label in ranged if label not in fuels]
        message = 'The ignition delay times are computed for the mixtures of the equivalence ratios, and not over a ' \
                  'range of amounts.'
        for label in fuels:
            amount = ranged[label]['concentration']
            message += f' For {label} the mean of its range is taken, {sum(amount) / len(amount):g}.'
        if others:
            message += f' The range of {", ".join(others)} is not used: the amount follows from the fuel, the ' \
                       f'equivalence ratio and, for a diluent, its diluent_to_oxidizer_ratio.'
        self.logger.warning(message)

    def as_dict(self) -> dict:
        """
        Generate a dictionary representation of the object's arguments.

        Returns:
            dict: The dictionary representation.
        """
        result = dict()
        result['project'] = self.project
        result['project_directory'] = self.project_directory
        result['verbose'] = self.verbose
        result['t3'] = self.t3
        result['rmg'] = self.rmg
        result['qm'] = self.qm
        return result

    def write_t3_input_file(self,
                            path: str | None = None,
                            all_args: bool = False,
                            ) -> None:
        """
        Save the current **arguments** (not all attributes) as a T3 input file.
        Useful for creating an input file using the API.

        Args:
             path (str, optional): The full path for the generated input file,
                                   or to the folder where this file will be saved under a default name.
                                   If ``None``, the input file will be saved to the project directory.
             all_args (bool, optional): Whether to save all arguments in the generated input file
                                        including all default values. Default: ``False``.
        """
        if path is None:
            path = os.path.join(self.project_directory, 'T3_auto_saved_input.yml')
        if os.path.isdir(path):
            path += '/' if path[-1] != '/' else ''
            path += 'T3_auto_saved_input.yml'
        base_path = os.path.dirname(path)
        if not os.path.isdir(base_path):
            os.makedirs(base_path)
        self.logger.info(f'\n\nWriting input file to {path}')
        save_yaml_file(path=path, content=self.schema if all_args else self.schema_exclude_unset)

    def execute(self):
        """
        Execute T3.

        If ``max_T3_walltime`` runs out in the P-dep SA, the time limit is logged and no further RMG
        run follows. The other steps are not cut: the limit is checked at the end of each iteration.
        If RMG was stopped before it wrote its model, that error is logged, and raised at the end. So is any other
        error that ends the iterations, and its traceback is logged too.
        The species and reaction summaries, those of the iterations without the sensitivity coefficients of the
        observables and of the IDT points that were refused or ran to a later end, and what was not refined, are logged
        in each of these cases.

        Execute one T3 at a time in a process: what the modules of T3 write goes to the log of each T3 that runs, so
        two in threads of one process would have each other's messages. T3 runs in processes of their own do not touch
        each other.

        Raises:
            RMGStoppedWithoutModelError: If RMG was stopped before it wrote its model.
            Exception: Any other error that ended the iterations.
        """
        stop_error = None
        try:
            try:
                with self.logger.module_messages():
                    self._execute_iterations()
            except T3WalltimeExceeded:
                self.logger.log_max_time_reached(max_time=self.t3['options']['max_T3_walltime'])
            except RMGStoppedWithoutModelError as e:
                stop_error = e
                self.logger.error(str(e))
            except Exception as e:
                stop_error = e
                headline, trace = f'T3 stops on an error. {type(e).__name__}: {e}', traceback.format_exc()
                if str(e) and self.logger.last_error.startswith(str(e)):  # It was logged where it was raised.
                    headline = f'T3 stops on the error above, a {type(e).__name__}.'
                    trace = trace.replace(str(e), '(see above)')
                self.logger.error(f'{headline}\n{trace}')

            self.logger.log_species_summary(species_dict=self.species)
            self.logger.log_reactions_summary(reactions_dict=self.reactions)
            self.logger.log_missing_sa_summary(summaries=self.missing_sa_summaries)
            self.logger.log_idt_refusals_summary(summaries=self.idt_refusal_summaries)
            self.logger.log_idt_partial_ignitions_summary(summaries=self.idt_partial_ignition_summaries)
            self.logger.log_refinement_outcome(species_dict=self.species, reactions_dict=self.reactions)
            self.logger.log_footer()
            delete_root_rmg_log(project_directory=self.project_directory)
        finally:
            # Also if the log or a summary fails after the error: the first error is the one to raise.
            if stop_error is not None:
                raise stop_error

    def _execute_iterations(self):
        """
        Run the T3 iterations: an optional ARC pre-run, the RMG / SA / ARC loop, and a final RMG run
        if the last calculations are not yet in the model.

        ``max_T3_walltime`` is checked at the end of each iteration, and in the P-dep SA.

        Raises:
            T3WalltimeExceeded: If ``max_T3_walltime`` runs out in the P-dep SA.
            RMGStoppedWithoutModelError: If RMG was stopped before it wrote its model.
        """
        iteration_start, run_rmg_at_start, restart_rmg = self.restart()

        if iteration_start == 0 \
                and self.qm \
                and self.qm['adapter'] == 'ARC' \
                and (len(self.qm['species']) or len(self.qm['reactions'])):
            self.set_paths(iteration=iteration_start)
            self._store_input_species_and_reactions()
            self.run_arc(arc_kwargs=self.qm)
            self.process_arc_run()
            # don't request these species and reactions again
            iteration_start += 1
        elif iteration_start > 0 and self.qm:
            self._warn_about_input_species_not_in_store()
        # ARC species and reactions will be loaded again if restarting and if they were already sent to ARC
        self.qm['species'], self.qm['reactions'] = list(), list()

        additional_calcs_required = False
        iteration_start = iteration_start or 1

        # main T3 loop
        max_t3_iterations = self.t3['options']['max_T3_iterations']
        for self.iteration in range(iteration_start, max_t3_iterations + 1):

            self.logger.info(f'\n\n\nT3 iteration {self.iteration}:\n'
                             f'---------------\n')
            self.set_paths()

            # RMG
            exceptions_before = self.rmg_exceptions_counter
            if self._should_run_rmg(iteration=self.iteration,
                                    iteration_start=iteration_start,
                                    run_rmg_at_start=run_rmg_at_start,
                                    restart_rmg=restart_rmg):
                self.run_rmg(restart_rmg=restart_rmg)
            # Also if RMG did not run now: a restart may have found a run that stopped at its wall time.
            self._check_stopped_rmg_left_a_model(exceptions_before=exceptions_before)

            # SA
            if self.t3['sensitivity'] is not None:
                # Determine observables to run SA for.
                if not self.sa_observables:
                    for species in self.rmg['species']:
                        if species['observable'] or species['SA_observable']:
                            self.sa_observables.append(species['label'])

                if self.t3['sensitivity']['adapter'] is not None and self.sa_observables:
                    simulate_adapter = simulate_factory(simulate_method=self.t3['sensitivity']['adapter'],
                                                        t3=self.t3,
                                                        rmg=self.rmg,
                                                        paths=self.paths,
                                                        logger=self.logger,
                                                        atol=self.rmg['model']['atol'],
                                                        rtol=self.rmg['model']['rtol'],
                                                        observable_list=self.sa_observables,
                                                        sa_atol=self.t3['sensitivity']['atol'],
                                                        sa_rtol=self.t3['sensitivity']['rtol'],
                                                        global_observables=None,
                                                        )
                    self._simulate_observables(simulate_adapter)
                if self._ignition_times_are_asked_for():
                    idt_simulate_adapter = simulate_factory(simulate_method='CanteraIDT',
                                                            t3=self.t3,
                                                            rmg=self.rmg,
                                                            paths=self.paths,
                                                            logger=self.logger,
                                                            atol=self.rmg['model']['atol'],
                                                            rtol=self.rmg['model']['rtol'],
                                                            observable_list=None,
                                                            sa_atol=self.t3['sensitivity']['atol'],
                                                            sa_rtol=self.t3['sensitivity']['rtol'],
                                                            global_observables=['IDT'],
                                                            )
                    idt_simulate_adapter.simulate()
                    if idt_simulate_adapter.refusal_summary is not None:
                        self.idt_refusal_summaries[self.iteration] = idt_simulate_adapter.refusal_summary
                    if idt_simulate_adapter.partial_ignition_summary is not None:
                        self.idt_partial_ignition_summaries[self.iteration] = \
                            idt_simulate_adapter.partial_ignition_summary
                    self.sa_dict_idt = idt_simulate_adapter.get_sa_coefficients()
                    self.check_sa_coefficients(idt_simulate_adapter)
                    exp_path = self.t3['sensitivity'].get('experimental_idt_path')
                    if exp_path is not None:
                        comparison = idt_simulate_adapter.compare_with_experiment(exp_path)
                        self.logger.info(f"IDT experimental comparison: "
                                         f"{comparison['n_matched']}/{comparison['n_points']} matched, "
                                         f"RMSE(log10) = {comparison['rmse_log']}")
                        save_yaml_file(
                            path=os.path.join(self.paths['SA'], 'idt_comparison.yaml'),
                            content=comparison,
                        )

            self._generate_flux_diagrams()

            additional_calcs_required = self.determine_species_and_reactions_to_calculate()

            # ARC
            if additional_calcs_required:
                if self.qm is None:
                    self.logger.error('Could not refine the model without any QM arguments.')
                    additional_calcs_required = None
                else:
                    self.run_arc(arc_kwargs=self.qm)
                    self.process_arc_run()
            if not additional_calcs_required and self.iteration >= len(self.rmg['model']['core_tolerance']):
                # T3 iterated through all of the user requested tolerances, and there are no more calculations required
                break

            if self.check_overtime():
                self.logger.log_max_time_reached(max_time=self.t3['options']['max_T3_walltime'])
                break

            restart_rmg = False

        # A restart may begin at the final RMG run itself, the main T3 loop then had no iteration to do.
        restarted_at_final_run = iteration_start == max_t3_iterations + 1
        if additional_calcs_required or restarted_at_final_run and (run_rmg_at_start or restart_rmg):
            # The main T3 loop terminated, but the latest calculations were not included in the model.
            # Run RMG for the last time.
            self.iteration = iteration_start if restarted_at_final_run else self.iteration + 1
            self.logger.info(f'\n\n\nT3 iteration {self.iteration} (just generating a model using RMG):\n'
                             f'------------------------------------------------------\n')
            self.set_paths()
            exceptions_before = self.rmg_exceptions_counter
            # After a loop that did run, restart_rmg may still be set for the iteration that T3 restarted from.
            self.run_rmg(restart_rmg=restarted_at_final_run and restart_rmg)
            self._check_stopped_rmg_left_a_model(exceptions_before=exceptions_before)
            self._generate_flux_diagrams()
        elif restarted_at_final_run:
            # The final RMG run has ended, but it may have stopped at its wall time without a model.
            self.iteration = iteration_start
            self.set_paths()
            self._check_stopped_rmg_left_a_model(exceptions_before=self.rmg_exceptions_counter)

    def _read_input_species(self) -> tuple[list[ARCSpecies], list[ARCSpecies]]:
        """
        Read the species that the qm block of the input asks for.

        Returns:
            tuple[list[ARCSpecies], list[ARCSpecies]]: The species, with the labels of the user, and the transition
                                                       states.
        """
        species, transition_states = list(), list()
        for index, entry in enumerate(self.qm['species']):
            if isinstance(entry, dict):
                if not entry.get('label') and 'yml_path' not in entry:
                    entry = {**entry, 'label': entry.get('smiles') or f'species_{index}'}
                entry = self._read_species_entry(entry)
            else:
                # T3 will set its own label, not on the object of the user.
                entry = copy.copy(entry)
            (transition_states if entry.is_ts else species).append(entry)
        return species, transition_states

    @staticmethod
    def _read_species_entry(entry: dict) -> ARCSpecies:
        """
        Read a species that a user wrote. ARC's constructor determines what the user did not give, e.g., the charge,
        from the structure. ARC's reader for its restart file does not: it takes a missing charge as 0, keeps the
        structure of another spin state than that of the given multiplicity, and reads no switch beside a yml_path.

        Args:
            entry (dict): The species. Besides the arguments of ARC's constructor it may have keys that only ARC's
                          restart file has, e.g., ``conformers`` or ``rotors_dict``, but not beside a ``yml_path``,
                          where they are passed over. It may also be a species as ARC wrote it.

        Returns:
            ARCSpecies: The species.
        """
        mol = entry.get('mol')
        if isinstance(mol, dict) and 'yml_path' not in entry:
            return ARCSpecies(species_dict=entry)  # ARC wrote this, with all that it had determined and computed.
        if isinstance(mol, (dict, str)):
            # The constructor takes neither form. A string is an adjacency list.
            entry = {key: value for key, value in entry.items() if key != 'mol'}
            if isinstance(mol, str):
                entry['adjlist'] = mol
        arguments = inspect.signature(ARCSpecies.__init__).parameters
        given = {key: value for key, value in entry.items() if key in arguments}
        if 'yml_path' in entry:
            return ARCSpecies(**given)
        # Of several coordinates, ARC's restart reader takes the first of these too.
        given['xyz'] = entry.get('final_xyz') or entry.get('initial_xyz') or entry.get('xyz')
        species = ARCSpecies(**given)
        if all(key in arguments for key in entry):
            return species
        # The restart reader knows the other keys. It gets what the constructor determined, so that it does not guess.
        record = species.as_dict()
        determined = {key: record[key] for key in ('charge', 'multiplicity', 'mol') if key in record}
        return ARCSpecies(**given, species_dict={**entry, **determined})

    @staticmethod
    def _read_input_reaction(reaction: ARCReaction | dict) -> tuple[list[str], list[str], dict]:
        """
        Read a reaction that the qm block of the input asks for.

        Args:
            reaction (ARCReaction | dict): The reaction.

        Returns:
            tuple[list[str], list[str], dict]: The labels of the reactants and of the products as the user wrote them,
                                               each as often as it takes part, and what else the user gave for ARC.
        """
        if not isinstance(reaction, dict):
            family = {'family': reaction.family} if reaction.family_source == 'input' else dict()
            reaction = {**reaction.as_dict(report_family=False), **family}
        if reaction.get('label'):
            wells = [[label.strip() for label in side.split(' + ')] for side in reaction['label'].split('<=>')]
        else:
            wells = [list(reaction.get(side) or list()) for side in ('reactants', 'products')]
        if len(wells) != 2 or not all(well and all(well) for well in wells):
            raise ValueError(f'Cannot read the reactants and products of this reaction of the qm block: {reaction}')
        settings = {key: reaction[key] for key in ('ts_label', 'family', 'multiplicity', 'charge',
                                                   'preserve_param_in_scan') if reaction.get(key) is not None}
        # ARC takes the user's guesses for the transition state by either name.
        guesses = reaction.get('ts_xyz_guess') or reaction.get('xyz')
        if guesses:
            settings['ts_xyz_guess'] = guesses
        return wells[0], wells[1], settings

    @staticmethod
    def _join_thermo_switches(first: ARCSpecies, second: ARCSpecies) -> None:
        """
        Let the first of two entries of one molecule, which is computed once, ask ARC for what either of them asks for.
        The thermo gets into ARC's library if one of the entries that ask for thermo wants it there.

        Args:
            first (ARCSpecies): The entry that ARC gets. Its switches are set.
            second (ARCSpecies): The other entry.
        """
        entries = (first, second)
        with_thermo = [entry for entry in entries if entry.compute_thermo and not entry.e0_only]
        include_in_thermo_lib = any(entry.include_in_thermo_lib for entry in with_thermo or entries)
        e0_only = not with_thermo and any(entry.e0_only for entry in entries)
        first.compute_thermo = any(entry.compute_thermo for entry in entries)
        first.include_in_thermo_lib, first.e0_only = include_in_thermo_lib, e0_only

    def _store_input_species_and_reactions(self):
        """
        Take the species and reactions that the qm block of the input asks for into T3's store, like those that T3
        chooses. Without this, T3 could not assign ARC's results to them, would keep the results in no library, and
        would ask for them again. ARC gets each species as the user wrote it, but by T3's label.

        Raises:
            ValueError: If a species has no structure, if two different species have one label, if two species have one
                        structure and different multiplicities, or if a reaction has a species that the qm block does
                        not list.
        """
        species, transition_states = self._read_input_species()
        by_label = dict()
        for arc_species in species:
            label = arc_species.original_label or arc_species.label
            if arc_species.mol is None:
                raise ValueError(f'Could not determine the structure of species {label} of the qm block. '
                                 f'Give its SMILES or its adjacency list.')
            first = by_label.setdefault(arc_species.label, arc_species)
            if first is not arc_species and not arc_species.is_isomorphic(first):
                raise ValueError(f'The qm block has two different species with the label {label}.')
        reactions = list()
        for reaction in self.qm['reactions']:
            reactants, products, settings = self._read_input_reaction(reaction)
            name = f'{" + ".join(reactants)} <=> {" + ".join(products)}'
            # ARC may have replaced characters in the label of a species.
            arc_labels = {label: check_label(label, is_ts=True)[0] for label in reactants + products}
            missing = [label for label, arc_label in arc_labels.items() if arc_label not in by_label]
            if missing:
                raise ValueError(f'The reaction {name} of the qm block needs species that the qm block does not list: '
                                 f'{", ".join(missing)}.')
            wells = [[arc_labels[label] for label in side] for side in (reactants, products)]
            reactions.append((reaction, name, wells, settings))

        reason = f'(i {self.iteration}) Asked for in the qm block of the input'
        self.qm['species'], self.qm['reactions'] = transition_states, list()
        stored, queued_species, queued_reactions = dict(), dict(), set()
        for arc_species in species:
            label, name = arc_species.label, arc_species.original_label or arc_species.label
            t3_species = T3Species(label=name, mol=arc_species.mol.copy(deep=True), charge=arc_species.charge,
                                   multiplicity=arc_species.multiplicity, thermo_method=ThermoMethod.UNKNOWN)
            # What the user wants is kept in the reasons, which a new start of T3 reads from the store.
            if not arc_species.compute_thermo:
                reasons = f'{reason}, no need to compute thermo'
            elif arc_species.e0_only or not arc_species.include_in_thermo_lib:
                reasons = f'{reason}, {NOT_IN_LIBRARY}'
            else:
                reasons = reason
            key = self.get_species_key(species=t3_species)
            if key in queued_species:
                first = queued_species[key]
                if arc_species.multiplicity != first.multiplicity:
                    # T3 and RMG tell species apart by their graphs, and the user gave one graph for two spin states.
                    raise ValueError(f'Species {name} and {first.original_label or self.species[key].label} of the qm '
                                     f'block have the same structure and different multiplicities '
                                     f'({arc_species.multiplicity} and {first.multiplicity}). To have both computed, '
                                     f'give each its own structure by an adjacency list ("adjlist" in place of '
                                     f'"smiles") that shows the unpaired electrons and lone pairs of its spin state.')
                self.add_species(species=t3_species, reasons=reasons)
                self._join_thermo_switches(first, arc_species)
                self.logger.info(f'Species {name} of the qm block is the same molecule as {self.species[key].label}, '
                                 f'and is computed once, as {self.species[key].qm_label}.')
            else:
                if key is None:
                    key = self.add_species(species=t3_species, reasons=reasons)
                    # The user's own entry goes to ARC, not the copy that T3 makes of what it stores.
                    self.qm['species'].pop()
                    if arc_species.get_xyz(generate=False) is None and self.species[key].conformers:
                        # The user gave coordinates in the rmg block, see add_species().
                        arc_species.conformers = self.species[key].conformers
                        arc_species.conformer_energies = [None] * len(arc_species.conformers)
                arc_species.label = self.species[key].qm_label
                self.qm['species'].append(arc_species)
                queued_species[key] = arc_species
                self.logger.info(f'Species {name} of the qm block is computed as {arc_species.label}.')
            stored[label] = self.species[key]

        for reaction, name, wells, settings in reactions:
            r_species, p_species = ([stored[label] for label in side] for side in wells)
            t3_reaction = T3Reaction(label=' <=> '.join(' + '.join(spc.label for spc in side)
                                                        for side in (r_species, p_species)),
                                     r_species=r_species, p_species=p_species, **settings)
            key = self.get_reaction_key(reaction=t3_reaction)
            if key in queued_reactions:
                self.logger.info(f'Reaction {name} of the qm block is there twice, and is computed once, as '
                                 f'{self.reactions[key].qm_label}.')
                continue
            if key is None:
                key = self.add_reaction(reaction=t3_reaction, reasons=reason)
            else:
                # It was added to the store before T3 was executed. ARC gets it as the store has it, since T3 finds the
                # result by this label, with what the user gave for ARC in either place. The qm block wins.
                known = self.reactions[key]
                self.qm['reactions'].append(self._get_qm_reaction(T3Reaction(
                    label=known.label, r_species=known.r_species, p_species=known.p_species,
                    reactant_keys=known.reactant_keys, product_keys=known.product_keys,
                    **{**self._read_input_reaction(known)[2], **settings})))
            queued_reactions.add(key)
            self.logger.info(f'Reaction {name} of the qm block is computed as {self.reactions[key].qm_label}.')

    def _warn_about_input_species_not_in_store(self):
        """
        Name the species of the qm block that T3 does not have in its store. They are computed only before iteration 1.
        """
        try:
            input_species, _ = self._read_input_species()
        except Exception as e:  # An entry that is not used any more, e.g., one with a lost file, must not end the run.
            self.logger.warning(f'Could not compare the species of the qm block with those in the store of T3: {e}')
            return
        labels = [species.original_label or species.label for species in input_species
                  if self.get_species_key(species=species) is None]
        if labels:
            self.logger.warning(f'T3 goes on from an existing project and does not compute these species of the qm '
                                f'block, which it does not have in its store: {", ".join(labels)}. Either they were '
                                f'added after the start, or an older T3 computed them and did not keep the results.')

    def set_paths(self,
                  iteration: int | None = None,
                  project_directory: str | None = None,
                  ):
        """
        Set various file and folder paths (but don't create the folders).

        Args:
            iteration (Optional[int]): The iteration number. If ``None``, self.iteration will be used instead.
            project_directory (Optional[str]): The base folder to use, will use ``self.project_directory``
                                               if this argument is left empty.
        """
        project_directory = project_directory or self.project_directory
        iteration = iteration or self.iteration
        iteration_path = os.path.join(project_directory, f'iteration_{iteration}')
        self.paths = {
            'iteration': iteration_path,
            'RMG': os.path.join(iteration_path, 'RMG'),
            'RMG PDep': os.path.join(iteration_path, 'RMG', 'pdep'),
            'RMG input': os.path.join(iteration_path, 'RMG', 'input.py'),
            'RMG log': os.path.join(iteration_path, 'RMG', 'RMG.log'),
            'RMG job log': os.path.join(iteration_path, 'RMG', 'job.log'),
            'RMG coll vio': os.path.join(iteration_path, 'RMG', 'collision_rate_violators.log'),
            'RMS': os.path.join(iteration_path, 'RMG', 'rms'),
            'cantera annotated': os.path.join(iteration_path, 'RMG', 'cantera_from_ck', 'chem_annotated.yaml'),
            'chem annotated': os.path.join(iteration_path, 'RMG', 'chemkin', 'chem_annotated.inp'),
            'species dict': os.path.join(iteration_path, 'RMG', 'chemkin', 'species_dictionary.txt'),
            'figs': os.path.join(iteration_path, 'Figures'),
            'flux diagrams': os.path.join(iteration_path, 'flux'),
            'SA': os.path.join(iteration_path, 'SA'),
            'SA coefficients': os.path.join(iteration_path, 'SA', 'sa_coefficients.yml'),
            'SA dict': os.path.join(iteration_path, 'SA', 'sa.yaml'),
            'SA IDT dict': os.path.join(iteration_path, 'SA', 'sa_idt.yaml'),
            'SA IDT dict top X': os.path.join(iteration_path, 'SA', 'sa_idt_top_x.yaml'),
            'SA IDT report': os.path.join(iteration_path, 'SA', 'sa_idt_report.yaml'),
            'SA solver': os.path.join(iteration_path, 'SA', 'solver'),
            'SA input': os.path.join(iteration_path, 'SA', 'input.py'),
            'PDep SA': os.path.join(iteration_path, 'PDep_SA'),
            # The durable record of this iteration's QM budget decision (which qualified networks
            # were admitted vs. refused, and why). A sibling FILE at the iteration level, like 'ARC
            # finalization marker' above, not nested inside 'PDep capture' or 'PDep hybrid': it
            # describes the budget's decision over EVERY qualified network, admitted or refused, so
            # it must exist independently of whether any admitted network ever reaches capture/hybrid.
            'PDep QM budget': budget_record_path(iteration_path),
            # The durable record of what T3 concluded about EVERY P-dep network it considered this
            # iteration, including the ones it could never evaluate. A sibling of 'PDep QM budget'
            # rather than part of it, because the two answer different questions and have different
            # populations: the budget describes the networks that QUALIFIED (which were admitted,
            # which refused, and why), while this describes every network that was looked at at all.
            # A network that failed before the selector ran never reaches the budget, and those are
            # precisely the ones that used to vanish without trace.
            'PDep network assessments': assessments_record_path(iteration_path),
            # Sibling of 'ARC' (never nested inside it): capture_ts_artifacts refuses a capture_dir
            # that resolves inside the ARC project directory, since ARC deletes/recreates its own
            # subtrees (including calcs/statmech/kinetics/) on every rate pass, and the whole point of
            # capturing is durability against exactly that.
            'PDep capture': os.path.join(iteration_path, 'PDep_capture'),
            # Where the per-network hybrid Arkane P-dep inputs are written (one
            # '<network_id>/input.py' plus its vendored 'qm/' payload per accepted network).
            # A sibling of 'PDep capture', never nested inside it: the capture directory's contents
            # are owned and hash-verified by t3.pdep.capture (verify_capture walks the manifest and
            # _refuse_unowned_capture_dir refuses unrecognized content), so regenerable consumables
            # like these must live outside it.
            'PDep hybrid': os.path.join(iteration_path, 'PDep_hybrid'),
            # A T3-owned, durable completion marker for ARC finalization (capture + ARC-info
            # processing), written only as the LAST step of process_arc_run(). Deliberately a
            # sibling FILE at the iteration level, not nested inside 'PDep capture': nesting it there
            # would make a marker-only 'PDep capture' directory (the common case: no PDep transition
            # states queued, so capture_ts_artifacts is never even called) look like unowned content
            # to _refuse_unowned_capture_dir the next time a capture with real records is attempted.
            'ARC finalization marker': os.path.join(iteration_path, 'arc_finalization_complete.marker'),
            # Written directly before ARC executes: the proof that this T3 started the ARC run whose log is there.
            'ARC start file': os.path.join(iteration_path, 'arc_started.marker'),
            'ARC': os.path.join(iteration_path, 'ARC'),
            'ARC input': os.path.join(iteration_path, 'ARC', 'input.yml'),
            'ARC restart': os.path.join(iteration_path, 'ARC', 'restart.yml'),
            'ARC status': os.path.join(iteration_path, 'ARC', 'output', 'status.yml'),
            'ARC log': os.path.join(iteration_path, 'ARC', 'arc.log'),
            'ARC info': os.path.join(iteration_path, 'ARC',
                                     f"{self.qm['project'] if 'project' in self.qm else self.project}_info.yml"),
            'ARC thermo lib': os.path.join(iteration_path, 'ARC', 'output', 'RMG libraries', 'thermo',
                                           f"{self.qm['project'] if 'project' in self.qm else self.project}.py"),
            'ARC kinetics lib': os.path.join(iteration_path, 'ARC', 'output', 'RMG libraries', 'kinetics'),
            'T3 thermo lib': os.path.join(project_directory, 'Libraries', f"{self.t3['options']['library_name']}.py"),
            'T3 kinetics lib': os.path.join(project_directory, 'Libraries', f"{self.t3['options']['library_name']}"),
            'shared T3 thermo lib': os.path.join(self.t3['options']['external_library_path'], f"{self.t3['options']['shared_library_name']}.py")
                if self.t3['options']['shared_library_name'] is not None and self.t3['options']['external_library_path'] is not None else None,
            'shared T3 kinetics lib': os.path.join(self.t3['options']['external_library_path'], f"{self.t3['options']['shared_library_name']}")
                if self.t3['options']['shared_library_name'] is not None and self.t3['options']['external_library_path'] is not None else None,
        }

    @staticmethod
    def _should_run_rmg(iteration: int,
                        iteration_start: int,
                        run_rmg_at_start: bool,
                        restart_rmg: bool,
                        ) -> bool:
        """
        Decide whether RMG should run for the given iteration.

        RMG always runs for iterations after the start iteration. For the start
        iteration it runs only if RMG has not completed yet (``run_rmg_at_start``)
        or an interrupted run must be resumed (``restart_rmg``).

        Args:
            iteration (int): The current iteration number.
            iteration_start (int): The iteration T3 (re)started from.
            run_rmg_at_start (bool): Whether RMG should run at the start iteration.
            restart_rmg (bool): Whether an interrupted RMG run must be resumed.

        Returns:
            bool: Whether to run RMG for this iteration.
        """
        if iteration > iteration_start:
            return True
        return run_rmg_at_start or restart_rmg

    def restart(self) -> tuple[int, bool, bool]:
        """
        Restart T3 by looking for existing iteration folders.
        Restarts ARC if it ran and did not terminate. If T3 started this ARC run and ARC left no restart file, ARC is
        started again from the input file that T3 saved, and a warning says that submitted jobs may run twice.
        Goes on at the RMG run of the next iteration if RMG and ARC of the latest one ended and the end marker
        says that the results of ARC were taken, so that these results get into a model.
        If the end marker is of an older T3, the results are first taken again, with the checks that were added
        since. If ARC's files do not allow that, a warning says why and what the older T3 stored is kept.
        An end marker that T3 can read also proves that ARC ended if ARC's log is gone. ARC is then not started.
        Without an end marker that T3 can read, the results are taken if T3 left its start file, which says that it
        started this ARC run, or if the iteration queued P-dep transition states. If neither is there, a warning
        says that the results are not taken up. A warning also says if ARC was started and left neither a restart file
        nor an input file, unless an end marker says that the results were taken once.
        A project whose only folder is that of iteration 0 has no RMG run yet: this counts as ended, and the ARC run of
        the qm block is taken up as that of any other iteration, so T3 goes on at the RMG run of iteration 1. If T3 has
        no species of this run in its store, or nothing of the run is left, T3 starts from scratch with an empty store.
        A warning says so if ARC ran there for an older T3, which did not store the species.
        Sets ``self.iteration`` to the latest existing iteration, also when the returned number is the next one.

        Returns:
            Tuple[int, bool, bool]:
                - The current iteration number.
                - Whether to run RMG for this iteration.
                - Whether to restart RMG for this iteration.
        """
        i_max = self.identify_iterations()
        if i_max == 0 and not os.path.isdir(self.paths['iteration']):
            self.logger.info("No existing iteration folders were found. Starting T3 from scratch.")
            return i_max, True, False
        # The ARC restart handlers below report self.iteration, before the loop in execute() sets it.
        self.iteration = i_max

        self.load_species_and_reactions()
        if i_max == 0 and not self._can_go_on_from_iteration_0():
            self.species, self.reactions = dict(), dict()
            return i_max, True, False

        # Iteration 0 has no RMG run, ARC is its first step.
        rmg_status = self.check_rmg_status() if i_max else RMGRunStatus(began=True, terminated=True)
        rmg_began, rmg_terminated = rmg_status.began, rmg_status.terminated
        if rmg_status.walltime_stop is not None:
            self.record_rmg_walltime_stop(iteration=i_max, walltime_stop=rmg_status.walltime_stop)
        arc_began, arc_terminated = self.check_arc_status()
        has_present_marker = self.check_arc_finalization_complete()
        has_older_marker = self.has_older_arc_finalization_marker()
        if (has_present_marker or has_older_marker) \
                and (not os.path.isfile(self.paths['ARC log']) or i_max == 0 and not arc_began):
            # Either marker proves that ARC ended and that T3 took its results once, so the log, or the whole ARC
            # folder, was removed since. A restart file that is still there is that of the ended run.
            # In iteration 0 a log that was cut is no reason to stay: there is no RMG run or SA to repeat.
            arc_began, arc_terminated = True, True

        run_rmg = not rmg_began
        run_arc = rmg_terminated and not arc_began
        restart_rmg = rmg_began and not rmg_terminated
        restart_arc = not run_rmg and not restart_rmg and arc_began and not arc_terminated
        # ARC terminated successfully, but ARC finalization (transition state capture + ARC-info
        # processing, see process_arc_run()) never completed -- e.g. T3 crashed in the window between
        # ARC terminating and process_arc_run() finishing. check_arc_status() alone cannot see this
        # gap: it only reads ARC's own log/restart files, which say nothing about whether T3 itself
        # finished processing that (already-successful) run. Left unhandled, arc_began=True and
        # arc_terminated=True would make both run_arc and restart_arc False, and the iteration would
        # silently replay through run_arc()/process_arc_run() without ever capturing the completed
        # run -- and ARC deletes calcs/statmech/kinetics/ on its next rate pass, so the artifacts
        # would then be gone for good.
        # Without a marker, this is deliberately scoped to iterations with a start file or a join sidecar.
        # An absent marker cannot on its own distinguish "T3 crashed before finalizing" from "finalized by
        # an earlier T3 that never wrote a marker", so keying off its absence alone would re-finalize every
        # project completed before this feature existed, re-appending RMG library entries and advancing the
        # iteration under them. The start file is the positive evidence: only a T3 that also writes a marker
        # leaves one, and run_arc() writes it after ARC moved the log of an earlier run away, so the end line
        # in the log is that of the run that this file is about. A sidecar, which an iteration that queued
        # P-dep transition states leaves, says that there are artifacts to rescue. Without either of them the
        # iteration is replayed as it always was, and a warning says that ARC's results are not taken up. The
        # same holds for a marker that says nothing: an empty or unreadable one, or one of a newer T3.
        # A marker of the present version does say that this iteration is over: T3 stopped before the next
        # RMG run began, so the entries that this ARC run added to the libraries are in no model yet.
        # Replaying the iteration would not start that RMG run if no species asks for more calculations.
        # A marker of an older version says the same, but that T3 did not do every step of today. So the
        # results are taken again, with or without these two files, which is safe since every step can be done
        # twice (see ARC_FINALIZATION_MARKER_VERSION). If a file that this needs is gone or partial, nothing is
        # taken: the older T3 did take the results once, and T3 goes on as over a present marker.
        rmg_and_arc_ended = rmg_terminated and arc_began and arc_terminated
        arc_results_taken = rmg_and_arc_ended and has_present_marker
        older_marker = rmg_and_arc_ended and has_older_marker
        retake_obstacle = self._find_obstacle_to_retaking_arc_results() if older_marker else None
        if retake_obstacle is not None:
            self.logger.warning(f"The results of ARC's run of iteration {i_max} could not be taken again: "
                                f'{retake_obstacle}. The end marker is of an older T3, and the states are those that '
                                f'the older T3 stored, without the checks that were added since.')
            arc_results_taken = True
        arc_was_started = os.path.isfile(self.paths['ARC start file'])
        # In iteration 0 the species in the store say that a T3 of today started this run, an older one stored none.
        finalize_arc = rmg_and_arc_ended and not arc_results_taken \
            and (older_marker or arc_was_started or i_max == 0 or self.has_pending_ts_join())
        if rmg_and_arc_ended and not arc_results_taken and not finalize_arc:
            self.logger.warning(f'ARC ended in {self.paths["ARC"]}, but T3 found no end marker that it can read and no '
                                f'sign that a T3 of today started this run. The results of this ARC run are not taken '
                                f'up. T3 may start ARC again in this folder, which writes over them.')
        # T3 started ARC, and ARC left neither its end line nor a restart file. The species and reactions of that run are
        # stored as pending, so nothing would queue them again: the input file is the only way back to them. A readable
        # end marker says that the results were taken once and that ARC's log was cut since, so no work was lost.
        arc_left_nothing = run_arc and arc_was_started and not has_present_marker and not has_older_marker
        start_arc_again = arc_left_nothing and os.path.isfile(self.paths['ARC input'])
        if start_arc_again:
            self.logger.warning(f'ARC was started here and left no restart file: {self.paths["ARC"]}. T3 starts this '
                                f'ARC run again from {self.paths["ARC input"]}. Jobs that were submitted before T3 '
                                f'stopped may run a second time on the server.')
        elif arc_left_nothing:
            self.logger.warning(f'ARC was started here and left no restart file: {self.paths["ARC"]}. Jobs of this '
                                f'start may still be on the server. The species and reactions of this iteration are '
                                f'not queued again.')

        if run_rmg:
            self.logger.info(f"RMG has not run for iteration {i_max}. Preparing to start RMG.")
        elif restart_rmg:
            self.logger.info(f"RMG did not terminate successfully for iteration {i_max}. Preparing to restart RMG.")
        elif start_arc_again:
            self.logger.info(f"ARC did not get to its restart file for iteration {i_max}. Preparing to start ARC again.")
        elif run_arc:
            self.logger.info(f"ARC has not run for iteration {i_max}. Preparing to start ARC.")
        elif restart_arc:
            self.logger.info(f"ARC did not terminate successfully for iteration {i_max}. Preparing to restart ARC.")
        elif finalize_arc and older_marker:
            self.logger.info(f"The end marker of iteration {i_max} is of an older T3. Taking the results of ARC again, "
                             f"with the checks that were added since.")
        elif finalize_arc:
            self.logger.info(f"ARC terminated for iteration {i_max}, but ARC finalization did not complete. "
                             f"Preparing to finalize.")

        text = 'restarting RMG' if restart_rmg else 'running RMG' if run_rmg \
            else 'restarting ARC' if restart_arc else 'starting ARC again from its input file' if start_arc_again \
            else 'finalizing ARC' if finalize_arc \
            else f'{"RMG and ARC" if i_max else "ARC"} ended and the results of ARC were taken, going on at the ' \
                 f'RMG run of iteration {i_max + 1}' if arc_results_taken else 'skipping RMG'
        self.logger.info(f"\nRestarting T3 from iteration {i_max}: {text}.")

        if restart_arc or start_arc_again:
            i_max = self.handle_arc_restart(i_max, self.paths['ARC restart' if restart_arc else 'ARC input'])
            run_rmg, restart_rmg = True, False
        elif finalize_arc:
            i_max = self.handle_arc_finalization_restart(i_max)
            run_rmg, restart_rmg = True, False
        elif arc_results_taken:
            i_max += 1
            self.set_paths(iteration=i_max)
            run_rmg, restart_rmg = True, False

        return i_max, run_rmg, restart_rmg

    def _can_go_on_from_iteration_0(self) -> bool:
        """
        Whether T3 can take up the ARC run of iteration 0, the one of the species and reactions in the qm block.
        T3 stores these directly before ARC executes. Without them in the store there was no ARC run, or an older T3
        started it and cannot assign its results.

        Returns:
            bool: Whether T3 can go on from there. If not, it starts from scratch.
        """
        arc_began, _ = self.check_arc_status()
        has_marker = self.check_arc_finalization_complete() or self.has_older_arc_finalization_marker()
        arc_was_started = os.path.isfile(self.paths['ARC start file'])
        if self.species and (has_marker or arc_began or arc_was_started and os.path.isfile(self.paths['ARC input'])):
            return True
        if not self.species and (has_marker or arc_began or arc_was_started):
            self.logger.warning(f'There is an ARC run in {self.paths["ARC"]}, but T3 has no species of it in its '
                                f'store, so an older T3 may have started it. Its results cannot be taken up. T3 starts '
                                f'from scratch, and ARC computes the species and reactions of the qm block again in '
                                f'this folder.')
        else:
            self.logger.info('No ARC run to go on with was found in the folder of iteration 0. '
                             'Starting T3 from scratch.')
        return False

    def identify_iterations(self) -> int:
        """
        Identify the latest iteration number and set paths.

        Returns:
            int: The latest iteration number.
        """
        i_max = 0
        folders = tuple(os.walk(self.project_directory))[0][1]  # returns a 3-tuple: (dirpath, dirnames, filenames)
        iteration_folders = [folder for folder in folders
                             if folder.startswith('iteration_') and len(folder.split('_')) == 2
                             and folder.split('_')[1].isdigit()]
        if iteration_folders:
            self.logger.info(f"Identified {len(iteration_folders)} existing iteration folders.")
            i_max = max([int(folder.split('_')[1]) for folder in iteration_folders])
        self.set_paths(iteration=i_max)
        return i_max

    def check_rmg_status(self) -> RMGRunStatus:
        """
        Check whether RMG has begun running and whether its run is terminal for the current iteration.

        A run is terminal if it reached ``MODEL GENERATION COMPLETED``, or if RMG stopped it at its
        own wall time (see ``RMGWalltimeStop``). The two are told apart by ``walltime_stop``, which
        carries the stop time only for the latter. Any other ending (a crash, a foreign kill, a
        max-iterations stop) is not terminal, and RMG is restarted.

        Returns:
            RMGRunStatus: Whether RMG began, whether its run is terminal, and the wall-time stop if any.
        """
        if os.path.isfile(self.paths['RMG log']):
            if newest_rmg_run_completed(self.paths['RMG log']):
                return RMGRunStatus(True, True)
            walltime_stop = find_rmg_walltime_stop(self.paths['RMG log'])
            if walltime_stop is not None:
                return RMGRunStatus(True, True, walltime_stop)
            return RMGRunStatus(True, False)
        return RMGRunStatus(False, False)

    def record_rmg_walltime_stop(self, iteration: int, walltime_stop: RMGWalltimeStop):
        """
        Record and log the stop time of an RMG run that stopped at its wall time.

        Args:
            iteration (int): The T3 iteration of the RMG run.
            walltime_stop (RMGWalltimeStop): The wall-time stop read from that run's ``RMG.log``.
        """
        self.rmg_walltime_stops[iteration] = walltime_stop
        self.logger.warning(f'RMG stopped at its wall time for iteration {iteration}, '
                            f'stop time {walltime_stop.stopped_at.isoformat(sep=" ")} '
                            f'(from {walltime_stop.source}); not restarting RMG. The model may be incomplete: '
                            f'raise max_RMG_walltime to give RMG more time, '
                            f'or set it to {RMG_NO_WALLTIME} for no limit.')

    def _check_stopped_rmg_left_a_model(self,
                                        exceptions_before: int,
                                        timeout_s: int | None = None,
                                        ) -> None:
        """
        End the run if RMG was stopped, by T3 or at its own wall time, before it wrote its model.

        A run that crashed or that ended normally is not judged here. This end is not counted as an
        RMG exception.

        Args:
            exceptions_before (int): The number of RMG exceptions counted before this RMG run.
            timeout_s (int, optional): The seconds after which T3 stopped RMG, ``None`` if T3 did not stop it.

        Raises:
            RMGStoppedWithoutModelError: If RMG was stopped and the model file is absent.
        """
        if os.path.isfile(self.paths['cantera annotated']):
            return
        walltime_stop = self.check_rmg_status().walltime_stop
        if timeout_s is not None:
            stop, when = RMG_STOP_T3_TIMEOUT, f'after {timeout_s} s'
        elif walltime_stop is not None:
            stop, when = RMG_STOP_RMG_WALLTIME, f'at {walltime_stop.stopped_at.isoformat(sep=" ")}'
        else:
            return
        self.rmg_exceptions_counter = exceptions_before
        log_path = self.paths['RMG log']
        newest_run = read_newest_rmg_run(log_path) if os.path.isfile(log_path) else RMGLogSummary()
        raise RMGStoppedWithoutModelError(stop=stop,
                                          when=when,
                                          core_species=newest_run.core_species,
                                          core_reactions=newest_run.core_reactions,
                                          rmg_folder=self.paths['RMG'],
                                          model_path=self.paths['cantera annotated'],
                                          )

    def check_arc_status(self) -> tuple[bool, bool]:
        """
        Check whether ARC has begun running and whether it terminated successfully
        for the current iteration.

        Returns:
            Tuple[bool, bool]:
                - Whether ARC already began running.
                - Whether ARC terminated successfully.
        """
        if os.path.isfile(self.paths['ARC log']):
            for line in _tail_lines(self.paths['ARC log']):
                if 'ARC execution terminated on' in line:
                    return True, True
        if os.path.isfile(self.paths['ARC restart']):
            return True, False
        return False, False

    def check_arc_finalization_complete(self) -> bool:
        """
        Whether ARC finalization (transition state capture + ARC-info processing, see
        ``process_arc_run()``) already completed for the current iteration.

        Backed by a T3-owned, durable marker file (``self.paths['ARC finalization marker']``)
        living OUTSIDE the ARC project directory, written only as the very LAST step of
        ``process_arc_run()``. Its presence is therefore proof that finalization ran to completion;
        its absence -- combined with ARC having already terminated -- is exactly the crash window
        this method exists to detect, since ``check_arc_status()`` alone only reads ARC's own
        log/restart files and has no way to know whether T3 itself finished processing an
        already-successful ARC run.

        A marker that exists but is empty or unrecognizable is treated as ABSENT rather than as
        completion. The file is written atomically, so a truncated one should not occur, but reading
        mere existence as proof would turn a crash mid-write into finalization being skipped forever
        -- redoing finalization is recoverable, silently never doing it is not.

        The recognized prefix is VERSIONED (see ``ARC_FINALIZATION_MARKER_VERSION``): a marker
        written by an older finalization format -- including the original, unversioned one -- names
        a finalization that did not perform every step this version guarantees (e.g. the hybrid
        P-dep network write), so it reads as not finalized and finalization is redone. A marker
        carrying a NEWER version than this code writes likewise fails the check: this code cannot
        know what a future format promised, so it fails closed the same way.

        Returns:
            bool: True if a valid marker is present.
        """
        return self._read_arc_finalization_marker().startswith(ARC_FINALIZATION_MARKER_TEXT)

    def _read_arc_finalization_marker(self) -> str:
        """
        Read the ARC finalization marker of the current iteration.

        Returns:
            str: The text of the marker, empty if there is none or if it cannot be read as text.
        """
        marker_path = self.paths['ARC finalization marker']
        if not os.path.isfile(marker_path):
            return ''
        try:
            with open(marker_path, 'r') as f:
                return f.read().strip()
        except (OSError, UnicodeDecodeError):
            return ''

    def has_older_arc_finalization_marker(self) -> bool:
        """
        Whether an older T3 left the ARC finalization marker of the current iteration, which proves that ARC
        ended and that this T3 took its results once, without the steps that were added since.

        Returns:
            bool: True for a marker without a version, or with a version below ``ARC_FINALIZATION_MARKER_VERSION``.
                  False for any other marker, also for one of a newer T3, and if there is none.
        """
        match = re.match(r'ARC finalization completed (?:\(v(\d+)\) )?at ', self._read_arc_finalization_marker())
        return match is not None and (match.group(1) is None or int(match.group(1)) < ARC_FINALIZATION_MARKER_VERSION)

    def _find_obstacle_to_retaking_arc_results(self) -> str | None:
        """
        Find out whether ``process_arc_run()`` can take the results of an ARC run again that an older T3 took
        already. The files of ARC may have been removed or cut since. Without this check, a cut info file could read as
        if a species had failed, a missing or an empty library as if ARC had left every species or reaction out of
        it, and a lost ``output.yml`` as if ARC had marked no thermo as not reliable.

        Not an obstacle, since ARC may leave these: a success of ``null`` in the info file, no ``output.yml``
        (unless a stored state shows that a mark in it was lost), and a rate class that T3 does not know.

        A file that was cut exactly between two whole entries cannot be told from a whole one. So the search for a
        lost mark goes over all species that are stored as skipped, not only over those that the info file names.

        Returns:
            str | None: The file that is missing or partial and what is wrong with it, ``None`` if there is no obstacle.
        """
        info_path = self.paths['ARC info']
        if not os.path.isfile(info_path):
            return f'the file {info_path} was not found'
        try:
            with open(info_path, 'r') as f:
                info_text = f.read()
            content = from_yaml(info_text)
        except Exception as e:
            return f'could not read {info_path} ({type(e).__name__})'
        # ARC ends this file with a line end. A last line that was cut may still be valid YAML with another value.
        if not info_text.endswith('\n'):
            return f'{info_path} is cut in its last line'
        arc_labels = dict()
        for kind, get_key in (('species', self.get_species_key), ('reactions', self.get_reaction_key)):
            records = content.get(kind) if isinstance(content, dict) else None
            if not isinstance(records, list):
                return f'{info_path} has no list of {kind}'
            if not all(isinstance(record, dict) and 'label' in record and 'success' in record for record in records):
                return f'{info_path} has a record of {kind} without a label or without a success'
            labels_by_key = {get_key(label=record['label']): record['label'] for record in records if record['success']}
            arc_labels[kind] = {key: label for key, label in labels_by_key.items() if key is not None}

        output_path, thermo_library_path = self._get_arc_output_path(), self.paths['ARC thermo lib']
        marks, thermo_failures, _ = read_arc_thermo_marks(path=output_path)
        judged_species = self._select_judged_species(arc_labels['species'])
        if any(label not in thermo_failures for label in judged_species.values()):
            library_damage = self._find_damage_of_library_file(thermo_library_path)
            if library_damage is not None:
                return library_damage
            try:
                with open(thermo_library_path, 'r', encoding='utf-8') as f:
                    parse_rmg_library(f.read())
            except (OSError, ValueError) as e:
                return f'could not read {thermo_library_path} ({type(e).__name__})'

        # The older T3 skipped a species that has an entry only for a mark on that entry. Without the mark, its entry
        # would get into the shared library, also if the info file was cut before this species and does not name it.
        # A species without an entry in this library, such as one that ARC computed no thermo for, is no obstacle.
        skipped = {species.qm_label: species.mol for species in self.species.values()
                   if species.t3_status == T3Status.SKIPPED}
        if skipped:
            covering_entries = find_covering_entries(library_path=thermo_library_path,
                                                     molecules=skipped,
                                                     logger=self.logger)
            for label, entry_label in covering_entries.items():
                if entry_label is not None and entry_label not in marks:
                    return f'{output_path} is missing or does not say why the thermo of species {label} was skipped'

        rate_failures = read_arc_rate_failures(path=output_path)
        if any(label not in rate_failures for label in self._select_judged_reactions(arc_labels['reactions']).values()):
            # An entry of a rate class that T3 does not know is no damage, so the entries are not looked at.
            return self._find_damage_of_library_file(os.path.join(self.paths['ARC kinetics lib'], 'reactions.py'))
        return None

    @staticmethod
    def _find_damage_of_library_file(path: str) -> str | None:
        """
        Find out whether an RMG library file that ARC wrote is whole: whether it is valid Python and sets ``name``,
        which ARC writes first, also in a library without entries.

        Args:
            path (str): The path of the library file.

        Returns:
            str | None: The file and what is wrong with it, ``None`` if it is whole.
        """
        if not os.path.isfile(path):
            return f'the file {path} was not found'
        try:
            with open(path, 'r', encoding='utf-8') as f:
                statements = ast.parse(f.read()).body
        except (OSError, SyntaxError, ValueError) as e:
            return f'could not read {path} ({type(e).__name__})'
        if not any(isinstance(target, ast.Name) and target.id == 'name'
                   for statement in statements if isinstance(statement, ast.Assign) for target in statement.targets):
            return f'{path} is empty or partial, it does not set the name of the library'
        return None

    def has_pending_ts_join(self) -> bool:
        """
        Whether the current iteration queued P-dep transition states to ARC, evidenced by a join
        sidecar on disk.

        For an iteration without a readable finalization marker, this is one of the two signs that let
        ``restart()`` finalize an ended ARC run; the other one is the start file that ``run_arc()``
        writes. The sidecar is written before ARC starts and survives a crash, so its presence means
        captureable artifacts may exist; its absence means there is nothing for capture to rescue, and
        without a start file too the legacy restart behavior must be preserved. An iteration with
        the marker of an older T3 is finalized again with or without a sidecar
        (see ``has_older_arc_finalization_marker()``).

        Returns:
            bool: True if a join sidecar exists for this iteration.
        """
        return os.path.isfile(ts_join_sidecar_path(arc_project_directory=self.paths['ARC']))

    def handle_arc_finalization_restart(self, i_max: int) -> int:
        """
        Finalize an ARC run that already terminated successfully but whose ARC finalization
        (transition state capture + ARC-info processing) never completed, or was completed by an older
        T3 without the steps that were added since, then advance to the next iteration.

        ``restart()`` calls this over a start file, a join sidecar or the end marker of an older T3.
        ARC itself does not need to be re-invoked here -- only ``process_arc_run()``, which reads
        the durable join sidecar, if any, and the ARC project directory that already exist on disk from
        the completed run, and writes the completion marker as its last step.

        Args:
            i_max (int): The current iteration number.

        Returns:
            int: The updated iteration number (``i_max + 1``).
        """
        self.process_arc_run()
        i_max += 1
        self.set_paths(iteration=i_max)
        return i_max

    def handle_arc_restart(self, i_max: int, input_file_path: str) -> int:
        """
        Resume an interrupted ARC run from its restart file, or start it again from its input file if ARC left no
        restart file, and advance to the next iteration.

        Args:
            i_max (int): The current iteration number.
            input_file_path (str): The path of ARC's restart file or of ARC's input file.

        Returns:
            int: The updated iteration number (``i_max + 1``).
        """
        self.run_arc(input_file_path=input_file_path)
        self.process_arc_run()
        i_max += 1
        self.set_paths(iteration=i_max)
        return i_max

    def check_arc_args(self):
        """
        Check that all arguments in the ARC input dictionary are legal.

        Returns:
            dict: Updated ARC arguments.
        """
        if self.qm and self.qm['adapter'] == 'ARC':
            allowed_non_arc_args = ['adapter']
            for key in list(self.qm.keys()):
                if key not in inspect.getfullargspec(ARC.__init__).args and key not in allowed_non_arc_args:
                    # This argument was not extracted above, and it's not an ARC argument, remove so ARC doesn't crush
                    self.logger.error(f'Argument "{key}" passed to ARC is not allowed. NOT using it.\n'
                                      f'(if this was meant to be a T3 argument, it was not recognized).')
                    del self.qm[key]

    def run_arc(self,
                input_file_path: str | None = None,
                arc_kwargs: dict | None = None,
                ):
        """
        Run ARC.
        Either ``input_file_path`` or ``arc_kwargs`` must be specified.
        The states of the species and reactions are stored only after ARC was set up. If ARC's constructor raises, the
        new ones are not stored as pending, and the next start of T3 asks for them again.

        Args:
            input_file_path (Optional[str]): A path to an ARC input file or restart file, to take up an earlier run.
            arc_kwargs (Optional[dict]): ARC's arguments as a keyword argument dictionary, for a new run.
                                         No need to remove the ``adapter`` key if present.

        Raises:
            ValueError: If neither or both ``input_file`` and ``kwargs`` were specified,
                        or an ARC input file was specified but could not be found.
            Various ARC exceptions: If ARC crashes.
        """
        if input_file_path is None and arc_kwargs is None:
            raise ValueError('Either input_file or kwargs must be given to run ARC, got neither.')
        if input_file_path is not None and arc_kwargs is not None:
            raise ValueError('Either input_file or kwargs must be given to run ARC, not both.')
        if input_file_path is not None and not os.path.isfile(input_file_path):
            raise ValueError(f'The ARC input file {input_file_path} could not be found.')

        self.logger.info(f'\nRunning ARC (iteration {self.iteration})...')

        # At a new run, the start file of an earlier run goes first: T3 may stop at any step from here to ARC's
        # execution, and this file must never stand beside results that the end marker no longer covers.
        # When ARC starts from a file, the start file stays. restart() does this only if ARC's log has no end line, so
        # there are no such results, and without the start file a constructor that raises here would lose the way back.
        if input_file_path is None and os.path.isfile(self.paths['ARC start file']):
            os.remove(self.paths['ARC start file'])

        # A new ARC run invalidates any finalization marker left by an earlier run in this same
        # iteration: that marker describes results this run is about to replace. Leaving it would
        # make process_arc_run() treat the new run as already finalized and skip it entirely.
        self._clear_arc_finalization_marker()
        # The same holds for ARC's info file, from which process_arc_run() takes the results. A restart from ARC's own
        # restart file goes on with the same run, so the file stays then, however the caller wrote the path.
        if input_file_path is None or os.path.realpath(input_file_path) != os.path.realpath(self.paths['ARC restart']):
            self._clear_arc_info()

        if input_file_path is not None:
            arc_kwargs = read_yaml_file(input_file_path)

        arc_kwargs = arc_kwargs.copy()
        if 'adapter' in arc_kwargs:
            del arc_kwargs['adapter']

        arc_kwargs['project_directory'] = self.paths['ARC']
        if not os.path.isdir(arc_kwargs['project_directory']):
            os.makedirs(arc_kwargs['project_directory'])

        if 'project' not in arc_kwargs:
            arc_kwargs['project'] = self.project
        if 'species' in arc_kwargs.keys() and arc_kwargs['species']:
            species = list()
            for spc_ in arc_kwargs['species']:
                # A dictionary, of ARC's restart file or of the user, is read by ARC's own class. A T3Species would drop
                # what ARC found so far (geometries, rotors, the chosen transition state) and the user's coordinates.
                if not isinstance(spc_, dict):
                    spc = spc_
                elif input_file_path is not None and 'yml_path' not in spc_:
                    spc = ARCSpecies(species_dict=spc_)
                else:
                    # Also a species of the restart file with a yml_path, beside which that reader reads no switch.
                    spc = self._read_species_entry(spc_)
                key = self.get_species_key(species=spc)
                if key is not None and self._reasons_switch_thermo_off(self.species[key]):
                    spc.compute_thermo = False
                species.append(spc)
            arc_kwargs['species'] = species

        tic = datetime.datetime.now()
        if input_file_path is None and os.path.isfile(self.paths['ARC restart']):
            # The restart file of an earlier run in this folder: if T3 stopped before ARC saves its own one, a restart
            # would resume the earlier run. The file goes before ARC's constructor: this moves the log of the earlier
            # run away, and with it the line that says that the run ended, and it may raise after that.
            earlier_path = os.path.join(self.paths['ARC'], f'restart_of_an_earlier_run_{tic:%Y-%m-%d_%H%M%S_%f}.yml')
            os.replace(self.paths['ARC restart'], earlier_path)
            self.logger.info(f'The restart file of an earlier ARC run was moved to {earlier_path}')
        arc = ARC(**arc_kwargs)
        if input_file_path is None:
            # Also over the input file of an earlier run in this folder: a restart may start ARC again from this file.
            save_yaml_file(path=self.paths['ARC input'], content=arc.as_dict())

        # Neither of these two steps before the constructor of ARC. If it raised, the new species and reactions would be
        # stored as pending, and T3 does not queue those again. And the constructor moves the log of an earlier run
        # away: a start file beside the end line of that run would let a restart take the old results for new ones.
        self.dump_species_and_reactions()
        self._write_marker(path=self.paths['ARC start file'], text='ARC started')
        try:
            arc.execute()
        except Exception as e:
            self.logger.error(f'ARC crashed with {e.__class__}. Got the following error message:\n{e}')
            raise

        elapsed_time = time_lapse(tic)
        self.logger.info(f'ARC terminated, execution time: {elapsed_time}')

    def _get_arc_output_path(self) -> str:
        """
        Get the path of the file in which ARC records what it computed for each species and reaction.

        Returns:
            str: The path of ARC's ``output.yml`` in the current iteration.
        """
        return os.path.join(self.paths['ARC'], 'output', 'output.yml')

    def _get_unconverged_species_causes(self,
                                        species_keys: list[int],
                                        ) -> dict[int, str]:
        """
        Read the failure cause ARC recorded for each unconverged species: why it has no reliable thermo from ARC's
        ``output.yml``, and what went wrong with its jobs from ARC's ``status.yml``.

        Reporting only: a missing or unreadable file yields a "cause unavailable" text, never an error.

        Args:
            species_keys (list[int]): The T3 species keys that did not converge.

        Returns:
            dict[int, str]: A one-line cause description per species key.
        """
        labels = {key: self.species[key].qm_label for key in species_keys}
        job_causes = read_arc_failure_causes(path=self.paths['ARC status'], labels=list(labels.values()))
        marks, thermo_failures, _ = read_arc_thermo_marks(path=self._get_arc_output_path())
        causes = dict()
        for key, label in labels.items():
            thermo_causes = [recorded[label] for recorded in (thermo_failures, marks) if label in recorded]
            if not thermo_causes or job_causes[label] != NOTHING_RECORDED:
                thermo_causes.append(job_causes[label])
            causes[key] = '; '.join(thermo_causes)
        return causes

    @staticmethod
    def _reasons_switch_thermo_off(species: T3Species) -> bool:
        """
        Whether the reasons for computing a species all say that its thermo is not needed.

        Args:
            species (T3Species): The species.

        Returns:
            bool: Whether ARC should not compute the thermo of this species.
        """
        return all('no need to compute thermo' in reason for reason in species.reasons)

    @staticmethod
    def _reasons_ask_for_entry(species: T3Species) -> bool:
        """
        Whether one of the reasons for computing a species asks for its entry in ARC's thermo library. The user may want
        no thermo of a species, its thermo without an entry, or its energy alone.

        Args:
            species (T3Species): The species.

        Returns:
            bool: Whether ARC should write an entry for this species.
        """
        return any('no need to compute thermo' not in reason and NOT_IN_LIBRARY not in reason
                   for reason in species.reasons)

    def _select_judged_species(self,
                               arc_labels: dict[int, str],
                               ) -> dict[int, str]:
        """
        Select the species that must have an entry in ARC's thermo library: those for which T3 or the user asked for
        one. These are none if ARC was not asked for thermo.

        Args:
            arc_labels (dict[int, str]): The label in ARC of each species that ARC reported as successful, by its T3 key.

        Returns:
            dict[int, str]: The selected ones of ``arc_labels``.
        """
        if not self.qm.get('compute_thermo', True):
            return dict()
        return {key: label for key, label in arc_labels.items()
                if self.species[key].thermo_method in ESTIMATED_THERMO_METHODS
                and self._reasons_ask_for_entry(self.species[key])}

    def _select_judged_reactions(self,
                                 arc_labels: dict[int, str],
                                 ) -> dict[int, str]:
        """
        Select the reactions that must have an entry in ARC's kinetics library. These are none if ARC was not asked
        for rates. A path reaction of a P-dep network is not one of them: T3 uses its captured transition state.

        Args:
            arc_labels (dict[int, str]): The label in ARC of each reaction that ARC reported as successful, by its T3 key.

        Returns:
            dict[int, str]: The selected ones of ``arc_labels``.
        """
        if not self.qm.get('compute_rates', True):
            return dict()
        return {key: label for key, label in arc_labels.items()
                if not (self.reactions[key].is_pressure_dependent
                        and (self.reactions[key].ts_label or '').startswith(ARC_TS_LABEL_PREFIX))}

    def _find_thermo_entries(self,
                             library: str,
                             labels: dict[int, str],
                             ) -> dict[int, Entry | None]:
        """
        Find the entry of a thermo library that covers each of the given species, see ``find_covering_thermo()``.

        Args:
            library (str): The key of the library in ``self.paths``.
            labels (dict[int, str]): The label in ARC of each species, by its T3 key.

        Returns:
            dict[int, Entry | None]: The entry by the T3 key of the species, ``None`` if there is none.
        """
        entries = find_covering_thermo(library_path=self.paths[library],
                                       molecules={label: self.species[key].mol for key, label in labels.items()},
                                       logger=self.logger)
        return {key: entries[label] for key, label in labels.items()}

    def _find_earlier_thermo(self,
                             labels: dict[int, str],
                             computed_thermo: dict[int, Entry | None],
                             stored_states: dict[int, tuple[T3Status, str | None]],
                             ) -> dict[int, Entry]:
        """
        Find the species of an ARC run that have a value of an earlier ARC run in the project's own thermo library.

        An entry with the same thermo as the one of the present run is of the present run: T3 took its results before,
        and died before it wrote the end marker. The stored state is then of the present run too, and proves nothing.
        A species that is converged may have no entry, since T3 may not have asked for its thermo. One that is stored as
        failed may have an entry, since an older T3 called a species failed whatever stood in the library.

        Args:
            labels (dict[int, str]): The label in ARC of each species of the run, by its T3 key.
            computed_thermo (dict[int, Entry | None]): The entry of each of them in ARC's thermo library.
            stored_states (dict[int, tuple[T3Status, str | None]]): The status and its cause from before the run.

        Returns:
            dict[int, Entry]: The entry in the project's own library by the T3 key of the species.
        """
        computed_before = {key: label for key, label in labels.items() if key in stored_states
                           and stored_states[key][0] in (T3Status.CONVERGED, T3Status.SKIPPED, T3Status.FAILED)}
        earlier_thermo = dict()
        for key, entry in self._find_thermo_entries('T3 thermo lib', computed_before).items():
            computed = computed_thermo[key]
            if entry is not None and (computed is None or computed.thermo != entry.thermo):
                earlier_thermo[key] = entry
        return earlier_thermo

    def _keep_earlier_state(self,
                            key: int,
                            earlier_thermo: dict[int, Entry],
                            stored_states: dict[int, tuple[T3Status, str | None]],
                            ) -> bool:
        """
        Give a species, of which the present ARC run has no reliable thermo, its state and cause from before the run
        back if the project's own library has a value of an earlier run for it. This value stays, and so does its state.
        A species that was stored as failed gets nothing back: that state does not say whether ARC had marked the value.

        Args:
            key (int): The T3 key of the species.
            earlier_thermo (dict[int, Entry]): See ``_find_earlier_thermo()``.
            stored_states (dict[int, tuple[T3Status, str | None]]): The status and its cause from before the run.

        Returns:
            bool: Whether the species has its state from before the run.
        """
        if key not in earlier_thermo or stored_states[key][0] == T3Status.FAILED:
            return False
        species = self.species[key]
        species.t3_status, species.status_cause = stored_states[key]
        self.logger.info(f'ARC has no reliable thermo of species {species.qm_label} this time. '
                         f'Its value of an earlier iteration stays in the library of this project.')
        return True

    def _keep_skipped_without_new_thermo(self,
                                         arc_labels: dict[int, str],
                                         computed_thermo: dict[int, Entry | None],
                                         stored_states: dict[int, tuple[T3Status, str | None]],
                                         ) -> None:
        """
        Give a species that was skipped or failed before the present ARC run its state and cause back, with a warning,
        if the new value did not get into the project's own thermo library: its entry was refused, or the library could
        not be read or written. The species would else be converged while an old entry that ARC marked, or may have
        marked, or none, stands there. This looks into the library, since the append says nothing of what it refused.
        A species that was failed gets nothing back if no entry of it was asked for: it is converged without one.

        Args:
            arc_labels (dict[int, str]): The label in ARC of each species that ARC reported as successful, by its T3 key.
            computed_thermo (dict[int, Entry | None]): The entry of each species in ARC's thermo library.
            stored_states (dict[int, tuple[T3Status, str | None]]): The status and its cause from before the run.
        """
        judged = self._select_judged_species(arc_labels)
        labels = {key: label for key, label in arc_labels.items()
                  if key in stored_states and self.species[key].t3_status == T3Status.CONVERGED
                  and (stored_states[key][0] == T3Status.SKIPPED
                       or stored_states[key][0] == T3Status.FAILED and key in judged)}
        for key, entry in self._find_thermo_entries('T3 thermo lib', labels).items():
            computed = computed_thermo[key]
            if entry is not None and computed is not None and entry.thermo == computed.thermo:
                continue
            species = self.species[key]
            species.t3_status, species.status_cause = stored_states[key]
            self.logger.warning(f'The thermo of species {species.qm_label} is still not refined: the value that ARC '
                                f'computed this time did not get into the library of this project. The cause from '
                                f'before stays: {species.status_cause or "cause unknown"}.')

    def _judge_computed_thermo(self,
                               arc_labels: dict[int, str],
                               computed_thermo: dict[int, Entry | None],
                               earlier_thermo: dict[int, Entry],
                               stored_states: dict[int, tuple[T3Status, str | None]],
                               ) -> tuple[set[str], set[str]]:
        """
        Set the status of species to ``T3Status.SKIPPED``, with a warning, if T3 asked for their thermo and ARC
        left them out of its thermo library or marked their entry as not reliable. ARC reports success for these.
        A species that has a value of an earlier ARC run keeps the state of that one, see ``_keep_earlier_state()``.
        A species of which no entry was asked for stays converged, so an entry of it that ARC marked is not wanted.

        Args:
            arc_labels (dict[int, str]): The label in ARC of each species that ARC reported as successful, by its T3 key.
            computed_thermo (dict[int, Entry | None]): The entry of each species in ARC's thermo library.
            earlier_thermo (dict[int, Entry]): See ``_find_earlier_thermo()``.
            stored_states (dict[int, tuple[T3Status, str | None]]): The status and its cause from before the run.

        Returns:
            tuple[set[str], set[str]]:
                - The labels that ARC marked. Their entries must not reach the shared thermo library.
                - Those of them that T3 did not ask for. Their entries must not reach the project's own library either.
        """
        marks, thermo_failures, unread = read_arc_thermo_marks(path=self._get_arc_output_path())
        judged = self._select_judged_species(arc_labels)
        asked_for = {computed_thermo[key].label for key in judged if computed_thermo[key] is not None}
        not_wanted = {computed_thermo[key].label for key in arc_labels
                      if computed_thermo[key] is not None and computed_thermo[key].label in marks} - asked_for
        for label in sorted(not_wanted):
            self.logger.info(f'ARC marked the thermo of {label} as not reliable ({marks[label]}). T3 did not ask for it, '
                             f'and leaves it out of its libraries.')
        if judged:
            if unread is not None:
                self.logger.info(unread)
            for key, label in judged.items():
                species = self.species[key]
                entry_label = computed_thermo[key].label if computed_thermo[key] is not None else None
                is_reliable = entry_label is not None and entry_label not in marks
                if is_reliable or self._keep_earlier_state(key, earlier_thermo, stored_states):
                    continue
                if entry_label is None:
                    cause = '; '.join(causes[label] for causes in (marks, thermo_failures) if label in causes)
                    self.logger.warning(f'The thermo of species {species.qm_label} is not refined: ARC left it out of '
                                        f'its thermo library ({cause or "cause unknown"}). '
                                        f'RMG will use its own estimate.')
                    species.status_cause = cause or None
                else:
                    self.logger.warning(f'The thermo of species {species.qm_label} is not counted as refined: ARC '
                                        f'marked it in its thermo library ({marks[entry_label]}). It is kept in this '
                                        f"project's library only, not in the shared library.")
                    species.status_cause = f"ARC marked its thermo, which is in this project's library: " \
                                           f'{marks[entry_label]}'
                species.t3_status = T3Status.SKIPPED
        return set(marks), not_wanted

    def _judge_computed_rates(self,
                              arc_labels: dict[int, str],
                              rate_failures: dict[str, str],
                              ) -> None:
        """
        Set the status of reactions to ``T3Status.SKIPPED``, with a warning, if ARC left them out of its kinetics
        library. ARC may report success for these, since that is the convergence of the transition state.

        Not judged are all reactions if ARC was not asked for rates or if its library cannot be read, and a path
        reaction of a P-dep network, for which T3 uses the captured transition state and not the library.

        Args:
            arc_labels (dict[int, str]): The label in ARC of each reaction that ARC reported as successful, by its T3 key.
            rate_failures (dict[str, str]): The cause per label of a reaction for which ARC has no rate.
        """
        judged = self._select_judged_reactions(arc_labels)
        if not judged:
            return
        try:
            covered_labels = read_kinetics_library_labels(library_path=self.paths['ARC kinetics lib'])
        except (OSError, ValueError) as e:
            self.logger.warning(f'Could not read the kinetics library {self.paths["ARC kinetics lib"]}, so T3 goes by '
                                f'what ARC reported and does not check that each computed reaction has a rate: {e}')
            return
        for key, label in judged.items():
            if label not in covered_labels:
                reaction, cause = self.reactions[key], rate_failures.get(label)
                self.logger.warning(f'The rate of reaction {reaction.qm_label} is not refined: ARC left it out of its '
                                    f'kinetics library ({cause or "cause unknown"}). RMG will use its own estimate.')
                reaction.t3_status, reaction.status_cause = T3Status.SKIPPED, cause

    def process_arc_run(self):
        """
        Process an ARC run.
        Sets the self.species[<key>]['converged'] and the self.rxns[<key>]['converged'] parameters.
        A species whose thermo ARC left out of its library, or marked as not reliable, is not counted as converged,
        and neither is a reaction whose rate ARC left out. The cause is kept with each that is not converged.
        If ARC computed a species in an earlier iteration too, its state is that of the value in the project's own
        thermo library: a reliable value takes the place of a marked one, any other new result changes nothing.
        If an older T3 stored the species as failed, a reliable value takes the place of the one in this library, and
        with any other new result the state is that of this result. If the library refuses the reliable value, a species
        that was skipped or failed stays so.
        A value that ARC marked and that T3 did not ask for gets into no library.

        Todo:
            - Check for non-physical species in unconverged species.
        """
        if self.check_arc_finalization_complete():
            # This ARC run was already finalized, so a redundant call is skipped outright rather
            # than relying on each step below to no-op. That the steps DO each no-op is a separate,
            # deliberately maintained property (see ARC_FINALIZATION_MARKER_VERSION) -- it is what
            # makes a marker-version redo safe, and this guard never fires on that path, since a
            # legacy or future marker reads as "not finalized" by design.
            self.logger.info(f'ARC finalization already completed for iteration {self.iteration}, skipping.')
            return

        # Capture first. It is the only step here whose inputs are ephemeral: ARC deletes and
        # recreates calcs/statmech/kinetics/ at the top of its next rate pass. Everything below
        # reads durable state, so if the ARC-info parsing or the library append were to raise with
        # capture sequenced after them, the artifacts would be gone before capture ever ran.
        self._capture_pdep_ts_artifacts()

        # Build the hybrid P-dep network inputs from the capture ALONE, immediately after it: the
        # capture is the hybrid write's only input, and doing it here (before ARC-info processing)
        # keeps everything that depends on the ephemeral ARC artifacts together at the top.
        # Gated on the capture directory existing rather than done unconditionally: when
        # _capture_pdep_ts_artifacts() returned without creating one, it has ALREADY proven that
        # nothing PDep was queued this iteration (an empty sidecar with orphaned artifacts raises
        # there, it never falls through to here), so a missing capture directory at this exact
        # point is positive evidence of "no PDep work", not missing evidence being shrugged off.
        # _write_pdep_hybrid_network_inputs() itself stays strict: called with no capture on disk
        # it raises (via verify_capture) rather than skipping.
        if os.path.isdir(self.paths['PDep capture']):
            self._write_pdep_hybrid_network_inputs()

        unconverged_spc_keys, converged_spc_keys = list(), list()
        unconverged_rxn_keys, converged_rxn_keys = list(), list()
        arc_labels, arc_rxn_labels, all_arc_labels = dict(), dict(), dict()
        # Over the end marker of an older T3 the stored states are those of this same ARC run, not of an earlier one.
        stored_states = dict() if self.has_older_arc_finalization_marker() else \
            {key: (species.t3_status, species.status_cause) for key, species in self.species.items()}
        rate_failures = read_arc_rate_failures(path=self._get_arc_output_path())
        if os.path.isfile(self.paths['ARC info']):
            content = read_yaml_file(path=self.paths['ARC info'])
            # ARC knows T3's own label alone. A label of the user may be the same as that of T3 for another species.
            keys = {species.qm_label: key for key, species in self.species.items()}
            for species in content['species']:
                key = keys.get(species['label'])
                if key is not None:
                    all_arc_labels[key] = species['label']
                    if species['success']:
                        converged_spc_keys.append(key)
                        arc_labels[key] = species['label']
                        self.species[key].t3_status, self.species[key].status_cause = T3Status.CONVERGED, None
                    else:
                        unconverged_spc_keys.append(key)
                        self.species[key].t3_status = T3Status.FAILED
            for reaction in content['reactions']:
                key = self.get_reaction_key(label=reaction['label'])
                if key is not None:
                    if reaction['success']:
                        converged_rxn_keys.append(key)
                        arc_rxn_labels[key] = reaction['label']
                        self.reactions[key].t3_status, self.reactions[key].status_cause = T3Status.CONVERGED, None
                    else:
                        unconverged_rxn_keys.append(key)
                        self.reactions[key].t3_status = T3Status.FAILED
                        self.reactions[key].status_cause = rate_failures.get(reaction['label'])
        else:
            raise ValueError(f'ARC did not save a project_info.yml file (expected to find it in {self.paths["ARC info"]}, '
                             f'something must be wrong.')
        species_causes = self._get_unconverged_species_causes(unconverged_spc_keys)
        for key, cause in species_causes.items():
            self.species[key].status_cause = cause
        self.logger.log_unconverged_species_and_reactions(
            species_keys=unconverged_spc_keys,
            species_dict=self.species,
            reaction_keys=unconverged_rxn_keys,
            reaction_dict=self.reactions,
            iteration=self.iteration,
            species_causes=species_causes,
        )
        computed_thermo = self._find_thermo_entries('ARC thermo lib', all_arc_labels)
        earlier_thermo = self._find_earlier_thermo(all_arc_labels, computed_thermo, stored_states)
        for key in unconverged_spc_keys:
            self._keep_earlier_state(key, earlier_thermo, stored_states)
        marked_labels, not_wanted_labels = self._judge_computed_thermo(arc_labels, computed_thermo, earlier_thermo,
                                                                       stored_states)
        # ARC marked the entry of a species that was skipped, and may have marked the one of a species that an older T3
        # stored as failed. Now that ARC has a reliable value, this one takes the place.
        replaced_labels, failed_before_labels = dict(), set()
        for key, entry in earlier_thermo.items():
            computed = computed_thermo[key]
            # append_to_rmg_library() leaves a marked entry out too, unless T3 asked for its thermo for another species.
            if stored_states[key][0] in (T3Status.SKIPPED, T3Status.FAILED) \
                    and self.species[key].t3_status == T3Status.CONVERGED \
                    and computed is not None and computed.label not in marked_labels:
                replaced_labels[computed.label] = entry.label
                if stored_states[key][0] == T3Status.FAILED:
                    failed_before_labels.add(computed.label)
        self._judge_computed_rates(arc_rxn_labels, rate_failures)
        if len(converged_spc_keys) or len(converged_rxn_keys):
            # we calculated something, add to thermo/kinetic library
            append_to_rmg_libraries(library_name=self.t3['options']['library_name'],
                                    shared_library_name=self.t3['options']['shared_library_name'],
                                    paths=self.paths,
                                    logger=self.logger,
                                    not_shared=marked_labels,
                                    replaced=replaced_labels,
                                    not_wanted=not_wanted_labels,
                                    failed_before=failed_before_labels)
            self._keep_skipped_without_new_thermo(arc_labels, computed_thermo, stored_states)

        # clear the calculated objects from self.qm:
        self.qm['species'], self.qm['reactions'] = list(), list()
        self.dump_species_and_reactions()

        # Write the durable ARC finalization marker LAST, only once everything above (ARC-info
        # processing, library updates, and TS artifact capture) has completed without raising. See
        # check_arc_finalization_complete(): its presence is what tells a restart that this ARC
        # run's finalization is fully done and must not be redone; if anything above raised, this
        # line is never reached and the marker stays absent, so a restart correctly retries.
        self._mark_arc_finalization_complete()

    def _capture_pdep_ts_artifacts(self):
        """
        Capture, once and durably, every PDep transition state QM artifact ARC produced for the run
        this call to ``process_arc_run()`` is processing.

        Reads the join sidecar from disk (``t3.pdep.join.read_ts_join_sidecar``) rather than from
        ``self.qm['reactions']`` or ``self.pdep_ts_join_records``: neither in-memory object survives
        a restart intact (``self.qm['reactions']`` holds plain ``reaction.copy()`` objects that
        discard everything but ``ts_label``, and ``self.pdep_ts_join_records`` is only ever populated
        within a single ``determine_species_from_pdep_network()`` call), so the sidecar written
        pre-ARC via ``write_ts_join_sidecar`` is the only durable record of which transition states
        were queued -- including across a crash and restart.

        An iteration that queued no PDep transition states -- the common case -- must incur zero
        cost and zero side effects here: ``read_ts_join_sidecar`` returns ``[]`` when no sidecar file
        exists, which means "none were queued", not "the join was lost", so returning immediately in
        that case is a deliberate no-op, not an error being suppressed.

        A verified capture already on disk is authoritative for replay: ``run_arc()`` never
        modifies or clears the capture directory (it only ever clears T3's two marker files), so
        if a capture from an earlier attempt at this same iteration already holds a verified,
        identity-matched, non-empty result, re-running ``capture_ts_artifacts`` here would be
        redundant at best and dangerous at worst if ARC has since deleted the artifacts it read the
        first time. ``_pdep_capture_is_authoritative`` makes that skip/raise/proceed decision; see
        its docstring for the exact three-way split.

        Raises:
            ValueError: Anything ``capture_ts_artifacts`` itself raises (e.g. a missing or escaping
                       log file, a torn or corrupted vendored copy, a duplicate transition state
                       label), or anything ``_pdep_capture_is_authoritative`` raises (an existing
                       capture whose identity does not match this iteration). This is intentionally
                       NOT swallowed: an iteration that DID queue PDep transition states but whose
                       capture failed, or produced no artifact for a transition state ARC was
                       actually queued to compute, must stop T3 rather than silently continue, since
                       ARC deletes and recreates ``calcs/statmech/kinetics/`` on its next rate pass
                       -- there would be no second chance to capture what failed here.
        """
        join_records = read_ts_join_sidecar(self.paths['ARC'])
        if not join_records:
            # No sidecar means "none were queued" -- unless ARC actually produced T3-labelled
            # transition state artifacts, in which case the join that named them has been lost and
            # those artifacts cannot be attributed to any network. Treating that as an empty
            # iteration would silently abandon completed QM work, so fail closed instead.
            orphaned = self._find_orphaned_ts_artifacts()
            if orphaned:
                raise ValueError(f'Found {len(orphaned)} T3-labelled transition state artifact(s) in '
                                 f'{self.paths["ARC"]} but no join sidecar naming them: {sorted(orphaned)}.\n'
                                 f'The join record was lost, so these artifacts cannot be attributed to a '
                                 f'P-dep network. Refusing to finalize rather than abandon them.')
            return

        capture_dir = self.paths['PDep capture']
        if self._pdep_capture_is_authoritative(capture_dir=capture_dir, join_records=join_records):
            self.logger.info(f'A verified, identity-matched PDep transition state capture already '
                             f'exists at {capture_dir}; skipping re-capture for this iteration.')
            # The missing-artifact refusal below MUST also be evaluated here, from the existing
            # capture's own frozen per-transition-state statuses. Skipping re-capture is not the
            # same as having nothing left to check: a PARTIAL capture (some queued transition states
            # produced artifacts, others did not) is refused on its first attempt, yet it verifies,
            # matches this iteration's identity, and has captured_artifact_count > 0 -- so without
            # this call the replay would return early, jump straight over the refusal, and finalize,
            # permanently abandoning the transition states that never produced QM. The two guards
            # would silently cancel each other out.
            manifest = read_yaml_file(path=os.path.join(capture_dir, CAPTURE_MANIFEST_FILE_NAME))
            self._refuse_if_queued_ts_lack_artifacts(
                statuses_by_key={(entry.get('network_id'), entry.get('network_ts_label')): entry.get('status')
                                 for entry in manifest.get('transition_states', [])},
                join_records=join_records,
            )
            return

        result = capture_ts_artifacts(
            join_records=join_records,
            arc_project_directory=self.paths['ARC'],
            capture_dir=capture_dir,
            # The sidecar's frozen network identities (source path, content hash at selection time,
            # ME method), read from disk for the same restart-survival reason join_records is:
            # capture_ts_artifacts re-hashes each LIVE network file against these and vendors it.
            networks=read_ts_join_networks(self.paths['ARC']),
            # The sensitivity evidence that justified selecting each transition state, read off the
            # DURABLE join records (frozen there at queue time by `queue_pdep_transition_states`) --
            # never re-derived from `self.pdep_network_selections`, which is empty on a restart.
            sensitivity_by_ts={record.key: (record.coefficient, record.delta_ln_k) for record in join_records},
        )
        self.logger.info(f'Captured {len(result.records)} PDep transition state QM artifact '
                         f'record(s) into {result.capture_dir}.')
        self._refuse_if_queued_ts_lack_artifacts(
            statuses_by_key={record.key: record.status for record in result.records},
            join_records=join_records,
        )

    def _confine_to_pdep_hybrid_root(self, network_id: str) -> str:
        """
        Resolve ``network_id`` to its per-network directory under ``self.paths['PDep hybrid']``,
        refusing any id that escapes that root.

        ``network_id`` comes straight from the capture manifest -- an artifact this code trusts for
        its CONTENTS but never as a raw filesystem path segment. A crafted or corrupted manifest
        could carry ``'../../etc'`` or an absolute path, which ``os.path.join()`` would happily
        honor, placing a generated Arkane input outside the iteration entirely. Producer-side ids
        being well-formed today is not a property of the id at this read site.

        Mirrors ``t3.pdep.capture._confine_to_capture_dir`` and ``t3.pdep.discovery._confine_to_
        project``: realpath + commonpath, never ``str.startswith()``, which a sibling directory
        sharing the root's name as a prefix defeats ('<root>-old' passes a prefix test against
        '<root>'). Kept local rather than reusing capture.py's helper, whose message speaks of a
        capture directory and verification -- a non-sequitur on this write path.

        Args:
            network_id (str): The manifest-supplied network id to use as a path segment.

        Returns:
            str: The resolved, confined per-network directory.

        Raises:
            ValueError: If ``network_id`` resolves outside the hybrid root, or to the root itself;
                       or if ``network_id`` is not a single, safe filename component (contains a
                       path separator, or is empty/'.'/'..'/absolute).
        """
        hybrid_root = self.paths['PDep hybrid']
        # A network_id containing a path separator (e.g. 'a/b') still resolves UNDER the hybrid
        # root and would pass the realpath+commonpath check below -- but
        # _prune_stale_pdep_hybrid_outputs compares raw accepted network_ids against TOP-LEVEL
        # os.listdir() names, so 'a/b' and a top-level 'a' entry would collide there. Requiring a
        # single safe path component here closes that collision at the source, before any path is
        # ever built from it.
        if (not network_id or network_id in ('.', '..') or os.path.isabs(network_id)
                or os.sep in network_id or (os.altsep and os.altsep in network_id)):
            raise ValueError(
                f"The PDep capture manifest's network_id {network_id!r} is not a single, safe "
                f"filename component (it is empty, '.', '..', absolute, or contains a path "
                f"separator). Refusing to write a hybrid input for it.")
        resolved_hybrid_root = os.path.realpath(hybrid_root)
        resolved_network_dir = os.path.realpath(os.path.join(hybrid_root, network_id))
        if resolved_network_dir == resolved_hybrid_root \
                or os.path.commonpath([resolved_hybrid_root, resolved_network_dir]) != resolved_hybrid_root:
            raise ValueError(
                f"The PDep capture manifest's network_id '{network_id}' resolves outside its "
                f"allowed 'PDep hybrid' root: '{network_id}' resolves to '{resolved_network_dir}', "
                f"which is not under '{resolved_hybrid_root}'. Refusing to write a hybrid input "
                f"for it.")
        return resolved_network_dir

    def _prune_stale_pdep_hybrid_outputs(self, accepted_network_ids: set) -> None:
        """
        Remove every per-network directory under ``self.paths['PDep hybrid']`` that is NOT in
        ``accepted_network_ids``.

        ``_write_pdep_hybrid_network_inputs`` is re-entrant across restarts (e.g. a legacy or
        future-version finalization marker forces ``process_arc_run()`` to redo finalization over
        an iteration that may already carry hybrid outputs from a PRIOR pass). Without this prune,
        three cases leak a prior pass's ``input.py`` forward: a network refused THIS pass (partial
        QM coverage), a network entirely absent from THIS pass's manifest (dropped between passes),
        and a capture that now resolves to zero captured artifacts. Any of the three would let a
        downstream consumer read a hybrid QM P-dep input for a network T3 no longer stands behind.

        Only entries actually listed by ``os.listdir()`` are ever joined onto ``hybrid_root`` here
        -- never a manifest-supplied ``network_id`` -- so this helper is confinement-safe by
        construction regardless of the separate network_id confinement check in the caller.

        Args:
            accepted_network_ids (set): The network_ids accepted on THIS pass; every other entry
                                        found under the hybrid root is removed.

        Raises:
            ValueError: If an entry under the hybrid root is not a plain directory (e.g. a file or
                       a symlink) -- something T3 itself would never have written there, so fail
                       closed rather than silently deleting (or silently leaving) unexpected
                       content of unknown provenance; or if an ACCEPTED network's destination
                       exists as something other than a plain directory (e.g. a file blocking the
                       writer from later creating it).
        """
        hybrid_root = self.paths['PDep hybrid']
        if not os.path.isdir(hybrid_root):
            return
        # Preflight the ENTIRE root before deleting anything: judge every entry -- both what will
        # be removed and what will be kept -- acceptable first, and only once the whole root has
        # passed does this function delete a single thing. Validating and deleting in the same
        # os.listdir() pass let a stale directory be rmtree'd before a LATER entry was ever
        # inspected; if that later entry then turned out to be unacceptable, the raise left a
        # half-pruned tree behind (the already-removed entries gone, the rest still present).
        # Preflighting first means a raise here can never follow a deletion.
        stale_dirs_to_remove = list()
        for entry_name in os.listdir(hybrid_root):
            entry_path = os.path.join(hybrid_root, entry_name)
            if entry_name in accepted_network_ids:
                # An accepted network's destination must itself already be a plain directory (or
                # not exist yet at all) -- if a prior pass (or anything else) left a plain FILE at
                # this name, the writer would later try to create this network's input.py
                # underneath it and blow up well AFTER this prune had already deleted other,
                # unrelated stale entries. Catching it here, before any deletion, gives an accepted
                # destination the same all-or-nothing guarantee a stale entry already gets below.
                if os.path.islink(entry_path) or (os.path.exists(entry_path) and not os.path.isdir(entry_path)):
                    raise ValueError(
                        f"Refusing to write PDep hybrid outputs: the destination for accepted "
                        f"network '{entry_name}' at '{entry_path}' exists but is not a plain "
                        f"directory T3 itself would have written (e.g. a file or a symlink). Manual "
                        f"inspection is required before this iteration's hybrid outputs can be "
                        f"safely written.")
                continue
            if os.path.islink(entry_path) or not os.path.isdir(entry_path):
                raise ValueError(
                    f"Refusing to prune stale PDep hybrid outputs: '{entry_path}' under "
                    f"'{hybrid_root}' is not a plain directory T3 itself would have written "
                    f"(e.g. a file or a symlink). Manual inspection is required before this "
                    f"iteration's hybrid outputs can be safely rebuilt.")
            stale_dirs_to_remove.append(entry_path)

        for entry_path in stale_dirs_to_remove:
            self.logger.info(f"Removing stale PDep hybrid output '{entry_path}': its network is not "
                             f'among those accepted on this pass.')
            shutil.rmtree(entry_path)

    def _write_pdep_hybrid_network_inputs(self) -> dict:
        """
        Build one hybrid Arkane P-dep input file per captured network, from the capture ALONE.

        Every input comes from the durable capture directory (``self.paths['PDep capture']``): the
        vendored network source and frozen ME method from the manifest's authoritative ``networks``
        block, the frozen energy-reference settings from its ``energy_settings`` block, and the
        vendored QM artifacts under ``qm/``. Neither the ARC project directory nor the RMG
        ``pdep/`` directory is ever read -- both may already be gone by the time this runs (ARC
        deletes and recreates ``calcs/statmech/kinetics/`` at the top of its next rate pass, RMG
        regenerates ``pdep/`` on its next run), and surviving exactly that is the reason the
        capture exists. This method deliberately touches no ``self.paths`` key other than
        ``'PDep capture'`` (input) and ``'PDep hybrid'`` (output).

        Only transition states whose captured artifact status is ``ARTIFACT_STATUS_USABLE`` are
        switched to QM/RRKM; every other transition state in a written network stays RMG/ILT.
        Whether a network's usable coverage is good enough to hybridize AT ALL is decided per
        network by ``evaluate_pdep_hybrid`` with its strict default (every selected transition
        state must be usable): a partially-covered network is refused -- left entirely RMG/ILT and
        loudly logged -- rather than half-written, because a hybrid missing QM for one of its most
        uncertain transition states is a degradation of what was asked for, not a free win.

        Returns:
            dict: ``network_id -> HybridNetworkResult`` for every network whose hybrid input was
                  written under ``self.paths['PDep hybrid']/<network_id>/input.py``. Networks the
                  evaluation refused, and captures holding zero captured artifacts, contribute no
                  entry.

        Raises:
            ValueError: If no capture exists at ``self.paths['PDep capture']`` or the one that does
                       fails ``verify_capture`` -- a missing capture is never treated as "nothing
                       to do" here; the only caller allowed to skip this method is
                       ``process_arc_run()``, which first proves no capture was ever taken. Also if
                       a manifest entry carries an unrecognized status or claims usable status
                       without a captured artifact (both surface through ``TSArtifactRecord`` /
                       ``evaluate_pdep_hybrid``), or if the writer itself refuses (see
                       ``write_hybrid_network_input_file``).
        """
        capture_dir = self.paths['PDep capture']
        verified = verify_capture(capture_dir)
        if verified.captured_artifact_count == 0:
            # A VERIFIED capture with zero captured artifacts (every transition state not_queued /
            # already_present / unusable) has nothing to hybridize. This is a positive verdict off
            # a verified manifest, not missing evidence being shrugged off: verify_capture raised
            # above if the capture was absent, torn, or malformed. It is NOT license to leave a
            # PRIOR pass's hybrid outputs in place: a re-run of the same iteration (e.g. over a
            # legacy finalization marker) that now resolves to zero captured artifacts must clear
            # 'PDep hybrid' just like the ordinary path below does, or a stale QM/RRKM input for a
            # network this pass no longer stands behind would survive undetected.
            self._prune_stale_pdep_hybrid_outputs(accepted_network_ids=set())
            self.logger.info(f'The PDep capture at {capture_dir} holds no captured QM artifacts; '
                             f'no hybrid network inputs to write.')
            return dict()

        # Group the records verify_capture ALREADY built and validated (status/path consistency,
        # confined artifact paths) -- never re-read the manifest here. A second, independent read
        # of the same file (via read_yaml_file) would trust whatever is on disk at THIS moment
        # rather than what was actually verified a moment ago, reopening exactly the
        # check-then-use race verify_capture's re-verification exists to close (e.g. a concurrent
        # re-capture, or a manifest edited between the two reads). Structurally non-vacuous:
        # verify_capture refuses a manifest whose transition_states list is empty and one whose
        # entries lack a network_id, so records_by_network below is never empty when this point is
        # reached.
        records_by_network = dict()
        for record in verified.ts_records:
            records_by_network.setdefault(record.network_id, list()).append(record)

        # The ONE way to turn the frozen manifest block into validated settings; shared by every
        # network in this capture (the capture froze a single energy reference for the iteration).
        energy_settings = QMEnergySettings.from_frozen(verified.energy_settings)

        # Evaluate every network's accept/refuse verdict UP FRONT, before writing or pruning
        # anything. This is what lets pruning happen strictly BEFORE the write loop below: a
        # network refused THIS pass (or dropped from the manifest since a prior pass) must have
        # its 'PDep hybrid' output removed, and a network accepted this pass must still land its
        # input.py afterwards -- reversing that order (prune-after-write) would risk a refused
        # network's stale directory surviving a raise partway through the loop, or an accepted
        # network's fresh write being deleted by a pruning pass that runs too late.
        evaluations = {network_id: evaluate_pdep_hybrid(artifacts=records)
                       for network_id, records in records_by_network.items()}
        accepted_network_ids = {network_id for network_id, evaluation in evaluations.items()
                                if evaluation.accepted}
        # Confine EVERY network_id in the manifest before the prune below deletes anything. The
        # prune is destructive and is driven by these very ids (an id not among them marks a
        # directory for removal), so validating them only at the write site would let a manifest
        # T3 is about to REFUSE still delete a previous pass's legitimate outputs on its way to
        # being rejected. A manifest that fails validation must not get to touch the output tree
        # at all -- validate the whole thing, then destroy.
        network_dirs = {network_id: self._confine_to_pdep_hybrid_root(network_id)
                        for network_id in records_by_network}
        self._prune_stale_pdep_hybrid_outputs(accepted_network_ids=accepted_network_ids)

        results = dict()
        for network_id, records in records_by_network.items():
            evaluation = evaluations[network_id]
            if not evaluation.accepted:
                self.logger.warning(f"Not writing a hybrid P-dep input for network '{network_id}': "
                                    f'{evaluation.reason} The network stays entirely RMG/ILT.')
                continue
            qm_transition_states = {record.network_ts_label: record.artifact_path
                                    for record in records
                                    if record.status == ARTIFACT_STATUS_USABLE}
            # The manifest's authoritative networks block covers exactly the networks the
            # transition state entries reference (verify_capture enforces both directions), so
            # this lookup cannot miss -- and if it somehow did, the KeyError is the correct,
            # loud outcome.
            network_entry = verified.networks[network_id]
            # DOF-normalize: extract each QM transition state through Arkane into vibration-only
            # inline data (E0, frequencies, imaginary mode) on the hybrid header's one energy
            # reference, so the TS is spliced with a degrees-of-freedom treatment consistent with the
            # network's vibration-only wells rather than as a full conformer that makes the master
            # equation go singular (I-023). Well adoption is left to the PES loop; here every well
            # stays its RMG estimate, which is already vibration-only, so the network is consistent.
            ts_conformers, _ = extract_dof_conformers(
                transition_states=qm_transition_states, wells={}, energy_settings=energy_settings)
            result = write_hybrid_network_input_file(
                source_path=os.path.join(capture_dir, network_entry['captured_path']),
                # Already confined to the 'PDep hybrid' root above, before the prune ran.
                dest_path=os.path.join(network_dirs[network_id], 'input.py'),
                method=network_entry['method'],
                qm_transition_states=ts_conformers,
                energy_settings=energy_settings,
            )
            self.logger.info(f"Wrote a hybrid P-dep network input for '{network_id}' to "
                             f'{result.dest_path}: QM/RRKM for {list(result.qm_ts_labels)}, '
                             f'RMG/ILT for {list(result.ilt_ts_labels)}.')
            for warning in result.warnings:
                self.logger.warning(warning)
            results[network_id] = result
        return results

    def _refuse_if_queued_ts_lack_artifacts(self, statuses_by_key: dict, join_records: list):
        """
        Refuse to finalize when a transition state ARC was actually queued to compute produced no
        artifact.

        A transition state that was QUEUED to ARC (as opposed to ``already_present`` or
        ``not_queued``, neither of which ever expects an artifact from this ARC run) but whose
        artifact is MISSING means ARC either never produced it or it was cleaned up before capture
        ran. Finalizing anyway would silently abandon QM work T3 believed it was waiting on, leaving
        an incomplete manifest with no trace that anything is missing at all -- and ARC deletes and
        recreates ``calcs/statmech/kinetics/`` on its next rate pass, so there is no second chance.

        Deliberately shared by BOTH paths in ``_capture_pdep_ts_artifacts`` -- the freshly-captured
        one and the skip-re-capture one. Evaluating it only after a fresh capture would let a replay
        over an already-written PARTIAL capture slip past it entirely, which is exactly how the
        authoritative-capture guard and this one would otherwise cancel each other out.

        Args:
            statuses_by_key (dict): Artifact status per ``(network_id, network_ts_label)`` key,
                                    sourced either from a fresh capture's records or from an
                                    existing capture manifest's frozen entries.
            join_records (list): This iteration's join records, carrying what was actually queued.

        Raises:
            ValueError: If any QUEUED transition state has no artifact.
        """
        join_status_by_key = {record.key: record.status for record in join_records}
        missing_queued_labels = sorted(
            key[1] for key, status in statuses_by_key.items()
            if status == ARTIFACT_STATUS_MISSING and join_status_by_key.get(key) == JOIN_STATUS_QUEUED
        )
        if missing_queued_labels:
            raise ValueError(f'{len(missing_queued_labels)} transition state(s) were queued to ARC for '
                             f'PDep refinement but produced no artifact after this capture pass: '
                             f'{missing_queued_labels}. ARC deletes and recreates '
                             f'calcs/statmech/kinetics/ on its next rate pass, so there will be no '
                             f'second chance to capture these -- finalizing silently would abandon '
                             f'them with an incomplete manifest. Refusing to finalize.')

    def _pdep_capture_is_authoritative(self, capture_dir: str, join_records: list) -> bool:
        """
        Decide whether an existing PDep capture at ``capture_dir`` is authoritative for this
        iteration's join records, so ``_capture_pdep_ts_artifacts`` should skip re-capturing
        entirely, or whether no usable capture exists yet and a normal capture should proceed, or
        whether an existing capture is ambiguous enough that finalizing must be refused outright.

        Locked design (not to be relitigated): a verified capture is authoritative for replay --
        ``run_arc()`` never clears or modifies the capture directory itself, only T3's two marker
        files, so any capture found here was either written by this iteration or is stale from an
        unrelated one. A proven new ARC run may supersede a prior capture ONLY transactionally, from
        inside ``capture_ts_artifacts``'s own backstop refusal (which refuses to overwrite a valid
        non-empty capture with an empty one when ``supersede=False``) -- this method must never pass
        ``supersede=True`` to force that decision.

        Returns:
            bool: True if ``capture_dir`` holds a verified capture whose identity (ARC project
                 directory, and the exact set of ``(network_id, network_ts_label)`` keys) matches
                 this iteration's join records, AND whose ``captured_artifact_count`` is greater
                 than zero -- i.e. it already holds real captured artifacts, so re-capturing would
                 be redundant. False if no valid capture exists yet, or one exists with matching
                 identity but zero captured artifacts (an insufficiency, not an identity mismatch --
                 letting capture proceed normally is safe and lets the missing-artifact guard in
                 ``_capture_pdep_ts_artifacts`` catch any transition state still genuinely missing).

        Raises:
            ValueError: If a verified capture exists at ``capture_dir`` but its identity does not
                       match this iteration -- a different ARC project directory, or a different set
                       of transition states. Reusing (or silently overwriting) it could attribute
                       another iteration's or another ARC project's QM results to this one, which is
                       exactly the kind of ambiguity this module refuses to guess through.
        """
        try:
            existing = verify_capture(capture_dir)
        except ValueError:
            # No capture on disk, or one that is absent/malformed/torn: nothing valid to reuse,
            # so capture_ts_artifacts must run normally (and, per its own docstring, will raise on
            # a genuinely torn capture rather than silently overwriting it).
            return False

        manifest_path = os.path.join(capture_dir, CAPTURE_MANIFEST_FILE_NAME)
        manifest = read_yaml_file(path=manifest_path)
        manifest_arc_dir = manifest.get('arc_project_directory')
        current_arc_dir = self.paths['ARC']
        if manifest_arc_dir is None or os.path.realpath(manifest_arc_dir) != os.path.realpath(current_arc_dir):
            raise ValueError(f'A PDep transition state capture already exists at {capture_dir}, but '
                             f'its manifest names a different ARC project directory '
                             f'({manifest_arc_dir!r}) than this iteration\'s ({current_arc_dir!r}). '
                             f'Refusing to reuse or overwrite it: attributing it to this iteration '
                             f'could silently mix QM results captured from an unrelated ARC run.')

        manifest_keys = {(entry.get('network_id'), entry.get('network_ts_label'))
                         for entry in manifest.get('transition_states', [])}
        current_keys = {record.key for record in join_records}
        if manifest_keys != current_keys:
            raise ValueError(f'A PDep transition state capture already exists at {capture_dir} for '
                             f'ARC project directory {current_arc_dir}, but it names a different set '
                             f'of transition states than this iteration\'s join sidecar (captured: '
                             f'{sorted(manifest_keys)}, current: {sorted(current_keys)}). Refusing to '
                             f'reuse or overwrite it: an identity mismatch here is ambiguous, not safe '
                             f'to resolve automatically.')

        if not self._pdep_capture_networks_match_current_join(capture_dir=capture_dir, manifest=manifest):
            # The ARC project directory and the exact transition-state set both still match, but the
            # network(s) those transition states belong to do not: either the RMG network file was
            # regenerated (different source_sha256) or the master-equation method changed, since this
            # capture was taken. Unlike the two checks above, this is NOT ambiguous -- there is nothing
            # to guess through: the frozen artifacts describe a network/method that no longer matches
            # what this iteration's join sidecar names, so they must not be replayed as authoritative.
            # Returning False (rather than raising) lets capture proceed normally below, which vendors
            # the CURRENT network file and method fresh and overwrites the stale capture -- exactly
            # the same path taken when no capture exists yet.
            return False

        return existing.captured_artifact_count > 0

    def _pdep_capture_networks_match_current_join(self, capture_dir: str, manifest: dict) -> bool:
        """
        Whether an existing capture's frozen ``networks`` block agrees with the CURRENT join
        sidecar's ``networks`` block on every network the capture covers.

        A capture is only validly reusable if it was taken against the SAME network source and the
        SAME master-equation method: if the RMG network file was regenerated (different
        ``source_sha256``) or the ME method changed (e.g. CSE vs MSC vs RS) since the capture was
        written, the frozen artifacts describe a different calculation, and replaying them would
        silently attribute a result to inputs that never produced it. This check is deliberately
        narrower than the ARC-directory and transition-state-set checks in
        ``_pdep_capture_is_authoritative``: those raise on mismatch because reuse would be
        ambiguous, whereas a network/method change is unambiguous and simply means the existing
        capture is stale -- so this returns ``False`` (not authoritative) rather than raising,
        letting a normal fresh capture proceed and overwrite it.

        Fails CLOSED on any missing or malformed evidence: a block that is absent, not a mapping, or
        missing an entry on either side is treated as NOT matching, never as vacuously matching.
        ``t3.pdep.cache.hash_file`` returns a prefixed ``'sha256:<hex>'`` string on both sides, so
        the comparison is a direct string equality, not a bare-hex comparison.

        Args:
            capture_dir (str): The capture directory, for error-message context only (no error is
                              raised here; kept for symmetry with the caller's other checks).
            manifest (dict): The existing capture's manifest, as read from
                            ``CAPTURE_MANIFEST_FILE_NAME``.

        Returns:
            bool: True only if, for every network named in the manifest's ``networks`` block, the
                 current join sidecar also names that network with the identical ``source_sha256``
                 and ``method``. False if either block is missing/malformed, a network is absent
                 from either side, or any value disagrees.
        """
        manifest_networks = manifest.get('networks')
        if not isinstance(manifest_networks, dict) or not manifest_networks:
            # A capture verified by ``verify_capture`` always has a non-empty, well-formed
            # ``networks`` block (see its own fail-closed check) -- reaching here with something
            # else means the manifest was edited out from under us since verification. No evidence
            # to compare against means no basis to call this capture authoritative.
            return False
        try:
            current_networks = read_ts_join_networks(self.paths['ARC'])
        except ValueError:
            # A malformed current sidecar's networks block is not usable evidence either.
            return False
        if not isinstance(current_networks, dict) or not current_networks:
            return False
        for network_id, manifest_entry in manifest_networks.items():
            if not isinstance(manifest_entry, dict):
                return False
            current_entry = current_networks.get(network_id)
            if not isinstance(current_entry, dict):
                return False
            manifest_sha256 = manifest_entry.get('source_sha256')
            current_sha256 = current_entry.get('source_sha256')
            if not manifest_sha256 or manifest_sha256 != current_sha256:
                return False
            manifest_method = manifest_entry.get('method')
            current_method = current_entry.get('method')
            if not manifest_method or manifest_method != current_method:
                return False
        return True

    def _find_orphaned_ts_artifacts(self) -> list:
        """
        T3-labelled transition state artifacts ARC wrote that no join sidecar accounts for.

        Used to tell "this iteration queued no P-dep transition states" apart from "the join sidecar
        that named them is gone", which look identical from the sidecar alone.

        Returns:
            list: The labels of any orphaned transition state artifacts, empty if there are none.
        """
        ts_dir = os.path.dirname(expected_ts_artifact_path(arc_project_directory=self.paths['ARC'],
                                                           label='placeholder'))
        if not os.path.isdir(ts_dir):
            return list()
        return [os.path.splitext(name)[0] for name in os.listdir(ts_dir)
                if name.startswith(f'{ARC_TS_LABEL_PREFIX}_') and name.endswith('.py')]

    def _clear_arc_finalization_marker(self):
        """
        Remove the ARC finalization marker for the current iteration, if one exists.

        Called when a new ARC run starts, so that a marker describing a superseded run cannot make
        the new run look already finalized.
        """
        marker_path = self.paths['ARC finalization marker']
        if os.path.isfile(marker_path):
            os.remove(marker_path)

    def _clear_arc_info(self):
        """
        Remove the info file of an earlier ARC run in the current iteration, if one exists.

        Called when a new ARC run starts. ARC writes this file at the end of a run, so if the new run breaks before
        that, a restart of T3 would take the results of the earlier run for those of the new one.
        """
        info_path = self.paths['ARC info']
        if os.path.isfile(info_path):
            os.remove(info_path)
            self.logger.info(f'Removed the info file of an earlier ARC run: {info_path}')

    def _clear_pdep_budget_record(self):
        """
        Remove the PDep QM budget record for the CURRENT iteration, if one exists.

        Called when ``determine_species_from_pdep_network`` takes the "feature is off this
        iteration" early return, mirroring ``_clear_arc_finalization_marker`` above: a record left
        over from an earlier run of this same iteration (e.g. one where ``pdep_SA_threshold`` was
        previously not ``None``) must not survive to be mistaken for a decision made THIS run.

        Deliberately narrow: ``marker_path`` is always ``self.paths['PDep QM budget']``, the single
        ``set_paths``-derived key for the current iteration's budget record -- never a constructed or
        caller-supplied path -- and the file is only removed after ``os.path.isfile`` confirms it is a
        regular file. This method cannot be made to remove anything else.
        """
        record_path = self.paths['PDep QM budget']
        if os.path.isfile(record_path):
            os.remove(record_path)

    def _clear_pdep_network_assessments_record(self):
        """
        Remove the PDep network assessment record for the CURRENT iteration, if one exists.

        The same reasoning as ``_clear_pdep_budget_record`` above, and for the same reason it matters
        more here: this record's whole purpose is to be believed about which networks were never
        evaluated, so a file left over from an earlier run of this same iteration would not merely be
        stale, it would answer that question with another run's networks. Stale-clearing is the only
        thing standing between "no record" and "a confident wrong record".

        Deliberately narrow, exactly as the budget's is: ``record_path`` is always
        ``self.paths['PDep network assessments']``, the single ``set_paths``-derived key for the
        current iteration -- never a constructed or caller-supplied path -- and the file is only
        removed after ``os.path.isfile`` confirms it is a regular file.
        """
        record_path = self.paths['PDep network assessments']
        if os.path.isfile(record_path):
            os.remove(record_path)

    def _mark_arc_finalization_complete(self):
        """
        Write the durable ARC finalization marker.

        Must only be called as the LAST step of ``process_arc_run()`` -- see
        ``check_arc_finalization_complete()`` for why the marker's presence must mean finalization
        is fully done.
        """
        self._write_marker(path=self.paths['ARC finalization marker'], text=ARC_FINALIZATION_MARKER_TEXT)

    @staticmethod
    def _write_marker(path: str, text: str):
        """
        Write a marker file of one line, the text and the time.

        Written atomically. A partially written marker is indistinguishable from a complete one by
        existence alone, and a restart goes by these files.

        Args:
            path (str): The path of the marker file.
            text (str): What the marker says.
        """
        marker_dir = os.path.dirname(path)
        if not os.path.isdir(marker_dir):
            os.makedirs(marker_dir)
        fd, staged_path = tempfile.mkstemp(prefix='.arc-marker-', dir=marker_dir)
        try:
            with os.fdopen(fd, 'w') as f:
                f.write(f'{text} at {datetime.datetime.now().isoformat()}\n')
                f.flush()
                os.fsync(f.fileno())
            os.replace(staged_path, path)
        finally:
            if os.path.isfile(staged_path):
                os.remove(staged_path)

    def get_current_rmg_tol(self) -> float:
        """
        Get the current RMG tolerance.

        Returns:
            float: The current RMG move to core tolerance.
        """
        # self.iteration is 1-indexed
        return self.rmg['model']['core_tolerance'][self.iteration - 1] \
            if len(self.rmg['model']['core_tolerance']) >= self.iteration \
            else self.rmg['model']['core_tolerance'][-1]

    def _get_rmg_time_budget(self) -> str:
        """
        Get the time budget of an RMG run, ``max_RMG_walltime``.

        Returns:
            str: The budget, 'DD:HH:MM:SS'. '00:00:00:00' is no limit.
        """
        budget = self.t3['options']['max_RMG_walltime']
        # The exception for a queue run: with no value set by the user, RMG keeps no limit. The default would
        # shorten the final model of a user who changed nothing. Take this block out, and return the option as
        # it stands, once T3 runs a full model at the end of a run.
        options_in_input = (self.schema_exclude_unset.get('t3') or {}).get('options') or {}
        set_by_user = 'max_RMG_walltime' in options_in_input \
            or budget != T3Options.model_fields['max_RMG_walltime'].default
        if get_rmg_execution_type(self.rmg['rmg_execution_type']) == 'local' and not set_by_user:
            return RMG_NO_WALLTIME
        return budget

    def run_rmg(self, restart_rmg: bool = False):
        """
        Run RMG.

        Raises:
            Various RMG Exceptions if RMG crushed too many times.
            RMGStoppedWithoutModelError: If T3's timeout stopped RMG before it wrote its model.
        """
        self.logger.info(f'Running RMG (tolerance = {self.get_current_rmg_tol()}, iteration {self.iteration})...')
        budget = self._get_rmg_time_budget()
        limits = get_rmg_time_limits(budget)
        if limits.kill_timeout_s is None:
            limits_text = 'no limit'
        else:
            kill_text = 'T3 sets no timer for a queue run' \
                if get_rmg_execution_type(self.rmg['rmg_execution_type']) == 'local' \
                else f'T3 stops RMG after {limits.kill_timeout_s} s'
            limits_text = f'{budget}; RMG stops itself at {limits.rmg_walltime}; {kill_text}'
        self.logger.info(f'RMG time budget (max_RMG_walltime): {limits_text}.')

        # Use the T3 libraries only if they exist and not already in use.
        for token in ['thermo', 'kinetics']:
            t3_lib, shared_rmg_lib = self.paths[f'T3 {token} lib'], self.paths[f'shared T3 {token} lib']
            if shared_rmg_lib is not None:
                self.add_library_to_rmg_run(library_name=shared_rmg_lib, library_type=token)
            self.add_library_to_rmg_run(library_name=t3_lib, library_type=token)

        write_rmg_input_file(
            rmg=self.rmg,
            t3=self.t3,
            iteration=self.iteration,
            path=self.paths['RMG input'],
            walltime=limits.rmg_walltime,
        )
        if not os.path.isfile(self.paths['RMG input']):
            raise ValueError(f"The RMG input file {self.paths['RMG input']} could not be written.")
        tic = datetime.datetime.now()

        max_rmg_exceptions_allowed = self.t3['options']['max_RMG_exceptions_allowed']
        timeout_record = RMGTimeoutRecord()
        rmg_exception_encountered = rmg_runner(rmg_input_file_path=self.paths['RMG input'],
                                               job_log_path=self.paths['RMG job log'],
                                               logger=self.logger,
                                               memory=self.rmg['memory'] * 1000 if self.rmg['memory'] is not None else None,
                                               cpus=self.rmg['cpus'],
                                               max_iterations=self.t3['options']['max_rmg_iterations'],
                                               verbose=self.verbose,
                                               t3_project_name=self.project,
                                               rmg_execution_type=self.rmg['rmg_execution_type'],
                                               restart_rmg=restart_rmg,
                                               walltime=budget,
                                               timeout_record=timeout_record,
                                               )
        if rmg_exception_encountered:
            if timeout_record.timeout_s is not None or self.rmg_exceptions_counter >= max_rmg_exceptions_allowed:
                # A stop without a model has its own end, which comes before the limit on exceptions.
                self._check_stopped_rmg_left_a_model(exceptions_before=self.rmg_exceptions_counter,
                                                     timeout_s=timeout_record.timeout_s)
            self.rmg_exceptions_counter += 1
            if self.rmg_exceptions_counter > max_rmg_exceptions_allowed:
                self.logger.error(f'This is the {get_number_with_ordinal_indicator(self.rmg_exceptions_counter)} '
                                  f'exception raised by RMG.\nCannot allow more than {max_rmg_exceptions_allowed} '
                                  f'RMG exceptions during a T3 run.\nNot allowing additional exceptions, terminating.')
                raise ValueError('Terminating due to RMG exceptions.')
            else:
                self.logger.warning(f'RMG did not converge. '
                                    f'This is the {get_number_with_ordinal_indicator(self.rmg_exceptions_counter)} '
                                    f'exception raised by RMG.\n'
                                    f'The maximum number of exceptions allowed is {max_rmg_exceptions_allowed}.')

        rmg_status = self.check_rmg_status()
        if rmg_status.walltime_stop is not None:
            self.record_rmg_walltime_stop(iteration=self.iteration, walltime_stop=rmg_status.walltime_stop)

        elapsed_time = time_lapse(tic)
        self.logger.info(f'RMG terminated, execution time: {elapsed_time}')

    def determine_species_and_reactions_to_calculate(self) -> bool:
        """
        Determine which species and reactions in the executed RMG job should be calculated.
        Species/reactions which were previously attempted to be calculated but did not converge
        will not be reconsidered, except for a species that takes part in a new reaction.

        Updates:
            self.rmg_species
            self.rmg_reactions
            self.species - via self.add_species()
            self.qm['species'] - via self.add_species()
            self.reactions - via self.add_reaction()
            self.qm['reactions'] - via self.add_reaction()
            self.executed_networks - via self.determine_species_from_pdep_network()

        Returns:
            bool: Whether additional calculations are required, that is, whether a species or a reaction is queued for
                  ARC now. An entry that is pending from before and that nothing queues does not count.
        """
        species_keys, reaction_keys, coll_vio_spc_keys, coll_vio_rxn_keys = list(), list(), list(), list()
        rxn_idt_keys: list[int] | None = None

        self.rmg_species, self.rmg_reactions = self.load_species_and_reactions_from_yaml_file()
        self.logger.info(f'This RMG model has {len(self.rmg_species)} species '
                         f'and {len(self.rmg_reactions)} reactions in its core.')

        sa_observables_exist = False
        for input_species in self.rmg['species']:
            if input_species['observable'] or input_species['SA_observable']:
                sa_observables_exist = True
                break
        # If T3 goes on without the coefficients of the observables, there is nothing to pick by, and the log says why.
        sa_observables_exist = sa_observables_exist and self.iteration not in self.missing_sa_summaries
        idt_sa_enabled = self._ignition_times_are_asked_for()

        if self.t3['options']['collision_violators_thermo'] or self.t3['options']['collision_violators_rates']:
            coll_vio_spc_keys, coll_vio_rxn_keys = self.determine_species_and_reactions_based_on_collision_violators()

        if self.t3['options']['all_core_species']:
            for species in self.rmg_species:
                if self.species_requires_refinement(species=species):
                    key = self.add_species(species=species, reasons=[f'(i {self.iteration}) All core species'])
                    if key is not None:
                        species_keys.append(key)

        # 1. Species
        else:
            # 1.1. SA observables
            for input_species in self.rmg['species']:
                if (input_species['observable'] or input_species['SA_observable']) and \
                        self.species_requires_refinement(species=get_species_by_label(input_species['label'],
                                                                                      self.rmg_species)):
                    key = self.add_species(species=get_species_by_label(input_species['label'], self.rmg_species),
                                           reasons=['SA observable'])
                    if key is not None:
                        species_keys.append(key)
            # 1.2. SA
            if sa_observables_exist:
                species_keys.extend(self.determine_species_based_on_sa())
            # 1.3. SA based on IDT
            if idt_sa_enabled:
                species_idt_keys, rxn_idt_keys = self.determine_params_based_on_sa_idt()
                species_keys.extend(species_idt_keys)
            # 1.4. collision violators
            if self.t3['options']['collision_violators_thermo']:
                species_keys.extend(coll_vio_spc_keys)

        # 2. Reactions
        # 2.1. SA
        if sa_observables_exist:
            reaction_keys.extend(self.determine_reactions_based_on_sa())
        # 2.2. SA based on IDT
        if idt_sa_enabled:
            if rxn_idt_keys is None:
                _, rxn_idt_keys = self.determine_params_based_on_sa_idt()
            reaction_keys.extend(rxn_idt_keys)
        # 2.3. collision violators
        if self.t3['options']['collision_violators_rates']:
            reaction_keys.extend(coll_vio_rxn_keys)

        species_keys = list(set([key for key in species_keys if key is not None]))
        reaction_keys = list(set([key for key in reaction_keys if key is not None]))

        # Only what is queued now counts: an ARC run without a species and without a reaction computes nothing, and
        # writes over an ended ARC run in the same folder.
        additional_calcs_required = bool(self.qm['species'] or self.qm['reactions'])

        self.logger.info(f'Additional calculations required: {additional_calcs_required}\n')
        if not additional_calcs_required:
            self._warn_about_pending_entries()
        if len(species_keys):
            self.logger.log_species_to_calculate(species_keys, self.species)
        if len(reaction_keys):
            self.logger.log_reactions_to_calculate(reaction_keys, self.reactions)
        return additional_calcs_required

    def _ignition_times_are_asked_for(self) -> bool:
        """Whether the ignition delay time is among the global observables, so that T3 can pick by its sensitivities."""
        if self.t3['sensitivity'] is None:
            return False
        return any(go.lower() == 'idt' for go in self.t3['sensitivity']['global_observables'] or list())

    def _simulate_observables(self, simulate_adapter: SimulateAdapter) -> None:
        """
        Run the simulation that gives the sensitivity coefficients of the observables, check them, and save them.

        The simulation fails if its solver crawls or stands still, with the energy on in a second try too, or if the
        check finds a mismatch among the coefficients of a second try. T3 then goes on without coefficients if ignition
        times are asked for: these do not depend on this simulation. ``self.sa_dict`` is ``None`` then, not that of an
        earlier iteration, and the file of the iteration has the reason. If this simulation is the only source of picks,
        T3 would end as if nothing were left to compute, so the error ends it.

        Args:
            simulate_adapter (SimulateAdapter): The adapter of the simulation.

        Raises:
            SolverStalledError: If the simulation failed and no ignition times are asked for.
        """
        error, second_try = None, None
        try:
            simulate_adapter.simulate()
        except SolverStalledError as e:
            error = e
            reason = str(e) if simulate_adapter.energy_on else f'There is no second try at a given temperature. {e}'
        else:
            self.sa_dict = simulate_adapter.get_sa_coefficients()
            if self.sa_dict is None:
                return
            if simulate_adapter.sa_second_try is None:
                self.dump_sa_coefficients()
                self.check_sa_coefficients(simulate_adapter)
                return
            mismatches = self.check_sa_coefficients(simulate_adapter)
            second_try = {**simulate_adapter.sa_second_try, 'checked': mismatches is not None}
            tolerances = f'sensitivity atol = {second_try["atol"]:g} in place of {second_try["first_atol"]:g}'
            if mismatches:
                reason = f'The coefficients of the second try, with {tolerances}, differ from their finite ' \
                         f'differences: {mismatches} mismatches.'
                error = SolverStalledError(reason)
            elif mismatches is None:
                self.logger.warning(f'The sensitivity coefficients of iteration {self.iteration} are looser and not '
                                    f'checked, from {second_try["from_condition"]} on: {tolerances}.')
        if error is None:
            self.dump_sa_coefficients(second_try=second_try)
            return
        self.sa_dict = None
        if not self._ignition_times_are_asked_for():
            raise error
        observables = ', '.join(self.sa_observables)
        self.missing_sa_summaries[self.iteration] = f'the picks lack the sensitivity coefficients of {observables}'
        self.logger.error(f'T3 goes on without the sensitivity coefficients of {observables} in iteration '
                          f'{self.iteration}, and picks nothing by them. {reason}')
        self.dump_sa_coefficients(second_try=second_try, no_coefficients=reason)

    def check_sa_coefficients(self, simulate_adapter: SimulateAdapter) -> int | None:
        """
        Compare the coefficients of the parameters that T3 takes from ``self.sa_dict`` with finite differences, and log the
        result, see :func:`t3.simulate.sa_check.check_sa_coefficients`. A check that fails does not end the run.

        Args:
            simulate_adapter (SimulateAdapter): The adapter that gave the coefficients.

        Returns:
            int | None: The number of mismatches, ``None`` if nothing was checked.
        """
        if not self.t3['sensitivity']['check_coefficients']:
            return None
        try:
            return check_sa_coefficients(simulate_adapter, self.sa_dict, self.t3['sensitivity'], self.logger)
        except Exception as e:
            self.logger.warning(f'The sensitivity coefficients could not be checked against finite differences: '
                                f'{e.__class__.__name__}: {e}')
            self.logger.debug(traceback.format_exc())
            return None

    def _warn_about_pending_entries(self) -> None:
        """
        Name the species and reactions that are still pending although nothing is queued for ARC. T3 queues only
        entries that are new in its store, and the species of a new reaction, so these are not computed. Each is named
        once in a T3 run.
        """
        labels = [entry.qm_label for entry in list(self.species.values()) + list(self.reactions.values())
                  if entry.t3_status == T3Status.PENDING and entry.qm_label not in self.named_pending_labels]
        if labels:
            self.named_pending_labels.update(labels)
            self.logger.warning(f'These species and reactions were asked for before, were not computed, and are not '
                                f'queued again: {", ".join(labels)}. Only a species that takes part in a new reaction '
                                f'is given to ARC again. What can be done about it is in the documentation of the '
                                f'output, under "Restarting a project".')

    def determine_species_based_on_sa(self) -> list[int]:
        """
        Determine species to calculate based on sensitivity analysis.

        Returns:
            List[int]: Entries are T3 species indices of species determined to be calculated based on SA.
        """
        species_keys, pdep_rxns_to_explore = list(), list()
        if self.sa_dict is None:
            self.logger.error("T3's sa_dict was None. Please check that the input file contains a proper 'sensitivity' "
                              "block and/or that SA was run successfully.\n"
                              "Not performing refinement based on sensitivity analysis!")
            return species_keys

        top_parameters = {'kinetics': dict(), 'thermo': dict()}
        for sa_dict_key, top, sa_threshold in [
                ('kinetics', self.t3['sensitivity']['top_SA_reactions'], self.t3['sensitivity']['SA_threshold']),
                ('thermo', self.t3['sensitivity']['top_SA_species'], None)]:
            top_parameters[sa_dict_key] = get_top_sa_parameters(self.sa_dict[sa_dict_key], top, sa_threshold)

            for observable_label, sa_list_sorted in top_parameters['kinetics'].items():
                for i in range(len(sa_list_sorted)):
                    reaction = get_reaction_by_index(sa_list_sorted[i].parameter - 1, self.rmg_reactions)
                    if reaction is None:
                        continue
                    for species in reaction.r_species + reaction.p_species:
                        if self.species_requires_refinement(species=species):
                            num = f'{i+1}{get_ordinal_indicator(i+1)} ' if i else ''
                            reason = f'(i {self.iteration}) participates in the {num}most sensitive reaction ' \
                                     f'for {observable_label}: {reaction}'
                            key = self.add_species(species=species, reasons=reason)
                            if key is not None:
                                species_keys.append(key)
                    if getattr(reaction, 'is_pressure_dependent', False) \
                            and reaction not in [rxn_tup[0] for rxn_tup in pdep_rxns_to_explore] \
                            and self.t3['sensitivity']['pdep_SA_threshold'] is not None:
                        pdep_rxns_to_explore.append((reaction, i, observable_label))
            for observable_label, sa_list_sorted in top_parameters['thermo'].items():
                for i in range(len(sa_list_sorted)):
                    species = get_species_by_label(sa_list_sorted[i].parameter, self.rmg_species)
                    if species is None:
                        self.logger.error(f"Could not identify species {sa_list_sorted[i].parameter}!")
                    if self.species_requires_refinement(species=species):
                        num = f'{i+1}{get_ordinal_indicator(i+1)} ' if i else ''
                        reason = f'(i {self.iteration}) the {num}most sensitive species thermo for {observable_label}'
                        key = self.add_species(species=species, reasons=reason)
                        if key is not None:
                            species_keys.append(key)

        species_keys.extend(self.determine_species_from_pdep_network(pdep_rxns_to_explore=pdep_rxns_to_explore))

        return species_keys

    def determine_reactions_based_on_sa(self) -> list[int]:
        """
        Determine reaction rate coefficients to calculate based on sensitivity analysis.

        Returns:
            List[int]: Entries are T3 reaction indices of reactions determined to be calculated based on SA.
        """
        reaction_keys = list()
        if self.sa_dict is None:
            self.logger.error("T3's sa_dict was None. Please check that the input file contains a proper 'sensitivity' "
                              "block and/or that SA was run successfully.\n"
                              "Not performing refinement based on sensitivity analysis!")
            return reaction_keys

        top_parameters = get_top_sa_parameters(self.sa_dict['kinetics'], self.t3['sensitivity']['top_SA_reactions'],
                                               self.t3['sensitivity']['SA_threshold'])
        for observable_label, sa_list_sorted in top_parameters.items():
            for i in range(len(sa_list_sorted)):
                reaction = get_reaction_by_index(sa_list_sorted[i].parameter - 1, self.rmg_reactions)
                if self.reaction_requires_refinement(reaction):
                    num = f'{i+1}{get_ordinal_indicator(i+1)} ' if i else ''
                    reason = f'(i {self.iteration}) the {num}most sensitive reaction for {observable_label}'
                    key = self.add_reaction(reaction=reaction, reasons=reason)
                    if key is not None:
                        reaction_keys.append(key)

        return reaction_keys

    def determine_params_based_on_sa_idt(self) -> tuple[list[int], list[int]]:
        """
        Determine species or reactions to calculate based on the IDT sensitivity analysis
        produced by the CanteraIDT adapter.

        ``self.sa_dict_idt`` is shaped like
        ``{token: {'IDT': {reactor: {phi: {P: {T: {ct_index: coeff}}}}}}}`` where
        ``token`` is ``'thermo'`` or ``'kinetics'`` and ``ct_index`` is the 0-based
        Cantera species (thermo) or reaction (kinetics) index. Species are loaded
        1:1 with the Cantera ordering, so ``self.rmg_species`` is indexed by position.
        Reactions, however, are duplicate-pruned by ``load_cantera_yaml_file`` while
        Cantera keeps every duplicate, so the Cantera reaction index is resolved via
        the reaction's ``.index`` attribute (``get_reaction_by_index``), not by position.

        Returns:
            Tuple[List[int], List[int]]: T3 species and T3 reaction indices that
                should be refined based on IDT sensitivities.
        """
        visited_ct_species, species_keys = list(), list()
        visited_spc_keys = list()
        visited_rxns, rxn_keys = list(), list()
        if self.sa_dict_idt is None:
            self.logger.error("T3's sa_dict_idt was None. Please check that the input file contains a proper "
                              "'sensitivity' block, that 'IDT' was defined in the global_observables list, "
                              "and/or that SA was run successfully.\n"
                              "Not performing refinement based on IDT sensitivity analysis!")
            return species_keys, rxn_keys
        sa_threshold = self.t3['sensitivity']['SA_threshold']
        for token in ('thermo', 'kinetics'):
            token_data = self.sa_dict_idt.get(token, dict()).get('IDT', dict())
            for reactor_idt_data in token_data.values():
                for phi_data in reactor_idt_data.values():
                    for p_data in phi_data.values():
                        for idt_data in p_data.values():
                            for index, coeff in idt_data.items():
                                if abs(coeff) < sa_threshold:
                                    continue
                                if token == 'thermo':
                                    if index in visited_ct_species:
                                        continue
                                    visited_ct_species.append(index)
                                    if index < 0 or index >= len(self.rmg_species):
                                        continue
                                    species = self.rmg_species[index]
                                    if self.species_requires_refinement(species=species):
                                        reason = f'(i {self.iteration}) IDT is sensitive to this species.'
                                        key = self.add_species(species=species, reasons=reason)
                                        if key is not None:
                                            species_keys.append(key)
                                else:
                                    if index in visited_rxns:
                                        continue
                                    visited_rxns.append(index)
                                    # ``index`` is the Cantera reaction index (position in the
                                    # full annotated YAML, duplicates included). rmg_reactions is
                                    # duplicate-pruned, so resolve by the reaction's .index attribute
                                    # rather than by list position (which would mismap once any
                                    # duplicate reaction was dropped).
                                    reaction = get_reaction_by_index(index, self.rmg_reactions)
                                    if reaction is None:
                                        continue
                                    if self.reaction_requires_refinement(reaction=reaction):
                                        reason = f'(i {self.iteration}) IDT is sensitive to this reaction.'
                                        key = self.add_reaction(reaction=reaction, reasons=reason)
                                        if key is not None:
                                            rxn_keys.append(key)
                                    for spc in list(reaction.r_species) + list(reaction.p_species):
                                        spc_key = self.get_species_key(species=spc)
                                        if spc_key is None or spc_key in visited_spc_keys:
                                            continue
                                        visited_spc_keys.append(spc_key)
                                        if self.species_requires_refinement(species=spc):
                                            reason = (f'(i {self.iteration}) IDT is sensitive to a reaction '
                                                      f'({reaction}) in which this species participates.')
                                            key = self.add_species(species=spc, reasons=reason)
                                            if key is not None:
                                                species_keys.append(key)
        return species_keys, rxn_keys

    def determine_species_from_pdep_network(self,
                                            pdep_rxns_to_explore: list[tuple[T3Reaction, int, str]],
                                            ) -> list[int]:
        """
        Determine species to calculate based on a pressure dependent network
        by spawning network sensitivity analyses.

        Args:
            pdep_rxns_to_explore (List[Tuple[T3Reaction, int, str]]):
                Entries are tuples of (T3Reaction, SA rank index, observable_label).

        Returns:
            List[int]: Entries are T3 species indices of species determined to be calculated based on SA.
        """
        species_keys = list()
        # The join records describe THIS iteration's QM queue and are written to this iteration's ARC
        # project directory, so they start empty here rather than accumulating across iterations: a
        # carried-over record would point at a previous iteration's artifact path, and re-selecting
        # the same transition state would collide with its own stale entry.
        self.pdep_ts_join_records = list()
        self.pdep_ts_join_networks = dict()
        # Both verdict lists describe THIS iteration and start empty for the same reason. Carrying
        # them over was never a decision, and nothing reads them across iterations: the summary log
        # and the assessments artifact are both per-iteration, so an accumulating list would report
        # a previous iteration's networks as though this pass had looked at them -- and would report
        # a network re-examined in three iterations three times, against a model that has changed
        # underneath each one.
        self.pdep_network_selections = list()
        self.pdep_network_assessments = list()
        # Qualified networks are collected here rather than queued where they are found, because
        # which networks are worth their QM cost is a question about the whole field of candidates
        # and cannot be answered until the last one has been evaluated. Nothing is queued until the
        # loop below has finished; see PDepQueueCandidate.
        queue_candidates: list[PDepQueueCandidate] = list()
        if self.t3['sensitivity']['pdep_SA_threshold'] is None:
            # The feature is off this iteration: clear any budget record a PREVIOUS run of this same
            # iteration may have left behind, so its mere presence on disk cannot be mistaken for
            # "the QM budget ran this iteration" when it did not. Without this, a re-run that exits
            # here (feature off) after an earlier run that reached the write at the bottom of this
            # method would leave a stale-but-valid record describing a superseded decision.
            self._clear_pdep_budget_record()
            self._clear_pdep_network_assessments_record()
            return species_keys
        if not os.path.isdir(self.paths['PDep SA']):
            os.mkdir(self.paths['PDep SA'])
        # Stake the claim before doing any work, so that from here on the file on disk describes THIS
        # pass and nothing else. Without it there is a window in which a `complete: true` record from
        # an earlier run of this same iteration survives a crash that happens before the first
        # network is recorded -- and a stale record that reads as finished is worse than no record,
        # because it answers "which networks were never evaluated?" with another run's networks.
        save_pdep_network_assessments(path=self.paths['PDep network assessments'],
                                      assessments=self.pdep_network_assessments,
                                      complete=False)

        for reaction_tuple in pdep_rxns_to_explore:
            reaction = reaction_tuple[0]

            if not reaction.is_pressure_dependent:
                continue

            # identify the network name and file name
            network_file_names = list()
            for (_, _, files) in os.walk(self.paths['RMG PDep']):
                network_file_names.extend(files)
                break  # don't continue to explore subdirectories
            network_file_names = [network_file_name for network_file_name in network_file_names
                                  if f'network{reaction.network.index}_' in network_file_name]
            if not network_file_names:
                # this PDepReaction did not stem from a network file, it is probably a library reaction
                if hasattr(reaction, 'library'):
                    self.logger.info(f'Not exploring library reaction {reaction} with PES SA.')
                else:
                    self.logger.warning(f'Not exploring reaction {reaction} with PES SA '
                                        f'since it does not have a `network` attribute.')
                continue
            # Only 'network<index>_<version>.py' actually NAMES a network file. Selecting the newest
            # by prefix alone let anything sharing that prefix into the version arithmetic: a
            # hand-made 'network4_backup.py' raised out of `int()` and ended a multi-day run, and a
            # stray 'network4_99.txt' parsed as version 99 and then synthesized a path to a .py file
            # that does not exist. Names that do not match are ignored rather than fatal, so one
            # unrelated file beside the real ones cannot cost this network its assessment.
            network_pattern = re.compile(rf'^network{reaction.network.index}_(\d+)\.py$')
            network_versions = [int(match.group(1)) for match
                                in (network_pattern.match(name) for name in network_file_names)
                                if match is not None]
            ignored_names = sorted(set(network_file_names)
                                   - {f'network{reaction.network.index}_{version}.py'
                                      for version in network_versions})
            if ignored_names:
                self.logger.debug(f'Ignoring {ignored_names} in {self.paths["RMG PDep"]}: they share '
                                  f'the prefix of network {reaction.network.index} but are not '
                                  f'versioned network files.')
            if not network_versions:
                # Files matched the prefix and none of them is a network file, so there is nothing to
                # assess and no name to assess it under. The record matters more here than anywhere
                # else in this method: with no network name to search the logs for, an unrecorded
                # skip is indistinguishable from the network never having existed.
                warning = (f'No file in {self.paths["RMG PDep"]} names a version of PDep network '
                           f'{reaction.network.index}; the closest matches are {ignored_names}.')
                self.logger.error(f'{warning}\nNot assessing this network for QM refinement.')
                self._record_pdep_network_assessment(_pdep_assessment(
                    REASON_NETWORK_DISCOVERY_FAILED,
                    # Identified by index alone: which REVISION of the network this was about is
                    # precisely what could not be determined, so claiming a stem would be inventing
                    # the one fact that is missing.
                    provenance={'network_id': f'network{reaction.network.index}',
                                'iteration': self.iteration,
                                'observable_label': reaction_tuple[2],
                                'sa_rank_index': reaction_tuple[1],
                                'requested_me_methods': tuple(self.t3['sensitivity']['ME_methods']),
                                },
                    warnings=[warning],
                ))
                continue
            network_version = max(network_versions)
            network_name = f'network{reaction.network.index}_{network_version}'  # w/o the '.py' extension
            network_path = os.path.join(self.paths['RMG PDep'], f'{network_name}.py')

            outcome = self._assess_pdep_network_candidate(reaction=reaction,
                                                          reaction_tuple=reaction_tuple,
                                                          network_name=network_name,
                                                          network_path=network_path,
                                                          )
            self._record_pdep_network_assessment(outcome.assessment)
            if outcome.queue_candidate is not None:
                queue_candidates.append(outcome.queue_candidate)
            if outcome.direction_key is None:
                # Either the assessment never got as far as a usable SA output, or the offering
                # reaction is not in it. Either way there is nothing to draw wells from.
                continue

            # identify wells in this network this reaction is sensitive to
            sensitive_wells_dict = select_sensitive_wells(
                entries_by_condition=outcome.sa_dict[outcome.direction_key],
                relative_threshold=self.t3['sensitivity']['pdep_SA_threshold'],
                min_delta_ln_k=self.t3['sensitivity']['pdep_min_delta_ln_k'],
            )
            if sensitive_wells_dict:
                # extract species from wells and add to species_to_calc if thermo is uncertain
                for well, conditions in sensitive_wells_dict.items():
                    species_list = list()
                    for label in well.split(' + '):
                        spc_label = outcome.labels_map.get(label)
                        species = None
                        if spc_label is not None:
                            species = get_species_by_label(label=spc_label,
                                                           species_list=self.rmg_species)
                        # A well whose label is absent from labels_map is dropped here. It used to
                        # fall through to an Edge-species lookup against Arkane's species_dict, but
                        # that branch has never run: the name it tested was bound to None directly
                        # above it and never reassigned, on this branch and on main alike. T3 no
                        # longer imports arkane at all, so the lookup cannot be restored in place --
                        # reaching those species again means threading something T3 parses itself
                        # into this loop, which is design work, not a deletion.
                        if species is not None:
                            species_list.append(species)
                    for species in species_list:
                        if self.species_requires_refinement(species=species):
                            num = f'{reaction_tuple[1] + 1}{get_ordinal_indicator(reaction_tuple[1] + 1)} ' \
                                if reaction_tuple[1] else ''
                            reason = f'(i {self.iteration}) a sensitive well in PDep ' \
                                f'network {network_name} from which ' \
                                f'{outcome.assessment.chemkin_reaction} was ' \
                                f'derived, which is the {num}most sensitive reaction for observable ' \
                                f'{reaction_tuple[2]}, at {conditions}.'
                            key = self.add_species(species=species, reasons=reason)
                            if key is not None:
                                species_keys.append(key)

        # Every candidate has had its turn, so the record is now the whole field rather than a
        # snapshot of how far this pass got. Written unconditionally -- including with nothing in
        # it -- because absence of this file has to mean "the assessment never ran this
        # iteration", not "it ran and found no networks".
        save_pdep_network_assessments(path=self.paths['PDep network assessments'],
                                      assessments=self.pdep_network_assessments,
                                      complete=True)
        # Every network has now been evaluated, so the queueing decision can finally be taken with
        # the whole field in view: rank the qualified networks against one another and refine as
        # many as the budget allows, most deserving first. With no budget configured every qualified
        # network is still refined and only the order changes.
        budget = apply_pdep_qm_budget(
            [candidate.selection for candidate in queue_candidates],
            max_transition_states=self.t3['sensitivity']['pdep_QM_max_transition_states'],
            max_networks=self.t3['sensitivity']['pdep_QM_max_networks'],
        )
        for skip in budget.skipped:
            # Loud on purpose. A network that qualified and then went unrefined is a decision this
            # run took, and a quiet one would be indistinguishable in the logs from there having
            # been nothing left to refine.
            self.logger.warning(f'PDep network {skip.network_id} qualifies for QM refinement but was not '
                                f'refined in iteration {self.iteration}: {skip.reason}. It cost '
                                f'{skip.cost} transition state(s) of the budget. It will be reconsidered '
                                f'in the next iteration if the observable is still sensitive to it.')
        if budget.skipped or self.t3['sensitivity']['pdep_QM_max_transition_states'] is not None \
                or self.t3['sensitivity']['pdep_QM_max_networks'] is not None:
            self.logger.info(f'The PDep QM budget admitted {len(budget.admitted_indices)} network offer(s) '
                             f'at a projected cost of {budget.total_cost} transition state(s), and refused '
                             f'{len(budget.skipped)} network(s).')
        # Persist the budget's decision now, BEFORE queueing: this describes what the budget decided
        # (every qualified network's outcome, admitted or refused), not what queueing did with it, so
        # it must survive a crash during queueing rather than depend on the loop below completing.
        # Written unconditionally -- including when nothing was refused and nothing was admitted --
        # because absence of this file has to mean "the budget never ran this iteration", not "the
        # budget ran and refused nothing".
        save_pdep_budget_record(path=self.paths['PDep QM budget'],
                                record=build_pdep_budget_record(budget, iteration=self.iteration))
        for index in budget.admitted_indices:
            candidate = queue_candidates[index]
            self.queue_pdep_transition_states(network=candidate.network,
                                              selection=candidate.selection,
                                              structures=candidate.structures,
                                              network_name=candidate.network_name,
                                              )
            self._record_pdep_network_identity(network_name=candidate.network_name,
                                               network_path=candidate.network_path,
                                               selection=candidate.selection,
                                               )

        self.logger.log_pdep_network_summary(selections=self.pdep_network_selections)
        if self.pdep_ts_join_records:
            sidecar_path = write_ts_join_sidecar(arc_project_directory=self.paths['ARC'],
                                                 records=self.pdep_ts_join_records,
                                                 networks=self.pdep_ts_join_networks)
            self.logger.info(f'Wrote the PDep transition state join for '
                             f'{len(self.pdep_ts_join_records)} transition state(s) to {sidecar_path}.')
        else:
            # A restarted run of this same iteration can leave a sidecar on disk from a crashed or
            # interrupted earlier attempt. If this pass selected nothing, that stale sidecar would
            # otherwise survive and lie to the post-ARC discovery step about transition states this
            # pass never even considered.
            stale_sidecar_path = ts_join_sidecar_path(self.paths['ARC'])
            if os.path.isfile(stale_sidecar_path):
                self.logger.warning(f'No PDep transition states were selected this iteration, but a '
                                    f'stale transition state join sidecar was found at '
                                    f'{stale_sidecar_path}; removing it.')
                os.remove(stale_sidecar_path)
        return species_keys

    def _rmg_env_rmg_py_version(self) -> str | None:
        """
        The ``rmgpy.__version__`` that ``rmg_env`` reports, asked once per T3 run and memoized.

        Asked lazily, at the first SA cache sidecar write (after that network's Arkane run), not at
        start-up. When ``rmg_env`` cannot be asked, that is UNKNOWN, not a mismatch: the reason is
        logged once, ``None`` is returned for the rest of the run, and the caller records the log's
        banner version without a cross-check.

        Returns:
            Optional[str]: The version, or ``None`` if ``rmg_env`` could not be asked.
        """
        if getattr(self, '_rmg_env_rmg_py_version_memo', _NOT_ASKED) is _NOT_ASKED:
            version, reason = query_rmg_env_rmg_py_version()
            if version is None:
                self.logger.warning(f'Could not ask rmg_env for its RMG-Py version ({reason}); recording '
                                    f'the Arkane log banner version in SA cache sidecars without '
                                    f'cross-checking it against the environment.')
            self._rmg_env_rmg_py_version_memo = version
        return self._rmg_env_rmg_py_version_memo

    def _record_pdep_network_assessment(self, assessment: PDepNetworkAssessment) -> None:
        """
        Keep one network's assessment and persist the record as it now stands.

        Rewritten after every network rather than once on the way out, because the records that
        matter most describe a pass that did NOT reach the way out. A file written only at the end
        would be absent in exactly the case it exists to explain. The write is atomic, so no reader
        ever sees a torn file, and it is marked incomplete until the pass finishes, so a record a
        crash left behind cannot be read as the whole field of candidates.

        Args:
            assessment (PDepNetworkAssessment): The verdict to record.
        """
        self.pdep_network_assessments.append(assessment)
        save_pdep_network_assessments(path=self.paths['PDep network assessments'],
                                      assessments=self.pdep_network_assessments,
                                      complete=False)

    def _draw_pdep_pes_diagram(self, network: PDepNetwork, network_name: str, network_path: str) -> None:
        """
        Draw T3's own normalized-E0 PES diagram for a successfully-parsed P-dep network.

        Reuses the already-parsed ``network`` (topology) rather than re-reading ``network_path``,
        and only re-reads the file for its E0 data, which ``network`` does not carry.

        Never raises: a cosmetic artifact must not be able to fail a multi-day campaign. This
        includes ``compute_pes_diagram_data``'s legitimate ``ValueError`` refusals (a species with
        no E0, a path reaction whose side matches no configuration) on real RMG networks it
        genuinely cannot draw honestly -- those degrade to a logged warning here, same as any other
        failure, rather than being treated as bugs.

        Args:
            network (PDepNetwork): The network already parsed by the caller.
            network_name (str): The network file stem, e.g. ``'network4_2'``.
            network_path (str): The network file this network was parsed from.
        """
        try:
            output_dir = os.path.join(self.paths['PDep SA'], network_name)
            os.makedirs(output_dir, exist_ok=True)
            output_path = os.path.join(output_dir, T3_PES_DIAGRAM_FILENAME)
            data = compute_pes_diagram_data(network=network,
                                            e0=parse_pdep_network_e0_file(path=network_path))
            render_pes_diagram(data=data, output_path=output_path)
        except Exception as e:
            self.logger.warning(f'Could not draw the PES diagram for PDep network {network_name} '
                               f'({network_path}): {e}')

    def _assess_pdep_network_candidate(self,
                                       reaction: T3Reaction,
                                       reaction_tuple: tuple,
                                       network_name: str,
                                       network_path: str,
                                       ) -> PDepNetworkAssessmentOutcome:
        """
        Decide whether one P-dep network offer is worth QM refinement, and say why either way.

        Every path out of here produces a ``PDepNetworkAssessment``. That is the entire point of
        routing the assessment through one funnel instead of letting each failure site ``continue``
        on its own: on a real twelve-network run, seven networks -- the majority -- left no durable
        trace at all, because the only record was appended deep inside the success path. "Assessed
        and found not worth refining" and "never assessed at all" were the same silence afterwards.

        Failures become outcomes only where the failure is DOCUMENTED as one. Both a ``ValueError``
        and an ``OSError`` from the network writer are recorded as ``network_input_write_failed``:
        either way this network file could not be turned into an Arkane input on this machine, and
        which of the two it was does not change what the run can do about it. Anything with no
        documented outcome is recorded as ``internal_error``, under its own status so it is never
        counted among the networks that legitimately could not be evaluated, and re-raised.

        Reads of ``network_path`` and of the sensitivity output are assumed not to race with a
        concurrent writer. T3 owns the RMG output tree for the duration of an iteration, so the
        cache is validated against one read of the network file while the parse below and the
        sidecar use later reads of it; an external process rewriting that file mid-assessment
        could bind a cached SA to bytes the selector never saw. Closing that window means hashing
        the source once and threading the bytes through the writer, the parser and the sidecar,
        which is a change to the cache contract rather than to this function.

        Args:
            reaction (T3Reaction): The observable-sensitive reaction this network was reached from.
            reaction_tuple (tuple): ``(T3Reaction, SA rank index, observable_label)``.
            network_name (str): The network file stem, e.g. ``'network4_2'``.
            network_path (str): The network file this offer is about.

        Raises:
            Exception: Re-raised unchanged, after being recorded, for any failure that is not one of
                the outcomes named in :mod:`t3.pdep.reason_codes`.
            T3WalltimeExceeded: If ``max_T3_walltime`` is spent before a master-equation job starts,
                or runs out while it runs. The job gets the remaining budget as its ``timeout``.

        Returns:
            PDepNetworkAssessmentOutcome: The assessment, plus what the well analysis needs.
        """
        # Grows as the pass learns things, so a network that failed late is recorded with everything
        # that was already known about it rather than as anonymously as one that failed immediately.
        # It is also all the ``internal_error`` path has to describe a crash with.
        provenance = {'network_id': network_name,
                      'iteration': self.iteration,
                      'network_path': network_path,
                      'observable_label': reaction_tuple[2],
                      'sa_rank_index': reaction_tuple[1],
                      'requested_me_methods': tuple(self.t3['sensitivity']['ME_methods']),
                      }
        warnings, selection = list(), None
        try:
            # Parsed here, before the master-equation SA below is even attempted, and reused by the
            # selection logic further down rather than re-read: the network file is drawable the
            # moment it exists on disk, and a real campaign showed a network whose SA later failed
            # (``sa_all_methods_failed``) getting no diagram at all, because the draw used to hang
            # off the SA's success. The picture is of the network file, not of the SA's outcome, so
            # it must not depend on one. ``network_parse_error`` is kept, not just discarded, so the
            # warning further down (once it is known this candidate got far enough to need it) can
            # still name what went wrong. Left inside this ``try`` (rather than ahead of it) so an
            # unexpected failure here is still caught, recorded as ``internal_error`` and re-raised
            # by the handler below, same as everywhere else in this method.
            network, network_parse_error = None, None
            try:
                network = parse_pdep_network_file(path=network_path)
            except (OSError, ValueError) as parse_error:
                network_parse_error = parse_error
            else:
                self._draw_pdep_pes_diagram(network=network, network_name=network_name,
                                            network_path=network_path)
            # Try running this network using user-specified methods by order.
            # Distinct read failures accumulate in configured-method order rather than the last one
            # winning: which method happened to run last is not a diagnosis, and a record naming only
            # one of two different broken artifacts undercounts the other wherever they are tallied.
            sa_dict, sa_failure_reasons = None, list()
            for method in self.t3['sensitivity']['ME_methods']:
                arkane_output_dir = os.path.join(self.paths['PDep SA'], network_name, method)
                arkane_input = os.path.join(arkane_output_dir, 'input.py')
                candidate_sa_path = os.path.join(arkane_output_dir, 'sensitivity', 'sa_coefficients.yml')
                # Re-use a previous analysis only if T3 itself vouched for it. An SA output without a
                # valid T3 sidecar is regenerated rather than trusted: a stale one can silently report
                # no sensitivity at all, which would drop this network from QM refinement unnoticed.
                #
                # Asked BEFORE the Arkane input is rendered, because on a hit nothing renders it: no
                # job runs, so that file is never read. Writing it first cost two things. A network
                # whose output directory could not be written -- read-only, full, quota -- lost a
                # cached SA that was perfectly valid and that using required writing nothing at all.
                # And the rewrite left an ``input.py`` that need not be the one which produced the
                # ``sensitivity/sa_coefficients.yml`` beside it, a divergence neither the sidecar's
                # ``network_file_hash`` nor its ``sa_file_hash`` covers.
                cache_status, cache_warnings = validate_sa_cache(
                    sa_path=candidate_sa_path,
                    network_path=network_path,
                    min_delta_ln_k=self.t3['sensitivity']['pdep_min_delta_ln_k'],
                    method=method,
                )
                if cache_status == CACHE_STATUS_CACHED_VALID:
                    # The isomer labels the write used to hand back, taken from the network file's
                    # own AST rather than scraped out of a rendering nobody will consume. Both
                    # opportunistic and deliberately NOT fatal: these labels feed only
                    # ``executed_networks``, and the authoritative parse happens further down, where
                    # a failure is recorded as REASON_NETWORK_PARSE_FAILED and the well analysis is
                    # still allowed to run -- see the comment at that site for why. Returning here
                    # instead would deny a network holding a perfectly valid cached SA the very
                    # species that analysis would have refined, for a reason that has nothing to do
                    # with them, and would do it to populate a list.
                    try:
                        self.executed_networks.append(parse_pdep_network_file(path=network_path).isomers)
                    except (OSError, ValueError) as e:
                        self.logger.debug(f'Could not read the isomer labels of PDep network {network_name} '
                                          f'from {network_path}: {e}. Reported properly by the parse below '
                                          f'if it persists.')
                    self.logger.info(f'\nReusing the cached PDep SA for network {network_name} '
                                     f'({method} method) to examine reaction {reaction} '
                                     f'(iteration {self.iteration}).')
                else:
                    for cache_warning in cache_warnings:
                        self.logger.debug(cache_warning)
                    try:
                        write_result = write_pdep_network_file(
                            network_name=network_name,
                            method=method,
                            pdep_sa_path=self.paths['PDep SA'],
                            rmg_pdep_path=self.paths['RMG PDep'],
                        )
                    except (OSError, ValueError) as e:
                        # The network file cannot be turned into an Arkane input at all -- a property
                        # of the file, not of the method, so no later method would fare any better and
                        # this ends the network here rather than after two more identical failures.
                        #
                        # OSError is caught alongside ValueError deliberately, and it is the same rule
                        # both ``parse_pdep_network_file`` sites are read under: a network file that
                        # is missing or unreadable is a fact about this run's DATA, not a bug, and
                        # which of the read sites happens to touch it first must not decide whether
                        # the campaign survives. A genuinely broken machine (a full disk) does not
                        # slip through here: writing the assessment record needs the same disk, so it
                        # fails loudly a moment later, with a traceback that points at the disk rather
                        # than at the chemistry.
                        warning = f'Could not write the Arkane input for PDep network {network_name}: {e}'
                        self.logger.error(f'{warning}\nNot assessing network {network_name} for QM refinement.')
                        warnings.append(warning)
                        return PDepNetworkAssessmentOutcome(assessment=_pdep_assessment(
                            REASON_NETWORK_INPUT_WRITE_FAILED, provenance, warnings))
                    isomer_labels = write_result.isomer_labels
                    self.logger.info(f'\nRunning PDep SA for network {network_name} using the {method} method\n'
                                     f'to examine reaction {reaction} (iteration {self.iteration})...')
                    remaining_s = self._remaining_max_t3_walltime_s()
                    if remaining_s is not None and remaining_s <= 0:
                        self.logger.error(f'max_T3_walltime ran out before the {method} master-equation job '
                                          f'for network {network_name} could start; not starting it.')
                        raise T3WalltimeExceeded()
                    job_result = run_arkane_job(input_file=arkane_input,
                                                output_directory=arkane_output_dir,
                                                logger=self.logger,
                                                timeout=remaining_s,
                                                )
                    if isinstance(job_result, ArkaneJobResult) and job_result.timed_out:
                        self.logger.error(f'max_T3_walltime ran out while the {method} master-equation job '
                                          f'for network {network_name} was running; the job was killed.')
                        raise T3WalltimeExceeded()
                    if not job_result:
                        # Recorded, not merely logged: without this the record would say nothing at
                        # all about a method that ran and failed, and the remaining codes would make
                        # it look as though that method had never been configured.
                        warnings.append(f'The {method} master-equation job for network '
                                        f'{network_name} did not complete successfully.')
                        continue
                    # Network execution was successful; mark the network as executed. Whether the next
                    # method gets a turn is decided below, by whether this one's output can be read.
                    self.logger.info(f'Successfully executed a PDep SA for network {network_name} '
                                     f'using the {method} method.\n')
                    self.executed_networks.append(isomer_labels)
                    cache_status = CACHE_STATUS_GENERATED
                    if os.path.isfile(candidate_sa_path):
                        arkane_log_path = os.path.join(arkane_output_dir, 'arkane.log')
                        rmg_py_version = read_arkane_log_rmg_py_version(arkane_log_path)
                        # rmg_env is asked only when the log gives something to compare against.
                        # A disagreement raises RmgPyVersionMismatchError out of the writer: it is
                        # recorded as internal_error below and ends the run, since every later
                        # network would be produced by the same inconsistent install.
                        write_sa_cache_metadata(sa_path=candidate_sa_path,
                                                network_path=network_path,
                                                network_id=network_name,
                                                method=method,
                                                rmg_py_commit=read_arkane_log_rmg_py_commit(arkane_log_path),
                                                t_grid_clamp=write_result.t_grid_clamp.as_dict(),
                                                rmg_py_version=rmg_py_version,
                                                rmg_env_rmg_py_version=self._rmg_env_rmg_py_version()
                                                if rmg_py_version is not None else None,
                                                )
                # A method that ran is only worth anything if what it wrote can be read, so the
                # artifact is opened HERE rather than after the loop: whether an artifact is missing
                # or unparseable is a fact about one method's output, and letting it end the network
                # would deny the remaining methods a turn they might well have succeeded at.
                sa_dict, sa_read_reason, read_warning = _read_pdep_sa_output(candidate_sa_path)
                if sa_read_reason is not None:
                    self.logger.error(read_warning)
                    warnings.append(read_warning)
                    if sa_read_reason not in sa_failure_reasons:
                        sa_failure_reasons.append(sa_read_reason)
                    continue
                provenance['final_method'] = method
                provenance['sa_path'] = candidate_sa_path
                provenance['cache_status'] = cache_status
                break
            # ``sa_path`` rather than ``sa_dict`` is the test for having got an SA: an EMPTY YAML file
            # reads back as ``None``, which is a readable artifact holding nothing, and belongs on the
            # malformed branch below rather than being reported as a master-equation failure.
            if provenance.get('sa_path') is None:
                if not sa_failure_reasons:
                    self.logger.error(f"Could not execute a PDep SA for network {network_name} using any of "
                                      f"{self.t3['sensitivity']['ME_methods']}. See the Arkane logs under "
                                      f"{os.path.join(self.paths['PDep SA'], network_name)} for details.")
                # A read failure is the more specific diagnosis and outranks the coarse one: "no
                # method produced usable SA" is also true then, but it is the same fact at a coarser
                # grain rather than an independent defect, so recording it too would double-count one
                # failure. Where the methods broke in DIFFERENT ways, though, those are independent
                # defects in different artifacts and every one of them is kept.
                return PDepNetworkAssessmentOutcome(assessment=_pdep_assessment(
                    sa_failure_reasons[0] if sa_failure_reasons else REASON_SA_ALL_METHODS_FAILED,
                    provenance, warnings, secondary_reason_codes=tuple(sa_failure_reasons[1:])))

            r_species = reaction.r_species if hasattr(reaction, 'r_species') else reaction.reactants
            p_species = reaction.p_species if hasattr(reaction, 'p_species') else reaction.products
            reactants_label = ' + '.join([spc.to_chemkin() for spc in r_species])
            products_label = ' + '.join([spc.to_chemkin() for spc in p_species])
            provenance['chemkin_reaction'] = f'{reactants_label} <=> {products_label}'
            if not isinstance(sa_dict, dict):
                warning = (f"The SA output at {provenance['sa_path']} for network {network_name} is not "
                           f"a mapping (got {type(sa_dict).__name__}); nothing can be read out of it.")
                self.logger.error(f'{warning}\nNot assessing network {network_name} for QM refinement.')
                warnings.append(warning)
                return PDepNetworkAssessmentOutcome(assessment=_pdep_assessment(
                    REASON_SA_OUTPUT_MALFORMED, provenance, warnings))
            structures = sa_dict.get('structures')
            if not isinstance(structures, dict):
                warning = (f"The SA output at {provenance['sa_path']} for network {network_name} is "
                           f"missing a valid 'structures' entry; cannot map network species labels.")
                self.logger.error(f'{warning}\nNot assessing network {network_name} for QM refinement.')
                warnings.append(warning)
                return PDepNetworkAssessmentOutcome(assessment=_pdep_assessment(
                    REASON_SA_STRUCTURES_MISSING, provenance, warnings))
            labels_map = dict()  # Keys are network species labels, values are Chemkin labels of the RMG species.
            for network_label, adj in structures.items():
                labels_map[network_label] = get_species_label_by_structure(adj=adj, species_list=self.rmg_species)
            try:
                reactants_label = ' + '.join([_find_network_label(labels_map, spc.label) for spc in r_species])
                products_label = ' + '.join([_find_network_label(labels_map, spc.label) for spc in p_species])
            except ValueError as e:
                # Recorded loudly, and the well analysis is skipped along with the assessment. Without
                # a grounded network reaction string there is nothing to look up in the SA output, and
                # falling back to an ungrounded one would risk attributing another reaction's
                # sensitivity to this one -- refining species for a reaction nobody asked about.
                warning = (f"Could not map the species of {provenance['chemkin_reaction']} onto the "
                           f"labels of network {network_name}: {e}")
                self.logger.error(f'{warning}\nThis is an SA/RMG species label mismatch; not assessing '
                                  f'network {network_name} for QM refinement and not looking for '
                                  f'sensitive wells in it.')
                warnings.append(warning)
                return PDepNetworkAssessmentOutcome(assessment=_pdep_assessment(
                    REASON_SPECIES_LABEL_MAPPING_FAILED, provenance, warnings))
            provenance['network_reaction'] = f'{reactants_label} <=> {products_label}'

            # Decide whether this whole network is worth refining with QM (criterion (b)): the
            # observable is already known to be sensitive to this reaction (criterion (a)), so ask
            # whether the network's own rate coefficient is in turn sensitive to a transition state
            # whose kinetics is merely an estimate.
            # ``network`` was already parsed (and, if it parsed cleanly, already drawn) up top,
            # before the master-equation SA was attempted, so there is nothing left to do here but
            # reason about the outcome of that earlier parse.
            queue_candidate = None
            if network is None:
                warning = f'Could not parse the PDep network file {network_path}: {network_parse_error}'
                self.logger.warning(f'{warning}\nNot assessing network {network_name} for QM refinement.')
                warnings.append(warning)
                # The well analysis needs the SA output and the label map, not the parsed network, so
                # it still runs below: refusing it over this failure would drop species this iteration
                # would otherwise have refined, for a reason that has nothing to do with them.
                assessment = _pdep_assessment(REASON_NETWORK_PARSE_FAILED, provenance, warnings)
            else:
                provenance['network_source_hash'] = network.source_hash
                selection, reason_code, secondary_reason_codes = select_from_sa_dict_with_diagnostics(
                    sa_dict=sa_dict,
                    network=network,
                    network_reaction=provenance['network_reaction'],
                    relative_threshold=self.t3['sensitivity']['pdep_SA_threshold'],
                    min_delta_ln_k=self.t3['sensitivity']['pdep_min_delta_ln_k'],
                    method=provenance['final_method'],
                    sa_path=provenance['sa_path'],
                    cache_status=provenance['cache_status'],
                    perturbation=E0_PERTURBATION_J_PER_MOL,
                    # Read back from the sidecar rather than reusing this loop iteration's
                    # in-memory write_result: on a CACHE_STATUS_CACHED_VALID reuse (see the
                    # 'break' above), sa_path is a PRE-EXISTING sidecar whose recorded clamp
                    # provenance may not match the write_result of the most recent (unused)
                    # write_pdep_network_file call. None (unknown provenance) is returned, never
                    # raised, if the sidecar predates this field.
                    t_grid_clamp=read_t_grid_clamp_record(provenance['sa_path']),
                )
                for selection_warning in selection.warnings:
                    self.logger.warning(selection_warning)
                self.logger.info(selection.reason())
                self.pdep_network_selections.append(selection)
                assessment = _pdep_assessment(reason_code, provenance, warnings, selection=selection,
                                              secondary_reason_codes=secondary_reason_codes)
                if selection.qualified:
                    queue_candidate = PDepQueueCandidate(network=network,
                                                         selection=selection,
                                                         structures=structures,
                                                         network_name=network_name,
                                                         network_path=network_path,
                                                         )
            direction_key = _resolve_pdep_direction_key(selection, sa_dict, provenance['network_reaction'])
            if direction_key is None:
                self.logger.error(f"Could not locate reaction {provenance['network_reaction']} "
                                  f"in SA output for network {network_name}.")
            return PDepNetworkAssessmentOutcome(assessment=assessment,
                                                queue_candidate=queue_candidate,
                                                sa_dict=sa_dict,
                                                labels_map=labels_map,
                                                direction_key=direction_key,
                                                )
        except Exception as e:
            # Not an outcome but a bug, or a failure this code has no diagnosis for. It is recorded
            # so the crash is explicable afterwards -- keeping whatever the selector had already
            # established, since a crash after the evidence was obtained should not discard it -- and
            # then re-raised unchanged. Recording is not swallowing: this still ends the run.
            warnings.append(f'{type(e).__name__} while assessing PDep network {network_name}: {e}')
            try:
                self._record_pdep_network_assessment(
                    _pdep_assessment(REASON_INTERNAL_ERROR, provenance, warnings, selection=selection))
            except Exception as recording_error:
                # The breadcrumb is best-effort; the bug it describes is not. Letting a failure to
                # record become the exception that surfaces would replace the diagnosis with a
                # complaint about writing it down -- and this handler runs precisely when something
                # is already wrong enough that the record may be unbuildable.
                self.logger.error(f'Could not record the internal error for PDep network '
                                  f'{network_name}: {recording_error!r}. The original failure follows.')
            raise

    def queue_pdep_transition_states(self,
                                     network,
                                     selection,
                                     structures: dict,
                                     network_name: str,
                                     ) -> list:
        """
        Queue a qualified PDep network's uncertain transition states to ARC, and record the join.

        Each selected transition state is queued as its own reaction so ARC computes a transition
        state for it, and is tied to a deterministic ARC label chosen up front (see ``t3.pdep.join``)
        rather than to ARC's own index. That makes the network-TS <-> ARC-TS correspondence known
        here, at queue time, instead of having to be reconstructed after ARC has run.

        Every selected transition state produces a record, including the ones that could NOT be
        queued. A transition state that is silently dropped here would later be indistinguishable
        from one whose quantum chemistry simply failed, and the two call for opposite responses.

        Args:
            network (PDepNetwork): The parsed network.
            selection (PDepNetworkSelection): The decision for this network, already qualified.
            structures (dict): Network species label -> RMG adjacency list, from the Arkane
                sensitivity output. This is the only structure source that covers EDGE species as
                well as core ones, and the parsed network is label-only, so it is required to build
                the species ARC needs.
            network_name (str): The network file stem, e.g. ``'network4_2'``.

        Returns:
            list: The ``TSJoinRecord`` entries created for this network.
        """
        path_reactions_by_ts = network.path_reactions_by_ts()
        records = list()
        # Freeze the sensitivity evidence that justified selecting each transition state onto its
        # `TSJoinRecord` NOW, while `selection` is in memory, so it survives into the durable join
        # sidecar and is still available at capture time on a restart (where `self.pdep_network_
        # selections` is empty). Several `uncertain_path_reactions` entries can share one `ts_label`
        # (e.g. a shared transition state reached via more than one path reaction, or evaluated under
        # more than one condition); pick the one with the largest |coefficient|, mirroring `selector`'s
        # own ranking convention ("ranking is by absolute value").
        sensitivity_by_ts_label = dict()
        for entry in selection.uncertain_path_reactions:
            current = sensitivity_by_ts_label.get(entry.ts_label)
            if current is None or abs(entry.coefficient) > abs(current[0]):
                sensitivity_by_ts_label[entry.ts_label] = (entry.coefficient, entry.delta_ln_k)
        # Several sensitive PDep reactions can belong to the same network, so
        # `determine_species_from_pdep_network` calls this method more than once with the same
        # `network_name` within one iteration (`self.pdep_ts_join_records` is only reset at entry to
        # that method, not between these calls). A `ts_label` already recorded by an earlier call was
        # already decided this iteration, possibly already added to the QM queue, so re-deciding it
        # here would both re-invoke `add_reaction`/`build_pdep_path_reaction` for something already
        # settled and collide with its own record in `merge_ts_join_records`.
        already_recorded_keys = {record.key for record in self.pdep_ts_join_records}
        for ts_label in selection.uncertain_ts_labels():
            if (network_name, ts_label) in already_recorded_keys:
                continue
            if ts_label not in sensitivity_by_ts_label:
                # `uncertain_ts_labels()` is derived from `uncertain_path_reactions`, so every label it
                # yields must have a matching evidence entry; this should be unreachable in practice,
                # and is refused rather than silently queued with no evidence to avoid the capture
                # manifest ever recording a selected transition state with no sensitivity evidence at all.
                raise ValueError(f'Transition state {ts_label} of network {network_name} is reported as '
                                 f'uncertain by its selection, but no matching entry was found in '
                                 f"selection.uncertain_path_reactions. This is an internal invariant "
                                 f'violation.')
            coefficient, delta_ln_k = sensitivity_by_ts_label[ts_label]
            path_reactions = path_reactions_by_ts.get(ts_label, tuple())
            record_kwargs = {
                'network_id': network_name,
                'network_ts_label': ts_label,
                'path_reaction_labels': tuple(reaction.label for reaction in path_reactions),
                'path_reaction_strs': tuple(f"{' + '.join(reaction.reactants)} <=> {' + '.join(reaction.products)}"
                                            for reaction in path_reactions),
                'coefficient': coefficient,
                'delta_ln_k': delta_ln_k,
            }
            try:
                label = arc_ts_label(network_id=network_name, network_ts_label=ts_label)
            except ValueError as e:
                self.logger.warning(f'Not queueing transition state {ts_label} of network {network_name}: {e}')
                records.append(TSJoinRecord(status=JOIN_STATUS_NOT_QUEUED,
                                            reason=str(e),
                                            arc_ts_label=None,
                                            **record_kwargs))
                continue
            record_kwargs['arc_ts_label'] = label

            if not path_reactions:
                records.append(TSJoinRecord(status=JOIN_STATUS_NOT_QUEUED,
                                            reason=f'No path reaction in {network_name} declares '
                                                   f'transitionState={ts_label!r}.',
                                            **record_kwargs))
                continue
            if len(path_reactions) > 1:
                # One transition state label owning several path reactions is an RMG artifact, and
                # there is no basis for picking one: computing a transition state for A <=> B and
                # then using it for C <=> D would be silently wrong chemistry. Refuse instead.
                records.append(TSJoinRecord(status=JOIN_STATUS_NOT_QUEUED,
                                            reason=f'Transition state {ts_label} is shared by '
                                                   f'{len(path_reactions)} path reactions '
                                                   f'({", ".join(record_kwargs["path_reaction_strs"])}), so the '
                                                   f'transition state it refers to is ambiguous.',
                                            **record_kwargs))
                continue

            path_reaction = path_reactions[0]
            verdict = classify_barrierless(path_reaction)
            if verdict.is_barrierless:
                # A barrierless channel has no saddle point, so no TS search for it can converge --
                # and this path used to queue one anyway, which failed and took the whole iteration
                # down with it. The verdict comes from `t3.pdep.barrierless`, the same classifier
                # the PES exploration loop consults in `split_qm_candidates`, so the two paths
                # cannot drift apart on what 'barrierless' means. Its fail-OPEN asymmetry (an
                # unrecognized family is reported as not barrierless and still gets queued) is
                # deliberate and is inherited here untouched.
                self.logger.info(f'Not queueing transition state {ts_label} of network '
                                 f'{network_name}: {verdict.reason}')
                records.append(TSJoinRecord(status=JOIN_STATUS_NOT_QUEUED,
                                            reason=verdict.reason,
                                            **record_kwargs))
                continue
            reaction = self.build_pdep_path_reaction(path_reaction=path_reaction,
                                                     structures=structures,
                                                     arc_ts_label_=label)
            if reaction is None:
                records.append(TSJoinRecord(status=JOIN_STATUS_NOT_QUEUED,
                                            reason=f'Could not build structures for every species of '
                                                   f'{record_kwargs["path_reaction_strs"][0]}; the sensitivity '
                                                   f'output does not carry an adjacency list for all of them.',
                                            **record_kwargs))
                continue

            reason = (f'(i {self.iteration}) The rate coefficient of PDep network {network_name} is sensitive to '
                      f'transition state {ts_label}, whose kinetics is an estimate rather than a library or '
                      f'training value.')
            key = self.add_reaction(reaction=reaction, reasons=reason)
            if key is not None:
                records.append(TSJoinRecord(status=JOIN_STATUS_QUEUED,
                                            t3_reaction_key=key,
                                            expected_artifact_path=expected_ts_artifact_path(
                                                arc_project_directory=self.paths['ARC'], label=label),
                                            reason=reason,
                                            **record_kwargs))
            else:
                # The reaction is already known to T3, so it was not queued again. If it was added in
                # an earlier iteration its QM entry has since been cleared, so ARC will not recompute
                # it and no artifact will appear under THIS iteration's project directory. Record that
                # plainly and leave no expected path behind: whether a usable result exists is for the
                # post-ARC discovery step to establish, not for this one to assume.
                records.append(TSJoinRecord(status=JOIN_STATUS_ALREADY_PRESENT,
                                            t3_reaction_key=self.get_reaction_key(reaction=reaction),
                                            reason=f'{reason} This reaction was already known to T3, so it was '
                                                   f'not queued again and may not be recomputed in this iteration.',
                                            **record_kwargs))
        self.pdep_ts_join_records = merge_ts_join_records(existing=self.pdep_ts_join_records, new=records)
        return records

    def _record_pdep_network_identity(self,
                                      network_name: str,
                                      network_path: str,
                                      selection,
                                      ):
        """
        Freeze the identity of a qualified network into ``self.pdep_ts_join_networks``.

        The identity -- the network file's path, its content hash at selection time (computed with
        ``t3.pdep.hashing``'s ``'sha256:<hex>'`` format, taken from the selection rather than re-read), and the
        master-equation method the selection's SA actually used -- is what the post-ARC capture
        step needs to vendor the exact network file this selection examined. Recorded only when at
        least one join record references the network, so the sidecar's networks block and its
        records always cover each other exactly (see ``t3.pdep.join.validate_ts_join_networks``).

        The method is taken from ``selection.method`` (the object appended to
        ``self.pdep_network_selections``) rather than from the loop-local ``method_used``: the two
        are assigned from the same value on every path that reaches a qualified selection, and the
        selection is the durable record of the decision.

        Args:
            network_name (str): The network file stem, e.g. ``'network4_2'``.
            network_path (str): The path of the network file the selection examined.
            selection (PDepNetworkSelection): The qualified decision for this network.

        Raises:
            ValueError: If the selection's resolved method is ``None`` (an identity without a
                method cannot drive the downstream hybrid Arkane input); if the network file is
                gone before it could be hashed; or if a second reaction pointing at the same
                network resolves to a conflicting identity within one iteration (e.g. the network
                file changed on disk mid-iteration).
        """
        if not any(record.network_id == network_name for record in self.pdep_ts_join_records):
            # Nothing references this network (every uncertain transition state was already
            # recorded under it in an earlier call and none exist -- not reachable today, since a
            # qualified selection always yields at least one record on its first offering, but an
            # entry written here without a referencing record would be refused by the sidecar's
            # own cross-validation).
            return
        if selection.method is None:
            raise ValueError(f'The selection for PDep network {network_name} resolved no master-equation '
                             f'method, so its identity cannot be frozen for QM refinement. A qualified '
                             f'selection must carry the ME method its sensitivity analysis used.')
        if selection.network_source_hash is None:
            raise ValueError(f'The selection for PDep network {network_name} recorded no content hash of the '
                             f'network file it examined, so its identity cannot be frozen for QM refinement. '
                             f'A selection computed from a parsed network file always records one.')
        if not os.path.isfile(network_path):
            raise ValueError(f'The PDep network file {network_path} is gone before its identity could be '
                             f'frozen for QM refinement; it existed when the selection examined it.')
        # The hash the SELECTION recorded, not a fresh hash_file(network_path). This function runs
        # after determine_species_from_pdep_network() has already parsed and decided; re-hashing here
        # is a second read of the same path, so if the file changed in between, the sidecar would
        # record bytes the selection never examined -- which is precisely the claim the docstring
        # above makes and the claim post-ARC capture relies on when it vendors this file.
        entry = {'source_path': network_path,
                 'source_sha256': selection.network_source_hash,
                 'method': selection.method,
                 }
        existing_entry = self.pdep_ts_join_networks.get(network_name)
        if existing_entry is not None and existing_entry != entry:
            raise ValueError(f'Conflicting identities for PDep network {network_name} within one iteration: '
                             f'{existing_entry} vs {entry}. The network file or the resolved ME method '
                             f'changed between two reactions of the same network; the join sidecar cannot '
                             f'record both, and picking one would silently misattribute the other.')
        self.pdep_ts_join_networks[network_name] = entry

    def build_pdep_path_reaction(self,
                                 path_reaction,
                                 structures: dict,
                                 arc_ts_label_: str,
                                 ) -> T3Reaction | None:
        """
        Build a ``T3Reaction`` for one path reaction of a PDep network.

        The parsed network carries species LABELS only, while ARC needs fully-structured species
        (it builds the transition state from the reactant and product molecules), so the adjacency
        lists come from the sensitivity output's ``structures`` mapping -- the one source that
        covers edge species as well as core ones.

        Args:
            path_reaction (PDepPathReaction): The path reaction to build.
            structures (dict): Network species label -> RMG adjacency list.
            arc_ts_label_ (str): The ARC transition state label to assign, which is what ties this
                reaction's eventual quantum chemistry back to the network transition state. ARC
                honors an already-set ``ts_label`` and only invents one when it is ``None``.

        Returns:
            T3Reaction | None: The reaction, or ``None`` if any species has no adjacency list.
        """
        species = dict()
        for label in tuple(path_reaction.reactants) + tuple(path_reaction.products):
            if label in species:
                continue
            adjlist = structures.get(label)
            if not adjlist:
                self.logger.warning(f"The sensitivity output carries no adjacency list for the network species "
                                    f"'{label}', so the reaction it participates in cannot be sent to ARC.")
                return None
            try:
                species[label] = T3Species(label=label, adjlist=adjlist)
            except Exception as e:
                # `structures` comes from Arkane's sensitivity output, not from T3 itself, so a
                # malformed adjacency list is an external-data problem rather than a T3 bug -- and
                # ARC/RMG can raise a variety of exception types for one (``ValueError``, ``KeyError``,
                # and several ``arc.exceptions`` subclasses have all been observed for different kinds
                # of malformed input, with no common ancestor narrower than ``Exception``). Refusing
                # to build this species must not propagate: it needs to be treated the same as the
                # missing-structure case above, so the transition state it belongs to still gets a
                # ``NOT_QUEUED`` record instead of losing every join record collected so far.
                self.logger.warning(f"Could not build a species from the adjacency list of network "
                                    f"species '{label}', so the reaction it participates in cannot be "
                                    f"sent to ARC: {e}")
                return None
        return T3Reaction(
            r_species=[species[label] for label in path_reaction.reactants],
            p_species=[species[label] for label in path_reaction.products],
            ts_label=arc_ts_label_,
            is_pressure_dependent=True,
        )

    def determine_species_and_reactions_based_on_collision_violators(self) -> tuple[list[int], list[int]]:
        """
        Determine species to calculate based on collision rate violating reactions.

        Returns:
            Tuple[List[int], List[int]]:
                - Entries are T3 species indices of species determined to be calculated based on SA.
                - Entries are T3 reaction indices of reactions determined to be calculated based on SA.
        """
        species_keys, reaction_keys = list(), list()
        if not os.path.isfile(self.paths['RMG coll vio']):
            self.logger.info('No collision rate violating reactions identified in this model.')
            return species_keys, reaction_keys

        with open(self.paths['RMG coll vio']) as f:
            lines = f.readlines()

        for line in lines:
            if line.count('=') == 1 and ('e+' in line or 'e-' in line) and '!' not in line:
                # ``line`` might look like one of these:
                # C2H3O(66)+O(T)(14)=C2H2O(60)+OH(D)(33)              1.500000e+09  1.500  -0.890
                # C2H2O(60)+CH2(T)(9)+M=C3H4O(383)+M                  1.000e+10     0.000   5.000
                # C2H2O(60)+CH2(T)(9)(+M)=C3H4O(383)(+M)              1.000e+00     0.000   0.000
                # C2H2O(60)+CH2(T)(9)(+N2)=C3H4O(383)(+N2)            1.000e+00     0.000   0.000
                # C2H2O(60)+CH2(T)(9)(+N2(32))=C3H4O(383)(+N2(32))    1.000e+00     0.000   0.000
                rxn_to_log = line.split()[0]
                collider = re.search(r'\(\+[^)]+\)', line)
                modified_line = line
                if collider is not None:
                    # Todo: Not considering colliders here. Change this when automating termolecular reactions.
                    collider = collider.group(0)
                    if collider.count('(') == 2 and collider.count(')') == 1:
                        collider += ')'
                    modified_line = line.replace(collider, '')
                modified_rxn_string = modified_line.split()[0].replace('+M', '')
                labels = modified_rxn_string.split('=')
                reactant_labels = labels[0].split('+') if '+' in labels[0] else [labels[0]]
                product_labels = labels[1].split('+') if '+' in labels[1] else [labels[1]]

                # 1. Species
                labels = reactant_labels + product_labels
                for label in labels:
                    species = get_species_by_label(label, self.rmg_species)
                    if species is None:
                        self.logger.error(f'Could not identify species {label}!')
                    if self.species_requires_refinement(species=species):
                        reason = f'(i {self.iteration}) Species participates in collision rate violating ' \
                                 f'reaction: {rxn_to_log}'
                        key = self.add_species(species=species, reasons=reason)
                        if key is not None:
                            species_keys.append(key)

                # 2. Reactions (not considering colliders for now)
                reactants = [get_species_by_label(label, self.rmg_species) for label in reactant_labels]
                products = [get_species_by_label(label, self.rmg_species) for label in product_labels]
                if not len(reactants) or not len(products):
                    self.logger.error(f'Could not identify reaction {rxn_to_log}!')
                reaction = T3Reaction(r_species=reactants, p_species=products)
                if self.reaction_requires_refinement(reaction) \
                        and not any(self.species_requires_refinement(species=spc) for spc in reactants + products):
                    # only consider a rate violating reaction if all the thermo was first fixed
                    reason = f'(i {self.iteration}) Reaction rate coefficient violates the collision rate.'
                    key = self.add_reaction(reaction=reaction, reasons=reason)
                    if key is not None:
                        reaction_keys.append(key)

        return species_keys, reaction_keys

    def trsh_rmg_tol(self, factor: float = 0.5):
        """
        Troubleshoot by lowering the RMG tolerance used by the next iteration.

        Args:
            factor (float, optional): A factor by which to multiply the current RMG tolerance move to core.
        """
        if 0 < self.iteration <= self.t3['options']['max_T3_iterations']:
            # there's at least one more iteration allowed
            # try troubleshooting the SA by reducing tolerance_move_to_core
            core_tolerance = self.rmg['model']['core_tolerance']
            report_trsh = False
            if len(core_tolerance) <= self.iteration:
                core_tolerance.extend([factor * core_tolerance[-1]] * (self.iteration + 1 - len(core_tolerance)))
                report_trsh = True
            elif core_tolerance[self.iteration] >= core_tolerance[self.iteration - 1]:
                core_tolerance[self.iteration] = factor * core_tolerance[self.iteration - 1]
                report_trsh = True
            if report_trsh:
                self.logger.info(f'Regenerating the RMG model with a tolerance move to core '
                                 f'of {factor * core_tolerance[self.iteration]}.')

    def species_requires_refinement(self, species: T3Species | None) -> bool:
        """
        Determine whether a species thermochemical properties
        should be calculated based on the data uncertainty.
        First check that this species was not previously considered.

        Args:
            species (T3Species): The species for which the query is performed.

        Returns:
            bool: Whether the species thermochemical properties should be calculated. ``True`` if they should be.
        """
        if species is None:
            return False
        if species.t3_status not in SETTLED_SPECIES_STATUSES \
                and species.thermo_method in ESTIMATED_THERMO_METHODS:
            return True
        return False

    def reaction_requires_refinement(self, reaction: T3Reaction | None) -> bool | None:
        """
        Determine whether a reaction rate coefficient
        should be calculated based on the data uncertainty.
        First check that this reaction was not previously considered.

        Args:
            reaction (T3Reaction): The reaction for which the query is performed.

        Returns:
            bool: Whether the reaction rate coefficient should be calculated. ``True`` if it should be.

        Todo:
            Consider cases such as:
            #
            ! BM rule fitted to 2 training reactions at node Root_1R->H_N-2R->S_N-2CHNO->H_N-2CNO-inRing_Ext-2CNO-R_N-Sp-3R!H=2CCNNOO_N-2CNO->O_Ext-2CN-R
            !     Total Standard Deviation in ln(k): 2.14551182899
            ! Exact match found for rate rule [Root_1R->H_N-2R->S_N-2CHNO->H_N-2CNO-inRing_Ext-2CNO-R_N-Sp-3R!H=2CCNNOO_N-2CNO->O_Ext-2CN-R]
            ! Euclidian distance = 0
            ! family: R_Recombination
            H(5)+S(752)=C12H26(1)                               1.766370e+13 0.153     0.000
            #
            Also, sometimes a rate rule is used exactly, but the tree might be too generic
            and the reaction should in fact be computed.
            #
            PDep reactions: need to check whether the reaction is elementary, then a high pressure limit of it could be
            computed by ARC. But if it's a network reaction, then don't send it directly into ARC, make sure to check the wells and path reactions
            via Arkane SA.
        """
        if reaction is None:
            return None
        if self.get_reaction_key(reaction=reaction) is not None:
            # This reaction was already considered, do not queue it again.
            return False
        return is_this_reaction_uncertain(reaction=reaction)

    def get_species_key(self,
                        species: T3Species | None = None,
                        label: str | None = None,
                        label_type: str = 'QM',
                        ) -> int | None:
        """
        Get a species key (the T3 species index) if the species exists in self.species.
        Either ``species`` or ``label`` must be given.

        Args:
            species (T3Species, optional): The species for which the query is performed.
            label (str, optional): The species label.
            label_type (str, optional): The label type, either 'RMG', 'Chemkin', or 'QM' (default: 'QM').

        Returns:
            Optional[int]: The species T3 index if it exists, ``None`` if it does not.
        """
        if species is None and label is None:
            raise ValueError('Either species or label must be specified, got neither.')
        if label_type not in ['RMG', 'Chemkin', 'QM']:
            raise ValueError(f"label type must be either 'RMG', 'Chemkin' or 'QM', got: '{label_type}'.")
        for key, t3_species in self.species.items():
            if species is not None and species.is_isomorphic(t3_species):
                return key
            if label is not None:
                if label == t3_species.label:
                    return key
                if label_type == 'QM' and label == t3_species.qm_label:
                    return key
                if label_type == 'RMG' and label in t3_species.rmg_label.values():
                    return key
                if label_type == 'Chemkin' and label == to_chemkin_label(t3_species):
                    return key
        return None

    def get_reaction_key(self,
                         reaction: T3Reaction | None = None,
                         label: str | None = None,
                         label_type: str = 'QM',
                         ) -> int | None:
        """
        Get a reaction key (the T3 reaction index) if the reaction exists in self.reactions.
        Either ``reaction`` or ``label`` must be given.

        Args:
            reaction (T3Reaction, optional): The reaction for which the query is performed.
            label (str, optional): The reaction label.
            label_type (str, optional): The label type, either 'RMG', 'Chemkin', 'QM' or 'SMILES' (default: 'QM').

        Returns:
            Optional[int]: The reaction T3 index if it exists, ``None`` if it does not.
        """
        if reaction is None and label is None:
            raise ValueError('Either reaction or label must be specified, got neither.')
        if label_type not in ['RMG', 'Chemkin', 'QM', 'SMILES']:
            raise ValueError(f"label type must be 'RMG', 'Chemkin', 'QM', or 'SMILES', got: '{label_type}'.")
        for key, t3_reaction in self.reactions.items():
            if reaction is not None and reaction.is_isomorphic(t3_reaction):
                return key
            if label is not None:
                if label_type == 'QM' and label == t3_reaction.qm_label:
                    return key
                if label_type == 'RMG' and label == t3_reaction.rmg_label:
                    return key
                if label_type == 'SMILES':
                    try:
                        if label == t3_reaction.get_reaction_smiles_label():
                            return key
                    except (AttributeError, ValueError):
                        # A reaction that cannot render a SMILES label simply is not the one being
                        # looked up. This is a search over every known reaction, so a candidate that
                        # cannot answer the question is skipped and the scan continues; a caller that
                        # finds nothing gets None, which is already this method's "no match" answer.
                        pass
                elif label_type == 'Chemkin':
                    try:
                        if label == t3_reaction.to_chemkin():
                            return key
                    except (AttributeError, ValueError):
                        # Skipped for the same reason as the SMILES branch above: a reaction that
                        # cannot render a Chemkin label cannot be the requested one either.
                        pass
        return None

    def load_species_and_reactions_from_yaml_file(self) -> tuple[list[T3Species], list[T3Reaction]]:
        """
        Load Species and Reaction objects from the annotated Cantera YAML file.

        Returns:
            Tuple[List[T3Species], List[T3Reaction]]: The loaded Species and Reaction objects.
        """
        species, reactions = [], []
        try:
            species, reactions = load_cantera_yaml_file(self.paths['cantera annotated'],
                                                        species_dict_path=self.paths['species dict'])
        except Exception as e:
            self.logger.error(f"Could not read the Cantera YAML file {self.paths['cantera annotated']}! Got: {e}")
        return species, reactions

    def add_species(self,
                    species: T3Species,
                    reasons: list[str] | str,
                    ) -> int | None:
        """
        Add a species to self.species and to self.qm['species'].
        If the species already exists in self.species, only the reasons to compute will be appended.

        Args:
            species (T3Species): The species to consider.
            reasons (Union[List[str], str]): Reasons for calculating this species.

        Returns:
            Optional[int]: The species index if added, ``None`` otherwise.
        """
        reasons = [reasons] if isinstance(reasons, str) else reasons
        key = self.get_species_key(species=species)
        if key is None:
            key = len(list(self.species.keys()))
            species.t3_index = key
            species.created_at_iteration = self.iteration
            species.reasons = reasons

            qm_species = get_species_with_qm_label(species=species, key=key)
            species.qm_label = qm_species.label

            self.species[key] = species

            self._add_geometry_of_rmg_block(species.label, qm_species, species)

            qm_species.include_in_thermo_lib = self.species_requires_refinement(qm_species)
            self.qm['species'].append(qm_species)
            return key

        # The species already exists, extend reasons.
        for reason in reasons:
            if reason not in self.species[key].reasons:
                self.species[key].reasons.append(reason)
        return None

    def _add_geometry_of_rmg_block(self,
                                   label: str,
                                   *targets: T3Species,
                                   ) -> None:
        """
        Give species objects the geometries that the user gave for a species in the rmg block, if there are any.
        A copy of a species, and a species that was read from the store on the disk, do not have them.

        Args:
            label (str): The label of the species in T3's store.
            *targets (T3Species): The objects that get the geometries.
        """
        for rmg_species in self.rmg['species']:
            if rmg_species['label'] == label and rmg_species['xyz'] is not None:
                xyzs = list()
                if not isinstance(rmg_species['xyz'], list):
                    rmg_species['xyz'] = [rmg_species['xyz']]
                for xyz in rmg_species['xyz']:
                    # Only pass valid xyzs to ARC.
                    try:
                        xyz_dict = check_xyz_dict(xyz)
                    except ConverterError:
                        pass
                    else:
                        xyzs.append(xyz_dict)
                if len(xyzs):
                    if self.qm['adapter'] == 'ARC':
                        for target in targets:
                            target.xyz = xyzs
                            target.conformers = xyzs  # ARC uses conformers list
                    else:
                        raise NotImplementedError(f"Passing XYZ information to {self.qm['adapter']} "
                                                  f"is not yet implemented.")

    def _queue_species_again(self, key: int) -> None:
        """
        Put a species that T3 has in its store on ARC's list again, for a new reaction in which it takes part, whatever
        became of it. ARC takes the species of a reaction from this list only, and has no results of an earlier ARC run.
        ARC is asked for the same as at the first time, see ``add_species()``. For a species of the qm block, the user's
        wish for no entry in the thermo library holds, but one of which the user wanted the energy alone is computed in
        full. The store does not change. Nothing is done if the species is on the list already.

        Args:
            key (int): The T3 key of the species.
        """
        species = self.species[key]
        qm_species = get_species_with_qm_label(species=species, key=key)
        # Before T3 is executed, the list may also have entries of the user, which are dictionaries.
        if qm_species.label in [queued.label for queued in self.qm['species'] if not isinstance(queued, dict)]:
            return
        self._add_geometry_of_rmg_block(species.label, qm_species)
        # Not by species_requires_refinement(), which says no for a species that T3 is done with: a new value that ARC
        # trusts may take the place of a marked one. If the thermo is not needed at all, run_arc() switches it off.
        qm_species.include_in_thermo_lib = species.thermo_method in ESTIMATED_THERMO_METHODS \
            and (self._reasons_ask_for_entry(species) or self._reasons_switch_thermo_off(species))
        self.qm['species'].append(qm_species)
        self.logger.info(f'Species {qm_species.label} was given to ARC before. It is given to ARC again, for a reaction '
                         f'in which it takes part.')

    def add_reaction(self,
                     reaction: T3Reaction,
                     reasons: list[str] | str,
                     ) -> int | None:
        """
        Add a reaction to self.reactions and to self.qm['reactions'].
        If the reaction already exists in self.reactions, only the reasons to compute will be appended.
        Each species of a new reaction is in self.qm['species'] afterwards, also one that ARC computed before.

        Args:
            reaction (T3Reaction): The reaction to consider.
            reasons (Union[List[str], str]): Reasons for calculating this reaction.

        Returns:
            Optional[int]: The T3 reaction index (the respective self.reactions key) if the reaction was just added,
                           ``None`` if the reaction already exists.

        Todo:
            Add tests.
        """
        if not isinstance(reaction, T3Reaction):
            raise TypeError(f"reaction must be a T3Reaction object, got: {type(reaction)}.")

        reasons = [reasons] if isinstance(reasons, str) else reasons
        rxn_key = self.get_reaction_key(reaction=reaction)
        if rxn_key is None:
            try:
                reaction.to_chemkin()
            except (AttributeError, TypeError) as e:
                self.logger.debug(f'Could not generate a Chemkin label for reaction {reaction}. Got:\n{e}')

            rxn_key = len(list(self.reactions.keys()))
            for spc in reaction.r_species + reaction.p_species:
                spc_key = self.get_species_key(species=spc)
                if spc_key is None:
                    self.add_species(species=spc, reasons=f'(i {self.iteration}) Participates in a reaction for which '
                                                          f'a rate coefficient is computed.')
                else:
                    self._queue_species_again(key=spc_key)

            reaction.t3_index = rxn_key
            reaction.created_at_iteration = self.iteration
            reaction.reasons = reasons

            # Use the old label (with correct stoichiometry) to get full reactant/product lists
            # before updating r_species/p_species labels, since ARCReaction deduplicates
            # r_species (e.g., H + H → single H entry) and uses the label for stoichiometry.
            full_reactants_old = reaction.get_reactants_and_products(return_copies=False)[0]
            full_products_old = reaction.get_reactants_and_products(return_copies=False)[1]

            reaction.r_species = [self.species[self.get_species_key(species=spc)] for spc in reaction.r_species]
            reaction.p_species = [self.species[self.get_species_key(species=spc)] for spc in reaction.p_species]

            # Build a mapping from old species labels to new stored species
            old_to_new = {}
            for old_spc, new_spc in zip(full_reactants_old, [self.species[self.get_species_key(species=spc)]
                                                              for spc in full_reactants_old]):
                old_to_new[old_spc.label] = new_spc
            for old_spc, new_spc in zip(full_products_old, [self.species[self.get_species_key(species=spc)]
                                                             for spc in full_products_old]):
                old_to_new[old_spc.label] = new_spc

            # Update reaction.label preserving stoichiometry
            full_reactants = [old_to_new.get(spc.label, spc) for spc in full_reactants_old]
            full_products = [old_to_new.get(spc.label, spc) for spc in full_products_old]
            reaction.label = ' <=> '.join([' + '.join([spc.label for spc in full_reactants]),
                                           ' + '.join([spc.label for spc in full_products])])

            # reaction.reactants/products (plain string lists) must track reaction.label/r_species/
            # p_species, or ARC's check_attributes() raises (reverse membership test against
            # reaction.label). Built from the deduplicated r_species/p_species (not the
            # stoichiometry-expanded full_reactants/full_products), since multiplicity is encoded
            # in the label text alone (e.g., "OH[2] + OH[2]") and re-derived from it via
            # get_species_count().
            reaction.reactants = [spc.label for spc in reaction.r_species]
            reaction.products = [spc.label for spc in reaction.p_species]

            reaction.reactant_keys = [self.get_species_key(species=spc) for spc in full_reactants]
            reaction.product_keys = [self.get_species_key(species=spc) for spc in full_products]

            reaction.rmg_label = reaction.label or str(reaction)

            self.reactions[rxn_key] = reaction

            qm_reaction = self._get_qm_reaction(reaction)

            # reaction.qm_label must equal qm_reaction.label exactly: process_arc_run() later looks
            # up the T3 reaction by get_reaction_key(label=<ARC's reported label>), which compares
            # against t3_reaction.qm_label. ARC reports results using qm_reaction's own label (the
            # object it actually ran), so the round trip only closes if these two match.
            reaction.qm_label = qm_reaction.label

            self.qm['reactions'].append(qm_reaction)
            return rxn_key

        # The reaction already exists, extend reasons.
        for reason in reasons:
            if reason not in self.reactions[rxn_key].reasons:
                self.reactions[rxn_key].reasons.append(reason)
        return None

    def _get_qm_reaction(self, reaction: T3Reaction) -> ARCReaction:
        """
        Get the reaction that ARC computes for a reaction between species of T3's store.

        Args:
            reaction (T3Reaction): The reaction, with the species of the store and with their keys.

        Returns:
            ARCReaction: A copy of the reaction, in which each species has the label that ARC knows it by.
        """
        # The copy is a separate object handed off to ARC for QM/TS calculations: its
        # r_species/p_species get qm-labelled copies (e.g., "s0_CHO"), so its label and
        # reactants/products must be rebuilt in that same qm-labelled namespace too, or ARC's
        # Scheduler (which rebuilds species by string-matching label/reactants/products against
        # r_species/p_species) silently fails to match anything and proceeds with atomless TS
        # species.
        # get_species_with_qm_label() is deterministic per species key, so applying it to both
        # the deduplicated r_species/p_species (for r_species/p_species and reactants/products of
        # the copy) and to the species of reactant_keys/product_keys, which have each species as
        # often as it takes part (for the label text only), yields the same qm labels either way,
        # keeping the same stoichiometry encoding (e.g., "s2_OH + s2_OH") that reaction.label uses.
        def with_qm_labels(species: list[T3Species]) -> list[T3Species]:
            return [get_species_with_qm_label(species=spc, key=self.get_species_key(species=spc)) for spc in species]

        qm_reaction = reaction.copy()
        qm_reaction.r_species = with_qm_labels(reaction.r_species)
        qm_reaction.p_species = with_qm_labels(reaction.p_species)
        qm_reaction.label = ' <=> '.join(
            ' + '.join(spc.label for spc in with_qm_labels([self.species[key] for key in keys]))
            for keys in (reaction.reactant_keys, reaction.product_keys))
        qm_reaction.reactants = [spc.label for spc in qm_reaction.r_species]
        qm_reaction.products = [spc.label for spc in qm_reaction.p_species]
        return qm_reaction

    def _select_flux_reactors(self) -> list[int]:
        """Resolve flux_diagram_reactors to 0-based reactor indices (None -> first reactor)."""
        n = len(self.rmg['reactors'])
        selection = self.t3['options']['flux_diagram_reactors']
        if selection is None:
            return [0] if n else []
        if selection == 'all':
            return list(range(n))
        numbers = selection if isinstance(selection, list) else [selection]
        indices = []
        for num in numbers:
            idx = num - 1  # option is 1-based
            if 0 <= idx < n and idx not in indices:
                indices.append(idx)
            elif not (0 <= idx < n):
                self.logger.warning(f'flux_diagram_reactors: reactor {num} out of range '
                                    f'(have {n}); skipping.')
        return indices

    def _flux_observables(self) -> list[str]:
        """Base-label observables for flux, independent of whether SA ran (order-preserving dedupe)."""
        labels = [s['label'] for s in self.rmg['species']
                  if s.get('observable') or s.get('SA_observable')] or list(self.sa_observables)
        seen, deduped = set(), []
        for label in labels:
            if label not in seen:
                seen.add(label)
                deduped.append(label)
        return deduped

    def _cantera_name_map(self, model) -> tuple[dict, set, set]:
        """Return (base_map, ambiguous_bases, full_names).

        base_map: base label ('H') -> full cantera name ('H(3)').
        ambiguous_bases: base labels that map to >1 species (unusable as a base match).
        full_names: the set of exact cantera species names (an exact full-name match always wins).
        """
        base_map, ambiguous, full_names = dict(), set(), set()
        for i in range(model.n_species):
            name = model.species()[i].name
            full_names.add(name)
            base = remove_numeric_parentheses(name)
            if base in base_map and base_map[base] != name:
                ambiguous.add(base)
            base_map[base] = name
        return base_map, ambiguous, full_names

    def _resolve_species_name(self, label: str, base_map: dict, ambiguous: set,
                              full_names: set) -> str | None:
        """Resolve an rmg label to a full cantera name; exact full-name wins over base match."""
        if label in full_names:
            return label
        if label in base_map and label not in ambiguous:
            return base_map[label]
        return None

    def _flux_reactor_type(self) -> tuple[str, bool] | None:
        """Map the configured simulate adapter to (flux reactor_type, energy) or None if unsupported.

        generate_flux supports only 'BatchP' and 'JSR'. PFR / constant-UV adapters have no flux
        equivalent, so they are unsupported (skip+warn).
        """
        adapter = ((self.t3.get('sensitivity') or {}).get('adapter') or '')
        supported = {'CanteraJSR': ('JSR', False),
                     'CanteraConstantTP': ('BatchP', False),
                     'CanteraConstantHP': ('BatchP', True),   # adiabatic const-P -> energy on
                     'RMGConstantTP': ('BatchP', False),
                     '': ('BatchP', False)}                    # no adapter: gas batch const T P default
        unsupported = {'CanteraConstantUV', 'CanteraPFR', 'CanteraPFRTProfile'}
        if adapter in supported:
            if adapter == '':
                self.logger.info('No sensitivity adapter set; assuming a BatchP flux reactor.')
            return supported[adapter]
        if adapter in unsupported:
            self.logger.warning(f"Flux diagrams are not supported for simulate adapter "
                                f"'{adapter}'; skipping flux diagrams.")
            return None
        self.logger.warning(f"Unknown simulate adapter '{adapter}' — cannot determine the flux "
                            f"reactor type; skipping flux diagrams.")
        return None

    def _flux_conditions_from_reactor(self, reactor: dict, base_map: dict, ambiguous: set,
                                      full_names: set, reactor_type: str, energy: bool) -> dict | None:
        """Build generate_flux conditions from one RMG reactor, or None if the reactor is unusable.

        A reactor is skipped entirely (returns None) if it is liquid/ranged, lacks a termination
        time, or if ANY species with positive concentration cannot be unambiguously mapped to a
        cantera species — dropping a real reactant would silently distort the flux graph.
        """
        if reactor.get('P') is None or reactor['type'] != 'gas batch constant T P':
            self.logger.warning(f"Flux-diagram conditions are derived only from 'gas batch constant "
                                f"T P' reactor entries; skipping reactor entry of type "
                                f"'{reactor.get('type')}'.")
            return None
        if isinstance(reactor['T'], list) or isinstance(reactor['P'], list):
            self.logger.warning('Flux diagrams do not support ranged T/P reactors; skipping.')
            return None
        if reactor.get('termination_time') is None:
            self.logger.warning('Flux diagrams require a reactor termination_time; skipping.')
            return None
        composition = dict()
        for spc in self.rmg['species']:
            conc = spc['concentration']
            if isinstance(conc, (list, tuple)):
                self.logger.warning('Flux diagrams do not support ranged concentrations; skipping reactor.')
                return None
            if conc <= 0:
                continue
            name = self._resolve_species_name(spc['label'], base_map, ambiguous, full_names)
            if name is None:
                self.logger.warning(f"Flux diagrams: reactant '{spc['label']}' (concentration "
                                    f"{conc}) could not be mapped to a cantera species; "
                                    f"skipping this reactor to avoid a distorted flux graph.")
                return None
            composition[name] = conc
        if not composition:
            self.logger.warning('Flux diagrams: no positive-concentration species for this reactor; skipping.')
            return None
        t_final = convert_termination_time_to_seconds(reactor['termination_time'])
        return {'reactor_type': reactor_type, 'energy': energy,
                'T': reactor['T'], 'P': reactor['P'],
                'times': [f * t_final for f in (0.1, 0.5, 1.0)],  # sample sub-terminal + terminal
                'composition': composition}

    def _generate_flux_diagrams(self) -> None:
        """Generate flux diagrams for the selected reactor(s). Never raises."""
        try:
            if not self.t3['options']['generate_flux_diagrams']:
                return
            model_path = self.paths['cantera annotated']
            if not os.path.isfile(model_path):
                self.logger.warning(f'Skipping flux diagrams: cantera model not found at {model_path}.')
                return
            indices = self._select_flux_reactors()
            if not indices:
                return
            reactor_kind = self._flux_reactor_type()
            if reactor_kind is None:
                return                                    # unsupported adapter, already warned
            reactor_type, energy = reactor_kind
            observable_labels = self._flux_observables()
            if not observable_labels:
                self.logger.info('Skipping flux diagrams: no observables identified.')
                return
            fix_cantera(model_path=model_path)          # fix before loading (generate_flux expects fixed)
            model = ct.Solution(model_path)
            base_map, ambiguous, full_names = self._cantera_name_map(model)
            observables = [name for name in
                           (self._resolve_species_name(o, base_map, ambiguous, full_names)
                            for o in observable_labels) if name is not None]
            if not observables:
                self.logger.warning(f'Skipping flux diagrams: none of the observables '
                                    f'{observable_labels} map to cantera species.')
                return
            draw_images = self.t3['options']['flux_diagrams_with_images']
            species_dict_path = self.paths['species dict'] if draw_images else None
            # Use a per-reactor subfolder whenever the user explicitly selected reactor(s) or when
            # more than one reactor is drawn; the generic folder is reserved for the default case
            # (no explicit selection -> the single first reactor), preserving reactor identity.
            explicit = self.t3['options']['flux_diagram_reactors'] is not None
            for idx in indices:
                folder = self.paths['flux diagrams'] if (not explicit and len(indices) == 1) else \
                    os.path.join(self.paths['flux diagrams'], f'reactor_{idx + 1}')
                try:
                    conditions = self._flux_conditions_from_reactor(
                        self.rmg['reactors'][idx], base_map, ambiguous, full_names,
                        reactor_type, energy)
                    if conditions is None:
                        continue
                    generate_flux(model_path=model_path, folder_path=folder,
                                  observables=observables,
                                  draw_molecule_images=draw_images,
                                  species_dictionary_path=species_dict_path,
                                  logger=self.logger, fix_cantera_model=False,
                                  iteration_folder=self.paths['iteration'],
                                  **conditions)
                except Exception as e:
                    self.logger.warning(f'Could not generate flux diagram for reactor {idx + 1} '
                                        f'(target folder {folder}): {e.__class__.__name__}: {e}')
                    self.logger.debug(traceback.format_exc())
        except Exception as e:
            self.logger.warning(f'Flux-diagram generation failed: {e.__class__.__name__}: {e}')
            self.logger.debug(traceback.format_exc())

    def dump_sa_coefficients(self,
                             second_try: dict | None = None,
                             no_coefficients: str | None = None,
                             ):
        """
        Save the SA coefficients dictionary to a YAML file for user evaluation
        and future restart support. The file is adapter-agnostic and stores both
        kinetics and thermo SA data in a unified format.

        Metadata is written first so it appears at the top of the file,
        followed by the SA data (time, kinetics, thermo).

        Args:
            second_try (dict, optional): The tolerances of a second try, for the metadata.
            no_coefficients (str, optional): Why T3 has no coefficients. The file then has the metadata alone.
        """
        if self.sa_dict is None and no_coefficients is None:
            return
        sa_path = self.paths['SA coefficients']
        os.makedirs(os.path.dirname(sa_path), exist_ok=True)
        metadata = {
            'adapter': self.t3['sensitivity']['adapter'],
            'iteration': self.iteration,
            'observables': list(self.sa_observables) if no_coefficients is not None
            else list({obs for cond in self.sa_dict.get('kinetics', []) for obs in cond}),
        }
        if second_try is not None:
            metadata['looser_run'] = second_try
        if no_coefficients is not None:
            metadata['no_coefficients'] = no_coefficients
            save_yaml_file_ordered(path=sa_path, content={'metadata': metadata})
            return
        content = sa_dict_to_yaml(self.sa_dict, metadata=metadata)
        save_yaml_file_ordered(path=sa_path, content=content, top_keys=['metadata'])
        self.logger.info(f'SA coefficients saved to {sa_path}')

    def load_sa_coefficients(self):
        """
        Load SA coefficients from the YAML file written by ``dump_sa_coefficients``.
        Intended for restart support. If the file says that the iteration has no coefficients, ``self.sa_dict`` is
        ``None``.
        """
        sa_path = self.paths['SA coefficients']
        if not os.path.isfile(sa_path):
            return
        raw = read_yaml_file(path=sa_path)
        if raw is not None:
            self.sa_dict = sa_dict_from_yaml(raw)
            self.logger.info(f'SA coefficients loaded from {sa_path}' if self.sa_dict is not None
                             else f'There are no SA coefficients in {sa_path}: {raw["metadata"]["no_coefficients"]}')

    def dump_species_and_reactions(self):
        """
        Dump self.species and self.reactions in case T3 needs to be restarted.
        """
        species, reactions = dict(), dict()
        for key, species_obj in self.species.items():
            species[key] = species_obj.as_dict()
        save_yaml_file(path=os.path.join(self.project_directory, 'species.yml'), content=species)

        for key, reaction_obj in self.reactions.items():
            reactions[key] = reaction_obj.as_dict()
        save_yaml_file(path=os.path.join(self.project_directory, 'reactions.yml'), content=reactions)

    def load_species_and_reactions(self):
        """
        Load the dumped species and reactions dictionaries into self.species and self.reactions, respectively.
        Resurrect the Species and Reaction objects.
        """
        if os.path.isfile(os.path.join(self.project_directory, 'species.yml')):
            species = read_yaml_file(path=os.path.join(self.project_directory, 'species.yml'))
            for key, spc_dict in species.items():
                self.species[key] = T3Species.from_dict(spc_dict)
        if os.path.isfile(os.path.join(self.project_directory, 'reactions.yml')):
            reactions = read_yaml_file(path=os.path.join(self.project_directory, 'reactions.yml'))
            for key, rxn_dict in reactions.items():
                self.reactions[key] = T3Reaction.from_dict(rxn_dict, species_list=list(self.species.values()))

    def add_library_to_rmg_run(self,
                               library_name: str,
                               library_type: str,
                               ) -> None:
        """
        Add a T3-generated library to the RMG run.

        Args:
            library_name (str): The library name.
            library_type (str): The library type, either 'thermo' or 'kinetics'.
        """
        library_type = 'thermo_libraries' if library_type == 'thermo' else 'kinetics_libraries'
        exists_function = os.path.isfile if library_type == 'thermo_libraries' else os.path.isdir
        if library_name not in self.rmg['database'][library_type] and exists_function(library_name):
            self.rmg['database'][library_type] = [library_name] + self.rmg['database'][library_type]
        elif library_name in self.rmg['database'][library_type] and not exists_function(library_name):
            self.rmg['database'][library_type].pop(self.rmg['database'][library_type].index(library_name))

    def _max_t3_walltime_delta(self) -> datetime.timedelta | None:
        """
        Parse ``max_T3_walltime`` ('DD:HH:MM:SS') into a timedelta.

        Returns:
            Optional[datetime.timedelta]: The T3 wall-time budget, or ``None`` if no budget is set.
        """
        max_walltime = self.t3['options'].get('max_T3_walltime')
        if max_walltime is None:
            return None
        splits = max_walltime.split(':')  # 01:00:00:00
        return datetime.timedelta(days=int(splits[0]),
                                  hours=int(splits[1]),
                                  minutes=int(splits[2]),
                                  seconds=int(splits[3]),
                                  )

    def _remaining_max_t3_walltime_s(self) -> float | None:
        """
        The time left of ``max_T3_walltime``, counted from ``self.t0``.

        Returns:
            Optional[float]: The remaining budget in seconds (zero or negative once it is spent),
                             or ``None`` if no budget is set.
        """
        max_delta = self._max_t3_walltime_delta()
        if max_delta is None:
            return None
        return (max_delta - time_lapse(self.t0)).total_seconds()

    def check_overtime(self) -> bool:
        """
        Check that the timer hasn't run out.

        Returns:
            bool: Whether T3 is running over time.
        """
        max_delta = self._max_t3_walltime_delta()
        return max_delta is not None and time_lapse(self.t0) > max_delta

    def cleanup(self):
        """
        Clean the working directory other than the input and submit files and the log archive folder.
        """
        for root, dirs, files in os.walk(self.project_directory, topdown=True):
            for file_ in files:
                if 'input' not in file_ and 'submit' not in file_:
                    os.remove(os.path.join(root, file_))
            for folder in dirs:
                if folder != 'log_archive':
                    shutil.rmtree(os.path.join(root, folder), ignore_errors=True)


def _tail_lines(path: str, n: int = 500) -> list[str]:
    """
    Return the last ``n`` lines of ``path`` in reverse order (newest first),
    streaming the file so it never has to be fully loaded.

    Args:
        path (str): Path to the file (assumed to exist).
        n (int): Max number of trailing lines to keep.

    Returns:
        List[str]: Up to ``n`` lines, reversed (most recent first).
    """
    with open(path) as f:
        last = deque(f, maxlen=n)
    return list(reversed(last))


def get_reaction_by_index(index: int,
                          reactions: list,
                          ) -> T3Reaction | None:
    """
    Get a reaction from a list of reactions by its index.

    Args:
        index (int): The reaction index attribute, 0-indexed.
        reactions (list): Entries are RMG Reaction objects.

    Returns:
        Optional[T3Reaction]: The corresponding reaction from the reaction list.
                            Returns ``None`` if no reaction was found.
    """
    for reaction in reactions:
        if reaction.index == index:
            return reaction
    return None


def legalize_species_label(species: T3Species,
                           return_label: bool = False,
                           check_arc_label: bool = True,
                           ) -> str | None:
    """
    ARC uses the species label as the folder name on the server and the local machine.
    Make sure a label is legal, correct it if it's not.

    Args:
        species (T3Species): A species object.
        return_label (bool, optional): Whether to return the new label.
        check_arc_label (bool, optional): Whether to also check the label with ARC.

    Returns:
        str: The legalized species label.
    """
    for char in species.label:
        if char not in VALID_CHARS:
            species.label = species.mol.get_formula()
            break
    else:
        if species.label[:2] == 'S(' and species.label[-1] == ')' \
                and all([char.isdigit() for char in species.label[2:-1]]):
            species.label = species.mol.get_formula()
    if check_arc_label:
        species.label = check_label(species.label, verbose=False)[0]
    if return_label:
        return species.label
    return None


def get_species_label_by_structure(adj: str,
                                   species_list: list,
                                   ) -> str | None:
    """
    Get a species from a list of species by its structure (adjacency list).

    Args:
        adj (str): The species adjacency list.
        species_list (list): Entries are RMG Species objects.

    Returns:
        Union[str, None]: The corresponding species label attribute from the species_list.
                          Returns ``None`` if no species was found.
    """
    try:
        new_spc = T3Species(adjlist=adj)
    except Exception:
        return None
    for spc in species_list:
        try:
            if spc.mol is not None and new_spc.mol is not None and spc.mol.is_isomorphic(new_spc.mol):
                return spc.label
        except Exception:
            continue
    return None


def get_species_with_qm_label(species: T3Species,
                              key: int,
                              ) -> T3Species:
    """
    Get a copy of the species with an updated QM label.
    This also adds the species to self.species if it's not already there.

    Args:
         species (T3Species): The species to consider.
         key (int): The respective species key, if exists.

    Returns:
        T3Species: A copy of the original species with a formatted QM species label.

    Todo:
        Add tests.
    """
    qm_species = species.copy()
    legalize_species_label(species=qm_species)
    qm_species.label = f's{key}_{qm_species.label}'

    return qm_species


def auto_complete_rmg_libraries(database: dict) -> dict:
    """
    Update the RMG libraries using auto-completion.

    Args:
        database (dict): The RMG libraries dictionary.

    Returns:
        dict: The updated RMG libraries dictionary.
    """
    database['thermo_libraries'] = database['thermo_libraries'] or list()
    database['kinetics_libraries'] = database['kinetics_libraries'] or list()
    database['seed_mechanisms'] = database['seed_mechanisms'] or list()
    if database['chemistry_sets'] is not None:
        libraries_dict = read_yaml_file(path=os.path.join(DATA_BASE_PATH, 'libraries.yml'))
        low_credence = database['use_low_credence_libraries']
        for chemistry_set in database['chemistry_sets']:
            if chemistry_set not in libraries_dict:
                raise ValueError(f"Chemistry set '{chemistry_set}' not found in the libraries.yml file.")
            for key, libraries in zip(['thermo', 'kinetics'], [database['thermo_libraries'], database['kinetics_libraries']]):
                low_credence_libraries = list()
                if key in libraries_dict[chemistry_set]:
                    for entry in libraries_dict[chemistry_set][key]:
                        if isinstance(entry, str) and entry not in libraries:
                            libraries.append(entry)
                        elif isinstance(entry, dict):
                            if 'credence' in entry and entry['credence'] != 'low' and entry['name'] not in libraries:
                                libraries.append(entry['name'])
                            if 'credence' in entry and entry['credence'] == 'low' and low_credence and entry['name'] not in libraries:
                                low_credence_libraries.append(entry['name'])
                            if 'seed' in entry and entry['seed'] and entry['name'] not in libraries \
                                    and entry['name'] not in database['seed_mechanisms']:
                                database['seed_mechanisms'].append(entry['name'])
                            if 'seed' in entry and not entry['seed'] and entry['name'] not in libraries:
                                libraries.append(entry['name'])
                libraries.extend(low_credence_libraries)
    del database['chemistry_sets']
    del database['use_low_credence_libraries']
    return database
