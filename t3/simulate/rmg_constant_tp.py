"""
T3's RMG Simulator Adapter module
Used to run mechanism analysis with RMG via subprocess execution.
"""

import datetime
import os
import numpy as np
from typing import TYPE_CHECKING

from arc.common import read_yaml_file

from t3.common import SA_ATOL_RMG, time_lapse
from t3.simulate.adapter import SimulateAdapter
from t3.simulate.factory import register_simulate_adapter
from t3.runners.rmg_runner import run_rmg_sa_incore
from t3.utils.writer import write_rmg_input_file

if TYPE_CHECKING:
    from t3.logger import Logger


class RMGConstantTP(SimulateAdapter):
    """
    RMGConstantTP is an adapter for the abstract class SimulateAdapter that simulates mechanisms in a homogenous,
    isothermal, isobaric batch reactor under ideal gas or ideal liquid conditions.

    Args:
        t3 (dict): The T3.t3 attribute, which is a dictionary containing the t3 block from the input yaml or API.
        rmg (dict): The T3.rmg attribute, which is a dictionary containing the rmg block from the input yaml or API.
        paths (dict): The T3.paths attribute, which is a dictionary containing relevant paths.
        logger (Logger): Instance of T3's Logger class.
        atol (float): The absolute tolerance used when integrating.
        rtol (float): The relative tolerance used when integrating.
        observable_list (Optional[list]): Species used for SA. Entries are species labels as strings. Example: ['OH']
        sa_atol (float, optional): The absolute tolerance used when performing sensitivity analysis.
        sa_rtol (float, optional): The relative tolerance used when performing sensitivity analysis.
        global_observables (Optional[List[str]]): List of global observables ['IDT', 'ESR', 'SL'] used by Cantera adapters.
    """

    default_sa_atol = SA_ATOL_RMG  # Not measured. The RMG input file gets it from write_rmg_input_file().

    def __init__(self,
                 t3: dict,
                 rmg: dict,
                 paths: dict,
                 logger: 'Logger',
                 atol: float = 1e-16,
                 rtol: float = 1e-8,
                 observable_list: list | None = None,
                 sa_atol: float | None = None,
                 sa_rtol: float = 1e-4,
                 global_observables: list[str] | None = None,
                 ):

        self.t3 = t3
        self.rmg = rmg
        self.paths = paths
        self.logger = logger
        self.observable_list = observable_list or list()
        self.atol = atol
        self.rtol = rtol
        self.sa_atol = self.resolve_sa_atol(sa_atol)
        self.sa_rtol = sa_rtol
        self.global_observables = global_observables

        self.rmg_input_file = None
        self.sa_output_file = None

        self.set_up()

    def set_up(self):
        """
        Prepare directories and input files.
        """
        if len(self.observable_list):
            self.rmg_input_file = self.paths['SA input']
            self.sa_output_file = os.path.join(self.paths['SA'], 'sa_output.yml')
            if not os.path.isdir(self.paths['SA']):
                os.mkdir(self.paths['SA'])
            # Clean up old files
            if os.path.isfile(self.paths['SA input']):
                os.remove(self.paths['SA input'])
            if os.path.isfile(self.sa_output_file):
                os.remove(self.sa_output_file)
        else:
            self.rmg_input_file = self.paths['RMG input']
            self.sa_output_file = None

        # 1. Generate Reactors
        rmg_config = self.generate_rmg_reactors_for_simulation()

        num_conditions = len(rmg_config['reactors'])
        if self.observable_list:
            self.logger.info(f'Running a simulation with SA using RMGConstantTP for {num_conditions} conditions, '
                             f'sensitivity atol = {self.sa_atol:g}...')
        else:
            self.logger.info('Running a simulation using RMGConstantTP...')

        # 2. Add the sensitivity settings to the reactors. The RMG input file does not get them from here:
        # the observables and the threshold go to RMG by the call in simulate().
        if self.observable_list:
            for reactor in rmg_config['reactors']:
                reactor['sensitivity'] = self.observable_list
                reactor['sensitivityThreshold'] = self.t3['sensitivity']['SA_threshold']

        # 3. Write the RMG input file
        write_rmg_input_file(
            rmg=rmg_config,
            t3=self.t3,
            iteration=1,
            path=self.rmg_input_file,
            walltime=self.t3['options']['max_RMG_walltime'],
        )

    def simulate(self):
        """
        Simulates the model using the RMG constant T and P simulator adapter via a subprocess.
        """
        tic = datetime.datetime.now()

        if self.observable_list:
            self.logger.info(f'Running RMG SA subprocess for observables: {self.observable_list}...')

            success, error_msg = run_rmg_sa_incore(
                rmg_input_file_path=self.rmg_input_file,
                chemkin_file_path=self.paths['chem annotated'],
                species_dict_path=self.paths['species dict'],
                output_path=self.sa_output_file,
                observables=self.observable_list,
                threshold=self.t3['sensitivity']['SA_threshold']
            )

            if not success:
                self.logger.error(f"RMG SA subprocess failed.\nDetails: {error_msg}")
            else:
                self.logger.info("RMG SA subprocess completed successfully.")
        else:
            self.logger.info('No observables listed, skipping SA subprocess.')

        self.logger.info(f'Simulation via RMG completed, execution time: {time_lapse(tic)}')

    def get_sa_coefficients(self) -> dict | None:
        """
        Obtain the SA coefficients by parsing the YAML generated by the script.

        Returns:
            dict | None: The keys are 'time', 'kinetics', and 'thermo', each value is a list with one entry
                         per simulated condition, in the order of the reactors in the RMG input file.

        Raises:
            ValueError: If the file has no conditions, as in older T3 versions.
        """
        if not self.sa_output_file or not os.path.isfile(self.sa_output_file):
            self.logger.error("Could not find the SA output YAML file.")
            return None

        raw_sa_dict = read_yaml_file(self.sa_output_file)

        if not raw_sa_dict:
            return None
        if 'conditions' not in raw_sa_dict:
            raise ValueError(f'The SA output file {self.sa_output_file} was written by an older T3 version that did not '
                             f'keep the conditions apart. Please run the sensitivity analysis again.')

        sa_dict = {'time': list(), 'kinetics': list(), 'thermo': list()}
        for condition in raw_sa_dict['conditions']:
            sa_dict['time'].append(np.array(condition['time']))
            # The reaction number is already the place of the reaction in the Chemkin file, from 1.
            sa_dict['kinetics'].append({obs_label: {rxn_number: np.array(values)
                                                    for rxn_number, values in param_dict.items()}
                                        for obs_label, param_dict in condition['kinetics'].items()})
            sa_dict['thermo'].append({obs_label: {spc_label: np.array(values)
                                                  for spc_label, values in param_dict.items()}
                                      for obs_label, param_dict in condition['thermo'].items()})
        return sa_dict

    def get_idt_by_T(self) -> dict:
        return {'idt': list(), 'idt_index': list()}

    def generate_rmg_reactors_for_simulation(self) -> dict:
        """
        Turn all RMG ranged reactors into individual reactors, see :meth:`expand_reactors`. An input without a range and
        without a list of points is returned as it is.
        """
        ranged = any(isinstance(spc['concentration'], (list, tuple)) for spc in self.rmg['species']) \
            or any(isinstance(reactor.get(key), list) for reactor in self.rmg['reactors'] for key in ('T', 'P', 'V')) \
            or any((self.t3.get('sensitivity') or dict()).get(key) for key in ('T_list', 'P_list'))
        return {**self.rmg, 'reactors': self.expand_reactors()} if ranged else self.rmg


register_simulate_adapter("RMGConstantTP", RMGConstantTP)
