"""
t3 utils flux module
"""


import os

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np
import pydot

from arc.molecule.draw import MoleculeDrawer

from t3.utils.cantera_network import check_residence_time, check_run_moves, load_model, steady_state_samples
from t3.utils.fix_cantera import fix_cantera
from t3.utils.libraries import load_rmg_species_dictionary_file


def generate_flux(model_path: str,
                  folder_path: str,
                  observables: list[str],
                  times: list[float],
                  composition: dict[str, float],
                  T: float,
                  P: float,
                  V: float | None = 100,
                  reactor_type: str = 'JSR',
                  energy: bool = False,
                  a_tol: float = 1e-16,
                  r_tol: float = 1e-10,
                  explore_tol: float = 0.95,
                  dead_end_tol: float = 0.10,
                  generate_separate_diagrams_per_observable: bool = False,
                  report_flux_ratio: bool = True,
                  report_actual_flux: bool = False,
                  display_concentrations: bool = True,
                  display_r_n_p: bool = True,
                  scaling: float | None = None,
                  fix_cantera_model: bool = True,
                  allowed_nodes: list[str] | None = None,
                  max_chemical_generations: int | None = None,
                  surface_names: list[str] | None = None,
                  n_cells: int = 100,
                  draw_molecule_images: bool = True,
                  species_dictionary_path: str | None = None,
                  logger=None,
                  iteration_folder: str | None = None,
                  ):
    """
    Generate a flux diagram for a given model and composition.
    The flux diagram is generated for a specific time using the given reactor type.

    Args:
        model_path (str): The path to the cantera YAML model file.
        folder_path (str): The path to the folder in which to save the flux diagrams and accompanied data.
        observables (List[str]): The species to generate ROP diagrams for.
        times (List[float]): The times to generate flux diagrams for, in seconds.
                             For a JSR, these times represent residence times.
        composition (Dict[str, float]): The composition of the mixture. Keys are species labels as appears in the model,
                                        values are mole fractions.
        T (float): The temperature of the mixture, in Kelvin.
        P (float): The pressure of the mixture, in bar.
        V (Optional[float], optional): The reactor volume in cm^3, if relevant.
                                       Required for 'JSR' and 'PFR'; for a 'PFR' the reactor
                                       length is computed as V / A.
        reactor_type (str, optional): The reactor type. Supported reactor types are:
                                      'JSR': Jet stirred reactor, which is a CSTR with constant T/P/V
                                      'BatchP': An ideal gas constant pressure and constant volume batch reactor
        energy (bool, optional): Whether to turn energy equations on (False means adiabatic conditions).
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.
        explore_tol (float, optional): The minimal flux to capture of each species consumption pathway.
        dead_end_tol (float, optional): A flux exploration termination criterion.
                                        Don't explore further consumption is lower than this tolerance
                                        times the net rate of production.
        generate_separate_diagrams_per_observable (bool, optional): Whether to generate a separate flux diagram for each observable.
        report_flux_ratio (bool, optional): Whether to display the flux ratio.
        report_actual_flux (bool, optional): Whether to report the actual flux values rather than the relative flux.
        display_concentrations (bool, optional): Whether to display the concentrations.
        display_r_n_p (bool, optional): Whether to display the other reactants and products on each arrow.
        scaling (Optional[float], optional): The scaling of the final image, 100 means no scaling.
        fix_cantera_model (bool, optional): Whether to fix the Cantera model before running the simulation.
        allowed_nodes (Optional[List[str]], optional): A list of nodes to consider.
                                                       any node outside this list will not appear in the flux diagram.
        max_chemical_generations (Optional[int], optional): The maximal number of chemical generations to consider.
        surface_names (Optional[List[str]], optional): List of surface names to consider.
        n_cells (int, optional): The number of discrete CSTRs to simulate the PFR. Default: 100.
        draw_molecule_images (bool, optional): Whether to render species as molecule images instead of text labels.
        species_dictionary_path (Optional[str], optional): Path to an RMG species_dictionary.txt used to render images.
        logger: Optional logger with ``.info`` and ``.warning``; warnings about images fall back to ``print``.
        iteration_folder (Optional[str], optional): The folder of the iteration, for the file on the jumps in the thermo.

    Structures:
        profiles: {<time in s>: {'P': <pressure in bar>,
                                 'T': <temperature in K>,
                                 'X': {<species label>: <mole fraction>},
                                 'ROPs': {<species label>: {<reaction string>: <ROP>}}},
                   <time in s>: {...},
                  }
    """
    if not os.path.isdir(folder_path):
        os.makedirs(folder_path)
    if fix_cantera_model:
        fix_cantera(model_path=model_path)
    profiles = get_profiles_from_simulation(model_path=model_path,
                                            reactor_type=reactor_type,
                                            times=times,
                                            composition=composition,
                                            T=T,
                                            P=P,
                                            V=V,
                                            surface_names=surface_names,
                                            n_cells=n_cells,
                                            a_tol=a_tol,
                                            r_tol=r_tol,
                                            energy=energy,
                                            logger=logger,
                                            iteration_folder=iteration_folder,
                                            )

    generate_top_rop_bar_figs(profiles=profiles, observables=observables, folder_path=folder_path)

    image_map = None
    if draw_molecule_images and species_dictionary_path:
        image_map = render_species_images(species_dictionary_path=species_dictionary_path,
                                          folder_path=folder_path, logger=logger)

    folder_path = os.path.join(folder_path, 'flux_diagrams')
    if generate_separate_diagrams_per_observable:
        for observable in observables:
            folder_path_observable = os.path.join(folder_path, observable)
            if not os.path.isdir(folder_path_observable):
                os.makedirs(folder_path_observable)
            generate_flux_diagrams(profiles=profiles,
                                   observables=[observable],
                                   folder_path=folder_path_observable,
                                   reactor_type=reactor_type,
                                   explore_tol=explore_tol,
                                   dead_end_tol=dead_end_tol,
                                   display_concentrations=display_concentrations,
                                   report_flux_ratio=report_flux_ratio,
                                   report_actual_flux=report_actual_flux,
                                   display_r_n_p=display_r_n_p,
                                   scaling=scaling,
                                   allowed_nodes=allowed_nodes,
                                   max_chemical_generations=max_chemical_generations,
                                   image_map=image_map,
                                   logger=logger,
                                   )
    else:
        generate_flux_diagrams(profiles=profiles,
                               observables=observables,
                               folder_path=folder_path,
                               reactor_type=reactor_type,
                               explore_tol=explore_tol,
                               dead_end_tol=dead_end_tol,
                               display_concentrations=display_concentrations,
                               report_flux_ratio=report_flux_ratio,
                               report_actual_flux=report_actual_flux,
                               display_r_n_p=display_r_n_p,
                               scaling=scaling,
                               allowed_nodes=allowed_nodes,
                               max_chemical_generations=max_chemical_generations,
                               image_map=image_map,
                               logger=logger,
                               )


def get_profiles_from_simulation(model_path: str,
                                 reactor_type: str,
                                 times: list[float],
                                 composition: dict[str, float],
                                 T: float,
                                 P: float,
                                 V: float | None = 100,
                                 surface_names: list[str] | None = None,
                                 n_cells: int = 100,
                                 a_tol: float = 1e-16,
                                 r_tol: float = 1e-10,
                                 energy: bool = False,
                                 logger=None,
                                 iteration_folder: str | None = None,
                                 ) -> dict:
    """
    Get the profiles of the simulation.

    Args:
        model_path (str): The path to the cantera YAML model file.
        times (List[float]): The times to generate flux diagrams for, in seconds.
                             For a JSR, these times represent residence times.
        composition (Dict[str, float]): The composition of the mixture. Keys are species labels as appears in the model,
                                        values are mole fractions.
        T (float): The temperature of the mixture, in Kelvin.
        P (float): The pressure of the mixture, in bar.
        V (Optional[float], optional): The reactor volume in cm^3, if relevant.
        surface_names (Optional[List[str]], optional): List of surface names to consider.
                                                       Pass an empty list if there are no surfaces.
        n_cells (int, optional): The number of discrete CSTRs to simulate the PFR.
        reactor_type (str, optional): The reactor type. Supported reactor types are:
                                      'JSR': Jet stirred reactor, which is a CSTR with constant T/P/V
                                      'BatchP': An ideal gas constant pressure and constant volume batch reactor
                                      'PFR': Plug flow reactor, which is a series of CSTRs with constant T/P/V
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.
        energy (bool, optional): Whether to turn energy equations on (False means adiabatic conditions).
        logger: Optional logger with ``.info`` and ``.warning``.
        iteration_folder (Optional[str], optional): The folder of the iteration, for the file on the jumps in the thermo.

    Returns:
        dict: The profiles of the simulation.
    """
    gas = load_model(model_path, report=True, iteration_folder=iteration_folder, logger=logger)
    mark_rxn_duplicity_correctly(gas)
    if reactor_type == 'BatchP':
        profiles = run_batch_p(gas=gas,
                               times=times,
                               composition=composition,
                               T=T,
                               P=P,
                               energy=energy,
                               max_steps=1e5,
                               a_tol=a_tol,
                               r_tol=r_tol,
                               )
    elif reactor_type == 'JSR':
        profiles = run_jsr(gas=gas,
                           times=times,
                           composition=composition,
                           T=T,
                           P=P,
                           V=V,
                           a_tol=a_tol,
                           r_tol=r_tol,
                           )
    elif reactor_type == 'PFR':
        if V is None:
            raise ValueError("A 'PFR' requires a reactor volume, got V=None")
        if not isinstance(n_cells, int) or n_cells < 1:
            raise ValueError(f"A 'PFR' requires a positive integer number of cells, got {n_cells}")
        profiles = run_pfr(model_path=model_path,
                           times=times,
                           composition=composition,
                           T=T,
                           P=P,
                           length=V * 1e-6 / 1.0,
                           area=1.0,  # m^2
                           n_cells=n_cells,
                           surface_names=surface_names,
                           a_tol=a_tol,
                           r_tol=r_tol,
                           )
    else:
        raise NotImplementedError(f'Reactor type {reactor_type} is not yet supported')
    return profiles


def get_rxn_stoichiometry(gas: ct.Solution) -> dict[str, list[float]]:
    """
    Get the stoichiometry of each species in all reactions in the model.

    Args:
        gas (ct.Solution): The cantera Solution object.

    Returns:
        Dict[str, List[float]]: Keys are species labels, values are stoichiometry coefficients per reaction in the model.
    """
    stoichiometry = {spc.name: list() for spc in gas.species()}
    for spc in gas.species():
        for i, rxn in enumerate(gas.reactions()):
            nu = rxn.products.get(spc.name, 0) - rxn.reactants.get(spc.name, 0)
            stoichiometry[spc.name].append(nu)
    return stoichiometry


def mark_rxn_duplicity_correctly(gas: ct.Solution):
    """
    Mark duplicate reactions correctly in the cantera Solution object.

    Args:
        gas (ct.Solution): The cantera Solution object.
    """
    rxn_equations = [r.equation for r in gas.reactions()]
    for rxn in gas.reactions():
        if rxn_equations.count(rxn.equation) > 1:
            rxn.duplicate = True


def set_pfr(gas: ct.Solution,
            model_path: str,
            length: float,
            area: float,
            n_cells: int,
            composition: dict[str, float],
            T: float,
            P: float,
            flow_rate: float,
            surfaces: list[ct.Interface],
            a_tol: float = 1e-16,
            r_tol: float = 1e-10,
            ) -> tuple[ct.ReactorNet, list[ct.IdealGasReactor]]:
    """
    Set up a plug flow reactor (PFR) using a series of CSTRs.

    Args:
        gas (ct.Solution): The Cantera Solution object.
        model_path (str): The path to the cantera YAML model file.
        length (float): Length of the reactor in meters.
        area (float): Cross-sectional area in m^2.
        n_cells (int): Number of discrete CSTRs to simulate the PFR.
        composition (Dict[str, float]): Inlet composition.
        T (float): Inlet temperature in K.
        P (float): Inlet pressure in bar.
        flow_rate (float): Mass flow rate in kg/s.
        surfaces (List[ct.Interface]): List of surface names to consider.
                                       Pass an empty list if there are no surfaces.
        a_tol (float): Absolute tolerance.
        r_tol (float): Relative tolerance.

    Returns:
        Tuple[ct.ReactorNet, List[ct.IdealGasReactor]]:
            - The reactor network
            - List of reactors representing the PFR
    """
    gas.TPX = T, P * 1e5, composition
    inlet = ct.Reservoir(gas, clone=False)
    outlet = ct.Reservoir(gas, clone=False)
    total_volume = length * area
    cell_volume = total_volume / n_cells
    reactors = list()
    upstream = inlet

    for _ in range(n_cells):
        gas_cell = load_model(model_path)
        gas_cell.TPX = gas.TPX
        reactor = ct.IdealGasReactor(gas_cell, energy="off", volume=cell_volume, clone=False)
        mfc = ct.MassFlowController(upstream, reactor, mdot=flow_rate)
        for surface in surfaces:
            surface_instance = ct.Interface(model_path, name=surface.name, phases=[gas_cell])
            ct.ReactorSurface(surface_instance, reactor)
        reactors.append(reactor)
        upstream = reactor

    # Last reactor connects to outlet reservoir
    ct.PressureController(upstream=reactors[-1], downstream=outlet, primary=mfc)
    network = ct.ReactorNet(reactors)
    network.atol = a_tol
    network.rtol = r_tol
    return network, reactors


def set_jsr(gas: ct.Solution,
            time: float,
            composition: dict[str, float],
            T: float,
            P: float,
            V: float = 100,
            a_tol: float = 1e-16,
            r_tol: float = 1e-10,
            ) -> tuple[ct.ReactorNet, ct.IdealGasReactor]:
    """
    Define a jet stirred reactor.

    Args:
        gas (ct.Solution): The cantera Solution object.
        time (float): The residence time in s.
        composition (Dict[str, float]): The composition of the mixture.
        T (float): The temperature in K.
        P (float): The pressure in Pa.
        V (float): The reactor volume in cm^3.
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.

    Returns:
        Tuple[ct.ReactorNet, ct.IdealGasReactor]:
            - The reactor network (consisting of the JSR)
            - The JSR
    """
    gas.TPX = T, P * 1e5, composition
    inlet = ct.Reservoir(gas, clone=False)
    exhaust = ct.Reservoir(gas, clone=False)
    stirred_reactor = ct.IdealGasReactor(gas, energy="off", volume=V * 1e-6, clone=False)
    mfc = ct.MassFlowController(
        upstream=inlet,
        downstream=stirred_reactor,
        mdot=stirred_reactor.mass / time,
    )
    pr = ct.PressureController(
        upstream=stirred_reactor,
        downstream=exhaust,
        primary=mfc,
    )
    pr.pressure_coeff = 0.01
    network = ct.ReactorNet([stirred_reactor])
    network.atol = a_tol
    network.rtol = r_tol
    return network, stirred_reactor


def set_batch_p(gas: ct.Solution,
                composition: dict[str, float],
                T: float,
                P: float,
                energy: bool,
                a_tol: float = 1e-16,
                r_tol: float = 1e-10,
                ) -> tuple[ct.ReactorNet, ct.IdealGasConstPressureReactor]:
    """
    Define a batch reactor with constant pressure and constant volume.

    Args:
        gas (ct.Solution): The cantera Solution object.
        composition (Dict[str, float]): The composition of the mixture.
        T (float): The temperature in K.
        P (float): The pressure in bar.
        energy (bool): Whether to turn energy equations on (False means adiabatic conditions).
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.

    Returns:
        Tuple[ct.ReactorNet, ct.IdealGasConstPressureReactor]:
            - The reactor network (consisting of the batch reactor)
            - The batch reactor
    """
    gas.TPX = T, P * 1e5, composition
    reactor = ct.IdealGasConstPressureReactor(gas, energy="on" if energy else "off", clone=False)
    network = ct.ReactorNet([reactor])
    network.atol = a_tol
    network.rtol = r_tol
    return network, reactor


def closest_bigger_number(array: list[float],
                          target: float,
                          ) -> tuple[float | None, int | None]:
    """
    Find the min number in an array that is greater than the target number.

    Args:
        array (List[float]): List of numbers to search through.
        target (float): The target number.
    Returns:
        Tuple[num[float], i[int]]: A tuple containing the min bigger number (num) and its index (i) in the original
        array. If no number greater than the target is found, both elements in the tuple will be None.
    """
    candidates = [(num, i) for i, num in enumerate(array) if num > target]
    if candidates:
        num, i = min(candidates, key=lambda x: x[0])
        return num, i
    else:
        return None, None


def run_pfr(model_path: str,
            times: list[float],
            composition: dict[str, float],
            T: float,
            P: float,
            length: float,
            area: float,
            n_cells: int = 100,
            surface_names: list[str] | None = None,
            a_tol: float = 1e-16,
            r_tol: float = 1e-10,
            ) -> dict[float, dict]:
    """
    Run a PFR simulation using a series of CSTRs with constant T, P.

    Args:
        model_path (str): The path to the cantera YAML model file.
        times (List[float]): List of residence times to run (s).
        composition (Dict[str, float]): Inlet composition.
        T (float): Temperature in K.
        P (float): Pressure in bar.
        length (float): Reactor length in meters.
        area (float): Reactor cross-sectional area in m^2.
        n_cells (int): Number of CSTRs to discretize the PFR.
        surface_names (Optional[List[str]]): List of surface names to consider.
        a_tol (float): Absolute tolerance.
        r_tol (float): Relative tolerance.

    Returns:
        dict: Outlet profiles (T, P, X, ROPs) for each residence time.
    """
    gas = load_model(model_path, name='gas')
    surfaces = list()
    if surface_names:
        surfaces = [ct.Interface(model_path, name=surface_name, phases=[gas]) for surface_name in surface_names]
    profiles = dict()
    stoichiometry = get_rxn_stoichiometry(gas)
    for tau in times:
        V_total = length * area
        gas.TPX = T, P * 1e5, composition
        rho = gas.density
        total_mass = rho * V_total
        flow_rate = total_mass / tau  # kg/s
        network, reactors = set_pfr(
            gas=gas,
            model_path=model_path,
            length=length,
            area=area,
            n_cells=n_cells,
            composition=composition,
            T=T,
            P=P,
            flow_rate=flow_rate,
            surfaces=surfaces,
            a_tol=a_tol,
            r_tol=r_tol,
        )

        network.advance(tau)
        outlet_reactor = reactors[-1]
        gas_out = outlet_reactor.thermo
        rops = {spc.name: dict() for spc in gas.species()}
        cantera_reaction_rops = gas_out.net_rates_of_progress
        for spc in gas.species():
            for i, rxn in enumerate(gas.reactions()):
                if stoichiometry[spc.name][i]:
                    if rxn.equation not in rops[spc.name]:
                        rops[spc.name][rxn.equation] = 0
                    rops[spc.name][rxn.equation] += cantera_reaction_rops[i] * stoichiometry[spc.name][i]
        if surface_names:
            for surface in surfaces:
                surface_reactions = surface.reactions()
                surface_phase = surface(surface_names.index(surface.name)).thermo
                surface_rops = surface_phase.net_rates_of_progress
                for i, rxn in enumerate(surface_reactions):
                    eqn = rxn.equation
                    for spc in gas.species():
                        coeff = rxn.products.get(spc.name, 0) - rxn.reactants.get(spc.name, 0)
                        if coeff != 0:
                            if spc.name not in rops:
                                rops[spc.name] = {}
                            if eqn not in rops[spc.name]:
                                rops[spc.name][eqn] = 0
                            rops[spc.name][eqn] += surface_rops[i] * coeff
        profile = {'T': gas_out.T,
                   'P': gas_out.P,
                   'X': {s.name: x for s, x in zip(gas_out.species(), gas_out.X)},
                   'ROPs': rops,
                   }
        profiles[tau] = profile
    return profiles


def run_jsr(gas: ct.Solution,
            times: list[float],
            composition: dict[str, float],
            T: float,
            P: float,
            V: float = 100,
            a_tol: float = 1e-16,
            r_tol: float = 1e-10,
            ) -> dict[float, dict]:
    """
    Run a JSR with constant pressure, constant temperature, and constant volume to its steady state, once per residence time.
    The steady state is the one of the JSR simulate adapter, see :func:`steady_state_samples`: in one whole residence time no
    mole fraction above 1e-9 moved by more than 1e-6 of it. The start-up is not in the profiles.

    Args:
        gas (ct.Solution): The cantera Solution object.
        times (List[float]): The residence times to generate flux diagrams for, in seconds.
        composition (Dict[str, float]): The composition of the mixture.
        T (float): The temperature in K.
        P (float): The pressure in bar.
        V (float, optional): The reactor volume in cm^3.
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.

    Returns:
        dict: The T, P, X, and ROP values at the steady state (values) of each residence time (keys).

    Raises:
        NoSteadyStateError: If the reactor has no steady state after 100 residence times.
        SolverStandsStillError: If the solver stands still, see :func:`check_run_moves`.
        ValueError: If one of the times is not a finite number above zero, or 100 times it is not finite. No reactor runs then.
    """
    for tau in times:
        check_residence_time(tau)
    profiles = dict()
    stoichiometry = get_rxn_stoichiometry(gas)
    for tau in times:
        network, reactor = set_jsr(gas=gas, time=tau, composition=composition, T=T, P=P, V=V, a_tol=a_tol, r_tol=r_tol)
        step_times = list()
        for _ in steady_state_samples(network=network, phase=gas, residence_time=tau):
            step_times.append(network.time)
            check_run_moves(step_times, gas.T, gas.P)
        rops = {spc.name: dict() for spc in gas.species()}
        cantera_reaction_rops = gas.net_rates_of_progress
        for spc in gas.species():
            for i, rxn in enumerate(gas.reactions()):
                if stoichiometry[spc.name][i]:
                    if rxn.equation not in rops[spc.name].keys():
                        rops[spc.name][rxn.equation] = 0
                    rops[spc.name][rxn.equation] += cantera_reaction_rops[i] * stoichiometry[spc.name][i]
        profiles[tau] = {'P': gas.P, 'T': gas.T, 'X': {s.name: x for s, x in zip(gas.species(), gas.X)}, 'ROPs': rops}
    return profiles


def run_batch_p(gas: ct.Solution,
                times: list[float],
                composition: dict[str, float],
                T: float,
                P: float,
                energy: bool,
                max_steps: float = 1e5,
                a_tol: float = 1e-16,
                r_tol: float = 1e-10,
                ) -> dict[float, dict]:
    """
    Run a batch reactor with constant pressure and constant volume.

    Args:
        gas (ct.Solution): The cantera Solution object.
        T (float): The temperature in K.
        P (float): The pressure in bar.
        energy (bool): Whether to turn energy equations on (False means adiabatic conditions).
        composition (Dict[str, float]): The composition of the mixture. Keys are species labels as appears in the model.
        a_tol (float, optional): The absolute tolerance for the simulation.
        r_tol (float, optional): The relative tolerance for the simulation.
        times (List[float]): The times to generate flux diagrams for, in seconds.
        max_steps (float, optional): The maximal number of steps to take.

    Returns:
        Dict[float, dict]: The T, P, X, and ROP profiles (values) at a specific time.
    """
    if any((not np.isfinite(t)) or t < 0 for t in times):
        raise ValueError(f'run_batch_p requires finite non-negative times; got {times}')
    network, reactor = set_batch_p(gas=gas, composition=composition, T=T, P=P, energy=energy, a_tol=a_tol, r_tol=r_tol)
    try:
        network.max_steps = int(max_steps)
    except (AttributeError, ct.CanteraError):
        # max_steps is an optional tuning knob; some Cantera builds don't expose it
        # as a settable attribute — fall back to the solver default and continue.
        pass
    stoichiometry = get_rxn_stoichiometry(gas)
    profiles = dict()
    for target_time in sorted(set(times)):
        # advance directly to each requested time; network.step() could overshoot the target and
        # then network.advance() to an earlier time raises "Cannot integrate backwards in time".
        network.advance(target_time)
        cantera_reaction_rops = gas.net_rates_of_progress
        rops_snapshot = {spc.name: dict() for spc in gas.species()}
        for spc in gas.species():
            for i, rxn in enumerate(gas.reactions()):
                if stoichiometry[spc.name][i]:
                    rop_contribution = cantera_reaction_rops[i] * stoichiometry[spc.name][i]
                    rops_snapshot[spc.name][rxn.equation] = (
                        rops_snapshot[spc.name].get(rxn.equation, 0.0) + rop_contribution
                    )
        profile = {'P': gas.P, 'T': gas.T, 'X': {s.name: x for s, x in zip(gas.species(), gas.X)}, 'ROPs': rops_snapshot}
        profiles[target_time] = profile
    return profiles


def get_top_rops(profiles: dict,
                 observables: list[str],
                 top_rops_to_plot: int = 10,
                 orders_of_magnitude_to_consider: int = 3,
                 ) -> dict:
    """
    Get the top ROPs for the observables.

    Args:
        profiles (dict): The T, P, X, and ROP profiles (values) at a specific time.
        observables (List[str]): The species to generate ROP diagrams for.
        top_rops_to_plot (int, optional): The number of top reaction ROPs to plot per figure.
        orders_of_magnitude_to_consider (int, optional): The number of orders of magnitude to consider for the ROPs.

    Returns:
        dict: The top ROPs for the observables.
    """
    top_rops = dict()
    for time, profile in profiles.items():
        top_rops[time] = {observable: dict() for observable in observables}
        for spc in observables:
            max_rop_value_per_rxn = {rxn: max(rops) if isinstance(rops, list) else rops for rxn, rops in profile['ROPs'][spc].items()}
            max_rop_rxns_sorted = [k for k, v in sorted(max_rop_value_per_rxn.items(), key=lambda item: abs(item[1]),
                                                        reverse=True)]
            max_rop_val = max([abs(v) for v in max_rop_value_per_rxn.values()])
            for i in range(top_rops_to_plot):
                if len(max_rop_rxns_sorted) <= i:
                    break
                if abs(profile['ROPs'][spc][max_rop_rxns_sorted[i]]) < max_rop_val / 10 ** orders_of_magnitude_to_consider:
                    continue
                top_rops[time][spc][max_rop_rxns_sorted[i]] = profile['ROPs'][spc][max_rop_rxns_sorted[i]]
    return top_rops


def generate_top_rop_bar_figs(profiles: dict,
                              observables: list[str],
                              folder_path: str,
                              ) -> None:
    """
    Generate top ROP figures for the observables.

    Args:
        profiles (dict): The T, P, X, and ROP profiles (values) at a specific time.
        observables (List[str]): The species to generate ROP diagrams for.
        folder_path (str): The path to the folder in which to save the flux diagrams and accompanied data.
    """
    base_path = os.path.join(folder_path, 'bar_ROPs')
    if not os.path.isdir(base_path):
        os.makedirs(base_path)
    top_rops = get_top_rops(profiles=profiles, observables=observables)
    for time, rop_dict in top_rops.items():
        for observable, rxn_dict in rop_dict.items():
            fig, ax = plt.subplots(figsize=(12, 8))
            ax.set_title(f'{observable} at {time} s')
            ax.set_xlabel('Reactions')
            ax.set_ylabel('ROP, mol/cm^3/s')
            ax.bar(rxn_dict.keys(), rxn_dict.values())
            ax.bar('Total ROP', sum(rxn_dict.values()))
            # Symmetric-log y-axis: ROPs span many orders of magnitude and can
            # be negative (net rates), so a plain log scale is invalid. Anchor
            # the linear-region threshold to the smallest nonzero magnitude so
            # the log region actually spans the data (the previous ``ax.barlogy``
            # was not a Matplotlib attribute and silently did nothing).
            magnitudes = [abs(v) for v in (*rxn_dict.values(), sum(rxn_dict.values())) if v]
            ax.set_yscale('symlog', linthresh=min(magnitudes) if magnitudes else 1.0)
            plt.xticks(rotation=60)
            plt.tight_layout()
            fig_path = os.path.join(base_path, f'{observable}_{time}_s.png')
            plt.savefig(fig_path, dpi=300, facecolor='w', edgecolor='w', orientation='portrait', format='png',
                        transparent=False, bbox_inches=None, pad_inches=0.1, metadata=None)
            plt.close()


def generate_flux_diagrams(profiles: dict,
                           observables: list[str],
                           folder_path: str,
                           reactor_type: str,
                           explore_tol: float = 0.95,
                           dead_end_tol: float = 0.10,
                           display_concentrations: bool = True,
                           report_flux_ratio: bool = True,
                           report_actual_flux: bool = False,
                           display_r_n_p: bool = True,
                           scaling: float | None = None,
                           allowed_nodes: list[str] | None = None,
                           max_chemical_generations: int | None = None,
                           image_map: dict[str, str] | None = None,
                           logger=None,
                           ):
    """
    Generate flux diagrams.

    Args:
        profiles (dict): The T, P, X, and ROP profiles (values) at a specific time.
        observables (List[str]): The species to start the flux diagram with.
        folder_path (str): The path to the folder in which to save the flux diagrams and accompanied data.
        reactor_type (str): The reactor type.
        explore_tol (float, optional): The minimal flux to capture of each species consumption pathway.
        dead_end_tol (float, optional): A flux exploration termination criterion.
                                        Don't explore further consumption is lower than this tolerance
                                        times the net rate of production.
        display_concentrations (bool, optional): Whether to display the concentrations.
        report_flux_ratio (bool, optional): Whether to display the flux ratio.
        report_actual_flux (bool, optional): Whether to report the actual flux values rather than the relative flux.
        display_r_n_p (bool, optional): Whether to display the other reactants and products on each arrow.
        scaling (Optional[float], optional): The scaling of the final image.
        allowed_nodes (Optional[List[str]], optional): A list of nodes to consider.
                                                       any node outside this list will not appear in the flux diagram.
        max_chemical_generations (Optional[int], optional): The maximal number of chemical generations to consider.

    Structures:
        graph: {<species1>: {'rxn1': [[<the species formed>], <rop_value>],
                            'rxn2': [[<the species formed>], <rop_value>],},
                <species2>: {...},
               }
    """
    if not os.path.isdir(folder_path):
        os.makedirs(folder_path)
    for time, profile in profiles.items():
        flux_graph, nodes_to_explore, min_rop, max_rop = get_flux_graph(profile=profile,
                                                                        observables=observables,
                                                                        explore_tol=explore_tol,
                                                                        dead_end_tol=dead_end_tol,
                                                                        max_chemical_generations=max_chemical_generations,
                                                                        )
        create_digraph(flux_graph=flux_graph,
                       profile=profile,
                       observables=observables,
                       nodes_to_explore=nodes_to_explore,
                       time=time,
                       min_rop=min_rop,
                       max_rop=max_rop,
                       folder_path=folder_path,
                       reactor_type=reactor_type,
                       display_concentrations=display_concentrations,
                       report_flux_ratio=report_flux_ratio,
                       report_actual_flux=report_actual_flux,
                       display_r_n_p=display_r_n_p,
                       scaling=scaling,
                       allowed_nodes=allowed_nodes,
                       image_map=image_map,
                       logger=logger,
                       )


def create_digraph(flux_graph: dict,
                   profile: dict,
                   observables: list[str],
                   nodes_to_explore: set[str],
                   time: float,
                   min_rop: float,
                   max_rop: float,
                   folder_path: str,
                   reactor_type: str,
                   display_concentrations: bool = True,
                   report_flux_ratio: bool = True,
                   report_actual_flux: bool = False,
                   display_r_n_p: bool = True,
                   scaling: float | None = None,
                   allowed_nodes: list[str] | None = None,
                   image_map: dict[str, str] | None = None,
                   logger=None,
                   ) -> None:
    """
    Create a directed graph from the flux graph and save it as a .dot file.

    Args:
        flux_graph (dict): The flux graph.
        profile (dict): The T, P, X, and ROP profiles (values) at a specific time.
        observables (List[str]): The species to start the flux diagram with.
        nodes_to_explore (Set[str]): Nodes that have additional downstream nodes (that are not dead end).
        time (float): The time in seconds.
        min_rop (float): The absolute minimal ROP value.
        max_rop (float): The absolute maximal ROP value.
        folder_path (str): The path to the folder in which to save the flux diagrams and accompanied data.
        reactor_type (str): The reactor type.
        display_concentrations (bool, optional): Whether to display the concentrations.
        report_flux_ratio (bool, optional): Whether to display the flux ratio.
        report_actual_flux (bool, optional): Whether to report the actual flux values rather than the relative flux.
        display_r_n_p (bool, optional): Whether to display the other reactants and products on each arrow.
        scaling (Optional[float], optional): The scaling of the final image.
        allowed_nodes (Optional[List[str]], optional): A list of nodes to consider.
                                                       any node outside this list will not appear in the flux diagram.
    """
    if not os.path.isdir(folder_path):
        os.makedirs(folder_path)

    graph = pydot.Dot(graph_type='digraph')
    stack, visited = [o for o in observables], set()
    species_to_consider = set(list(flux_graph.keys()))
    for rxn_dict in flux_graph.values():
        for rop_list in rxn_dict.values():
            species_to_consider.update(rop_list[0])
    xs = [v for k, v in profile['X'].items() if k in species_to_consider]
    if not len(xs):
        msg = (f'Could not create a flux diagram for observables {observables} at {time} s. '
               f'Could not simulate the system.')
        logger.warning(msg) if logger is not None else print(msg)
        return
    x_max, x_min = max(xs), min(xs)
    abs_rops = [abs(values[1]) for inner_dict in flux_graph.values() for values in inner_dict.values()]
    rop_min, rop_max = min(abs_rops), max(abs_rops)
    nodes = dict()
    while len(stack):
        origin_label = stack.pop(-1)
        origin_node = get_node(graph=graph,
                               label=origin_label,
                               nodes=nodes,
                               observables=observables,
                               width=get_width(x=profile['X'][origin_label], x_min=x_min, x_max=x_max),
                               concentration=profile['X'][origin_label],
                               display_concentrations=display_concentrations,
                               image_path=image_map.get(origin_label) if image_map else None,
                               )
        rxns_rop = flux_graph[origin_label] if origin_label in flux_graph.keys() else dict()
        for rxn, rop_list in rxns_rop.items():
            rxn_string = get_rxn_in_relevant_direction(rxn=rxn, spc=origin_label)
            downstream_node_labels, rop = rop_list[0], rop_list[1]
            downstream_node_labels, multipliers = unpack_stoichiometry(downstream_node_labels)
            for downstream_node_label in downstream_node_labels:
                if downstream_node_label in nodes_to_explore and downstream_node_label not in visited:
                    visited.add(downstream_node_label)
                    if allowed_nodes is None or downstream_node_label in allowed_nodes:
                        stack.append(downstream_node_label)
            downstream_nodes = [get_node(graph=graph,
                                         label=downstream_node_label,
                                         nodes=nodes,
                                         observables=observables,
                                         width=get_width(x=profile['X'][downstream_node_label], x_min=x_min, x_max=x_max),
                                         concentration=profile['X'][downstream_node_label],
                                         display_concentrations=display_concentrations,
                                         image_path=image_map.get(downstream_node_label) if image_map else None,
                                         )
                                for downstream_node_label in downstream_node_labels]

            add_edges(graph=graph,
                      origin_node=origin_node,
                      origin_label=origin_label,
                      downstream_nodes=downstream_nodes,
                      downstream_node_labels=downstream_node_labels,
                      width=get_width(x=rop, x_min=rop_min, x_max=rop_max),
                      rop=rop,
                      max_rop=max_rop,
                      rxn=rxn_string,
                      multipliers=multipliers,
                      report_flux_ratio=report_flux_ratio,
                      report_actual_flux=report_actual_flux,
                      display_r_n_p=display_r_n_p,
                      allowed_nodes=allowed_nodes,
                      )
    graph.set(name='label', value=f'{reactor_type} Flux diagram at {time} s, ROP range: [{min_rop:.2e}, {max_rop:.2e}] ' +
                                  '(mol/cm\N{SUPERSCRIPT THREE}/s)')
    if scaling is not None:
        graph.set('size', f'{scaling},{scaling}')
    if allowed_nodes is not None:
        for node in graph.get_nodes():
            if node.get_name() not in allowed_nodes:
                graph.del_node(node)
    if image_map:
        missing = sorted({n.get_name().strip('"') for n in graph.get_nodes()}
                         - set(image_map.keys()))
        if missing:
            msg = (f'Flux diagram at {time} s: no molecule image for {missing}; '
                   f'used text labels for these.')
            logger.warning(msg) if logger is not None else print(msg)
    graph_dot_path = os.path.join(folder_path, f'flux_diagram_{time}_s.dot')
    graph_png_path = os.path.join(folder_path, f'flux_diagram_{time}_s.png')
    graph.write(graph_dot_path)
    try:
        graph.write(graph_png_path, format='png')
    except AssertionError:
        msg = f'Could not create a flux diagram for observables {observables} at {time} s.'
        logger.warning(msg) if logger is not None else print(msg)


def add_edges(graph: pydot.Dot,
              origin_node: pydot.Node,
              origin_label: str,
              downstream_nodes: list[pydot.Node],
              downstream_node_labels: list[str],
              width: float,
              rop: float,
              max_rop: float,
              rxn: str | None = None,
              multipliers: list[float] | None = None,
              report_flux_ratio: bool = True,
              report_actual_flux: bool = False,
              display_r_n_p: bool = True,
              allowed_nodes: list[str] | None = None,
              ):
    """
    Add edges to the graph.

    Args:
        graph (pydot.Dot): The graph.
        origin_node (pydot.Node): The origin node.
        origin_label (str): The origin node label.
        downstream_nodes (List[pydot.Node]): The downstream nodes.
        downstream_node_labels (List[str]): The downstream node labels.
        rxn (str): The reaction string.
        width (float): The edge width.
        rop (float): The normalized ROP value.
        max_rop (float): The maximal ROP value.
        multipliers (List[float]): The stoichiometric multipliers.
        report_flux_ratio (bool, optional): Whether to display the flux ratio.
        report_actual_flux (bool, optional): Whether to report the actual flux values rather than the relative flux.
        display_r_n_p (bool, optional): Whether to display the other reactants and products on each arrow.
        allowed_nodes (Optional[List[str]], optional): A list of nodes to consider.
                                                       any node outside this list will not appear in the flux diagram.
    """
    for multiplier, node, node_label in zip(multipliers, downstream_nodes, downstream_node_labels):
        if allowed_nodes is None or (origin_label in allowed_nodes and node_label in allowed_nodes):
            rs, ps = get_other_reactants_and_products(rxn=rxn, spcs=[origin_label, node_label])
            edge = pydot.Edge(origin_node, node, penwidth=width + np.log10(multiplier), fontsize=8)
            label = ''
            rop = abs(rop)
            if report_flux_ratio:
                label = f'{rop:.1f}' if rop > 0.1 else f'{rop:.1e}'
            elif report_actual_flux:
                actual_rop = rop * max_rop
                label = f'{actual_rop:.1f}' if actual_rop > 0.1 else f'{actual_rop:.1e}'
            if display_r_n_p and rs:
                label += f'\n{rs}'
            if display_r_n_p and ps:
                label += f'\n{ps}'
            if label != '':
                edge.set('label', label)
            edge.set('arrowhead', 'vee')
            graph.add_edge(edge)


def get_width(x: float,
              x_min: float,
              x_max: float,
              log_scale: bool = True,
              ) -> float:
    """
    Get the width of a node or an edge.

    Args:
        x (float): The concentration or ROP value.
        x_min (float): The minimal value in the range.
        x_max (float): The maximal value in the range.
        log_scale (bool, optional): Whether to use a log scale when determining the width.

    Returns:
        float: The resulting width.
    """
    max_width, min_width = 4, 0.2
    x, x_min, x_max = abs(x), abs(x_min), abs(x_max)
    if not log_scale:
        if x == x_min == x_max:
            return 1
        return min_width + (x - x_min) * (max_width - min_width) / (x_max - x_min)
    # Guard the log transform against zero/underflow: a species with exactly
    # zero mole fraction (or a zero ROP) gives log10(0) = -inf and would
    # propagate inf/nan into the width. Floor the magnitudes to a tiny positive
    # value so the smallest inputs map to the minimum width instead.
    eps = 1e-300
    x, x_min, x_max = max(x, eps), max(x_min, eps), max(x_max, eps)
    return get_width(x=-np.log10(x_min) - np.log10(x_max) + np.log10(x),
                     x_min=-np.log10(x_max),
                     x_max=-np.log10(x_min),
                     log_scale=False,
                     )


def get_rxn_in_relevant_direction(rxn: str,
                                  spc: str) -> str:
    """
    Get the reaction string in the relevant direction with the given species as one of the reactants.

    Args:
        rxn (str): The reaction string.
        spc (str): The species label.

    Returns:
        str: The reaction string in the relevant direction.
    """
    arrow = ' <=> ' if ' <=> ' in rxn else ' => '
    wells = rxn.split(arrow)
    counts = wells[0].count(spc), wells[1].count(spc)
    i = int(counts[1] > counts[0])
    return arrow.join([wells[i], wells[not i]])


def render_species_images(species_dictionary_path: str,
                          folder_path: str,
                          logger=None,
                          ) -> dict[str, str]:
    """
    Render each species in an RMG species dictionary to a PNG molecule image.

    Args:
        species_dictionary_path (str): Path to an RMG ``species_dictionary.txt``.
        folder_path (str): Directory under which a ``species_images`` subfolder is created.
        logger: Optional logger with ``.warning``; falls back to ``print``.

    Returns:
        dict[str, str]: label -> absolute PNG path, for species drawn successfully.
    """
    def _warn(msg):
        (logger.warning if logger is not None else print)(msg)

    if not species_dictionary_path or not os.path.isfile(species_dictionary_path):
        _warn(f'Cannot render species images: species dictionary not found at '
              f'{species_dictionary_path}.')
        return dict()

    species_dict = load_rmg_species_dictionary_file(species_dictionary_path)
    if not species_dict:
        return dict()

    images_dir = os.path.join(folder_path, 'species_images')
    if not os.path.isdir(images_dir):
        os.makedirs(images_dir)

    image_map, failed, used_names = dict(), list(), set()
    for label, molecule in species_dict.items():
        base = ''.join(c if c.isalnum() else '_' for c in label).strip('_') or 'species'
        safe_label, n = base, 1
        while safe_label in used_names:            # e.g. 'A-B' and 'A_B' both sanitize to 'A_B' -> suffix _1, _2, ...
            safe_label = f'{base}_{n}'
            n += 1
        used_names.add(safe_label)
        target = os.path.join(images_dir, f'{safe_label}.png')
        try:
            MoleculeDrawer().draw(molecule, file_format='png', target=target)
        except Exception as e:
            failed.append(f'{label} ({type(e).__name__})')
            continue
        if os.path.isfile(target) and os.path.getsize(target) > 0:
            image_map[label] = os.path.abspath(target)
        else:
            failed.append(label)
    if failed:
        _warn(f'Could not render molecule images for {len(failed)} species: {failed}. '
              f'These nodes will fall back to text labels.')
    return image_map


def get_node(graph: pydot.Dot,
             label: str,
             nodes: dict,
             observables: list[str] | None = None,
             width: float | None = None,
             concentration: float | None = None,
             display_concentrations: bool = True,
             image_path: str | None = None,
             ) -> pydot.Node:
    """
    Get an existing node from the graph or create a new one.

    Args:
        graph (pydot.Dot): The graph.
        label (str): The node label.
        nodes (dict): Existing nodes in the graph.
        observables (Optional[List[str]], optional): Species that should have a blue fill color.
        width (Optional[float], optional): The node width.
        concentration (Optional[float], optional): The node concentration.
        display_concentrations (bool, optional): Whether to display the species concentrations next to its circle.
        image_path (Optional[str], optional): The path to a molecule image to display in the node instead of text.

    Returns:
        pydot.Node: The node.
    """
    colors = {'blue': '#DCE5F4', 'border': '#1F4E9C'}
    fontsize = 8
    if label not in nodes.keys():
        is_observable = observables is not None and label in observables
        if image_path is not None:
            node = pydot.Node(label, shape='box', label='', image=image_path, fontsize=fontsize)
            if is_observable:
                node.set('color', colors['border'])
        elif is_observable:
            node = pydot.Node(label, style='filled', fillcolor=colors['blue'], fontsize=fontsize)
        else:
            node = pydot.Node(label, fontsize=fontsize)
        if display_concentrations:
            node.set('xlabel', f'{concentration:.2e}' if concentration is not None else '')
        graph.add_node(node)
        nodes[label] = node
    else:
        node = nodes[label]
    if width is not None:
        node.set_penwidth(width)
        if np.isnan(width):
            node.set_penwidth(1)
    return node


def get_flux_graph(profile: dict,
                   observables: list[str],
                   explore_tol: float = 0.95,
                   dead_end_tol: float = 0.10,
                   max_chemical_generations: int | None = None,
                   ) -> tuple[dict, set[str], float, float]:
    """
    Explore the ROP profiles and get the flux graph.
    Also get the list of nodes to continue exploring when drawing the graph and the min and max rop.

    Args:
        profile (dict): The T, P, X, and ROP profiles (values) at a specific time.
        observables (List[str]): The species to start the flux diagram with.
        explore_tol (float, optional): The minimal flux to capture of each species consumption pathway.
        dead_end_tol (float, optional): A flux exploration termination criterion.
                                        Don't explore further consumption is lower than this tolerance
                                        times the net rate of production.
        max_chemical_generations (Optional[int], optional): The maximal number of chemical generations to consider.

    Returns:
        Tuple[dict, Set[str], float, float]: The flux graph and the maximal flux.
    """
    normalized_fluxes, max_rop = get_normalized_flux_profile(profile=profile)
    min_rop = None
    graph, nodes_to_explore = dict(), set()
    stack, visited = [obs for obs in observables], [obs for obs in observables]
    node_generation_dict = {obs: 0 for obs in observables}
    while len(stack):
        node = stack.pop(-1)
        node = node.split()[-1]
        rxns_rop = normalized_fluxes[node]
        rxns_rop_sorted = [(k, v) for k, v in sorted(normalized_fluxes[node].items(), key=lambda item: item[1], reverse=False)]
        consumption = 0
        total_consumption = sum([v for k, v in rxns_rop_sorted if v < 0])
        reduced_rxns_rop_sorted = list()
        for k, v in rxns_rop_sorted:
            if v < 0:
                reduced_rxns_rop_sorted.append((k, v))
                consumption += v
                if consumption < total_consumption * explore_tol:
                    break
        for rxn_rop in reduced_rxns_rop_sorted:
            rxn, rop = rxn_rop[0], rxn_rop[1]
            if min_rop is None or abs(rop) < min_rop:
                min_rop = abs(rop)
            opposite_rxn_species = get_opposite_rxn_species(rxn=rxn, spc=node)
            for spc in opposite_rxn_species:
                if spc not in visited \
                        and (max_chemical_generations is None
                             or node_generation_dict[node] < max_chemical_generations - 1):
                    if continue_exploring(rops=rxns_rop, dead_end_tol=dead_end_tol):
                        stack.append(spc)
                        nodes_to_explore.add(spc)
                        if max_chemical_generations is not None:
                            node_generation_dict[spc] = node_generation_dict[node] + 1
                    visited.append(spc)
            if node not in graph.keys():
                graph[node] = dict()
            if rxn in graph[node].keys():
                graph[node][rxn][1] += rop
            else:
                graph[node][rxn] = [opposite_rxn_species, rop]
    min_rop = min_rop * max_rop if min_rop is not None else 0
    return graph, nodes_to_explore, min_rop, max_rop


def get_normalized_flux_profile(profile: dict) -> tuple[dict, float]:
    """
    Get the normalized flux profile.

    Args:
        profile (dict): The T, P, X, and ROP profiles (values) at a specific time.

    Returns:
        Tuple[dict, float]: The normalized flux profile and the maximal flux.
    """
    spc_max_flux = list()
    for spc, flux_dict in profile['ROPs'].items():
        if flux_dict:
            spc_max_flux.append(max([abs(v) for v in flux_dict.values()]))
    max_flux = max(spc_max_flux)
    normalized_fluxes = {spc: {rxn: flux / max_flux for rxn, flux in flux_dict.items()}
                         for spc, flux_dict in profile['ROPs'].items()}
    return normalized_fluxes, max_flux


def get_other_reactants_and_products(rxn: str,
                                     spcs: list[str],
                                     ) -> tuple[str, str]:
    """
    Get the reactants and products in a reaction except for the given species,
    the first is considered a reactant, and the second a product.

    Args:
        rxn (str): The reaction string.
        spcs (List[str]): A length 2 list with the labels of a reactant and a product.

    Returns:
        Tuple[str, str]: The reactants and products.
    """
    arrow = ' <=> ' if ' <=> ' in rxn else ' => '
    wells = rxn.split(arrow)
    i = wells[1].count(spcs[0]) > wells[0].count(spcs[0])
    rs, ps = list(), list()
    for well, j in zip([rs, ps], [i, not i]):
        for w in wells[j].split(' + '):
            for token in [' + M', ' (+M)', 'M', ' + ']:
                w = w.replace(token, '')
            if spcs[0] not in w and spcs[1] not in w and w != '':
                well.append(w)
    rs = '+ ' + ' + '.join(rs) if len(rs) else ''
    ps = '- ' + ' - '.join(ps) if len(ps) else ''
    return rs, ps


def get_opposite_rxn_species(rxn: str, spc: str) -> list[str]:
    """
    Get the species in a reaction opposite to the given species
    (if the given species is one of the reactants, get the products, and vice versa).

    Args:
        rxn (str): The reaction string.
        spc (str): The species label.

    Returns:
        List[str]: The species in a reaction opposite to the given species.
    """
    arrow = ' <=> ' if ' <=> ' in rxn else ' => '
    wells = rxn.split(arrow)
    counts = count_species_in_well(well=wells[0], spc=spc), count_species_in_well(well=wells[1], spc=spc)
    i = int(counts[0] > counts[1])
    species = wells[i].split(' + ')
    for token in [' + M', ' (+M)', 'M', ' + ']:
        species = [s.replace(token, '') for s in species]
    return [s for s in species if s != '']


def count_species_in_well(well: str,
                          spc: str,
                          ) -> int:
    """
    Count the number of times a species appears in a well.

    Args:
        well (str): The well string.
        spc (str): The species label.

    Returns:
        int: The number of times a species appears in the well.
    """
    count = 0
    for token in [' + M', ' (+M)', 'M']:
        well = well.replace(token, '')
    splits = well.split(' + ')
    for s in splits:
        if s == spc:
            count += 1
    return count


def unpack_stoichiometry(labels: list[str]) -> tuple[list[str], list[int]]:
    """
    Unpack stoichiometry.

    Args:
        labels (List[str]): The labels of the species in the reaction.

    Returns:
        Tuple[List[str], List[int]]: The unpacked labels and multipliers.
    """
    new_labels, multipliers = list(), list()
    for label in labels:
        splits = label.split()
        if len(splits) > 1:
            new_labels.append(splits[1])
            multipliers.append(int(splits[0]))
        else:
            new_labels.append(label)
            multipliers.append(1)
    return new_labels, multipliers


def continue_exploring(rops: dict[str, float],
                       dead_end_tol: float = 0.10
                       ) -> bool:
    """
    Determine whether to continue exploring a species, or whether it is a dead end.

    Args:
        rops (Dict[str, float]): The net rate of production of the analyzed species. Keys are reaction strings,
                                 values are the net rate of production at the analysis time.
        dead_end_tol (float, optional): A flux exploration termination criterion.
    """
    production, consumption = 0, 0
    for rop in rops.values():
        production += rop if rop > 0 else 0
        consumption += rop if rop < 0 else 0
    if abs(consumption) < production * dead_end_tol:
        return False
    return True
