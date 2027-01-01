"""
A module for the abstract SimulateAdapter class.
This class allows users to easily simulate a mechanism and perform analysis with external packages such as
RMG, RMS, or Cantera.
"""

import logging
from abc import ABC, abstractmethod

from t3.common import ATOL_ENERGY_ON, expand_amounts, format_mixture, get_values_within_range


class SimulateAdapter(ABC):
    """
    An abstract Simulate Adapter class

    Attributes:
        default_sa_atol (float): The absolute tolerance of the sensitivity coefficients if the user gives none. It depends on the
            kind of reactor, so each adapter class names its own, from the constants in :mod:`t3.common`.
        sa_atol_may_crawl (float): The value below which a run with sensitivities may take a very long time, from the same
            constants; T3 warns if the user's tolerance is under it. Zero: not known, no warning.
        energy_on (bool): Whether the temperature follows from the energy equation, so that the reactor can ignite. ``False`` for
            a given temperature.
        supports_sa_check (bool): Whether T3 can check the coefficients of this adapter against finite differences. Such an
            adapter has ``get_mole_fractions()``, see :class:`t3.simulate.cantera_base.CanteraBase`.
        gas_only (bool): Whether the adapter simulates gas phase reactors only. This and the next two are checked when
            the input is read, before RMG runs.
        needs_termination_time (bool): Whether each reactor needs a termination time.
        takes_ranged_amounts (bool): Whether the amounts of the species may be ranges.
        sa_second_try (dict, optional): ``None`` if all coefficients of the last simulation have the first absolute
            tolerance. Else the looser one (``atol``), the first one (``first_atol``), the first condition with the
            looser one (``from_condition``), and how many conditions had it (``conditions``).
    """

    default_sa_atol: float
    sa_atol_may_crawl: float = 0.0
    energy_on: bool = False
    supports_sa_check: bool = False
    gas_only: bool = False
    needs_termination_time: bool = False
    takes_ranged_amounts: bool = True
    sa_second_try: dict | None = None

    def resolve_sa_atol(self, sa_atol: float | None) -> float:
        """Return the user's absolute tolerance of the sensitivity coefficients, or the adapter's own if it is ``None``."""
        return self.default_sa_atol if sa_atol is None else sa_atol

    def resolve_atol(self, atol: float) -> float:
        """Return the absolute tolerance of the solver: the user's, or ``ATOL_ENERGY_ON`` if that is tighter and the energy is on."""
        return min(atol, ATOL_ENERGY_ON) if self.energy_on else atol

    def report_atol(self) -> None:
        """Say in the log which absolute tolerance the solver gets, if it is not the user's. Call it where a run starts."""
        if self.atol != self.given_atol and self.logger is not None:
            self.logger.info(f'The solver runs with atol = {self.atol:g}, since an ignition needs a tighter one than the '
                             f'{self.given_atol:g} of the model block.')

    def report_mixture(self, amounts: dict, of: str = '') -> None:
        """
        Say in the log which mixture a simulation starts from, in mole fractions. Call it where a run starts.

        Args:
            amounts (dict): Keys are the names of the species, values are their amounts, on any scale.
            of (str, optional): What this mixture belongs to, if the simulation has more than one.
        """
        if self.logger is None:
            return
        amounts = {label: amount for label, amount in amounts.items() if amount}
        if any(isinstance(amount, (list, tuple)) for amount in amounts.values()):
            self.logger.info(f'The mixture of this simulation{of}, as it was given: {format_mixture(amounts)}')
            return
        total = sum(amounts.values())
        fractions = {label: amount / total for label, amount in amounts.items()}
        self.logger.info(f'The mixture of this simulation{of}, in mole fractions: {format_mixture(fractions)}')

    def warn_of_constant_species(self) -> None:
        """Say in the log which species the input holds constant, for a simulation that lets every species react."""
        labels = [spc['label'] for spc in self.rmg['species'] if spc.get('constant')]
        if labels and self.logger is not None:
            self.logger.warning(f'{type(self).__name__} holds no species constant: the amount of {", ".join(labels)} '
                                f'changes in this simulation, though the input has it constant.')

    def expand_reactors(self) -> list[dict]:
        """
        Turn the reactors of the input, with their ranges and those of the amounts, into one reactor per condition to
        simulate. The ``T_list`` and the ``P_list`` of the sensitivity block, if given, take the place of the
        temperatures and of the pressures of all reactors.

        Returns:
            list[dict]: The reactors, each with one ``T``, one ``P`` or ``V``, and its mixture as the ``species_list``.
        """
        t_list, p_list = self._get_listed_points('T'), self._get_listed_points('P')
        species_lists = self.get_species_concentration_lists_from_ranged_params()
        options, reactors = self.t3['options'], list()
        for reactor in self.rmg['reactors']:
            t_vals = t_list or get_values_within_range(value_range=reactor['T'],
                                                       num=options['num_sa_per_temperature_range'])
            p_vals = v_vals = None
            if reactor.get('P') is not None:
                p_vals = p_list or get_values_within_range(value_range=reactor['P'],
                                                           num=options['num_sa_per_pressure_range'],
                                                           use_log_scale=True)
            elif reactor.get('V') is not None:
                v_vals = get_values_within_range(value_range=reactor['V'], num=options['num_sa_per_volume_range'])
            for t_val in t_vals:
                # A liquid reactor may have neither P nor V, it still needs one condition per temperature.
                for param in p_vals or v_vals or [None]:
                    for species_list in species_lists:
                        new_reactor = {k: v for k, v in reactor.items() if k not in ['T', 'P', 'V']}
                        new_reactor['T'] = t_val
                        new_reactor['P' if p_vals else 'V'] = param
                        new_reactor['species_list'] = species_list
                        if (t_list or p_list) and new_reactor in reactors:
                            continue  # Two reactors can be the same one with the points of a list.
                        reactors.append(new_reactor)
        return reactors

    def _get_listed_points(self, key: str) -> list[float] | None:
        """
        Get the ``T_list`` or the ``P_list`` of the sensitivity block, and say in the log how it is used.

        Args:
            key (str): ``'T'`` or ``'P'``.

        Returns:
            list[float] | None: The points. ``None`` if there is no such list, or no reactor to use it in.
        """
        points = (self.t3.get('sensitivity') or dict()).get(f'{key}_list')
        if not points:
            return None
        given = [reactor[key] for reactor in self.rmg['reactors'] if reactor.get(key) is not None]
        if not given:
            self.logger.warning(f'The {key}_list of the sensitivity block is not used: no reactor has a {key}.')
            return None
        units = {'T': 'K', 'P': 'bar'}[key]
        self.logger.info(f'The sensitivities are computed at the {key}_list of the input, {points} {units}, '
                         f'and not at the {key} of the reactors.')
        values = [value for entry in given for value in (entry if isinstance(entry, (list, tuple)) else [entry])]
        outside = [point for point in points if not min(values) <= point <= max(values)]
        if outside:
            self.logger.warning(f'The {key}_list of the sensitivity block has points outside of the {key} of the '
                                f'reactors, {min(values)} to {max(values)} {units}, for which the model was '
                                f'generated: {outside}')
        return points

    def get_species_concentration_lists_from_ranged_params(self) -> list[list[dict]]:
        """
        Get a list of species concentrations with specific values from a range of concentrations.
        """
        species = self.rmg['species']
        ranged = any(isinstance(spc['concentration'], (list, tuple)) for spc in species)
        species_lists = [[{'label': spc['label'], 'concentration': mixture[spc['label']]} for spc in species
                          if mixture[spc['label']] > 0 or spc.get('balance') or not spc.get('reactive', True)]
                         for mixture in expand_amounts(species, self.t3['options'])]
        for species_list in species_lists:
            total = sum(s['concentration'] for s in species_list)
            # Without a range, amounts that are relative to each other are as the user wants them.
            if total > 1.0 and ranged or total <= 0:
                logging.getLogger(__name__).warning(
                    f'Species concentrations sum to {total:.4f}, expected (0, 1]. '
                    f'In a gas phase the simulation divides each by this sum, and T3 adjusts no balance species.')
            species_list.sort(key=lambda spc: spc['concentration'], reverse=True)
        return species_lists

    @abstractmethod
    def set_up(self):
        """
        Set up the class, possibly by reading an input file, initializing values, and/or setting up the domain.
        """
        pass

    @abstractmethod
    def simulate(self):
        """
        Simulate a job to obtain species profiles. Run sensitivity analysis if requested.
        """
        pass

    @abstractmethod
    def get_sa_coefficients(self):
        """
        Obtain the sensitivity analysis coefficients.

        Adapters that need tuning knobs (e.g. ``top_SA_species``, ``top_SA_reactions``,
        ``max_workers``, whether to dump YAML) read them from ``self.t3['sensitivity']``
        directly, so the signature stays minimal and uniform.

        Returns:
             sa_dict (dict): a SA dictionary, whose structure is given in the docstring for T3/t3/main.py
        """
        pass

    @abstractmethod
    def get_idt_by_T(self):
        """
        Finds the ignition point by approximating dT/dt as a first order forward difference
        and then finds the point of maximum slope. A mixture that did not ignite has no ignition time.

        Returns:
            idt_dict (dict): Dictionary whose keys include 'idt' and 'idt_index' and whose values are lists of
                             the ignition delay time in seconds and index at which idt occurs respectively.
                             The Cantera reactors with the energy equation on give None for both at a condition
                             that did not ignite.
        """
        pass
