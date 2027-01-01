"""
A module for the abstract SimulateAdapter class.
This class allows users to easily simulate a mechanism and perform analysis with external packages such as
RMG, RMS, or Cantera.
"""

from abc import ABC, abstractmethod

from t3.common import ATOL_ENERGY_ON, format_mixture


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
        sa_second_try (dict, optional): ``None`` if all coefficients of the last simulation have the first absolute
            tolerance. Else the looser one (``atol``), the first one (``first_atol``), the first condition with the
            looser one (``from_condition``), and how many conditions had it (``conditions``).
    """

    default_sa_atol: float
    sa_atol_may_crawl: float = 0.0
    energy_on: bool = False
    supports_sa_check: bool = False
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
