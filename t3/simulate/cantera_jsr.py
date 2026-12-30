"""
Cantera Simulator Adapter module
Used to run mechanism analysis with Cantera as an ideal gas in a steady-state
jet stirred reactor (JSR), also known as a perfectly stirred reactor (PSR) or
continuously stirred tank reactor (CSTR).

A JSR is an open, well-mixed reactor with a continuous feed and outflow.  T3
models the JSR as isothermal and isobaric: feed gas enters at constant T and P,
the reactor contents are perfectly mixed at the same T and P, and the residence
time tau (set from the reactor's ``termination_time``) determines the mass flow
rate via ``mdot = m_reactor / tau``.

The reactor is integrated forward in time from the inlet state until it is at
its steady state: in one whole residence time no mole fraction above 1e-9 moved
by more than 1e-6 of it (:func:`t3.utils.cantera_network.steady_state_samples`).
It usually takes 5 to 20 residence times.  With SA, the coefficients of the
species that were asked for have to stand still, too: none moved by more than
1e-3 of the largest one of its species, nor the mole fraction of such a species
under 1e-9 by more than 1e-4 of it.  Those of a trace radical in a cold reactor
move for longer than the composition: for H in ammonia at 680 K, 32 residence
times in place of 5.  The trajectory is recorded at every solver step.  A reactor
without a steady state after 100 residence times, e.g. one that oscillates, is an
error; so is one that is asked for a trace that is the noise of the solver.

Sensitivity analysis is supported and uses the standard ``CanteraBase``
machinery (the JSR is an ``IdealGasReactor`` with the energy equation off,
so the SA mass-fraction-to-mole-fraction correction applies unchanged).  The
coefficients are those of the steady state, not of the way to it.

Inspiration for the flow-network construction comes from
``set_jsr`` / ``run_jsr`` in ``t3/utils/flux.py`` (used for flux-based species
selection).  Users can modify the module-level ``VOLUME`` constant below to
change the JSR volume for their application.
"""

import cantera as ct

from t3.common import SA_ATOL_STIRRED, SA_ATOL_STIRRED_MAY_CRAWL
from t3.simulate.cantera_base import CanteraBase
from t3.simulate.factory import register_simulate_adapter
from t3.utils.cantera_network import check_residence_time, steady_state_samples


# ---------------------------------------------------------------------------
# Module-level constants — users modify these for their application
# ---------------------------------------------------------------------------
VOLUME = 1e-4              # m^3, JSR volume (= 100 cm^3, matching set_jsr default)
PRESSURE_COEFF = 0.01      # PressureController pressure_coeff: proportionality
                           # constant for pressure-difference flow correction
                           # (kg/s/Pa).  Larger -> faster pressure equilibration.


class CanteraJSR(CanteraBase):
    """
    Simulates an ideal gas in a steady-state jet stirred reactor (JSR / PSR / CSTR).

    The JSR is isothermal and isobaric: ``ct.IdealGasReactor`` with
    ``energy='off'``, fed by an upstream Reservoir through a
    ``MassFlowController`` and exhausted through a ``PressureController`` to a
    downstream Reservoir.  The mass flow rate is set so that the residence time
    of the reactor equals the input ``termination_time`` for each condition:

        mdot = m_reactor(0) / tau

    :meth:`integrate` goes from t = 0 to the steady state, with SA also that of
    the coefficients that were asked for.  It finds it at a whole number of
    residence times, or raises an error after 100 of them.
    ``all_data`` holds the transient approach to the steady state, and
    :meth:`get_sa_coefficients` gives the coefficients of its last sample only.

    The reactor volume is controlled by the module-level :data:`VOLUME` constant.
    Because ``mdot`` is computed from the reactor mass, the steady-state
    composition is independent of ``VOLUME`` for a fixed inlet state and tau —
    only the absolute mass flow rate scales with volume.

    Args:
        t3 (dict): The T3.t3 attribute.
        rmg (dict): The T3.rmg attribute.
        paths (dict): The T3.paths attribute.
        logger (Logger): Instance of T3's Logger class.
        atol (float): The absolute tolerance used when integrating.
        rtol (float): The relative tolerance used when integrating.
        observable_list (Optional[list]): Species used for SA.
        sa_atol (float, optional): The absolute tolerance for sensitivity analysis. ``None``: 1e-12, looser than for a closed
            reactor at a given temperature, since the solver crawls at the steady state else.
        sa_rtol (float): The relative tolerance for sensitivity analysis.
        global_observables (Optional[List[str]]): Global observables.
    """

    cantera_reactor_type = 'IdealGasReactor'
    default_sa_atol = SA_ATOL_STIRRED
    sa_atol_may_crawl = SA_ATOL_STIRRED_MAY_CRAWL
    supports_sa_check = True

    def create_reactor(self):
        """
        Create a bare ``ct.IdealGasReactor`` matching the JSR reactor type.

        This is used by inherited helpers such as :meth:`find_equilibrium` that
        only need a reactor object (not the full flow network).  The actual JSR
        flow network is built in :meth:`reinitialize_simulation`.
        """
        return ct.IdealGasReactor(self.model, energy='off', volume=VOLUME, clone=False)

    def reinitialize_simulation(self, T0=None, P0=None, X0=None, V0=None):
        """
        Build the JSR flow network for the next condition:

            inlet Reservoir -> MassFlowController -> JSR -> PressureController -> outlet Reservoir

        The mass flow rate is set so the residence time of the reactor equals
        the input ``termination_time`` for the current condition.  Sensitivity
        reactions and species enthalpies are registered when SA is requested.

        The residence time for the current condition is consumed from
        ``self._jsr_residence_time_iter``, which is initialized by
        :meth:`simulate` (or any other entry point that loops over
        ``self.conditions``).

        Raises:
            ValueError: If the residence time is not a finite number above zero,
                or 100 times it is not finite.
        """
        # Set inlet conditions on self.model so that the inlet Reservoir
        # captures the feed state.
        if V0 is None:
            self.model.TPX = T0, P0, X0
        elif P0 is None:
            self.model.TDX = T0, 1 / V0, X0

        residence_time = next(self._jsr_residence_time_iter)
        check_residence_time(residence_time)

        # Build flow devices.  Reservoirs and devices are stashed on self
        # to keep them alive for the duration of the simulation (Cantera does
        # not retain Python references to flow-network objects).
        self._jsr_inlet = ct.Reservoir(self.model, clone=False)
        self._jsr_exhaust = ct.Reservoir(self.model, clone=False)
        self.cantera_reactor = ct.IdealGasReactor(self.model, energy='off', volume=VOLUME, clone=False)

        self._jsr_mfc = ct.MassFlowController(
            upstream=self._jsr_inlet,
            downstream=self.cantera_reactor,
            mdot=self.cantera_reactor.mass / residence_time,
        )

        self._jsr_pc = ct.PressureController(
            upstream=self.cantera_reactor,
            downstream=self._jsr_exhaust,
            primary=self._jsr_mfc,
        )
        self._jsr_pc.pressure_coeff = PRESSURE_COEFF

        self.cantera_simulation = ct.ReactorNet([self.cantera_reactor])
        self.cantera_simulation.atol = self.atol
        self.cantera_simulation.rtol = self.rtol

        if self.sensitive_species:
            for i in range(self.num_ct_reactions):
                self.cantera_reactor.add_sensitivity_reaction(i)
            for i in range(self.num_ct_species):
                self.cantera_reactor.add_sensitivity_species_enthalpy(i)
            self.cantera_simulation.atol_sensitivity = self.sa_atol
            self.cantera_simulation.rtol_sensitivity = self.sa_rtol

    def _reset_residence_time_iterator(self):
        """Reset the residence-time iterator to the start of ``self.conditions``."""
        self._jsr_residence_time_iter = iter(
            [c.reaction_time.value_si for c in self.conditions]
        )

    def simulate(self):
        """
        Run the JSR to its steady state at each condition.

        Resets the residence-time iterator and delegates to the base-class
        :meth:`CanteraBase.simulate` for the per-condition time loop and SA
        collection.  The base-class loop calls :meth:`reinitialize_simulation`
        once per condition, which builds the JSR flow network described above,
        and then :meth:`integrate`.

        Raises:
            NoSteadyStateError: If a condition has no steady state after 100
                residence times.  ``all_data`` is empty then.
        """
        self._reset_residence_time_iterator()
        super().simulate()

    def integrate(self, condition):
        """
        Integrate one condition to its steady state, with SA also that of the coefficients, see :func:`steady_state_samples`.
        """
        yield from steady_state_samples(network=self.cantera_simulation,
                                        phase=self.cantera_reactor.thermo,
                                        residence_time=condition.reaction_time.value_si,
                                        logger=self.logger,
                                        asked_species=[self.model.species_index(name) for name in self.sensitive_species],
                                        get_coefficients=lambda: self.get_present_coefficients(condition))

    def get_sa_coefficients(self):
        """
        Obtain the SA coefficients of the steady state.

        Returns:
            dict: As in :meth:`CanteraBase.get_sa_coefficients`, with the last sample alone: one time, and arrays of one
                coefficient.  The largest coefficient over the whole run would be one of the start-up.
        """
        sa_dict = super().get_sa_coefficients()
        sa_dict['time'] = [times[-1:] for times in sa_dict['time']]
        for section in ('kinetics', 'thermo'):
            sa_dict[section] = [{observable: {parameter: values[-1:] for parameter, values in coefficients.items()}
                                 for observable, coefficients in condition_data.items()}
                                for condition_data in sa_dict[section]]
        return sa_dict

    def get_mole_fractions(self, condition_index, times):
        """Run one condition again, the state alone, see :meth:`CanteraBase.get_mole_fractions`."""
        self._jsr_residence_time_iter = iter([self.conditions[condition_index].reaction_time.value_si])
        return super().get_mole_fractions(condition_index, times)

    def find_equilibrium(self, constrained_state_vars):
        """
        Compute equilibrium mole fractions for each condition (inherited
        behavior).  Equilibrium is a property of the gas state, not the reactor
        wiring, so the JSR flow network is built but unused.

        The residence-time iterator is reset before delegating to the base-class
        implementation to keep ``find_equilibrium`` callable independently of
        :meth:`simulate`.
        """
        self._reset_residence_time_iterator()
        return super().find_equilibrium(constrained_state_vars)

    def get_idt_by_T(self):
        """A steady-state isothermal JSR has no ignition delay."""
        return {'idt': list(), 'idt_index': list()}

    def get_t50(self, species, criteria='mass_frac'):
        """
        Half-life is not meaningful for a steady-state JSR with continuous feed:
        the species concentration approaches a steady-state value rather than
        decaying monotonically from its initial amount.

        Raises:
            NotImplementedError: Always.
        """
        raise NotImplementedError(
            'get_t50 is not meaningful for a JSR — the reactor is fed continuously '
            'so species concentrations approach a steady-state value rather than '
            'decaying monotonically. Use a closed batch reactor adapter '
            '(e.g. CanteraConstantTP) for half-life calculations.'
        )


register_simulate_adapter("CanteraJSR", CanteraJSR)
