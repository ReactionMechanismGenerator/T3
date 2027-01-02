# Input file reference

This page documents **every** available T3 input argument.

This is not a runnable input file. It combines gas-phase and liquid-phase options
together for reference purposes.

```yaml
# A commented version of T3 input file
project: project_name  # required
project_directory: project_name  # optional

verbose: 20  # The logging level, optional. 10 - debug, 20 - info, 30 - warning, default: 20

# arguments related to T3 (optional)
t3:

  # options (optional block, all arguments have defaults)
  options:
    flux_adapter: RMG  # optional, can use any implemented simulation adapter, default: 'RMG'
    profiles_adapter: RMG  # optional, can use any implemented simulation adapter, default: 'RMG'
    generate_flux_diagrams: true  # optional, whether the main T3 workflow generates flux diagrams
                                  # after the sensitivity-analysis step of each iteration,
                                  # default: True
    flux_diagrams_with_images: true  # optional, whether to render each flux-diagram node as a
                                     # molecule structure image (True) instead of a plain text
                                     # label (False), default: True
    flux_diagram_reactors: null  # optional, which reactor(s) to draw a flux diagram for:
                                 # None -> the first reactor only; a 1-based reactor number or a
                                 # list of numbers -> those reactors; 'all' -> every reactor,
                                 # default: None
    collision_violators_thermo: false  # optional, whether to calculate thermo of species participating
                                      # in collision violating reactions, default: False
    collision_violators_rates: false  # optional, whether to calculate rates of core collision violating
                                     # reactions, default: False. If True, will force
                                     # collision_violators_thermo to be True if it's not
    all_core_species: false  # optional, whether to calculate thermo for all core species, default: False
    all_core_reactions: false  # optional, whether to calculate rates for all core species, default: False
    fit_missing_GAV: false  # optional, whether to capture wrong thermo groups of species estimated by
                            # RMG and attempt to calculate them, default: False
    max_T3_iterations: 10  # optional, maximum T3 iterations, default: 10
    max_RMG_exceptions_allowed: 10  # optional, maximum number of times RMG is allowed to crash,
                                    # default: 10
    max_RMG_walltime: '00:02:00:00'  # optional, the time budget of one RMG run, format is
                                     # 'DD:HH:MM:SS', default: '00:06:00:00' (6 hours). It gives two
                                     # limits. RMG stops itself before the budget ends, by 5% of it
                                     # but at least 10 min and at most 20% of it, to have time to
                                     # write its model. T3 kills an 'incore' RMG run 15 min after
                                     # the budget ends (a budget under 15 min: at twice the budget).
                                     # If a stopped run left no model, T3 ends with the error
                                     # RMGStoppedWithoutModelError. '00:00:00:00' means no limit.
                                     # Exception: a 'local' (queue) RMG run has no limit if this
                                     # argument is not set; T3 has no timer of its own there.
    max_T3_walltime: '01:00:00:00'  # optional, format is 'DD:HH:MM:SS', default: None
    max_rmg_processes: null  # optional, maximum number of processes for RMG multiprocessing,
                             # default: None
    max_rmg_iterations: null  # optional, maximum number of internal RMG iterations, default: None.
                              # T3 takes an RMG run as finished if the log of RMG has the line of a
                              # completed model, or if RMG stopped at its own wall time. T3 does not yet
                              # take a stop at this limit as the end of a run: after an 'incore' run it
                              # goes on with the model that RMG left, and runs RMG again if T3 is
                              # restarted. A 'local' (queue) run is submitted again, five times in all,
                              # and then T3 reports a failure
    library_name: T3lib  # optional, name of the RMG libraries T3 creates and saves as output,
                         # default: 'T3lib'. If ARC computes the thermo of a species twice, the first
                         # value stays there, unless ARC marked it as not reliable and the later value
                         # has no mark: then the later one takes its place.
    shared_library_name: T3_shared  # optional, name of RMG libraries (kinetics and thermo) created
                                    # inside the respective RMG database paths that several T3
                                    # concurrent projects may share, default: None. A thermo entry
                                    # that ARC marked as not reliable is not copied there.
    external_library_path: null  # optional, path to an external RMG library to use for saving shared
                                 # libraries, default: None (i.e., use the RMG database path)
    num_sa_per_temperature_range: 3  # optional, if a range of temperatures is given this argument
                                     # specifies how many equally distributed points to generate for
                                     # local SA runs, default: 3. Three or more points include both ends,
                                     # one or two lie inside of the range. Not for 'CanteraIDT' and
                                     # 'CanteraRCM': they take one point per 10 K, evenly in 1/T, but at
                                     # least 2 and at most 25, and with idt_mode: row the two values as
                                     # they are. The other Cantera adapters took these points too before:
                                     # to get them again, give them as a T_list. With this option alone
                                     # the points are as many as it says, but evenly spaced, not in 1/T
    num_sa_per_pressure_range: 3  # optional, same as above for pressures, but evenly in the logarithm: two
                                  # or more points include both ends, one lies in the middle, default: 3.
                                  # Not for 'CanteraIDT' and 'CanteraRCM': they take three points, evenly
                                  # in the logarithm (idt_mode: row as for temperatures)
    num_sa_per_volume_range: 3  # optional, as for temperatures, for volumes, default: 3. Has no effect
                                # today, since no reactor type takes a range of volumes
    num_sa_per_concentration_range: 3  # optional, as for temperatures, for species concentrations,
                                       # default: 3. An ignition delay time takes no range of them: T3 refuses
                                       # the input. Use equivalence_ratios for it: they give the amounts of
                                       # the species with a role, which may then have ranges for RMG.
                                       # With equivalence_ratios, an ignition delay time takes the mean of a
                                       # range of the fuel, and does not use a range of an oxidizer or a
                                       # diluent. T3 warns of it
    modify_concentration_ranges_together: true  # optional, if species concentration is given as a
                                                # range, whether to vary them together (True) or create
                                                # combinations (False). Warning: False may result in
                                                # many slow SA runs. default: True
    modify_concentration_ranges_in_reverse: false  # optional, if concentration is given as a range
                                                   # for two species, whether to vary them inversely
                                                   # (e.g., fuel and oxidizer). default: False

  # sensitivity analysis (optional block, T3 can run w/o SA)
  sensitivity:
    adapter: CanteraConstantTP  # *required* (this is how SA is requested)
                                # Available adapters: 'CanteraConstantTP', 'CanteraConstantHP',
                                # 'CanteraConstantUV', 'CanteraPFR', 'CanteraPFRTProfile',
                                # 'CanteraJSR', 'CanteraIDT', 'CanteraRCM', 'RMGConstantTP'.
                                # Liquid phase reactors: only 'RMGConstantTP', T3 refuses the others
                                # 'CanteraIDT' and 'CanteraRCM' compute ignition delay times only: T3
                                # refuses them beside an observable species. For these times give
                                # global_observables: ['IDT'], whatever the adapter
    atol: 1e-6  # optional, absolute tolerance of the sensitivity coefficients. The default has changed: runs
                # at a given temperature ('CanteraConstantTP', 'CanteraPFR', 'CanteraPFRTProfile',
                # 'CanteraJSR') can pick other species and reactions than before, and can take longer.
                # atol: 1e-6 sets the old tolerance; a value that is set here goes to every adapter.
                # default: None, which is 1e-14 for the closed reactors at a given temperature
                # ('CanteraConstantTP', 'CanteraPFR', 'CanteraPFRTProfile'), 1e-12 for the stirred reactor
                # ('CanteraJSR'), and 1e-6, as before, for all others.
                # 1e-14 protects the ranking of cold runs: at a given temperature the coefficients of a
                # trace radical are about 1, and in ammonia at 700 K only six of the ten leading reactions
                # of H are right at 1e-12, with no error from the solver. It costs time: the largest slowing
                # that was measured, from 1e-12 to 1e-14, is about 2.5 times (heptane, 900 K, 10 bar: 89 s
                # to 224 s). If that is too slow, set a looser value here, e.g. atol: 1e-12, and look at the
                # result of check_coefficients.
                # The stirred reactor stands at its steady state for many residence times, where the solver
                # crawls at a tighter value than 1e-12. At a looser one, the coefficients of a trace in a cold
                # reactor may never stand still, and the run ends with an error (ammonia, 680 K, atol: 1e-6).
                # With the energy on ('CanteraConstantHP', 'CanteraConstantUV', 'CanteraIDT', 'CanteraRCM')
                # the coefficients in the ignition are 200 to 1,000,000, far above such noise, and a tight
                # value can make the solver crawl for hours after the ignition.
                # T3 warns if a value is looser than the default of the adapter that uses it, and if it is
                # so tight that the run may crawl: under 1e-16 for a closed reactor at a given temperature,
                # under 1e-12 for the stirred reactor, and under 1e-9 with the energy on. A run with the
                # energy on that crawls after its ignition, with over a million solver steps left, ends with
                # an error, for 'CanteraConstantHP' and 'CanteraConstantUV' after a second try (see
                # atol_second_try_factor); T3 does not end a slow run at a given temperature.
    rtol: 1e-4  # optional, default: 1e-4
    atol_second_try_factor: 100  # optional, above 1, default: 100. Only for 'CanteraConstantHP' and
                                 # 'CanteraConstantUV': if the solver crawls after an ignition, or stands
                                 # still, T3 makes this run once more from its start, with the atol above
                                 # times this factor. All later conditions of the same simulation run at
                                 # this looser value too, and t3.log gets one warning with both values.
                                 # There is one second try and no third value. The next simulation, e.g. of
                                 # the next iteration, begins at the atol above again.
                                 # At a given temperature there is no second try: the default is tight there
                                 # because a looser value can change the ranking. 'CanteraIDT' and
                                 # 'CanteraRCM' have none either.
                                 # The metadata of SA/sa_coefficients.yml say under looser_run which values
                                 # were used, from which condition on, at how many conditions, and whether
                                 # the coefficients were checked (see check_coefficients).
                                 # If the second try fails too, or if a run at a given temperature stands
                                 # still, T3 has no coefficients of the observables in this iteration. With
                                 # 'IDT' among the global_observables T3 goes on and picks by the ignition
                                 # times alone: t3.log has an error with the reason and names the iteration
                                 # again at its end, and the file has no_coefficients with the reason, and
                                 # no coefficients. Without 'IDT' there is nothing else to pick by, and T3
                                 # ends with the error.
    check_coefficients: true  # optional, default: true. After the simulation, compare the coefficients of
                              # the species and reactions that T3 takes with finite differences: the same
                              # reactor without SA, with each parameter changed up and down. t3.log gets one
                              # line with the number of mismatches and the time it took, and a warning if
                              # there are any. After a first try the choice does not change. After a second
                              # try (see atol_second_try_factor) this check decides: with a mismatch T3 does
                              # not use the coefficients, as if the second try had failed. If it is turned
                              # off, or cannot be made, T3 uses them, and t3.log has a warning that they are
                              # looser and not checked.
                              # At a given temperature, a rate coefficient changes by 1 % and an enthalpy
                              # by 0.1 kJ/mol. For 'CanteraConstantHP' and 'CanteraConstantUV' the changes
                              # are smaller, since 1 % moves an ignition by more than its width, and all
                              # values are divided by the leading one of their condition before they are
                              # compared, so an error that all of them have in common is not seen. The leading
                              # one of each condition at which T3 takes a parameter is compared too, also if
                              # T3 does not take it there, and so is the next one if the leading one would be
                              # alone. One that still has no other to be compared with is counted as not
                              # checked.
                              # A parameter whose own run fails is counted as not checked.
                              # Not done for 'CanteraPFRTProfile', 'CanteraIDT', 'CanteraRCM' and
                              # 'RMGConstantTP'.
    global_observables: ['IDT']  # optional, default: None. IDT = ignition delay time, computed by
                                 # 'CanteraIDT', whatever the adapter. 'ESR' (extinction strain rate) and
                                 # 'SL' (laminar flame speed) are not implemented: T3 refuses them
    SA_threshold: 0.01  # optional, default: 0.01. The smallest size of a coefficient by which T3 takes a parameter.
                        # For an observable x it holds for the reactions alone, by d ln(x) / d ln(k): T3 ranks the
                        # species by the coefficients of their enthalpies without a threshold (see top_SA_species).
                        # For the ignition delay it holds for both, whatever the idt_sa_method: for the reactions by
                        # d ln(IDT) / d ln(k), and for the species by d ln(IDT) / dH, with H in kJ/mol. So at 0.01
                        # T3 takes a species if 1 kJ/mol in its enthalpy changes the ignition delay by about 1 %.
    pdep_SA_threshold: 0.001  # optional, used to determine wells and reactions to calculate thermo
                              # and rates for from a PES of a sensitive reaction, default: 0.001
                              # Pass None to skip PES SA.
    pdep_min_delta_ln_k: 0.001  # optional, the smallest ln(k) response to a PES SA perturbation that
                                # still counts as "sensitive", default: 0.001. Acts as an absolute
                                # floor alongside the relative pdep_SA_threshold, so that denormal
                                # near-zero sensitivity coefficients cannot pass on relative grounds.
    pdep_QM_max_transition_states: 10  # optional, per-iteration budget of uncertain transition
                                       # states admitted to QM across all selected PDep networks
                                       # (networks are admitted most-deserving-first, and a network
                                       # is admitted whole or not at all), default: None (unlimited).
                                       # Must be a positive integer when given; booleans are refused.
    pdep_QM_max_networks: 3  # optional, per-iteration cap on the number of PDep networks admitted
                             # to QM, default: None (unlimited). Must be a positive integer when
                             # given; booleans are refused.
    ME_methods: ['CSE', 'MSC']  # master equation methods for PES SA,
                                # any combination of 'CSE', 'RS', 'MSC', default: ['CSE', 'MSC'].
                                # Case-insensitive; entries are normalized to upper case, which is
                                # the spelling used for the per-method output sub-directory.
    top_SA_species: 10  # optional, used per observable to determine thermo to calculate, default: 10.
                        # With several temperatures or pressures a species takes one place for an observable, by
                        # its largest coefficient over all conditions (at equal values, that of the first
                        # condition): a species that matters at one of the conditions is worth computing.
                        # For ignition times this number is taken at each condition, so over all conditions
                        # there can be more different species.
    top_SA_reactions: 10  # optional, used per observable to determine rates to calculate as well as
                          # thermo of species participating in these reactions, default: 10.
                          # With several temperatures or pressures a reaction takes one place for an
                          # observable, by the same rule as a species above. For ignition times this number
                          # is taken at each condition, so there can be more different reactions.
    max_sa_workers: 24  # optional, max worker processes for brute-force SA in the Cantera IDT
                        # adapter (one perturbation per worker), default: 24.
                        # 1 runs them one by one in T3's own process, without a process pool
                        # (for a container or sandbox that refuses one)
    T_list: [800, 1000, 1200]  # optional, explicit temperature list for SA runs, Units: K, default: None.
                               # These points take the place of the temperatures of all reactors. T3 warns
                               # of points outside of these temperatures, for which the model was
                               # generated. 'CanteraIDT' and 'CanteraRCM' do not read the list, they keep
                               # the temperatures of the reactors, and T3 warns of it
    P_list: [1, 10]  # optional, explicit pressure list for SA runs, Units: bar, default: None.
                     # As T_list, for the pressures. Two values are two points here, and no range

    # Options of the ignition delay time, used if 'IDT' is in global_observables, whatever the adapter:
    idt_criterion: max_dOHdt  # optional, how to define the ignition delay time.
                              # 'max_dOHdt' (default): time of max d[OH]/dt (falls back to d[H]/dt
                              #   if OH is absent from the mechanism)
                              # 'max_dTdt': time of max dT/dt
                              # 'max_radical_dt': auto-detect highest-conc radical, use max d[radical]/dt.
                              #   The coefficients of idt_sa_method: brute_force are those of the species
                              #   that the unperturbed run chose at the point, in each perturbed run too.
                              #   SA/sa_idt_report.yaml names it for each point, under idt_species.
                              # The time lies between the samples of the solver too: T3 takes the highest
                              # point of a parabola through the slopes around the steepest one.
                              # An IDT by a species must lie on the temperature rise of its trace, from
                              # 1 % to 99 % of it, with a margin of 5 % on the times. Else the point is
                              # refused: e.g. in 99.9 % argon OH rises early, with the hydrogen still there.
    idt_sa_method: brute_force  # optional, SA method for IDT.
                                # 'brute_force' (default): perturb each parameter, re-simulate
                                # 'forward': Cantera built-in forward SA (one simulation per condition,
                                #   whose cost grows with the number of reactions and species).
                                #   Cantera gives the coefficients of the watched quantity (OH, another
                                #   radical, or the temperature, by idt_criterion) at the ignition. T3
                                #   turns them into those of the ignition delay, in the units of
                                #   'brute_force': it divides them by -d ln(quantity) / d ln(time) there.
                                #   If the size of this slope is under 0.09, the point has its ignition
                                #   delay but no coefficients, and t3.log has a warning with the point
                                #   and the slope. This does not mean that the delay is not sensitive.
                                #   If no point that ignites has coefficients, T3 stops with an error.
                                #   SA/sa_idt_report.yaml has the slope of each point that ignites, as
                                #   observable_slope.
                                # 'adjoint': deprecated alias of 'forward', runs the same method and warns
    idt_sa_end_slope: 0.1  # optional, forward IDT SA only, above 0 and below 1, default: 0.1. T3 knows the
                           # ignition time of each point from the run without SA. The run with SA ends when
                           # it has reached this time and the slope of the watched series (OH, another
                           # radical, or the temperature, by idt_criterion) has fallen below this part of
                           # its largest value. The ignition time and the coefficients are those of a run to
                           # max_idt; t3.log gets one line per point. null: run to max_idt.
                           # If the steepest rise of the run with SA is over 1 % away from the known time,
                           # the point runs to max_idt, with a warning.
                           # With an atol near 1e-11, the solver can begin to crawl on an ammonia model
                           # before this end, and T3 then ends the run with an error; at the default
                           # atol of 1e-6 this does not happen.
                           # 'CanteraConstantHP' and 'CanteraConstantUV' do not end early: T3 ranks there by
                           # the largest coefficient over the whole time that was asked for.
    idt_sa_top_rop_reactions: 50  # optional, brute-force IDT SA only: perturb, at each working point,
                                  # only the N reactions with the largest |net rate of progress| at the
                                  # ignition of the unperturbed run. T3 picks them for each point in each
                                  # iteration, and re-runs a reaction only at the points that picked it.
                                  # 0 perturbs no reaction. default: None (all reactions).
                                  # Must be an integer >= 0 when given; booleans are refused, and so is
                                  # setting it together with idt_sa_method: forward.
    idt_sa_top_rop_species: 20  # optional, the same for species enthalpies: the N species with the
                                # largest sum of |net rate of progress| over the reactions that hold
                                # them as a reactant or a product (a third-body collider does not count).
                                # 0 perturbs no species. default: None (all species).
                                # Same restrictions as above.
                                # With either key set, points that do not ignite in the unperturbed run
                                # are not re-run, and SA/sa_idt_report.yaml lists what was selected.
    max_idt: 1.0  # optional, integration horizon of every IDT trace (production and both SA
                  # methods), Units: s, default: 1.0. A point whose trace ends while the
                  # mixture is still heating is refused with a warning; raise this to resolve it.
                  # A horizon can also end between two heat-release stages. So if a trace with an
                  # IDT reached under half of the temperature rise at full reaction (chemical
                  # equilibrium), T3 runs this point again to 10 times max_idt, and if needed to
                  # 100 times. It takes the new IDT if it differs by over 1 %, and the
                  # sensitivities of the point are then those of the longer trace. An IDT that
                  # stays does not depend on the end of the trace, but this alone does not make
                  # it that of an ignition (see idt_criterion). If neither longer trace settles
                  # it, the IDT is marked as one that can depend on the end.
                  # Set max_idt well above the longest expected IDT: it saves the longer runs.
                  # Not found are a first stage that itself reaches half of the full reaction,
                  # and an ignition after max_idt at a point that is refused. A point of an
                  # experiment (experimental_idt_path) does not run longer, it gets a mark.
    max_idt_refusal_fraction: 1.0  # optional, from 0 to 1, default: 1, which never fails. The run fails
                                   # when the share of IDT working points without a detected ignition is
                                   # above this limit. The share is taken of all IDT working points of one
                                   # IDT simulation, which is one T3 iteration, not of the whole run.
                                   # The default is 1 because such points can be the right answer: of 25
                                   # temperatures from 650 to 1800 K, stoichiometric n-heptane in air at
                                   # 0.5 bar has 13 without ignition at max_idt 1 s, and 10 at 5 s, by one
                                   # model, of 166 species. Another model can give other numbers.
                                   # Figures/idt_refused_points.yaml of the iteration lists each of these
                                   # points with its condition and reason, also when there is none, and
                                   # t3.log gives their number after the simulation and at its end.
                                   # The file also has stalled_points if the solver stood still in time at
                                   # some point: the samples there are passed over in the search for the
                                   # ignition, and their number is given for each such point.
                                   # If the solver stops with an error at a point, or stands still (500
                                   # steps in a row that move the time by no more than 1e-9 of it), T3 makes
                                   # this run once more at 1/100 of its absolute tolerance, with a warning
                                   # in t3.log, and second_tries in the file lists the point with the
                                   # tolerance used. A run of 'CanteraIDT' or 'CanteraRCM' with
                                   # sensitivities that stands still has no second try: it ends T3 with an
                                   # error.
                                   # partial_ignitions in the file lists each point that ran again to a
                                   # later end (see max_idt): the end, the IDT and the part of full
                                   # reaction of each of its runs, whether the IDT moved, and
                                   # independent_of_end, which is false if the IDT can depend on the end
                                   # of the run. t3.log counts these points after the simulation and at
                                   # its end, and names each one with false. SA/sa_idt_report.yaml has
                                   # the same entries.
    delta_h: 0.1  # optional, enthalpy perturbation for brute-force thermo SA, Units: kJ/mol, default: 0.1
    delta_k: 0.05  # optional, fractional rate perturbation for brute-force kinetics SA, default: 0.05
    adaptive_perturbation: false  # optional, enable adaptive perturbation sizing. When true,
                                  # delta_h scales relative to |H298| and failed workers retry with
                                  # halved perturbation. default: false
    experimental_idt_path: null  # optional, path to a YAML file with experimental IDT data for
                                 # comparison (not optimization). See examples/idt_with_experiment/.
                                 # default: null

    # An unversioned experimental file retains the legacy citation + data[{T, P, phi, idt}]
    # format and nearest-grid comparison under idt_criterion. A version: 1 file instead contains
    # points with explicit IDT units, a normalized list of SMILES mole
    # fractions, apparatus ('shock tube' or 'rapid compression machine'), ignition_definition,
    # optional uncertainty, and source {doi, record}. Each point is simulated directly at its
    # own state. Temperature and pressure are required unless a point has volume_history, where
    # initial_temperature and initial_pressure are required and temperature/pressure are optional
    # stated compressed-state labels. Supported targets: pressure, temperature, OH, OH*, CH, CH*.
    # Supported types:
    # 'd/dt max', 'max', '1/2 max', 'd/dt max extrapolated'. '1/2 max' is half of the rise, midway
    # between the first value of the target and its highest one, so an experiment that means half of
    # the highest value itself is compared with something else, unless the target starts at zero.
    # Missing target species are refused; no ground-state or radical proxy is substituted. A target
    # event that has not resolved by the integration horizon is also refused rather than scored from
    # a truncated trace. So is one that is apart from the heating ('target event apart from the
    # heating'): 'max' on a flat end of the trace, 'max' of a species whose whole rise is less than
    # 1000 times the absolute tolerance of the solver, and an event of a species that is not on the
    # temperature rise (see idt_criterion), which is the time itself, or the steepest sample for
    # 'd/dt max extrapolated'. A highest value is on a flat end if it comes over 5 % later than the
    # time at which the target reaches 99 % of its rise, unless it is a peak of a species: one after
    # which the species falls by more than 1000 times rtol of the RMG model block, as a part of its
    # rise, e.g., by over 0.001 % at the default of 1e-8. If rtol is not from 1e-9 to 1e-6, a peak
    # needs a fall by over 10 %. For each compared point without volume_history, SA/idt_comparison.yaml has
    # the highest temperature rise of the run and part_of_full_reaction, its part of the rise at full
    # reaction. Under a half, the point has partial_ignition: true, and t3.log a warning: the ignition
    # could be the first of two stages. Its simulated IDT and the mean error stay. See
    # experimental_idt_v1.yaml in the example directory for a complete file.

  # uncertainty analysis, UA (optional block). T3 reads and checks this block, and does nothing with it yet
  uncertainty:
    adapter: RMG  # optional, default: None
    local_analysis: false  # optional, local UA using first-order sensitivity coefficients,
                           # default: False
    global_analysis: false  # optional, global UA varying largest sensitive input parameters,
                            # default: False
    correlated: true  # optional, whether to treat input parameters as correlated, default: True
    local_number: 10  # optional, number of reported parameters in local UA, default: 10
    global_number: 5  # optional, number of sensitive input parameters to vary in global UA per
                      # observable, applies independently to species and reactions, default: 5
    termination_time: null  # only necessary for global UA if a termination time wasn't specified in
                            # the RMG reactor
    PCE_run_time: 1800  # optional, time limit for adapting PCE to output, default: 1800, Units: s
    PCE_error_tolerance: null  # optional, target L2 error for PCE, default: None
    PCE_max_evals: null  # optional, max model evaluations for PCE adaptation, default: None
    logx: false  # optional, toggles output between mole fractions and log mole fractions,
                 # default: False

# arguments related to RMG, required
rmg:

  # general
  rmg_execution_type: incore  # optional, 'incore' or 'local', default: None (set from settings.py)
  memory: 15  # optional, RMG memory in GB (for server execution), default: None
  cpus: 16  # optional, number of processes for RMG, default: None

  # database (a required block)
  database:
    thermo_libraries: ['BurkeH2O2', 'DFT_QCI_thermo', 'primaryThermoLibrary', 'CBS_QB3_1dHR']
        # Can be None for auto-completion via chemistry_sets
    kinetics_libraries: ['BurkeH2O2inN2', 'NOx2018', 'Klippenstein_Glarborg2016']
        # Can be None for auto-completion via chemistry_sets
    chemistry_sets: ['primary', 'nitrogen', 'combustion']
        # Chemistry systems for which libraries will be auto-loaded. Can be None.
    use_low_credence_libraries: false  # Whether to use low credence libraries during
                                       # auto-completion, default: False
    transport_libraries: ['OneDMinN2', 'PrimaryTransportLibrary', 'NOx2018', 'GRI-Mech']
        # optional, default: ['OneDMinN2', 'PrimaryTransportLibrary', 'NOx2018', 'GRI-Mech']
    seed_mechanisms: []  # optional, default: []
    kinetics_depositories: default  # optional, default: 'default'
    kinetics_families: default  # optional, default: 'default'
    kinetics_estimator: rate rules  # optional, default: 'rate rules'

  # species (initial mixture) (a required block)
  # concentration units are mole fraction for gas phase and mol/cm3 for liquid phase
  # must specify either 'smiles', 'inchi', or 'adjlist'
  # not specifying 'concentration' is allowed and will result in a 0 initial concentration
  species:
    - label: ethane
      smiles: CC
      concentration: [1, 1.75]  # a concentration range can be defined (a length-2 list)
      reactive: true  # optional, default: True
      xyz: [ethane.log]  # each entry could be a string/dict XYZ format or a file path
      seed_all_rads: ['radical', 'alkoxyl', 'peroxyl']  # radical derivatives for the RMG input
    - label: OH
      smiles: '[OH]'
      observable: true  # optional, will be used as SA observable, default: False
      SA_observable: true  # optional, will be used as an SA observable, default: False
    - label: O2
      smiles: '[O][O]'
      concentration: 3.5
    - label: N2
      adjlist: |
        1 N u0 p1 c0 {2,T}
        2 N u0 p1 c0 {1,T}
      concentration: 13.16  # mole fraction (e.g., 3.5 * 3.76 for air)
      balance: true  # optional, only for gas phase simulations, default: False
                     # The simulations of the sensitivities do not adjust the amount of this species: if
                     # another species has a range, each mixture has the amount given here, and all are
                     # divided by their sum, over 1 (T3 warns of it) and under 1 (T3 does not).
                     # The ranges of other species may together be no wider than the amount given here,
                     # since RMG stops on such an input: T3 refuses it
      # note: 'constant' is only allowed in liquid phase simulations
      # note: no Cantera adapter holds a species constant, and T3 warns of it
      # note: 'solvent' is only allowed in liquid phase simulations

  # fuel / oxidizer / diluent roles (used by the IDT adapter and the equivalence-ratio sweep)
  # For the ignition delay, the species concentrations are recomputed per phi from the fuel
  # concentration, the oxidizer's stoichiometric demand, and the diluent_to_oxidizer_ratio.
  # RMG, the sensitivity adapters, and the flux diagram take 'concentration', so every species with
  # a role needs one (T3 refuses the input otherwise, and gives the amounts for each phi).
  # The equivalence_ratios set the mixtures of the ignition delay only.
  # Exactly one species must carry role='fuel'. Multiple oxidizers / diluents are allowed;
  # oxidizer_fraction must sum to 1 across oxidizers when more than one oxidizer is given.
  #
  # Role-specific field restrictions (setting a field on the wrong role raises a validation error):
  #   equivalence_ratios       — only on role='fuel'    (required for fuel)
  #   oxidizer_fraction        — only on role='oxidizer'
  #   diluent_to_oxidizer_ratio — only on role='diluent'
  # Example below: an NH3 fuel in an O2/N2O oxidizer diluted with N2, with the amounts of phi = 1.0:
  #
  # species:
  #   - label: NH3
  #     smiles: 'N'
  #     concentration: 1.0
  #     role: fuel
  #     equivalence_ratios: [0.5, 1.0, 1.5]  # required on the fuel, drives the phi sweep
  #   - label: O2
  #     smiles: '[O][O]'
  #     concentration: 0.6
  #     role: oxidizer
  #     oxidizer_fraction: 0.8  # fraction of total oxidizer demand carried by this oxidizer
  #   - label: N2O
  #     smiles: 'N#[N+][O-]'
  #     concentration: 0.3
  #     role: oxidizer
  #     oxidizer_fraction: 0.2
  #   - label: N2
  #     adjlist: |
  #       1 N u0 p1 c0 {2,T}
  #       2 N u0 p1 c0 {1,T}
  #     concentration: 3.384
  #     role: diluent
  #     diluent_to_oxidizer_ratio: 3.76  # default 3.76 (air-like); must be above 0. For an undiluted
  #                                      # mixture, leave the diluent out

  # reactors (List[dict]) (a required block)
  # reactor type: 'gas batch constant T P' or 'liquid batch constant T V'
  # at least one termination criterion must be given per reactor
  # having a termination_time is recommended. The SA with a Cantera adapter needs one for each reactor, T3
  # refuses the input otherwise ('CanteraIDT' and 'CanteraRCM' need none, they run up to max_idt)
  # users may specify multiple reactors, but all must be the same phase
  reactors:
    - type: gas batch constant T P
      T: [800, 1750]  # float (single T) or list of two (T range), Units: K. The SA runs each value of a
                      # longer list as it is; for the model give one value or two
      P: 1e0  # float (single P) or list of two (P range), Units: bar. A longer list: see T
      termination_conversion:
        ethane: 0.2
      termination_time: [5, 's']  # allowed units: 'micro-s', 'ms', 's', 'hours', 'days'
      termination_rate_ratio: 0.01
      conditions_per_iteration: 12  # optional, default: 12 (nSims in RMG)
      idt_mode: matrix  # optional, only used by 'CanteraIDT' and 'CanteraRCM', default: 'matrix'. T and P
                        # are those of this reactor, and not the T_list and P_list of the SA
                        # 'matrix' = full T x P x phi cartesian product
                        # 'row'    = zip(T, P, phi) (lists must be same length)

  # model (a required block)
  model:
    # primary tolerances:
    core_tolerance: [0.05, 0.01]  # *required*, float or list (toleranceMoveToCore)
    atol: 1e-16  # optional, default: 1e-16. The absolute tolerance of the solver, for RMG and for T3's
                 # own simulations. A Cantera run with the energy equation on ('CanteraIDT',
                 # 'CanteraRCM', 'CanteraConstantHP', 'CanteraConstantUV') has 1e-20 if this value is
                 # looser, and t3.log says so: at 1e-16 the solver now and then lost the time of the
                 # ignition on one model of 184 species (n-octane, 20 bar, 750.00 to 750.15 K). This is
                 # the tolerance of T3's adapter; RMG gets the value that is set here.
    rtol: 1e-8  # optional, default: 1e-8
    # filtering:
    filter_reactions: true  # optional, default: True
    filter_threshold: 1e+8  # optional, filtering reactions threshold
    # pruning:
    tolerance_interrupt_simulation: [0.05, 0.01]  # optional, set equal to core_tolerance if omitted
    min_core_size_for_prune: 50  # optional, pruning
    min_species_exist_iterations_for_prune: 2  # optional, pruning
    tolerance_keep_in_edge: 0.02  # optional, pruning
    maximum_edge_species: 1000000  # optional, pruning
    tolerance_thermo_keep_species_in_edge:  # optional, thermo pruning
    # staging:
    max_num_species: null  # optional, staging
    # dynamics:
    tolerance_move_edge_reaction_to_core:  # optional, dynamics criterion
    tolerance_move_edge_reaction_to_core_interrupt: 5.0  # optional, dynamics criterion
    dynamics_time_scale: [0.0, 'sec']  # optional, dynamics criterion
    # multiple objects:
    max_num_objs_per_iter: 1  # optional, multiple objects
    terminate_at_max_objects: false  # optional, multiple objects
    # misc:
    ignore_overall_flux_criterion: false  # optional
    tolerance_branch_reaction_to_core: 0.001  # optional
    branching_index: 0.5  # optional
    branching_ratio_max: 1.0  # optional
    # surface algorithm:
    tolerance_move_edge_reaction_to_surface: null
    tolerance_move_surface_species_to_core: null
    tolerance_move_surface_reaction_to_core: null
    tolerance_move_edge_reaction_to_surface_interrupt: null

  # pressure dependence (optional block, gas phase only)
  pdep:
    method: MSC  # *required*, options: 'CSE', 'RS', 'MSC'
    max_grain_size: 2  # optional, kJ/mol, default: 2
    max_number_of_grains: 250  # optional, default: 250
    T: [300, 2500, 10]  # optional, [T_min, T_max, n_points], K, default: [300, 2500, 10]
    P: [0.01, 100, 10]  # optional, [P_min, P_max, n_points], bar, default: [0.01, 100, 10]
    interpolation: Chebyshev  # optional, 'PDepArrhenius' or 'Chebyshev', default: 'Chebyshev'
    T_basis_set: 6  # optional, Chebyshev only, default: 6
    P_basis_set: 4  # optional, Chebyshev only, default: 4
    max_atoms: 16  # optional, default: 16

  # options (optional block)
  options:
    seed_name: Seed  # optional, default: 'Seed'
    save_edge: false  # optional, default: False (saveEdgeSpecies)
    save_html: false  # optional, default: False
    generate_seed_each_iteration: true  # optional, default: True
    save_seed_to_database: false  # optional, default: False
    units: si  # optional, currently only 'si' is supported
    generate_plots: false  # optional, RMG statistics plots, default: False
    save_simulation_profiles: false  # optional, save RMG .csv profiles, default: False
    verbose_comments: false  # optional, verbose chemkin comments, default: False
    keep_irreversible: false  # optional, default: False
    trimolecular_product_reversible: true  # optional, default: True
    save_seed_modulus: -1  # optional, save seed every n iterations (-1 = last only), default: -1

  # species constraints (optional block)
  species_constraints:
    allowed: ['input species', 'seed mechanisms', 'reaction libraries']  # optional
    max_C_atoms: 10  # required
    max_O_atoms: 10  # required
    max_N_atoms: 10  # required
    max_Si_atoms: 10  # required
    max_S_atoms: 10  # required
    max_heavy_atoms: 10  # required
    max_radical_electrons: 2  # required
    max_singlet_carbenes: 1  # optional, default: 1
    max_carbene_radicals: 0  # optional, default: 0
    allow_singlet_O2: true  # optional, default: True in T3 (False in RMG)

# arguments related to QM calcs, required to run QM calcs, otherwise T3 will only spawn RMG
qm:
  # currently only ARC is supported
  # All legal ARC arguments are allowed here
  # If 'species' or 'reactions' are specified, ARC will be spawned prior to RMG (iteration 0)
  adapter: ARC
  # any legal ARC argument can come here, for example:
  opt_level: wb97xd/def2tzvp
  freq_level: wb97xd/def2tzvp
  # Do not use adaptive_levels for rate coefficients before ARC's next release.
  adaptive_levels:
    - atom_range: [1, 6]
      levels:
        opt freq: wb97xd/def2tzvp
        sp: ccsd(t)-f12/aug-cc-pvtz-f12
    - atom_range: [7, 30]
      levels:
        opt freq: wb97xd/def2tzvp
        sp:
          method: dlpno-ccsd(t)
          basis: def2-tzvp
          auxiliary_basis: def2-tzvp/c
    - atom_range: [31, 'inf']
      levels:
        opt freq: wb97xd/def2tzvp
        sp: wb97xd/6-311+g(2d,2p)
  species:
    - label: vinoxy
      smiles: C=C[O]
```
