# Output

After running a project, the local project folder will contain the following directory tree
(**bold** represents folders, *italics* represents files):

- *t3.log*: Details of all project execution procedures.
- *t3_restart.yml*: T3 restart file. T3 can resume from this if interrupted.
- **iteration_x**:
    - *thermo_jumps.yaml*: The species whose two NASA7 polynomials miss each other at their switch temperature by too much to be
      joined, with the jumps of cp/R, h/RT and s/R (written when T3 loads the Cantera model for a simulation or a flux diagram).
      Smaller jumps are removed in memory; RMG's model file is not changed.
    - **RMG**:
        - *input.py*: The RMG input file for iteration x (automatically written by T3).
        - *RMG.log*: The RMG log file for iteration x.
        - *chem_annotated.inp*: The Chemkin mechanism file with annotated reaction sources.
        - *species_dictionary.txt*: Species adjacency list dictionary.
        - **chemkin**: Additional Chemkin files (transport, species).
        - **solver**: RMG simulation profiles (if `save_simulation_profiles` is enabled).
    - **SA** (if sensitivity analysis is enabled):
        - *sa_coefficients.yml*: Sensitivity analysis results in YAML format.
        - **solver**: Raw SA output files (CSV format for RMG adapter).
    - **ARC** (if QM calculations are performed):
        - *restart.yml*: The ARC restart file for iteration x.
        - *arc.log*: The ARC log file for iteration x.
        - **calcs**: All spawned jobs sorted by species name (including transition states).
        - **output**: Additional ARC output files and folders.
    - *arc_started.marker*: Says that T3 started the ARC run of iteration x (written directly before ARC executes).
    - *arc_finalization_complete.marker*: Says that T3 processed the results of this ARC run.


## Key output files

### The generated mechanism

The final Chemkin mechanism is in the last iteration's RMG folder:

```
iteration_N/RMG/chem_annotated.inp
iteration_N/RMG/species_dictionary.txt
```

These files can be used directly in Cantera, CHEMKIN, or other tools.

### Sensitivity analysis results

SA results are saved in YAML format:

```
iteration_N/SA/sa_coefficients.yml
```

This file contains the SA coefficients for each observable species, organized
per condition. It can be loaded in Python:

```python
from t3.common import sa_dict_from_yaml
from arc.common import read_yaml_file

raw = read_yaml_file('iteration_0/SA/sa_coefficients.yml')
sa_dict = sa_dict_from_yaml(raw)

if sa_dict is None:
    print(f"No coefficients: {raw['metadata']['no_coefficients']}")
else:
    # Access kinetics SA for the first condition
    kinetics = sa_dict['kinetics'][0]
    for observable, reactions in kinetics.items():
        print(f'{observable}: {len(reactions)} sensitive reactions')
```

The `metadata` of the file name the adapter, the iteration and the observables. Two more entries are there only if
something went wrong in the simulation:

- `looser_run`: The solver crawled or stood still, and from one condition on the simulation is a second try with a
  looser absolute tolerance (see `atol_second_try_factor` in the input reference). The entry has the first tolerance and
  the one used, the first condition that used it, the number of such conditions, and whether the coefficients were
  checked.
- `no_coefficients`: The reason why this iteration has no coefficients of the observables, e.g., the second try failed
  too. The file then has no `conditions`, and `sa_dict_from_yaml()` returns `None`.

### T3 libraries

T3 creates RMG-compatible thermo and kinetics libraries from the QM calculations.
These are stored in the RMG database path under the name specified by `library_name`
(default: `T3lib`).


## Restarting a project

T3 automatically detects existing iteration folders and resumes from where it left off.
Simply re-run T3 in the same project directory:

```bash
python ~/Code/T3/T3.py input.yml
```

T3 will scan for `iteration_*` folders and continue from the latest completed iteration.
This includes the last RMG run, the one that T3 does after the final iteration to put the latest calculations into the model.

If an ARC run ended while T3 was down, T3 takes up its results and goes on at the RMG run of the next iteration.
In a folder of an older T3, which has no `arc_started.marker`, T3 may not be able to tell whether the results were processed; it then does not take them up and logs a warning.
Do not remove the two marker files from an iteration folder.
If ARC's log or its whole folder was removed after T3 took the results, T3 goes on at the RMG run of the next iteration.

The same holds for the ARC run of iteration 0: T3 takes up its results or resumes it, and goes on at the RMG run of
iteration 1.
If an older T3 started iteration 0, its results cannot be taken up; T3 logs a warning and starts from scratch, which
computes the species and reactions of the `qm` block again in the same folder.

If T3 stops while ARC is still being set up, before any job is submitted, there is no `arc_started.marker` and no warning about this start; T3 asks for the same species and reactions again at the next start.
If T3 stops after it started ARC and before ARC wrote its *restart.yml*, the next start of T3 starts this ARC run again from *ARC/input.yml* and logs a warning: jobs that were submitted before T3 stopped may run a second time on the server.

T3 does not ask again for a species or a reaction that it asked for before and that ARC did not compute (its status stays *Pending*); it names each of them in a warning, and starts ARC only if there is something new to compute.
To have them computed, remove both *species.yml* and *reactions.yml* from the project folder and start T3 again: T3 then forgets the status of every species and reaction, also of those that were computed or that failed, and asks ARC for all that it selects from the latest model; if T3 already did its last RMG run, also raise `max_T3_iterations`; if T3 goes on in the latest iteration, the new ARC run writes over the files in the ARC folder of that iteration.
The exception is a species that takes part in a new reaction: ARC needs all species of a reaction in the same run, so T3 gives such a species to ARC again, whatever its status, and ARC computes it again. The log says so, and the report at the end of *t3.log* names each of these species with the iterations.
