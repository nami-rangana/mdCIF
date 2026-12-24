# Provenance from MD run files (`mdsho provenance`)

`mdsho provenance` drafts the `simulation:` block of a provenance YAML from files an MD run has
already written: control files, logs, topologies, trajectories, restart and checkpoint files.
It also writes a report giving the source and confidence of every value.

The tool reads values; it never guesses them. A value that no file states stays empty.
Conflicting evidence is either left empty or flagged for review. Python scripts are parsed with
`ast` and never run. Pickles are never loaded.

With `--pdb ID` (and `--mddb ACC`) it also fills `system:` and `dataset:` from public databases;
see [Dataset and system from databases](#dataset-and-system-from-databases).

A worked tutorial, from the GB1 run folder to an MDShO file, with which files to keep for
every engine: [`examples/create/6_provenance/`](../examples/create/6_provenance/6_provenance.ipynb).

The code is in `src/mdsho/runprov/`. The file parsers come from
[mddbmeta](https://github.com/ImeCMR/mddbmeta), pinned at `4991dfb` (see
[Relation to mddbmeta](#relation-to-mddbmeta)).

## Quick start

```bash
# mddbmeta is the only extra dependency (its own openmm/parmed deps are not needed)
pip install --no-deps "mddbmeta @ git+https://github.com/ImeCMR/mddbmeta@4991dfb18ed53707d4d95afd34a2ac4265cbf07b"

mdsho provenance RUN_DIR -o provenance.yaml          # also writes provenance_report.md
mdsho provenance prod1.in prod1.out leap.log -o p.yaml   # or list the files yourself
mdsho provenance RUN_DIR -o p.yaml --report p.json   # machine-readable report
mdsho provenance RUN_DIR -o p.yaml --exclude 100cont --engine amber --max-depth 2 --force
```

The command accepts any mix of directories and files. Directories are searched up to
`--max-depth` levels deep (default 4). Symlinked directories are not followed. Hidden folders
and `__pycache__` are skipped.

Existing files are overwritten only with `--force`. The command exits with code 2, writing
nothing, in two cases:

- no control or log file of a supported engine is recognised;
- files of two engines are found. Choose one with `--engine`, or pass only that run's files.

From Python:

```python
from mdsho.runprov import extract
ex = extract(["RUN_DIR"])           # ExtractionError if no engine, or two
ex.values()                         # the simulation block, dictionary values (None = unknown)
ex.labels()                         # the same fields as the run files name them
ex.results["length"].chosen         # Evidence: value, source, locator, method, confidence
ex.write_yaml("provenance.yaml"); ex.write_report("report.md")
```

## Dataset and system from databases

`mdsho provenance [RUN_DIR] --pdb 3GB1 [--mddb MD-...]` (Python: `mdsho.autoprov.draft`) adds,
after the run files, what public databases hold. The code is in `src/mdsho/autoprov.py` (the
draft) and `src/mdsho/databases.py` (the look-ups).

| Field | From | Confidence |
|---|---|---|
| `system.reference_PDB_id` | `--pdb` (or the one PDB ID of the `--mddb` entry) | high (medium from the MDDB) |
| `system.name` | the PDB entry's polymer entities matched by the simulated chains: UniProt name + fragment (`Immunoglobulin G-binding protein G, B1 domain`) | medium; low when no chain matches |
| `system.composition` | chains, waters and ions counted in the run's topology (MDAnalysis: prmtop, psf, tpr, gro, pdb) or a tleap `sequence`, named after the matched PDB entities, plus the solvent (`water_model`) | medium; low from the PDB entry alone |
| `system.source_structure` | tleap input: `loadpdb X.pdb` or `sequence { ... }` | medium |
| `dataset.authors`, `trajectory_database`, `trajectory_accession` | the MDDB entry given with `--mddb` | medium / high |
| `dataset.title` | `--mddb` entry, else composed: `<name> (PDB <id>): <engine> <force field>, <sampling>` | medium / low (to review) |
| `simulation.*` | the `--mddb` entry, only where the run files gave nothing; disagreements go to review | medium |

The simulated sequence is compared with each entity of the entry (identical, a stretch of it, or
point differences such as `T25A`); under 90% identity the entry is flagged for review.

**Related entries** of the same protein (the entry's UniProt accessions) are listed in the report
and printed, never copied: MDDB projects (`filter=uniprotId=eq=...;pdbId=eq=...`) and PDB-IHM
integrative entries (RCSB search, `structure_determination_methodology = integrative`; RCSB
indexes the PDB-IHM archive). The trajectory's authors and DOI are in no database unless it was
deposited (`--mddb`).

The values are shown as they are found: printed one per line in a terminal, a table updated in
place in a notebook (`draft(..., show=False)` turns it off). A database that cannot be reached
is recorded under "Not reached" and the YAML is still written; an unknown `--pdb` / `--mddb`
accession exits with code 2. Only public accessions (the PDB ID, UniProt accessions, the MDDB
accession) are sent. Endpoints: `data.rcsb.org/graphql`, `search.rcsb.org/rcsbsearch/v2/query`,
`mdposit.mddbr.eu/api/rest/v1/projects` (checked 2026-11-27). Tests use recorded answers
(`tests/data/dbprov/`, `tests/test_autoprov.py`).

## Files each engine needs

**Minimum** is enough for a partial result: any one group in that column will do. **Adds**
lists what each further file contributes. When a role is missing, the report says so; it never
assumes a value that file would have given.

| engine | minimum (partial result) | adds for complete provenance |
|---|---|---|
| **AMBER** (sander, pmemd) | **mdout** alone: version, executable, the echoed input, the resolved CONTROL DATA, achieved time. **Or the mdin**: settings only, with no version and no achieved length. | **tleap input or `leap.log`**: force field and water model (a prmtop does not record them). **prmtop**: box, water residues. **NetCDF trajectory**: frame interval and achieved time. **mdinfo**: the latest time when the mdout is still buffered. **Restart files** (rst7, ncrst): continuity between segments. **groupfile + `rem.log`** (replica exchange): exchange type, replica count, temperature ladder. **ParmEd script**: hydrogen mass repartitioning, and the link from the tleap topology to the one the run used. |
| AMBER + MELD (`-rem 6`, pmemd port) | as AMBER, plus the groupfile or `rem.log` | **`restraints.indxf`**: TSCALE ladder (scheme, α range). **`meld.adapt.log`**: adaptive ladder. **DISANG file**: named in details. |
| **GROMACS** | **md.log** alone: version, every resolved Input Parameter, the 3×3 `ref-p`, achieved steps and time, command line. **Or the .mdp**: settings only. | **`topol.top`** and its `#include`s: force field and water model. **.xtc/.trr**: frame interval and achieved time. **.tpr**: header only (version, atoms). **.gro**: box. **.cpt**: marks a continuation (not parsed). **`plumed.dat`**: needed when the run used `-plumed`. |
| **NAMD** | **The log** (`Info:` lines): version, platform, timestep, thermostat, target pressure, parameter files, steps run. **Or the config**: Tcl `set` variables are substituted; nothing else is evaluated. | **psf**: water residue names. **CHARMM parameter and stream files** named in the config: force field. **.dcd header**: frame interval. **.xsc/.coor/.vel**: restart files (listed only). **colvars file**: when `colvars on`. **tleap files**: needed for `amber on` runs. |
| **OpenMM** | **The run script**, read statically: force field XMLs, integrator, barostat, reporters, `step()` counts | **StateDataReporter CSV**: achieved steps and time, and the timestep (ΔTime/ΔStep). **Serialized System/Integrator/State XML**: `openmmVersion` (the only source of the version), barostat pressure, step size, temperature. **DCD/XTC**: frame interval. **The topology the script reads** (prmtop/psf/top) and its build files. **`.chk`**: listed, binary, not read. |
| **MELD** (OpenMM) | **`setup_meld.py`**, read statically: replicas, steps, builder options (force field, solvent, timestep flags), `RunOptions(timesteps=)`, temperature scaler | **`Logs/remd_*.log` or `remd.log`**: MELD and OpenMM_Meld versions, steps completed, platform. **`Data/Blocks/block_*.nc`**: replica count and alphas (needs netCDF4). **`Data/*.dat`**: these are pickles; they are listed but **never read**, so a setting stored only there stays unknown. |

## Field mapping

The run files are read for the fields below, in Amber units (temperature in K, pressure in bar,
timestep, length and frame interval in ps, cutoff in Å; `mdsho.units` converts nm, fs, ns and
atm). Sources are listed in order of preference.

Each value is kept as the files name it (the *label*: `LangevinMiddleIntegrator`, `V-rescale`,
`amber14-all.xml`), and the YAML gets the dictionary's value for it (`Langevin-BAOAB`, `Bussi`,
`ff14SB`; see [spec/dictionary.md](spec/dictionary.md)). The terminal shows both when they
differ: `thermostat  Bussi (V-rescale)`. A label that matches no dictionary value is written as
`other` with the label as its `*_details`, and the report lists it for review.

| field | AMBER | GROMACS | NAMD | OpenMM | MELD (OpenMM) |
|---|---|---|---|---|---|
| `engine`, `engine_version` | mdout banner `Amber 24 PMEMD`, executable basename, `multipmemd` / `multisander` for groupfile runs: e.g. `24 (pmemd.cuda.MPI, multipmemd)` | log `GROMACS version` (verbatim); tpr header (low) | `Info: NAMD 2.14b1 for <platform>` | XML `openmmVersion` | `Meld version is …` |
| `force_field` → `force_fields` rows | leaprc names (`source`, `> source` echo, the leaprc header comment) in tleap files | `#include "<ff>.ff/forcefield.itp"` | `Info: PARAMETERS` / config `parameters` → CHARMM36m … | `ForceField(...)` XMLs; `CharmmParameterSet`; template generators | `AmberOptions(forcefield=)` → leaprc |
| `water_model` → `solvent_type` + `water_model` or `implicit_solvent_model` | `leaprc.water.*`, `solvateBox … XBOX`; `igb` → implicit `GB-Neck2` (details `igb=8, mbondi3 radii`; radii from the mdout, or `set default PBradii`); `igb=6` → vacuum | water `.itp` include; `implicit-solvent` | psf `TIP3` (+ water stream file) → `TIP3P-CHARMM`; `GBIS` → implicit | water XML (`tip3pfb` → TIP3P-FB); `implicit/*.xml` or `implicitSolvent=` → implicit | `solvent_forcefield`, or `implicit_solvent_model` → implicit |
| `sampling_method` | `-rem 1` T-REMD, `3` H-REMD, `-1` multidimensional, `6` + `meld=1` MELD; `igamd` GaMD; `iamd` aMD; `plumed=1` | `-replex` (T-REMD / λ), `-plumed` (metadynamics / OPES / PLUMED), `awh` | `accelMD` (aMD / GaMD), colvars metadynamics | `Metadynamics`, `AMDIntegrator`; PLUMED / CustomCVForce / openmmtools only flagged | MELD |
| `ensemble` | `ntt`, `ntb`, `ntp` (NVT, NPT, NVE, NPH) | integrator, `tcoupl`, `pcoupl`; semi-isotropic with zero xy compressibility → NPAT | thermostat/barostat `Info` flags; `useConstantArea` → NPAT | integrator class + barostat (membrane barostat: left empty, flagged) | Langevin; NPT if `enable_pressure_coupling` |
| `temperature` (K) | `temp0` (only with `ntt>0`) | `ref-t` (when every group agrees) | `LANGEVIN TEMPERATURE` etc. | integrator / Integrator XML temperature | `ConstantTemperatureScaler` |
| `pressure` (bar) | `pres0` with `ntp>0` | `ref-p` 3×3 diagonal | `TARGET PRESSURE IS x BAR`, `langevinPistonTarget` | `MonteCarloBarostat` pressure (script `1*atmosphere` → 1.01325 bar; XML in bar) | `pressure` when coupling is on |
| `timestep` (ps) | `dt` | `dt` | `timestep` (fs) × 0.001 | `stepSize`; ΔTime/ΔStep from the CSV | `use_big_timestep` → 0.0035, `use_bigger_timestep` → 0.0045, both False → 0.002 (MELD's builder table) |
| `length` (ps) | achieved: last frame time / mdinfo / last mdout record, minus the begin time (`begin time read from input coords`) | last energy record or last frame minus `tinit` / checkpoint time | completed `run` steps × timestep | last CSV `Time (ps)` minus the start | last exchange step × `timesteps` × dt |
| `frame_interval` (ps) | `ntwx` × dt; median Δt of the NetCDF | `nstxout-compressed` (else `nstxout`) × dt; median Δt of the xtc | `dcdfreq` × timestep; DCD header NSAVC × DELTA | reporter interval × dt; DCD header | `timesteps` × dt (one frame per exchange) |
| `num_replicas` | `rem.log` ladder rows / first exchange block; groupfile lines; `-ng` | `-multidir` count | — | — | `N_REPLICAS`; data-store dimension |
| `thermostat` | `ntt` (0 none, 1 Berendsen, 2 Andersen, 3 Langevin, 9 OIN, 10 SINR, 11 Bussi) | `tcoupl`; `integrator = sd` → Langevin | `Info` flags (Langevin, velocity reassignment, …) | integrator class (`LangevinMiddleIntegrator` → Langevin-BAOAB), `AndersenThermostat` | Langevin |
| `barostat` | `barostat` (1 Berendsen, 2 Monte Carlo) with `ntp>0` | `pcoupl` | `Info` flags (Langevin piston, Berendsen) | barostat class (`MonteCarloBarostat` → Monte-Carlo) | — |
| `electrostatics`, `nonbonded_cutoff` (Å) | `ntb` → PME, `igb` → generalized Born; `cut` | `coulombtype`; `rcoulomb` (nm × 10) | `Info: PME`; `Info: CUTOFF` | `createSystem(nonbondedMethod=, nonbondedCutoff=)`; `implicitSolvent` → generalized Born | — |
| `constraints` | `ntc` (1 none, 2 h-bonds, 3 all-bonds) | `constraints` (mdp) | `rigidBonds` | `createSystem(constraints=)` | — |
| `hydrogen_mass_repartitioning` | ParmEd `hmassrepartition` that made the run's topology | — | — | `createSystem(hydrogenMass=)` | — |
| `box_type` | prmtop `IFBOX` | — | — | — | — |

The settings behind a structured item go to its `*_details` key when they add something:
`thermostat_details: Langevin thermostat (ntt=3, gamma_ln=2 ps^-1)`,
`constraints_details: SHAKE on bonds to hydrogen (ntc=2)`. Text that only names the value
again (`MonteCarloBarostat`, `constraints=HBonds`) is dropped. The free-text `details`, which
becomes the IHM step's description, keeps what has no item: the exchange period, the
temperature ladder, the MELD restraint files. It is built only from extracted facts. Run
scripts are never copied into it, so, for example, a `--mail-user` address in a batch script
stays out of the outputs.

The tool never fills `dataset` (title, authors, DOI or accession) or `system` (name, source
structure, reference PDB entry, composition). The analysis, clustering and modes choices stay
yours as well. The YAML writes these blocks as empty strings or `null`; `mdsho build` then
falls back to its defaults.

## How values are chosen

Every value is recorded as an *evidence* item:

- the value, in Amber units;
- the value as stated, with its own unit (`raw`);
- the file and the place in it (`locator`);
- the method: `trajectory`, `log`, `computed`, `input` or `inferred`;
- the confidence.

| confidence | meaning |
|---|---|
| high | stated by a file the engine wrote (log, serialized XML, trajectory header), or computed only from such values |
| medium | stated in an input, control file or script: what was requested |
| low | heuristics: a stage chosen by file name, a water model guessed from residue names, `num_replicas = 1` because a single run was found, a frame spacing in a post-processed (e.g. cpptraj) copy |

The rules for resolving them:

- **No engine defaults.** When a keyword is missing (and no log echoes the resolved value),
  the field stays empty and the report notes it. For example, `ntt` missing from an mdin with
  no mdout does not become Amber's default of 0.
- **Conflicts.** Values are compared after unit conversion: within 1e-6 relative, and for
  `length` within one output interval.
  - When the confidences differ, the higher one wins, and the case is listed for review as a
    *resolved* conflict ("310 from prod1.in overruled by prod1.out").
  - When the top confidences are equal and the values differ, the field stays empty: an
    *unresolved* conflict.
  - Among equally confident sources that agree, the order of preference is trajectory, then
    log, then computed, then input.
- **Planned vs achieved length.** A planned length (nstlim × dt × numexchg, nsteps × dt, `run`
  steps, `step()`) is never written. It appears as a note ("the run reached 403.65 of 500 ns
  planned"). With no log or trajectory, `length` stays empty and the plan is shown.
- **`sampling_method: unbiased`** is written only when a file that would show a method was read
  (an mdout, md.log, NAMD config, or the OpenMM script). A bare mdin cannot show `-rem`.
- **Replica exchange temperature.** When the replicas run at different temperatures,
  `temperature` stays empty. The ladder goes into details and is listed for review: the right
  value depends on the replica analysed, or on reweighting to a reference temperature
  (`mdsho reweight`, which offers 300 K).
- **Stages.** Each run segment is classified from its settings:
  - minimization: `imin=1`, `integrator = steep`, `minimize`;
  - heating: a `&wt TEMP0` ramp, `tempi` below `temp0`, annealing, or temperature changes;
  - equilibration: `ntr=1`, `-DPOSRES`, harmonic constraints, restraint forces;
  - production: everything else.

  Production candidates are combined when they are contiguous in time (prod1 → prod2). A
  replica-exchange group is one segment. Otherwise a `prod` file name decides, at low
  confidence. If neither applies, all candidates are used and only the values they agree on
  are kept. A segment whose log has no MD records (e.g. a continuation that never started) is
  listed and not counted.
- **Engine choice.** Shared formats (prmtop, pdb, psf, dcd, xtc, NetCDF, tleap files) never
  choose the engine: only engine-specific control and log files do.
  - A file whose content two engines claim with similar scores is marked *ambiguous* in the
    report.
  - Extensions alone (`.log`, `.xml`, `.nc`, `.dat`, `.out`, `.py`) do not identify a file:
    every file is identified by its first 4 KB (magic numbers, banners, keywords).

## Safety and privacy

- Python scripts (OpenMM run scripts, MELD setup scripts) are parsed with `ast`. Only literals,
  arithmetic and OpenMM unit names are evaluated. Tcl configs and shell scripts are read as
  text. Nothing is executed.
- Files that start with the pickle magic bytes (MELD `Data/*.dat`) are never loaded. mddbmeta's
  MELD topology export, which unpickles `system.dat`, is not used, and neither is its
  `pipeline.discover`, which writes into MELD run directories.
- Nothing under the scanned folders is written. The tests check that file names, sizes and
  modification times are unchanged.
- A very large mdout (a 500 ns REMD rung is about 170 MB) is read only in its first 1 MB and
  last 256 KB. From a NetCDF trajectory only the `time` variable (and the first cell row) is
  read.

## Outputs

**`provenance.yaml`** has the same layout as `examples/provenance_template.yaml` and loads with
`mdsho.provenance.load_provenance`:

- `simulation` holds the extracted values, with `null` for unknown;
- `dataset` and `system` hold what the run files (source structure, composition) and, with
  `--pdb` / `--mddb`, the databases give; the rest is empty;
- `analysis`, `clustering` and `modes` are `null`.

A header comment points to the report.

**The report** (`<output>_report.md`, or `.json` with `--report x.json`) has these sections:

- **Values:** every field with its value, unit, status, confidence, method, source and notes,
  followed by all the evidence considered;
- **Dataset and system:** the PDB entry, the simulated system, each value with its source,
  the sequence checks; **Related entries:** MDDB and PDB-IHM entries of the same protein;
- **For review:** resolved and unresolved conflicts, ladders, ambiguous production;
- **Not found:** each missing field and why, with the files that would supply it;
- **Run segments:** stage, reason, times, replicas, whether used;
- **Files:** role, format, how each was detected, and whether it was read, not needed, not
  used (and why), unrecognised or deliberately not read. Numbered series are collapsed;
- **Limits:** what this engine's extractor cannot do.

## Verified examples

The extractors were first checked on HiPerGator on 2026-11-27, on the full GB1 MELD run and on
tiny runs made for the purpose: a solvated ACE-ALA-GLY-ALA-NME with sander (min → heat → equil
→ prod1 → prod2), GROMACS 2022.3 (em → nvt with position restraints → md), NAMD 2.14b1 with
`amber on`, and OpenMM 7.7. The outputs below are from the trimmed copies of those runs in
`tests/data/runprov/` (see its README), run on 2026-12-17 with the 1.0 fields.

**GB1 MELD run** (pmemd.cuda.MPI, `-rem 6`, 30 rungs, plus the aborted `100cont/`; the copy
keeps the logs, not the trajectories):

```
$ mdsho provenance tests/data/runprov/amber_meld_3gb1 -o gb1_run.yaml
engine: AMBER (66 control/log file(s) of amber: meld.groupfile (groupfile), meld.mdin.001 (mdin), ...)
production: one production candidate: meld.groupfile
simulation:
  engine                       AMBER                                      high   meld.mdout.001 [banner]
  engine_version               24 (pmemd.cuda.MPI, multipmemd)            high   meld.mdout.001 [banner / Executable path]
  force_field                  ff19SB                                     high   leap.log [source leaprc]
  water_model                  implicit: GB-Neck2 (igb=8, mbondi3 radii)  high   meld.mdout.001 [CONTROL DATA]
  sampling_method              MELD: temperature + Hamiltonian replica ex high   meld.mdout.001 [CONTROL DATA]
  ensemble                     NVT                                        high   meld.mdout.001 [CONTROL DATA]
  temperature                  —
  pressure                     —
  timestep                     0.004 ps (4 fs)                            high   meld.mdout.001 [CONTROL DATA]
  length                       403650 ps (403.65 ns)                      high   meld.mdinfo.001 [NSTEP/TIME(PS)]
  frame_interval               2 ps                                       high   meld.mdout.001 [CONTROL DATA]
  num_replicas                 30                                         high   rem.log [ladder rows]
  thermostat                   Langevin                                   high   meld.mdout.001 [ntt]
  barostat                     —
  electrostatics               generalized-Born                           high   meld.mdout.001 [igb]
  nonbonded_cutoff             —
  constraints                  h-bonds                                    high   meld.mdout.001 [ntc]
  hydrogen_mass_repartitioning True                                       medium HMR.in [hmassrepartition]
  box_type                     —
  details                      exchange attempts every 50 ps; temperature ladder 300.00-550.00 K over 30 rungs (geometric, TSCALE alpha 0-0.3, restraints.indxf); MELD restraints (restraints.indxf, restraints.disang)
14/19 fields filled, 5 empty, 1 item(s) to review
  review: replica exchange temperature ladder 300.00-550.00 K (30 rungs): temperature is left empty; it depends on the replica you analyse or on reweighting to a reference temperature
...
```

The YAML gets the dictionary values: `sampling_method: MELD`, `solvent_type: implicit`,
`implicit_solvent_model: GB-Neck2` with details `igb=8, mbondi3 radii`, a `force_fields` row
`ff19SB`, `thermostat_details: Langevin thermostat (ntt=3, gamma_ln=2 ps^-1)`.

- Every value equals the hand-written `examples/create/1_basic/provenance.yaml`, except:
  - `temperature`, which is left empty for a ladder;
  - the wording of the details;
  - `electrostatics`, which only the draft fills.
- The force field is high confidence because `leap.log` saved `3gb1.prmtop`, and `HMR.in`
  turned that into `3gb1_HMR.prmtop`, the run's topology.
- The report records the plan: "the run reached 403650 ps (403.65 ns) of 500000 ps (500 ns)
  planned".
- `100cont/` is listed as a continuation with no MD records, and is not counted.
- On the full run (HiPerGator, 200 files), the length came from the last frame of
  `meld.nc.001`, with the same value.

**Copy of the GB1 run** (`examples/data/3gb1/meld`: only `meld.mdin.001`, the groupfile, the
`rem.log` header, `leap.in` and `meld.nc.001`):

- the same values, except that the timestep, ensemble and water model are medium confidence
  (from the mdin), and so is the force field (from `leap.in`; there is no `leap.log`);
- `engine_version` stays empty, because there is no mdout;
- the length comes from the trajectory, whose first frame sits one interval after t = 0.

**Tiny runs** (the terminal lines that differ between engines; the run files' own names in
parentheses):

| field | AMBER (sander) | GROMACS | NAMD | OpenMM |
|---|---|---|---|---|
| production | prod1 + prod2 (contiguous) | md.log | md.log | run_md.py |
| engine_version | 26 (sander) | 2022.3-dev-20220902-… | 2.14b1 (Linux-x86_64-verbs-smp) | 7.7 (state.xml) |
| force_field, water_model | ff14SB, TIP3P (leap.log, high) | ff99SB-ILDN, TIP3P (topol.top, medium) | — (`amber on`, no tleap files) | ff14SB, TIP3P-FB (script, medium) |
| sampling_method | unbiased (none) | unbiased (none) | unbiased (none) | unbiased (none) |
| ensemble, temperature, pressure | NPT, 300 K, 1 bar | NPT, 300 K, 1 bar (ref-p 3×3) | NPT, 300 K, 1.01325 bar | NPT, 300 K, 1.01325 bar (system.xml) |
| timestep, length, frame_interval | 0.002 ps, 4 ps (prod1 + prod2), 0.2 ps | 0.002 ps, 2 ps (md.xtc), 0.2 ps | 0.002 ps, 1 ps, 0.1 ps (DCD header) | 0.004 ps, 4 ps (log.csv), 0.4 ps (DCD header) |
| thermostat | Langevin | Bussi (V-rescale) | Langevin | Langevin-BAOAB (LangevinMiddleIntegrator) |
| barostat | Monte-Carlo (Monte Carlo) | C-rescale | Langevin-piston (Langevin piston) | Monte-Carlo (MonteCarloBarostat) |
| electrostatics, cutoff | PME, 9 Å | PME, 10 Å | PME, 9 Å | PME, 9 Å |
| constraints | h-bonds | h-bonds | h-bonds | h-bonds (HBonds) |
| hydrogen_mass_repartitioning | — | — | — | True (createSystem hydrogenMass) |
| filled | 17/19 | 17/19 | 15/19 | 18/19 |

**Sander T-REMD fixture** (`tests/data/remd_trem_2f4k`: mdins, groupfile, `rem.log`, cpptraj
copies of the trajectories, no mdout):

- AMBER (medium); T-REMD and 6 replicas (from `rem.log`, high); `implicit: GB-OBC(II)
  (igb=5)`; NVT; 0.002 ps; Langevin; generalized Born; h-bonds;
- `frame_interval` 0.5 ps: the mdin's `ntwx` × dt overrules the 20 ps spacing of the cpptraj
  copy (low), and the report lists this as a resolved conflict;
- `temperature` stays empty (ladder of 300–345 K);
- `engine_version`, `force_field` and `length` stay empty, and the report names the missing
  mdout and tleap files.

**Two engines in one folder:**

```
$ mdsho provenance mixed -o mixed.yaml          # prod1.in/.out (AMBER) + md.mdp/.log (GROMACS)
no provenance written: control/log files of more than one engine: amber: prod1.in (mdin), prod1.out (mdout); gromacs: md.log (gmxlog), md.mdp (mdp)
  4 files scanned, 4 recognised: ...
  choose one with --engine, or pass only that run's files
$ echo $?
2
```

## Unsupported or partial

- **Engines:** CHARMM as an engine (`.inp` / `.out`), LAMMPS, Desmond, GROMOS and ACEMD are not
  read. CHARMM force fields are recognised in NAMD, OpenMM and GROMACS runs.
- **AMBER:**
  - The force field is known only from tleap input or log files.
  - In a replica-exchange group, values come from the first rung's mdout, mdinfo and
    trajectory; the other rungs are checked through their mdins only.
  - ASCII mdcrd trajectories are not timed (they store no times).
  - H-REMD (`-rem 3`) and multidimensional REMD are named from the groupfile and `rem.log`;
    their Hamiltonians are not described.
- **GROMACS:**
  - Settings come from md.log and the .mdp. The .tpr is read for its header only; .edr and .cpt
    are not read.
  - `-multidir` replica exchange is recognised from the logs' command lines.
  - The pull code is flagged, not classified.
- **NAMD:**
  - Replica exchange and multi-copy runs are not modelled (replicas not counted).
  - Tcl loops and expressions (`[expr ...]`) in a config are not evaluated. The affected
    keywords are flagged, and the log is the authority for what ran.
- **OpenMM:**
  - Values computed at run time are not resolved, and neither are openmmtools samplers or
    CHARMM-GUI `openmm_run.py` + `.inp` inputs (flagged where recognised).
  - The version is known only from serialized XML.
  - Membrane barostats leave `ensemble` empty.
- **MELD:**
  - Settings stored only in `Data/*.dat` pickles are unknown.
  - MELD's version-dependent defaults (force field, solvent model, timestep) are not assumed
    when the setup script does not state them.
  - The length combines exchange steps from the log with MD steps per exchange and the timestep
    from the script (medium).
- **Replicas:** independent replicas kept in separate folders are listed as unconnected
  production candidates, not counted. Only a groupfile without `-rem` (multisander) counts them.
- **`num_replicas`** is the replica-exchange replica count, or the copies of a multisander
  groupfile ("Number of replicas (replica exchange) or independent copies" in the dictionary).

## Relation to mddbmeta

**Reused, pinned at `4991dfb`** (installed with `pip --no-deps`; CI does the same):

- content sniffers of all five engine adapters;
- `read_mdin`, `read_mdout` (files up to 16 MB), `read_prmtop`, `read_netcdf` and the tleap
  parser;
- the GROMACS `read_log`, `read_mdp`, `read_top`, `read_xtc` / `read_trr` and
  `read_tpr_header`;
- the NAMD `read_log`, `read_config`, `read_psf` and `read_dcd`;
- the OpenMM `read_script`, `read_state_log` and `read_xml_state`;
- the MELD `read_setup`, `read_remd_log`, `read_alpha_history` and `temperature_of`;
- force-field and water tables.

**Added in `mdsho.runprov`:**

- reference pressure (mddbmeta extracts none): `pres0`, the 3×3 `ref-p` matrix in md.log,
  NAMD's target pressure, OpenMM barostats;
- AMBER replica exchange: groupfiles, `rem.log` headers and ladders, `-ng`, MELD's TSCALE;
- `mdinfo`, and a head+tail reader for very large mdouts;
- tleap logs written by `tleap -f` (which echo `> source` and the leaprc header) and ParmEd
  `parm` / `outparm` chains;
- NPAT detection, enhanced-sampling markers, stage and production selection, contiguity;
- the mdsho field mapping, the conversion to Amber units and to the dictionary's values, the
  confidence and conflict rules, and the YAML and report writers.

## Tests

The tests are in `tests/test_runprov.py`; run them with `pytest tests/test_runprov.py`. They
use these fixtures:

- `tests/data/runprov/`: trimmed copies of the real runs above, rebuilt by
  `tests/make_runprov_fixtures.py`; see its README;
- the read-only REMD sets in `tests/data/remd_*`.

They cover:

- every engine, including partial inputs (an mdp only, a script only, a config only);
- the stages and the prod1+prod2 chain;
- resolved and unresolved conflicts;
- unrecognised and ambiguous files, and a folder holding two engines;
- MELD pickles and scripts that would leave a sentinel file if run or unpickled;
- the YAML round trip through `load_provenance`;
- the CLI exit codes and `--force`;
- e-mail addresses kept out of the outputs;
- the input folders left unchanged.
