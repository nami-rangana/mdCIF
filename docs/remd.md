# Replica exchange in mdcif: MBAR reweighting (`mdcif reweight`, `mdcif.remd`)

mdcif treats every frame as equally likely. Frames pooled from the replicas of a
replica-exchange run were drawn from different thermodynamic states, so they must first be
reweighted to one **target state**. `mdcif.remd` does this with MBAR (pymbar) and hands the
weights to a weighted `mdcif build`: weighted PCA and modes, cluster populations as summed
weights, and model 1 the most populated cluster at the target.

| run | read from | target |
|---|---|---|
| T-REMD, Amber (`-rem 1`) | groupfile, `rem.log`, replica trajectories | a reference temperature: **you are asked for it** |
| T-REMD / λ-REMD, GROMACS (`-multidir -replex`) | each replica directory's `md.log`, `ener.edr` (T) or `dhdl.xvg` (λ), trajectory | a reference temperature (asked) or one of the λ states (asked) |
| T-REMD / H-REMD, any engine | a table of energies (below) | a temperature (T-REMD) or one of the sampled Hamiltonians (H-REMD) |
| MELD on OpenMM | `Data/Blocks` (no pickles), the setup script | the α = 0 state at T(α = 0): the restrained ensemble at the lowest temperature |

Not covered yet: MELD in pmemd (`-rem 6`), Amber NPT T-REMD from the run directory (use a
table with a `pv` column), and dedicated NAMD / openmmtools readers (use a table).

## Quick start

```bash
mdcif reweight run_dir/ -o weights.npz        # asks for what it needs; prints every step
mdcif build --weights weights.npz --provenance prov.yaml --output out.cif
mdcif info out.cif ; mdcif validate out.cif ; mdcif landscape out.cif
```

```python
from mdcif import remd
from mdcif.pipeline import cluster, save_mdcif

rw = remd.reweight("run_dir/")                # T-REMD: asks for the reference temperature
rw.save("weights.npz")                        # + weights.log (everything printed)
traj = remd.load_trajectory(rw)               # weighted pipeline.Trajectory
clusters = cluster(traj)
save_mdcif("out.cif", traj, clusters, prov)
```

In a batch job there is no one to ask: give the choice as a flag
(`--temperature 300`, `--target-state 1`, `--sections 8,9`, `--ramp-end 200`). Without the flag
the command stops at once (exit code 2) and names it. `--yes` accepts defaults and warnings,
but never chooses the reference temperature or the target state for you. Without `--yes` and
without a terminal, warnings stop the command before anything is written (exit code 3).

## What is printed

1. **The run**: engine, kind, states, energy samples and frames (and which frames get no
   weight, e.g. sander frames in the middle of an MD block, which have no energy in `rem.log`).
2. **The target.**
3. **For MELD, the sections**: a table of the constant-alpha stretches of the run, which of
   them overlap the restraint RAMP, and the ones chosen.
4. **Per section**: the burn-in, then **pymbar's own log** (`pymbar | ...`: sample counts,
   solver iterations, convergence), then the free energies f_k ± df_k, the overlap (spectral
   gap and smallest neighbour overlap), and the frames' weights: Kish effective sample size
   (ESS), statistical inefficiency g (along each replica's own trajectory), effective frames
   ESS/g.
5. **The summary and the checks.**

pymbar 4 reports through Python's `logging`, not by printing, so `MBAR(verbose=True)` alone
shows nothing; `mdcif.remd` attaches a handler for the duration of each fit.

## T-REMD (Amber)

The run directory needs the groupfile, `rem.log`, the mdin files and the replica trajectories
(as the groupfile names them). Each `rem.log` exchange N ≥ 2 gives every replica's potential
energy at the end of MD block N − 1 and the temperature that block ran at. Every such record is
an energy sample for MBAR, also when its frame was not saved. A frame gets a weight when it
ends an MD block; its temperature from `rem.log` is checked against the NetCDF
`remd_indices` (RW003).

Trajectories in other formats (DCD, XTC, PDB, mdcrd copies of the same frames) can replace the
NetCDF files: `remd.reweight(run, trajectories=[...], frame_numbers=[...])`, with the original
1-based frame number of each frame when the copies hold a subset.

The target can be any temperature. One between rungs is interpolated by MBAR; one outside the
ladder is an extrapolation (RW009), asked for again before it is accepted.

## GROMACS (`gmx mdrun -multidir ... -replex N`)

Give the folder that holds the replica directories (`run/rep0`, `run/rep1`, …; each one's
`.log` says "Replica exchange"):

```bash
mdcif reweight run/ --temperature 300 -o w.npz        # T-REMD (asked for when left out)
mdcif reweight lambda_run/ --target-state 1 -o w.npz  # lambda-REMD (asked for when left out)
```

- **States.** Each directory is one state: its own `ref-t`, or its own `init-lambda-state`.
  GROMACS exchanges the coordinates, so a directory's trajectory holds that state's samples.
  Directories are taken in natural order (rep2 before rep10); for T-REMD the temperatures must
  rise in that order.
- **Walkers.** `md.log` lists every exchange (`Repl ex  0 x  1    2    3`, `x` = the two
  neighbours swapped). Following the swaps gives the replica in each directory at each step,
  for the statistical inefficiency g. A frame written at an exchange step is the structure
  *before* the swap.
- **T-REMD energies.** `Potential` (plus `pV` under pressure coupling) of each directory's
  `ener.edr`, read with pyedr. Every energy record is a sample for MBAR; a frame gets a weight
  when an energy record has its time (within 0.001 ps; XTC times are float32).
- **λ-REMD energies.** `dhdl.xvg` written with `calc-lambda-neighbors = -1` holds, at every
  `nstdhdl` step, ΔH from the current state to every λ state (kJ/mol), plus `pV` under
  pressure coupling. The current state's own energy cancels in MBAR, so ΔH is enough. With
  fewer neighbours the file cannot reweight to every state: RW006. All λ states must share
  one temperature.
- **Topology.** The first directory's `topol.tpr`. MDAnalysis 2.10 reads run inputs up to
  GROMACS 2025 (tpx 137); for a newer one the atoms come from `confout.gro` (or another
  `.gro` / `.pdb`) in that directory, and the command says so. Otherwise write one with
  `gmx editconf -f topol.tpr -o system.pdb` and pass `--topology system.pdb`. Also pass
  `--topology` when `compressed-x-grps` saved only part of the system.
- **Not handled:** restarts written as `.partNNNN` files that repeat times (join them first
  with `gmx trjcat` / `gmx eneconv`), and exchanges in both temperature and λ.

## MELD on OpenMM

- **States.** Each step stores `energy_matrix[i, j]`, the reduced energy of the structure in
  slot j under the temperature and Hamiltonian of slot i. Slot j holds a sample of state j.
- **Sections.** The ladder adaptor changes the alphas now and then (`AdaptationPolicy`: after
  the burn-in, every `adapt_every` steps, growing by `growth_factor`). MELD stores energies
  only for the ladder in force at each step, so each stretch of identical alphas is fitted on
  its own. **Default: the last 2 sections** (`--sections 8,9`, `--sections last3`).
- **RAMP.** Restraint force constants switched on over the first steps
  (`create_scaler("nonlinear_ramp", start_time, end_time, ...)`) make the potential change
  with time, so steps inside the ramp are **never used**. The ramp end is read from the setup
  script (statically; nothing is run) or given with `--ramp-end`. When a chosen section
  overlaps the ramp, you are asked whether to drop its ramp steps and keep the rest, or to
  pick other sections; with `--yes` the ramp steps are dropped.
- **Burn-in.** The start of each section is checked with pymbar's `detect_equilibration`
  (its structures were sampled under the previous alphas) and the steps it would drop are
  printed. `--burn-in auto` drops them, `--burn-in N` drops N steps. The default is none:
  late adaptations change the alphas very little, MBAR is consistent on correlated data, and
  `detect_equilibration` can cut half of a long section on slow folding drifts (1POU: 3609 of
  7201 steps).
- **Combining sections.** The α = 0 state is the same in every section (the adaptor keeps the
  ends of the ladder at 0 and 1). Each section's normalized weights are therefore an estimate
  of the same target distribution. They are combined with shares c_s ∝ ESS_s / g_s, which
  minimizes the variance of the mixture. The c_s values are printed and RW039 warns when
  sections disagree.
- **Target.** The α = 0 state at T(α = 0): restraints at full strength, the lowest
  temperature. That is the **restrained** ensemble, and the file says so.
- **Files read**: `Data/Blocks/block_*.nc`, the setup script (for the temperature scaler and
  the ramp) and the first model of `Data/trajectory.pdb` (the topology; or `--topology`).
  `Data/*.dat` are pickles and are never loaded.

## Any engine: a table of energies

One row per energy sample, as CSV with a header (or a structured `.npy` / `.npz`):

| column | meaning |
|---|---|
| `state` | the state the sample was drawn from, 1-based (ladder order) |
| `file`, `frame` | where its coordinates are: file number (1-based, order of the trajectories given) or file name, and 0-based frame in that file; `frame = -1` for an energy without saved coordinates (it still counts for MBAR) |
| `energy` (T-REMD) | potential energy, in `--energy-unit` (kJ/mol or kcal/mol) |
| `pv` (T-REMD, NPT) | pressure × volume of the sample, same unit |
| `u_1 … u_K` (H-REMD) | reduced energy (kT) of the sample in every state, or |
| `e_1 … e_K` (H-REMD) | energies in `--energy-unit`, reduced with `--temperatures` (one per state, or one for all) |
| `walker` (optional) | the replica that carried the coordinates, 1-based (for g) |
| `step` (optional) | exchange number (for burn-in and g) |

```bash
mdcif reweight rep1.xtc rep2.xtc rep3.xtc rep4.xtc --energies energies.csv \
    --temperatures 300,310,320,330 --energy-unit kJ/mol --topology system.pdb -o w.npz
```

Recipes:

- **GROMACS layouts the reader does not take** (one directory per state is required; PLUMED
  HREX, `.partNNNN` restarts): `Potential` (+ `pV`) from each `ener.edr` (`pyedr` or
  `gmx energy`) at the frame times as `energy`, or the `dhdl.xvg` ΔH columns as `e_1 … e_K`.
- **NAMD.** The potential energy (`ENERGY:` lines, `POTENTIAL` column) of each replica's log
  at the saved frames, and the temperature index each replica had then (the replica scripts'
  history files).
- **openmmtools.** The storage file holds every replica's reduced energy in every state per
  iteration, and the state each replica was in. Write them as `u_1 … u_K` with `state`.
- **H-REMD reruns (Amber `-rem 3`, GROMACS / PLUMED HREX).** The logs do not hold every
  frame's energy in every Hamiltonian, so re-evaluate the frames once per replica topology:
  `sander -O -i rerun.in -p replica_k.prmtop -c any.inpcrd -y traj.nc -o rerun_k.out` (with
  `imin=5, maxcyc=0` and the production settings), or `gmx mdrun -rerun traj.xtc -s
  topol_k.tpr`. Collect them as `e_1 … e_K`.

## Checks

| code | severity | meaning |
|---|---|---|
| RW001 | error | energies and frames do not pair (counts, or an exchange or step without energy) |
| RW002 | error | the topology and the trajectories / data store have different atom counts |
| RW003 | error | a frame's temperature in the trajectory disagrees with `rem.log` |
| RW006 | error | H-REMD without every frame's energy in every Hamiltonian (with the rerun recipe) |
| RW009 | warning | the target temperature is outside the sampled range (asked again) |
| RW024 | error | MELD: `diag(energy_matrix) ≠ energies` (a MELD build that does not swap energy columns) |
| RW025 | error | MELD: a chosen section has no α = 0 state, so sections do not share the target |
| RW026 | question | MELD: a chosen section overlaps the RAMP |
| RW030 | warning | low overlap (< 0.03) between neighbouring states |
| RW032 | warning | few effective frames (ESS/g < 100, or < 1% of the frames) |
| RW033 | warning | the heaviest 1% of the frames hold more than half of the weight |
| RW038 | error | MBAR did not converge |
| RW039 | warning | MELD sections disagree (beyond 3σ) |

## The weighted build

`mdcif build --weights w.npz` (or `build_mdcif(..., reweighting=rw)`):

- reads the weighted frames (TOPOLOGY / TRAJECTORY default to the run's). It refuses if the
  files changed since `mdcif reweight` ran (their size and time are stored in the npz);
- superposes on the weighted mean and runs a weighted global PCA;
- runs HDBSCAN on at most `--cluster-subset` (25 000) frames drawn by weight. Every frame
  then joins the cluster of its nearest drawn frame. Populations are summed weights, and
  clusters are numbered by them;
- picks medoids among frames that carry weight (Σⱼ wⱼ RMSD(i, j) minimal), computes weighted
  cluster modes (when the cluster has enough effective frames), and leaves out clusters below
  `--min-population` (1%) of the weight;
- writes the file (format v0.5): an IHM rescore step "MBAR reweighting of N frames from K
  states to …", `_mdcif_reweighting`, `_mdcif_ensemble_population` (weighted population per
  cluster), `_mdcif_projection.weight`, and `_mdcif_simulation.temperature` = the target
  temperature. See [spec/mdcif_spec.md](spec/mdcif_spec.md) §3.6.

Unweighted builds are unchanged, byte for byte.
