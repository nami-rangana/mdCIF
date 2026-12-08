# Replica exchange + MBAR (mdcif v2): sources read and facts verified

Phase 0 record for the `mdcif.remd` work (plan approved 2026-11-26). Every file format and
field name used by the readers is listed here with where it was confirmed. Nothing here comes
from memory or from the task text alone.

## Code read (pinned)

| what | where | commit / version |
|---|---|---|
| MELD (reference, OpenMM) | github.com/maccallumlab/meld | `0c3aa16a265f1d0c0644e62f5cbeb3455dc5afc0` (2025-12-15), `__version__ = "0.6.1"` |
| files read at that commit | `meld/vault.py`, `meld/remd/leader.py`, `meld/remd/ladder.py`, `meld/remd/adaptor.py`, `meld/system/scalers.py`, `meld/system/temperature.py` | |
| MELD in pmemd (`-rem 6`) | `/orange/alberto.perezant/t.desilva/amber` (its CLAUDE.md "MELD in pmemd") | `1ef342c6` (2026-11-16) |
| mddbmeta | github.com/ImeCMR/mddbmeta | `4991dfb18ed53707d4d95afd34a2ac4265cbf07b` (2026-11-24) |
| pymbar | conda-forge `pymbar-core` | 4.2.0 (no JAX) |
| cpptraj | `/blue/alberto.perezant/t.desilva/amber_L4/bin/cpptraj` | V7.10.0 (AmberTools) |
| prior work (ideas, not dependencies) | `MELD-MBAR/` (meldmbar), `unmeld/`, `deMELD/`, `amber-meld-test/meld_validation/meldval/` | |

## MELD (OpenMM) data store, at 0c3aa16

- `Data/Blocks/block_{:06d}.nc` (NETCDF4). The variables in each block are `positions`,
  `velocities`, `box_vectors`, `alphas`, `energies`, `group_energies`, `permutation_vectors`,
  `energy_matrix`, `acceptance_probabilities`, `discrete_parameters`,
  `continuous_parameters`, `mappings` and `rdc_alignments`. The time dimension is
  `timesteps`. `Data/*.dat` files are pickles; mdcif never unpickles them.
- Each step, `leader.py` does the following, in this order:
  1. `alphas = adaptor.adapt(alphas, step)`;
  2. MD at those alphas;
  3. `energies[i, j] = u_i(x_j)` for every pair (`_compute_energies`: `get_energy` after
     `prepare_for_timestep(state, alpha_i, step)`);
  4. `ladder.compute_exchanges(energies, adaptor)`;
  5. `permute_states`;
  6. save the states, the `alphas`, the permutation vector, the `energy_matrix` and the
     acceptance probabilities.
- `ladder.py` (`NearestNeighborLadder._do_trial`): Δ = e[i,i] − e[j,i] + e[j,j] − e[i,j]. An
  accepted trial swaps the permutation entries **and the columns i, j of the energy matrix in
  place** (`_swap_energies`), so the saved matrix's column j belongs to the structure saved in
  slot j. meldmbar verified the same on the meld-grappa build.
- Energies are reduced (kT). meldmbar and unmeld both record MELD's R = 8.314e-3 kJ/mol/K.
- `adaptor.py`:
  - `AdaptationPolicy(growth_factor, burn_in, adapt_every, stop_after=None)`: `next_adapt =
    adapt_every + burn_in`. A burn-in only resets; after it, each step ≥ `next_adapt` adapts
    and resets, and `adapt_every` grows by `growth_factor`.
  - `EqualAcceptanceAdaptor(n, policy, min_acc_prob=0.1)`: a pair with no trials counts 1 of 2;
    acceptance is floored at `min_acc_prob`; dt = √(−2 ln acc); the alphas are re-spaced
    evenly in cumulative dt on a 5000-point grid; the ends stay 0 and 1.

### Formulas (`meld/system/scalers.py`, `temperature.py`), as mdcif will transcribe them

- `STRENGTH_AT_ALPHA_MAX = 1e-3`. All restraint scalers end with
  `scale = (1 − s)·(strength_max − strength_min) + strength_min`, where s is:
  - `ConstantScaler`: 1 always.
  - `LinearScaler`: 1 at α ≤ α_min, 0 at α ≥ α_max, else 1 − (α − α_min)/(α_max − α_min).
  - `NonLinearScaler(α_min, α_max, factor ≥ 1)`: same boundaries, else
    (e^{factor·(1−δ)} − 1)/(e^{factor} − 1) with δ = (α − α_min)/(α_max − α_min).
  - `GeometricScaler`: strength_min at α ≤ α_min, strength_max above α_max, else
    exp(δ·ln(s_max/s_min) + ln s_min).
  - `PlateauLinearScaler`, `PlateauNonLinearScaler`, `PlateauSmoothScaler`: four alphas
    (min, one, two, max). These are transcribed only if a run uses them; the pmemd port
    lists what it supports.
- Ramps (argument = exchange step):
  - `ConstantRamp` = 1.
  - `LinearRamp(t_start, t_end, w_start, w_end)`.
  - `NonLinearRamp(t_start, t_end, w_start, w_end, factor)`: for a ramp up,
    w_start + (w_end − w_start)·(e^{f·(1−δ)} − 1)/(e^f − 1) with δ = 1 − (t − t_start)/(t_end −
    t_start); w_end at t ≥ t_end.
  - `TimeRampSwitcher`.
- Temperature: `ConstantTemperatureScaler`; `LinearTemperatureScaler(α_min, α_max, T_min,
  T_max)`; `GeometricTemperatureScaler`: T_min·(T_max/T_min)^((α − α_min)/(α_max − α_min))
  between the ends. `REST2Scaler` = T_ref / T(α) (parameter scaling, not a bath temperature).
- **Spot check (2N2U):** `TSCALE 0 0.4 300 550 geometric` at α = 0.02041680 gives 309.43 K;
  `meld.adapt.log` says 309.427.

## MELD in pmemd (`-rem 6`), the lab's runs

From its CLAUDE.md @ 1ef342c6, checked on the files of
`/orange/alberto.perezant/t.desilva/amber_systems/2N2U/run1_500` (and `meld-amber/3GB1`).

- **Groupfile lines** read `-O -rem 6 -remlog rem.log -i meld.mdin.NNN -o meld.mdout.NNN -c
  ... -x meld.nc.NNN -inf ... -p <prmtop>`. The rung is the line's position.
- **Rung files.** `meld.nc.NNN` holds one rung: coordinates move between files and
  temperatures stay. Variables are `time` (ps), `coordinates` (float32, Å), `temp0` (K,
  float64), `remd_crdidx` (0-based walker), `remd_repidx` (0-based rung), `remd_indices`
  (1-based) and `remd_dimtype` ([3]: written as HAMILTONIAN, deliberately). Format:
  NETCDF3_64BIT_OFFSET.
- **Frame f** (1-based) is the end of block f / (nstlim/ntwx). For 2N2U, nstlim = ntwx =
  14286 and dt = 3.5 fs, so frame f = block f = 50 ps.
- **`rem.log`:**
  - The header gives the initial ladder (`# MELD setup: replica, temp0`).
  - Then come blocks `# exchange N` with one line per rung: `Rep#, Neibr#, Temp0, PotE(x_1),
    PotE(x_2), left_fe, right_fe, Success, Success rate (i,i+1)`.
  - `Neibr#` = perm(i), the rung the new coordinates came from. `PotE(x_1)` = U_i(x_i) and
    `PotE(x_2)` = U_i(x_perm(i)), in kcal/mol with 2 decimals. The rate is cumulative.
  - The newer port documents a `MyTemp, NeiTemp` layout; the parser picks the layout from the
    header.
- **Exchange timing:** exchange N runs at the top of block N on the coordinates from the end of
  block N−1. Exchange 1 is the pre-MD exchange of a fresh run.
  - **Verified on 2N2U:** the rem.log Temp0 for rung 2 is 308.37 at exchange 400 and 308.53
    at 401.
  - The NetCDF temp0 of rung 2 switches from 308.365 to 308.525 at frame 400.
  - So **frame f pairs with exchange f + 1**, and frame f belongs to the ladder in force during
    block f. The last frame has no energy line.
- **Walkers:** `remd_crdidx` at frame f reflects the swap at exchange f. On 2N2U, exchange 399
  swaps rungs 1 ↔ 2 and the walkers 25/17 trade places at frame 399.
- **`meld.adapt.log`** (ADAPT runs):
  - One block per adaptation, headed `# ADAPT step G  exchange G`, with columns `rung,
    old_alpha, new_alpha, new_temp0, acc(i,i+1)`.
  - The new ladder holds from block G on: adaptation runs after exchange G and before
    MD block G.
  - 2N2U adapts at G = 100, 200, 400, 800, 1600, 3200, 6400 (`ADAPT 2.0 50 50 -1 0.02`).
- **β** = 1/(KB·T) with pmemd's KB = 1/503.217 kcal/mol/K. That is what the thermostat
  samples; the reference's R = 8.314e-3 kJ/mol/K differs by 6e-5.
- **indxf:**
  - Header records: `UNITS meld`, `TSCALE α_min α_max T_min T_max "geometric"`,
    `SCALER <name> ... "<key>"`, `RAMP <name> t_start t_end w_start w_end factor
    "nonlinear_ramp"`.
  - `COLL`/`COLLECTION <name> ACTIVE <n|%> KEEP <n|all> SCALER <name> RAMP <name> K ...
    GROUPS ...`. **Each collection has one scaler and one ramp**, so MELD's selection
    (keep the lowest-energy restraints, ties included) is unchanged by uniform scaling.
  - Therefore E_meld(x; α, t) = Σ_c ρ_c(t)·s_c(α)·E_c^unit(x). meldval's `restraints.py`
    uses the same identity.
- **2N2U restraints:**
  - SS: constant scaler; SP and HY: `prot` = nonlinear(0.4, 1.0, 4). Every collection uses
    `RAMP warmup` = nonlinear_ramp(1, 200, 1e-3, 1, 4).
  - Rungs with α ≤ 0.4 therefore share one Hamiltonian after the ramp: PotE(x_2) of rung 1
    equals PotE(x_1) of rung 2.
  - The off-diagonal check against PotE(x_2) is informative only for rungs above α = 0.4
    (rungs 22–30 at 550 K).

## Amber T-REMD in sander (`-rem 1`), the T-REMD fixture source

Checked on `scratch/fixture_src/trem_2f4k` (sander.MPI from `amber_L4`, AmberTools; 6 replicas,
nstlim 500, ntwx 250, so frames 2b − 1 and 2b belong to block b). Check scripts in
`scratch/fixture_src/` (`check_trem.py`, `trem_eval/`).

- **Replica files.** `remd.nc.NNN` follows one replica (a walker): coordinates stay and the
  temperature moves, the opposite of pmemd-MELD's rung files. Variables: `time`, `coordinates`,
  `remd_values` (K, (frame,), float64), `remd_repidx` (0-based temperature index),
  `remd_indices` (1-based, (frame, remd_dimension)), `remd_crdidx` (file index − 1, constant)
  and `remd_dimtype` [1] (temperature). **No `temp0`.**
- **`rem.log`:** header `# Rep#, Velocity Scaling, T, Eptot, Temp0, NewTemp0, Success rate
  (i,i+1), ResStruct#`, then blocks `# exchange N` with one line per replica (`Rep#` = file).
  T and Eptot describe the coordinates at the time of the exchange; Temp0 is the temperature
  before it and NewTemp0 the one after it. mdout also prints each exchange (`| Exch N`, with
  `EPot` and the partner) and, with every energy record, `TEMP0`, `REPNUM` and `EXCHANGE#`.
- **Exchange timing** (the same pattern as pmemd-MELD): exchange 1 comes before any MD (every
  replica lists the min.rst energy, −1206.62, and mdout's `TEMP0` in block 1 is already the new
  temperature). Exchange b + 1 follows block b and uses its end coordinates. So:
  - block b runs at Temp0 of exchange b + 1 (= NewTemp0 of exchange b). mdout `TEMP0` equals
    it at every record (all 574–576 frames per replica whose exchanges b and b + 1 were
    flushed). The mean kinetic temperature grouped this way matches the ladder within 1 K;
  - **frame 2b's potential energy is Eptot of exchange b + 1.** sander `imin=5` (igb 5,
    ntf 2) on frames 1–12 of replica 1 and on all 84 fixture frames matches to 0.01 kcal/mol.
    mdout's EPtot at the same NSTEP differs (−806.43 vs −809.87 at NSTEP 500), because mdout
    prints the energy one leapfrog step before the written coordinates;
  - mid-block frames (2b − 1) have no rem.log energy.
- **sander writes `remd_values` one exchange late.** At frame 2b it equals Temp0 of exchange b,
  the temperature before the exchange that started the block (every checked frame, 574–576
  per replica). The same file's `remd_indices` / `remd_repidx` give the temperature the block
  really ran at (every checked frame). So `remd_values` and `remd_indices` disagree on about
  half the frames, in one file. mdcif must label frames from `remd_indices` or rem.log, and
  RW003 must allow for this lag on sander files instead of reporting it as a mismatch.
  Whether pmemd T-REMD does the same is untested (its `-rem 1` aborts here). pmemd-MELD's
  `temp0` is not late (above).

## Amber T-REMD in pmemd.cuda.MPI (`-rem 1`), the villin continuation (2026-11-30)

Checked on the GPU continuation of the run above (Amber 24 `pmemd.cuda.MPI` from `amber_L4`;
`scratch/villin_ext/bench` (100 ps, a frame and an mdout record per 1-ps block),
`b_l4` (200 ps, frames every 10 ps), `b_l4_ex2` (nstlim 1000, 2-ps blocks) and `b_chain`
(ext01 + ext02, 20 ps each); check scripts in `scratch/coder3/pmemd_check/`).

- **`rem.log`:** the same header, columns and Fortran layout as sander's,
  `(i2, f12.4, f10.2, f15.2, 3f10.2, i8)`. An overflowed field runs into the column before it
  (`-1.0000**********`), so such lines are read by column position, not by whitespace (the old
  reader shifted Eptot by one column there).
- **Timing = sander's.** Exchange 1 comes before any MD: Eptot is the energy of the starting
  coordinates and T is 0.00 when the velocities come from a restart (irest = 1; with
  irest = 0, T is the temperature of the new velocities). **Frame b (end of block b of the
  segment) has the potential energy of Eptot of exchange b + 1:** sander `imin=5` on every
  frame of 6 replicas matches to 0.01 kcal/mol (bench: 4 healthy replicas x 100 frames;
  b_l4: 6 x 20; b_l4_ex2 (2-ps blocks): 6 x 20). mdout's EPtot at the same NSTEP differs by up
  to 30 kcal/mol (one leapfrog step earlier, as in sander).
- **Segments.** A run with numexchg N logs exchanges 1..N, so the energy of its last block
  (its last frame and restart) is not in its own log: it is Eptot of exchange 1 of the segment
  that continues from that restart (b_chain: ext02's exchange 1 = ext01's 312-ps frame for all
  6 replicas), and that exchange's Temp0 is the walker's temperature in the last block (pmemd
  takes temp0 from the NetCDF restart's `remd_values`).
- **NetCDF.** Variables as sander's (`time`, `coordinates`, `remd_values` (frame,),
  `remd_repidx`, `remd_crdidx` = 0, `remd_dimtype`, `remd_indices` (frame, remd_dimension)).
  `remd_indices` is the temperature the block ran at (= Temp0 of exchange b + 1); unlike
  sander, `remd_values` is **not** late (equal to it). Times continue from the start: 302, 312,
  ... ps from a 292-ps restart. With irest = 0 and `t=292.0` in the mdin, pmemd prints "begin
  time read from input coords = 291.500 ps" (the cpptraj frame's header) but the trajectory's
  times start from the mdin `t` (302 ps), so mdcif takes `t` for irest = 0.
- **Restarts** (`ntxo=2`): NetCDF, scalar `time` (492.0000000016 after 200 ps) and
  `remd_values` = the temperature of the last block.

## mddbmeta @ 4991dfb (reused, not re-implemented)

- **Used:**
  - `engines.amber.mdin.read_mdin` (namelists as dicts);
  - `engines.amber.prmtop.read_prmtop` (`natom`, residues);
  - `engines.amber.netcdf.read_netcdf` (frames, natom, times);
  - for OpenMM-MELD: `engines.meld.files.read_setup`, `read_alpha_history`, `temperature_of`
    and `read_remd_log`.
- **Its deps:** it imports openmm only inside its MELD topology export
  (`engines/meld/prmtop.py`) and never imports parmed. It is installed with `pip --no-deps`.
- **Never let it write:** `pipeline.discover(root, write_topology=True)` writes a prmtop into
  a MELD run directory. mdcif must always pass `write_topology=False`.
- **Upstream bug:** `pipeline.discover` crashes on the 2F4K T-REMD directory
  (`discovery/roles.py:64`: `temp_K.value` is a str). mdcif calls the low-level readers above
  and does not depend on `discover` for Amber runs. To report upstream.
- Not in mddbmeta, so new in `mdcif.remd`: Amber rem.log (any `-rem`), `meld.adapt.log`, the
  indxf/DISANG pair, and energy series (mdout records, rem.log).

## pymbar 4.2

- `MBAR(u_kn, N_k)`; `compute_overlap()` (dict: `scalar`, `eigenvalues`, `matrix`);
  `compute_free_energy_differences()`; `compute_expectations(A_n, u_kn=...)`;
  `timeseries.detect_equilibration`, `subsample_correlated_data`, `statistical_inefficiency`.
- Importing pymbar prints a "JAX NOT FOUND" banner and a timeseries warning, so
  `mdcif.remd` imports it with stdout/stderr captured.

## cpptraj V7.10.0 (`help Formats trajout <fmt>`)

- Keywords: `netcdf`, `dcd`, `crd` (Amber ASCII 8.3), `pdb` (`model` = one file with MODEL
  records), `xtc` (only option `dt`; **no precision option**).
- `netcdf remdtraj`: the help says "write temperature only, no crdidx". In practice cpptraj
  carries every replica variable of the source through, on both fixture sets: `temp0` (pmemd)
  or `remd_values` (sander), plus `remd_crdidx`, `remd_repidx`, `remd_indices` and
  `remd_dimtype`, with values equal to the source. For a sander file it adds no `temp0`, and it
  writes `remd_values` as (frame, remd_dimension) instead of sander's (frame,). Plain `netcdf`
  gives the same variables for the sander file. A reader must accept both shapes.
- `trajin <file> <start> <stop> <offset>`: 1-based and inclusive.
- XTC at the default precision (0.001 nm) rounds to 0.005 Å, which fails the 1e-3 Å loader
  test. The XTC fixtures are therefore written by MDAnalysis at precision 4 and labelled as
  converted.

## Test-data sources

- **MELD set:** 2N2U run1_500 (above), rungs 27–30, frames 384–414 step 2 (adaptation at 400).
- **T-REMD set:**
  - The planned source, `amber_test/Binod1/test_2f4k/eq`, turned out unsuitable. Its mdin has
    `meld=1, nmropt=1` and an `&wt type='REST'` restraint-weight ramp over the whole run, so
    Eptot includes a time-dependent restraint term; it is not one Hamiltonian. That makes it a
    useful *negative* case for the detector.
  - No clean `-rem 1` run exists locally, so a new short run was made:
    `scratch/fixture_src/trem_2f4k/` (2F4K, GB igb = 5, no restraints, 6 replicas at
    300–345 K, numexchg 400 planned at 1 ps each, frames every 0.5 ps).
  - It runs with **sander.MPI**: amber_L4's pmemd.MPI (MELD port, Amber24) aborts on
    `-rem 1` with MPI_ABORT before writing any mdout (a serial run of the same mdin only
    complains that numexchg needs a parallel build, so the input is fine).
  - It was far slower than estimated (about 1.2 ns/day per replica on 6 cores, not 18): the
    job hit its 6 h limit after 584 frames per replica (292 ps), with rem.log flushed through
    exchange 289. That is enough for the fixture (frames 40–560 step 40).
  - Its timing and file layout are in the sander section above.
- **HiPerGator modules:** in a tool shell, `module load` must not run inside a pipe or
  subshell, and `module purge` drops `ufrc` (after which nothing loads). The working order is
  `module load gcc/11.4.0`, then `module load 12.2.0/openmpi/5.0.7`.
