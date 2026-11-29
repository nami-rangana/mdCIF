# ChimeraX-MDCIF bundle: test report (2026-10-15)

First run of `viewers/chimerax/` inside a real ChimeraX. All commands were run headless on the
HiPerGator login node with the 3GB1 example `examples/data/3gb1/gb1_meld_300K.cif` (2 models,
435 heavy atoms each; a global set and one cluster set per model, 3 PCA modes on 56 CA atoms).

**Summary:** the bundle installs cleanly with `devel install`, and all six commands work on the
real file. The geometry is right. `animate` frames match the core package's
`mdcif.view.MdcifViewer.mode_frames` to 1e-14 Å. `porcupine` arrows match the PyMOL plugin and
`MdcifViewer.arrows` to 1e-6 Å (float32 mesh). `morph` passes exactly through both deposited
models. There are four bugs, all small: a wrong "how to stop" hint, two uncaught Python errors
on bad input, and invisible arrows with `radius 0`. One limitation: the mode data does not
survive a saved ChimeraX session.

**Re-test after the builder's fixes:** F1–F4 are fixed, and one new minor failure (F5)
was found. See [Re-test after fixes](#re-test-after-fixes-2026-10-15).
**Round 3 (bundle 0.2.0, open any way, also with the window):** everything works, F5 and L1
are fixed; two install problems remain. See [Round 3](#round-3-open-any-way-2026-10-15).
**Round 4 (the ChimeraX notebook, 2026-10-16):** runs cleanly and every command in it works;
three small failures (a message box in the fresh-run window shots, no `devel clean` in the
typed install steps, an orphaned Xvfb after a killed kernel). See
[Round 4](#round-4-notebook-2026-10-16).
**Round 5 (bundle 0.3.0: `mdcif plot` and the MDCIF Plot window, 2026-10-29):** every value
matches ChimeraX's own `distance` / `angle` / `torsion` frame by frame, and the window does all
that the user asked for. Four failures: with the window open, playback slows to about 30%
(R5-F2); an unwritable save path still animates and adds the series (R5-F1); an ambiguous
default file name (R5-F3); and the window's picking hint doesn't work on the default cartoon
(R5-F4). See [Round 5](#round-5-mdcif-plot-and-the-mdcif-plot-window-2026-10-29).
**Round 6 (re-test of the builder's fixes, 2026-10-30):** R5-F1–F4 and R5-N2–N6 are fixed.
Playback now runs at full speed with the window open (0 full redraws, about 1.2 ms per frame).
Everything from rounds 5 and 6 passes again. One minor exception (R6-F1): a hidden copy is still
reused while a plot window shows it. See
[Round 6](#round-6-re-test-of-mdcif-plot-after-the-fixes-2026-10-30).
**Round 7 (bundle 0.4.0: new plot look, typed atoms, stacked panels, 2026-11-04):** the
framed look, the atom boxes and one plot per animation with a panel per kind all work, in the
command and the window. Every value still equals ChimeraX's `distance` / `angle` / `torsion`,
and saves are identical between the button and the command. Two failures: with three panels
playback drops to about 84% of full speed (R7-F1, a one-point scatter per panel costs 1.8 ms per
frame), and with many lines the values line under the plot forces a wide window that grows
while playing (R7-F2). See [Round 7](#round-7-new-look-typed-atoms-stacked-panels-2026-11-04).
**Round 7b (re-test of the builder's fixes, still 0.4.0, 2026-11-04):** R7-F1 and R7-F2 are
fixed. Three panels now play at full speed (62 frames/s, 2 ms per mark update). The window keeps
its width with 16 lines, and the values line is cut short with "…" and a full tooltip. The marks
after blits are pixel-identical to a full draw. N2 and N3 work. Two small new points: the grey
"already plotted" note can outlive later `mdcif plot` commands (R7b-F1), and the digit hint
also appears for residues past the chain end (R7b-N1). See [Round 7b](#round-7b-re-test-of-the-fixes).
**Round 8 (bundle 0.5.0: the MDCIF menu and the Porcupine / Animate / Analyze windows,
2026-11-04):** 40 checks, 32 pass. The menu, the Animate window (changes in place, Save movie),
the Analyze window and the link buttons work, and playback stays at full speed. The 0.4.0 plot
window works unchanged as the Geometry tab, and R7b-F1 is fixed. Four findings: the Porcupine
mode list goes blank after another structure or scope (R8-F1), and its rows slide under the
sliders when the note wraps (R8-F2). Porcupine arrows come back empty from a session, which is
old but found now (R8-F3). `toolshed uninstall` leaves the menu and the "add models" handler, so
the next `open` shows a Bug dialog (R8-F4). See
[Round 8](#round-8-mdcif-menu-and-the-porcupine--animate--analyze-windows-2026-11-04).

## Setup (to reproduce)

| | |
|---|---|
| ChimeraX | **UCSF ChimeraX 1.12 (2026-06-12)**, production release, commit `0ad7e77` |
| File | `ucsf-chimerax-1.12-1.el9.x86_64.rpm` ("Red Hat 9 and derivatives (Linux x86-64)"), 475,670,536 bytes, sha256 `58218797d2bef685508277d20ce2eaef92f1e3c3348008af07f7f9f76ea2acf9` (matches `production.json` on the download site) |
| Download URL | `https://www.cgl.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.12/centos-9/ucsf-chimerax-1.12-1.el9.x86_64.rpm` (non-commercial license page; accepted for academic use) |
| Download kept in | `scratch/chimerax_download/` |
| Unpacked (no root) | `cd scratch/chimerax && rpm2cpio ../chimerax_download/ucsf-chimerax-1.12-1.el9.x86_64.rpm \| cpio -idm` |
| Executable | `/blue/alberto.perezant/t.desilva/mdcif/scratch/chimerax/usr/bin/chimerax` (link to `usr/libexec/UCSF-ChimeraX/bin/ChimeraX`) |
| Host | RHEL 9.8, kernel 5.14.0-687.36.1.el9_8.x86_64, login node |
| Offscreen OpenGL | llvmpipe (LLVM 7.0.0), OpenGL 3.3 Core, Mesa 21.2.1, from ParaView 6.0.1's Mesa (see below) |
| Bundle | ChimeraX-MDCIF 0.1.0, installed to `~/.local/share/ChimeraX/1.12/lib/python3.11/site-packages/chimerax/mdcif/` |

**Offscreen rendering needs libOSMesa.** The RHEL 9 rpm does not include it: it requires the
system package `mesa-compat-libOSMesa`, which HiPerGator does not have. Without it,
`--offscreen` logs `Offscreen rendering is not available.` and `save x.png` fails with
`LimitationError: Unable to save images because OpenGL rendering is not available`. ParaView
6.0.1 on HiPerGator ships a self-contained Mesa, and putting it on `LD_LIBRARY_PATH` fixes this.
Without OSMesa, all `mdcif` commands still run (checked with and without `--offscreen`); only
`save` fails.

Exact headless invocation (wrapper `scratch/cxtest/cx.sh`):

```bash
export PYTHONPATH=
export OMP_NUM_THREADS=4
export LD_LIBRARY_PATH=/apps/paraview/6.0.1/paraview-6.0.1.sbx/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64/lib/mesa
/blue/alberto.perezant/t.desilva/mdcif/scratch/chimerax/usr/bin/chimerax --nogui --offscreen --exit --script test.py
# or: ... --nogui --offscreen --exit --cmd "mdcif open FILE; mdcif porcupine #1.1; save out.png width 600 height 450"
```

Install (log: `scratch/cxtest/devel_install.log`):

```bash
PYTHONPATH= /blue/alberto.perezant/t.desilva/mdcif/scratch/chimerax/usr/bin/chimerax --nogui --exit \
    --cmd "devel install /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax"
```

The bundle builds a wheel and installs it; `devel build` is not needed separately:
`Distribution is in .../viewers/chimerax/dist/chimerax_mdcif-0.1.0-py3-none-any.whl`,
`toolshed install ... .whl`, `Installed ChimeraX-MDCIF (0.1.0)`. Running it again does
`toolshed install ... reinstall true` (so "re-run after changes" works). `toolshed list` shows
`MDCIF (0.1.0) [Structure Analysis]`. The only warning is from setuptools:
`SetuptoolsDeprecationWarning: project.license as a TOML table is deprecated` (see W1). The build
leaves `build/`, `dist/` and `ChimeraX_MDCIF.egg-info/` in `viewers/chimerax/`. All three are
git-ignored.

Test scripts are in `scratch/cxtest/` (git-ignored): `t1_open.py`, `t2_animate.py`,
`t3_morph.py`, `t4_porcupine.py`, `t5_open_bad.py` and `make_figures.py` each have a `.log`
next to them. `t2b_stop.py` (stop syntax), `t6_misc.py` (morph replay/loop),
`t8_ref.py` (placement on PDB 3GB1) and `t9_hold.py` (frame hold) print to stdout. The
comparisons run in the mdcif env: `cmp_animate.py` (vs the core package) and
`cmp_porcupine_pymol.py` (vs the PyMOL plugin; the script captures the plugin's CGO). Run the ChimeraX
scripts with `scratch/cxtest/cx.sh --script <file>`.

## Results

| # | Command | Input | Expected | Actual | Result |
|---|---|---|---|---|---|
| 1 | `devel install` | `viewers/chimerax` | bundle built + installed | wheel built, `Installed ChimeraX-MDCIF (0.1.0)`; one setuptools deprecation warning | Pass |
| 2 | `devel install` again | same | reinstall | `toolshed install ... reinstall true` | Pass |
| 3 | `mdcif` | none | status line | `ChimeraX-MDCIF 0.1.0. Subcommands: mdcif open \| modes \| morph \| animate \| porcupine.` | Pass |
| 4 | `usage mdcif` | none | 6 commands with options | all listed with options (camelCase `minLength`) | Pass |
| 5 | `mdcif open` | `gb1_meld_300K.cif` | models #1.1, #1.2 + summary | #1.1, #1.2 (435 atoms each); summary: global 60/11/8%, model sets 26/20/8% and 20/14/9%, same as `mdcif info`; SS computed | Pass |
| 6 | `mdcif open` | attributes | `s.mdcif_data`, `s.mdcif_model` on each submodel | #1.1: `MdcifFile`, 1; #1.2: `MdcifFile`, 2; group #1 has none | Pass |
| 7 | `mdcif open` | quoted path with spaces | opens | opens | Pass |
| 8 | `mdcif open` | relative path; `~/...` path | opens | opens | Pass |
| 9 | `mdcif open` | same file twice | second copy #2.1/#2.2 | as expected | Pass |
| 10 | `mdcif open` | missing file | clear error | `File '...' does not exist` (ChimeraX argument check) | Pass |
| 11 | `mdcif open` | `gb1_meld_300K.bcif` | clear error | `not a text mmCIF file (BinaryCIF is not supported here)` | Pass |
| 12 | `mdcif open` | a directory | clear error | **`IsADirectoryError` traceback** | **Fail (F3)** |
| 13 | `mdcif open` | `README.md` | clear error | `no _atom_site` | Pass |
| 14 | `mdcif open` | PDB 3GB1 (32 NMR models, no modes) | opens; mode commands refuse | 32 models attached; `animate`/`porcupine`: `no modes for model 1` | Pass |
| 15 | plain `open` then `mdcif animate #1.1` | | refuse | `#1.1 was not opened with 'mdcif open'` | Pass |
| 16 | `save s.cxs`, `close session`, `open s.cxs` | after `mdcif open` + porcupine | mdcif commands keep working | models and arrows restored, but `mdcif_data` is gone: `mdcif modes` says no mdcif structures; `animate` refuses | **Limitation (L1)** |
| 17 | `mdcif modes` | nothing open | warning | `no structures opened with 'mdcif open'` | Pass |
| 18 | `mdcif modes` | none / `#1` / `#1.2` / two files | summary per file | one summary per file (with `#1.2` the whole file's summary) | Pass |
| 19 | `mdcif morph #1` | defaults | morph model 1 → 2 → 1 and play | runs `morph #1.1 #1.2 frames 20 wrap true play true`; new #2 with 41 coordsets; frame 1 = model 1 (RMSD 0.000 Å), frame 21 = model 2 (0.000), frame 41 = model 1; source models hidden; plays (active coordset 4, 8, …, 40) once and stops at 41 | Pass |
| 20 | `mdcif morph` | `#1.1,2 frames 5 wrap false` | 6 frames ending on model 2 | 6 frames, last = model 2 (RMSD 0.000) | Pass |
| 21 | `mdcif morph` | `#1.2 #1.1` | model order | sorted to `#1.1 #1.2` | Pass |
| 22 | `mdcif morph` | `frames 1`, `frames 0` | small morph or error | 3-frame morph each, no error | Pass |
| 23 | `mdcif morph` | `#1.1`, `#2` (not mdcif), `#99`, nothing | error | `need at least two models opened with 'mdcif open'` / parser error | Pass |
| 24 | `mdcif morph #1,2` | two files open | ? | morph `#1.1 #2.1 #1.2 #2.2`: files interleaved (N4) | Note |
| 25 | `mdcif animate #1.1` | defaults | copy oscillating ±3 σ along mode 1, 30 frames, looping | #2, 30 coordsets, source hidden and unchanged; plays and loops (3, 6, …, 24, then wraps); all 435 atoms equal core `mode_frames` (max diff 3.6e-15 Å) | Pass |
| 26 | `mdcif animate` | `mode 2 amplitude 2 frames 10`; `mode 3`; `#1.2 mode 1`; `#1.2 mode 1 scope global`; `#1.1 mode 2 scope global`; `amplitude 0`; `frames 1`; `amplitude -3` | k·σ·v, side chains follow their CA | all equal core `MdcifViewer.mode_frames` (max diff ≤ 7.1e-15 Å); `amplitude 0` static; `frames 1` single frame | Pass |
| 27 | log hint after `animate` | `coordset #2 stop` | stops playback | **`Expected a keyword`**; the working syntax is `coordset stop #2` | **Fail (F1)** |
| 28 | `mdcif animate` | `frames 0`, `frames -5` | clear error | **`IndexError: Requested active coord set not in coord sets` traceback** | **Fail (F2)** |
| 29 | `mdcif animate` | `mode 0`, `mode 4`, `mode -1` | error | `mode N not in 1..3` | Pass |
| 30 | `mdcif animate` | `scope foo` | error | `Should be one of 'cluster' or 'global'` | Pass |
| 31 | `mdcif animate` | `#1` (2 structures), `#1.1-2`, `#99`, nothing | error | `must specify 1 atomic structure, got 2/0` / `empty atom specifier` | Pass |
| 32 | `mdcif animate #2` | the animated copy | refuse | `#2 was not opened with 'mdcif open'` (copies carry no mode data) | Pass |
| 33 | `mdcif porcupine #1.1` | defaults | orange arrows on CA atoms | Surface #1.1.1, 51 arrows, colour (255,140,0); arrows seen on the CAs in the PNG; starts/tips equal PyMOL plugin (max diff 7.3e-7 Å) and core `MdcifViewer.arrows` (4.6e-7 Å) | Pass |
| 34 | `mdcif porcupine` | `#1.1 mode 2 scale 2 color cornflowerblue` | 2 σ arrows, blue | 34 arrows, (100,149,237); = PyMOL | Pass |
| 35 | `mdcif porcupine` | `#1.1 mode 1 scope global` | global PC1 on model 1 | 55 arrows; = PyMOL and core | Pass |
| 36 | `mdcif porcupine` | `#1.2 mode 1`; `#1.2 mode 3 minLength 0` | arrows on model 2 | 46 / 56 arrows; = PyMOL and core | Pass |
| 37 | `mdcif porcupine` | `radius 0.3`; `color #ff000080`; `scale -3`; `min_length 1` | applied | applied (alpha 128 kept; reversed arrows; 36 arrows) | Pass |
| 38 | `mdcif porcupine` | `scale 0`, `minLength 100` | no arrows | log says `0 arrows`, but an empty Surface model is still added (N5) | Pass (note) |
| 39 | `mdcif porcupine` | `radius 0` | error or visible arrows | **log says `51 arrows`, draws zero-width (invisible) arrows** | **Fail (F4)** |
| 40 | `mdcif porcupine` | `mode 0`, `mode 9`, `color notacolor`, `scope both`, `#1`, `#99`, nothing | error | clear error each time | Pass |
| 41 | PyMOL vs ChimeraX picture | model 1 mode 1, same orientation | same arrows | same arrow pattern (`scratch/cxtest/pymol_porc_m1_mode1.png` vs `cx_porc_m1_mode1.png`); ChimeraX draws full-size heads on short arrows (N6) | Pass |
| 42 | `help mdcif` | | help page | falls back to the usage text (no HTML help in the bundle) | Note |

Not checked (they need the GUI or another OS): `mdcif open browse` (file dialog), the morph
slider ChimeraX shows in the GUI, how smooth playback looks on screen, mouse interaction, the
Windows route `devel install C:/Users/namir/code/mdcif/viewers/chimerax`, and macOS. Playback was
checked headless by reading `active_coordset_id` after `wait N` and by saving PNGs of different
frames.

## Failures

### F1: wrong "stop" hint after `mdcif animate`

```
mdcif open examples/data/3gb1/gb1_meld_300K.cif
mdcif animate #1.1
  -> #2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset #2 stop' to stop)
coordset #2 stop
  -> coordset #2 stop
     ............^
     Expected a keyword
coordset stop #2      # works: playback stops
```

Cause: `viewers/chimerax/src/cmd.py:148`, the message text. In ChimeraX 1.12 the usage is
`coordset stop [structures]` (`usage coordset`). The docstring at the top of `cmd.py` doesn't
mention stopping, so only the log message needs to change.

### F2: `mdcif animate ... frames 0` (or negative) gives a Python traceback

```
mdcif animate #1.1 frames 0
Traceback (most recent call last):
  File ".../chimerax/mdcif/cmd.py", line 138, in mdcif_animate
    copy.add_coordsets(xyz, replace=True)
  File ".../chimerax/atomic/molobject.py", line 1808, in add_coordsets
    f(self._c_pointer, replace, pointer(xyzs), *xyzs.shape[:2])
IndexError: Requested active coord set not in coord sets
```

Cause: `mode_frames` returns a `(0, n, 3)` array for `frames <= 0`, and `add_coordsets`
(`cmd.py:138`) cannot replace all coordsets with none. The copy made at `cmd.py:137` is then
dropped without being added. Suggest raising `UserError` for `frames < 1` before copying
(`frames 1` works but gives a static copy, so `frames >= 2` may be the better minimum).

### F3: `mdcif open <directory>` gives a Python traceback

```
mdcif open examples/data/3gb1
Traceback (most recent call last):
  File ".../chimerax/mdcif/cmd.py", line 80, in mdcif_open
    data = MdcifFile(path)
  File ".../chimerax/mdcif/mdcif_data.py", line 187, in __init__
    t = read_tables(path)
  File ".../chimerax/mdcif/mdcif_data.py", line 83, in read_tables
    with open(path, encoding="utf-8", errors="replace") as fh:
IsADirectoryError: [Errno 21] Is a directory: '.../examples/data/3gb1'
```

Cause: `cmd.py:81` catches only `ValueError`. Any `OSError` from `read_tables`
(`mdcif_data.py:83`), such as a directory or an unreadable file, escapes. A missing file is
caught earlier by ChimeraX's `OpenFileNameArg`. Suggest `except (ValueError, OSError)`.

### F4: `mdcif porcupine ... radius 0` draws nothing but reports arrows

```
mdcif porcupine #1.1 mode 1 radius 0
  -> #1.1.1: 51 arrows, cluster mode 1 of model 1, 3 sd      (3111 vertices, all arrows zero width)
```

Cause: `radius` is passed unchecked to `arrow_mesh` (`cmd.py:170`; head radius = 2.7 × radius),
so `radius 0` gives degenerate, invisible geometry. Suggest `UserError` for `radius <= 0`.

### L1 (limitation): mode data is lost when a session is saved and restored

```
mdcif open examples/data/3gb1/gb1_meld_300K.cif
mdcif porcupine #1.1 mode 1
save s.cxs
close session
open s.cxs                 # models #1.1, #1.2 and arrows #1.1.1 come back
mdcif modes                # WARNING: no structures opened with 'mdcif open'
mdcif animate #1.1         # #1.1 was not opened with 'mdcif open'
```

Cause: `cmd.py:89` stores `mdcif_data` / `mdcif_model` as plain Python attributes, and these are
not saved in sessions. Options: register a string attribute holding the file path
(`AtomicStructure.register_attr(session, "mdcif_path", "MDCIF", attr_type=str)`) and re-read the
file lazily in `_data()`, or document "re-run `mdcif open` after restoring a session". The
how-to currently says the latter.

### W1 (build warning): `project.license` table deprecated

`viewers/chimerax/pyproject.toml:11` `license = { text = "MIT" }` triggers
`SetuptoolsDeprecationWarning: project.license as a TOML table is deprecated ... remove deprecated
calls to avoid build errors in the future` on every `devel install`. Use `license = "MIT"`
(SPDX string). Check that the ChimeraX 1.12 bundle builder accepts it before changing.

## Notes (not bugs, for the builder to decide)

- N1: `mdcif open` logs ChimeraX's own warning `This mmCIF file contains IHM ... data. You may
  want to open it ... "open ... format ihm"`. It is harmless. The how-to tells users to ignore it.
- N2: `mdcif morph` plays once and stops on the last frame (ChimeraX `morph ... play true`). The
  PyMOL plugin loops (`mplay`). To replay: `coordset #2`; to loop: `coordset #2 1,41 loop 10`
  (both verified).
- N3: Animated copies are all named `<file> cluster mode N` with no model number, so the copies
  for model 1 and model 2 have the same name (`cmd.py:137`). Something like
  `<file> model 2 cluster mode 1` would help.
- N4: With two mdcif files open, `mdcif morph #1,2` interleaves them (`#1.1 #2.1 #1.2 #2.2`),
  because `cmd.py:121` sorts by model number only. Sorting by `(file, model)` or refusing
  structures from different files would be clearer.
- N5: Zero arrows (e.g. `scale 0`, or `minLength` above every arrow) still add an empty Surface
  model. A warning and no model might be cleaner. The log does say `0 arrows`.
- N6: ChimeraX arrow heads stay full size (2.7 × radius, up to 1 Å long) on short arrows. The
  PyMOL plugin shrinks heads on short arrows (`viewers/pymol/mdcif_pymol/__init__.py:130`,
  `head_r = min(2.7 * r, 0.5 * head + r)`). Short arrows therefore look like cones in ChimeraX
  (`mdcif_data.arrow_mesh`, `mdcif_data.py:375`). This is cosmetic.
- N7: `mdcif animate` hides only its source model. The other cluster model stays visible over the
  animation, and porcupine arrows drawn on the source are hidden with it (they are its child
  models). `show #1.1 models` brings them back.
- N8: `amplitude -3` logs `+/--3 sd` (`cmd.py:148`). This is cosmetic.
- N9: `mdcif modes #1.2` prints the summary of the whole file, not just model 2.

## Re-test after fixes (2026-10-15)

The builder changed `viewers/chimerax/src/cmd.py` and `pyproject.toml` (`ChimeraX-Core ~=1.7`).
The two `mdcif_data.py` copies are unchanged and still identical. I re-tested on the same
ChimeraX 1.12 with the same headless invocation (`scratch/cxtest/cx.sh`). I did not use the
builder's checks in `scratch/builder/`.

**Install:** fresh, as a user would: `rm -rf viewers/chimerax/dist`, then
`chimerax --nogui --exit --cmd "devel install /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax"`
(log: `scratch/cxtest/devel_install_retest.log`). It rebuilt the wheel and ended with
`Installed ChimeraX-MDCIF (0.1.0)`. The installed `__init__.py`, `cmd.py` and `mdcif_data.py`
are byte-identical to `viewers/chimerax/src/`, and the metadata says
`Requires-Dist: ChimeraX-Core~=1.7`. The setuptools `project.license` deprecation warning (W1) is
still printed.

**Summary:** F1–F4 are fixed, and so are notes N3, N4, N5 and N8. All the new behaviours work.
Regressions are unchanged:
- `animate` frames equal the core package's `mode_frames` to within 7.1e-15 Å in 8 cases. This
  includes an animation started from an animated copy that was mid-playback.
- `porcupine` arrows equal the PyMOL plugin's to within 1e-6 Å, and the core package's
  `MdcifViewer.arrows` to within 9.2e-7 Å.
- The morph still passes exactly through both models (RMSD 0.000 Å).
- The four README figures re-rendered pixel-identical.

There is **one new minor failure (F5)**: after atoms are deleted from an animated copy, the copy
no longer starts from the deposited model. L1 (sessions) is unchanged, as expected.

Scripts: t1–t5 re-run unchanged (logs replaced; first-run logs and outputs are in
`scratch/cxtest/run1/`). New scripts are `t10_new.py` (log `t10_new.log`), `t11_edge.py` and `t12_readme.py`.
`cmp_animate.py` gained a case for animating a copy.

### Re-test results

"Row" is the row number in the first table; R rows are new.

| Row | Item | Input | First run | Re-test | Result |
|---|---|---|---|---|---|
| 1 | `devel install` | after `rm -rf viewers/chimerax/dist` | installed, W1 warning | installed, W1 warning | Pass |
| 3–4 | `mdcif`, `usage mdcif` | | status line, 6 commands | same | Pass |
| 5 | `mdcif open` | `gb1_meld_300K.cif` | #1.1, #1.2 named `gb1_meld_300K.cif` | #1.1 `Cluster 1 medoid (frame 142700, t = 285.402 ns)`, #1.2 `Cluster 2 medoid (frame 127120, t = 254.242 ns)`; group #1 keeps the file name; summary unchanged | Pass |
| 6 | `mdcif open` | attributes | data + model 1/2 | same | Pass |
| 7–9 | `mdcif open` | spaces, relative, `~`, same file twice | open | open | Pass |
| R1 | `mdcif open` | quoted paths with `;`, `#`, `'` or `"` in the file name | | all open (path quoting now uses `FileNameArg.unparse`) | Pass |
| R2 | `mdcif open` | `;` in a **directory** name (`semi;dir/gb1.cif`) | | `'.../semi' has no suffix`; plain ChimeraX `open` fails the same way, so this is ChimeraX's parsing, not the bundle | Pass (ChimeraX limit) |
| 10, 11, 13 | `mdcif open` | missing file, `.bcif`, `README.md` | clear errors | same | Pass |
| 12 | `mdcif open` | a directory | `IsADirectoryError` traceback | `UserError: [Errno 21] Is a directory: '...'` | **Pass (F3 fixed)** |
| 14 | `mdcif open` | PDB 3GB1, 32 NMR models | 32 models, refused modes | same; submodels are now named `model 1` … `model 32` (no `_ihm_model_list`), and the group keeps `3gb1.cif` | Pass (note N11) |
| 15 | plain `open`, then `mdcif animate` | | refused | same | Pass |
| 16 | session save/restore | | mode data lost | still lost, also on animated copies (`#2 was not opened with 'mdcif open'`) | Limitation (L1) |
| 17–18 | `mdcif modes` | nothing open / all / `#1` / `#1.2` / two files | | same; with animated copies open, still one summary per file (`mdcif modes #2` on a copy works) | Pass |
| 19–21 | `mdcif morph` | `#1`; `frames 5 wrap false`; `#1.2 #1.1` | correct | same: 41 frames, frame 1 = model 1, 21 = model 2, 41 = model 1 (RMSD 0.000); 6-frame no-wrap ends on model 2; morph model now named `Morph - Cluster 1 medoid (...)` | Pass |
| 22 | `mdcif morph` | `frames 1` / `frames 0` / `frames -2` | 3-frame morphs, no error | `frames 1`: 3-frame morph; `frames 0`, `-2`: `frames must be at least 1` | Pass |
| 23 | `mdcif morph` | one model, a non-mdcif model, `#99`, nothing | errors | same | Pass |
| 24 | `mdcif morph #1,2` | the file opened twice | interleaved `#1.1 #2.1 #1.2 #2.2` | `#1.1 #1.2 #2.1 #2.2` (file, then model) | **Pass (N4 fixed)** |
| R3 | `mdcif morph` | `#1-3` with animated copies #2, #3 | | copies skipped: `morph #1.1 #1.2` | Pass |
| R4 | `mdcif morph` | only copies (`#2,3`); a model plus a copy (`#1.1 #2`) | | `need at least two models opened with 'mdcif open'` | Pass |
| 25 | `mdcif animate #1.1` | defaults | correct, plays, loops | same; copy named `gb1_meld_300K.cif model 1 cluster mode 1`; frames = core (3.6e-15 Å) | Pass |
| 26 | `mdcif animate` | the 8 option combinations of the first run | all = core | 7 still = core (≤ 7.1e-15 Å); `frames 1` is now refused on purpose (`frames must be at least 3`) | Pass |
| 27 | stop hint | log line | `coordset #2 stop`: error | log says `('coordset stop #2' to stop)`; running it verbatim stops playback (frame 4 stays 4) | **Pass (F1 fixed)** |
| 28 | `mdcif animate` | `frames 0`, `frames -5` | `IndexError` traceback | `UserError: frames must be at least 3` | **Pass (F2 fixed)** |
| R5 | `mdcif animate` | `frames 2` / `frames 3` | | `frames 2`: refused; `frames 3`: 3 frames, displacement 0 / 6.75 / 6.75 Å | Pass |
| 29–31 | `mdcif animate` | bad mode, bad scope, `#1`, `#1.1-2`, `#99`, nothing | errors | same | Pass |
| 32 | `mdcif animate #2` | an animated copy, mid-playback | refused | works: new copy #10 starts from the deposited model (all frames = core `mode_frames`, 3.6e-15 Å), not from #2's current frame | Pass (new behaviour) |
| R6 | copy attributes | after `mdcif animate #1.1` | | copy has the same `mdcif_data` object, `mdcif_model` 1, and rest coords equal to #1.1's | Pass |
| R7 | copy placement | `turn y 90 models #1; move x 25 models #1; move y 10 models #1.1`, then `mdcif animate #1.1` | | copy frame 1 = moved source in scene coordinates (diff 0.0 Å) | Pass |
| R8 | copy of a moved copy | `move z 15 models #2`, then `mdcif animate #2 mode 2` | | new copy frame 1 = #2's rest frame in scene coordinates (0.0 Å); named `... model 1 cluster mode 2` | Pass |
| N8 | log text | `amplitude -3` | `+/--3 sd` | `+/-3 sd` | **Pass (fixed)** |
| 33–36 | `mdcif porcupine` | defaults; mode 2 scale 2 blue; scope global; #1.2 mode 1; #1.2 mode 3 minLength 0 | = PyMOL and core | same arrow counts (51/34/55/46/56); = PyMOL (≤ 1.0e-6 Å) and core (≤ 9.2e-7 Å); arrows on the CAs in the PNG | Pass |
| 37 | `mdcif porcupine` | `radius 0.3`, `color #ff000080`, `scale -3`, `min_length 1` | applied | same (scale −3 = core, 4.7e-7 Å) | Pass |
| 38 | `mdcif porcupine` | `scale 0`, `minLength 100`, `#1.2 mode 3 minLength 2` | empty surface added | `UserError: no arrows to draw for cluster mode 1 at 0 sd with minLength 0.5 A` (and similar); no model added | **Pass (N5 fixed)** |
| 39 | `mdcif porcupine` | `radius 0`, `radius -0.2` | invisible arrows | `UserError: radius must be positive` | **Pass (F4 fixed)** |
| R9 | `mdcif porcupine` | `minLength -1` / `minLength 0` | | `minLength must not be negative` / 56 arrows | Pass |
| R10 | `mdcif porcupine` | on a hidden model (`#1.2`, or `#1.1` after `animate`) | silent | arrows drawn, plus `WARNING: #1.1 is hidden, and so are its arrows ('show #1.1 models' to show them)` | Pass |
| R11 | `mdcif porcupine #2` | on a playing copy (at frame 8) | refused | 51 arrows, identical to `porcupine #1.1` (scene diff 0.0 Å). In the PNGs the arrows sit on the CAs at frame 1, and at frame 8 (+3 sd) the moved CAs sit at the arrow tips | Pass |
| R12 | `mdcif porcupine` | on a moved source and on its copy | | arrows on the copy = arrows on the source (0.0 Å); starts on the moved CA atoms (2.8e-7 Å) | Pass |
| 40 | `mdcif porcupine` | bad mode, color, scope, `#1`, `#99`, nothing | errors | same | Pass |
| 42 | `help mdcif` | | usage text only | same | Note |
| R13 | `mdcif porcupine #2` | playing copy at frame 7 after `hide #2&sidechain` | | arrows identical to `porcupine #1.1` (0.0 Å): hiding is safe | Pass |
| R14 | `mdcif morph all` | models, a playing copy and arrow models open | | `morph #1.1 #1.2`: copies and arrows ignored | Pass |
| R15 | `porcupine` / `animate` on a copy after `delete #2 & sidechain & ~@CA` | copy stopped at frame 7 | | arrows start on the **current frame's** CAs (up to 7.42 Å from the deposited model), and the new animation starts there too (7.02 Å off), with no message | **Fail (F5, new)** |

Not re-checked, for the same reasons as before: the GUI-only items (`mdcif open browse`, the
morph slider, on-screen playback), Windows, and macOS.

### F5 (new, minor): a copy with deleted atoms no longer starts from the deposited model

```
mdcif open examples/data/3gb1/gb1_meld_300K.cif
mdcif animate #1.1          # copy #2 starts playing
wait 7; coordset stop #2    # #2 is now at frame 7
delete #2 & sidechain & ~@CA
mdcif porcupine #2          # arrows start on the frame-7 CAs (7.42 A from the deposited model)
mdcif animate #2            # the new animation swings around frame 7, not the deposited model
```

No error or warning is shown (reproduce with `scratch/cxtest/t11_edge.py`). Cause:
`_rest_coords` (`viewers/chimerax/src/cmd.py:76-82`) keeps the rest frame as a fixed array,
`mdcif_rest_coords` (set at `cmd.py:170`). After a deletion the lengths differ (224 atoms vs
435), so it silently falls back to `structure.atoms.coords`, the current playback frame. A
possible fix: the copy's own first coordset (`structure.coordset(1).xyzs`) is the rest frame,
and ChimeraX keeps coordsets in step with deleted atoms. Hiding atoms (`hide`) does not trigger
this; only deleting them does.

### Status of the notes and limitations

| Item | Status |
|---|---|
| L1 sessions | unchanged: the mode data is lost on restore, for models and copies |
| W1 setuptools license warning | unchanged (`pyproject.toml:11`) |
| N1 IHM warning from ChimeraX | unchanged (harmless) |
| N2 morph plays once | unchanged (ChimeraX `morph`); `coordset #N` replays, `coordset #N 1,41 loop 3` loops (re-checked) |
| N3 copy names | fixed: `<file> model N <scope> mode M` |
| N4 morph across files | fixed: file order, then model |
| N5 empty arrow model | fixed: refused with a message |
| N6 full-size heads on short arrows | unchanged (cosmetic) |
| N7 hidden source hides its arrows | eased: porcupine warns, and porcupine works on the copy |
| N8 `+/--3 sd` | fixed |
| N9 `mdcif modes #1.2` prints the whole file | unchanged |
| Row 42, no HTML help | unchanged |
| N11 (new) | submodels of a file without `_ihm_model_list` (e.g. a plain PDB NMR entry) are now named `model 1`, `model 2`, … instead of the file name; the group model keeps the file name. The morph model is named after model 1 (`Morph - Cluster 1 medoid (...)`). This is cosmetic. |

## Round 3: open any way (2026-10-15)

Bundle 0.2.0. It adds a new `attach.py`, an "add models" handler installed by `custom-init`,
that attaches mdcif data however the file is opened. The commands also attach lazily, and the
`mdcif_*` attributes are now registered, so they are saved in sessions. Tested on the same
ChimeraX 1.12, headless as before (`scratch/cxtest/cx.sh`) and **with the real window on a
virtual display** (`xvfb-run -a -s "-screen 0 1280x1024x24"
scratch/chimerax/chimerax-gui.sh --exit --script FILE`). **Don't reuse that command:** on RHEL,
`xvfb-run` starts Xvfb without `-auth`, so while it runs any user on the node can connect to
the display; see [Round 4](#round-4-notebook-2026-10-16) for a safe way. I did not use the builder's checks in
`scratch/builder/`. Scripts and logs are in `scratch/cxtest/`: `r3_*.py` / `r3_*.log`; GUI
outputs are in `scratch/cxtest/gui/`; round-2 outputs were moved to `scratch/cxtest/run2/`.

**Summary:**
- Opening the file the normal way works in every form tried, and all four commands then work.
  The forms tried: `open`, File → Open through the real menu action and Qt dialog, a Qt drop
  event, two files in one `open`, `.mmcif`, and `.CIF`.
- Sessions now keep the data (L1 fixed), and F5 is fixed. Deleted atoms are handled exactly.
- All regressions are unchanged.
- Opening ordinary files is not noticeably slower.
- Two problems are both about **installing**:
  - **R3-F1:** the documented safe-mode route crashes ChimeraX when it has a window. It works
    only with `--nogui`.
  - **R3-F2:** a plain `devel install` over an installed 0.2.0 never replaces the code. This is
    what the builder said, now verified. ChimeraX even logs "Successfully installed".
- A route that works everywhere I could test, window or not, with no restart:
  `toolshed uninstall ChimeraX-MDCIF` then `devel install PATH`.

### Install routes

| Item | Route | Result | Pass/fail |
|---|---|---|---|
| I1 | `rm -rf viewers/chimerax/dist`; `PYTHONPATH= chimerax --nogui --safemode --exit --cmd "devel install .../viewers/chimerax"` | `Installed ChimeraX-MDCIF (0.2.0)`; installed `__init__.py`, `attach.py`, `cmd.py`, `mdcif_data.py` byte-identical to `src/`; next start: `mdcif` says "Attaching mdcif data to opened .cif files: on." Repeated later over an installed same-version bundle: also replaces it | Pass |
| I2 | plain `devel install` (no `--safemode`, no window) with 0.2.0 installed, from a same-version copy with a marker in `cmd.py` | `Deferring bundle installation` / `A bundle is currently in use.  ChimeraX must be restarted to finish installing.`; on restart pip prints "chimerax-mdcif is already installed with the same version as the provided wheel. Use --force-reinstall", ChimeraX logs `Successfully installed 'chimerax_mdcif-0.2.0-py3-none-any.whl'`, and the marker is **not** installed | Fail (R3-F2; ChimeraX behaviour, as the builder said) |
| I3 | the same with the window | modal dialog "Restart ChimeraX?" / "A bundle is currently in use.  ChimeraX must be restarted to finish installing." / "Do you want to restart now?" [Restart Now] [Restart Later]; the wheel is queued in `~/.cache/ChimeraX/1.12/installers/on_restart`; the next start is the same no-op | Fail (R3-F2) |
| I4 | plain `devel install` + restart, copy with the version bumped to 0.2.1 | deferred, then on restart "Found existing installation: ChimeraX-MDCIF 0.2.0 … Successfully installed chimerax-mdcif-0.2.1"; the new code is active | Pass |
| I5 | `toolshed uninstall ChimeraX-MDCIF; devel install PATH` in **one** session, no window and with the window, same-version marker copy | uninstalls at once ("Removed ChimeraX-MDCIF (0.2.0)"), installs at once, no dialog; `mdcif` shows the marker in the same session; `open FILE` attaches, porcupine works; next start keeps it | Pass (recommended route) |
| I6 | upgrade from 0.1.0 (built from git HEAD, not used in the session) with plain `devel install` | installs at once; attach-on-open is on in the same session | Pass |
| I7 | the same, but an `mdcif` command already ran with 0.1.0 | `Installed ChimeraX-MDCIF (0.2.0)`, then `ToolshedError: bundle forgot to override initialize method` / `... custom initialization failed` (the old module is still loaded); after a restart everything works | Note (ChimeraX; restart fixes it) |
| I8 | GUI with `--safemode` (`chimerax-gui.sh --safemode --exit --cmd "devel install ..."`, and with just `--cmd version`) | ChimeraX crashes while building the window: `BUG: AttributeError: 'Session' object has no attribute 'main_view'` (`chimerax/ui/graphics.py`, line 23, from `ui/gui.py` `MainWindow` in `sess.ui.build()`), before any command runs | **Fail (R3-F1)** |
| I9 | Windows safe mode | `ChimeraX --help` lists `--safemode`; the user guide's `options.html` doesn't document it. Since safe mode with the window crashes (I8) and Windows' ChimeraX normally starts with its window, I couldn't verify a Windows safe-mode route; I5 needs no flags | Not checked (no Windows) |

`toolshed uninstall` was immediate in both modes (no restart needed). In safe mode the `open`
command is unavailable (ChimeraX skips all bundle managers), so safe mode is only good for
installing.

### Opening and the commands

| Item | Input | Expected (builder's claim) | Actual | Pass/fail |
|---|---|---|---|---|
| R1 | `mdcif` | attach-on-open on | `... Attaching mdcif data to opened .cif files: on.` | Pass |
| R2 | plain `open FILE` | data attached, one summary, all four commands work | #1.1/#1.2 named `Cluster 1 medoid (...)` / `Cluster 2 medoid (...)`, `mdcif_model` 1/2, `mdcif_path` set; the summary is logged once; `mdcif modes`, `porcupine #1.1` (51 arrows), `animate #1.1` and `animate #1.2 mode 2 scope global` (both = core `mode_frames`, 3.6e-15 Å), `morph #1` all work | Pass |
| R3 | `mdcif open FILE` | one summary | one summary | Pass |
| R4 | File → Open (GUI) | data attached | the real `&Open...` menu action opened ChimeraX's Qt file dialog ("All files (*)" filter); the script typed the full path into "File name" and clicked **Open**; the Log shows `open <path>`, #1.1/#1.2 have data, one summary; `porcupine`, `animate`, `modes` work. (`accept()` alone didn't close the dialog: my first two attempts hung until the script clicked the button.) | Pass |
| R5 | drag and drop (GUI) | data attached | a Qt `QDragEnterEvent` (accepted) and `QDropEvent` with the file URL sent to the main window → `MainWindow.dropEvent` → `open <path>`; data attached, one summary | Pass (synthesized Qt events, not an OS drag) |
| R6 | GUI playback and pictures | | `wait 3` steps: animate frames 3, 6, 9, …; `coordset stop` stops; morph 4, 8, 12, …; `save` PNGs from the window render correctly (looked at). The Models panel lists the cluster names and the copy | Pass |
| R7 | `open 3gb1` (fetch) | silent; commands refused | nothing logged by the bundle; `porcupine`/`animate`: `#1.1 has no mdcif data (open an mdcif .cif file with 'open' or 'mdcif open')`; `modes`: `no structures with mdcif data`; `morph`: `need at least two models with mdcif data (animate copies don't count)` | Pass |
| R8 | `open FILE coordsets true` / `maxModels 1` / `format ihm` | one warning each, no data | `mdcif: gb1_meld_300K.cif has 2 models but was opened as one structure with 2 coordinate sets ('coordsets true'); ...` / `... opened as 1 structure(s) (#1); ...` / `mdcif: #1.1.1.1 #1.1.2.1 opened as IHM; for the mdcif commands open gb1_meld_300K.cif as mmCIF ...`; no data. The warning repeats once per later `mdcif` command (they retry attaching), followed by `has no mdcif data (open an mdcif .cif file ...)` | Pass (note N13) |
| R9 | two files in one `open`; the same file opened twice; `mdcif morph #1,3` | | both files attached, one summary each; the second open attached too; morph `#1.1 #1.2 #3.1 #3.2` | Pass |
| R10 | `mdcif morph all` after animate copies and a morph | copies skipped | the morph model and the `combine` copy get no data; `morph all` → `morph #1.1 #1.2` | Pass |
| R11 | `.mmcif`, `.CIF`, `mdcif open gb1.txt` | | all attached; porcupine works | Pass |
| R12 | `.cif.gz` | | `open`: ChimeraX itself refuses ("File reader requires uncompressed file"); `mdcif open`: `not a text mmCIF file (BinaryCIF is not supported here)`, a misleading message for gzip | Pass (note N14) |
| R13 | session with an animate copy and arrows, restored in a fresh ChimeraX | data back; `porcupine #1.2` and `animate #2` work | `mdcif: data of gb1.cif attached to #1.1 #1.2` and `... to #2`; the copy keeps `mdcif_copy` and its 30 frames (at frame 7); `porcupine #1.2` 46 arrows; `animate #2` starts from the deposited model (= core, 7.3e-7 Å; the session stores coordinates at reduced precision); `animate #1.1 mode 2`, `morph #1` work | **Pass (L1 fixed)** (note N12) |
| R14 | the same session after moving the `.cif` file | clean refusal | `#1.2: its file .../sessfile/gb1.cif is gone (moved since the session was saved?); open the mdcif file again` (also for `animate #2` and `#1.1`); `modes`: `no structures with mdcif data`; `morph`: the generic "need at least two models" | Pass (note N15) |
| R15 | a session saved by bundle 0.1.0 (first run, no registered attributes) | | data attached on restore from `filename`, one summary; porcupine, animate, morph work | Pass |
| R16 | F5: copy stopped at frame 7, `delete #2 & sidechain & ~@CA`, then `porcupine #2` / `animate #2` | from the deposited model | 51 arrows = core (5e-7 Å) on the deposited CAs; the new animation = core `mode_frames` for the 224 atoms left (3.6e-15 Å) | **Pass (F5 fixed)** |
| R17 | `delete #1.1 & sidechain & ~@CA; mdcif animate #1.1` (the "26 Å" bug) | frames = core | 224 atoms, = core (3.6e-15 Å); a copy of that copy, mode 2: = core; frame 8 picture looks right | Pass |
| R18 | `delete #1.2:1-5,40-42` (8 whole residues, their mode atoms gone), global mode 1 | | porcupine 47 arrows = core restricted to the residues left (4.7e-7 Å); animate 370 atoms = core (3.6e-15 Å) | Pass |
| R19 | regressions | unchanged | t1–t5 and t12 re-run, t10 re-run as `r3_t10.py` (adapted): same results as round 2; `cmp_animate.py` 8 cases ≤ 7.1e-15 Å; `cmp_porcupine_pymol.py` ≤ 1.0e-6 Å; the README figures, now made with plain `open`, pixel-identical | Pass |
| R20 | open speed for ordinary files | not noticeably slower | 4v6x (28.8 MB, 237,685 atoms), 3 opens each, same process: handler off 0.88/0.89/0.89 s, handler on 1.02/1.08/0.94 and 0.91/2.28/0.91 s (one outlier). The byte scan alone takes 15 ms; on a 288 MB file 0.14 s (0.46 s on the first, cooler read). The scan runs right after ChimeraX has read the file | Pass |

My old `t11_edge.py` no longer runs because it read the removed internal attribute
`mdcif_rest_coords`. `r3_delete.py` replaces it. This is not a bundle problem.

Not checked: Windows (safe mode, the native Windows file dialog, dragging from Explorer),
macOS, real mouse clicks (the dialog and the drop were driven through Qt from a script), the
OnDemand desktop itself (only Xvfb), and `mdcif open` with a structure-count mismatch. I found
no way to make `mdcif open` (always `open FILE format mmcif`) give a mismatch on this file; the
same check through plain `open` (`coordsets true`, `maxModels 1`) was verified. Screen captures
of the whole window (`import -window root`) show the 3D view correctly, but the Log and Models
panels stay blank or stale under Xvfb. The same happened with an ordinary PDB entry, and the
Models panel's items were correct when read through Qt, so this is a capture artifact, not the
bundle.

### R3-F1: the safe-mode install route crashes ChimeraX when it has a window

```
# on a display of your own (unsafe xvfb-run replaced; recipe in Round 4, re-verified 2026-10-16):
DISPLAY=:N XAUTHORITY=<cookie file> scratch/chimerax/chimerax-gui.sh --safemode --exit --cmd "version"
BUG: AttributeError: 'Session' object has no attribute 'main_view'
  File ".../chimerax/ui/graphics.py", line 23, in __init__
    self.view = ui.session.main_view
  ... chimerax/ui/gui.py, line 334, in build: self.main_window = mw = MainWindow(self, self.session)
  ... chimerax/core/__main__.py, line 832, in init: sess.ui.build()
```

This is ChimeraX 1.12 itself, not the bundle: safe mode skips all bundle managers, including
the graphics one, so the window can't be built. With `--nogui` safe mode works (I1). The install
comment at `viewers/chimerax/pyproject.toml:3`,
`chimerax --safemode --cmd "devel install <path to mdcif>/viewers/chimerax"`, has no `--nogui`.
On any machine with a display (including the Windows user's), that command crashes. Suggest
documenting `--nogui --safemode --exit` there, or recommending I5
(`toolshed uninstall ChimeraX-MDCIF` then `devel install PATH`), which needs no flags, works
with or without the window, and needs no restart.

### R3-F2: a plain `devel install` over an installed 0.2.0 does not update the code

As the builder said: the bundle's custom init makes ChimeraX treat it as "in use", so the
install is deferred to the next start (I2, and I3 with the window's dialog). That start runs
`pip install --upgrade` without `--force-reinstall`, which skips a wheel with the same version.
ChimeraX's restart code (`chimerax/core/__main__.py` `restart_action`) still logs "Successfully
installed". Users updating the bundle this way silently keep the old code. Workarounds verified:
I5 (uninstall, then install, in one session), I1 (`--nogui --safemode`), or bumping
`__version__` for every change (I4).

### Notes from round 3

- N12: after restoring a session that has an animate copy, `mdcif modes` prints the file's
  summary twice. The restore log shows two attach calls (`... attached to #1.1 #1.2`, then
  `... attached to #2`). Apparently the copy arrives in a separate "add models" call, so it
  gets its own `MdcifFile` object, and `mdcif_modes` deduplicates by `id(data)`
  (`cmd.py:161-164`). This is cosmetic.
- N13: with a refused opening mode (`coordsets true`, `maxModels`, `format ihm`), each later
  `mdcif` command repeats the warning (lazy attach retries, `cmd.py:58-61`), then says
  `has no mdcif data (open an mdcif .cif file with 'open' or 'mdcif open')`. The file is an
  mdcif file, so "open it with plain 'open'" would be more to the point.
- N14: `mdcif open x.cif.gz` says "BinaryCIF is not supported" (`mdcif_data.read_tables`'
  first-byte check). Plain `open` of a gzipped mmCIF is refused by ChimeraX itself anyway.
- N15: when the file has moved, `mdcif modes` and `mdcif morph` give their generic messages;
  only `porcupine`/`animate` say "its file … is gone".
- N16: the ChimeraX log's "Chain information for …" table now carries the first submodel's
  cluster name instead of the file name. The renaming in `attach.attach` runs before ChimeraX
  logs the table. This is cosmetic.
- W1 (setuptools `project.license` table warning) is still printed on every install.

## Round 4: notebook (2026-10-16)

The builder added a notebook, `examples/view/chimerax/view_mdcif.ipynb`. It is a ChimeraX
version of `examples/view/python/view_mdcif.ipynb`, driven by the new `src/mdcif/chimerax.py`
(class `ChimeraX`) and `src/mdcif/_chimerax_driver.py` (which runs inside ChimeraX). Tested on
the HiPerGator login node (no `$DISPLAY`, so the client made its own Xvfb), ChimeraX 1.12,
bundle 0.2.0. Per the new rule, I used **no `xvfb-run`** this round: all GUI runs went through
`mdcif.chimerax.ChimeraX`, plus one raw display of my own with `-auth` (recipe below). Scripts,
logs, the builder's and the fresh-run copies of the notebook and figures, and the movie frame
sheets are in `scratch/cxtest/r4/`.

**Summary:**
- The notebook runs cleanly as a user would run it: fresh in 81 s and again in 78 s, with no
  error outputs and nothing left behind.
- All 12 pictures and 3 movies are right; the re-run is pixel-identical to the builder's.
- All 71 ChimeraX commands it shows work when typed, and all 29 links are valid.
- The private channel and the private display hold up.
- pytest passes (69 in the full suite, including the 5 in `tests/test_chimerax.py`).
- Three failures, all small:
  - **R4-F1:** on a fresh run, a ChimeraX message box covers both whole-window pictures.
  - **R4-F2:** the hand-typed install steps miss `devel clean`, so an old wheel left in `dist/`
    gets installed.
  - **R4-F3:** if the notebook's Python is killed, its Xvfb stays running.

### Results

| # | Item | Result | Pass/fail |
|---|---|---|---|
| N1 | fresh run: `toolshed uninstall ChimeraX-MDCIF` (headless), then `cd examples/view/chimerax && PYTHONPATH= OMP_NUM_THREADS=4 jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=600 view_mdcif.ipynb` (mdcif env) | exit 0, **81 s**, 2,119,087 bytes, no error outputs, no stderr; cell 8 installed the bundle (`Installed ChimeraX-MDCIF (0.2.0)`, files byte-identical to `src/`). But cell 8 prints `Error: "ChimeraX-MDCIF" does not match any bundles` and leaves a ChimeraX message box open over the window (R4-F1) | **Fail (R4-F1)** |
| N2 | re-run with the bundle installed | exit 0, **78 s**, 2,296,842 bytes (the builder's size), no errors. All PNGs are pixel-identical to the builder's (only PNG "Creation Time" differs) and all three mp4s byte-identical | Pass |
| N3 | left behind after normal runs | none: no ChimeraX, Xvfb or QtWebEngine processes, no `/tmp/mdcif-x-*`, no `/tmp/chimerax-*.txt`, no `/tmp/.X11-unix` socket. A script that ends without `cx.close()` is also cleaned up | Pass |
| N4 | left behind when the Python process is SIGKILLed (e.g. a kernel killed by the OOM killer or `scancel`) | ChimeraX exits (its connection closes), but **Xvfb keeps running**, and `/tmp/mdcif-x-…/` and `/tmp/chimerax-….txt` stay | **Fail (R4-F3, minor)** |
| N5 | the 12 PNGs (looked at each) | `file_open.png`: ChimeraX's Qt dialog in `examples/data/3gb1`, `gb1_meld_300K.cif` highlighted and in "File name" ✓. `window_open.png`, `window_morph.png` (re-run): the whole window with the **current** Log (the last commands of that cell; for the morph, "Movie saved to …/morph.mp4"), the Models panel (group, both cluster models, the morph #2) and, for the morph, the coordinate-set slider at the bottom right, as the text says ✓. Porcupines: orange 51 arrows / green 34 at 2σ / purple 55 global on model 2, as their cells report ✓. `turn.png`: residues 9–13 as sticks, labelled GLY 9 … LYS 13 ✓. `hairpin.png`: residues 1–20 of both models ✓. `porcupine_turn.png`: the turn in pink with the longest arrows ✓. `effects.png`: rainbow cartoon, see-through surface, outlines ✓ | Pass (fresh-run window shots: R4-F1) |
| N6 | the 3 movies (frames pulled with ChimeraX's `ffmpeg`) | `model_1_mode_1.mp4` 62 frames, `model_2_mode_1.mp4` 61, `morph.mp4` 42; all 480×416, 25 fps, h264; no two consecutive frames identical. Mean pixel change frame to frame 4.2 / 1.5 / 1.9; the morph is furthest from frame 1 at frame 21 (= model 2). Frame sheets in `r4/sheet_*.png` show the loop swinging and the fold changing | Pass |
| N7 | Log text in the cells vs the pictures | consistent: cell 12's commands are the last lines of the Log in Figure 1, and cell 24's morph lines appear in the morph window shot. The window's Log also shows the helper commands the cells hide (`windowsize`, `movie record …`, `wait 41`, `movie encode …`); harmless. Arrow counts and colours match | Pass |
| N8 | install/update text (cell 7) for someone typing into ChimeraX by hand | first install, the Windows form (`devel install C:/Users/you/code/mdcif/viewers/chimerax`, marked untested), the update route (`toolshed uninstall` then `devel install`), the restart caveat and "custom initialization failed" are all correct as written. **Missing:** `devel clean`. With an old wheel in `viewers/chimerax/dist/` (e.g. from an earlier install), `devel install` builds 0.2.0 but installs the old one (R4-F2). The notebook's own cell runs `devel clean`, but the text the user types doesn't | **Fail (R4-F2)** |
| N9 | every command shown, typed verbatim (`r4/typed_commands.py`: 71 commands from all sections, markdown and cheat sheet, sent as text to a windowed ChimeraX) | **71/71 OK**, including the option tables, the atom-spec examples (`#1.1,2:12,39`, `:leu`, `@ca`, `#1.1:9-13 & sidechain`), `turn y 1 360`, `save mywork.cxs` + reopen, and the cheat sheet's `movie record` / `mdcif animate #1.1; wait 60` / `movie encode movie.mp4`. One caveat: `open ../../data/3gb1/gb1_meld_300K.cif` (cell 11, "would have done exactly the same") works only from the notebook's folder. That is the notebook's ChimeraX working folder, but not a user's own ChimeraX (note R4-N1) | Pass |
| N10 | text: plain, friendly, consistent with the Python notebook | yes: same intro, same section names (porcupine plots, bringing the modes to life, "More with …: pick residues, change the look" 5.1–5.4 ↔ 7.1–7.4), plus install, morph, sessions and a cheat sheet. Factual claims checked against the core package: the longest arrows are on the β1–β2 turn in all three modes of model 1 (residue 12: 7.8 / 5.6 / 3.9 Å) and after the helix (36–39 in mode 1); σ 2.8 vs 6.1 Å; frame 8 = +3σ; the slider; sessions | Pass |
| N11 | the 29 links | 26 external, all HTTP 200 with the right page (UCSF ChimeraX home, download page, 24 User Guide pages from `open` to `modelpanel`); 3 local (`../python/view_mdcif.ipynb`, `../../../viewers/chimerax`, `../../create/mdcif_3gb1.ipynb`) exist | Pass |
| N12 | private channel (`r4/r4_security.py` on a live `ChimeraX()`) | the client listened on `127.0.0.1:<random>` only during start-up. An intruder with a wrong token was cut off (`recv` → `b''`) and ChimeraX still connected and answered. After start-up the port refuses connections, and the Python process listens on nothing. ChimeraX's process tree listens on **no** TCP or Unix socket. The token is visible in ChimeraX's `/proc/<pid>/environ`, which is mode 0400, owner only. One weakness: a local user who connects and sends nothing holds the start-up for 10 s per connection (denial of service only; R4-N2) | Pass |
| N13 | private display | Xvfb runs as `/usr/bin/Xvfb -displayfd N -auth /tmp/mdcif-x-…/Xauthority -nolisten tcp -screen 0 1280x800x24 -dpi 96`. `xdpyinfo` with `XAUTHORITY=/dev/null` gives "No protocol specified", rc 1; with no XAUTHORITY and no `~/.Xauthority`, the same; with a wrong cookie, "Invalid MIT-MAGIC-COOKIE-1 key", rc 1; with the client's cookie (control), it connects. TCP 6000+N is not listening. The directory is 0700, the cookie 0600, and both are removed on close | Pass |
| N14 | `python -m pytest -q` (mdcif env, `PYTHONPATH= OMP_NUM_THREADS=4`) | **69 passed** in 30 s (17 warnings, all from MDAnalysis/numpy) | Pass |
| N15 | `pytest -v tests/test_chimerax.py` | 5 passed in 6 s: `test_find_chimerax`, `test_channel_with_fake_chimerax`, `test_chimerax_that_dies`, `test_log_text_display`, `test_real_chimerax` (a real windowed ChimeraX on its private Xvfb) | Pass |

Not checked:
- Windows and macOS.
- A real `$DISPLAY` (the OnDemand desktop, or ssh -X): the "window opens next to the notebook"
  path was not exercised; every run used the client's private Xvfb.
- Real mouse clicks. The dialog is driven through Qt by `_chimerax_driver.py`.

Cleanup: my round-3 `xvfb-run` that hit its timeout had left `/tmp/xvfb-run.JlHgll/` (only its
Xauthority file). I removed it, and the orphaned Xvfb from my SIGKILL test (N4), with its files.
Unrelated to ChimeraX: `/tmp` holds 22 `.com.google.Chrome.*` files from Oct 15 05:58–06:39,
probably headless Chrome from `mdcif.view.save_png` in the Python notebook.

**Safe virtual display for manual GUI runs** (replaces `xvfb-run`; used for the R3-F1 repro
above, and verified: a client without the cookie is refused):

```bash
d=$(mktemp -d); c=$(od -An -N16 -tx1 /dev/urandom | tr -d ' \n')
xauth -q -f $d/Xauthority add :0 . $c          # Xvfb loads every cookie in the file
Xvfb -displayfd 3 -auth $d/Xauthority -nolisten tcp -screen 0 1280x1024x24 3>$d/display & XPID=$!
sleep 2; n=$(tr -d '\n' < $d/display); xauth -q -f $d/Xauthority add :$n . $c
DISPLAY=:$n XAUTHORITY=$d/Xauthority scratch/chimerax/chimerax-gui.sh --exit --script FILE
kill $XPID; rm -rf $d
```

Or simply `with mdcif.chimerax.ChimeraX() as cx: ...`, which does the same.

### R4-F1: a fresh run leaves a ChimeraX message box over the window pictures

Reproduce: `PYTHONPATH= scratch/chimerax/usr/bin/chimerax --nogui --exit --cmd "toolshed
uninstall ChimeraX-MDCIF"`, then execute the notebook. Cell 8's output starts with

```
Error: "ChimeraX-MDCIF" does not match any bundles
```

The intended `(the plugin wasn't installed yet)` never prints. `toolshed uninstall` of a bundle
that isn't installed logs an error but doesn't fail, so `cx.run` doesn't raise and the
`except ChimeraXError` branch never runs. In GUI mode ChimeraX also shows that error in a
message box (text `"ChimeraX-MDCIF" does not match any bundles`, "Show this message again", OK).
It stays open and covers the 3D view in **Figure 1** (`window_open.png`, cell 12) and in the
morph window shot (`window_morph.png`, cell 26). Kept as evidence:
`scratch/cxtest/r4/figs_fresh/window_open.png` and `window_morph.png`. The builder's run had the
bundle installed, so it didn't show this. Suggested fixes:
- uninstall only when `toolshed list` lists MDCIF;
- or have the driver close leftover message boxes before a window shot;
- and fix or remove the `except` message.

### R4-F2: the hand-typed install steps miss `devel clean`, so a stale wheel is installed

```
# viewers/chimerax/dist/ still holds chimerax_mdcif-0.1.0-py3-none-any.whl from an earlier install
toolshed uninstall ChimeraX-MDCIF
devel install /path/to/viewers/chimerax
  -> Distribution is in .../dist/chimerax_mdcif-0.1.0-py3-none-any.whl
  -> Installed ChimeraX-MDCIF (0.1.0)          # the new 0.2.0 wheel is built but not installed
```

This was reproduced on a copy in `scratch/cxtest/r4/bundle_stale/`. With `devel clean
/path/to/viewers/chimerax` before `devel install`, 0.2.0 is installed. ChimeraX's builder installs
the first wheel it finds in `dist/`, as the comment in `viewers/chimerax/pyproject.toml` says.
The notebook's own cell 8 runs `devel clean`, but the instructions in cell 7 and the cheat sheet
don't. The Windows user is the one most likely to have an old `dist/` (any earlier
`devel install` leaves one). Suggest `devel clean PATH` before `devel install PATH` in both the
first-install and the update steps.

### R4-F3: an Xvfb is left running if the notebook's Python is killed

`r4/r4_noclose.py kill`: after `os.kill(os.getpid(), 9)` with a `ChimeraX()` open, ChimeraX
exits, but `/usr/bin/Xvfb -displayfd … -auth /tmp/mdcif-x-…/Xauthority -nolisten tcp` keeps
running, and its directory and `/tmp/chimerax-….txt` remain. The display still requires the
cookie, so this is a leak, not an opening. A normal exit, or no `close()`, is fine; the weakref
finalizer runs. Suggested fixes:
- start Xvfb with `-terminate` (this Xvfb supports it: "terminate at server reset") so it exits
  when ChimeraX, its only client, disconnects;
- or give it a parent-death signal (`prctl(PR_SET_PDEATHSIG)` in `preexec_fn`).

### Notes from round 4

- R4-N1: cell 11 says typing `open ../../data/3gb1/gb1_meld_300K.cif` "would have done exactly
  the same". That is true in the notebook's ChimeraX, whose working folder is the notebook's
  folder. In the user's own ChimeraX the relative path won't resolve. Suggest "(from this
  folder; in your own ChimeraX use the full path, or `cd` there first)".
- R4-N2: `_accept` (`src/mdcif/chimerax.py:203-228`) gives each connection up to 10 s to send
  its token, one at a time. A local user who keeps connecting and staying silent can delay or
  abort (after `timeout`, 180 s) the start-up. This is denial of service only; a shorter read
  timeout (1–2 s) would blunt it.
- W1 (setuptools `project.license` warning) is still printed by the notebook's `devel install`;
  it doesn't show because the cell prints only the last line.

## Round 4 re-test (2026-10-16)

The builder's fixes for R4-F1–F3 and R4-N1/N2 all check out:

| Item | Result | Pass/fail |
|---|---|---|
| fresh run (bundle uninstalled first) | exit 0, 76 s, no error outputs. Cell 8 prints only `Installed ChimeraX-MDCIF (0.2.0)` and the `mdcif` status, with no "Error:" line and no "closed a ChimeraX message box" note. `window_open.png` and `window_morph.png` (looked at): no message box, current Log and Models panel, the morph slider | Pass (R4-F1 fixed) |
| installed run (the outputs kept) | exit 0, 78 s, 2,297,364 bytes, no errors; cell 8 uninstalls and reinstalls | Pass |
| killed Python (`r4/r4_noclose2.py`: SIGKILL with a `ChimeraX()` open) | Xvfb and ChimeraX both exit within 10 s. `/tmp/mdcif-chimerax-…` stays, and the next `ChimeraX()` sweeps it; nothing is left after that run closes | Pass (R4-F3 fixed) |
| cells 7, 8, 11 and the cheat sheet | cell 7 and the cheat sheet have `devel clean PATH` before `devel install PATH`, in both first install and update; cell 8 uninstalls only if `toolshed list` shows MDCIF; cell 11 says the relative path works only from the notebook's folder and gives the full-path / `cd` alternative. Nit: cell 7's Windows example shows only the `devel install` line | Pass (R4-F2, R4-N1 fixed) |
| `python -m pytest -q` | 70 passed in 30 s; `tests/test_chimerax.py` 6 passed (new: `test_killed_python_leaves_nothing`) | Pass |

## Round 5: `mdcif plot` and the MDCIF Plot window (2026-10-29)

Bundle 0.3.0 adds two things:
- the command `mdcif plot distance|angle|dihedral ATOMS [mode] [scope] [amplitude] [frames]
  [new] [saveData] [saveImage]`;
- the tool **MDCIF Plot** (Tools → Structure Analysis), new files `viewers/chimerax/src/plot.py`
  and `tool.py`.

Both measure 2, 3 or 4 atoms at every frame of an `mdcif animate` copy. The window shows one
point per frame and marks the current frame. A click stops the motion at the clicked frame,
and two buttons save the plot and the data.

Test setup:
- **ChimeraX:** the same ChimeraX 1.12, headless (`scratch/cxtest/cx.sh`) and with its window
  on a private Xvfb (`-auth`, random cookie, `-nolisten tcp`) through `mdcif.chimerax.ChimeraX`.
  No `xvfb-run` and no `remotecontrol rest`.
- **GUI driving:** Python ran inside ChimeraX with `runscript`. Window clicks and drags were real
  Qt mouse events sent to the plot canvas. Ctrl-click picks were Qt mouse events sent to the
  graphics window at the atom's projected position. Buttons were pressed with `.click()`, and
  file dialogs were filled from a `QTimer`.
- **File:** `examples/create/1_basic/gb1_meld_300K.cif`.
- **Scripts and logs**, all in `scratch/cxtest/plot/`:
  - `h1.py` / `h1.log` (checks 1–6), `h2.py` / `h2.log` (7–10), `h3.py` (dihedral past 180°,
    label styling) and `cmp_core.py` (core-package comparison, mdcif env);
  - `gui/run_gui.py PART`, with parts `g1`–`g10` and logs `gui/g*.log`, plus the in-ChimeraX
    helpers `gui/gx_helpers.py`;
  - outputs in `out/`, `out2/`, `out3/` and `gui/out/`.

**Summary:**
- The bundle installs cleanly. `mdcif` lists `plot`, and 73 unit tests pass.
- Every number is right. Distances agree exactly with ChimeraX's own `distance` at every frame,
  and angles to 3e-14° (`angle` returns floats). Dihedrals agree with `torsion` to its printed
  6 digits. They also agree with the core package's `MdcifViewer.mode_frames` (the spec's k·σ·v
  rule, MDAnalysis `calc_*`). This holds for both models, cluster and global scope, modes 1–3,
  amplitudes −1.5 to 5 and 12, 20 and 30 frames.
- The window behaves as asked:
  - one point per frame, and several series of one kind overlay in one window;
  - the dot and the line follow playback;
  - a real click stops the motion at the clicked frame, and it stays stopped;
  - a drag steps through the frames;
  - Play and Stop work;
  - Save plot… / Save data… write files identical to the command's.
- Settings changes re-animate and re-measure, and the old copy is closed. Closing the copy,
  closing the window and sessions are all handled without errors or dialogs.
- **Failures:**
  - **R5-F2 (main):** with a plot window open, playback drops from about 58 to 17 frames/s. The
    whole matplotlib figure is redrawn at every frame, at 46 ms per draw.
  - **R5-F1:** an unwritable `saveData`/`saveImage` path still animates and adds the series
    before it fails.
  - **R5-F3 (minor):** the default file name `…_model1_cluster3_…` reads as "cluster 3".
  - **R5-F4 (minor):** the window's own hint ("Ctrl-click, then Ctrl-Shift-click") selects whole
    residues on the default cartoon display, so Add selected atoms refuses them.

### Setup

```bash
rm -rf viewers/chimerax/dist viewers/chimerax/build      # stale 0.2.0 wheel was in dist/
PYTHONPATH= scratch/chimerax/usr/bin/chimerax --nogui --safemode --exit \
    --cmd "toolshed uninstall ChimeraX-MDCIF; devel install /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax"
# log: scratch/cxtest/plot/install.log
#   Removed ChimeraX-MDCIF (0.2.0) ... Distribution is in .../dist/chimerax_mdcif-0.3.0-py3-none-any.whl
#   Installed ChimeraX-MDCIF (0.3.0)
```

The installed `__init__.py`, `attach.py`, `cmd.py`, `mdcif_data.py`, `plot.py` and `tool.py` are
byte-identical to `viewers/chimerax/src/`. The only warning is W1 (setuptools license table).
GUI runs: `cd scratch/cxtest/plot/gui && PYTHONPATH= OMP_NUM_THREADS=4
/blue/alberto.perezant/t.desilva/conda/envs/mdcif/bin/python run_gui.py g1` (4–45 s each).

### Results: headless

| # | Command | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| P1 | `mdcif` | | status lists `plot` | `ChimeraX-MDCIF 0.3.0. Subcommands: mdcif open \| modes \| morph \| animate \| porcupine \| plot. Attaching mdcif data to opened .cif files: on.`; `toolshed list`: `MDCIF (0.3.0)` | Pass |
| P2 | `open FILE; mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA saveData d.csv saveImage d.png` | | logs in order: animate command, copy line, range, saves | `Executing: mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster` / `#2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #2' to stop)` / `#2 distance /A:10@CA - /A:40@CA along cluster mode 1 of model 1, +/-3 sd, 30 frames: min 6.64, max 13.99, mean 9.97 A` / `#2 distance plot: data saved to d.csv` / `... image saved to d.png`. Copy #2: 30 coordsets, `mdcif_mode` 1, `mdcif_scope` cluster, `mdcif_amplitude` 3.0; #1.1 hidden; returns the 30 values | Pass |
| P3 | second distance | `#1.1/A:12@CA #1.1/A:38@CA saveData d.csv` | no new model; 10.77 / 16.54 / 12.93 | no new model; `min 10.77, max 16.54, mean 12.93 A`; same plot, second colour `#eb6834` | Pass |
| P4 | CSV | `d.csv` | `#` header, then `frame,...`, row 1 `1,9.64629,11.1256` | 8 `#` lines: `mdcif plot (ChimeraX-MDCIF 0.3.0)`, `file: <abs path>`, `model: 1 (Cluster 1 medoid (frame 142700, t = 285.402 ns))`, `scope: cluster`, `mode: 1`, `amplitude: 3 sd`, `frames: 30`, `kind: distance (A)`; header `frame,/A:10@CA - /A:40@CA,/A:12@CA - /A:38@CA`; row 1 `1,9.64629,11.1256`; 30 rows; `pandas.read_csv(..., comment="#")` reads it as 30 × 3 | Pass |
| P5 | cross-check, distance | `coordset stop #2`, then `coordset #2 k` + `distance` for k = 1…30 | equal | k = 1, 8, 23: 9.646 / 13.988 / 6.638 (both); max diff over 30 frames **0** (float returns); CSV vs `distance` 5.0e-4 (CSV has 6 significant digits) | Pass |
| P6 | cross-check, angle | `mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA` | 141.271 / 119.255; 119.3 / 164.2 / 138.7; no new model | 141.271 / 119.255 / 140.721 at k = 1, 8, 23; max diff vs `angle` 4.9e-4 (log rounding; float returns: 2.8e-14 in P16); log `min 119.3, max 164.2, mean 138.7 deg`; own plot, no new model | Pass |
| P7 | cross-check, dihedral | `mdcif plot dihedral #2/A:10@N #2/A:10@CA #2/A:10@C #2/A:11@N` | 106.734 / 28.083 / 146.998; 28.1 / 147.0 / 94.3 | same three values as `torsion`; max diff 4.8e-4 (`torsion` prints 6 digits); same sign as `torsion`; own plot, no new model | Pass |
| P8 | vs core package (`cmp_core.py`) | `MdcifViewer.mode_frames` + MDAnalysis `calc_bonds/angles/dihedrals` | equal | CSVs (6 digits): relative diff ≤ 3.6e-6; raw arrays: ≤ 9e-7 Å and ≤ 2e-5° (MDAnalysis float32) for model 1 mode 2 frames 12, global amp 2, model 2 mode 3 amp −1.5 frames 20, global amp 5 dihedral | Pass |
| P9 | images | `d.png` (1 series), the same plot after the 2nd series, `angle1.png` | 1800 × 1050, points + thin lines, legend above (title with one series), x/y labels, no frame marks | all 1800 × 1050 at 300 dpi; looked at each: points at every frame joined by thin lines, one series → atoms as title, two → legend above the axes, x `Frame (cluster mode 1 of model 1, ±3 sd, gb1_meld_300K.cif)`, y `Distance (Å)` / `Angle (°)`; no current-frame line or dots | Pass |
| P10 | other formats | `saveImage d.svg`, `d.pdf`, `D_upper.PNG`, `dihedral1.svg` | written | SVG (rendered with headless Chrome: correct plot), PDF (read: correct plot), `.PNG` accepted | Pass |
| P11 | atom order | `mdcif plot distance #2/A:40@CA #2/A:10@CA` | label follows the order | `/A:40@CA - /A:10@CA`, added as a separate series with the same values (note R5-N3) | Pass |
| P12 | `sel` order | `select #2/A:40@CA`, `wait 1`, `select add #2/A:12@CA`; also both in one command line; dihedral picked as `10@CA, 10@N, 10@C, 11@N` | picking order | `/A:40@CA - /A:12@CA`; one line: `/A:38@CA - /A:10@CA` (picking order, not structure order); the permuted dihedral = −88.256° at frame 1 = `torsion #2/A:10@CA #2/A:10@N #2/A:10@C #2/A:11@N` (the N-CA-C-N order gives 106.734) | Pass |
| P13 | errors (`h2.py`, models and plots compared before/after each) | 1 atom; the same atom twice; `#1.1` + `#1.2`; `:10@CA :40@CA`; `#1/A:10@CA #1/A:40@CA`; `saveImage d.jpg`; `saveImage d`; 3 atoms for a dihedral; 2 for an angle; 3gb1 (`#2.1`, no mdcif data); `mode 9`; `mode 0`; `frames 2`; `scope foo`; kind `length`; `#9/...`; no atoms; no kind | clear error, nothing animated or added | all refused, nothing changed: `a distance needs 2 atoms, got 1 (used in the order given; 'sel' keeps the picking order)`; `the atoms must be in one structure, not #1.1, #1.2 (give the model, e.g. #1.1/A:10@CA)`; `:10@CA :40@CA` → `... got 4` (`got 68` with 3gb1's 32 models open; R5-N4); `saveImage d.jpg: the image must be .png, .svg, .pdf`; `#2.1 has no mdcif data (...)`; `mode 9 not in 1..3` (after the logged `mdcif animate` line); `frames must be at least 3`; ChimeraX's own messages for `scope`/kind/empty spec | Pass |
| P14 | unwritable save path | `saveData /nonexistent_dir/d.csv`; `saveImage /proc/d.png`; `saveData <a directory>` | error, nothing animated or added | error `could not save the plot data: [Errno 2] No such file or directory: '/nonexistent_dir/d.csv'`, **but copy #3 was made and the plot with its series kept**; the second added its series; the directory case only errors (series already plotted) | **Fail (R5-F1)** |
| P15 | `new true` | `mdcif plot distance #2/A:1@CA #2/A:2@CA new true` | new plot on #2, no new model | new plot on #2, models unchanged; values = `distance` (diff 0) | Pass |
| P16 | other settings on a copy | `#2/... mode 2 frames 12` | new copy, new plot | logs `mdcif animate #2 mode 2 amplitude 3 frames 12 scope cluster`, copy #3 (12 coordsets, from #2's deposited frame), new plot; = `distance` on #3 (diff 0); = core (7.9e-7) | Pass |
| P17 | `scope global amplitude 2`; model 2 `mode 3 amplitude -1.5 frames 20` (angle); global `amplitude 5` (dihedral) | | | `#4: global mode 1 of model 1, 60% variance, +/-2 sd`; = `distance` (0), = core; model 2 angle = `angle` (2.8e-14), CSV header `model: 2 (Cluster 2 medoid ...)`, `amplitude: -1.5 sd` (axis label `±1.5 sd`); dihedral = `torsion` (4.8e-4) | Pass |
| P18 | dihedral across ±180° | ψ of Thr 11 (`#1.1/A:11@N ... #1.1/A:12@N`) | continuous, = `torsion` mod 360 | 162.3 … 149.7 … 256.4°: 12 of 30 frames above 180 (`torsion`: −179.8 … −103.6); wrapped values = `torsion` to 4.4e-4; log `max 256.4` (by design, note R5-N5) | Pass |
| P19 | reuse from the model | `mdcif plot distance #1.1/A:12@CA #1.1/A:38@CA scope global amplitude 2` after P17 | reuses #4 | no new model, added to #4's plot | Pass |
| P20 | sessions | plot on `#1.1 mode 2 amplitude 2.5 frames 20` (#2, stopped at 7), `save`, `close session`, `open` | copy keeps mode/scope/amplitude; `mdcif plot` on #2 reuses it | restored #2: `mdcif_copy` True, mode 2, cluster, 2.5, 20 coordsets, frame 7; no plots (by design); `mdcif plot distance #2/A:10@CA #2/A:40@CA` → no new model, values = before (6e-7, session precision); with the same settings given explicitly: `already plotted`. From `#1.1/...`: a new copy #3 (no plot remembers #2's source) | Pass |
| P21 | regressions | `mdcif modes`; `mdcif porcupine #1.1 mode 1`; `mdcif animate #1.2 mode 1`; `mdcif morph #1.1 #1.2` | unchanged | summary as before; `#1.1.1: 51 arrows`; `#2: cluster mode 1 of model 2, 20% variance` with 30 frames = core `mode_frames` (3.6e-15 Å); morph 41 coordsets, played to 41 | Pass |
| P22 | `pytest -q` (mdcif env) | | | 73 passed in 35 s | Pass |

### Results: with the window (Xvfb, `mdcif.chimerax.ChimeraX`)

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| W1 | window | two `mdcif plot distance` commands | one window `MDCIF Plot: distance on #2`, both series, legend, frame marks, bottom line | one window (floating, 668 × 529), title `MDCIF Plot: distance on #2`, series list with colour swatches, legend above the axes, a vertical line and large dark-edged dots on both series, bottom line `frame 2 / 30: 10.49, 11.82 Å`; Model `1: Cluster 1 medoid (fr…` (full name as tooltip), Scope cluster/global, Mode 1–3; Measure disabled (series present); no dialogs | Pass |
| W2 | marks follow playback | `wait 5`, `wait 7`; screenshots | `shown_frame` and `active_coordset_id` change, dot moves | 2 → 15 → 29, always `shown_frame` = `active_coordset_id` and the bottom line's values = the series at that frame; the three captures show the marks at frames 9, 6 and 13; a capture without forcing a draw (`g10_freerun.png`) matches its frame (7) | Pass |
| W3 | click on frame 7 while playing | Qt press + release at `canvas_position(7)` | frame 7, held | `before 14` → active 7, `frame 7 / 30: 13.79, 16.22 Å`; still 7 after `wait 10` | Pass |
| W4 | other clicks | well above the point of frame 15; outside the axes; right button | x decides; nothing outside; nothing on right | → 15; outside → stays 15; right button → stays 15 | Pass |
| W5 | drag / plain move | press at 7, move with the button held to 8 … 12, release; then moves to 18, 20, 25 without a button | follows; plain moves nothing | trail 7, 8, 9, 10, 11, 12, 12; plain moves: 12, 12, 12; still 12 after `wait 5` | Pass |
| W6 | Play / Stop buttons | `play_button.click()`, `wait 7` ×2; `stop_button.click()`, `wait 7` | advances; holds | 12 → 9 → 17 (Play restarts at frame 1, note R5-N1); Stop: 17 → 17 | Pass |
| W7 | other frame changes | `coordset #2 23` | marks follow | `frame 23 / 30: 6.64, 12.66 Å`, marker at 23 | Pass |
| W8 | settings | `mode_box.setValue(2)`, scope → global, `model_box.setCurrentIndex(1)`, `frames_box.setValue(12)`, `amplitude_box.setValue(1.5)` | `mdcif animate` logged, new copy, old closed, re-measured, title updated | each logs `mdcif animate #1.1 mode 2 amplitude 3 frames 30 scope cluster`, `... scope global`, `#1.2 mode 2 ... global`, `... frames 12 ...`, `amplitude 1.5 ...`; top-level models always `#1` + the new copy (old closed); title `distance on #3` / `#2` / …; each series = `distance` on the new copy at every frame (max diff **0**); controls show the new settings | Pass |
| W9 | typed value | focus Frames, type `24` (QTest), then Enter; amplitude Up key | one re-animation on Enter | no change while typing; Enter → `mdcif animate #1.1 mode 1 amplitude 3 frames 24` once; Up → `amplitude 3.5` once | Pass |
| W10 | a copy the user made | `mdcif animate #1.1 mode 1`, `mdcif plot distance #2/...`, then Mode 3 | user's copy stopped and hidden, not closed | plot `own` False; new copy #3 from #1.1; #2 kept, hidden, frame stays 1 after `wait 5` | Pass |
| W11 | save methods vs command | `w.save_plot('p.png'|'.svg'|'.pdf')`, `w.save_data('p.csv')`; `mdcif plot ... saveData c.csv saveImage c.png` on the same plot | same files | `p.csv` = `c.csv` byte for byte; `p.png` = `c.png` pixel for pixel (1800 × 1050) | Pass |
| W12 | the real buttons | Save plot… / Save data… → modal Qt dialog filled from a timer, **Save** pressed | files written, sensible default names | dialogs `Save Plot` (filters PNG/SVG/PDF) and `Save Data` (CSV), Qt's own (not native), folder = ChimeraX's working folder; files written and identical to W11; a name without suffix gets `.svg` / `.csv` from the chosen filter; an existing file → Qt asks `b_plot.png already exists. Do you want to replace it?`; Cancel → nothing, no error; a typed `.jpg` → Log warning `could not save the plot image: ...: the image must be .png, .svg, .pdf`, no dialog. Default name for model 1, cluster mode 3: `gb1_meld_300K_model1_cluster3_distance.png` | Pass (name: **R5-F3**) |
| W13 | `saveData browse` | with the window | file dialog | ChimeraX's `Save As` dialog; file written | Pass |
| W14 | series list | 3 series, remove the middle; add another; Remove with nothing chosen | others keep colours | blue and green kept; the new series takes the freed orange; nothing chosen → red note `choose the series to remove in the list` + Log warning, no dialog | Pass |
| W15 | Remove all, Measure | Remove all → Angle → `select`/`select add` 2 atoms → Add; 3rd atom → Add; kind change with a series | | Measure enabled after Remove all; title `angle on #2`; 2 atoms → red note `an angle needs 3 selected atoms, 2 are selected (used in picking order)` + Log warning, no dialog; 3 atoms → series added, Measure disabled again; kind change → red note `remove the series first: ...` | Pass |
| W16 | atoms of another structure | 3 atoms of 3gb1 selected, Add | refused | red note `#3.1 has no mdcif data (...)` | Pass |
| W17 | `close #2` (the copy) | | note, Play/Stop off, saves work, Add / setting animates again | grey note `#2, the animation of this plot, was closed: Save plot and Save data still work; change a setting or add atoms to animate again.`; bottom line `1 series, 30 frames`; Play/Stop disabled; `save_plot`/`save_data` write files; Add selected atoms (3 atoms of #1.1) → `mdcif animate #1.1 ...`, new #2, both series measured; after another `close #2`, Frames 20 → re-animated with 20 frames | Pass |
| W18 | Tools menu, `ui tool show` | Tools → Structure Analysis → MDCIF Plot (menu action triggered); `ui tool show "MDCIF Plot"` again | empty window with hint; one window | entry listed among ChimeraX's Structure Analysis tools; window `MDCIF Plot`, hint `Select 2 atoms in order (Ctrl-click, then Ctrl-Shift-click) and click Add selected atoms`, everything but Add disabled; the second `ui tool show` opens no second window | Pass |
| W19 | empty window, atoms on #1.2 | Mode 2, Frames 20, Amplitude 2 in the empty window; select `#1.2/A:10@CA`, `#1.2/A:40@CA`; Add | animates model 2 with those settings | `mdcif animate #1.2 mode 2 amplitude 2 frames 20 scope cluster`, title `distance on #3` | Pass |
| W20 | command with an empty window open; a second kind | `ui tool show`, then `mdcif plot angle ...`, then `mdcif plot dihedral ...` | empty window used; second kind in its own window | the empty window became `angle on #4`; the dihedral opened a second window | Pass |
| W21 | close button / `delete()` | the dock widget's own close button (`qt_dockwidget_closebutton`) clicked; `delete()` on the others | no traceback, `windows()` empty, plot leaves `plots()`, copy stays | `windows` 0, plot not in `plots()`, `plots()` empty, copy alive; no dialogs, nothing on ChimeraX's terminal | Pass |
| W22 | session with a window open | `save g9.cxs`; later `save g9b.cxs`, `close session`, `open g9b.cxs` | saves; no windows after restore | both saved without errors; restored 5 copies with data, 0 windows, 0 plots (by design) | Pass |
| W23 | Ctrl-click picking in the 3D view | `cartoon hide #2; show #2@CA atoms; style #2 ball`; Ctrl-click at Asp 40 CA, Ctrl-Shift-click at Leu 12 CA (Qt events to the graphics window; `picked_object` under the pointer checked first); Add | order kept | under the pointer: `#2/A ASP 40 CA`, `#2/A LEU 12 CA`; selection in order 40, 12; series `/A:40@CA - /A:12@CA` | Pass |
| W24 | the same with the cartoon shown (the default display) | `show #2@CA atoms` (cartoon on); Ctrl-click Leu 12 CA, Ctrl-Shift-click Gly 38 CA; Add | 2 atoms | the ribbon is under the pointer: whole residues selected (12 atoms), red note `a distance needs 2 selected atoms, 12 are selected`; a ribbon-only click selects 5 atoms of Ala 23 | **Fail (R5-F4)** |
| W25 | playback rate with the window | free-running event loop for 5 s each (frames counted with a `new frame` handler, canvas draws by wrapping `canvas.draw`) | similar with and without | no window: 56.1 / 61.5 frames/s (coordset steps the same); **window open (2 series): 17.3 / 17.2 frames/s, 17 canvas draws/s at 45–46 ms each**; window closed again: 58.5 / 58.5. (`wait N` alone hides this: it draws frames without letting Qt repaint the canvas, 53–59 frames/s either way) | **Fail (R5-F2)** |
| W26 | the new tutorial section | every command block of `tutorial.md` §7, verbatim, from the state after §6, with the click and picks where the text says; then §8's first block | no errors | all ran, Log lines as printed in the text, files written, the picks added `/A:40@CA - /A:12@CA`; §8 continued normally; no dialogs | Pass |

### What the user asked for, point by point

| Request | What the bundle does | Verdict |
|---|---|---|
| distance (2 atoms), angle (3) or dihedral (4) | `mdcif plot distance|angle|dihedral` and the Measure chooser; atom count checked | Yes |
| at every frame of a mode animation of a chosen model and mode | the atoms' model (or the window's Model box), `mode`/`scope`/`amplitude`/`frames` options and boxes; values = ChimeraX's own measurements on that copy | Yes |
| points for each frame, x = frame, y = value | one marker per frame joined by a thin line; x `Frame (...)`, y `Distance (Å)` / `Angle (°)` / `Dihedral (°)` | Yes |
| clicking a point stops the motion at that frame | real click → `coordset stop` + `coordset #N k`; still there after `wait 10`; drag also works | Yes |
| while it plays, a highlighted dot shows the current frame | larger dot per series + vertical line, plus `frame k / N: values` | Yes, but playback runs at ~30% speed while the window is open (R5-F2) |
| buttons to save the plot (image) and the data (CSV) | Save plot… (PNG/SVG/PDF, 300 dpi), Save data… (CSV with a `#` header) | Yes (default name: R5-F3) |
| several measurements of the same kind overlay | up to 8 coloured series, legend, one CSV column each | Yes |

### R5-F1: an unwritable save path still animates and adds the series

```
open examples/create/1_basic/gb1_meld_300K.cif
mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA saveData /nonexistent_dir/d.csv
  Executing: mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster
  #3: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #3' to stop)
  #3 distance /A:10@CA - /A:40@CA along cluster mode 1 of model 1, +/-3 sd, 30 frames: min 6.64, max 13.99, mean 9.97 A
  Error: could not save the plot data: [Errno 2] No such file or directory: '/nonexistent_dir/d.csv'
# models before: #1 #1.1 #1.2 #2.*   after: ... #3 (playing); plots: [] -> [distance on #3]
mdcif plot distance #1.1/A:12@CA #1.1/A:38@CA saveImage /proc/d.png
  ... the series is added to #3's plot, then: could not save the plot image: [Errno 2] ...
```

The command fails, yet it leaves a new playing copy and a plot holding the series. With the GUI,
a window opens too. Every other bad input changes nothing (P13). The saves run last,
`cmd.py:464-467`, after `plot_for` (which animates) and `add_series` at `cmd.py:458-459`. Only
the image suffix is checked up front (`cmd.py:455-457`). Suggested fix: check both targets
before `plot_for`. The parent folder (`os.path.dirname(os.path.abspath(p)) or "."`) must exist
and be writable (`os.access(..., os.W_OK)`), and the path must not be a directory. The save
error would then come before anything is animated.

### R5-F2: playback slows to about 30% while a plot window is open

Reproduce with the GUI (`run_gui.py g4`):

```
open examples/create/1_basic/gb1_meld_300K.cif
hide #1.2 models; mdcif animate #1.1 mode 1          # let it play 5 s: ~56-61 frames/s
mdcif plot distance #2/A:10@CA #2/A:40@CA
mdcif plot distance #2/A:12@CA #2/A:38@CA            # let it play 5 s: ~17 frames/s
# close the window: ~58 frames/s again
```

Measured over 5 s of ChimeraX's own event loop:
- frames drawn and coordset steps per second: 56.1 and 61.5 before the window, 17.3 and 17.2
  with it, 58.5 and 58.5 after closing it;
- canvas draws: 17 per second at 45.8 ms each (canvas 658 × 381 px, device pixel ratio 1,
  Agg on the login node).

ChimeraX's `coordset` playback advances one coordinate set per drawn frame, so the protein moves
at about 30% speed while the plot is open. The marks still match the shown frame (W2). The
cause:
- `_structure_changed` (`tool.py:338`) calls `_show_frame` on every `active_coordset changed`;
- `_show_frame` moves the marks and calls `self.canvas.draw_idle()` (`tool.py:319`);
- each idle draw re-renders the whole figure (axes, grid, 60 markers, legend, text) in the Qt
  event loop, between ChimeraX's redraws.

Note that `wait N` doesn't show this: it draws frames without letting Qt run the idle draw.

In the same session, on the same canvas, blitting only the marks took **1.0 ms** against
45.8 ms for a full draw (`run_gui.py g5`, "redraw cost"). The blit test made the line and
dots animated, kept a `copy_from_bbox` background, and used `restore_region` + `draw_artist` ×2
+ `blit`. Suggested fix:
- draw the `FrameMarker` artists (`plot.py:128-151`) as animated artists and blit them on frame
  changes;
- keep the background from the last full draw (re-grab it on `draw_event` and on resize);
- alternatively, or as well, rate-limit mark updates (for example ≤ 10 Hz with a `QTimer`).

### R5-F3 (minor): the default file name reads as "cluster 3"

The Save plot… / Save data… dialogs suggest `gb1_meld_300K_model1_cluster3_distance.png` for
model 1, cluster mode 3 (`tool.py:500`: `f"{base}_model{model}_{scope}{mode}_{kind}"`). In this
file the models are named `Cluster 1 medoid` and `Cluster 2 medoid`, so `model1_cluster3` reads
as "model 1, cluster 3". A model 1 mode 2 plot would be `model1_cluster2`, which looks like
model 2's cluster. Suggest `..._model1_cluster_mode3_distance.png` /
`..._model2_global_mode1_...`.

### R5-F4 (minor, usability): the window's picking hint doesn't work on a cartoon

The empty plot says `Select 2 atoms in order (Ctrl-click, then Ctrl-Shift-click) and click Add
selected atoms` (`tool.py:301-302`). With ChimeraX's default display (cartoon, no atoms), and
also with `show #2@CA atoms` and the cartoon on, the ribbon is under the pointer. A Ctrl-click
then selects the whole residue, and Add selected atoms refuses:

```
mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA       # window + copy #2
coordset stop #2; show #2@CA atoms
# Ctrl-click the CA of Leu 12, Ctrl-Shift-click the CA of Gly 38 (W24: picked "#2/A LEU 12", "#2/A GLY 38")
# Add selected atoms -> red note: a distance needs 2 selected atoms, 12 are selected (used in picking order)
```

It works after `cartoon hide #2; show #2@CA atoms; style #2 ball` (W23), which is what the
README and tutorial now tell users. Suggested fixes:
- say this in the hint (e.g. "show the atoms first: `cartoon hide #2; show #2@CA atoms`");
- or accept one whole residue per pick and use its mode atom (its CA), keeping the picking
  order of the residues.

### Notes from round 5 (not failures)

- R5-N1: **Play** restarts at frame 1 (`tool.py:364-367`: `coordset #N 1,F loop 1000`), not at
  the frame on screen. After clicking frame 12, Play jumps back to frame 1.
- R5-N2: closing a window forgets which model its copy came from. A later `mdcif plot ...
  #1.1/...` with the same settings then makes a second identical copy, playing on top of the
  first (W20/W21: copies #4 and #5). This is because `copy_for` reuses only the copies of open
  plots (`cmd.py:341-349`). The same happens after a session restore (P20). The docs tell users
  to give the copy's atoms (`#2/…`). The bundle could also reuse any `mdcif_copy` of the same
  file, model and settings.
- R5-N3: the same atoms in reverse order are added as a second series with identical values,
  for all three kinds (`cmd.py:372` compares keys in order). A reversed distance, angle or
  dihedral is the same measurement and could count as "already plotted".
- R5-N4: `mdcif plot distance :10@CA :40@CA` says `a distance needs 2 atoms, got 4 (... 'sel'
  keeps the picking order)`, and `got 68` with 3gb1 open. The count check (`cmd.py:447`) runs
  before the one-structure check (`cmd.py:450`), whose message ("give the model, e.g.
  #1.1/A:10@CA") is the helpful one here.
- R5-N5: dihedrals are unwrapped after frame 1, so values past 180° appear (ψ Thr 11:
  `max 256.4 deg`, where `torsion` prints −103.6). This is intended and the docs explain it. A
  CSV header line such as `# dihedral unwrapped from frame 1` would help anyone reading the
  numbers elsewhere.
- R5-N6 (cosmetic):
  - after Remove all, the empty plot still shows the current-frame line (`plot.py:204-206`
    draws a `FrameMarker` with no series);
  - the unit label `sd` sits right before `Frames`, so the row reads "Amplitude [3.00] sd Frames
    [30]" (`tool.py:125`);
  - the first x tick is 3, so frame 1 is not labelled;
  - with no window manager (Xvfb), the floating window opens at the screen's top left, over the
    toolbar; on a real desktop the window manager places it (untested).
- R5-N7: `viewers/chimerax/src/plot.py` and `tool.py` are untracked in git. They need adding on
  commit, or the bundle built from a clone will lack them.
- Harness note: an error dialog I saw once (`BiggerErrorDialog`) came from two of my own
  runscripts (they read `active_coordset_id` on a grouping model), not from the bundle. After
  fixing them, no run left a dialog.

Not checked:
- a real mouse (all clicks, drags and picks were synthesized Qt events), a real display or the
  OnDemand desktop, Windows and macOS;
- a HiDPI screen (`canvas_position` divides by `device_pixel_ratio`; here the ratio was 1);
- docking the floating window into the main window;
- the `coordset slider` tool itself (the `coordset #2 23` command goes through the same trigger,
  W7).

The PyMOL plugin has no plot to compare with; the values were compared with ChimeraX's own
measurements and the core package instead.

Docs written this round: the section "8. Plot a distance, angle or dihedral along a motion:
`mdcif plot`" in `examples/view/chimerax/README.md`, plus a `mdcif plot` row in its command
table, the 0.3.0 install output, and the plot-window notes under Sessions and Limitations.
In `examples/view/chimerax/tutorial.md`: the new section 7 (7.1–7.7), with old sections 7–9
renumbered 8–10, the `mdcif plot` rows in the cheat sheet, links, and a Sessions note. New
figures in `examples/view/chimerax/figures/`: `plot_window.png`, `plot_structure.png`,
`plot_distance.png`, `plot_dihedral.png`. All four were made by the tutorial's own commands
(`run_gui.py g7`) and looked at.

## Round 6: re-test of `mdcif plot` after the fixes (2026-10-30)

The bundle is still version 0.3.0, with the builder's fixes for round 5:
- **R5-F2:** the frame marks are now blitted (`tool.py:338-361`), and frame changes are coalesced
  (`tool.py:394-406`).
- **R5-F1:** save paths are checked up front (`cmd.py:455-464`, `:496-498`).
- **R5-F3:** new default file names (`tool.py:568`).
- **R5-F4:** a picking hint with the model's number (`tool.py:313-332`), a tip in the
  wrong-count message (`tool.py:523-529`) and a tooltip on Add selected atoms.
- **R5-N2:** shown copies are reused (`cmd.py:339-375`), matched by file path after a session
  restore (`cmd.py:321-336`).
- **R5-N3 to N6:** reversed atoms count as already plotted (`cmd.py:398`); the structure check
  comes before the count (`cmd.py:484-492`); the CSV notes dihedral unwrapping
  (`plot.py:243`); and the UI fixes (frame ticks `plot.py:162`, `sd` suffix, no frame line in an
  empty plot).

Test setup:
- **ChimeraX:** ChimeraX 1.12, headless and on a private Xvfb through `mdcif.chimerax.ChimeraX`,
  as in round 5.
- **Scripts and logs**, all in `scratch/cxtest/plot6/`:
  - `h1.py`, `h2.py`: the round-5 headless checks, unchanged except for their output folders;
  - `h6.py`: the new checks;
  - `gui/run_gui.py`: round-5 parts `g1`–`g10` plus new parts `r1`–`r3`;
  - `gui/gx_helpers.py`: adds `marks_on_screen`, which finds the frame line and the dots' dark
    edges in a canvas grab.

**Install:**
- `rm -rf viewers/chimerax/dist viewers/chimerax/build`, then one `--nogui --safemode` session
  with `toolshed uninstall ChimeraX-MDCIF; devel install .../viewers/chimerax`.
- Log (`plot6/install.log`): `Removed ChimeraX-MDCIF (0.3.0)` … `Installed ChimeraX-MDCIF
  (0.3.0)`.
- All six installed files are byte-identical to `src/`; the two `mdcif_data.py` copies are
  identical; `mdcif` lists `plot`.
- `pytest -q`: **74 passed**.

### Results

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| S1 | R5-F2 rate | `g4` and `r1`: 5 s of ChimeraX's own event loop, frames counted by a `new frame` handler; full draws and mark updates timed by wrapping `canvas.draw` / `w._show_frame` | ~55–62 frames/s with the window, ~0 full draws, ~1 ms per mark update | no window 54.8 / 57.4 (g4: 54.0 / 53.6); **window open (2 series) 59.4 / 58.3** (g4: 52.5 / 58.1); window closed again 52.8 / 55.6. **0 full draws** while playing; 58–59 mark updates/s at **1.21–1.24 ms** each (1.7 ms on the bigger, resized canvas). Round 5: 17 frames/s | **Pass (R5-F2 fixed)** |
| S2 | marks follow playback | three canvas grabs while playing, no forced draw | marks on the shown frame | frames 7, 27, 17: `shown_frame` = `active_coordset_id`; the grey line in exactly one pixel column, at the frame's x (179 / 588 / 384 for 179.4 / 588.3 / 383.9); the dark dot edges in one cluster within ±6 px of it | Pass |
| S3 | resize while playing | `resize(900, 640)` | no stale or duplicated marks | canvas 890 × 461; afterwards 0 full draws in 3 s, 60.4 frames/s; one line column at the shown frame (676 for 676.0), one dot cluster | Pass |
| S4 | click / drag / plain move | as W3–W5 | | click at 7 while playing (was 24) → 7, still 7 after `wait 10`, marks drawn at 7; drag 7 → 8 … 12, release 12; plain moves 12, 12, 12; marks at 12 | Pass |
| S5 | add a series / Remove all while playing | `mdcif plot distance #2/A:20@CA #2/A:45@CA`; Remove all | one full draw, then blits | add: 1 full draw (49 ms) in 3 s, then 56 frames/s with blits; three dots, one line. Remove all: 1 full draw (29 ms), no line, no dots (`marker` None), hint `Show the atoms first: cartoon hide #2; show #2@CA atoms …` | Pass |
| S6 | saves while playing | `w.save_plot()` PNG, SVG, PDF | no marks | PNG and PDF looked at: no frame line or big dots; ticks 1, 5, …, 30. Marks on screen intact afterwards | Pass |
| S7 | `coordset slider #2` | slider tool, `slider.setValue(12)`, then `20` | marks move | `shown`/`active` 12 then 20; line at 368 / 592 (expected 368.3 / 592.1) | Pass |
| S8 | R5-F1 | only the file open: `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA` + `saveData /nonexistent_dir/d.csv`, `saveImage /proc/d.png`, `saveData <folder>`, `saveImage x.jpg`, `saveData ~/nonexistent_dir_mdcif/d.csv` | the builder's messages; models and `plots()` unchanged; no `mdcif animate` in the Log | `saveData /nonexistent_dir/d.csv: there is no folder /nonexistent_dir`; `saveImage /proc/d.png: not allowed to write there`; `saveData …/a_folder: that is a folder, not a file`; `saveImage x.jpg: the image must be .png, .svg, .pdf`; `~` expanded (`there is no folder /home/t.desilva/nonexistent_dir_mdcif`). All five: unchanged, no `mdcif animate` line. Also in `h2` with a copy open | **Pass (R5-F1 fixed)** |
| S9 | R5-F3 | real Save plot… / Save data… dialogs | `…_model1_cluster_mode3_distance.png/.csv`, `…_model1_global_mode1_…` | `gb1_meld_300K_model1_cluster_mode3_distance.png` / `.csv`; `gb1_meld_300K_model1_global_mode1_distance.png` / `.csv` | **Pass (R5-F3 fixed)** |
| S10 | R5-F4 hint | empty window from the Tools menu (only the file open); after Remove all | 3-line hint with a real spec | `Show the atoms first: cartoon hide #1.1; show #1.1@CA atoms` / `then select 2 atoms in order (Ctrl-click, then Ctrl-Shift-click)` / `and click Add selected atoms`; after Remove all the spec is `#2` | Pass |
| S11 | R5-F4 cartoon picks | cartoon shown, Ctrl-click Leu 12, Ctrl-Shift-click Gly 38 (ribbon under the pointer), Add | red note with the tip; tooltip | red note `a distance needs 2 selected atoms, 12 are selected (used in picking order) - a click on the cartoon selects whole residues: show the atoms first (cartoon hide #2; show #2@CA atoms)`, Log warning, no dialog; Add tooltip `Adds the selected atoms, in picking order. Show the atoms first: a click on the cartoon selects whole residues.` | Pass |
| S12 | following the hint | `cartoon hide #2; show #2@CA atoms` (no `style ball`), Ctrl-click Asp 40, Ctrl-Shift-click Leu 12, Add | series added | atoms under the pointer, selection 40, 12; series `/A:40@CA - /A:12@CA` | **Pass (R5-F4 fixed)** |
| S13 | R5-N2: the user's copy | `mdcif animate #1.1 mode 1`, then `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA` | no new model; plot on #2, `own` False | models unchanged; plot on #2, `own` False, source #1.1; `_shown_copies(#1.1)` = [#2] | Pass |
| S14 | R5-N2: Mode in that window | Mode → 2 | #2 stopped and hidden, not closed | new copy #3 (`PLOT_MADE`); #2 kept, hidden, frame 3 before and after `wait 5` | Pass |
| S15 | R5-N2: window closed, same settings again | close button, then `... #1.1/... mode 2` | no second copy | reused #3, no new model (round 5: a duplicate) | Pass |
| S16 | R5-N2: session | `save`, `close session`, `open`, then `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA mode 2`; Model → 2 in that window | restored copy reused; Model 2 animates from #1.2 without error | reused restored #3 (`own` False, `PLOT_MADE` not saved); Model 2 → `mdcif animate #1.2 mode 2 amplitude 3 frames 30 scope cluster`, new #4, no note, no dialog; #3 hidden, not closed. Headless (`h2`, P20): `#1.1/...` after restore reuses #2 | Pass |
| S17 | R5-N2: hidden copies | user copy `mdcif animate #1.1 mode 2` + `hide #3 models`, then `... mode 2`; a plot's own copy hidden with `hide #2 models`, then `... #1.1/A:12@CA #1.1/A:38@CA` | never reused | the hidden user copy is skipped (new #4); the user's mode-1 copy hidden by Mode 2 is skipped. **But a plot's own copy that the user hid is still used** (added to #2's plot) | **Fail (R6-F1, minor)** |
| S18 | R5-N3 | reversed distance (`#2/A:40@CA #2/A:10@CA`), angle (12-11-10), dihedral (11N-10C-10CA-10N); a non-reversed order (11-10-12) | already plotted; non-reversal added | three `... is already plotted`, series counts unchanged; `/A:11@CA - /A:10@CA - /A:12@CA` added (7.5–27.4°) | **Pass (fixed)** |
| S19 | R5-N4 | `mdcif plot distance :10@CA :40@CA` with #1.1 and #1.2 open | structure message | `the atoms must be in one structure, not #1.1, #1.2 (give the model, e.g. #1.1/A:10@CA)`; also for `#1/A:10@CA #1/A:40@CA`. With 3gb1 open as well, all 34 structures are listed | **Pass (fixed)** |
| S20 | R5-N5 | ψ Thr 11 CSV; distance and angle CSVs | unwrap line only for dihedrals | `psi11.csv`: 9 `#` lines incl. `# dihedrals unwrapped from frame 1: values can pass +/-180 (subtract or add 360 for ChimeraX's torsion, -180 to 180)`; `dist.csv`, `angle.csv`: 8, no such line | **Pass (fixed)** |
| S21 | R5-N6 | after Remove all; amplitude box; typed amplitude; x axis | no frame line; `3.00 sd`; one re-animation; 1, 5, 10, …, 30 | no line or dots (S5); amplitude box `3.00 sd`, `Frames` label separate (picture); typing `2.5` + Enter → one `mdcif animate ... amplitude 2.5 ...`, box `2.50 sd`; ticks `1, 5, 10, 15, 20, 25, 30` (`frame_ticks`: 12 → 1, 2, 4, …, 12; 100 → 1, 10, …, 100) in the window and saved images | **Pass (fixed)** |
| S22 | R5-N1 | hover Play | tooltip | `Play the animation in a loop, from frame 1`; Stop: `Stop the animation (a click on the plot also stops it, at that frame)` | Pass |
| S23 | regression, headless | round-5 P1–P22 (`h1`, `h2`) | as round 5 | values vs `distance` / `angle` / `torsion` unchanged (k = 1, 8, 23: 9.646 / 13.988 / 6.638, 141.271 / 119.255, 106.734 / 28.083 / 146.998; float diffs 0 and 2.8e-14); CSV header and row `1,9.64629,11.1256`; PNG 1800 × 1050; SVG/PDF; `sel` order; options; sessions; `modes`, `porcupine` 51 arrows, `animate #1.2` 30 × 435, `morph` 41 frames | Pass |
| S24 | regression, GUI | round-5 parts `g1`, `g2`, `g3`, `g6` (W1–W23) | as round 5 | all pass. Settings changes equal `distance` on each new copy (max diff 0); the window's saves equal the command's byte for byte / pixel for pixel; Save buttons, Cancel, `.jpg`; series list, red notes, closing the copy, close button, Tools menu, `ui tool show`, session with a window open; typed Frames re-animates once; Ctrl-click order. No dialogs, no tracebacks. Differences from round 5: the new names, and fewer copies (`g3` ends with #2, #3 instead of #2–#4) | Pass |
| S25 | the docs | every command block of `tutorial.md` §7 verbatim (`g10`), §8's first block after it; figures again with `g7` | no errors | `ERRORS: []`; the picks after the hint's `cartoon hide #2; show #2@CA atoms` add `/A:40@CA - /A:12@CA`. New `plot_window.png`, `plot_distance.png`, `plot_dihedral.png`; `plot_structure.png` pixel-identical to round 5 | Pass |

### R6-F1 (minor): a hidden copy is still reused while a plot window shows it

The builder's rule is "hidden copies are never reused". It holds for copies that are not in an
open plot, but not for a plot's own copy that the user hides:

```
open examples/create/1_basic/gb1_meld_300K.cif
mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA      # copy #2, made for the plot
hide #2 models
mdcif plot distance #1.1/A:12@CA #1.1/A:38@CA      # -> "#2 distance /A:12@CA - /A:38@CA along ...": added to #2's plot, no new copy
```

`copy_for` first looks at the copies of open plots (`cmd.py:370-371`) without checking
`display`. Only the second lookup, `_shown_copies` (`cmd.py:339-347`), skips hidden copies.
Arguably this is fine, since the plot window is still open and shows that copy. Either add the
`display` check to the first lookup, or keep the behaviour and state the rule as "hidden copies
are skipped unless a plot still shows them". The README now says the latter.

### Notes from round 6

- R6-N1: settings left out accept any copy on screen. With a mode-2 copy of model 1 playing,
  a plain `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA` measures along mode 2 (r3: `#3 distance
  ... along cluster mode 2 of model 1`). This follows `copy_for`'s docstring, and the Log line
  says which mode was used. But "mode 1 by default" now holds only when no copy of that model is
  on screen. The README options table and "Good to know" say so; the builder may want to confirm
  this is intended.
- R6-N2: frame changes are now applied when Qt runs. A script that reads `shown_frame` and
  `active_coordset_id` back to back can see them one frame apart (g1: 2 / 1, 27 / 26). What is on
  screen always matched `shown_frame` (S2–S7).
- The morph slider itself (`mdcif morph` + its slider) was not driven. The same slider class
  for an animate copy was (S7).

Not checked: a real mouse, a real display, Windows and macOS, and a HiDPI screen.

Docs updated this round:
- `examples/view/chimerax/README.md` section 8:
  - Play from frame 1, the slider, full-speed playback, and the new default file names;
  - the dihedral CSV line;
  - the picking hint and steps (no `style ball`), the red note with its tip, the tooltip;
  - reversed atoms, the structure message, copy reuse (including the copy on screen being used
    for settings left out), closing a window, and the user's copy being hidden instead of
    closed; the options table's defaults.
- README Sessions: `#1.1/…` reuses the restored copy too. Limitations: the "slower playback" item
  is dropped.
- `examples/view/chimerax/tutorial.md` §7: 7.2 (speed, Play), 7.4 (CSV line, reversed atoms),
  7.5 (default names), 7.6 (the hint's commands, the red note, the empty window's hint), 7.7
  (reuse after closing a window), and §9 Sessions.
- Figures retaken with the tutorial's commands: `plot_window.png` (ticks 1, 5, …, 30, `3.00 sd`),
  `plot_distance.png`, `plot_dihedral.png`; `plot_structure.png` re-made, with the same pixels.

## Round 7: new look, typed atoms, stacked panels (2026-11-04)

Bundle 0.4.0 changes the MDCIF Plot window and `mdcif plot` (`viewers/chimerax/src/plot.py`,
`tool.py`, `cmd.py`):
- **New look:** each panel is a closed box with inward major and minor ticks on all sides, a
  light gray face with white grid lines, and bold axis labels. "Frame" appears only under the
  bottom panel, and the animation is described in a small gray line at the top left.
- **Typed atoms:** row 2 of the window has 2, 3 or 4 atom boxes, depending on Measure, plus an
  **Add** button. Return in a box also adds.
- **One plot per animation, every kind:** distances share a panel, an angle panel goes under
  it and a dihedral panel under that, on one frame axis. `mdcif plot angle …` on the same copy
  joins that plot, and `new true` still starts a separate one. Saves write every panel.

Test setup:
- **ChimeraX:** ChimeraX 1.12, headless (`scratch/cxtest/cx.sh`) and with its window on a
  private Xvfb (`-auth`, random cookie, `-nolisten tcp`) through `mdcif.chimerax.ChimeraX`.
  No `xvfb-run` and no `remotecontrol rest`.
- **Driving:** typing was real Qt key events (`QTest.keyClicks`, `QTest.keyClick(box,
  Key_Return)`) into the atom boxes. Clicks and drags were Qt mouse events on the canvas,
  buttons used `.click()`, and file dialogs were filled from a `QTimer`.
- **File:** `examples/create/1_basic/gb1_meld_300K.cif`.
- **Scripts and logs**, all in `scratch/cxtest/plot7/`:
  - `h7.py` / `h7.log`: headless checks;
  - `gui/run_gui.py PART`, with parts `a1`–`a9b` and `doc`, logs `gui/<part>.log`, plus
    `gui/a3_compute.log` (a3 on compute node c0704a-s17);
  - `gui/gx_helpers.py`: now reads `p.kinds`, and `marks_all_panels` finds the marks in every
    panel of one canvas grab;
  - `prof/scatter_cost.py`: the matplotlib timing behind R7-F1;
  - outputs in `out/` and `gui/out/`; the previous figures in `old_figures/`.

**Install:**
- `rm -rf viewers/chimerax/dist viewers/chimerax/build` (build/lib held 0.3.0), then one
  `--nogui --safemode` session with `toolshed uninstall ChimeraX-MDCIF; devel install
  .../viewers/chimerax`.
- Log (`plot7/install.log`): `Removed ChimeraX-MDCIF (0.3.0)` … `Distribution is in
  .../dist/chimerax_mdcif-0.4.0-py3-none-any.whl` … `Installed ChimeraX-MDCIF (0.4.0)`. The
  only warning is W1.
- All six installed files are byte-identical to `src/`, and the two `mdcif_data.py` copies are
  identical.
- `mdcif` gives `ChimeraX-MDCIF 0.4.0. Subcommands: mdcif open | modes | morph | animate |
  porcupine | plot. ...`, and `toolshed list` gives `MDCIF (0.4.0)`.
- `pytest -q`: **76 passed** in 26 s.

**Summary:**
- Everything the builder listed works. There is one plot per animation, with the kinds in
  panel order whatever order they were added in. Images are 1800 × 2370 for three panels, and
  the CSV has the `kind:` line and the dihedral line.
- Values still equal ChimeraX's own measurements, also after every settings change in the
  window.
- Typed atoms work in every accepted form, with clear red notes for bad text.
- Clicks and drags work on every panel, and the marks are right in every panel.
- Saves from the button equal the command's.
- Remove and Remove all work, and the legends re-flow without overlap.
- **Failures:**
  - **R7-F1 (speed):** three panels play at 84% of full speed (52 against 62 frames/s on a
    compute node). One and two panels play at full speed.
  - **R7-F2 (minor):** with many lines, the values line under the plot sets a minimum window
    width (1093 px for 16 lines). The window can't be made narrower, and it grows while
    playing, with a 234 ms redraw each time.

### Results: headless (`h7.py`)

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| H1 | the builder's sequence | `open`; `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA saveImage one_panel.png`; `... #1.1/A:12@CA #1.1/A:38@CA`; `mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA saveImage two_panels.png saveData two_panels.csv`; `mdcif plot dihedral #2/A:10@N #2/A:10@CA #2/A:10@C #2/A:11@N saveImage s.png saveData s.csv` | one plot, kinds distance / angle / dihedral, no new model after #2 | `len(plots(session))` 1, `kinds` `['distance', 'angle', 'dihedral']`, 4 series; models `#1 #2` only. Log: `#2 distance plot: image saved to one_panel.png` (one kind: unchanged), `#2 distance + angle plot: data saved to two_panels.csv`, `#2 distance + angle + dihedral plot: data saved to s.csv` / `image saved to s.png` | Pass |
| H2 | image sizes | `one_panel.png`, `two_panels.png`, `s.png`, `s.svg`, `s.pdf` | 6 × (3.5 + 2.2 (n − 1)) in at 300 dpi | 1800 × 1050, 1800 × 1710, **1800 × 2370**; SVG 144 kB, PDF 29 kB; `figure_size(0…3)` = 6 × 3.5, 6 × 3.5, 6 × 5.7, 6 × 7.9 | Pass |
| H3 | the look (images looked at: `s.png`, `order.png`, `eight.png`, `new_angle.png`) | | closed box, gray face, minor ticks, bold labels, margins | 4 dark spines; face `#efefed` with white major grid; inward major and minor ticks on all 4 sides (x minor every frame at 30 frames, y auto); bold `Distance (Å)` / `Angle (°)` / `Dihedral (°)`; bold `Frame` and tick labels only on the bottom panel, x limits 0.5–30.5 on all; `cluster mode 1 of model 1, ±3 sd, gb1_meld_300K.cif` small and gray at the top left; white margins; one series = left title, several = legend above the panel (3 columns × 3 rows for 8) | Pass |
| H4 | CSV | `s.csv`, `two_panels.csv` | `# kind: distance (A), angle (deg), dihedral (deg)` + the dihedral line | `s.csv`: 9 `#` lines with that `kind` line and `# dihedrals unwrapped from frame 1: ...`; header `frame` + 4 columns named by atoms; row 1 `1,9.64629,11.1256,141.271,106.734`. `two_panels.csv`: `# kind: distance (A), angle (deg)`, no dihedral line | Pass |
| H5 | values vs ChimeraX | `coordset #2 k`, k = 1…30: `distance`, `angle` (float returns), `torsion` (Log) | equal (torsion ± 360) | distances max diff **0**; angle 5.7e-14°; dihedral 4.8e-4° (`torsion` prints 6 digits). k = 1, 8, 23: 9.646 / 13.988 / 6.638, 141.271 / 119.255 / 140.721, 106.734 / 28.083 / 146.998, as in rounds 5–6. Each series = the array the command returned | Pass |
| H6 | `new true` | `mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA new true saveImage new_angle.png saveData new_angle.csv` | a second plot, same copy | 2 plots: `[distance, angle, dihedral]` and `[angle]`; no new model; 1800 × 1050; CSV `# kind: angle (deg)` | Pass |
| H7 | panel order | on #1.2: dihedral first, then distance, then angle | panels distance, angle, dihedral | new copy #3 (`mdcif animate #1.2 ...` logged); panels top to bottom `Distance (Å)`, `Angle (°)`, `Dihedral (°)`; titles per panel. CSV columns in the order added (dihedral first, R7-N6) | Pass |
| H8 | 8 per panel | 8 distances on a `new true` plot (#4), a 9th, then an angle | 9th refused, angle accepted | 8 colours in palette order; 9th: `a plot holds at most 8 distances (start another plot with 'new true')`, nothing changed; the angle is then added in its own panel (blue again: each panel has its own palette) | Pass |
| H9 | errors | angle with 2 atoms; dihedral with 3; distance with 3; `saveImage x.jpg`; `saveData /nonexistent_dir/x.csv`; `mode 9` | refused, nothing changed | `an angle needs 3 atoms, got 2 (used in the order given; 'sel' keeps the picking order)` (and the same for the others); `saveImage x.jpg: the image must be .png, .svg, .pdf`; `saveData /nonexistent_dir/x.csv: there is no folder /nonexistent_dir`; `mode 9 not in 1..3`. Models and plots unchanged | Pass |
| H10 | `parse_atom` | 23 texts | the six documented forms; ValueError with an example otherwise | `38CA`, `38 CA`, `38@CA`, `:38@CA`, `38ca`, ` 38 ca ` → `(None, 38, 'CA')`; `A:38CA`, `/A:38@CA` → `('A', 38, 'CA')`; `38@1HB` → `'1HB'`; `-5CA` accepted. Refused: `abc`, `A38CA`, `38`, `38@`, `/A:38`, `38 C A`, `38@CA@` (`'abc' is not an atom: type a residue number and atom name, e.g. 38CA or 38@CA (A:38CA for chain A)`), empty or blank (`no atom typed: ...`). `381HB` reads as residue 381, atom HB (by the rule; R7-N3) | Pass |
| H11 | `match_key` | keys of #2; two-chain keys made up for the test | | `38CA` → `('A', '38', 'CA')`; `a:38ca` → chain A (case fallback); `B:38CA` → `no residue /B:38`; `38XX` → `no atom /A:38@XX (residue 38 has N, CA, C, O)`; `99CA` → `no residue :99`. Two chains: `38CA` → `38CA is in chains A, B: write A:38CA for chain A`; `B:38CA` → B; `38N` (only in A) → A; `C:38CA` → `no residue /C:38` | Pass |
| H12 | session | 4 plots open, `save`, `close session`, `open`, then `mdcif plot angle #2/...` | restored copy reused | 4 copies restored with data, 0 plots (by design); the angle makes a new plot on #2 (`own` False), no new model, values = before to 5e-6 | Pass |

### Results: with the window (Xvfb, `mdcif.chimerax.ChimeraX`)

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| W1 | empty window (a1) | Tools → Structure Analysis → MDCIF Plot | 2 boxes, placeholder, hint | title `MDCIF Plot`; 4 boxes made, 2 shown, placeholder `e.g. 38CA`; Measure enabled; Add and Add selected atoms enabled, the rest off; hint `Type 2 atoms (e.g. 10CA 40CA) and click Add, or` / `show the atoms (cartoon hide #1.1; show #1.1@CA atoms),` / `select 2 in order (Ctrl-click, then Ctrl-Shift-click)` / `and click Add selected atoms`; box tooltip lists the forms and "Return adds" | Pass |
| W2 | type + Add | `10CA`, `40CA` typed, Add clicked | distance panel, copy animated | Log `mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster`, `#2: ...`, `#2 distance /A:10@CA - /A:40@CA along ... min 6.64, max 13.99, mean 9.97 A`; title `MDCIF Plot: distance on #2`; list `Distance: /A:10@CA - /A:40@CA`; boxes keep their text | Pass |
| W3 | Return | `12CA` `38CA` + Return in box 2; `20CA` `45CA` + Return in box 1 | both added | both added, no new model; info `frame 27 / 30: 7.17, 11.55, 14.38 Å` | Pass |
| W4 | Measure → Angle → Dihedral | Angle: 3 boxes, `10CA 11CA 12CA` + Add; Dihedral: 4 boxes, `10N 10CA 10C 11N` + Return in box 4 | panel under, then a third | 3 then 4 boxes shown (first boxes keep their text); Measure never disabled; title `distance, angle on #2`, then **`MDCIF Plot: distance, angle, dihedral on #2`**; canvas minimum height 200 → 350 → 500; list `Distance: …` ×3, `Angle: …`, `Dihedral: …`; panels in that order (picture `a1_dihedral.png`) | Pass |
| W5 | errors (Measure = dihedral) | `38XX`; `abc`; an empty box; `10N` twice; `99CA`; `B:10N`; `38`; `381HB` | red note + Log warning, nothing added, no dialog | red (`#d03b3b`) note and Log `Warning:` each time; series count and models unchanged; no dialog. Notes: `atom 1, on #2: no atom /A:38@XX (residue 38 has N, CA, C, O)`; `atom 1: 'abc' is not an atom: ...`; `a dihedral needs 4 atoms: type one in each box (e.g. 10CA 11CA 12CA 13CA)`; `/A:10@N is given twice: a dihedral needs 4 different atoms`; `atom 1, on #2: no residue :99`; `... no residue /B:10`; `atom 1: '38' is not an atom: ...`; `atom 1, on #2: no residue :381`. A chain-ambiguous atom can't occur in this one-chain file (checked headless, H11) | Pass |
| W6 | other forms; already plotted | `/A:11@N`, `A:11CA`, `:11@C`, `12 n`; then Distance `10ca 40ca`, `40CA 10CA` | ψ of Thr 11 added, note cleared; no duplicates | ψ added to the dihedral panel, note hidden. Lower case and reversed: Log `#2 distance /A:10@CA - /A:40@CA is already plotted`, nothing added (the window itself shows nothing, R7-N2) | Pass |
| W7 | info line | 3 distances, 1 angle, 2 dihedrals | values grouped by kind | `frame 22 / 30: 6.71, 12.44, 14.47 Å · 143.9° · 146.3, 250.6°` | Pass |
| W8 | clicks on lower panels (a2) | playing; click frame 7 on the angle panel; click 20 on the dihedral panel; click in the gap between panels; drag 20 → 25 on the dihedral panel; drag from the top panel (5) down into the bottom one (8) | stops there; marks in every panel | 7 (still 7 after `wait 10`); 20; gap: nothing (stays 20); drag 20, 21, …, 25, 25; across panels 5, 6, 7, 8, 8. Marks found on screen in all 3 panels at the frame: line column 200 (expected 200.1) and 222 (222.2); info `frame 7 / 30: 13.79, 16.22 Å · 119.8° · 29.8°` | Pass |
| W9 | marks follow playback | three canvas grabs while playing; `coordset #2 23` | every panel at the shown frame | frames 10, 23, 9: one line column per panel at 266 / 553 / 244 (expected 266.3 / 553.4 / 244.2), dots there too; `coordset #2 23`: all panels at 553, values 6.638, 12.659, 140.721, 146.998 | Pass |
| W10 | playback rate (a3) | 5 s of ChimeraX's event loop per run, frames counted by a `new frame` handler | as without the window | see the table below: 1 and 2 panels at full speed, **3 panels at 84%** | **Fail (R7-F1)** |
| W11 | saves (a4) | Save plot… / Save data… dialogs; PNG; PDF filter + a name without suffix; CSV; again over the PNG; then `mdcif plot ... saveImage saveData` on the same plot; `w.save_plot(.svg)`, `w.save_data` | default name ends `_distance-angle-dihedral.png`; same files as the command | defaults `gb1_meld_300K_model1_cluster_mode1_angle.png` (angle only), `..._distance-angle.png`, **`..._distance-angle-dihedral.png`** / `.csv`; `.pdf` added from the filter; Log `#2 distance + angle + dihedral plot: image saved to ...`; button PNG = command PNG pixel for pixel (1800 × 2370); button CSV = command CSV byte for byte, also via `save_data`; no dialog left, no note | Pass |
| W12 | settings re-measure every panel (a5) | 2 distances, angle, ψ Thr 11 (past 180°); Mode 2, Frames 20, Scope global, Model 2, Amplitude 1.5 | each re-animates once, all panels re-measured | each logs one `mdcif animate ...` (`#1.1 mode 2 ... frames 30`, `... frames 20`, `... scope global`, `#1.2 mode 2 amplitude 3 frames 20 scope global`, `... amplitude 1.5 ...`); the old copy closed each time (top models `#1` + the new copy); title follows; all 4 series vs `distance` / `angle` / `torsion` on each new copy: 0 / ≤ 5.7e-14 / ≤ 5.0e-4 (mod 360); x limits 0.5–20.5 in all three panels after Frames 20 | Pass |
| W13 | Add selected atoms (a6) | 3 selected: Distance, then Angle; 4 selected: Angle, then Dihedral; 2 selected: Dihedral, then Distance; a whole residue; atoms in #2 and #1.1 | count checked against Measure | `a distance needs 2 selected atoms, 3 are selected (used in picking order)`; Angle → added to the angle panel; `an angle needs 3 selected atoms, 4 are selected ...`; Dihedral → added; `a dihedral needs 4 selected atoms, 2 are selected ...`; Distance → added; residue: `... 8 are selected ... - a click on the cartoon selects whole residues: show the atoms first (cartoon hide #2; show #2@CA atoms)`; `the selected atoms must be in one structure` | Pass |
| W14 | resizing and legends (a7, a7b) | 6 series (4 distances, 2 angles): 1100, 640, 480, 360 px wide; 9 and 16 series | legends re-flow, no overlap | 6 series: 1100 px → distance legend 4 columns, angle 2; the narrowest the window goes is **741 px** (row 2) → 3 columns; legend boxes never overlap the panel above, their own panel or the figure edge (bounding boxes checked, pictures `a7b_1100.png`, `a7b_640.png`). With 9 series the window stops at 815 px, with 16 at **1093 px** | Pass (re-flow); **Fail (R7-F2)** for the width |
| W15 | Remove / Remove all (a8) | remove the angle; then distance 1 + the dihedral; Remove with nothing chosen; Remove all; Measure → Angle; type an angle | panels go with their last line; empty panel with hint | `distance, dihedral on #2` (2 panels, min height 350); then `distance on #2` (1 panel); red note `choose the series to remove in the list`; Remove all → title `MDCIF Plot: #2`, one empty panel with the hint (spec `#2`), no marks, Remove / Save off, Play on; Angle → hint `Type 3 atoms (e.g. 10CA 11CA 12CA) ...`; typed angle → `angle on #2` | Pass |
| W16 | command and window (a9) | distance on #1.1, then `mdcif plot angle #1.1/...` (on the model); then `mdcif plot dihedral #2/... new true` | angle joins the window; `new true` opens a second | 1 window `MDCIF Plot: distance, angle on #2`, 1 plot; then 2 windows (`... dihedral on #2`), 2 plots | Pass |
| W17 | script API | `w.add_text('12CA', '38CA')`, 1 atom, 5 atoms, `('10CA', 'zz')`, 4 atoms | | distance added; `type 2, 3 or 4 atoms (a distance, angle or dihedral), not 1` / `not 5`; `atom 2: 'zz' is not an atom: ...`; dihedral added | Pass |
| W18 | typed atoms after `close #2` | `close #2`, then `20CA 45CA` + Add | animates again, every panel re-measured | grey note `#2, the animation of this plot, was closed: ...`, Play off, info `4 series, 30 frames`; Add → `mdcif animate #1.1 mode 1 ...`, new #2, 5 series, all equal ChimeraX's measurements on #2 (0 / 5.7e-14 / 4.4e-4) | Pass |
| W19 | empty window edge cases (a9b) | Tools menu with nothing shown, type `10CA 40CA`; then only #1.2 shown, Mode 2, Frames 20, Amplitude 2, Add | | red note `no mdcif model is shown: open an mdcif file (or show its model) first`, nothing animated; then `mdcif animate #1.2 mode 2 amplitude 2 frames 20 scope cluster`, source #1.2. With a plot window open, the Tools menu brings that window up, with no empty one (as W18 of round 5) | Pass |
| W20 | the tutorial §7, verbatim (`doc`) | every block from the state after §6, with the second distance typed in the boxes, the click on frame 8, Play / Stop, the 7.4 commands, the 7.5 saves, `new true`, picks with `select` + Add selected atoms, 7.7 | as the text says | all ran with the Log lines printed in the text; one window `distance, angle, dihedral on #2`; frame 8 held after `wait 10`; the picks added `/A:40@CA - /A:12@CA` to the distance panel; `mdcif plot` from #1.1 after closing the windows reused #2. No bundle error or dialog (the one error dialog in `doc.log` came from my own script, which expected an empty window) | Pass |

Playback rate (frames drawn per second over 5 s; ChimeraX's `coordset` playback moves one
frame per drawn frame, so this is the motion's speed). The window has 2 distances, then the
angle and then the dihedral are added. "Mark update" is the time per frame spent moving the
marks; there were 0 full redraws in every run.

| | compute node (c0704a-s17) | login node (load ~2.8) | mark update |
|---|---|---|---|
| no window | 62.1 / 61.9 | 45.8 / 39.3 | |
| 1 panel (2 distances) | 62.3 / 62.4 | 42.2 / 47.9 | 1.25 ms |
| 2 panels (+ angle) | 62.3 / 62.2 | 42.8 / 42.2 | 4.3 ms |
| 3 panels (+ dihedral) | **51.9 / 52.3** | 41.3 / 40.9 | **7.5 ms** (6.0 on the login node) |
| 3 panels, window 900 × 900 | 50.7 | 39.4 | 8.1 ms |
| window closed again | 62.1 / 62.0 | 37.2 / 35.4 | |

Round 6 (one panel, 2 distances, login node then): 59.4 / 58.3 with the window and 1.2 ms per
mark update. The login node was busier this time, so its numbers vary as much without the window
as with it. The compute-node numbers are the reference.

### R7-F1: playback slows to about 84% with three panels

```
open examples/create/1_basic/gb1_meld_300K.cif
hide #1.2 models; mdcif animate #1.1 mode 1                   # 62 frames/s (compute node)
mdcif plot distance #2/A:10@CA #2/A:40@CA
mdcif plot distance #2/A:12@CA #2/A:38@CA                     # 62
mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA             # 62
mdcif plot dihedral #2/A:10@N #2/A:10@CA #2/A:10@C #2/A:11@N  # 52
```

(`run_gui.py a3`; timing of each step, `run_gui.py a3b`.) Every frame change calls
`_show_frame` → `_blit_marks` (`tool.py:423-432`). The time goes on two things:

| step of one mark update | 1 panel | 2 panels | 3 panels |
|---|---|---|---|
| `restore_region` | 0.04 ms | 0.04 | 0.07 |
| frame line (`Line2D`), each panel | 0.05 | 0.04 | 0.04 |
| dots (`PathCollection`) of the distance panel (2 dots) | 0.09 | 0.09 | 0.09 |
| dots of a panel with **one** series | | **1.95** | **1.83 + 1.83** |
| `blit(figure.bbox)` | 0.67 | 0.92 | **2.20** (canvas 731 × 500) |
| whole `_show_frame` | 1.2 | 3.5 | 6.0 |

The main cost is the dots: a scatter with a single point costs 1.8 ms to draw in ChimeraX's
matplotlib 3.10.7 (Agg). Two points cost 0.09 ms, and the same dot as a `Line2D` marker costs
0.07 ms (`prof/scatter_cost.py`: the same in any panel, whatever the colours). Each panel
with one series pays it at every frame, and an angle or a dihedral alone in its panel is the
usual case. The dots are made at `plot.py:222-223` (`ax.scatter(..., animated=True)`) and moved
at `plot.py:237`. Suggested fixes:
- draw each series' dot as its own `Line2D` (`ax.plot([frame], [y], "o", ms=8, mfc=color,
  mec=TEXT, mew=1.2, zorder=4, animated=True)`) and move it with `set_data`;
- blit only the panels (`ax.bbox` of each, or their union) instead of `figure.bbox`
  (`tool.py:432`): one panel's box blits in 0.44 ms, against 2.2 ms for the figure.

The same 1.8 ms already applied in 0.3.0 to a plot with a single series. It went unnoticed then,
because the speed test used two distances.

### R7-F2 (minor): with many lines the window is forced wide and grows while playing

```
open examples/create/1_basic/gb1_meld_300K.cif
hide #1.2 models
# 8 distances, 4 angles, 4 dihedrals on #2 (run_gui.py a7b), then Play
```

The values line under the plot (`self.info`, a plain `QLabel`, `tool.py:239`, added at `:246`)
has no word wrap, so its text width is its minimum width. Since 0.4.0 the text lists every kind
(`tool.py:454-455`): 125 characters for 16 lines, `frame 1 / 30: 9.65, 11.13, 14.09, 28.38,
8.82, 13.16, 15.57, 20.01 Å · 141.3, 93.1, 92.7, 130.8° · 106.7, 162.3, 145.9, 38.9°`. Measured
in a7b:
- the label's minimum width is 739 px, the bottom row's 1083 px, and the window's **1093 px**.
  A `resize(700, 900)` leaves it at 1093 px (with 9 series the minimum is 815 px, with 6 it is
  741 px, set by row 2);
- while playing, the text changes length (125–127 characters), and the window widened twice by
  itself, 1093 → 1101 → 1108 px. Each time the canvas was redrawn in full, **234 ms** per draw,
  and it never shrinks back.

With 8 lines of each kind the window would be wider than a laptop screen. Suggested fix: let the
label shrink, with `self.info.setSizePolicy(QSizePolicy.Policy.Ignored,
QSizePolicy.Policy.Preferred)` (or `setMinimumWidth(1)`). Elide the text to the label's width
(`fontMetrics().elidedText(..., Qt.TextElideMode.ElideRight, width)`) and keep the full text as
its tooltip.

### Notes from round 7 (not failures)

- R7-N1 (cosmetic): after the window widened itself (819 → 897 px, when Measure → Dihedral
  showed the 4th box), one column at the canvas's right edge held about 20 stray coloured pixels
  (`gui/out/a1_dihedral.png`, x = 891). Later grabs had 0–2. It looks like a not-yet-repainted
  strip after the resize. I didn't see it after a user-style `resize()` (a7, a7b).
- R7-N2: typing atoms that are already plotted (also reversed or in lower case) only logs `... is
  already plotted`, and the window shows nothing, so the Add click seems to do nothing. A grey
  note would help.
- R7-N3: `381HB` reads as residue 381, atom HB (the documented rule: a name that starts with a
  digit needs `@`), and the note is `no residue :381`. When the residue is missing and the text
  has no `@`, the note could add "names that start with a digit need @, e.g. 38@1HB".
- R7-N4: after `new true`, a later `mdcif plot` without `new` on the same copy goes to the newest
  plot on it, the `new true` one (H6: the distance joined `[angle]`, not the first plot). This
  matches `plot_for`'s docstring (`cmd.py:382-391`), but a user may expect the first plot.
- R7-N5: the window grows by itself when Measure shows more boxes (741 → 819 → 897 px wide) and
  when panels are added (height 529 → 679). It doesn't shrink back. That's fine on a desktop;
  just noting it.
- R7-N6: each panel has its own palette, so the series list can show the same blue swatch for a
  distance, an angle and a dihedral (the kind prefix tells them apart). CSV columns are in the
  order the series were added, not in panel order. The docs now say so.
- Harness: `gx_helpers.state` reads `kinds`, `n_axes`, `boxes` and `marker` per panel. My first
  a7b and a9 runs had two script errors of my own (an unindented line; an empty window that
  ChimeraX doesn't open while one is shown). They were fixed and run again; the error dialogs
  in `a9.log` and `doc.log` are from those scripts.

Not checked:
- a real mouse and keyboard, a real display, Windows and macOS, HiDPI (not measured: at a pixel
  ratio of 2 the blit has 4 times the pixels, so it is likely slower);
- a chain-ambiguous typed atom in the window with a real two-chain mdcif file (`match_key`
  checked with made-up keys, H11);
- Qt's overwrite question in the Save dialog this round (the file was overwritten; round 5 W12
  saw the question).

The PyMOL plugin has no plot to compare with. The values were compared with ChimeraX's own
measurements.

Docs updated this round:
- `examples/view/chimerax/tutorial.md`:
  - §2: the install output, now 0.4.0;
  - 7.1: the second distance typed in the window's boxes;
  - 7.2: the Figure 2 caption, a new "Type atoms" item, and "a panel goes away with its last
    line";
  - 7.4: the angle and dihedral go in panels under the distances, with the new Figure 3
    (`plot_stacked.png`), Measure and the boxes, `new true`, and the speed with three panels;
  - 7.5: saves write the whole plot (`gb1_mode1.png` / `.csv`, the `distance + angle + dihedral
    plot:` Log lines, the image height rule), `new true` for the dihedral alone, and the new
    CSV header;
  - 7.6: "plot window, Measure Distance", the Tools menu with a window open, the new empty-window
    hint, and where typed atoms are looked up;
  - §10: cheat-sheet rows.
- `examples/view/chimerax/README.md`:
  - §2: install output 0.4.0;
  - §8: the "Type atoms" item, marks in every panel, clicks on any panel, default names with
    several kinds, Remove / Measure, angles and dihedrals in panels with `plot_stacked.png`, the
    saving paragraph (Log lines, sizes, `new true`, CSV header), the dihedral CSV wording, the
    empty-window hint and the Tools menu, and typed atoms in an empty window;
  - Limitations: the wide window with many lines, and that typing was scripted too.
- Figures in `examples/view/chimerax/figures/`, made with the tutorial's commands (`doc`) and
  looked at:
  - `plot_window.png` (741 × 560, typed `12CA` `38CA` in the boxes);
  - new `plot_stacked.png` (741 × 860, three panels at frame 8);
  - `plot_distance.png`, now the saved whole plot (1800 × 2370, three panels; name kept for the
    links);
  - `plot_dihedral.png` (the `new true` dihedral, 1800 × 1050).
  - `plot_structure.png` is unchanged by 0.4.0 and kept (my virtual screen was taller this
    round, so a re-take had another shape).
- Not edited (tester rules): `CLAUDE.md`, whose status line still says 0.3.0.

### Round 7b: re-test of the fixes

The bundle is still 0.4.0, with these changes from the builder:
- **R7-F1:** each current-frame dot is now its own one-point `Line2D` (`plot.py:226-265`;
  `FrameMarker.points(kind)` gives where they are). Blits repaint each panel's box, 1 px wider,
  instead of the whole figure (`tool.py:439-473`).
- **R7-F2:** the values line is an `_ElidedLabel` (`tool.py:117-140`). Its horizontal size
  policy is Ignored, long text is cut with "…", and the full text is its tooltip and its
  `text()`.
- **N2:** an already plotted series added again from the window gives a grey note
  (`tool.py:722-724`).
- **N3:** `digit_hint` (`plot.py:204-221`) adds the `@` reminder to "no residue" errors.

Install: `rm -rf viewers/chimerax/dist viewers/chimerax/build`, then one `--nogui --safemode`
session with `toolshed uninstall ChimeraX-MDCIF; devel install ...`. The log
(`plot7/install_7b.log`) shows `Removed ChimeraX-MDCIF (0.4.0)` … `Installed ChimeraX-MDCIF
(0.4.0)`. All six installed files are byte-identical to `src/`, and the two `mdcif_data.py`
copies are identical. The harness changes were `gx_helpers.state`, which now reads
`_marker.points(kind)`, and the new `gx_helpers.blit_vs_full` plus GUI parts `b1`–`b4`.

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| T1 | R7-F1 rate, compute node c0712a-s17 (`a3`) | as in W10 | 3 panels ≈ the rate without the window | no window 59.2 / 60.2; 1 panel 61.6 / 62.4 (1.0–1.3 ms per mark update); 2 panels 62.4 / 62.4 (1.33 ms); **3 panels 62.3 / 62.4 (1.87–2.0 ms)**; 3 panels at 900 × 900 62.5 (2.25 ms); window closed 61.6 / 62.2; 0 full redraws in every run (round 7: 52 frames/s, 7.5 ms) | **Pass (R7-F1 fixed)** |
| T2 | where the time goes (`a3b`, compute node) | | | 3 panels: dots 0.07–0.09 ms each (round 7: 1.83 ms for a one-series panel); `restore_region` 0.07 ms; blitting the 3 panel boxes 0.35 ms; whole `_blit_marks` 0.90 ms; whole `_show_frame` 1.6 ms | Pass |
| T3 | device pixel ratio 2 (`QT_SCALE_FACTOR=2`, `a3` + `a3b`, compute node) | | | `canvas.device_pixel_ratio` 2.0. 3-panel mark update 4.7–5.0 ms (8.1 ms in the 900 × 900 window); whole `_show_frame` 2.2 ms in `a3b`. Frame rates at ratio 2: no window 37.2 / 47.8, window closed 46.9 / 47.4; 1 panel 60.2 / 59.7; 2 panels 60.1 / 61.2; 3 panels 55.6 / 51.6; 900 × 900 45.1. ChimeraX's own 3D drawing (llvmpipe, 4 times the pixels) sets these, so they don't isolate the plot window. The mark update stays well inside one 60 Hz frame (16.7 ms) | Pass (rate comparison inconclusive) |
| T4 | marks after blits = marks after a full draw (`b1`) | 3 panels (2 distances, angle, ψ Thr 11 up to 256°); `coordset #2 k` for k = 30, 1, 30, 29, 2, 1, 8, 23, 24, 15, 1 (the 30 → 1 wrap, frames 1 and 30 next to the panel edges, frames 8 and 23 at the extremes); `go_to_frame` 30 → 1 | 0 leftover pixels | after each step, the canvas grab was compared with a grab after a forced full draw (background and marks drawn again): **0 differing pixels in all 12 cases**; one line column per panel at the expected x (708 / 68 / 686 / 90 / 222 / 553 / 575 / 377 for 708.0 / 67.6 / 685.9 / 89.7 / 222.2 / 553.4 / 575.5 / 376.7) and one dot cluster ±6 px around it | Pass |
| T5 | marks while playing (`b1`) | 40 canvas grabs over about 8 s of playback | | 40 of 40 had exactly one line column per panel within 1 px of the shown frame, and the dots within ±8 px; frames 1–30 all seen, including after the wrap | Pass |
| T6 | clicks and drags (`a2` again) | as W8, W9 | | the same as round 7: click on the angle panel → 7 (held), dihedral 20, gap nothing, drags 20 → 25 and 5 → 8 across panels, marks at 200 / 222 in all panels, playing 399 / 178 / 664 (expected 398.8 / 178.0 / 663.8), `coordset #2 23` → 553 | Pass |
| T7 | R7-F2 (`a7b`) | 6 series; then 8 distances, 4 angles, 4 dihedrals; `resize(700, 900)`; Play 5 s | width set by row 2 only; no growth; elided text and tooltip | 6 series: window 741 px (row 2: 731). 16 series: window still **741 px**; bottom row minimum 344 px (round 7: 1083); `resize(700, 900)` → 741 × 900; while playing the width stayed **741** (text 125–127 characters), **0 full redraws**, 52.6 frames/s on the login node; label 387 px wide showing `frame 1 / 30: 9.65, 11.13, 14.09, 28.38, 8.82, 13.16, 15.57, 2…`, tooltip = full text = `text()`. Legends re-flow as in round 7 (4 columns at 1100 px, 3 at 741 px, no overlaps) | **Pass (R7-F2 fixed)** |
| T8 | N2 (`b2`, `b3`, `b4`) | type `10CA 40CA` again; `40ca 10ca` + Return; then Stop, a Measure change, a new series | grey note until the next action | grey (`#52514e`) note `#2 distance /A:10@CA - /A:40@CA is already plotted` for both, nothing added; cleared by Stop, by a Measure change and by adding a new series from the boxes. A command that re-adds a series (`mdcif plot distance #2/A:10@CA #2/A:40@CA`) only logs, with no note in the window | Pass (see R7b-F1) |
| T9 | N3 (`b2`) | `381HB 40CA`; `10CA 401HB`; `38XX`; `99CA` | hint for the digit case; `38XX` unchanged | `atom 1, on #2: no residue :381; a name that starts with a digit needs @, e.g. 38@1HB`; `atom 2, on #2: no residue :401; ...` (the same); `38XX` unchanged (`no atom /A:38@XX (residue 38 has N, CA, C, O)`). **`99CA` also gets the reminder** (`no residue :99; a name that starts with a digit needs @, e.g. 38@1HB`) | Pass (see R7b-N1) |
| T10 | headless regression (`h7.py` → `h7b.log`) | all of H1–H12 | as round 7 | the log is the same as round 7's line for line, apart from the script path; `s.png` is pixel-identical to round 7's 3-panel image (saved images have no frame marks) | Pass |
| T11 | GUI regression (`a1`, `a4`) | typed add, Return, Measure, stacked panels, errors; Save plot / data | as round 7 | `a1`: the same states, titles, lists and red notes as round 7, plus the new grey note for the re-adds at the end and the N3 hint for `381HB`; `a4`: default names `..._angle`, `..._distance-angle`, `..._distance-angle-dihedral.png` / `.csv`, button PNG = command PNG pixel for pixel (1800 × 2370), CSVs byte-identical | Pass |

#### R7b-F1 (minor): the grey "already plotted" note outlives later commands

```
open examples/create/1_basic/gb1_meld_300K.cif
hide #1.2 models
mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA
# in the window: type 10CA, 40CA, Add  -> grey note "#2 distance /A:10@CA - /A:40@CA is already plotted"
mdcif plot distance #2/A:12@CA #2/A:38@CA          # a new series: the grey note is still shown
mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA  # a new panel: still shown
```

A scripted `w.add_text("10CA", "40CA")` (outside `_guard`) behaves the other way round. It
stores the notice but doesn't show it. The next command that adds a series then shows that old
notice (`b4`: after `mdcif plot distance #2/A:20@CA #2/A:45@CA`).

Cause: `_notice` is set in `_add_keys` (`tool.py:723-724`) and cleared only at the start of
`_guard` (`tool.py:299`). `refresh()` → `_update_note()` (`tool.py:397-400`) shows any stored
notice, and commands refresh the window through `plot.changed()` → `_plot_changed` without
clearing it. Suggested fix: clear `self._notice` in `_plot_changed` (`tool.py:330`). `plot.changed()` only
fires on a real change, and `add_series` returns before it for an already plotted series, so
the window's own notice is not cleared too early.

#### Notes from round 7b

- R7b-N1: `digit_hint` adds `a name that starts with a digit needs @, e.g. 38@1HB` to every
  missing residue of two or more digits typed without `@`. So `60CA` or `99CA`, residues past
  the end of the chain, get it too, which is misleading there (`plot.py:213-219`: `9@9CA` is not
  an atom and residue 99 is missing). It could be limited to structures that have atom names
  starting with a digit (none in this heavy-atom file), or to a missing residue whose shorter
  number is a residue with an atom named like the digit plus the typed name.
- R7-N1 (stray pixels at the canvas's right edge right after the window widens itself) is
  unchanged: 8–11 pixels in one column in `a1_dihedral.png` / `a1_error.png`. It wasn't part
  of this round.
- R7-N4 to N6 are unchanged and by design.
- The 7b harness had one script error of my own (an unindented first line in `b1`). It was
  fixed and run again.

Docs updated for 7b:
- `tutorial.md` 7.4: three panels now play at full speed (the 85% sentence is gone).
- `tutorial.md` 7.2: atoms already plotted give a grey note.
- `README.md` §8, "Follow the motion": full speed with three panels, and the values line cut
  with "…" (tooltip).
- `README.md` §8, "Type atoms": the `381HB` hint and the grey note.
- `README.md` Limitations: the wide-window item is removed.
- The figures are not re-made. The new dots look the same as the old ones (same size and dark
  edge, checked in `a2_click7.png`), and no figure had a long values line.

## Round 8: MDCIF menu and the Porcupine / Animate / Analyze windows (2026-11-04)

Bundle 0.5.0 adds windows with sliders (`viewers/chimerax/src/menu.py`, `widgets.py`,
`porcupine_tool.py`, `animate_tool.py`, `analyze_tool.py`, `geometry_tab.py`, plus changes in
`cmd.py`, `plot.py` and `__init__.py`):
- **MDCIF menu** in the menu bar, just before Help, with Porcupine…, Animate… and Analyze….
  Each entry runs `ui tool show "MDCIF …"` (logged). The three windows are also in Tools →
  Structure Analysis.
- **MDCIF Porcupine:** a Structure box, Scope, one row per mode (tick box, variance, sd, colour
  button), Length / Thickness / Min length sliders, Live, Draw, Keep, Clear, and "Animate this
  mode". The arrows are redrawn in place, and one `mdcif porcupine` Log line per ticked mode is
  written once a change has settled.
- **MDCIF Animate:** Structure, Scope, Mode, Amplitude, Speed and Frames, Play and Stop, a frame
  slider, and the buttons "Arrows for this mode", "Plot geometry…" and "Save movie…". The first
  Play or change makes a copy as `mdcif animate` does. Later changes rewrite that copy in place
  (`cmd.retune_animation`), except when a plot measures the copy.
- **MDCIF Analyze:** a window with tabs. Its "Geometry" tab is the 0.4.0 MDCIF Plot window
  (`tool.py` renamed to `geometry_tab.py`). There is one window per plot.

Test setup:
- **ChimeraX:** ChimeraX 1.12, headless (`scratch/cxtest/cx.sh`) and with its window on a
  private Xvfb (`-auth`, random cookie, `-nolisten tcp`) through `mdcif.chimerax.ChimeraX`
  (1600 × 1000). Most GUI parts also ran `xfwm4 --compositor=off` (the XFCE window manager of
  HiPerGator's OnDemand desktop) as an ordinary client on that private display. No `xvfb-run`
  and no `remotecontrol rest`.
- **Driving:** menus were opened by clicking the menu bar title and then the entry, with
  `QTest` mouse events. Sliders were dragged with press / move / release mouse events on the
  handle, and keys were sent to sliders and the Mode box. Tick boxes and buttons were clicked
  with `QTest`, numbers typed with `QTest.keyClicks` plus Return, and Structure boxes picked by
  clicking their popup list. Save dialogs and the colour dialog were filled from a `QTimer`.
- **Files:** `examples/create/1_basic/gb1_meld_300K.cif`, plus two variants made by
  `r8/make_variants.py` in `r8/variants/`: `gb1_plain.cif`, a plain mmCIF with no mdcif data,
  and `gb1_noglobal.cif`, which has no global mode set.
- **Scripts and logs**, all in `scratch/cxtest/r8/`:
  - `install.log`, `pytest.log`;
  - `headless/h8.py` / `h8.log` (the round-7 headless checks), `headless/smoke_cmds.log` (the
    builder's `scratch/builder05/smoke_cmds.py`), `headless/amp_sign.py`,
    `headless/digit_hint.py`, `headless/sess_porc_cmd.py` and their logs;
  - `gui/run8.py PART` with the helpers `gui/gx8.py`. The parts are `x`, `m` (menu, no file),
    `p` (Porcupine), `a` (Animate), `x2`, `l` (link buttons), `z` (Analyze menu), `c` (closing
    models), `s` / `s2` (sessions), `i` (uninstall / reinstall), `fig` (pictures) and `fps`
    (compute node c0608a-s7, `gui/fps_compute.log` and `gui/fps_compute_nowm.log`). Logs are in
    `gui/<part>.log`, pictures in `out/`;
  - `repro/run_repro.py` running `repro/repro_porcupine_layout.py` (R8-F1 and R8-F2, with screen
    grabs), and `u/run_u.py f1|f1b|un` (the R8-F1 cause, R8-F2 with two modes, R8-F4);
  - `g7/run_gui.py PART`: the round-7 / 7b GUI parts again, through the Analyze window
    (`g7/run_regression.sh`, `g7/regression.log`, and `g7/diff_r7.py` to compare with the 7b
    logs). `a3` / `a3b` ran on compute node c0710a-s20.

**Install:**
- `rm -rf viewers/chimerax/dist viewers/chimerax/build`, then one `--nogui --safemode` session
  with `toolshed uninstall ChimeraX-MDCIF; devel clean …; devel install
  …/viewers/chimerax; mdcif; toolshed list`.
- Log (`r8/install.log`): `Removed ChimeraX-MDCIF (0.5.0)` (the builder's own build) …
  `Distribution is in …/dist/chimerax_mdcif-0.5.0-py3-none-any.whl` … `Installed
  ChimeraX-MDCIF (0.5.0)`. The bare `mdcif` gives `ChimeraX-MDCIF 0.5.0. Subcommands: mdcif open
  | modes | morph | animate | porcupine | plot. Attaching mdcif data to opened .cif files: off
  (restart ChimeraX after installing). Windows: menu MDCIF > Porcupine, Animate, Analyze (when
  ChimeraX has its window).` ("off" because safe mode skips the custom init.) `toolshed list`:
  `MDCIF (0.5.0) [Structure Analysis]`. The only warning is W1.
- All 11 installed files are byte-identical to `src/` (checked again at the end of the round,
  after the uninstall / reinstall tests), and the two `mdcif_data.py` copies are identical.
- `pytest -q`: **80 passed** in 27 s.

**Summary:** the menu, the Animate window, the Analyze window and the link buttons work as
described, and the 0.4.0 plot window works unchanged as the Geometry tab. Every Porcupine
arrow equals the matching `mdcif porcupine` arrow, and every Animate copy equals a fresh `mdcif
animate` with the same settings. Changes rewrite the copy in place, and the Log gets one line
once a change has settled. With the windows open, playback stays at full speed (62.5
frames/s). **40 checks: 32 pass, 8 fail. The 8 failures come from 4 findings:**
- **R8-F1:** the Porcupine mode list goes blank (zero high) whenever the window refills it while
  it is shown: after picking another structure, after changing the scope, after opening a file
  under the window, and after "Arrows for this mode".
- **R8-F2:** when the line under the Porcupine buttons wraps to two or three lines, the mode
  rows slide under the Length and Thickness rows. A click on the mode-3 tick box then moves the
  Length slider.
- **R8-F3 (old, found now):** porcupine arrows come back empty from a session (grey, 0
  triangles). This affects the command's and the window's arrows, and every bundle version.
- **R8-F4:** `toolshed uninstall ChimeraX-MDCIF` leaves the MDCIF menu and the "add models"
  handler in place. Opening any `.cif` afterwards gives a "Bug" dialog
  (`ModuleNotFoundError: No module named 'chimerax.mdcif'`), and the stale menu entries give
  error dialogs.

### Results: headless

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| H1 | install, unit tests | as above | 0.5.0 installed, tests pass | `Installed ChimeraX-MDCIF (0.5.0)`; files identical; `pytest -q` 80 passed | Pass |
| H2 | every command without the GUI (`smoke_cmds.py`) | `mdcif`; `open`; `mdcif modes #1`; `mdcif porcupine #1.1 mode 2 scale 2 color blue`; `mdcif animate #1.1 mode 1 frames 12`; `wait 3`; `mdcif plot distance … saveData … saveImage …`; `mdcif morph #1.1,2 frames 5` | all work; no menu without a window | `menu registered: False gui: False`; `mdcif` line ends `… Analyze (when ChimeraX has its window).`; `#1.1.1: 34 arrows, cluster mode 2 of model 1, 2 sd`; `#2: cluster mode 1 of model 1, 26% variance, +/-3 sd`; 12 values, min 6.63, max 14.01; `Computed 11 frame morph #3` | Pass |
| H3 | `cmd.retune_animation` / `cmd.retire_copy` (same script) | retune the plotted #2; retune an own copy of #1.2 (mode 2, amplitude 1.5, frames 6); retire it | plotted copy refused; own copy changed in place; retired copy closed | plotted: `None` (refused, #2 unchanged, 12 frames); own: same object, name `… model 2 cluster mode 2`, 6 coordsets, frame 1, still playing; `retire_copy` → closed | Pass |
| H4 | round-7 headless checks again (`h8.py` = `h7.py`) | H1–H12 of round 7 | as round 7b | `h8.log` = `h7b.log` line for line, except the version strings and the new `Windows: …` text of the bare `mdcif`. `one_panel.png`, `two_panels.png`, `s.png`, `new_angle.png`, `order.png` and `eight.png` are pixel-identical to round 7's | Pass |
| H5 | amplitude sign (`amp_sign.py`) | `mdcif animate #1.1 mode 1 amplitude 2 / -2 / 0 frames 30` | −2 = the same motion, starting the other way | frame 8 − frame 1 for −2 is exactly minus that for +2 (`allclose` True, largest move 4.89 Å); the Log says `+/-2 sd` for both. Amplitude 0: a copy that doesn't move (largest move 0 Å over 30 frames), logged `+/-0 sd` | Pass (R8-N1) |
| H6 | the digit hint after the R7b-N1 change (`digit_hint.py`) | `plot.digit_hint` with made-up keys, with and without atom names that start with a digit | the hint only where it can help | heavy-atom keys: no hint for `381HB`, `99CA`, `38XX` or `38@1HB`. With `1HB` / `2HB` names: `381HB` → `; did you mean 38@1HB? (a name that starts with a digit needs @)`, and `99CA` still gets `; a name that starts with a digit needs @, e.g. 38@1HB` | Pass (R8-N3) |
| H7 | porcupine arrows in a session (`sess_porc_cmd.py`) | `mdcif porcupine #1.1 mode 1`; `save x.cxs`; `close session`; `open x.cxs` | the arrows come back | `#1.1.1` comes back as a `Surface` with **0 triangles**, colour `[178,178,178,255]`, and the picture `headless/out/sess_porc_fix0.png` has no arrows (2448 triangles, orange before). With `s.SESSION_SAVE_DRAWING = True` set before saving: 2448 triangles and orange after | **Fail (R8-F3)** |

### Results: with the window (Xvfb, `mdcif.chimerax.ChimeraX`)

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| W1 | the menu (`m`, `x`) | start ChimeraX; click MDCIF; hover Porcupine…; Escape | a menu before Help with 3 entries | menu bar `File Edit Select Actions Tools Favorites Presets MDCIF Help`; one MDCIF menu; entries `Porcupine...`, `Animate...`, `Analyze...`, enabled, each with a tooltip shown on hover (`Arrows for one or more modes of an mdcif model, with sliders`); Escape closes it. Tools → Structure Analysis lists MDCIF Analyze, MDCIF Animate and MDCIF Porcupine, with tooltips. Picture `out/m_menu_open.png` | Pass |
| W2 | windows with no file (`m`) | each entry with nothing open; click every button | grey hint, buttons off, no dialog | Porcupine: Structure empty, `no mdcif structure`, Draw / Keep / Clear / Animate this mode greyed out, note `Open an mdcif file (File > Open) to draw its modes' arrows.`. Animate: Play, Stop and the three link buttons greyed out, status `Open an mdcif file (File > Open) to animate its modes.`. Analyze: an empty Geometry tab with the hint. Each entry logs `> ui tool show "MDCIF …"`. Clicking every button: no dialog, no model | Pass |
| W3 | open a file under the open windows (`m`, `u f1b`) | the three windows open, then `open gb1_meld_300K.cif` | the windows fill in | Porcupine draws mode 1 on #1.1 (`mdcif porcupine #1.1 mode 1 scale 3 color #ff8c00 radius 0.15 minLength 0.5 scope cluster`); Animate shows #1.1 mode 1, `26% variance`, Play on. But the Porcupine mode list is **0 px high** (3 rows made, size hint 69) | **Fail (R8-F1)** |
| W4 | other files (`m`) | also open `gb1_plain.cif` (#2) and `gb1_noglobal.cif` (#3); pick #3.1 and click "global" in both windows; pick #1.2 + global in Porcupine | plain mmCIF not offered; no global for #3 | both Structure lists: #1.1, #1.2, #3.1, #3.2 (no #2). On #3.1, "global" is greyed out and the click does nothing (scope stays cluster). On #1.2 global: `mdcif porcupine #1.2 … scope global`, `#1.2.1 mode 1: 55 arrows (1 shorter than 0.5 Å not drawn)`, rows `60% / 11% / 8% variance`, `sd 14.25 / 5.96 / 5.06 Å`. (The list is blank after each pick, R8-F1, `out/m_noglobal_porc.png`) | Pass |
| W5 | Porcupine first drawing (`p`) | MDCIF → Porcupine… | mode 1 on #1.1 = the command's arrows | Log `> ui tool show "MDCIF Porcupine"`, then 0.5 s later `> mdcif porcupine #1.1 mode 1 scale 3 color #ff8c00 radius 0.15 minLength 0.5 scope cluster`; note `#1.1.1 mode 1: 51 arrows (5 shorter than 0.5 Å not drawn)`. Vertices, normals, triangles, colour and position equal those of that command typed again (3111 vertices) | Pass |
| W6 | sliders (`p`) | drag Length 3.5 → 4.5 → 5.5 quickly; drag to 6 and hold 0.8 s, release; a drag with a 0.8 s pause; type `3` + Return; 3 × Right key on the slider | redrawn in place while moving; one Log line once settled | while dragging: the same model #1.1.1 each step, its size growing (31.0 → 33.6 → 36.2 Å), 0 Log lines; 0.5 s after release: `… scale 5.5 …` once. Holding still 0.8 s while pressed also writes one line, then one more after the release. Typed 3: one line at once. Keys: value 3.3, one line 0.57 s later | Pass |
| W7 | several modes (`p`, `repro`, `x2`, `u f1b`) | tick modes 2 and 3 | three sets of arrows; rows readable | three surfaces `#1.1.1–3` (orange, blue `#2a78d6`, green `#1baf7a`), three Log lines, note `#1.1.1 mode 1: 51 arrows … · #1.1.2 mode 2: 43 arrows (13 shorter …) · #1.1.3 mode 3: 39 arrows (17 shorter …)`. But the window stays 443 × 272: the note takes 3 lines and **the mode-3 row lies under the Length row** (row bottom 142 px, Length top 118 px; the widget under the tick box is the Length `QSlider`). A click there moved Length 3.0 → 2.1 and ticked nothing. With modes 1 + 2 only (2-line note): row 3 bottom 142, Length top 132, partly covered | **Fail (R8-F2)** |
| W8 | colour button (`p`) | click the mode-2 colour button; type `#aa00ff` + Return in the colour dialog | the arrows change at once | ChimeraX's `QColorDialog` ("Select Color", starts at `#2a78d6`); mode 2 arrows `#aa00ff` at once, button too, the other modes unchanged, same model ids; 0.57 s later three Log lines with `color #aa00ff` for mode 2 | Pass |
| W9 | Keep / Clear (`p`) | Keep; drag Thickness to 0.25; Clear | kept arrows stay, new ones drawn, Clear removes only the new | `Kept #1.1.1, #1.1.2, #1.1.3; the next change draws new arrows.`, Keep / Clear greyed out; Thickness → new `#1.1.4–6` with `radius 0.25` (three Log lines); Clear → `#1.1.4–6` closed, `#1.1.1–3` stay | Pass |
| W10 | Live off / Draw (`p`) | untick Live; Length 2; Draw; Thickness 0.3; Draw; Live on | nothing changes until Draw | note `Live is off: Draw applies the settings.`; Length 2 drew nothing and logged nothing; Draw → three lines `scale 2 … radius 0.25`; Thickness 0.3: arrows unchanged until Draw, then changed, three lines; Live on → redrawn, three lines | Pass |
| W11 | no arrows left (`p`) | type Min length 3, Length 0.5 | red note, arrows hidden | arrows hidden (models kept), red (`#d03b3b`) note `mode 1: no arrows to draw for cluster mode 1 at 0.5 sd with minLength 3 A · mode 2: … · mode 3: …`; only successful draws are logged. (The 3-line red note also covers the rows, R8-F2, `out/p_no_arrows.png`) | Pass |
| W12 | Scope global (`p`, `u f1`) | click "global" | global modes drawn; rows show them | arrows redrawn in place as `global mode 1/2/3 porcupine` (55, 51, 46 arrows), three Log lines `… scope global`, colours kept. But the **mode list is blank** (0 px; `out/p_global.png`) | **Fail (R8-F1)** |
| W13 | Structure box (`repro`, `x2`, `l`, `m`, `u f1`) | pick #1.2, #3.1 or the copy #2 | that structure's rows | the arrows move to the new structure (`mdcif porcupine #1.2 mode 1/2/3 …`), but the **list is 0 px high** (`repro/out/wm_win_f1_after12.png`). Instrumented `_fill_modes`: right after it ran, the 3 new rows were still hidden (`isHidden()` True), the size hint was 0 and the area was fixed at 0; after the event loop the rows were shown and the hint was 69, but the area stayed 0 | **Fail (R8-F1)** |
| W14 | close and open again (`p`, `u f1`) | × on the Porcupine window; MDCIF → Porcupine… twice | arrows kept; one window | after ×: no window, all arrows kept; reopened: one window (a new object), on #1.1, mode 1, default settings, list 69 px high, a new `#1.1.7` drawn next to the old arrows | Pass |
| W15 | bad numbers (`p`) | Thickness `0`; Min length `-1`; Length `50`; Length `abc` (+ Return each) | refused, no dialog | 0.15, 0.5, **5.0** (the `0` of `50` is refused, so `5` stays), 5.0; no dialog | Pass |
| W16 | Animate: open and Play (`a`) | MDCIF → Animate…; Play | nothing moves before Play; Play makes a copy as the command does | before Play: #1.1 has 1 coordset, no player, status `Play (or a change) animates a copy of #1.1, as 'mdcif animate' does.`. Play: `> mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster`, `#2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #2' to stop)`, status `#2: … ±3 sd, 26% variance (playing)`; the frame slider follows (7, 10, 13, 18, 22, 27 / 30); 42.5 frames/s on the login node, every frame seen | Pass |
| W17 | changes in place (`a`, `x2`) | drag Amplitude 2.5 → 1.5; Mode ↓ (2); Frames `20` + Return; then compare with a fresh `mdcif animate` | same copy, one Log line each, frames = the command's | the same #2 throughout, still playing, frame 8 changed at each step, 0 lines while dragging; after settling: `#2 now plays cluster mode 1 of model 1, 26% variance, +/-1.5 sd, 30 frames (changed in place; a new copy like it: mdcif animate #1.1 mode 1 amplitude 1.5 frames 30 scope cluster)`, then `… mode 2 …` and `… 20 frames …`. A fresh `mdcif animate #1.1 mode 2 amplitude 1.5 frames 20 scope cluster` has the same coordset ids, and every frame differs by **0.0 Å** | Pass |
| W18 | Speed, frame slider, Play / Stop (`a`) | Speed 1/3; drag the frame slider 4 → 6 → 7; Play; Stop | | `> coordset #2 1,20 loop 1000 pauseFrames 3`; 20.2 coordset steps/s at 61.1 frames/s (3.02 frames per step); the drag stops the motion and holds frame 7 (still 7 a second later; status `(stopped at frame 7)`); Play → `coordset #2 1,20 loop 1000 pauseFrames 3`; Stop → `coordset stop #2`, `(stopped at frame 20)` | Pass |
| W19 | Save movie… (`a`, `x2`) | at 1/3, 20 frames: the dialog, then `a_cycle.mp4`; WebM filter with no suffix; `bad.gif`; Cancel; `/nonexistent_dir/x.mp4`; at 1/2: per-frame samples | one cycle at the current speed; window busy while recording | dialog "Save Movie", filters MP4 / WebM / QuickTime / AVI, default `gb1_meld_300K_model1_cluster_mode2.mp4` in the current folder. `a_cycle.mp4`: h264 1018 × 806, **60 frames**, 2.40 s at 25 fps; Log `movie record`, `coordset #2 1,20 pauseFrames 3`, `wait 60`, `movie encode … framerate 25 quality good wait true`; note `Movie saved to …`; still playing afterwards. `a_cycle` + WebM filter → `a_cycle.webm` (vp8, 60 frames). `.gif`: red `…/bad.gif: a movie must be .mp4, .webm, .mov, .avi`, nothing written; Cancel: nothing; unwritable: red `… can't write in /nonexistent_dir`. At 1/2: 40 of 54 drawn frames sampled the window greyed out with `Recording one cycle of #2 (40 frames)...`, frames 1,1,2,2…20; movie 40 frames | Pass |
| W20 | Animate bad numbers (`a`) | Frames `2`; Frames `5000`; Amplitude `0`; Amplitude `-2` | | Frames `2` not taken (stays 20); `5000` → 500 (the last `0` refused); Amplitude 0 → copy retuned, status `±0 sd … (playing)` (a still copy); −2 → status `±2 sd`, Log `… amplitude -2 …`; no dialog | Pass (R8-N1) |
| W21 | Plot geometry… (`l`, `x2`) | Animate on mode 2, 20 frames, playing; Plot geometry…; type `10CA` `40CA`, Add | an empty Geometry tab for the copy; measured on it | Analyze window, tab Geometry, row Mode 2 / Frames 20 / Amplitude 3, hint `… (cartoon hide #2; show #2@CA atoms) …`, Model box empty (R8-N2). Add: `#2 distance /A:10@CA - /A:40@CA along cluster mode 2 of model 1, +/-3 sd, 20 frames: min 5.15, max 16.26, mean 10.14 A`, no new model | Pass |
| W22 | Animate change on a measured copy (`l`) | a distance on #2, then Mode 2 in Animate | a new copy; the plot keeps #2 | `> mdcif animate #1.1 mode 2 amplitude 3 frames 30 scope cluster`, `#3: …`; #2 stopped and hidden, not closed; the plot still on #2 with unchanged values; title `MDCIF Analyze: distance on #2` | Pass |
| W23 | Arrows for this mode (`l`) | in Animate (#3, mode 2) | Porcupine on #3, mode 2 ticked | `> ui tool show "MDCIF Porcupine"`, `> mdcif porcupine #3 mode 2 scale 3 color #2a78d6 …`, ticked {2}, `#3.1 mode 2: 43 arrows (13 shorter …)`. But the **mode list is blank** (`out/l_arrows_for_mode.png`) | **Fail (R8-F1)** |
| W24 | Animate this mode; hidden structure (`l`) | tick mode 3 too, Animate this mode; in Porcupine pick the hidden #1.1; Draw on #3 | lowest ticked mode; a hint for hidden models | Animate shows #1.1 mode 2 (the lowest ticked), copy #3 unchanged (it already played mode 2). #1.1 hidden: grey row `#1.1 is hidden, and so are its arrows; #3 is its animation on screen.` with a **Draw on #3** button; it moves the arrows to #3 (`mdcif porcupine #3 mode 2 …`, `… mode 3 …`) and hides the row | Pass |
| W25 | Analyze from the menu (`z`) | menu with none open; again; `mdcif plot distance #1.1/…` with the empty window open; menu; `mdcif plot angle … new true`; Plot geometry… on a copy of #1.2; all three stacked at one place, the oldest raised; menu; close the empty one, the oldest raised; menu; `ui tool show "MDCIF Analyze"`; Mode ↑ on the Geometry tab | one empty window at most; an empty one, else the newest, on top | one empty window, reused by the menu and by `mdcif plot`; `new true` → a second window; with an empty window present the menu raised it (it was the topmost by pixels and by `topLevelAt`); with none, the newest; `ui tool show` made no new window; Mode ↑ → `mdcif animate #1.1 mode 2 …` → plot on #4, the other plot stays on #2 | Pass |
| W26 | closing models under the windows (`c`) | the three windows on #1.1 / #2, then `close #1`, `close #2`, `close` | no error; windows follow | `close #1`: Porcupine moves to #2 and draws there; Animate has an empty Structure box, Play greyed out, status still `#2 … (playing)`, Stop on; Analyze unchanged. `close #2`: Porcupine and Animate back to the no-file state; Analyze: grey `#2, the animation of this plot, was closed: Save plot and Save data still work; …`. `close`: the same. No dialog | Pass |
| W27 | sessions (`s`, `s2`) | Animate copy #2 playing, kept + live arrows on #1.1, a plot on #2; `save`, `close session`, `open` (same ChimeraX and a fresh one); the windows from the menu | data back; windows not restored (by design); arrows back | `mdcif: data of gb1_meld_300K.cif attached to #1.1 #1.2` and `… to #2`; #2 has 30 coordsets and `mdcif_mode` 1; no MDCIF window comes back; Porcupine and Animate work on the restored models (Play makes #3: the window does not take over a restored copy). But the arrows `#1.1.1` and `#1.1.2` come back **grey with 0 triangles** | **Fail (R8-F3)** |
| W28 | uninstall and reinstall in one session (`i`, `u un`) | windows open, `toolshed uninstall ChimeraX-MDCIF`, then the menu entries, `open` the file, `devel install …` | the menu goes at uninstall; install brings one menu back | after `devel install`: one MDCIF menu, the entries work, `mdcif` answers, and the windows come from the new modules (twice). But after the uninstall **the MDCIF menu is still there** with its three entries (also 1 s later). Porcupine… raised the old open window; Animate… and Analyze… gave error dialogs `No running or installed tool named "MDCIF Animate"` (with no window open, Porcupine… does the same, `out/i_stale_click.png`). `open gb1_meld_300K.cif` → **`Bug: Error processing trigger "add models": ModuleNotFoundError: No module named 'chimerax.mdcif'`** (bug-report dialog; the file opens without mdcif data). The open Porcupine window's pending Log line ran as `Unknown command: mdcif porcupine #1.1 mode 1 …` | **Fail (R8-F4)** |
| W29 | playback with the windows open (`fps`, compute node c0608a-s7) | `mdcif animate #1.1 mode 1`; 5 s counts: no window; Animate window playing its own copy; + Porcupine window; both closed | full speed | 61.9 / 62.5, 62.5 / 62.6, 62.5 / 62.5, 62.5 / 62.5 frames/s, one coordset step per frame. Without the window manager: 61.9 / 62.4, 62.5 / 62.6, 62.5 / 62.5, 62.5 / 62.5 | Pass |

### Regression: the 0.4.0 plot window as the Geometry tab (`g7/`)

| # | Item | Input | Expected | Actual | Pass/fail |
|---|---|---|---|---|---|
| G1 | round-7 / 7b GUI parts `a1 a2 a4 a5 a6 a7b a8 a9 a9b b1 b2 b3 b4` through `analyze_tool.windows` | as rounds 7 and 7b | the same results | `diff_r7.py`: every check equal to 7b apart from the frame shown at a given moment (playback timing), the window title (`MDCIF Analyze` for `MDCIF Plot`), the size (4 px wider and 30 px taller: the tab bar; with commands adding panels the window reached its full height a moment later, 709 px in `a2_click7.png`), the CSV version line, and the two fixes in G2. Values, marks (one line column per panel at the expected x), clicks and drags, saves (button PNG = command PNG, CSV byte-identical), Remove / Remove all, legends and the elided values line are unchanged. The two script errors in `a9.log` are mine, as in round 7 | Pass |
| G2 | R7b-F1 and R7b-N1 (`b2`, `b3`, `b4`, `a1`) | as round 7b | | R7b-F1 fixed: a command that adds a series now clears the grey "already plotted" note (`b4`), and `add_text` shows its note at once (`b3`). R7b-N1 changed: in this heavy-atom file `381HB`, `401HB` and `99CA` give only `no residue :381` (etc.), with no hint (see H6) | Pass |
| G3 | three panels play at full speed (`a3`, `a3b`, compute node c0710a-s20) | as round 7b T1, T2 | ≈ the rate without the window | no window 62.3 / 61.9 and 61.5 / 62.3; 1 panel 62.1 / 62.3, 62.0 / 62.1; 2 panels 62.1 / 61.9, 62.4 / 62.4; **3 panels 61.8 / 61.8 and 61.6 / 55.5**; 3 panels at 900 × 900 57.8 and 55.2; closed again 61.5 / 61.8, 62.0 / 62.2; 0 full draws. Whole `_show_frame` 1.1 / 1.3 / 2.0 ms for 1 / 2 / 3 panels (7b: 0.9 / 1.2 / 1.6) | Pass (R8-N5) |
| G4 | the tutorial §7 typed verbatim (`doc`) | as round 7 W20 | as the text says | as round 7; the typed angle that is already plotted now gives the grey note; the one error dialog is from my own script, as in round 7 | Pass |

### R8-F1: the Porcupine mode list goes blank after the window refills it

```
open examples/create/1_basic/gb1_meld_300K.cif
# MDCIF > Porcupine...           -> rows 1, 2, 3 shown (69 px)
# Structure: pick #1.2           -> the Modes area is empty (0 px); the arrows still follow the sliders
```

The same happens after clicking Scope "global", after opening an mdcif file while the window is
shown, after picking a playing copy, and in the window opened by "Arrows for this mode" in the
Animate window. Closing the window and opening it again shows the list, but only for the
structure the new window starts on. Script: `repro/repro_porcupine_layout.py`, run in a window
by `repro/run_repro.py wm`:

```
R8-F1: first fill, modes area height 69, rows 3
R8-F1: after choosing #1.2, modes area height 0, rows 3
```

Cause (confirmed with an instrumented `_fill_modes`, `u/f1.log`):
`porcupine_tool.py:257-258` measures `self.modes_widget.sizeHint().height()` right after adding
the new rows and fixes the scroll area to that height. In a window that is already shown, new
child widgets stay hidden until Qt shows them on the next pass of the event loop. At that
moment all three rows were `isHidden()`, the size hint was **0**, and
`setFixedHeight(0 * 3 // 3)` gave 0. After the event loop the rows were shown and the hint was
69, but nothing measured again. The first fill works only because it happens before the window
is shown.

Suggested fix: `show()` each new row widget (or call `self.modes_grid.activate()` after showing
them) before measuring. Another way is to compute the height from one row's size hint times the
number of rows, or to measure again with `QTimer.singleShot(0, …)`.

### R8-F2: the mode rows slide under the sliders when the line under the buttons wraps

```
open examples/create/1_basic/gb1_meld_300K.cif
# MDCIF > Porcupine...; tick modes 2 and 3
```

The window stays 443 × 272 px. The note under the buttons now takes 3 lines (42 px), and the
grid gives up the height: the mode-3 row (bottom at 142 px) lies under the Length row (top at
118 px). `QApplication.widgetAt` at the centre of the mode-3 tick box returns the Length
`QSlider` (`repro/repro_porcupine_layout.py`: `R8-F2: window 443 x 272 | row 3 bottom 142,
Length top 118 | note height 42 | widget under the mode-3 tick box: QSlider`). A real click at
that spot moved Length from 3.0 to 2.1 and ticked nothing (`x2`). With modes 1 + 2 the note has
2 lines and row 3 is partly covered (bottom 142 against Length top 132, `u/out/f2b_two_modes.png`).
With all three modes failing (the 3-line red note) modes 2 and 3 both slide under the sliders
(`out/p_no_arrows.png`). Made 330 px tall by hand, the window shows everything (row 3 bottom 142
< Length top 146, `fig.log`).

Cause: the note (`Note`, `widgets.py:74-87`) is a word-wrapped `QLabel` with an Ignored /
Preferred size policy. Its height depends on its width (height-for-width), and the layout of the
floating dock window doesn't count that height in the window's minimum size. So the window
doesn't grow when the note wraps (`porcupine_tool.py:210-212` adds the note and a stretch under
the buttons), and the layout squeezes the rows above it, including the fixed-height modes area
(`porcupine_tool.py:258`). The window did grow when the hidden-structure row appeared
(272 → 298 px in `c`), since that row has an ordinary minimum height. The `Note` docstring says
it "may make the window taller", but here it doesn't.

Suggested fix: after `show_text`, set the note's minimum height to `heightForWidth(width())`
(also in its `resizeEvent`). Or call `adjustSize()` on the floating window when the note's line
count changes.

### R8-F3: porcupine arrows come back empty from a session

```
open examples/create/1_basic/gb1_meld_300K.cif
mdcif porcupine #1.1 mode 1          # #1.1.1, 2448 triangles, orange
save x.cxs; close session; open x.cxs
# #1.1.1 is listed again, but it has 0 triangles and is grey (178,178,178): no arrows are drawn
```

`headless/sess_porc_cmd.py` / `.log`: `SESS fix=False AFTER #1.1.1 Surface triangles 0 color
[178, 178, 178, 255]`. The same happens to the Porcupine window's kept and live arrows (`s`,
`s2`: `["#1.1.1", …, "#b2b2b2", 0]`). This isn't new in 0.5.0. Every version since 0.1.0 makes
a plain `chimerax.core.models.Surface` (`git show HEAD:…/cmd.py` has the same). Round 1 check 16
saw only that the models came back. It matters more now that the window has a Keep button.

Cause: `Surface.SESSION_SAVE_DRAWING` is False, so a session saves the model but not its
vertices, triangles or colour. The surfaces are made at `cmd.py:372` (`mdcif_porcupine`) and
`porcupine_tool.py:361` (the window).

Suggested fix: set `surf.SESSION_SAVE_DRAWING = True` on both (or use a small `Surface`
subclass). With that set before saving, the arrows came back whole: `SESS fix=True AFTER #1.1.1
Surface triangles 2448 color [255, 140, 0, 255]`.

### R8-F4: `toolshed uninstall` leaves the MDCIF menu and the "add models" handler

```
# ChimeraX with its window, bundle 0.5.0 installed
toolshed uninstall ChimeraX-MDCIF       # Removed ChimeraX-MDCIF (0.5.0)
# the MDCIF menu is still in the menu bar; MDCIF > Animate...:
#   Error: No running or installed tool named "MDCIF Animate"   (error dialog)
open examples/create/1_basic/gb1_meld_300K.cif
```

```
Traceback (most recent call last):
  File ".../chimerax/core/triggerset.py", line 149, in invoke
    return self._func(self._name, data)
  File ".../site-packages/chimerax/mdcif/attach.py", line 45, in <lambda>
  File ".../site-packages/chimerax/mdcif/attach.py", line 151, in on_add_models
  File ".../site-packages/chimerax/mdcif/attach.py", line 98, in attach
ModuleNotFoundError: No module named 'chimerax.mdcif'
Bug: Error processing trigger "add models":
ModuleNotFoundError: No module named 'chimerax.mdcif'
```

(`u/un.log`; ChimeraX shows this in its bug-report dialog. The file opens, without mdcif data.)
A `devel install` afterwards puts things right (one menu, `register` removes the old one). So
the documented update route, uninstall and then install at once, never shows the problem.

Cause: ChimeraX 1.12 doesn't call a bundle's `finish` on `toolshed uninstall`.
`toolshed_utils/__init__.py:453-461` calls `deregister` and `unload`, then
`toolshed.reload(logger, rebuild_cache=True, report=True)` without a session. In
`core/toolshed/installed.py:110-111`, `deregister_all` calls `bi.finish(session)` only when a
session is given. So `_MDCIFAPI.finish` (`__init__.py:44-48`) never runs, and neither
`menu.unregister` nor `attach.unregister` does. The `menu.py` docstring (lines 18-21:
"`unregister` (bundle finish, on 'toolshed uninstall') …") assumes otherwise. The "add models"
handler (`attach.py:43-45`) has stayed behind since 0.2.0. It fails on its lazy import of
`.mdcif_data` (`attach.py:98`) once the package files are gone.

Suggested fix: in `initialize`, also add a handler for the toolshed's
`TOOLSHED_BUNDLE_UNINSTALLED` trigger (fired at `toolshed_utils/__init__.py:462` with the bundle
info) that calls `menu.unregister` and `attach.unregister` when the bundle is this one. Also let
`on_add_models` remove itself if its import fails.

### Notes from round 8 (not failures)

- R8-N1: the Animate Amplitude range is −10 to 10 sd and includes 0. Amplitude 0 makes a copy
  that doesn't move, with status `±0 sd … (playing)`. A negative amplitude is the same motion
  starting the other way (H5). The status shows `±2 sd` for −2, and the Log keeps the sign in
  its `mdcif animate … amplitude -2` hint. Fine, but 0 could be refused or explained.
- R8-N2: the empty Geometry tab from "Plot geometry…" has an empty Model box. Only the hint
  (`cartoon hide #2; …`) tells which structure typed atoms will go to. The Model box fills
  once a series is added. This is as in 0.4.0's empty window, but now the tab already has a
  target.
- R8-N3: R7b-N1 is addressed. The `@` reminder now appears only for structures that have atom
  names starting with a digit. With such names, `99CA` (a residue past the end) still gets the
  generic reminder, while `381HB` gets the better `did you mean 38@1HB?` (H6, made-up keys: this
  file has no hydrogens).
- R8-N4: after `close #1` the Animate window keeps controlling the surviving copy #2. Its
  status says `(playing)`, and Stop works, but Structure is empty and Play and the link buttons
  are greyed out (`c`). That is acceptable, just noting it.
- R8-N5: the 3-panel rate (G3) was full speed in 3 of 4 runs at the default size. One run gave
  55.5, and 900 × 900 gave 55–58 frames/s (7b: 62.5 on c0712a-s17). On this node (c0710a-s20)
  the blits alone were 2–3 times slower than in 7b (`blit_figure_bbox` 0.65–0.99 against
  0.23–0.28 ms), and the whole mark update was still only 2 ms. So it looks like the node, not
  the code. Worth a re-measure on the 7b node if it matters.
- R8-N6: the Porcupine Live-off note ends with a stray space (`"Live is off: Draw applies the
  settings. "`). Cosmetic.
- The figures for the how-to were taken with the Porcupine window made 330 px tall, so that all
  rows show (R8-F2).
- Harness: `s.log`'s IndentationError is in my own `rs_s_012.py`, and `s2` is the rerun. The
  first `u un` run (`u/un_try1.log`) had an indentation error of my own in the menu-click part.
  Its uninstall / open / reinstall part is valid, and the rerun `u/un.log` has everything. The
  error dialogs in `g7/a9.log` and `g7/doc.log` are from my scripts, as in round 7.
  `overwrite_question` is absent in `g7/a4` because `g7/out` was new (no file to overwrite).
  Qt's overwrite question was not checked this round.

Not checked:
- a real mouse and keyboard, a real display (HiPerGator OnDemand), Windows and macOS, HiDPI for
  the new windows;
- the windows docked into the main window: they open floating, and all tests used them that
  way;
- a two-chain mdcif file in the windows.

The PyMOL plugin has no windows to compare with. The window arrows were compared with `mdcif
porcupine`, and the window copies with `mdcif animate`; rounds 1–3 compared both with PyMOL
and `MdcifViewer`.

Docs updated this round:
- `examples/view/chimerax/README.md`: the intro and §2 (the menu, the 0.5.0 `mdcif` line), §8
  (the Analyze window and its Geometry tab), the new §9 "The MDCIF menu: windows with sliders"
  (menu, Porcupine, Animate, Analyze, with the known problems R8-F1 / F2 and their
  workarounds), Sessions (windows not saved; arrows come back empty, R8-F3) and Limitations
  (R8-F4 with the Bug dialog on the next `open`, what was scripted). Each claim was checked
  against the logs. The range sentence is now "typing 50 for Length leaves 5". An unchecked
  "Clear removes the new ones" after reopening was dropped. The blank list in the window from
  "Arrows for this mode" (R8-F1) was added.
- `examples/view/chimerax/tutorial.md`: §2 (the menu line), §7 (the Analyze window and its
  Geometry tab), §9 Sessions (windows not saved; arrows come back empty), a new §10 "The same
  with sliders: the MDCIF menu", and the cheat sheet, now §11, with a Save movie row. §10 walks
  through Porcupine and Animate with the Log lines seen in `p` and `x2`, the R8-F1 / F2
  workarounds and Analyze from the menu. Its `close #1.1.1-6` was checked headless
  (`headless/close_range.py`: #1.1.1–3 closed, nothing else).
- Figures in `examples/view/chimerax/figures/`, from the `fig` part (`out/fig/`,
  `r8/compose_figs.py`), looked at: new `mdcif_menu.png` (820 × 132), `window_porcupine.png`
  (1159 × 606, scene + window with modes 1–3), `window_animate.png` (421 × 228, #2 playing).
  `plot_window.png` (745 × 560) and `plot_stacked.png` (745 × 860) were re-taken by `g7` `doc`
  and show the Analyze window with its Geometry tab. `plot_distance.png` and `plot_dihedral.png`
  are byte-identical to the plots that `doc` saved with 0.5.0 (`g7/out/doc/gb1_mode1.png`,
  `gb1_psi10.png`), and `plot_structure.png` (a 3D scene) was kept.
- Not edited (tester rules): `CLAUDE.md` (the builder's proposal is in
  `scratch/builder05/CLAUDE.proposed.md`).

## Round 9: fixes for R8-F1..F4, re-tested (2026-11-04)

Fixed in the main session (not through the builder / tester agents), still bundle 0.5.0 (not yet
committed):
- **R8-F1** `porcupine_tool.py` `_fit_modes`: the new mode rows are shown (and the grid
  invalidated) before the list is measured, so a refill in a window on screen no longer gives a
  0 px list. Also used for the "no mdcif structure" label.
- **R8-F2** `widgets.py` `Note`: the note sets its minimum height to its wrapped height (at the
  parent layout's width when the text is set, again on each width change), so the floating window
  grows instead of squeezing the rows; top-aligned, so a shorter note sits under the buttons.
- **R8-F3** `cmd.arrow_surface`: arrow Surfaces get `SESSION_SAVE_DRAWING = True` (command and
  window).
- **R8-F4** `__init__.py` `_watch_uninstall`: a handler on the toolshed's "bundle uninstalled"
  trigger (modules bound at init; `chimerax.mdcif` is out of `sys.modules` by then) closes the
  MDCIF windows (`menu.close_windows`, pending Log lines dropped via `discard_pending`), removes
  the "add models" handler and the menu, and deregisters itself; `finish` removes it too.
  `attach._on_add_models` also unregisters itself on a `ModuleNotFoundError` of the bundle's own
  package (uninstall that needs a restart, no trigger).
- R8-N6: no trailing space after "Live is off: Draw applies the settings.".
- Unit tests: `test_chimerax_uninstall` (trigger, other bundle ignored, one handler after two
  inits, `finish`, the `ModuleNotFoundError` guard) and the arrow surface's flag in
  `test_chimerax_porcupine_geometry`. `pytest -q`: 81 passed; ruff clean.

Install: `scratch/builder05/reinstall.sh` (no `DIFFERS`). Scripts and logs in `scratch/cxtest/r9/`:
`run9.py PART` (private Xvfb via `mdcif.chimerax`, xfwm4, round-8 helpers `r8/gui/gx8.py`), logs
`<part>.log`, pictures in `out/`.

| # | Item | Expected | Actual | Pass/fail |
|---|---|---|---|---|
| L1-L4, L10 | R8-F1: empty window; file opened under it; Structure #1.2; Scope global; Animate's "Arrows for this mode" | list as tall as its rows | modes area 69 px (= hint) every time, rows visible; empty window shows `no mdcif structure` (14 px) | Pass |
| L5-L9 | R8-F2: tick 2, tick 3; Min length 3 + Length 0.5 (red 4-line note); click on the mode-3 tick box; back to arrows | window grows, rows above Length | window 272 → 286 → 300 → 314 px; every row bottom (142) < Length top (146), widget under each tick box `QCheckBox`; the click unticked mode 3, Length stayed 0.5; note fully shown | Pass |
| S1-S2 | R8-F3: window arrows (kept 1 + 2, live 1 + 2 at radius 0.3) and `mdcif porcupine #1.2 mode 1 color forestgreen`; save, close, open | arrows back | all 5 surfaces back with the same triangle counts (2448, 2064, 2448, 2064, 2208) and colours; `out/S2_session.png` shows them | Pass |
| U1-U5 | R8-F4: three windows open, Length change pending, `toolshed uninstall`; open the file; `devel install`; Porcupine from the menu; open again | menu and windows gone, no dialog | menu bar without MDCIF, no MDCIF window, no `Unknown command` line, no dialog; open: plain mmCIF, no Bug dialog; after install one MDCIF menu, Porcupine works (`chimerax.mdcif.porcupine_tool`), new file gets mdcif data | Pass |
| H | round-8 headless checks (`r9/headless/h9.py` = `h8.py`) | unchanged | `h9.log` = `h8.log` apart from paths and object addresses | Pass |
| D | the tutorial's new window steps (`doc`, `doc2`, `doc3`) | as written | every Log line and note quoted in tutorial §2, 4.3, 5.2, 5.3, 7 seen; movie from Save movie… at speed 1/2: 2.40 s at 25 fps (60 frames) | Pass |

Notes:
- R9-N1 (harness): `gx8.combo_pick` clicks the centre of the item row, 60 px into a 120 px wide
  view, but the Animate Mode list is 38 px wide, so the click lands outside it and nothing is
  picked. Clicking on the visible text after a short pause picks the mode (`doc3`); an instant
  click (0 s) is ignored by Qt, as for any combo box. Not a bundle bug.
- `window_porcupine.png` retaken without the hand resize (`run9.py fig`): the window is 443 × 300
  on its own.
- Docs: tutorial updated (menu in §2, windows in §4.3, §5.2, §5.3, Analyze naming in §7,
  sessions, cheat sheet with a window column); README known problems / sessions / limitations
  for R8-F1..F4 removed or corrected.
