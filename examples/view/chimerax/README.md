# Looking at an mdcif file in ChimeraX

An mdcif file holds a summary of a molecular dynamics run: a few **models** (one per cluster of
similar frames; model 1 is the cluster seen most often) and, for each model, its main
**motions** (modes, from PCA: mode 1 is the largest motion). With the ChimeraX-MDCIF bundle
installed, you open an mdcif `.cif` file like any other structure, and a few `mdcif` commands
let you see its motions:

| Command | What it does |
|---|---|
| `mdcif modes` | lists the models and their motions in the Log |
| `mdcif porcupine` | draws arrows showing how each residue moves in one motion |
| `mdcif animate` | plays one motion as a movie (the protein swings back and forth) |
| `mdcif morph` | plays a movie that morphs from one model to the next |
| `mdcif plot` | plots a distance, angle or dihedral at every frame of one motion, in a window you can click |
| `mdcif open` | another way to open the file (same result as File → Open) |

With ChimeraX's window there is also an **MDCIF menu** in the menu bar (bundle 0.5.0), with
three windows: **Porcupine…** (arrows with sliders), **Animate…** (play a motion with sliders,
save a movie) and **Analyze…** (the plots of `mdcif plot`). Each window writes the matching
command to the Log. See [the MDCIF menu](#9-the-mdcif-menu-windows-with-sliders).

**Prefer a walkthrough?** [`tutorial.md`](tutorial.md) goes through all of this step by step:
the commands to type in your own ChimeraX, what the Log shows, and a picture or movie for each
step. The notebook [`view_mdcif.ipynb`](view_mdcif.ipynb) runs the same steps itself: it starts
its own ChimeraX with its window and types the commands for you (it needs the `mdcif` package's
`mdcif.chimerax` module). Both are the ChimeraX version of
[`../python/view_mdcif.ipynb`](../python/view_mdcif.ipynb).

Everything below was run on the GB1 example, `examples/create/1_basic/gb1_meld_300K.cif`, which
is made by the walkthrough [`1_basic.ipynb`](../../create/1_basic/1_basic.ipynb). The test file
has two models: model 1 holds 95% of the frames and model 2 holds 5%. The pictures come from these
commands in ChimeraX 1.12, run without a screen on HiPerGator (see
[the last section](#making-pictures-without-a-screen-hipergator)); the pictures of windows and
menus were taken in ChimeraX's window on a virtual screen. We added only a white background
(`set bgColor white`), colours and text labels. The full test log is in
[`docs/notes/chimerax_test_report.md`](../../../docs/notes/chimerax_test_report.md).

## 1. Install ChimeraX

Download ChimeraX from <https://www.cgl.ucsf.edu/chimerax/download.html> and install it as
usual. ChimeraX is free for academic and other non-commercial use: the download page asks you
to accept its license.

We tested **ChimeraX 1.12** (June 2026), the Linux build for Red Hat 9. On HiPerGator it can be
unpacked without administrator rights:

```bash
mkdir chimerax && cd chimerax
rpm2cpio /path/to/ucsf-chimerax-1.12-1.el9.x86_64.rpm | cpio -idm
./usr/bin/chimerax --version        # UCSF ChimeraX version: 1.12 (2026-06-12)
```

To use it with its window on HiPerGator, see
[the section near the end](#chimerax-with-its-window-on-hipergator).

## 2. Install the mdcif bundle

**First time** (the bundle is not installed yet): type these at the ChimeraX command line, with
the path to your copy of the mdcif repository:

```
devel clean /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax
devel install /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax
```

`devel clean` removes old build files first. Without it, an older copy of the bundle left in
`viewers/chimerax/dist/` by an earlier install can be installed instead of the new one.

The Log ends with `Installed ChimeraX-MDCIF (0.5.0)`. The bundle stays installed when you
restart ChimeraX. To check it, type `mdcif`. The Log shows:

```
ChimeraX-MDCIF 0.5.0. Subcommands: mdcif open | modes | morph | animate | porcupine | plot. Attaching mdcif data to opened .cif files: on. Windows: menu MDCIF > Porcupine, Animate, Analyze.
```

(Without a window, `chimerax --nogui`, the line ends `... Analyze (when ChimeraX has its
window).`: there is no menu bar then, and the commands work as usual.)

**Updating** (the bundle is already installed and its code has changed): remove it first, then
install again, in the same ChimeraX:

```
toolshed uninstall ChimeraX-MDCIF
devel clean /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax
devel install /blue/alberto.perezant/t.desilva/mdcif/viewers/chimerax
```

The new version works at once, with no restart. This was checked with the window and without
it. Don't just run `devel install` again. The bundle is in use from the moment ChimeraX starts,
so ChimeraX asks to restart ("Restart ChimeraX? A bundle is currently in use") and after the
restart keeps the old code if the version number is unchanged. It even says "Successfully
installed".

Good to know:

- Without a window (a HiPerGator terminal) this also works:
  `chimerax --nogui --safemode --exit --cmd "devel clean /path/to/mdcif/viewers/chimerax; devel install /path/to/mdcif/viewers/chimerax"`.
  Safe mode only works together with `--nogui`. ChimeraX 1.12 with its window crashes at start
  in safe mode.
- If an older version of the bundle was in use in the same ChimeraX, the install may end with
  "custom initialization failed". Restart ChimeraX and it works.
- On Windows the commands are the same, e.g. `devel clean C:/Users/namir/code/mdcif/viewers/chimerax`
  then `devel install C:/Users/namir/code/mdcif/viewers/chimerax` (forward slashes, as in the
  main README). The Windows route has **not been tested**; everything here ran on Linux.

`usage mdcif` lists every command with its options.

## 3. Open a file

Open the mdcif `.cif` file the way you open any structure: **File → Open…**, drag the file onto
the ChimeraX window, or type

```
open /path/to/examples/create/1_basic/gb1_meld_300K.cif
```

`mdcif open /path/to/gb1_meld_300K.cif` does the same thing. It also reads a file whose name
doesn't end in `.cif`.

Each model becomes its own structure: **#1.1 is model 1** (most frames) and **#1.2 is model 2**.
ChimeraX names each one after its cluster (see the Models panel or `info models`), for example
`Cluster 1 medoid (frame 142700, t = 285.402 ns)`: the cluster's most typical frame (its
medoid) and when it occurred in the simulation.
Both start in the same colour. Colour them to tell them apart (picture below):

```
color #1.1 #2a78d6 target c
color #1.2 #eb6834 target c
```

![The two models of the GB1 file](figures/open.png)

The Log also prints a short summary of the file. For each set of motions it gives the size of
each motion (`sd`, one standard deviation, in Å) and its share of all the motion:

```
gb1_meld_300K.cif: 2 models
  global set 1: 3 PCA modes on 56 atoms (name CA), 17683 frames, ... sd 14/6/5.1 A, variance 60/11/8%
  model 1: Cluster 1 medoid (frame 142700, t = 285.402 ns) (95% of frames)
    cluster set 2: 3 PCA modes on 56 atoms (name CA), 16847 frames, ... sd 6.1/5.3/3.3 A, variance 26/20/8%
  model 2: Cluster 2 medoid (frame 127120, t = 254.242 ns) (5% of frames)
    cluster set 3: 3 PCA modes on 56 atoms (name CA), 836 frames, ... sd 2.8/2.4/1.8 A, variance 20/14/9%
```

There are two kinds of motion:

- **cluster** motions (the default) are a model's own motions: how the protein moves while it
  stays in that cluster;
- **global** motions are computed over the whole simulation. The first three are the
  directions along which the frames were sorted into clusters.

Good to know:

- ChimeraX also prints its own warning that the file "contains IHM (integrative hybrid model)
  data" and suggests `format ihm`. Ignore it: the normal open already gives the commands
  everything they need. Opening the file as an Integrative Hybrid Model (`format ihm`, or that
  file type in File → Open), with `coordsets true`, or with `maxModels` gives a warning
  instead, and the `mdcif` commands won't work on those structures.
- Use the text file (`.cif`). BinaryCIF (`.bcif`) and gzipped (`.cif.gz`) files are refused.
- Other mmCIF files and PDB entries (`open 3gb1`) open as usual. The `mdcif` commands say they
  have "no mdcif data".
- This file was built with PDB entry 3GB1 as its reference, so its models are already placed
  on that entry. After `open 3gb1`, `rmsd #1.1@CA to #2.1@CA` gives 2.61 Å without any fitting.

## 4. List the models and motions: `mdcif modes`

```
mdcif modes
```

This prints the same summary again, which is handy after the Log has scrolled away.

## 5. Arrows for one motion: `mdcif porcupine`

```
mdcif porcupine #1.1 mode 1
```

This draws an arrow on each Cα atom of model 1. Each arrow shows which way that residue moves in
motion 1 and how far it goes when the protein moves 3 standard deviations along it. Long arrows
mark the parts that move most. Here those are the turn between the first two β-strands
(residues 10–13, arrows up to 7.8 Å) and the end of the helix (residues 36–39).

![Porcupine plot of mode 1 on model 1](figures/porcupine.png)

The arrows are a separate model inside the structure (#1.1.1 here; the Log tells you the
number). Hide or delete them like any model, for example `close #1.1.1`. Each `porcupine` command
adds a new set, so close old ones you no longer need. The arrows belong to their structure: if
it is hidden, they are too, and the Log warns you (`show #1.1 models` brings both back). If
your settings leave no arrow long enough to draw, the command says so and draws nothing.

Options (all optional, in any order):

| Option | Meaning | Default |
|---|---|---|
| `mode 2` | which motion (1 = largest) | 1 |
| `scale 2` | arrow length, in standard deviations | 3 |
| `color cornflowerblue` | arrow colour (any ChimeraX colour, also `#ff000080` with transparency) | orange |
| `scope global` | use the global motions instead of the model's own | cluster |
| `minLength 1` | leave out arrows shorter than this (Å; 0 keeps them all) | 0.5 |
| `radius 0.3` | arrow thickness (Å) | 0.15 |

Examples that were run: `mdcif porcupine #1.1 mode 2 scale 2 color cornflowerblue`,
`mdcif porcupine #1.1 mode 1 scope global`, `mdcif porcupine #1.2 mode 3 minLength 0`.
These arrows are the same as the ones the mdcif PyMOL plugin draws (checked to within 0.000001 Å).

## 6. Play one motion: `mdcif animate`

```
mdcif animate #1.1 mode 1
```

This makes a copy of model 1 (a new model, #2 here) that swings back and forth along motion 1,
to +3 and −3 standard deviations, and keeps playing. The original #1.1 is hidden. The other
model (#1.2) stays visible: hide it with `hide #1.2 models` to watch the movie on its own. The
Log line says which motion is playing and how much of the motion it covers:

```
#2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #2' to stop)
```

**To stop it, type `coordset stop #2`**, as the Log says. The copy is named after what it
shows, `gb1_meld_300K.cif model 1 cluster mode 1`, so several copies are easy to tell apart
(`info models`).

![The two turning points of mode 1 of model 1](figures/animate.png)

Options:

| Option | Meaning | Default |
|---|---|---|
| `mode 2` | which motion | 1 |
| `amplitude 2` | how far to swing, in standard deviations | 3 |
| `frames 10` | frames per back-and-forth cycle (at least 3) | 30 |
| `scope global` | use the global motions | cluster |

For example, `mdcif animate #1.2 mode 1 scope global` plays global motion 1 on model 2.

Good to know:

- The whole residue moves with its Cα, so side chains come along.
- To hold one frame for a picture, stop first and then pick the frame: `coordset stop #2`,
  then `coordset #2 8`. Frame 8 is the +3 sd turning point and frame 23 the −3 sd one with
  the default 30 frames. Without the stop, the movie jumps to frame 8 and carries on.
- The copy keeps its model's motions, so `mdcif porcupine #2` and `mdcif animate #2 mode 2`
  work on it too. Both start from the deposited model (the copy's frame 1), whatever frame is
  showing. With the default sizes (both 3 sd), the atoms swing out to the arrow tips and back.
- Deleting atoms first is fine, e.g. `delete #1.1 & sidechain & ~@CA` before
  `mdcif animate #1.1`, or on a copy: the remaining atoms still move exactly as they should.

## 7. Morph between the models: `mdcif morph`

```
mdcif morph #1
```

This uses ChimeraX's own `morph` to make a new model (#2 here) that changes smoothly from
model 1 to model 2 and back to model 1. With two models that is 41 frames (20 per step). It
plays once and stops on the last frame.

![Morph from model 1 to model 2](figures/morph.png)

Options: `frames 10` sets the number of frames per step (default 20). `wrap false` stops at the
last model instead of going back to the first. Copies made by `mdcif animate` are left out, so
`mdcif morph all` is fine. With two files open, the models go file by file in model order.

To play it again, type `coordset #2`. To repeat it a few times, type `coordset #2 1,41 loop 10`.
To stop, type `coordset stop #2`.

## 8. Plot a distance, angle or dihedral along a motion: `mdcif plot`

```
mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA
```

This plays motion 1 of model 1, the same copy that `mdcif animate #1.1` makes (#2 here). It
then measures the distance between the Cα atoms of residues 10 and 40 at each of the copy's
30 frames. The Log shows the `mdcif animate` command it ran, then the range of the distance:

```
mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster
#2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #2' to stop)
#2 distance /A:10@CA - /A:40@CA along cluster mode 1 of model 1, +/-3 sd, 30 frames: min 6.64, max 13.99, mean 9.97 A
```

The **MDCIF Analyze** window opens on its **Geometry** tab (until bundle 0.4.0 this was a
window of its own, called MDCIF Plot). It has one point per frame: the frame number runs along
the bottom and the distance runs up the side. A second distance along the same motion goes into
the same window, in its own colour:

```
mdcif plot distance #1.1/A:12@CA #1.1/A:38@CA
```

![The Geometry tab of the MDCIF Analyze window with two distances, stopped at frame 8](figures/plot_window.png)

What you can do on the Geometry tab:

- **Type atoms.** Choose Distance, Angle or Dihedral under **Measure**: the second row then has
  2, 3 or 4 **Atoms** boxes. Type a residue number and atom name in each (`38CA`; `38 CA`,
  `38@CA`, `:38@CA`, `A:38CA` and `/A:38@CA` work too, and lower case is fine), then click
  **Add** or press Return in any box. A name that starts with a digit needs the `@` (`38@1HB`);
  write `A:38CA` when the number is in several chains. The atoms are looked up on the copy the
  window shows, and the boxes keep their text. A mistake gives a red message under the list
  (and a warning in the Log) and adds nothing, for example `atom 1, on #2: no atom /A:38@XX
  (residue 38 has N, CA, C, O)`, `atom 1: 'abc' is not an atom: type a residue number and atom
  name, e.g. 38CA or 38@CA (A:38CA for chain A)` or, with a box left empty, `a dihedral needs 4
  atoms: type one in each box (e.g. 10CA 11CA 12CA 13CA)`. In a model with atom names that
  start with a digit (hydrogens such as `1HB`), `381HB` (no `@`) reads as residue 381, so the
  message asks `did you mean 38@1HB? (a name that starts with a digit needs @)`. The 3GB1
  example file has no such names, so there `381HB` just gives `atom 1, on #2: no residue :381`.
  Atoms already plotted (also in reverse order) add nothing, and a grey note says so, for
  example `#2 distance /A:10@CA - /A:40@CA is already plotted`.
- **Follow the motion.** While the copy plays, the large dots and the thin vertical line move
  to the frame on screen, in every panel. The line at the bottom gives the values at that frame,
  kind by kind, for example `frame 8 / 30: 13.99, 16.54 Å · 119.3° · 28.1°`. Frame 8 is the
  +3 sd turning point. The motion plays as fast with the window open as without it, also with
  three panels. With many lines the values line is cut short with "…": hold the pointer over it
  to see all the values.
- **Click a point** in any panel to stop the motion at that frame. You can also hold the button
  and drag along the plot to step through the frames. **Play** always starts the motion again from
  frame 1 (not from the frame shown), and **Stop** stops it. ChimeraX's frame slider
  (`coordset slider #2`) moves the marks too.
- **Save plot…** saves the picture as PNG, SVG or PDF. **Save data…** saves the numbers as a
  CSV file. Both save every panel and line in the window. The suggested file name is made from
  the file, model, motion and the kinds plotted, for example
  `gb1_meld_300K_model1_cluster_mode1_distance.png`, or
  `..._mode1_distance-angle-dihedral.png` with all three (and `..._model1_global_mode1_...` for
  a global motion). It goes in ChimeraX's current folder.
  If the file already exists, you are asked before it is replaced.
- **Change the motion** with the row at the top: Model, Scope (cluster or global), Mode,
  Amplitude (in sd) and Frames. Changing one plays the new motion, and the Log shows the
  `mdcif animate` command. Every line is then measured again. The copy the window made before
  is closed. A typed number counts when you press Enter.
- **Remove** removes the lines chosen in the list, and **Remove all** removes all of them. A
  panel goes away with its last line. **Measure** can be changed at any time.

Angles take 3 atoms and dihedrals take 4, in order. They join the same plot and window as the
distances: one plot per motion. The angle gets a panel under the distances and the dihedral a
panel under that, on the same frame axis (the window title becomes `MDCIF Analyze: distance,
angle, dihedral on #2`, and the list names the kind of each line). Up to 8 lines fit in each
panel. `new true` starts a separate plot in its own window instead. Atoms on the copy (#2) use
its frames, so these two make no new copy:

```
mdcif plot angle #2/A:10@CA #2/A:11@CA #2/A:12@CA
mdcif plot dihedral #2/A:10@N #2/A:10@CA #2/A:10@C #2/A:11@N
```

```
#2 angle /A:10@CA - /A:11@CA - /A:12@CA along cluster mode 1 of model 1, +/-3 sd, 30 frames: min 119.3, max 164.2, mean 138.7 deg
#2 dihedral /A:10@N - /A:10@CA - /A:10@C - /A:11@N along cluster mode 1 of model 1, +/-3 sd, 30 frames: min 28.1, max 147.0, mean 94.3 deg
```

![The Geometry tab with the distances, the angle and the dihedral, stopped at frame 8](figures/plot_stacked.png)

The angle is measured at the middle atom. The dihedral here is ψ of Lys 10, with the usual sign
(the one ChimeraX's `torsion` command gives). We checked every frame of all three kinds against
ChimeraX's own `distance`, `angle` and `torsion` commands, and they agree.

A dihedral starts between −180° and 180° at frame 1. After that it changes smoothly, so it can
go past ±180°. For example, ψ of Thr 11 (`#2/A:11@N #2/A:11@CA #2/A:11@C #2/A:12@N`) goes up to
256.4°. That is the same angle as −103.6°, which is what `torsion` prints. The CSV file of a
plot with a dihedral says so in an extra line:
`# dihedrals unwrapped from frame 1: values can pass +/-180 (subtract or add 360 for ChimeraX's torsion, -180 to 180)`.

**Saving from the command line.** This also works without a window (`chimerax --nogui`):

```
mdcif plot distance #2/A:10@CA #2/A:40@CA saveImage gb1_mode1.png saveData gb1_mode1.csv
```

```
#2 distance /A:10@CA - /A:40@CA is already plotted
#2 distance + angle + dihedral plot: data saved to gb1_mode1.csv
#2 distance + angle + dihedral plot: image saved to gb1_mode1.png
```

This distance is already in the plot, so nothing is added. The command saves the whole plot:
the two distances, the angle and the dihedral (a plot of one kind logs only that kind, for
example `#2 distance plot: ...`). Files go to ChimeraX's current folder unless you give a full
path: `pwd` shows that folder and `cd` changes it. `~/` works too. With the window,
`saveData browse` opens a file dialog. The picture is 6 inches wide at 300 dpi, without the
current-frame marks. Its height is 3.5 inches for one panel and 2.2 inches more for each
further panel: 1800 × 1050 pixels for one panel, 1800 × 2370 for the three here:

![The saved plot: the two distances, the angle and the dihedral, one panel each](figures/plot_distance.png)

For a picture of one measurement on its own, add `new true`: `mdcif plot dihedral #2/A:10@N
#2/A:10@CA #2/A:10@C #2/A:11@N new true saveImage gb1_psi10.png` makes a separate plot (and
window) with only that dihedral.

The CSV file starts with lines beginning with `#` that say what was measured. The `kind` line
lists the kinds in the plot, with their units. Then comes one column per line of the plot,
named by its atoms (2 atoms = a distance, 3 = an angle, 4 = a dihedral), in the order the lines
were added:

```
# mdcif plot (ChimeraX-MDCIF 0.5.0)
# file: /path/to/examples/create/1_basic/gb1_meld_300K.cif
# model: 1 (Cluster 1 medoid (frame 142700, t = 285.402 ns))
# scope: cluster
# mode: 1
# amplitude: 3 sd
# frames: 30
# kind: distance (A), angle (deg), dihedral (deg)
# dihedrals unwrapped from frame 1: values can pass +/-180 (subtract or add 360 for ChimeraX's torsion, -180 to 180)
frame,/A:10@CA - /A:40@CA,/A:12@CA - /A:38@CA,/A:10@CA - /A:11@CA - /A:12@CA,/A:10@N - /A:10@CA - /A:10@C - /A:11@N
1,9.64629,11.1256,141.271,106.734
2,10.4915,11.8198,134.21,87.1693
...
```

In Python, `pandas.read_csv("gb1_mode1.csv", comment="#")` reads it.

Options (all optional):

| Option | Meaning | Default |
|---|---|---|
| `mode 2` | which motion | 1 (or the one on screen, see below) |
| `scope global` | use the global motions | cluster (or the one on screen) |
| `amplitude 2` | how far to swing, in standard deviations | 3 (or the one on screen) |
| `frames 20` | frames per back-and-forth cycle (at least 3) | 30 (or the one on screen) |
| `new true` | start a new plot (a new window) instead of adding to the last one; atoms on a model also get a new copy | false |
| `saveData file.csv` | save the numbers of the whole plot | |
| `saveImage file.png` | save the picture: `.png`, `.svg` or `.pdf` | |

Examples that were run: `mdcif plot distance #1.1/A:10@CA #1.1/A:40@CA mode 2` (a new copy and
window for motion 2) and `mdcif plot distance #1.2/A:10@CA #1.2/A:40@CA scope global amplitude 2
frames 20` (global motion 1 on model 2).

**Picking atoms with the mouse.** Choose **MDCIF → Analyze…** for an empty window (also in
**Tools → Structure Analysis → MDCIF Analyze**). When Analyze windows are already open, it
brings them to the front instead, with an empty one on top, else the newest. You can also use
one that `mdcif plot` opened. An empty Geometry tab says what to do, with the numbers of your
models filled in:

```
Type 2 atoms (e.g. 10CA 40CA) and click Add, or
show the atoms (cartoon hide #1.1; show #1.1@CA atoms),
select 2 in order (Ctrl-click, then Ctrl-Shift-click)
and click Add selected atoms
```

1. Make the atoms clickable: a click on the cartoon selects a whole residue. So hide the
   cartoon and show the atoms first, for example `cartoon hide #2; show #2@CA atoms` for the
   copy. If it is playing, click a point in the plot so the atoms hold still.
2. Pick the atoms in order: **Ctrl-click** the first atom, then **Ctrl-Shift-click** the
   others. This is ChimeraX's usual way to select. The window uses the order in which you
   picked them.
3. Choose Distance, Angle or Dihedral under **Measure**, then click **Add selected atoms**.
   Hold the pointer over that button for a reminder.

If the wrong number of atoms is selected, a red message appears in the window (and in the Log),
and nothing is added. If you clicked the cartoon, the message ends with the fix, for example
`... 12 are selected (used in picking order) - a click on the cartoon selects whole residues:
show the atoms first (cartoon hide #2; show #2@CA atoms)`. `cartoon #2; hide #2 atoms` brings the
cartoon back afterwards. In an empty window, atoms on a model (#1.1, #1.2) play that model with
the settings in the window's top row, and atoms on a copy use that copy. Typed atoms in an
empty window are looked up on the first mdcif model or copy on screen (with none shown, a red
message says so). You can also type the
command with `sel`, which uses the picking order: `mdcif plot dihedral sel`.

Good to know:

- Always give the model number. `:10@CA :40@CA` alone matches that atom in every open structure
  and is refused (`the atoms must be in one structure, not #1.1, #1.2 (give the model, e.g.
  #1.1/A:10@CA)`). Atoms in two structures (`#1.1/A:10@CA #1.2/A:40@CA`) are refused too.
- The same atoms in reverse order (`#2/A:40@CA #2/A:10@CA`) are the same measurement: the Log
  says `... is already plotted` and nothing is added. For angles and dihedrals, other orders
  change the value and give a new line.
- Atoms on a model (#1.1) are measured on a copy of that model that is already on screen, if
  there is one with the settings you ask for. It may be a copy a plot made, one you made with
  `mdcif animate`, or one from a session. Settings you leave out accept any copy, so without
  `mode` the copy on screen is measured whatever its mode; the Log line says which mode. Copies
  you hid are skipped, unless an Analyze window still shows them. If no copy fits, a new one is made.
  Atoms on a copy (#2) use its frames. If you ask for other settings (`mode 2`, …), a new copy
  is made from it.
- To see the distances on the structure as well, use ChimeraX's own `distance` command on the
  copy. Its labels follow the motion. This picture was taken after clicking frame 8 in the
  window:

  ```
  distance #2/A:10@CA #2/A:40@CA; distance #2/A:12@CA #2/A:38@CA
  distance style color black decimalPlaces 1; label height 1.5
  ```

  ![The copy at frame 8 with the two distances drawn](figures/plot_structure.png)

  `~distance` removes them again.
- Closing the copy (`close #2`) keeps the window and its numbers, and the window says the motion
  was closed. Save plot and Save data still work, but Play and Stop are off. Changing a setting
  or adding atoms plays the motion again.
- Closing a window (the × in its corner) leaves its copy playing. Plotting from the model again
  later uses that copy; it doesn't make a second one.
- Changing the motion in a window that measures a copy you made yourself stops and hides your
  copy instead of closing it.

## 9. The MDCIF menu: windows with sliders

Bundle 0.5.0 adds a menu called **MDCIF** to ChimeraX's menu bar, just before Help. Its three
entries open small windows with sliders, so you can do what the `mdcif porcupine`, `mdcif
animate` and `mdcif plot` commands do without typing. Hold the pointer over an entry to see what
it does:

![The MDCIF menu, open, with the pointer on Porcupine...](figures/mdcif_menu.png)

| Menu entry | Opens | Does what |
|---|---|---|
| **MDCIF → Porcupine…** | the MDCIF Porcupine window | arrows for one or more motions, with sliders |
| **MDCIF → Animate…** | the MDCIF Animate window | plays one motion, with sliders; saves a movie |
| **MDCIF → Analyze…** | the MDCIF Analyze window | the plots of `mdcif plot`, on its Geometry tab |

The same three windows are in **Tools → Structure Analysis**. Each menu entry writes its
command to the Log (for example `ui tool show "MDCIF Porcupine"`), and what you do in the windows
writes the matching `mdcif` or `coordset` command too. So the Log teaches you the commands, and
you can copy them into a script.

The windows float on top of ChimeraX's main window; drag them aside by their title bar. With
the XFCE window manager (tried on a virtual screen) they open over the middle of the 3D view, on
top of each other. A window opened before any mdcif file says so ("Open an mdcif file (File >
Open) ..."), with its buttons greyed out, and fills in as soon as you open one. Other `.cif`
files (without mdcif data) are not offered. The windows are not saved in sessions (see
[Sessions](#sessions)).

### Porcupine

![The MDCIF Porcupine window with motions 1-3 ticked, and their arrows on model 1](figures/window_porcupine.png)

The window opens on the first model of the file (#1.1) with motion 1 ticked, and draws its
arrows at once, in orange, as `mdcif porcupine #1.1` does (the same arrows, as model #1.1.1).

- **Structure**: the model, or a playing copy, to draw on. Files you open later are added to
  the list.
- **Scope**: cluster or global motions, as `scope` in `mdcif porcupine`. For a file without
  global motions, "global" is greyed out.
- **Modes**: tick one or more motions. Each line shows the motion's share of the variance and
  its size (one standard deviation), for example `1  26% variance  sd 6.12 Å` for model 1. Each
  ticked motion gets its own arrows in the colour of its button: motion 1 orange, motion 2
  blue, motion 3 green. Click the button for ChimeraX's colour chooser; the arrows change colour
  as you pick. (If you coloured the model blue, as in the tutorial, pick another colour for
  motion 2, or the arrows blend into the cartoon. The picture above uses a grey cartoon.)
- **Length** (0.5 to 10 sd), **Thickness** (0.05 to 0.6 Å) and **Min length** (0 to 3 Å) are
  the command's `scale`, `radius` and `minLength`. Drag a slider, use the arrow keys on it, or
  type a number in the box beside it and press Enter. The box doesn't take a number outside the
  range (typing 50 for Length leaves 5).
- **Live** (on at the start): the arrows follow the slider while you drag. They stay the same
  models (#1.1.1, #1.1.2, ...), so nothing piles up. With Live off, the sliders change nothing
  until you click **Draw** (the line at the bottom then starts with "Live is off").
- **Keep** leaves the arrows you see in place ("Kept #1.1.1, #1.1.2, #1.1.3; the next change
  draws new arrows."). The next change draws new ones next to them (#1.1.4, ...), for example to
  compare two thicknesses. **Clear** removes the window's arrows that were not kept.
- The line at the bottom says what was drawn, for example `#1.1.1 mode 1: 51 arrows (5 shorter
  than 0.5 Å not drawn)`. A motion with no arrow left at these settings (try Min length 3 with
  Length 0.5) is hidden and named there in red: `mode 1: no arrows to draw for cluster mode 1
  at 0.5 sd with minLength 3 A`.
- The Log gets one `mdcif porcupine` line per ticked motion about half a second after you stop
  (when you let go of the slider, press Enter, or stop clicking), not one for every step:

  ```
  mdcif porcupine #1.1 mode 1 scale 3 color #ff8c00 radius 0.15 minLength 0.5 scope cluster
  mdcif porcupine #1.1 mode 2 scale 3 color #2a78d6 radius 0.15 minLength 0.5 scope cluster
  mdcif porcupine #1.1 mode 3 scale 3 color #1baf7a radius 0.15 minLength 0.5 scope cluster
  ```

  Holding the slider still for half a second while you drag also counts as stopping, so a slow
  drag can write two lines.
- A hidden model has hidden arrows. After you play a model (Animate, or `mdcif animate`), the
  model is hidden and its copy is shown. Choosing the hidden model gives a grey note, for
  example `#1.1 is hidden, and so are its arrows; #3 is its animation on screen.`, with a
  **Draw on #3** button that moves the arrows to the copy.
- **Animate this mode** opens the Animate window on the same model (for a copy: the model it
  plays) and scope, with the lowest ticked motion.
- Closing the window (× in its corner) leaves its arrows. Opening it again starts afresh
  (first model, motion 1, the usual settings) and draws a new set of motion-1 arrows next to the
  ones already there.
- When the line at the bottom gets longer (several motions ticked, or a red message), the window
  grows to fit it; the motion rows stay where they are.

### Animate

![The MDCIF Animate window while #2 plays](figures/window_animate.png)

The window opens on the first model (#1.1), motion 1. Nothing moves until you click **Play**:
the status line says `Play (or a change) animates a copy of #1.1, as 'mdcif animate' does.`

- **Structure**, **Scope** and **Mode** choose the motion; its share of the variance is shown
  next to the mode.
- **Amplitude** (−10 to 10 sd): how far the model swings each way, as `amplitude` in `mdcif
  animate` (0 holds it still; a negative number swings the other way first). **Frames**: frames
  in one back-and-forth cycle (3 to 1000; type a number and press Enter). **Speed**: 1/1 is full
  speed, 1/2 shows each frame twice, and so on to 1/10 (ChimeraX's `coordset ... pauseFrames`).
- **Play** makes a playing copy the first time, exactly as `mdcif animate` does (the frames are
  the same), and the Log shows that command:

  ```
  mdcif animate #1.1 mode 1 amplitude 3 frames 30 scope cluster
  #2: cluster mode 1 of model 1, 26% variance, +/-3 sd ('coordset stop #2' to stop)
  ```

  The status line then reads `#2: cluster mode 1 of model 1, ±3 sd, 26% variance (playing)`,
  and the **Frame** slider follows the motion.
- After that, a change of motion, scope, amplitude or frames changes the same copy (#2 stays #2)
  while it keeps playing. About half a second after you stop changing, the Log says what the
  copy now plays, with the command that makes a copy like it:

  ```
  #2 now plays cluster mode 2 of model 1, 20% variance, +/-1.5 sd, 30 frames (changed in place; a new copy like it: mdcif animate #1.1 mode 2 amplitude 1.5 frames 30 scope cluster)
  ```

- A new **Speed** shows in the Log as the `coordset` command that plays at that speed, for
  example `coordset #2 1,20 loop 1000 pauseFrames 3` for 1/3 with 20 frames.
- Two cases make a new copy instead of changing #2. One is another structure. The other is a
  copy that a plot measures (see Analyze below): its numbers would no longer match, so the plot
  keeps the old copy, which is stopped and hidden, and the new copy (#3) plays.
- **Play** always starts at frame 1 (`coordset #2 1,30 loop 1000` in the Log). **Stop** stops it
  (`coordset stop #2`). Drag the **Frame** slider to stop on a frame: the status line then ends
  `(stopped at frame 7)`.
- **Save movie…** asks for a file name. The file types are MP4, WebM, QuickTime (`.mov`) and AVI;
  the suggested name is made from the file, model, scope and motion, for example
  `gb1_meld_300K_model1_cluster_mode2.mp4` in ChimeraX's current folder, and a name typed
  without an ending gets the chosen type's. It records one cycle at the current speed: 20 frames
  at speed 1/3 give a movie of 60 frames (2.4 s at 25 frames per second). The window is greyed
  out while it records ("Recording one cycle of #2 ..."), says `Movie saved to ...` afterwards,
  and the motion plays on if it was playing. The Log shows the commands:

  ```
  movie record
  coordset #2 1,20 pauseFrames 3
  wait 60
  movie encode /path/to/gb1_meld_300K_model1_cluster_mode2.mp4 framerate 25 quality good wait true
  ```

  A name ending in another type (`.gif`) gives a red message and records nothing.
- **Arrows for this mode** opens the Porcupine window on the copy with only this motion ticked.
  **Plot geometry…** opens the Analyze window for the copy: its plot if it has one, else an
  empty Geometry tab whose hint names the copy (`cartoon hide #2; show #2@CA atoms`). Type two
  atoms there (`10CA`, `40CA`) and click Add: they are measured on this copy, with no new copy.
- Closing the copy (`close #2`) is fine: the status line goes back to "Play (or a change)
  animates a copy of #1.1 ...", and the next Play makes a new one. Closing the window leaves the
  copy playing.

### Analyze

The Analyze window has tabs. Its first (and so far only) tab, **Geometry**, is the plot window of
[section 8](#8-plot-a-distance-angle-or-dihedral-along-a-motion-mdcif-plot) and works exactly as
described there; its title follows the plot (`MDCIF Analyze: distance on #2`). One Analyze
window shows one plot, as before.

**MDCIF → Analyze…** opens a new, empty window when none is open. When windows are open, it
brings them all to the front, with an empty one on top, else the newest. `mdcif plot` uses an
empty window if there is one.

## Sessions

Save your work as usual (`save mywork.cxs`, or File → Save). When you open the session again,
the motions come back too, also for animated copies, as long as the mdcif `.cif` file is still
where it was. If the file has moved, the `mdcif` commands say "its file … is gone": open the
`.cif` file again.

**The MDCIF windows (Porcupine, Animate, Analyze) are not saved in sessions.** `close session`
closes them, and opening a session brings none back: open them again from the MDCIF menu.
Animated copies are saved, and a copy remembers its motion (model, mode, scope, amplitude).
After you open the session again, type the plot command again, for example `mdcif plot distance
#2/A:10@CA #2/A:40@CA` on the copy, or the same atoms on the model (`#1.1/…`). Either way the
restored copy's frames are used and no new copy is made. In the new window you can change the
model or mode as usual. (The Animate window doesn't take over a restored copy: its Play makes a
new one.)

**Porcupine arrows come back as they were**, in their colours, whether drawn with `mdcif
porcupine` or the Porcupine window. (Before the 0.5.0 fixes of 2026-11-04 they came back empty
and grey.)

## Limitations

- Only text mmCIF (`.cif`) files can be read, not BinaryCIF or gzipped files.
- The MDCIF windows are not saved in sessions (see [Sessions](#sessions)).
- `toolshed uninstall ChimeraX-MDCIF` takes the MDCIF menu away and closes the MDCIF windows at
  once. A `.cif` file opened afterwards opens as plain mmCIF, without mdcif data.
- The MDCIF menu, its three windows and the plot window (the Geometry tab) were tested on Linux
  in ChimeraX's window on a virtual screen, with and without the XFCE window manager. The menu
  clicks, slider drags, typing, button presses and Ctrl-click picks were sent by a script as
  mouse and key events, not made with a real mouse and keyboard.
- Not tried yet: Windows (install, its own file dialog, dragging from Explorer), macOS, and the
  morph slider that ChimeraX shows on screen. File → Open and drag and drop were tested on Linux
  in ChimeraX's window on a virtual display. The dialog and the drop were driven by a script,
  not with a mouse.

## Making pictures without a screen (HiPerGator)

ChimeraX can draw pictures without a display (`--offscreen`), but it needs a software drawing
library, libOSMesa, that HiPerGator does not install. ParaView 6.0.1 on HiPerGator includes one,
so point ChimeraX at it (`chimerax` here is `usr/bin/chimerax` from step 1):

```bash
export PYTHONPATH=                  # keep other Python packages out of ChimeraX
export LD_LIBRARY_PATH=/apps/paraview/6.0.1/paraview-6.0.1.sbx/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64/lib/mesa
chimerax --nogui --offscreen --exit --cmd "open gb1_meld_300K.cif; mdcif porcupine #1.1; windowsize 600 450; view; save gb1.png width 600 height 450 supersample 3"
```

Without that `LD_LIBRARY_PATH`, the `mdcif` commands still work but `save` fails with "OpenGL
rendering is not available". Set `windowsize` to the shape of the picture you save, or the edges
can be cut off.

## ChimeraX with its window on HiPerGator

1. Go to HiPerGator's Open OnDemand page and start a **HiPerGator Desktop**.
2. In that desktop, open a terminal.
3. Run

   ```bash
   /blue/alberto.perezant/t.desilva/mdcif/scratch/chimerax/chimerax-gui.sh
   ```

ChimeraX opens with its window. The bundle is already installed for this HiPerGator account,
so File → Open the `.cif` file and type the `mdcif` commands at the bottom. The launcher keeps
other Python packages out of ChimeraX and supplies a library Qt needs that HiPerGator lacks.
We checked the launcher, File → Open, drag and drop, all four `mdcif` commands, playback and
saving pictures with the window on a private virtual screen. That is what the notebook does when
there is no screen. We have not tried the OnDemand desktop itself.
