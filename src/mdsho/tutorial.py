"""Helpers for the example notebooks (``examples/create/``): set-up, data and figures.

The tutorials call these so that their cells show the steps that matter (read, cluster, save,
read back) instead of pages of plotting code::

    from mdsho import tutorial
    tutorial.setup()                          # first, before numpy or MDAnalysis is imported
    DATA = tutorial.ensure_data("3gb1")       # the GB1 MELD run (downloaded if it is missing)
    tutorial.style()                          # the tutorials' figure style
    ...
    tutorial.landscape_3d(traj, clusters, reference="3GB1", save="fig2_pc_landscape_3d")

Each figure function returns a matplotlib ``Figure`` made without pyplot: as the last line of a
cell it is shown once (``fig = ...`` keeps it quiet), and ``save=`` also writes it to
``figures/`` as a PDF and a 600-dpi PNG. Most also take ``ax=``, to draw into a panel of a
figure of your own. Nothing here is needed to make or read an MDShO file.

Importing this module is cheap (standard library only), so ``setup()`` can still set the number
of threads before numpy loads; everything else is imported when a function first needs it.
"""

import hashlib
import os
import re
import shutil
import sys
import sysconfig
import tarfile
import tempfile
import time
import urllib.request
import warnings
from dataclasses import dataclass
from pathlib import Path

# ---------------------------------------------------------------------------- figure style

INK, INK_2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
NOISE, SHADOW = "#d9d8d3", "#b4b2ab"   # frames in no cluster; wall shadows of the 3D landscape
SINGLE, DOUBLE = 3.35, 7.0             # journal column widths, inches
EXTRA = ("#8e5bd6", "#b8860b")         # bar colours after the three of CLUSTER (7_remd)

STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "legend.fontsize": 6.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "mathtext.default": "regular",
    "axes.linewidth": 0.6, "axes.edgecolor": INK_2, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK_2, "ytick.color": INK_2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.0, "legend.frameon": False,
    "figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
}


def __getattr__(name):
    # CLUSTER is mdsho.plot.SERIES (cluster / model 1, 2, 3), looked up on first use: importing
    # mdsho.plot loads numpy, which must wait until setup() has set the number of threads
    if name == "CLUSTER":
        from .plot import SERIES

        return SERIES
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def model_color(model):
    """Colour of model (= cluster) ``model``, numbered from 1, in every figure.

    Models 1-3 get the three colours of ``CLUSTER`` (as in ``mdsho landscape`` and the viewers),
    models 4-5 the two of ``EXTRA`` (purple, gold: grey would look like noise or the medoid
    marker), later ones grey; 0, frames in no model (noise), gets ``NOISE``.
    """
    if model == 0:
        return NOISE
    return _series_color(model - 1)


def _series_color(i):
    # i-th colour of a series of bars or lines (0-based): CLUSTER, then EXTRA, then grey
    from .plot import OTHER, SERIES

    colors = [*SERIES, *EXTRA]
    return colors[i] if i < len(colors) else OTHER


# ---------------------------------------------------------------------------- set-up

def setup(threads=4, quiet=False):
    """Prepare the notebook's Python. Call it first, before numpy or MDAnalysis is imported.

    - Numerical libraries use ``threads`` threads (``OMP_NUM_THREADS``), unless that is already
      set. They read it once, when they load; on a shared login node more threads only slow
      everyone down.
    - Only this environment's packages are used: ``site-packages`` folders of another Python
      (put on ``PYTHONPATH`` by a module system, for example) are dropped from ``sys.path``,
      and ``!mdsho ...`` lines in a cell run this environment's ``mdsho`` command (first on
      ``PATH``, without ``PYTHONPATH``).
    - MDAnalysis's notices about future changes (DeprecationWarning, and its UserWarnings such
      as "no dt information") are hidden.

    Safe to call again. Prints one line (the mdsho version) unless ``quiet``.
    """
    os.environ.setdefault("OMP_NUM_THREADS", str(threads))
    sys.path[:] = [p for p in sys.path if "site-packages" not in p or p.startswith(sys.prefix)]
    os.environ.pop("PYTHONPATH", None)
    scripts = sysconfig.get_path("scripts")
    if scripts:
        rest = [p for p in os.environ.get("PATH", "").split(os.pathsep) if p and p != scripts]
        os.environ["PATH"] = os.pathsep.join([scripts, *rest])
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    warnings.filterwarnings("ignore", category=UserWarning, module="MDAnalysis")
    if not quiet:
        from . import __version__

        print(f"mdsho {__version__} (Python {sys.version.split()[0]}, "
              f"{os.environ['OMP_NUM_THREADS']} threads)")


# ---------------------------------------------------------------------------- data

# Where the archive of the tutorial data (scripts/make_tutorial_data.py) is published, and its
# SHA-256. Empty until it is published; the environment variables MDSHO_TUTORIAL_DATA_URL and
# MDSHO_TUTORIAL_DATA_SHA256 override them.
TUTORIAL_DATA_URL = ""
TUTORIAL_DATA_SHA256 = ""
ARCHIVE_NAME = "mdsho_tutorial_data.tar.gz"


@dataclass(frozen=True)
class Dataset:
    """One run folder of the tutorial data."""

    folder: str        # under examples/data (and in the archive)
    what: str          # plain description
    files: tuple       # every file of the folder, as the archive holds it


DATASETS = {
    "3gb1": Dataset(
        "3gb1/meld",
        "the GB1 MELD x Amber run (replica 1 at 300 K, 2.2 GB; tutorials 1-4 and 6)",
        ("3gb1.fasta", "3gb1.prmtop", "3gb1_HMR.prmtop", "HMR.in", "leap.in", "leap.log",
         "meld.groupfile", *(f"meld.mdin.{i:03d}" for i in range(1, 31)), "meld.mdinfo.001",
         "meld.mdout.001", "meld.nc.001", "meld_params.in", "rem.log", "rem_header.log",
         "restraints.disang", "restraints.indxf", "ss.dat")),
    "2f4k": Dataset(
        "2f4k/trem",
        "the villin T-REMD run with Amber (6 replicas, 250 ns each in two pieces, 255 MB; "
        "tutorial 7)",
        ("2f4k.prmtop", "README.txt", "rem.log", "remd.groupfile",
         *(f"remd.{kind}.{i:03d}" for kind in ("mdin", "mdout", "nc") for i in range(1, 7)),
         # the GPU continuation (scratch/villin_ext/make_tutorial_copy.py): frames every 100 ps
         "ext01.groupfile", "ext01.rem.log",
         *(f"ext01.{kind}.{i:03d}" for kind in ("mdin", "nc") for i in range(1, 7)),
         *(f"start.rst.{i:03d}" for i in (1, 2, 3, 6)), "start.rst7.004", "start.rst7.005")),
}


def _checkout_file(*parts):
    """``<checkout>/<parts>`` of the mdsho checkout the current folder is in, else of the one
    mdsho was installed from (``pip install -e``); None if neither has it."""
    cwd = Path.cwd()
    for base in (cwd, *cwd.parents, Path(__file__).resolve().parents[2]):
        path = base.joinpath(*parts)
        if path.exists():
            return path
    return None


def data_dir():
    """The folder that holds the tutorial data (the parent of ``3gb1/meld``, ``2f4k/trem``).

    ``$MDSHO_TUTORIAL_DATA_DIR`` if set; else ``examples/data`` of the mdsho checkout the
    current folder is in (the notebooks run in ``examples/create/N_name/``); else that of the
    checkout mdsho was installed from; else ``~/.cache/mdsho/tutorial_data``.
    """
    env = os.environ.get("MDSHO_TUTORIAL_DATA_DIR")
    if env:
        return Path(env).expanduser().resolve()
    cwd = Path.cwd().resolve()
    for base in (cwd, *cwd.parents):
        if (base / "examples" / "create").is_dir() or (base / "examples" / "data").is_dir():
            return base / "examples" / "data"
    repo = Path(__file__).resolve().parents[2]
    if (repo / "examples").is_dir():
        return repo / "examples" / "data"
    cache = os.environ.get("MDSHO_CACHE") or Path.home() / ".cache" / "mdsho"
    return Path(cache) / "tutorial_data"


def _short(path):
    # path relative to the current folder when that is short (../../data/3gb1/meld from a
    # notebook), so that printed paths don't show where the checkout is; else absolute
    try:
        rel = Path(os.path.relpath(path))
    except ValueError:                             # another drive (Windows)
        return Path(path)
    return rel if rel.parts.count("..") <= 3 else Path(path)


def _missing(folder, files):
    return [f for f in files if not (folder / f).is_file()]


def ensure_data(name, *, url=None, sha256=None, quiet=False):
    """The folder of tutorial dataset ``name`` ("3gb1" or "2f4k"), downloaded if needed.

    If every file of the dataset is there (see :data:`DATASETS`), the folder is returned at
    once. Otherwise the tutorial archive is downloaded from ``url`` (default
    ``$MDSHO_TUTORIAL_DATA_URL``, else :data:`TUTORIAL_DATA_URL`), checked against ``sha256``
    (same defaults; required) and unpacked: files already there are kept, missing ones are
    added, for every dataset in the archive. Without an address it raises FileNotFoundError
    naming the folder and the files to put there. The folder is in :func:`data_dir`; the path
    returned is relative to the current folder when that is short (``../../data/3gb1/meld``).
    """
    key = str(name).lower()
    if key not in DATASETS:
        raise ValueError(f"no tutorial dataset {name!r}; there are {', '.join(DATASETS)}")
    ds = DATASETS[key]
    root = data_dir()
    folder = root / ds.folder
    missing = _missing(folder, ds.files)
    if not missing:
        return _short(folder)
    url = url or os.environ.get("MDSHO_TUTORIAL_DATA_URL") or TUTORIAL_DATA_URL
    sha256 = sha256 or os.environ.get("MDSHO_TUTORIAL_DATA_SHA256") or TUTORIAL_DATA_SHA256
    if not url:
        shown = ", ".join(missing[:8]) + (f" and {len(missing) - 8} more" if len(missing) > 8
                                          else "")
        raise FileNotFoundError(
            f"The tutorial data {key!r} ({ds.what}) is not complete in {folder}: missing "
            f"{shown}. Put the run's files in that folder (the full list is "
            f"mdsho.tutorial.DATASETS[{key!r}].files), or set MDSHO_TUTORIAL_DATA_URL and "
            f"MDSHO_TUTORIAL_DATA_SHA256 to the address and checksum of the tutorial archive "
            f"({ARCHIVE_NAME}), and ensure_data downloads and unpacks it.")
    if not sha256:
        raise ValueError(f"no SHA-256 checksum for {url}: set MDSHO_TUTORIAL_DATA_SHA256 (the "
                         f"archive's {ARCHIVE_NAME}.sha256), so a damaged download is noticed")
    if not hasattr(tarfile, "data_filter"):
        raise RuntimeError("unpacking the tutorial data safely needs Python 3.10.12, 3.11.4 "
                           "or later (tarfile's data filter)")
    root.mkdir(parents=True, exist_ok=True)
    fd, part = tempfile.mkstemp(dir=root, prefix=".mdsho_tutorial_data.", suffix=".part")
    os.close(fd)
    try:
        _download(url, Path(part), sha256, quiet)
        added = _unpack(Path(part), root, url)
    finally:
        Path(part).unlink(missing_ok=True)
    missing = _missing(folder, ds.files)
    if missing:
        raise FileNotFoundError(f"the archive from {url} lacks {', '.join(missing)} of {key!r}")
    if not quiet:
        print(f"unpacked {added} files into {_short(root)}")
    return _short(folder)


def _download(url, path, sha256, quiet):
    """Download ``url`` to ``path`` with a progress line; raise if its SHA-256 differs."""
    digest = hashlib.sha256()
    name = url.rstrip("/").rsplit("/", 1)[-1] or ARCHIVE_NAME
    done, shown = 0, 0.0
    with urllib.request.urlopen(url, timeout=60) as response, open(path, "wb") as out:
        total = int(response.headers.get("Content-Length") or 0)
        while chunk := response.read(1 << 20):
            out.write(chunk)
            digest.update(chunk)
            done += len(chunk)
            if not quiet and time.monotonic() - shown > 1:
                shown = time.monotonic()
                of = f" of {total / 1e6:,.0f} MB ({100 * done / total:.0f}%)" if total else " MB"
                print(f"\rdownloading {name}: {done / 1e6:,.0f}{of}", end="", flush=True)
    if not quiet:
        print(f"\rdownloading {name}: {done / 1e6:,.0f} MB, done" + " " * 20)
    if digest.hexdigest() != sha256.strip().lower():
        raise ValueError(f"the file downloaded from {url} does not have the expected SHA-256 "
                         f"checksum (damaged, or not the tutorial archive); nothing was unpacked")


def _unpack(archive, root, url):
    """Unpack the archive next to ``root``'s datasets; move in the files that are missing."""
    tmp = Path(tempfile.mkdtemp(dir=root, prefix=".mdsho_tutorial_data."))
    added = 0
    try:
        with tarfile.open(archive, "r:*") as tar:
            try:
                tar.extractall(tmp, filter="data")     # no absolute paths, '..', links out
            except tarfile.FilterError as e:
                raise ValueError(f"unsafe tutorial archive from {url}, nothing unpacked: "
                                 f"{e}") from e
        for ds in DATASETS.values():
            src = tmp / ds.folder
            if not src.is_dir():
                continue
            for f in sorted(src.rglob("*")):
                target = root / ds.folder / f.relative_to(src)
                if f.is_file() and not target.exists():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    os.replace(f, target)
                    added += 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return added


# ---------------------------------------------------------------------------- figures

def style():
    """Apply the tutorials' figure style (fonts, sizes, colours) to all later figures."""
    import matplotlib

    matplotlib.rcParams.update(STYLE)
    _notebook_figures()


_SHOWN = []   # the IPython shell whose display of Figures was set up


def _notebook_figures():
    # In a notebook, a Figure returned as a cell's last value is shown once as a PNG: IPython's
    # PNG display is registered for Figure here (importing pyplot no longer does it before a
    # backend loads). The figures here are made without pyplot, so pyplot never shows them too.
    if "IPython" not in sys.modules:
        return
    try:
        from IPython import get_ipython
        from IPython.core.pylabtools import select_figure_formats

        ip = get_ipython()
        if ip is not None and getattr(ip, "kernel", None) is not None and ip not in _SHOWN:
            select_figure_formats(ip, {"png"})
            _SHOWN.append(ip)
    except Exception:
        pass


def _figure(width, height):
    from matplotlib.figure import Figure

    _notebook_figures()
    return Figure(figsize=(width, height))


def panel(ax, letter, x=-0.1, y=1.02):
    """Bold panel letter (``"a"``, ``"b"``, ...) at the top left of ``ax``."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def save(fig, name, folder="figures"):
    """Save ``fig`` as ``<folder>/<name>.pdf`` (vector, for a manuscript) and ``.png``
    (600 dpi, for slides); returns the two paths."""
    return _save(fig, name, folder)


def _save(fig, name, folder="figures"):
    # save() under another name, for the functions whose save= argument hides it
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    paths = (folder / f"{name}.pdf", folder / f"{name}.png")
    for path in paths:
        fig.savefig(path, dpi=600, bbox_inches="tight", pad_inches=0.02)
    return paths


def _show_png(path, width):
    # show a PNG in the notebook (nothing outside one)
    if "IPython" not in sys.modules:
        return
    from IPython import get_ipython

    if get_ipython() is not None:
        from IPython.display import Image, display

        display(Image(str(path), width=width))


# ---------------------------------------------------------------------------- PDB entries

@dataclass
class Entry:
    """A PDB entry (or mmCIF file) to compare with: its CA atoms in every model.

    ``ca`` is ``(n_models, n_residues, 3)`` in Å, the amino acids of each model in file order
    (first alternate location); ``structure`` is the entry as a ``gemmi.Structure`` without
    hydrogens (``structure.helices`` and ``structure.sheets`` hold its secondary structure).
    """

    label: str            # "PDB 3GB1" (or the file name)
    title: str
    method: str | None    # _exptl.method, e.g. "SOLUTION NMR"
    path: Path            # the mmCIF file (downloaded once to ~/.cache/mdsho/pdb)
    structure: object     # gemmi.Structure, hydrogens removed
    ca: object            # (n_models, n_residues, 3) CA coordinates, angstrom
    residues: list        # (chain, residue number, residue name) of each CA

    @property
    def id(self):
        """The PDB ID ("3GB1"), or the file name."""
        return self.label.split()[-1]

    @property
    def n_models(self):
        return len(self.ca)

    @property
    def kind(self):
        """"NMR", "X-ray", "EM", or "" (from the experimental method)."""
        m = (self.method or "").upper()
        return ("NMR" if "NMR" in m else "X-ray" if "X-RAY" in m else
                "EM" if "MICROSCOPY" in m else "")

    def __str__(self):
        title = self.title.lower() if self.title.isupper() else self.title
        models = f"{self.n_models} model{'s' if self.n_models != 1 else ''}"
        return (f"{self.label}: {title} ({self.method or 'method unknown'}), {models}, "
                f"{self.ca.shape[1]} residues")

    def secondary_structure(self):
        """``[(name, first residue, last residue), ...]``: helices "α", strands "β1", "β2", ...
        (numbered along the chain), from the entry's own annotation."""
        return _secondary_structure(self.structure)


def _secondary_structure(st):
    # helices and strands of a gemmi.Structure, by author residue number
    out = [("α", h.start.res_id.seqid.num, h.end.res_id.seqid.num) for h in st.helices]
    strands = sorted((s.start.res_id.seqid.num, s.end.res_id.seqid.num)
                     for sheet in st.sheets for s in sheet.strands)
    return out + [(f"β{i + 1}", a, b) for i, (a, b) in enumerate(strands)]


def load_entry(ref):
    """Read a PDB entry (an ID such as ``"3GB1"``, downloaded once, or an mmCIF file).

    Returns an :class:`Entry`; ``print(entry)`` gives a one-line summary.
    """
    import gemmi
    import numpy as np

    from .reference import load_reference

    reference = load_reference(ref)
    st = gemmi.read_structure(str(reference.path))
    st.remove_hydrogens()
    ca, residues = [], None
    for model in st:
        xyz, res_ids = [], []
        for chain in model:
            for res in chain:
                info = gemmi.find_tabulated_residue(res.name)
                atom = res.find_atom("CA", "*")
                if atom is not None and info is not None and info.is_amino_acid():
                    xyz.append(atom.pos.tolist())
                    res_ids.append((chain.name, res.seqid.num, res.name))
        if residues is None:
            residues = res_ids
        elif res_ids != residues:
            raise ValueError(f"{reference.label}: its models hold different residues")
        ca.append(xyz)
    if not residues:
        raise ValueError(f"{reference.label} has no amino acids with a CA atom")
    return Entry(label=reference.label, title=reference.system.title or "",
                 method=reference.method, path=reference.path, structure=st,
                 ca=np.array(ca, dtype=float), residues=residues)


def place_on_pcs(coords, modes):
    """Positions of structures on the PCs of a run, in Å (as the run's frames are placed).

    Each structure is superposed on the run's average structure; its difference from it,
    times each PC's eigenvector, gives its coordinates. ``coords``: an :class:`Entry` (its CA
    atoms) or an ``(n, N, 3)`` / ``(N, 3)`` array, with the run's analysis atoms in the same
    order. ``modes``: the run (a ``Trajectory`` or the ``MdshoData`` of its file) or its global
    ``ModeSet``. Returns ``(n, n_pcs)``, or ``(n_pcs,)`` for one structure.
    """
    import numpy as np

    from .modes import project
    from .trajectory import superpose

    g = getattr(modes, "global_modes", modes)
    x = np.asarray(coords.ca if isinstance(coords, Entry) else coords, dtype=float)
    one = x.ndim == 2
    x = x[None] if one else x
    if x.shape[1:] != g.origin.shape:
        raise ValueError(f"the structures have {x.shape[1]} atoms, the run's PCs "
                         f"{len(g.origin)}: give the run's analysis atoms, in its order")
    p = project(superpose(x, g.origin)[0], g)
    return p[0] if one else p


# ---------------------------------------------------------------------------- folding movie

def folding_movie(universe, reference=None, *, start=0, stop=10_000, step=125, zoom=2.5,
                  interval=100, width=640, height=400, quiet=False):
    """py3Dmol movie of a run's frames ``start:stop:step``: the backbone as a cartoon.

    Coloured from the N-terminus (blue) to the C-terminus (red); every frame is superposed
    (by its CA atoms) on ``reference``: an :class:`Entry` or PDB ID (its first model), or an
    ``(n_CA, 3)`` array; default the last frame shown. ``universe``: an MDAnalysis Universe or
    ``(topology, trajectory)``. ``zoom`` > 1 zooms in (the first frames of a folding run are
    stretched out, so the view would otherwise fit them). Returns the ``py3Dmol.view``: call
    ``.show()``. Prints the frames' time span unless ``quiet``.
    """
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.colors import to_hex

    from .trajectory import load_universe, read_frames, superpose
    from .view import Atom, _py3dmol, pdb_text

    u = load_universe(*universe) if isinstance(universe, (tuple, list)) else universe
    sel = "name N CA C O"
    backbone = u.select_atoms(sel)
    xyz, frames, times = read_frames(u, sel, start=start, stop=stop, step=step)
    on_ca = backbone.names == "CA"
    if reference is None:
        target = xyz[-1, on_ca]
    else:
        if isinstance(reference, (str, Path)):
            reference = load_entry(reference)
        target = np.asarray(reference.ca[0] if isinstance(reference, Entry) else reference,
                            dtype=float)
        if target.shape != (int(on_ca.sum()), 3):
            raise ValueError(f"reference has {len(target)} CA atoms, the run {on_ca.sum()}")
    _, rot, centre, ref_centre = superpose(xyz[:, on_ca], target)
    xyz = (xyz - centre[:, None]) @ rot + ref_centre         # the CA fit, on the whole backbone
    atoms = [Atom(a.name, a.resname, "A", int(a.resid), a.name[0]) for a in backbone]
    movie = "".join(pdb_text(atoms, x, model=k + 1) for k, x in enumerate(xyz))
    resids = backbone.residues.resids
    turbo = colormaps["turbo"]
    rainbow = {int(r): to_hex(turbo(x))                       # N-terminus blue -> C red
               for r, x in zip(resids, np.linspace(0.1, 0.9, len(resids)), strict=True)}
    view = _py3dmol().view(width=width, height=height)
    view.addModelsAsFrames(movie, "pdb")
    view.setStyle({"cartoon": {"colorscheme": {"prop": "resi", "map": rainbow}}})
    view.animate({"loop": "forward", "interval": interval})
    view.zoomTo()
    view.zoom(zoom)
    if not quiet:
        if len(times) > 1 and np.all(np.isfinite(times)):
            print(f"{len(times)} frames from {times[0] / 1000:.1f} to {times[-1] / 1000:.1f} "
                  f"ns, one every {(times[1] - times[0]) / 1000:g} ns")
        else:
            print(f"{len(frames)} frames: {frames[0]} to {frames[-1]}, every {step}")
    return view


# ---------------------------------------------------------------------------- 3D landscape

@dataclass
class _Points:
    """One run's frames on PCs 1-3, from memory or from a file."""

    coords: object        # (n, 3)
    model: object         # (n,) model (cluster) of each frame, 1-based; 0 = none
    medoids: dict         # model -> (3,) position of its medoid
    variance: object      # (3,) share of the motion on PCs 1-3
    weights: object       # (n,) frame weights (reweighted runs) or None
    shares: dict          # model (0 = none) -> share of the frames (of the weight)
    word: str             # "Cluster" (in memory) or "Model" (from a file)
    none: str             # legend name of model 0
    run: object           # the Trajectory, or the MdshoData
    name: str             # the file's name, or ""


def _points(source, clusters=None):
    import numpy as np

    from .plot import model_projections
    from .reader import MdshoData, read_mdsho

    if hasattr(source, "projections") and hasattr(source, "global_modes"):   # a Trajectory
        if clusters is None:
            raise ValueError("give the clusters too: landscape_3d(traj, clusters)")
        P = np.asarray(source.projections)[:, :3]
        labels = np.asarray(clusters.labels)
        model = np.where(labels >= 0, labels + 1, 0)
        w = source.weights
        medoids = {c + 1: P[f] for c, f in enumerate(clusters.representatives)}
        shares = {m: float(w[model == m].sum() if w is not None else np.mean(model == m))
                  for m in [0, *medoids]}
        return _Points(P, model, medoids, source.global_modes.variance_fraction[:3], w, shares,
                       "Cluster", "Noise", source, "")
    data = source if isinstance(source, MdshoData) else read_mdsho(source)
    name = "" if isinstance(source, MdshoData) else Path(source).name
    p, g = data.projection, data.global_modes
    if p is None or g is None:
        raise ValueError(f"{name or 'the file'} has no frames on the global PCs "
                         "(_mdsho_projection)")
    model, w = p["model_id"], p.get("weight")
    medoids = {m: np.asarray(x)[:3] for m, x in model_projections(data).items()}
    return _Points(p["coords"][:, :3], model, medoids, g.variance_fraction[:3], w,
                   _file_shares(data, model, w, medoids), "Model", "No model", data, name)


def _file_shares(data, model, w, medoids):
    # each model's share of the run: the weighted populations of a reweighted file, else the
    # ensemble sizes over the analysed frames (exact, unlike the stored frames' shares)
    import numpy as np

    out = {}
    if w is not None and data.populations:
        out = {m: float(pop) for m, (pop, _) in data.populations.items()}
    elif w is None and data.global_modes.n_frames:
        for ens in data.system.ensembles:
            if ens.model_group and ens.num_models:
                out[int(ens.model_group[0]._id)] = ens.num_models / data.global_modes.n_frames
    if set(out) != set(medoids):                   # fall back on the stored frames
        ww = np.ones(len(model)) if w is None else np.asarray(w, dtype=float)
        out = {m: float(ww[model == m].sum() / ww.sum()) for m in medoids}
    out[0] = max(0.0, 1.0 - sum(out.values()))
    return out


def _reference_points(pts, reference, label):
    """``(label, (k, 3) positions)`` of a reference on the PCs of ``pts``, or (None, None)."""
    import numpy as np

    from .plot import reference_projections

    if reference is None:
        return None, None
    if not isinstance(reference, (str, Path, Entry)):             # positions given directly
        return label or "reference", np.asarray(reference, dtype=float).reshape(-1, 3)[:, :3]
    entry = reference if isinstance(reference, Entry) else load_entry(reference)
    if pts.word == "Cluster":                                    # in memory: same CA atoms
        try:
            xyz = place_on_pcs(entry, pts.run)
        except ValueError as e:
            raise ValueError(f"{entry.label}: {e}; place it from the saved file instead "
                             "(landscape_3d('file.cif', reference=...)), which matches atoms "
                             "by residue and name") from e
    else:
        xyz = reference_projections(pts.run, entry.path)[1]
    if label is None:
        kind = f"{entry.kind} " if entry.kind else ""
        label = (f"{entry.id} {kind}models ({len(xyz)})" if len(xyz) > 1
                 else f"{entry.label} ({entry.kind})" if entry.kind else entry.label)
    return label, np.asarray(xyz)[:, :3]


def _share_text(x):
    return "<0.1%" if 0 < x < 0.0005 else f"{100 * x:.1f}%"


def _landscape_handles(pts, ref_label):
    from matplotlib.lines import Line2D

    def dot(color, label, marker="o", ms=4, **kw):
        return Line2D([], [], ls="", marker=marker, ms=ms, color=color, label=label, **kw)

    handles = [dot(model_color(m), f"{pts.word} {m} ({_share_text(pts.shares.get(m, 0))})")
               for m in sorted(pts.medoids)]
    if (pts.model == 0).any():
        handles.append(dot(NOISE, f"{pts.none} ({_share_text(pts.shares.get(0, 0))})"))
    handles.append(dot(INK_2, "Cluster medoid = deposited model", ms=5, mec="white", mew=1))
    if ref_label:
        handles.append(dot(INK, ref_label, marker="x", mew=0.7))
    return handles


def _draw_landscape(ax, pts, show, ref_xyz, elev, azim, shadows):
    """Cell 15 of 1_basic: frames on PC1-3 at the same Å scale on all axes, coloured by
    model, shadows on the walls, the reference as x, the medoids as large dots (M1, M2...)."""
    import numpy as np
    from matplotlib.ticker import MaxNLocator

    P = pts.coords
    sel = np.ones(len(P), bool) if show is None else pts.model == show
    if not sel.any():
        raise ValueError(f"no frames in {pts.word.lower()} {show}")
    Q = P[sel]
    lo, hi = Q.min(axis=0), Q.max(axis=0)
    span = np.maximum(hi - lo, 1e-3)
    lo, hi = lo - 0.04 * span, hi + 0.04 * span
    ax.computed_zorder = False                 # draw in call order: clouds, reference, medoids
    ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]))
    ax.set_box_aspect(hi - lo)                 # the same length per Å on all three axes
    if shadows:
        shadow = {"s": 0.5, "color": SHADOW, "alpha": 0.035, "lw": 0, "rasterized": True,
                  "depthshade": False}
        ax.scatter(Q[:, 0], Q[:, 1], np.full(len(Q), lo[2]), **shadow)
        ax.scatter(Q[:, 0], np.full(len(Q), hi[1]), Q[:, 2], **shadow)
        ax.scatter(np.full(len(Q), lo[0]), Q[:, 1], Q[:, 2], **shadow)
    w = None if pts.weights is None else np.asarray(pts.weights, dtype=float)
    # many frames: fainter dots; reweighted: dot area grows with the frame's weight
    alpha = 0.6 if w is not None else float(np.clip(1500 / len(Q), 0.15, 0.6))
    models = sorted(set(np.unique(pts.model).tolist()) | set(pts.medoids))
    for m in [0, *sorted(set(models) - {0}, reverse=True)]:      # noise first, model 1 on top
        k = sel & (pts.model == m)
        if k.any():
            size = 1 + 25 * w[k] / w.max() if w is not None else 0.8
            ax.scatter(*P[k].T, s=size, color=model_color(m), alpha=alpha, lw=0,
                       rasterized=True, depthshade=False)
    if ref_xyz is not None and len(ref_xyz):
        inside = np.all((ref_xyz >= lo) & (ref_xyz <= hi), axis=1)
        ax.scatter(*ref_xyz[inside].T, s=9, marker="x", color=INK, lw=0.6, depthshade=False)
    for m, xyz in sorted(pts.medoids.items()):
        if show is None or m == show:
            ax.scatter(*xyz, s=34, color=model_color(m), edgecolors="white", linewidths=1.2,
                       depthshade=False)
            ax.text(*(xyz + np.array([0, 0, 0.06 * (hi[2] - lo[2])])), f"M{m}", fontsize=6.5,
                    fontweight="bold", ha="center")
    for i, axis in enumerate((ax.xaxis, ax.yaxis, ax.zaxis)):
        axis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))
        axis.set_pane_color((1, 1, 1, 0))
        axis.line.set_color(AXIS)
        axis.line.set_linewidth(0.6)
        axis.set_label_text(f"PC{i + 1}, {100 * pts.variance[i]:.0f}% var. (Å)")
    ax.xaxis.labelpad = ax.yaxis.labelpad = -4
    ax.zaxis.labelpad = -5
    ax.tick_params(labelsize=6, pad=0)
    ax.patch.set_alpha(0)                      # keeps the neighbouring panel's labels visible
    ax.view_init(elev=elev, azim=azim)


def _check_3d(ax):
    if not hasattr(ax, "zaxis"):
        raise ValueError("ax must be a 3D axes: fig.add_subplot(..., projection='3d')")


def landscape_3d(source, clusters=None, *, panels=None, titles=None, reference=None,
                 reference_label=None, elev=22, azim=-60, shadows=True, legend=True, ax=None,
                 size=None, save=None):
    """The conformational landscape: every frame on PCs 1-3, coloured by cluster (model).

    Large dots are the medoids (M1, M2, ...: the frames saved as models), ``x`` the models of
    a reference entry; grey shadows on the walls show the cloud from each side, and the three
    axes have the same length per Å. Reweighted frames are drawn with a dot area that grows
    with their weight.

    ``source``: the run in memory (``traj`` with ``clusters``), an MDShO file (path or
    ``MdshoData``: the frames stored in ``_mdsho_projection``), or a list of files (one panel
    each, side by side). ``panels``: for one source, what each panel shows: ``None`` = all
    frames, a number = only that cluster's frames (the axes zoom in on them); e.g.
    ``panels=[None, 1]``. ``titles``: one text per panel. ``reference``: a PDB ID, file or
    :class:`Entry` (placed with the run's own PCs; in memory its CA atoms must be the run's
    analysis atoms), or ``(k, 3)`` positions with ``reference_label``. ``elev``/``azim``: the
    viewing angle (degrees). ``legend``: True (under the panels), False, or a dict of
    ``fig.legend`` arguments. ``ax``: a 3D axes to draw one panel into (its legend goes under
    it). ``size``: ``(width, height)`` in inches. ``save``: a name for :func:`save`.
    """
    import numpy as np

    sources = list(source) if isinstance(source, (list, tuple)) else [source]
    if len(sources) > 1 and panels is not None:
        raise ValueError("panels= is for one source; with several files each gets one panel")
    pts = [_points(s, clusters) for s in sources]
    refs = [_reference_points(p, reference, reference_label) for p in pts]
    if len(sources) > 1:
        specs = [(i, None) for i in range(len(sources))]
        default_titles = [p.name or None for p in pts]
    else:
        specs = [(0, show) for show in (panels if panels is not None else [None])]
        word = pts[0].word.lower()
        default_titles = ([None] if len(specs) == 1 else
                          ["all frames" if s is None else f"{word} {s}" for _, s in specs])
    titles = list(titles) if titles is not None else default_titles
    if len(titles) != len(specs):
        raise ValueError(f"{len(specs)} panels but {len(titles)} titles")
    elevs = list(np.broadcast_to(elev, len(specs)))
    azims = list(np.broadcast_to(azim, len(specs)))

    def legend_under(target, k, y=0.0):
        handles = _landscape_handles(pts[k], refs[k][0])
        target.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, y),
                      ncol=2, handletextpad=0.3, columnspacing=1.2, labelspacing=0.5)

    if ax is not None:
        _check_3d(ax)
        if len(specs) > 1:
            raise ValueError("ax= draws one panel: give one source and at most one panel")
        k, show = specs[0]
        _draw_landscape(ax, pts[k], show, refs[k][1], elevs[0], azims[0], shadows)
        if titles[0]:
            ax.text2D(0.0, 0.95, titles[0], transform=ax.transAxes, color=INK_2)
        if legend:
            legend_under(ax, k, y=-0.07)          # a panel's PC1 label reaches below its box
        fig = ax.figure
    else:
        n = len(specs)
        fig = _figure(*(size or ((DOUBLE, 3.3) if n > 1 else (3.5, 3.4))))
        axes = [fig.add_subplot(1, n, i + 1, projection="3d") for i in range(n)]
        for i, (a, (k, show)) in enumerate(zip(axes, specs, strict=True)):
            _draw_landscape(a, pts[k], show, refs[k][1], elevs[i], azims[i], shadows)
            if n > 1:
                a.text2D(0.0, 0.95, "abcdefghij"[i], transform=a.transAxes, fontsize=9,
                         fontweight="bold")
            if titles[i]:
                a.text2D(0.08 if n > 1 else 0.0, 0.95, titles[i], transform=a.transAxes,
                         color=INK_2)
        fig.subplots_adjust(left=0.0, right=0.97, bottom=0.04, top=1.0, wspace=0.12)
        if legend and len(sources) > 1:            # different models in each panel
            for a, (k, _) in zip(axes, specs, strict=True):
                legend_under(a, k)
        elif legend:
            handles = _landscape_handles(pts[0], refs[0][0])
            # under the panels: with several, their PC1 labels reach the bottom of the figure
            kw = {"loc": "upper center", "bbox_to_anchor": (0.5, 0.12 if n == 1 else -0.08),
                  "ncol": min(len(handles), 4 if n > 1 else 2), "handletextpad": 0.3,
                  "columnspacing": 1.2, "labelspacing": 0.5}
            fig.legend(handles=handles, **(kw | (legend if isinstance(legend, dict) else {})))
    if save:
        _save(fig, save)
    return fig


# ---------------------------------------------------------------------------- the file

_BLOCKS = {}


def _block(path):
    # the file's mmCIF block, read once per version of the file
    import gemmi

    if isinstance(path, gemmi.cif.Block):
        return path
    path = Path(path)
    if path.suffix.lower() == ".bcif":
        raise ValueError(f"{path.name}: rows() and show() read text mmCIF (.cif), not BinaryCIF")
    stat = path.stat()
    key = (str(path.resolve()), stat.st_mtime_ns, stat.st_size)
    if key not in _BLOCKS:
        _BLOCKS.clear()
        _BLOCKS[key] = gemmi.cif.read(str(path)).sole_block()
    return _BLOCKS[key]


def rows(path, category):
    """The rows of one mmCIF category of a file, as dicts of strings (``?`` and ``.``: None).

    ``rows("gb1.cif", "mdsho_simulation")[0]["temperature"]`` -> ``"300"``.
    """
    import gemmi

    table = _block(path).find_mmcif_category(f"_{category.lstrip('_')}.")
    tags = [t.split(".", 1)[1] for t in table.tags]
    return [{t: (None if gemmi.cif.is_null(v) else gemmi.cif.as_string(v))
             for t, v in zip(tags, row, strict=True)} for row in table]


def show(path, category, n_rows=None, cap=16):
    """Print one mmCIF category of a file as a table, one column per item.

    ``n_rows``: print only the first rows; ``cap``: longest value shown (characters).
    """
    category = category.lstrip("_")
    rs = rows(path, category)
    print(f"_{category}: {len(rs)} rows")
    if not rs:
        return
    cols = list(rs[0])
    shown = rs[:n_rows]
    width = {c: min(cap, max(len(c), *(len(str(r[c])) for r in shown))) for c in cols}
    print("  ".join(f"{c[:width[c]]:>{width[c]}s}" for c in cols))
    for r in shown:
        print("  ".join(f"{str(r[c])[:width[c]]:>{width[c]}s}" for c in cols))
    if len(shown) < len(rs):
        print("...")


def _data(source):
    from .reader import MdshoData, read_mdsho

    return source if isinstance(source, MdshoData) else read_mdsho(source)


def print_clusters(traj, clusters):
    """Print the clustering: its details, then per cluster its frames, share, medoid and
    precision (mean RMSD of its frames to the medoid), then the noise."""
    print(clusters.details)
    weighted = clusters.weighted
    for c, f in enumerate(clusters.representatives):
        share = (clusters.weighted_population[c] if weighted
                 else clusters.populations[c] / traj.n_frames)
        print(f"cluster {c + 1}: {clusters.populations[c]:6d} frames ({100 * share:4.1f}%"
              f"{' of the weight' if weighted else ''}), medoid {traj.frame_label(f)}, "
              f"precision {clusters.precision[c]:.2f} Å")
    print(f"noise: {100 * clusters.noise_fraction:.1f}% of "
          f"{'the weight' if weighted else 'frames'}")


def print_modes(source):
    """Print one line per mode set of a file: the size of each mode (σ, the standard
    deviation of the motion along it, Å) and the share of the motion the stored modes hold."""
    import numpy as np

    data = _data(source)
    for sid, info in sorted(data.mode_set_info.items()):
        glob = info["scope"] == "global"
        ms = data.global_modes if glob else data.mode_sets.get(info["model_id"])
        if ms is None:
            continue
        who = "whole run" if glob else f"model {info['model_id']}"
        sizes = ", ".join(f"{x:4.1f}" for x in np.sqrt(ms.cartesian_variance))
        print(f"set {sid} ({who}): size of modes 1-{ms.n_modes} = {sizes} Å; together "
              f"{100 * np.nansum(ms.variance_fraction):.0f}% of its motion")


def mode_profile(source, structure=None, n_modes=3, *, size=(4.6, 3.4), save=None):
    """How far each residue moves along the first ``n_modes`` modes of every model.

    One panel per mode, one line per model: the mode atom's displacement at one standard
    deviation (σ times its share of the unit vector, Å), over the secondary structure of
    ``structure`` (an :class:`Entry`, a PDB ID, a ``gemmi.Structure``; None: no shading).
    The top right of each panel gives the mode's share of each state's motion. ``source``:
    an MDShO file or its ``MdshoData`` (one chain; residues by author number).
    """
    import numpy as np
    from matplotlib.lines import Line2D

    data = _data(source)
    if isinstance(structure, (str, Path)):
        structure = load_entry(structure)
    if isinstance(structure, Entry):
        structure = structure.structure
    ss = [] if structure is None else _secondary_structure(structure)
    profiles = {}                               # model -> (residues, ModeSet)
    for _, model in data.system._all_models():
        mid = int(model._id)
        if mid in data.mode_sets:
            ms, atoms = data.mode_sets[mid], list(model.get_atoms())
            res = np.array([atoms[i].asym_unit.residue(atoms[i].seq_id).auth_seq_id
                            for i in ms.atom_indices])
            profiles[mid] = (res, ms)
    if not profiles:
        raise ValueError("the file has no modes of its models")
    n_modes = min(n_modes, min(ms.n_modes for _, ms in profiles.values()))
    first = min(r.min() for r, _ in profiles.values())
    last = max(r.max() for r, _ in profiles.values())
    ss = [(name, a, b) for name, a, b in ss if b >= first and a <= last]
    fig = _figure(*size)
    axes = fig.subplots(n_modes, 1, sharex=True, sharey=True, squeeze=False,
                        gridspec_kw={"hspace": 0.18})[:, 0]
    top = 0.0
    for k, ax in enumerate(axes):
        for name, a, b in ss:
            ax.axvspan(a - 0.5, b + 0.5, color=GRID, alpha=0.55 if name == "α" else 0.35, lw=0)
        shares = []
        for mid, (res, ms) in sorted(profiles.items()):
            amp = np.sqrt(ms.cartesian_variance[k]) * np.linalg.norm(ms.eigenvectors[k], axis=1)
            top = max(top, float(amp.max()))
            ax.plot(res, amp, color=model_color(mid), lw=1.0)
            shares.append(f"M{mid} {100 * ms.variance_fraction[k]:.0f}%")
        ax.text(0.005, 0.97, f"Mode {k + 1}", transform=ax.transAxes, fontweight="bold",
                va="top")
        ax.text(0.995, 0.97, " · ".join(shares) + " of the state's motion",
                transform=ax.transAxes, va="top", ha="right", fontsize=6, color=INK_2)
        ax.yaxis.grid(True)
        ax.set_axisbelow(True)
    axes[0].set_ylim(0, 1.25 * top)
    for name, a, b in ss:
        axes[0].text((a + b) / 2, 1.02, name, transform=axes[0].get_xaxis_transform(),
                     ha="center", va="bottom", fontsize=6.5, color=INK_2)
    axes[-1].set(xlim=(first - 0.5, last + 0.5), xlabel="Residue")
    fig.supylabel("Cα displacement along the mode, 1 s.d. (Å)", fontsize=7, x=0.02)
    axes[0].legend(handles=[Line2D([], [], color=model_color(mid), lw=1.2,
                                   label=f"Model {mid} (cluster {mid})")
                            for mid in sorted(profiles)],
                   loc="lower right", bbox_to_anchor=(1.0, 1.1), ncol=min(len(profiles), 4))
    if save:
        _save(fig, save)
    return fig


# ---------------------------------------------------------------------------- PyMOL

def load_pymol_plugin():
    """The mdsho PyMOL plugin (``viewers/pymol-mdsho/pymol`` of the checkout), imported as the
    package ``mdsho_pymol`` the way PyMOL loads it. Needs PyMOL as a Python module
    (``from pymol import cmd``; conda-forge's ``pymol-open-source``)."""
    import importlib.util

    if "mdsho_pymol" in sys.modules:
        return sys.modules["mdsho_pymol"]
    init = _checkout_file("viewers", "pymol-mdsho", "pymol", "__init__.py")
    if init is None:
        raise FileNotFoundError("viewers/pymol-mdsho/pymol/ not found: run this inside the mdsho "
                                "checkout (or install the plugin in PyMOL and use it there)")
    spec = importlib.util.spec_from_file_location("mdsho_pymol", init)
    module = importlib.util.module_from_spec(spec)
    sys.modules["mdsho_pymol"] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        del sys.modules["mdsho_pymol"]
        raise
    return module


def pymol_porcupine_png(cif, png, model=1, mode=1, scale=3.0, color=None, scope="cluster", *,
                        width=1800, height=1200, dpi=600, show=True, show_width=600):
    """Porcupine plot of one mode drawn by the mdsho PyMOL plugin and ray-traced to a PNG.

    ``model`` as a grey cartoon (the other models hidden) with one arrow per mode atom,
    ``scale`` standard deviations long (arrows under 0.5 Å left out), in ``color`` (default:
    the model's colour). Starts a new PyMOL scene (``cmd.reinitialize``). The PNG is
    ``width`` x ``height`` pixels at ``dpi``; ``show`` displays it in the notebook
    (``show_width`` pixels wide). Returns the PNG's path.
    """
    mp = load_pymol_plugin()
    from pymol import cmd

    cif, png = Path(cif), Path(png)
    png.parent.mkdir(parents=True, exist_ok=True)
    name = re.sub(r"\W", "_", cif.stem) or "mdsho"
    cmd.reinitialize()
    objects = mp.mdsho_load(str(cif), name, quiet=1)    # group <name>: <name>_m1, _m2, ...
    obj = f"{name}_m{model}"
    if obj not in objects:
        raise ValueError(f"{cif.name} has no model {model} ({', '.join(objects)})")
    for other in objects:
        if other != obj:
            cmd.disable(other)
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("grey80", obj)
    color = color or (INK_2 if scope == "global" else model_color(int(model)))
    mp.mdsho_porcupine(obj, mode=mode, scale=scale, color=color, scope=scope, quiet=1)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)                        # thin black outlines, print style
    cmd.set("ray_shadows", 0)
    cmd.orient(obj)
    cmd.png(str(png), width=width, height=height, dpi=dpi, ray=1)
    if show:
        _show_png(png, show_width)
    return png


# ---------------------------------------------------------------------------- provenance

def example_runs(root=None):
    """The run files of Fig. 1 of 6_provenance: ``{(program, column): [files]}``.

    For each program (AMBER, GROMACS, NAMD, OpenMM): the input file alone, the log, the whole
    run folder (and NAMD with the tleap log that built its topology, OpenMM's script with its
    log). ``root``: the short test runs, default ``tests/data/runprov`` of the checkout.
    """
    r = Path(root) if root is not None else _checkout_file("tests", "data", "runprov")
    if r is None:
        raise FileNotFoundError("tests/data/runprov/ not found: give root=")
    return {
        ("AMBER", "prod1.in"): [r / "amber_npt/prod1.in"],
        ("AMBER", "prod1.out"): [r / "amber_npt/prod1.out"],
        ("AMBER", "folder"): [r / "amber_npt"],
        ("GROMACS", "md.mdp"): [r / "gromacs_npt/md.mdp"],
        ("GROMACS", "md.log"): [r / "gromacs_npt/md.log"],
        ("GROMACS", "folder"): [r / "gromacs_npt"],
        ("NAMD", "md.namd"): [r / "namd_amber/md.namd"],
        ("NAMD", "md.log"): [r / "namd_amber/md.log"],
        ("NAMD", "folder"): [r / "namd_amber"],
        ("NAMD", "+ leap.log"): [r / "namd_amber", r / "amber_npt/leap.log"],
        ("OpenMM", "run_md.py"): [r / "openmm_npt/run_md.py"],
        ("OpenMM", "+ log.csv"): [r / "openmm_npt/run_md.py", r / "openmm_npt/log.csv"],
        ("OpenMM", "folder"): [r / "openmm_npt"],
    }


CONFIDENCE_COLOR = {"high": "#0f4a96", "medium": "#257de0", "low": "#84b9f3", None: "#efefef"}


def confidence_chart(columns, *, size=(5.4, 3.4), save=None):
    """Which ``simulation:`` fields ``mdsho provenance`` fills, and how sure it is.

    ``columns``: ``{(program, label): [files or folders]}`` (e.g. :func:`example_runs`), one
    column each, in order; the columns of one program sit side by side with its name under
    them. Each set is read with :func:`mdsho.runprov.extract` (needs mddbmeta). Rows: the
    fields; colour and letter: the confidence of the value found (H high, M medium, L low;
    grey = not found). Returns the Figure.
    """
    from matplotlib.patches import Patch, Rectangle

    from .runprov import extract
    from .runprov.core import FIELDS

    letter = {"high": "H", "medium": "M", "low": "L", None: ""}
    found = {}
    for key, files in columns.items():
        ex = extract([Path(f) for f in files])
        found[key] = [ex.results[f].chosen.confidence.value if ex.results[f].value is not None
                      else None for f in FIELDS]
    fig = _figure(*size)
    ax = fig.add_subplot()
    for j, states in enumerate(found.values()):
        for i, s in enumerate(states):
            ax.add_patch(Rectangle((j + 0.04, i + 0.06), 0.92, 0.88, lw=0,
                                   fc=CONFIDENCE_COLOR[s]))
            ax.text(j + 0.5, i + 0.52, letter[s], ha="center", va="center", fontsize=6,
                    color="white" if s in ("high", "medium") else "#33322e")
    ax.set_xlim(0, len(found))
    ax.set_ylim(len(FIELDS), 0)
    ax.set_yticks([i + 0.5 for i in range(len(FIELDS))], FIELDS)
    ax.set_xticks([j + 0.5 for j in range(len(found))], [label for _, label in found],
                  rotation=40, ha="left", rotation_mode="anchor")
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=2)
    for side in ax.spines.values():
        side.set_visible(False)
    programs = [program for program, _ in found]
    for program in dict.fromkeys(programs):            # program name under its columns
        start, n = programs.index(program), programs.count(program)
        ax.annotate(program, xy=(start + n / 2, len(FIELDS)), xytext=(0, -4),
                    textcoords="offset points", ha="center", va="top", fontweight="bold",
                    annotation_clip=False)
        ax.plot([start + 0.1, start + n - 0.1], [len(FIELDS) + 0.15] * 2, lw=0.6,
                color="#33322e", clip_on=False)
    handles = [Patch(fc=CONFIDENCE_COLOR[s], lw=0, label=text)
               for s, text in (("high", "high"), ("medium", "medium"), ("low", "low"),
                               (None, "not found"))]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.55, 0.02), ncol=4,
               frameon=False, handlelength=1.2, handleheight=1.0, columnspacing=1.0)
    if save:
        _save(fig, save)
    return fig


# ---------------------------------------------------------------------------- replica exchange

def _with_landscape(draw, landscape, size, landscape_kw):
    # two panels: a 2D chart (a) and the 3D landscape of a file (b), as in 7_remd
    fig = _figure(*(size or (7.2, 2.7)))
    draw(fig.add_subplot(1, 2, 1))
    landscape_3d(landscape, ax=fig.add_subplot(1, 2, 2, projection="3d"), **landscape_kw)
    for letter, x in (("a", 0.0), ("b", 0.52)):
        fig.text(x, 0.98, letter, fontsize=9, fontweight="bold", va="top")
    return fig


def weights_per_rung(targets, *, ax=None, landscape=None, size=None, save=None,
                     **landscape_kw):
    """Bars: the share of the weight carried by the frames sampled at each temperature.

    ``targets``: ``{target temperature: ReweightResult}`` from :func:`mdsho.remd.reweight` of
    one T-REMD run, one group of bars each. ``ax``: draw into it; ``landscape``: an MDShO file
    drawn beside the bars as panel b (:func:`landscape_3d`, with ``landscape_kw``).
    """
    import numpy as np

    first = next(iter(targets.values()))
    ladder = np.array([s.temperature_K for s in first.states], dtype=float)
    shares = {T: np.bincount(r.frames.state, weights=r.weights, minlength=len(ladder))
              for T, r in targets.items()}
    gaps = np.diff(np.sort(ladder))
    width = 0.8 * (gaps.min() if len(gaps) else 1.0) / len(shares)

    def draw(ax):
        for i, (T, s) in enumerate(shares.items()):
            ax.bar(ladder + (i - (len(shares) - 1) / 2) * width, 100 * s / s.sum(), width,
                   color=_series_color(i), label=f"target {T:g} K")
        ax.set_xticks(ladder, [f"{t:g}" for t in ladder])
        ax.set_xlabel("temperature the frames were sampled at (K)")
        ax.set_ylabel("share of the weight (%)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False)

    return _finish(draw, ax, landscape, size, save, landscape_kw)


def alpha_ladder(rw, *, ax=None, landscape=None, size=None, save=None, **landscape_kw):
    """The α ladder of a MELD run over its steps (log scale), from a ``ReweightResult``.

    Each line is one replica's α, constant within a section; black = the sections fitted,
    grey = the others; shaded: the RAMP (never used) and the fitted sections. ``ax`` and
    ``landscape`` as in :func:`weights_per_rung`.
    """
    import numpy as np

    from .plot import SERIES

    sections = rw.meta["run_sections"]
    used = {s.index for s in rw.sections}
    n_rep = sum(1 for s in rw.states if s.section == len(sections) - 1) or len(rw.states)

    def draw(ax):
        for k, (first, stop) in enumerate(sections):
            for a in sorted(s.alpha for s in rw.states if s.section == k):
                ax.plot([max(first, 1), stop], [a, a], color="k" if k in used else "0.6",
                        lw=0.4)
            if k in used:
                ax.axvspan(max(first, 1), stop, color=SERIES[0], alpha=0.12, lw=0)
        fitted = [sections[k] for k in sorted(used)]
        if rw.ramp_end:
            ax.axvspan(1, rw.ramp_end, color=SERIES[1], alpha=0.15, lw=0)
            ax.text(np.sqrt(rw.ramp_end), 1.04, "RAMP", ha="center", color=SERIES[1],
                    fontsize=6)
        if fitted:
            ax.text(np.sqrt(max(fitted[0][0], 1) * fitted[-1][1]), 1.04, "fitted",
                    ha="center", color=SERIES[0], fontsize=6)
        ax.set_xscale("log")
        ax.set_xlim(1, sections[-1][1])
        ax.set_ylim(-0.03, 1.1)
        ax.set_xlabel("MELD step")
        ax.set_ylabel(f"α of the {n_rep} replicas")
        ax.spines[["top", "right"]].set_visible(False)

    return _finish(draw, ax, landscape, size, save, landscape_kw)


def _finish(draw, ax, landscape, size, name, landscape_kw):
    if ax is not None:
        draw(ax)
        fig = ax.figure
    elif landscape is not None:
        fig = _with_landscape(draw, landscape, size, landscape_kw)
    else:
        fig = _figure(*(size or (3.6, 2.7)))
        draw(fig.add_subplot())
    if name:
        _save(fig, name)
    return fig
