"""MDShO file contents for viewers: pure Python + numpy, no mdsho / gemmi / host imports.

Identical copies live in viewers/pymol-mdsho/pymol/ and viewers/chimerax/src/ (the
viewers run in their host's own Python and must stay self-contained); keep them in
sync - tests/test_viewers.py checks that they are identical.

Reads text mmCIF only (not BinaryCIF), MDShO 1.0 (older files: ``mdsho upgrade``). Atoms are
matched between the file and the viewer by (auth chain ID, auth residue number, atom name),
as strings; the file's mode vectors name their atoms by (asym_id, seq_id, atom_id), the
label_* columns of _atom_site, and a cluster by its ensemble_id (-> its model).

Display conventions (docs/spec/mdsho_spec.md): displacement = k * sigma * v, k in
standard deviations, sigma in angstroms: sqrt(eigenvalue) for PCA; for
quasi-harmonic (mass-weighted) sets, whose eigenvalues are in amu * angstrom^2,
sigma^2 = eigenvalue / sum_j m_j |v_j|^2 with the standard masses of the mode
atoms' elements (_atom_site.type_symbol). Atoms without their own vector
component (side chains when the modes are on CA atoms) move with the vector of
their residue's mode atom.

Items the file leaves out are derived here: the global set is the one without
an ensemble_id, mode 1 is the largest eigenvalue of its set, the variance
fraction is eigenvalue / total_variance, the frames of a set are its ensemble's
(or, for the global set, the cluster step's) and its atom selection is the
clustering's.

File information (the File info windows and 'mdsho info'): ``info_sections`` turns the
file's provenance and the results of 'mdsho build' into sections (``INFO_SECTIONS``: the
keys and the names the menus and tabs show), and ``section_text`` / ``section_html``
write them out.
"""

import html
import os
import re
import textwrap
import time
from collections import namedtuple

import numpy as np

CATEGORIES = ("_atom_site", "_ihm_model_list", "_mdsho_mode_set", "_mdsho_mode",
              "_mdsho_mode_vector", "_mdsho_mode_origin", "_mdsho_projection",
              "_mdsho_reweighting", "_mdsho_clustering")
# Read along with CATEGORIES (in the same pass) and kept for the file information
INFO_CATEGORIES = (
    "_entry", "_struct", "_audit_conform", "_audit_author", "_citation", "_citation_author",
    "_software", "_entity", "_entity_poly", "_entity_src_gen", "_entity_src_nat",
    "_pdbx_entity_src_syn", "_struct_asym", "_struct_ref", "_struct_ref_seq",
    "_ihm_dataset_list", "_ihm_dataset_group", "_ihm_dataset_group_link",
    "_ihm_dataset_related_db_reference", "_ihm_dataset_external_reference",
    "_ihm_external_files", "_ihm_external_reference_info", "_ihm_modeling_protocol",
    "_ihm_modeling_protocol_details", "_ihm_modeling_post_process", "_ihm_model_group",
    "_ihm_model_group_link", "_ihm_model_representative", "_ihm_ensemble_info",
    "_mdsho_simulation", "_mdsho_force_field", "_mdsho_reweighting", "_mdsho_ensemble",
    "_mdsho_clustering", "_mdsho_clustering_parameter")
# Files written before the rename of mdCIF to MDShO have these instead (mdCIF 1.0, draft 0.5)
OLD_PREFIX_CATEGORIES = ("_mdcif_simulation", "_mdcif_mode_set", "_mdcif_mode")
UPGRADE_HINT = "convert it with 'mdsho upgrade OLD.cif -o NEW.cif'"

# Standard atomic masses (amu), the values mdsho computes quasi-harmonic modes with
MASSES = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974,
          "SE": 78.96, "F": 18.998, "CL": 35.45, "BR": 79.904, "I": 126.9045,
          "NA": 22.989768, "K": 39.102, "MG": 24.305, "CA": 40.08, "MN": 54.93805,
          "FE": 55.847, "CO": 58.9332, "NI": 58.6934, "CU": 63.546, "ZN": 65.37}


# --------------------------------------------------------------------------- CIF reading

def _tokens(text):
    """Yield ``(value, quoted)`` for every CIF token (semicolon text fields included)."""
    lines = text.splitlines()
    i, n_lines = 0, len(lines)
    while i < n_lines:
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < n_lines and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            i += 1
            yield "\n".join(buf).strip(), True
            continue
        pos, n = 0, len(line)
        while pos < n:
            c = line[pos]
            if c in " \t":
                pos += 1
            elif c == "#":
                break
            elif c in "'\"":
                end = pos + 1
                while True:
                    end = line.find(c, end)
                    if end < 0 or end + 1 >= n or line[end + 1] in " \t":
                        break
                    end += 1
                end = n if end < 0 else end
                yield line[pos + 1:end], True
                pos = end + 1
            else:
                end = pos
                while end < n and line[end] not in " \t":
                    end += 1
                yield line[pos:end], False
                pos = end
        i += 1


def read_tables(path, categories=CATEGORIES, max_rows=None, counts=None):
    """``{category: {item: [values]}}`` for the wanted categories of a text mmCIF file.

    Unquoted ``.`` and ``?`` become ``None``. ``categories=None`` reads every category, in
    file order. With ``max_rows`` a loop keeps only its first ``max_rows`` rows; ``counts``
    (a dict), when given, gets the number of rows of every category read.
    """
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    if text[:1] not in ("d", "#", " ", "\n", "\r", "\t"):
        raise ValueError(f"{path}: not a text mmCIF file (BinaryCIF is not supported here)")
    wanted = None if categories is None else set(categories)
    tables = {}
    toks = _tokens(text)

    def value(tok):
        v, quoted = tok
        return None if not quoted and v in (".", "?") else v

    pending = next(toks, None)
    while pending is not None:
        tok, quoted = pending
        pending = None
        if not quoted and tok.lower() == "loop_":
            names = []
            pending = next(toks, None)
            while pending is not None and not pending[1] and pending[0].startswith("_"):
                names.append(pending[0])
                pending = next(toks, None)
            cat = names[0].split(".")[0] if names else ""
            keep = wanted is None or cat in wanted
            items = [nm.split(".", 1)[1] for nm in names]
            cols = [[] for _ in items]
            limit = None if max_rows is None else max_rows * len(items)
            k = 0
            while pending is not None and (pending[1] or not (
                    pending[0].startswith("_") or pending[0].lower() in ("loop_",)
                    or pending[0].lower().startswith(("data_", "save_")))):
                if keep and (limit is None or k < limit):
                    cols[k % len(items)].append(value(pending))
                k += 1
                pending = next(toks, None)
            if keep:
                tables.setdefault(cat, {}).update(zip(items, cols, strict=True))
                if counts is not None:
                    counts[cat] = k // len(items) if items else 0
        elif not quoted and tok.startswith("_"):
            val = next(toks, None)
            cat, _, item = tok.partition(".")
            if (wanted is None or cat in wanted) and val is not None:
                tables.setdefault(cat, {})[item] = [value(val)]
                if counts is not None:
                    counts[cat] = 1
        pending = pending or next(toks, None)
    return tables


# --------------------------------------------------------------------------- file model

def _floats(col):
    return np.array([np.nan if v is None else float(v) for v in col])


class ModeSet:
    """One mode set: eigenvalues, variance fractions and per-atom vectors."""

    def __init__(self, info, model, n_frames=None, selection=""):
        self.id = int(info["id"])
        self.scope = "global" if info.get("ensemble_id") is None else "cluster"
        self.model = model                      # the cluster's model (global: the first)
        self.method = info.get("method") or "PCA"
        if self.method == "other" and info.get("method_details"):
            self.method = info["method_details"]
        self.mass_weighted = self.method == "quasi-harmonic"
        self.selection = selection or ""
        self.n_frames = int(n_frames) if n_frames else None
        tv = info.get("total_variance")
        self.total_variance = float(tv) if tv is not None else np.nan
        self.eigenvalues = np.zeros(0)
        self.variance_fraction = np.zeros(0)
        self.cartesian_variance = np.zeros(0)   # angstrom^2, NaN without standard masses
        self.keys = []                          # atom key of every vector component
        self.vectors = np.zeros((0, 0, 3))      # (n_modes, n_atoms, 3)
        self.origin = None                      # (n_atoms, 3) for the global set

    @property
    def n_modes(self):
        return len(self.eigenvalues)

    def sigma(self, mode_index):
        """One standard deviation of the motion along mode ``mode_index`` (1-based), in A."""
        if not 1 <= mode_index <= self.n_modes:
            raise ValueError(f"mode {mode_index} not in 1..{self.n_modes}")
        var = self.cartesian_variance[mode_index - 1]
        if np.isnan(var):
            raise ValueError(f"mode set {self.id}: quasi-harmonic modes on atoms without a "
                             "standard mass (_atom_site.type_symbol), size unknown")
        return float(np.sqrt(max(var, 0.0)))

    def summary(self):
        var = "/".join(f"{100 * v:.0f}" for v in self.variance_fraction)
        ev = "/".join(f"{v:.3g}" for v in self.eigenvalues)
        unit = "amu A^2" if self.mass_weighted else "A^2"
        try:
            size = ", sd " + "/".join(f"{self.sigma(i):.2g}"
                                      for i in range(1, self.n_modes + 1)) + " A"
        except ValueError:
            size = ""
        return (f"{self.scope} set {self.id}: {self.n_modes} {self.method} modes on "
                f"{len(self.keys)} atoms ({self.selection}), {self.n_frames} frames, "
                f"eigenvalues {ev} {unit}{size}, variance {var}%")


class MdshoFile:
    """Models, mode sets and frame projections of one MDShO file."""

    def __init__(self, path):
        self.path = str(path)
        t = read_tables(path, CATEGORIES + INFO_CATEGORIES + OLD_PREFIX_CATEGORIES)
        old = [c for c in OLD_PREFIX_CATEGORIES if c in t]
        if old:
            raise ValueError(f"{path}: written before the rename of mdCIF to MDShO ({old[0]} "
                             f"tables); {UPGRADE_HINT}")
        st = os.stat(path)
        self.file_size, self.file_mtime = st.st_size, st.st_mtime
        # the tables the file information is made from (not the atoms, vectors, projection)
        self.meta = {c: t[c] for c in (*INFO_CATEGORIES, "_ihm_model_list") if c in t}
        self._all_tables = None
        site = t.get("_atom_site")
        if not site:
            raise ValueError(f"{path}: no _atom_site")
        model_col = site.get("pdbx_PDB_model_num") or ["1"] * len(site["id"])
        chain = site.get("auth_asym_id") or site.get("label_asym_id")
        resnum = site.get("auth_seq_id") or site.get("label_seq_id")
        name = site.get("label_atom_id") or site.get("auth_atom_id")
        element = site.get("type_symbol") or [None] * len(site["id"])
        l_asym = site.get("label_asym_id") or chain
        l_seq = site.get("label_seq_id") or resnum
        l_atom = site.get("label_atom_id") or name
        self.label_key = {}                     # (asym_id, seq_id, atom_id) -> viewer key
        self.label_order = {}                   # (asym_id, seq_id, atom_id) -> file order
        self.key_element = {}                   # viewer key -> element symbol
        self.model_keys = {}                    # model number -> keys in file order
        first = None
        for i in range(len(site["id"])):
            m = int(model_col[i])
            first = m if first is None else first
            key = (str(chain[i]), str(resnum[i]), str(name[i]))
            if m == first:                      # every model has the same atoms
                label = (str(l_asym[i]), str(l_seq[i]), str(l_atom[i]))
                self.label_key.setdefault(label, key)
                self.label_order.setdefault(label, len(self.label_order))
                self.key_element.setdefault(key, element[i])
            self.model_keys.setdefault(m, []).append(key)
        self.models = sorted(self.model_keys)
        ml = t.get("_ihm_model_list", {})
        self.model_names = {int(i): n for i, n in zip(ml.get("model_id", []),
                                                       ml.get("model_name", []), strict=True)}
        self.ensemble_model = {}                # ensemble_id -> model number
        for eid, mid in _ensemble_models(t).items():
            try:
                self.ensemble_model[eid] = int(mid)
            except (TypeError, ValueError):
                pass
        clu = t.get("_mdsho_clustering") or {}
        self.clustering = {k: v[0] for k, v in clu.items()} if clu else None
        self.mode_sets = self._mode_sets(t)
        self.projection = self._projection(t)
        rw = t.get("_mdsho_reweighting")
        # reweighted replica exchange (MBAR): method, target, ... (first row), else None
        self.reweighting = {k: v[0] for k, v in rw.items()} if rw else None

    def _mode_sets(self, t):
        info = t.get("_mdsho_mode_set")
        if not info:
            if t.get("_mdsho_mode"):
                raise ValueError(f"{self.path}: MDShO v0.1 file (no _mdsho_mode_set); rebuild it")
            return {}
        if "model_id" in info or "asym_id" not in t.get("_mdsho_mode_vector", {"asym_id": 0}):
            raise ValueError(f"{self.path}: written before MDShO 1.0; convert it with "
                             "'mdsho upgrade OLD.cif -o NEW.cif'")
        rows = [dict(zip(info, vals, strict=True)) for vals in zip(*info.values(), strict=True)]
        frames = {r.get("ensemble_id"): r.get("num_ensemble_models")
                  for r in _rows(t, "_ihm_ensemble_info")}
        step = next((r for r in _rows(t, "_ihm_modeling_post_process")
                     if (r.get("type") or "").lower() == "cluster"), {})
        selection = (self.clustering or {}).get("atom_selection") or ""
        sets = {}
        for r in rows:
            eid = r.get("ensemble_id")
            if eid is None:
                sets[int(r["id"])] = ModeSet(r, self.models[0] if self.models else 1,
                                             step.get("num_models_begin"), selection)
            else:
                if eid not in self.ensemble_model:
                    raise ValueError(f"{self.path}: mode set {r['id']}: ensemble {eid} has "
                                     "no model")
                sets[int(r["id"])] = ModeSet(r, self.ensemble_model[eid], frames.get(eid),
                                             selection)
        modes = t.get("_mdsho_mode", {})
        mode_of = {}                            # mode id -> (set id, mode index)
        per_set = {}
        for mid, sid, ev in zip(modes.get("id", []), modes.get("mode_set_id", []),
                                modes.get("eigenvalue", []), strict=True):
            per_set.setdefault(int(sid), []).append((-float(ev), int(mid), mid))
        for sid, rows in per_set.items():
            rows.sort()                         # mode 1 = largest eigenvalue
            ms = sets[sid]
            ms.eigenvalues = np.array([-r[0] for r in rows])
            ms.variance_fraction = ms.eigenvalues / ms.total_variance
            for k, r in enumerate(rows):
                mode_of[r[2]] = (sid, k)
        def label(asym, seq, atom, what):
            lab = (str(asym), str(seq), str(atom))
            if lab not in self.label_key:
                raise ValueError(f"{self.path}: {what} atom {' '.join(lab)} is not in "
                                 "_atom_site")
            return lab

        vec = t.get("_mdsho_mode_vector", {})
        comps = {}
        for mid, asym, seq, atom, dx, dy, dz in zip(
                vec.get("mode_id", []), vec.get("asym_id", []), vec.get("seq_id", []),
                vec.get("atom_id", []), _floats(vec.get("dx", [])), _floats(vec.get("dy", [])),
                _floats(vec.get("dz", [])), strict=True):
            sid, k = mode_of[mid]
            lab = label(asym, seq, atom, f"mode {mid}")
            comps.setdefault(sid, {}).setdefault(lab, {})[k] = (dx, dy, dz)
        for sid, by_atom in comps.items():
            ms = sets[sid]
            labs = sorted(by_atom, key=self.label_order.get)
            ms.keys = [self.label_key[a] for a in labs]
            ms.vectors = np.array([[by_atom[a][k] for a in labs] for k in range(ms.n_modes)])
        for ms in sets.values():
            ms.cartesian_variance = ms.eigenvalues.astype(float)
            if ms.mass_weighted and ms.keys:
                masses = np.array([MASSES.get(str(self.key_element.get(k)).upper(), np.nan)
                                   for k in ms.keys])
                ms.cartesian_variance = ms.eigenvalues / ((ms.vectors ** 2).sum(axis=2) @ masses)
        org = t.get("_mdsho_mode_origin", {})
        origins = {}
        for sid, asym, seq, atom, x, y, z in zip(
                org.get("mode_set_id", []), org.get("asym_id", []), org.get("seq_id", []),
                org.get("atom_id", []), _floats(org.get("x", [])), _floats(org.get("y", [])),
                _floats(org.get("z", [])), strict=True):
            lab = label(asym, seq, atom, f"mode set {sid} origin")
            origins.setdefault(int(sid), {})[self.label_key[lab]] = (x, y, z)
        for sid, xyz in origins.items():
            ms = sets[sid]
            ms.origin = np.array([xyz[k] for k in ms.keys])
        return sets

    def _projection(self, t):
        p = t.get("_mdsho_projection")
        if not p:
            return None
        out = {"frame": np.array([int(v) for v in p["frame"]]),
               "time": _floats(p.get("time", [None] * len(p["frame"]))),
               "model": np.array([self.ensemble_model.get(v, 0) if v is not None else 0
                                  for v in p["ensemble_id"]]),
               "coords": np.column_stack([_floats(p.get(f"proj_{i}", [None] * len(p["frame"])))
                                          for i in (1, 2, 3)])}
        if p.get("weight"):  # reweighted frames: weight at the target state, sum 1; rows
            # subsampled from more frames store w / pi (Horvitz-Thompson), so sums over them
            # estimate shares of all frames
            out["weight"] = _floats(p["weight"])
        return out

    def share(self, model):
        """Fraction of the stored frames (of their weight, if reweighted: an estimate of
        the share of all frames' weight) in ``model``'s cluster (0 = noise / undeposited)."""
        p = self.projection
        if p is None:
            return float("nan")
        sel = p["model"] == model
        if "weight" in p:
            return float(p["weight"][sel].sum() / p["weight"].sum())
        return float(np.mean(sel))

    # ------------------------------------------------------------------ lookups
    @property
    def global_set(self):
        return next((ms for ms in self.mode_sets.values() if ms.scope == "global"), None)

    def cluster_set(self, model):
        return next((ms for ms in self.mode_sets.values()
                     if ms.scope == "cluster" and ms.model == model), None)

    def mode_set(self, model, use_global=False):
        """The cluster set of ``model`` or the global set; raises if missing."""
        ms = self.global_set if use_global else self.cluster_set(model)
        if ms is None:
            what = "global modes" if use_global else f"modes for model {model}"
            raise ValueError(f"{self.path}: no {what}")
        return ms

    def model_label(self, model):
        return self.model_names.get(model) or f"model {model}"

    def all_tables(self):
        """``(tables, counts)`` of every category in the file (read again, once): loops keep
        their first ``ALL_DATA_ROWS`` rows, ``counts`` has the full number of rows."""
        if self._all_tables is None:
            counts = {}
            tables = read_tables(self.path, None, max_rows=ALL_DATA_ROWS, counts=counts)
            self._all_tables = (tables, counts)
        return self._all_tables

    def summary(self):
        lines = [f"{self.path}: {len(self.models)} models"]
        g = self.global_set
        if g is not None:
            lines.append("  " + g.summary())
        if self.reweighting:
            r = self.reweighting
            lines.append(f"  frames reweighted ({r.get('method')}) to "
                         f"{r.get('target_state') or 'the reference temperature'}")
        what = "of the weight" if self.projection and "weight" in self.projection else \
            "of frames"
        if self.projection is not None:
            p = self.projection
            lines.append(f"  {len(p['frame'])} frames projected on global modes 1-3, "
                         f"{100 * self.share(0):.0f}% {what} in no deposited cluster")
        for m in self.models:
            ms = self.cluster_set(m)
            share = ""
            if self.projection is not None:
                share = f" ({100 * self.share(m):.0f}% {what})"
            lines.append(f"  model {m}: {self.model_label(m)}{share}")
            if ms is not None:
                lines.append("    " + ms.summary())
        return "\n".join(lines)


# --------------------------------------------------------------------------- geometry

def displacements(keys, ms, mode_index):
    """Unit-vector components for viewer atoms ``keys`` (list of (chain, resnum, name)).

    Returns ``(d, own)``: ``(n, 3)`` components (atoms without their own component
    take their residue's) and a boolean mask of atoms with their own component.
    """
    if not 1 <= mode_index <= ms.n_modes:
        raise ValueError(f"mode {mode_index} not in 1..{ms.n_modes}")
    v = ms.vectors[mode_index - 1]
    exact = {k: v[i] for i, k in enumerate(ms.keys)}
    by_res = {}
    for i, k in enumerate(ms.keys):
        by_res.setdefault(k[:2], v[i])
    d = np.zeros((len(keys), 3))
    own = np.zeros(len(keys), dtype=bool)
    for i, k in enumerate(keys):
        if k in exact:
            d[i], own[i] = exact[k], True
        elif k[:2] in by_res:
            d[i] = by_res[k[:2]]
    if not own.any():
        raise ValueError("no atom of the structure matches the mode atoms")
    return d, own


def mode_frames(coords, keys, ms, mode_index, amplitude=3.0, n_frames=30):
    """``(n_frames, n, 3)`` coordinates oscillating along a mode: x0 + k sigma sin(phase) d."""
    d, _ = displacements(keys, ms, mode_index)
    sigma = ms.sigma(mode_index)
    phase = np.sin(2 * np.pi * np.arange(n_frames) / n_frames)
    return np.asarray(coords, float)[None] + amplitude * sigma * phase[:, None, None] * d[None]


MEASURES = {"distance": 2, "angle": 3, "dihedral": 4}     # kind -> number of atoms


def measure(points, kind):
    """A distance (A), angle or dihedral (degrees) at every frame of ``(n_frames, k, 3)`` points.

    The angle is at the middle atom, in [0, 180]. The dihedral has the IUPAC sign (positive =
    clockwise looking from atom 2 to atom 3); it is in (-180, 180] at the first frame and is
    unwrapped along the frames, so a swing across +/-180 doesn't jump by 360.
    """
    if kind not in MEASURES:
        raise ValueError(f"unknown measurement {kind!r} (one of {', '.join(MEASURES)})")
    p = np.asarray(points, float)
    if p.ndim != 3 or p.shape[1:] != (MEASURES[kind], 3):
        raise ValueError(f"a {kind} needs points of shape (n_frames, {MEASURES[kind]}, 3), "
                         f"got {p.shape}")
    if kind == "distance":
        return np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
    if kind == "angle":
        a, b = p[:, 0] - p[:, 1], p[:, 2] - p[:, 1]
        return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b), axis=1),
                                     (a * b).sum(axis=1)))
    b1, b2, b3 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 1], p[:, 3] - p[:, 2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    phi = np.arctan2(np.linalg.norm(b2, axis=1) * (b1 * n2).sum(axis=1), (n1 * n2).sum(axis=1))
    if len(phi) and phi[0] <= -np.pi:            # -180 only from a signed zero: report +180
        phi[0] = np.pi
    return np.degrees(np.unwrap(phi))


def morph_frames(model_coords, steps=10, wrap=True):
    """Linear interpolation through a list of ``(n, 3)`` model coordinates (same atoms)."""
    seq = list(model_coords) + ([model_coords[0]] if wrap and len(model_coords) > 1 else [])
    out = []
    for a, b in zip(seq[:-1], seq[1:], strict=True):
        for s in range(steps):
            out.append(a + (b - a) * s / steps)
    if not wrap or len(model_coords) == 1:
        out.append(seq[-1])
    return np.array(out)


def arrows(coords, keys, ms, mode_index, scale=3.0, min_length=0.5):
    """Porcupine arrows ``(starts, ends)`` for atoms with their own vector component.

    Arrow = scale * sigma * v_i (``scale`` in standard deviations, sigma in
    angstroms, see ``ModeSet.sigma``); arrows shorter than ``min_length``
    angstroms are dropped.
    """
    d, own = displacements(keys, ms, mode_index)
    vec = scale * ms.sigma(mode_index) * d[own]
    start = np.asarray(coords, float)[own]
    keep = np.linalg.norm(vec, axis=1) >= min_length
    return start[keep], start[keep] + vec[keep]


def arrow_mesh(starts, ends, radius=0.15, head_radius=0.4, head_length=1.0, sides=12):
    """Triangle mesh ``(vertices, normals, triangles)`` of arrows (open cylinder + cone)."""
    verts, norms, tris = [], [], []
    ang = 2 * np.pi * np.arange(sides) / sides
    circle = np.column_stack([np.cos(ang), np.sin(ang), np.zeros(sides)])
    for s, e in zip(np.asarray(starts, float), np.asarray(ends, float), strict=True):
        axis = e - s
        length = np.linalg.norm(axis)
        if length < 1e-6:
            continue
        z = axis / length
        x = np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.9 else [0, 1.0, 0])
        x /= np.linalg.norm(x)
        y = np.cross(z, x)
        rot = np.array([x, y, z])               # rows: local axes in world coordinates
        head = min(head_length, 0.5 * length)
        neck = s + axis * (1 - head / length)
        ring = circle @ rot                     # unit circle in the plane normal to z
        base = len(verts)
        # shaft: two rings
        for p in (s, neck):
            verts.extend(p + radius * ring)
            norms.extend(ring)
        for k in range(sides):
            a, b = base + k, base + (k + 1) % sides
            tris.extend([(a, b, a + sides), (b, b + sides, a + sides)])
        # head: base ring + tip, slanted normals; plus a cap disc under the cone
        base = len(verts)
        slant = ring * (head / np.hypot(head, head_radius)) + z * (
            head_radius / np.hypot(head, head_radius))
        verts.extend(neck + head_radius * ring)
        norms.extend(slant)
        verts.extend([e] * sides)
        norms.extend(slant)
        for k in range(sides):
            a, b = base + k, base + (k + 1) % sides
            tris.append((a, b, base + sides + k))
        base = len(verts)
        verts.extend(neck + head_radius * ring)
        norms.extend([-z] * sides)
        verts.append(neck)
        norms.append(-z)
        for k in range(sides):
            tris.append((base + (k + 1) % sides, base + k, base + sides))
    return (np.array(verts, dtype=np.float32).reshape(-1, 3),
            np.array(norms, dtype=np.float32).reshape(-1, 3),
            np.array(tris, dtype=np.int32).reshape(-1, 3))


# --------------------------------------------------------------------------- file information

# (key, name): the key is what 'mdsho info ... section KEY' takes; the name is shown in the
# File info menus and as the window's tab.
INFO_SECTIONS = (
    ("file", "File"),
    ("system", "System"),
    ("md", "MD"),
    ("sources", "Sources"),
    ("cluster", "Cluster"),
    ("modes", "Modes"),
    ("landscape", "Landscape"),
    ("reweighting", "Reweighting"),
    ("software", "Software"),
    ("all", "All data"),
)
INFO_TIPS = {
    "file": "The file: where it is, title, authors, versions and what it holds",
    "system": "The molecules: entities, chains, sequences, source organism",
    "md": "Simulation conditions: engine, force field, water, ensemble, temperature, length",
    "sources": "Where the data came from: starting structure, full trajectory, reference entry",
    "cluster": "How the frames were clustered; each model's population, precision and RMSD",
    "modes": "Each mode set: eigenvalues, variance and size of every mode",
    "landscape": "The frames stored on the global modes: range, time, share per cluster",
    "reweighting": "How replica-exchange frames were weighted to one state (MBAR)",
    "software": "The programs that made the file, with versions",
    "all": "Every category in the file, as stored",
}
INFO_KEYS = tuple(key for key, _ in INFO_SECTIONS)
ALL_DATA_ROWS = 50                      # All data: loops with more rows show only their size

Link = namedtuple("Link", "text url")   # a value shown as a link (url None: plain text)

_PDB_ID = re.compile(r"[0-9][A-Za-z0-9]{3}")


def _rows(meta, cat):
    """The rows of a category as dicts (item -> value, None for '.' and '?')."""
    cols = meta.get(cat) or {}
    n = max((len(v) for v in cols.values()), default=0)
    return [{k: (v[i] if i < len(v) else None) for k, v in cols.items()} for i in range(n)]


def _first(meta, cat, item):
    vals = (meta.get(cat) or {}).get(item) or [None]
    return vals[0]


def _num(v, unit=""):
    """A number as written short (``403.650`` -> ``403.65``), with its unit; None stays."""
    if v is None or v == "":
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return f"{v} {unit}".strip()
    s = str(int(x)) if x == int(x) and abs(x) < 1e15 else f"{x:.6g}"
    return f"{s} {unit}" if unit else s


def _percent(x):
    return f"{100 * x:.1f}%"


def _size(n):
    for unit in ("bytes", "kB", "MB", "GB"):
        if n < 1000 or unit == "GB":
            return f"{n} {unit}" if unit == "bytes" else f"{n:.1f} {unit}"
        n /= 1000
    return None


def _software(meta):
    return {r.get("pdbx_ordinal"): r for r in _rows(meta, "_software")}


def _software_text(row):
    if not row:
        return None
    return " ".join(x for x in (row.get("name"), row.get("version")) if x) or None


def _db_link(db, accession):
    """A link to an entry of a sequence or structure database (None: no known address)."""
    if not accession:
        return Link(db or "", None)
    text = f"{db} {accession}" if db else accession
    key = (db or "").upper()
    if key == "PDB" and _PDB_ID.fullmatch(accession):
        return Link(text, f"https://www.rcsb.org/structure/{accession.upper()}")
    if key in ("UNP", "UNIPROT"):
        return Link(text, f"https://www.uniprot.org/uniprotkb/{accession}")
    return Link(text, None)


def _taxon(name, taxid):
    if not name and not taxid:
        return None
    if not taxid:
        return name
    text = f"{name} (taxonomy {taxid})" if name else f"taxonomy {taxid}"
    return Link(text, f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={taxid}")


def _blocks(seq, n=10):
    return " ".join(seq[i:i + n] for i in range(0, len(seq), n))


def _same_or_each(values):
    """``{model: value}`` -> the value when all models agree, else one per model."""
    distinct = set(values.values())
    if len(distinct) == 1:
        return str(distinct.pop())
    return ", ".join(f"model {m}: {v}" for m, v in values.items())


class _Section:
    def __init__(self, key, title):
        self.key, self.title = key, title
        self.notes, self.items, self.tables = [], [], []

    def item(self, label, value):
        """A label and value line; skipped when there is no value."""
        if value is None or value == "" or (isinstance(value, Link) and not value.text):
            return
        self.items.append((label, value))

    def table(self, title, columns, rows, highlight=None):
        """A table; ``highlight``: the index of the row of the chosen model, or None."""
        self.tables.append({"title": title, "columns": list(columns), "rows": rows,
                            "highlight": highlight})

    def note(self, text):
        self.notes.append(text)

    def as_dict(self):
        return {"key": self.key, "title": self.title, "notes": self.notes,
                "items": self.items, "tables": self.tables}


def _drop_empty_columns(columns, rows, keep=1):
    """The columns (after the first ``keep``) that have a value in some row."""
    used = [i for i in range(len(columns))
            if i < keep or any(r[i] not in (None, "", []) for r in rows)]
    return [columns[i] for i in used], [[r[i] for i in used] for r in rows]


def _info_file(data, model, sec):
    meta = data.meta
    path = os.path.abspath(data.path)
    sec.item("File", os.path.basename(path))
    sec.item("Folder", os.path.dirname(path))
    sec.item("Size", _size(data.file_size))
    sec.item("Modified", time.strftime("%Y-%m-%d %H:%M", time.localtime(data.file_mtime)))
    sec.item("Data block", _first(meta, "_entry", "id"))
    sec.item("Title", _first(meta, "_struct", "title"))
    authors = [r["name"] for r in _rows(meta, "_audit_author") if r.get("name")]
    cited = list(dict.fromkeys(r.get("name") for r in sorted(
        _rows(meta, "_citation_author"), key=lambda r: int(r.get("ordinal") or 0))))
    if authors and authors == cited:        # python-ihm's stand-in when none were given
        sec.item("Authors", "none given (provenance.yaml dataset.authors); the file repeats "
                            "the cited papers' authors")
    else:
        sec.item("Authors", "; ".join(authors))
    writer = next((r for r in _software(meta).values()
                   if (r.get("name") or "").lower() == "mdsho"), None)
    sec.item("Written by", _software_text(writer))
    for r in _rows(meta, "_audit_conform"):
        name = " ".join(x for x in (r.get("dict_name"), r.get("dict_version")) if x)
        sec.item("Dictionary", Link(name, r.get("dict_location")))
    sec.item("Models", str(len(data.models)))
    keys = {m: data.model_keys[m] for m in data.models}
    sec.item("Atoms per model", _same_or_each({m: len(k) for m, k in keys.items()}))
    sec.item("Residues per model", _same_or_each({m: len({a[:2] for a in k})
                                                  for m, k in keys.items()}))
    chains = dict.fromkeys(a[0] for k in keys.values() for a in k)
    sec.item("Chains", ", ".join(chains))
    scopes = [ms.scope for ms in data.mode_sets.values()]
    if scopes:
        sec.item("Mode sets", f"{scopes.count('global')} global, "
                              f"{scopes.count('cluster')} per cluster")
    if data.projection is not None:
        sec.item("Projected frames", str(len(data.projection["frame"])))


def _info_system(data, model, sec):
    meta = data.meta
    entities = _rows(meta, "_entity")
    if not entities:
        sec.note("This file describes no molecules (_entity).")
        return
    polys = {r.get("entity_id"): r for r in _rows(meta, "_entity_poly")}
    asyms = {}
    for r in _rows(meta, "_struct_asym"):
        asyms.setdefault(r.get("entity_id"), []).append(r.get("id"))
    rows, seqs = [], []
    for e in entities:
        eid = e.get("id")
        p = polys.get(eid, {})
        seq = re.sub(r"\s+", "", p.get("pdbx_seq_one_letter_code_can")
                     or p.get("pdbx_seq_one_letter_code") or "")
        rows.append([eid, e.get("pdbx_description"), p.get("type") or e.get("type"),
                     p.get("pdbx_strand_id") or ", ".join(a for a in asyms.get(eid, []) if a),
                     e.get("pdbx_number_of_molecules"), _num(e.get("formula_weight")),
                     str(len(seq)) if seq else None])
        if seq:
            seqs.append([eid, _blocks(seq)])
    sec.table("Entities", *_drop_empty_columns(
        ["Entity", "Description", "Type", "Chains", "Copies", "Weight (Da)", "Residues"], rows))
    if seqs:
        sec.table("Sequences", ["Entity", "Sequence (one-letter code)"], seqs)
    sources = []
    for r in _rows(meta, "_entity_src_gen"):
        sources.append([r.get("entity_id"), "genetically manipulated",
                        _taxon(r.get("pdbx_gene_src_scientific_name"),
                               r.get("pdbx_gene_src_ncbi_taxonomy_id")),
                        _taxon(r.get("pdbx_host_org_scientific_name"),
                               r.get("pdbx_host_org_ncbi_taxonomy_id"))])
    for r in _rows(meta, "_entity_src_nat"):
        sources.append([r.get("entity_id"), "natural",
                        _taxon(r.get("pdbx_organism_scientific"),
                               r.get("pdbx_ncbi_taxonomy_id")), None])
    for r in _rows(meta, "_pdbx_entity_src_syn"):
        sources.append([r.get("entity_id"), "synthetic",
                        _taxon(r.get("organism_scientific"), r.get("ncbi_taxonomy_id")), None])
    if sources:
        sec.table("Source", *_drop_empty_columns(
            ["Entity", "Source", "Organism", "Expression host"], sources))
    ranges = {}
    for r in _rows(meta, "_struct_ref_seq"):
        ranges.setdefault(r.get("ref_id"), []).append(r)
    refs = []
    for r in _rows(meta, "_struct_ref"):
        spans = ranges.get(r.get("id"), [])
        here = ", ".join(f"{s.get('seq_align_beg')}-{s.get('seq_align_end')}" for s in spans)
        there = ", ".join(f"{s.get('db_align_beg')}-{s.get('db_align_end')}" for s in spans)
        refs.append([r.get("entity_id"),
                     _db_link(r.get("db_name"), r.get("pdbx_db_accession") or r.get("db_code")),
                     here or None, there or None])
    if refs:
        sec.table("Sequence references", *_drop_empty_columns(
            ["Entity", "Database entry", "Residues here", "Residues in the entry"], refs))


def _ps(v):
    """A time in ps (mdsho's unit) with a readable echo: ``0.002 ps (2 fs)``."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None if v is None else str(v)
    text = _num(v, "ps")
    for scale, unit in ((1e6, "µs"), (1e3, "ns")):
        if abs(x) >= scale:
            return f"{text} ({_num(f'{x / scale:.6g}', unit)})"
    if 0 < abs(x) < 1:
        return f"{text} ({_num(f'{x * 1000:.6g}', 'fs')})"
    return text


def _choice(row, key):
    """An enumerated item as read: 'other' shows its description, a listed value its
    description when there is one (``Langevin (gamma 2/ps)``)."""
    v, d = row.get(key), row.get(f"{key}_details")
    if v is None:
        return None
    if v == "other":
        return d or "other"
    return f"{v} ({d})" if d and d.lower() != "none" else v


def _md_step(meta, sim):
    return next((r for r in _rows(meta, "_ihm_modeling_protocol_details")
                 if r.get("protocol_id") == sim.get("protocol_id")
                 and r.get("step_id") == sim.get("step_id")), None)


def _info_md(data, model, sec):
    meta = data.meta
    sims = _rows(meta, "_mdsho_simulation")
    if not sims:
        sec.note("This file has no simulation conditions (_mdsho_simulation).")
        return
    s = sims[0]
    if len(sims) > 1:
        sec.note(f"The file describes {len(sims)} simulations; this is the first.")
    step = _md_step(meta, s) or {}
    sec.item("Engine", _software_text(_software(meta).get(step.get("software_id"))))
    sec.item("Sampling", _choice(s, "sampling_method"))
    ffs = [f for f in _rows(meta, "_mdsho_force_field") if f.get("simulation_id") == s.get("id")]
    ffs.sort(key=lambda f: int(f.get("ordinal") or 0))
    sec.item("Force fields", "; ".join(_choice(f, "name") if f.get("name") != "other"
                                       else (f.get("details") or "other") for f in ffs) or None)
    solvent = s.get("solvent_type")
    if solvent == "explicit":
        sec.item("Solvent", "explicit, " + (_choice(s, "water_model") or "water model not given"))
    elif solvent == "implicit":
        sec.item("Solvent", "implicit, " + (_choice(s, "implicit_solvent_model")
                                            or "model not given"))
    else:
        sec.item("Solvent", solvent)
    sec.item("Ensemble", _choice(s, "ensemble"))
    sec.item("Reference temperature", _num(s.get("temperature"), "K"))
    sec.item("Pressure", _num(s.get("pressure"), "bar"))
    sec.item("Timestep", _ps(s.get("timestep")))
    sec.item("Simulated time", (_ps(s.get("length")) or "") + " per replica"
             if s.get("length") else None)
    sec.item("Replicas", s.get("num_replicas"))
    sec.item("Frame interval", _ps(s.get("frame_interval")))
    sec.item("Thermostat", _choice(s, "thermostat"))
    sec.item("Barostat", _choice(s, "barostat"))
    sec.item("Electrostatics", _choice(s, "electrostatics"))
    sec.item("Nonbonded cutoff", _num(s.get("nonbonded_cutoff"), "Å"))
    sec.item("Constraints", _choice(s, "constraints"))
    sec.item("Hydrogen mass repartitioning", s.get("hydrogen_mass_repartitioning"))
    sec.item("Box", s.get("box_type"))
    sec.item("Frames analysed", step.get("num_models_end"))
    sec.item("Details", step.get("description"))


def _info_sources(data, model, sec):
    meta = data.meta
    datasets = _rows(meta, "_ihm_dataset_list")
    db_refs, ext = {}, {}
    for r in _rows(meta, "_ihm_dataset_related_db_reference"):
        db_refs.setdefault(r.get("dataset_list_id"), []).append(r)
    files = {r.get("id"): r for r in _rows(meta, "_ihm_external_files")}
    refs = {r.get("reference_id"): r for r in _rows(meta, "_ihm_external_reference_info")}
    for r in _rows(meta, "_ihm_dataset_external_reference"):
        ext.setdefault(r.get("dataset_list_id"), []).append(files.get(r.get("file_id"), {}))
    group_names = {r.get("id"): r.get("name") for r in _rows(meta, "_ihm_dataset_group")}
    groups = {}
    for r in _rows(meta, "_ihm_dataset_group_link"):
        groups.setdefault(r.get("dataset_list_id"), []).append(
            group_names.get(r.get("group_id")) or f"group {r.get('group_id')}")
    rows = []
    for d in datasets:
        where = []
        for r in db_refs.get(d.get("id"), []):
            db = r.get("db_name")
            if (db or "").lower() == "other" and r.get("details"):
                db = r.get("details")                   # e.g. MDposit (no IHM name for it)
            where.append(_db_link(db, r.get("accession_code")))
        for f in ext.get(d.get("id"), []):
            ref = refs.get(f.get("reference_id"), {})
            if (ref.get("reference_type") or "").upper() == "DOI" and ref.get("reference"):
                provider = f"{ref['reference_provider']} " if ref.get("reference_provider") else ""
                where.append(Link(f"{provider}DOI {ref['reference']}",
                                  f"https://doi.org/{ref['reference']}"))
            elif ref.get("associated_url"):
                where.append(Link(ref["associated_url"], ref["associated_url"]))
            if f.get("file_path"):
                where.append(f"file {f['file_path']}")
        rows.append([d.get("details") or d.get("data_type"), d.get("data_type"), where,
                     ", ".join(groups.get(d.get("id"), []))])
    if rows:
        sec.table("Datasets", *_drop_empty_columns(["What", "Kind", "Where", "Group"], rows))
    told = " ".join(str(r[0]).lower() for r in rows)
    missing = [(what, key) for what, word, key in (
        ("starting structure", "starting structure", "system.source_structure"),
        ("full trajectory", "trajectory", "dataset.trajectory_doi or trajectory_accession"),
        ("experimental reference entry", "reference", "system.reference_PDB_id"))
        if word not in told]
    if missing:
        sec.note("Not named in this file: " + "; ".join(
            f"{what} (provenance.yaml {key})" for what, key in missing) + ".")


def _ensemble_models(meta):
    """``{ensemble_id: model_id}`` through the ensemble's model group."""
    group_model = {}
    for r in _rows(meta, "_ihm_model_group_link"):
        group_model.setdefault(r.get("group_id"), r.get("model_id"))
    return {r.get("ensemble_id"): group_model.get(r.get("model_group_id"))
            for r in _rows(meta, "_ihm_ensemble_info")}


def _info_cluster(data, model, sec):
    meta = data.meta
    steps = _rows(meta, "_ihm_modeling_post_process")
    ensembles = _rows(meta, "_ihm_ensemble_info")
    step = next((r for r in steps if (r.get("type") or "").lower() == "cluster"), None)
    if step is None and not ensembles:
        sec.note("This file has no clustering (_ihm_modeling_post_process, "
                 "_ihm_ensemble_info).")
        return
    software = _software(meta)
    c = next(iter(_rows(meta, "_mdsho_clustering")), {})
    if c:
        method = _choice(c, "method")
        feature = _choice(c, "feature")
        if c.get("num_feature_dimensions"):
            feature = f"{feature}, {c['num_feature_dimensions']} dimensions"
        sec.item("Method", method)
        sec.item("Feature", feature)
        sec.item("Distance", _choice(c, "distance_metric"))
        params = [f"{p.get('name')} = {p.get('value')}"
                  for p in _rows(meta, "_mdsho_clustering_parameter")
                  if p.get("clustering_id") == c.get("id")]
        sec.item("Parameters", ", ".join(params) or None)
        if c.get("atom_selection"):
            sec.item("Atoms", f"{c['atom_selection']} ({c.get('selection_syntax') or '?'})")
        if c.get("first_frame") or c.get("last_frame"):
            sec.item("Frames", f"{c.get('first_frame')}-{c.get('last_frame')}"
                     + (f", every {c['frame_stride']}" if c.get("frame_stride") else ""))
        sec.item("Fitted on", f"{c['fitted_frames']} frames drawn"
                 + (f" (seed {c['random_seed']})" if c.get("random_seed") else "")
                 if c.get("fitted_frames") else None)
        try:
            sec.item("Noise", _percent(float(c["noise_fraction"]))
                     if c.get("noise_fraction") is not None else None)
        except ValueError:
            pass
    if step is not None:
        sec.item("Clustering", step.get("details"))
        sec.item("Software", _software_text(software.get(step.get("software_id"))))
        if not c:
            sec.item("Feature", step.get("feature"))
        sec.item("Frames clustered", step.get("num_models_begin"))
        sec.item("Clusters found", step.get("num_models_end"))
    sec.item("Models deposited", str(len(ensembles)) if ensembles else None)
    if ensembles:
        sec.item("IHM method", ensembles[0].get("ensemble_clustering_method"))
    for r in steps:
        kind = (r.get("type") or "").lower()
        if kind == "validation":
            sec.item("Reference comparison", r.get("details"))
        elif kind == "rescore":
            sec.item("Reweighting", r.get("details"))
    rmsd = {}
    for r in steps:
        if (r.get("type") or "").lower() == "validation" and "RMSD" in (r.get("details") or ""):
            rmsd = {int(m): v for m, v in
                    re.findall(r"model (\d+) ([-0-9.]+) A\b", r.get("details") or "")}
    weighted = {r.get("ensemble_id"): r for r in _rows(meta, "_mdsho_ensemble")}
    for eid, r in weighted.items():
        if r.get("reference_rmsd") is not None:
            try:
                rmsd[int(data.ensemble_model.get(eid))] = _num(r["reference_rmsd"])
            except (TypeError, ValueError):
                pass
    models = _ensemble_models(meta)
    try:
        total = int(step.get("num_models_begin")) if step is not None else None
    except (TypeError, ValueError):
        total = None
    rows, highlight = [], None
    for e in ensembles:
        try:
            mid = int(models.get(e.get("ensemble_id")))
        except (TypeError, ValueError):
            mid = None
        frames = e.get("num_ensemble_models")
        try:
            share = _percent(int(frames) / total) if total else None
        except (TypeError, ValueError):
            share = None
        w = weighted.get(e.get("ensemble_id"), {})
        try:
            wpop = (_percent(float(w["weighted_population"]))
                    if w.get("weighted_population") else None)
        except ValueError:
            wpop = w.get("weighted_population")
        if mid is not None and mid == model:
            highlight = len(rows)
        rows.append([str(mid) if mid is not None else "?",
                     data.model_label(mid) if mid is not None else e.get("ensemble_name"),
                     frames, share, _num(e.get("ensemble_precision_value")),
                     rmsd.get(mid), wpop, _num(w.get("effective_frames"))])
    if rows:
        cols, rows = _drop_empty_columns(
            ["Model", "Name", "Frames", "Population", "Precision (Å)",
             "CA RMSD to reference (Å)", "Weighted population", "Effective frames"], rows, 3)
        sec.table("Clusters (precision: mean RMSD of the cluster's frames to its medoid)",
                  cols, rows, highlight)


def _info_modes(data, model, sec):
    sets = sorted(data.mode_sets.values(), key=lambda ms: (ms.scope != "global", ms.model, ms.id))
    if not sets:
        sec.note("This file has no essential modes (_mdsho_mode_set).")
        return
    overview, highlight = [], None
    for ms in sets:
        unit = "amu·Å²" if ms.mass_weighted else "Å²"
        if ms.scope == "cluster" and ms.model == model:
            highlight = len(overview)
        whose = ("all frames" if ms.scope == "global"
                 else f"model {ms.model}: {data.model_label(ms.model)}")
        overview.append([str(ms.id), ms.scope, whose,
                         ms.method + (" (mass-weighted)" if ms.mass_weighted else ""),
                         ms.selection, str(len(ms.keys)), _num(ms.n_frames),
                         _num(f"{ms.total_variance:.6g}", unit)
                         if np.isfinite(ms.total_variance) else None, str(ms.n_modes)])
    sec.table("Mode sets", *_drop_empty_columns(
        ["Set", "Scope", "Frames of", "Method", "Selection", "Atoms", "Frames",
         "Total variance", "Modes"], overview), highlight)
    for ms in sets:
        unit = "amu·Å²" if ms.mass_weighted else "Å²"
        rows, cumulative = [], 0.0
        for i in range(1, ms.n_modes + 1):
            frac = ms.variance_fraction[i - 1]
            cumulative += frac if np.isfinite(frac) else 0.0
            try:
                sd = f"{ms.sigma(i):.3g}"
            except ValueError:
                sd = None
            rows.append([str(i), f"{ms.eigenvalues[i - 1]:.6g}",
                         _percent(frac) if np.isfinite(frac) else None,
                         _percent(cumulative) if np.isfinite(frac) else None, sd])
        whose = ("global modes (all frames)" if ms.scope == "global"
                 else f"modes of model {ms.model} ({data.model_label(ms.model)})")
        mark = " - the chosen model" if ms.scope == "cluster" and ms.model == model else ""
        sec.table(f"Set {ms.id}: {whose}{mark}", *_drop_empty_columns(
            ["Mode", f"Eigenvalue ({unit})", "Variance", "Cumulative", "sd (Å)"], rows))


def _info_projection(data, model, sec):
    p = data.projection
    if p is None:
        sec.note("This file has no frame projections (_mdsho_projection).")
        return
    frames = p["frame"]
    n = len(frames)
    sec.item("Frames stored", str(n))
    if n:
        sec.item("Frame range", f"{frames.min()}-{frames.max()}")
    steps = np.diff(np.sort(frames))
    steps = steps[steps > 0]
    if len(steps):
        values, counts = np.unique(steps, return_counts=True)
        common = int(values[np.argmax(counts)])
        sec.item("Spacing", f"every {common} frames" if len(values) == 1
                 else f"mostly every {common} frames (not all evenly spaced)")
    t = p["time"][np.isfinite(p["time"])]
    if len(t):
        sec.item("Time range", f"{_num(f'{t.min() / 1000:.6g}')}-"
                               f"{_num(f'{t.max() / 1000:.6g}')} ns")
    n_axes = int(sum(np.isfinite(p["coords"][:, j]).any() for j in range(p["coords"].shape[1])))
    sec.item("Coordinates", f"along global modes 1-{n_axes}" if n_axes > 1
             else "along global mode 1" if n_axes == 1 else None)
    weights = p.get("weight")
    if weights is not None:
        sec.item("Weights", "yes: each frame is weighted at the reweighting's target state "
                            "(see Reweighting)")
    rows, highlight = [], None
    for m in [*data.models, 0]:
        mask = p["model"] == m
        if m == 0 and not mask.any():
            continue
        if m == model:
            highlight = len(rows)
        share = _percent(mask.mean()) if n else None
        wshare = (_percent(weights[mask].sum() / weights.sum())
                  if weights is not None and weights.sum() > 0 else None)
        rows.append([str(m) if m else "-", data.model_label(m) if m else "in no deposited cluster",
                     str(int(mask.sum())), share, wshare])
    sec.table("Frames per cluster", *_drop_empty_columns(
        ["Model", "Name", "Frames", "Share", "Weighted share"], rows, 4), highlight)


def _info_reweighting(data, model, sec):
    meta = data.meta
    rows = _rows(meta, "_mdsho_reweighting")
    if not rows:
        sec.note("Not in this file: its frames were not reweighted (no _mdsho_reweighting). "
                 "Replica-exchange runs reweighted to one state (MBAR) have this section.")
        return
    r = rows[0]
    step = next((p for p in _rows(meta, "_ihm_modeling_post_process")
                 if p.get("id") == r.get("post_process_id")), {})
    sim = next(iter(_rows(meta, "_mdsho_simulation")), {})
    sec.item("Method", _choice(r, "method"))
    sec.item("Software", _software_text(_software(meta).get(step.get("software_id"))))
    sec.item("Sampling", _choice(sim, "sampling_method"))
    sec.item("Energies from", r.get("energy_source"))
    sec.item("Target state", r.get("target_state"))
    sec.item("Reference temperature", _num(sim.get("temperature"), "K"))
    sec.item("States", r.get("num_states"))
    sec.item("Sections", r.get("num_sections"))
    sec.item("Frames read", step.get("num_models_begin"))
    sec.item("Frames used", step.get("num_models_end"))
    sec.item("Effective sample size", _num(r.get("effective_sample_size")))
    sec.item("Overlap (spectral gap)", _num(r.get("overlap_scalar")))
    sec.item("Smallest neighbour overlap", _num(r.get("min_neighbour_overlap")))
    sec.item("Details", r.get("details"))
    names = {e.get("ensemble_id"): e.get("ensemble_name")
             for e in _rows(meta, "_ihm_ensemble_info")}
    models = _ensemble_models(meta)
    pops, highlight = [], None
    for p in _rows(meta, "_mdsho_ensemble"):
        eid = p.get("ensemble_id")
        if p.get("weighted_population") is None:
            continue
        try:
            pop = _percent(float(p.get("weighted_population")))
        except (TypeError, ValueError):
            pop = p.get("weighted_population")
        if model is not None and str(model) == str(models.get(eid)):
            highlight = len(pops)
        pops.append([names.get(eid) or f"ensemble {eid}", models.get(eid), pop,
                     _num(p.get("effective_frames"))])
    if pops:
        sec.table("Weighted population at the target state", *_drop_empty_columns(
            ["Cluster", "Model", "Population", "Effective frames"], pops), highlight)


def _info_software(data, model, sec):
    rows = [[r.get("name"), r.get("version"), r.get("classification"), r.get("description"),
             Link(r["location"], r["location"]) if r.get("location") else None]
            for r in _rows(data.meta, "_software")]
    if not rows:
        sec.note("This file lists no software (_software).")
        return
    sec.table("Software", *_drop_empty_columns(
        ["Name", "Version", "Used for", "Description", "Website"], rows))


def _info_all(data, model, sec):
    tables, counts = data.all_tables()
    sec.note(f"Every category of the file. Loops of more than {ALL_DATA_ROWS} rows show only "
             "their items and size.")
    for cat, cols in tables.items():
        n = counts.get(cat, 0)
        items = list(cols)
        if n == 1:
            sec.table(cat, ["Item", "Value"], [[k, v[0] if v else None] for k, v in cols.items()])
        elif n > ALL_DATA_ROWS:
            sec.table(f"{cat}: {n} rows (not shown)", items, [])
        else:
            sec.table(f"{cat}: {n} rows", items,
                      [[cols[k][i] for k in items] for i in range(n)])


_BUILDERS = {"file": _info_file, "system": _info_system, "md": _info_md,
             "sources": _info_sources, "cluster": _info_cluster, "modes": _info_modes,
             "landscape": _info_projection, "reweighting": _info_reweighting,
             "software": _info_software, "all": _info_all}


def info_sections(data, model=None, keys=None):
    """The file information of an ``MdshoFile``, one dict per section::

        {"key", "title", "notes": [text], "items": [(label, value)],
         "tables": [{"title", "columns", "rows", "highlight"}]}

    ``keys``: the sections (``INFO_KEYS``), default all but "all" (which reads the whole
    file again). A value or table cell is text, a ``Link``, a list of these, or None.
    ``model``: the chosen model, whose rows are highlighted (Cluster, Modes, Landscape,
    Reweighting); None (the File Info windows): no row is.
    """
    names = dict(INFO_SECTIONS)
    keys = [k for k in INFO_KEYS if k != "all"] if keys is None else list(keys)
    out = []
    for key in keys:
        if key not in names:
            raise ValueError(f"no section {key!r} (one of {', '.join(INFO_KEYS)})")
        sec = _Section(key, names[key])
        _BUILDERS[key](data, model, sec)
        out.append(sec.as_dict())
    return out


def _cell_text(v):
    if v is None:
        return ""
    if isinstance(v, Link):
        return v.text if not v.url or v.url == v.text else f"{v.text} <{v.url}>"
    if isinstance(v, list):
        return ", ".join(_cell_text(x) for x in v)
    return str(v)


def _wrap(text, width):
    """Lines of ``text`` at most ``width`` long, never breaking a path, URL or word."""
    return textwrap.wrap(text, width, break_long_words=False, break_on_hyphens=False)


def section_text(section, width=100):
    """A section as plain text (the Log without HTML, PyMOL's output, Copy)."""
    title = section["title"]
    lines = [title, "=" * len(title)]
    for note in section["notes"]:
        lines.extend(_wrap(note, width))
    if section["items"]:
        w = max(len(label) for label, _ in section["items"])
        for label, value in section["items"]:
            text = _cell_text(value)
            wrapped = _wrap(text, max(width - w - 2, 20)) or [""]
            lines.append(f"{label:<{w}}  {wrapped[0]}")
            lines.extend(" " * (w + 2) + more for more in wrapped[1:])
    for t in section["tables"]:
        lines.append("")
        if t["title"]:
            lines.append(t["title"])
        cols, rows, mark = t["columns"], t["rows"], t["highlight"]
        cells = [[_cell_text(v) for v in r] for r in rows]
        if not rows:
            lines.append("  " + ", ".join(cols))
            continue
        widths = [max(len(c), *(len(r[i]) for r in cells)) for i, c in enumerate(cols)]
        if sum(widths) + 2 * len(cols) <= width:     # one line per row
            lines.append("  " + "  ".join(c.ljust(widths[i]) for i, c in enumerate(cols)).rstrip())
            for k, r in enumerate(cells):
                lead = "* " if k == mark else "  "
                lines.append(lead + "  ".join(v.ljust(widths[i])
                                              for i, v in enumerate(r)).rstrip())
        else:                                       # too wide: one line per value
            cw = max(len(c) for c in cols)
            for k, r in enumerate(cells):
                lead = "* " if k == mark else "  "
                for i, c in enumerate(cols):
                    if r[i]:
                        lines.append(f"{lead}{c:<{cw}}  {r[i]}")
                lines.append("")
            lines.pop()
    return "\n".join(lines)


HIGHLIGHT_STYLE = "background-color:#fff0b3;color:#000"
NOTE_STYLE = "color:#7a7975"


def _cell_html(v):
    if v is None:
        return ""
    if isinstance(v, Link):
        if not v.url:
            return html.escape(v.text)
        return f'<a href="{html.escape(v.url, quote=True)}">{html.escape(v.text)}</a>'
    if isinstance(v, list):
        return "<br>".join(_cell_html(x) for x in v)
    return html.escape(str(v)).replace("\n", "<br>")


def section_html(section, heading=False):
    """A section as HTML (tables and links: Qt's QTextBrowser and the ChimeraX Log)."""
    parts = [f"<h3>{html.escape(section['title'])}</h3>"] if heading else []
    for note in section["notes"]:
        parts.append(f'<p style="{NOTE_STYLE}"><i>{html.escape(note)}</i></p>')
    if section["items"]:
        parts.append('<table cellspacing="0" cellpadding="3">')
        for label, value in section["items"]:
            parts.append(f'<tr><td valign="top" style="white-space:nowrap"><b>'
                         f'{html.escape(label)}</b></td><td>{_cell_html(value)}</td></tr>')
        parts.append("</table>")
    for t in section["tables"]:
        if t["title"]:
            parts.append(f"<p><b>{html.escape(t['title'])}</b></p>")
        parts.append('<table border="1" cellspacing="0" cellpadding="3" '
                     'style="border-collapse:collapse">')
        parts.append("<tr>" + "".join(f"<th>{html.escape(c)}</th>" for c in t["columns"])
                     + "</tr>")
        for k, r in enumerate(t["rows"]):
            style = f' style="{HIGHLIGHT_STYLE}"' if k == t["highlight"] else ""
            parts.append(f"<tr{style}>" + "".join(f'<td valign="top">{_cell_html(v)}</td>'
                                                  for v in r) + "</tr>")
        parts.append("</table>")
    return "\n".join(parts)
