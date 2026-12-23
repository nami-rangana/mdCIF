"""python-ihm classes, dumper and handlers for the ``_mdsho_`` categories.

The extension data hang off an ``ihm.System`` as ``ihm_ext.extension(system)``, an
:class:`MdshoExtension` holding records that refer to python-ihm objects, never to IDs:

* :class:`Simulation` -> an ``ihm.protocol.Step`` (and its :class:`ForceField` rows);
* :class:`Clustering` -> an ``ihm.analysis.ClusterStep``;
* :class:`Reweighting` -> an ``ihm.analysis.RescoreStep``;
* :class:`EnsembleInfo` -> an ``ihm.model.Ensemble``;
* :class:`ModeSetRecord` -> an ``ihm.model.Ensemble`` (or None for the global set) and its
  atoms as ``ihm.Atom`` objects (chain, residue, atom name);
* :class:`Projection` -> the ``ihm.model.Ensemble`` of each frame.

:class:`MdshoDumper` writes every key from the referenced object's ``_id`` after python-ihm
has assigned it, and refuses objects that are not part of the system, as python-ihm's own
dumpers do; it also checks every value against the dictionary (vocabulary, range, 'other'
with a description). The handlers (:data:`HANDLERS`) resolve keys through the reader's ID
mappers, so a file whose models, atoms or ensembles are written in another order reads
back to the same objects.

The items of each record are those of its dictionary category (``vocab.items()``): a
record's attributes are the category's keywords, minus the keys the dumper derives.
"""

from __future__ import annotations

import math
from collections import OrderedDict

import ihm
import ihm.analysis
import ihm.dumper
import ihm.format_bcif
import ihm.reader
import numpy as np

from . import vocab


class MdshoExtension:
    """All ``_mdsho_`` data of one system."""

    def __init__(self):
        self.simulations: list[Simulation] = []
        self.clusterings: list[Clustering] = []
        self.ensemble_info: list[EnsembleInfo] = []
        self.mode_sets: list[ModeSetRecord] = []
        self.projection: Projection | None = None
        self.reweightings: list[Reweighting] = []

    def __bool__(self):
        return bool(self.simulations or self.clusterings or self.ensemble_info
                    or self.mode_sets or self.projection is not None or self.reweightings)

    def info_for(self, ensemble) -> EnsembleInfo | None:
        return next((e for e in self.ensemble_info if e.ensemble is ensemble), None)

    @property
    def global_mode_set(self) -> ModeSetRecord | None:
        return next((m for m in self.mode_sets if m.ensemble is None), None)

    def mode_set_for(self, ensemble) -> ModeSetRecord | None:
        return next((m for m in self.mode_sets if m.ensemble is ensemble), None)


def extension(system) -> MdshoExtension:
    """The :class:`MdshoExtension` of ``system`` (created empty on first use)."""
    ext = system.__dict__.get("mdsho")
    if ext is None:
        ext = system.mdsho = MdshoExtension()
    return ext


# ------------------------------------------------------------------ records

def _category_items(category):
    return [it for it in vocab.items().values() if it.category == category]


class _Record:
    """A row of ``category``; its value items are attributes named as in the dictionary."""

    category = ""
    keys: tuple[str, ...] = ()     # items the dumper derives (IDs, references)

    def __init__(self, **values):
        allowed = self.value_items()
        unknown = sorted(set(values) - set(allowed))
        if unknown:
            raise TypeError(f"{type(self).__name__}: _{self.category} has no item "
                            f"{', '.join(unknown)} (items: {', '.join(allowed)})")
        for k in allowed:
            setattr(self, k, values.get(k))

    @classmethod
    def value_items(cls) -> list[str]:
        return [it.keyword for it in _category_items(cls.category) if it.keyword not in cls.keys]

    def values(self) -> dict:
        return {k: getattr(self, k) for k in self.value_items()}

    def __repr__(self):
        shown = ", ".join(f"{k}={v!r}" for k, v in self.values().items() if v is not None)
        return f"{type(self).__name__}({shown})"


class ForceField(_Record):
    """One force field of a simulation: ``name`` from the dictionary, ``details`` 'none' or a
    description (required for 'other')."""

    category = "mdsho_force_field"
    keys = ("simulation_id", "ordinal")

    def __init__(self, name, details=vocab.NONE):
        super().__init__(name=name, details=details)


class Simulation(_Record):
    """Conditions of an MD step (``step``: ``ihm.protocol.Step``) in Amber units."""

    category = "mdsho_simulation"
    keys = ("id", "protocol_id", "step_id")

    def __init__(self, step, force_fields=(), **values):
        super().__init__(**values)
        self.step = step
        self.force_fields = list(force_fields)


class Clustering(_Record):
    """How the frames were clustered (``post_process``: ``ihm.analysis.ClusterStep``);
    ``parameters`` maps the algorithm's parameter names to values."""

    category = "mdsho_clustering"
    keys = ("id", "post_process_id")

    def __init__(self, post_process, parameters=None, **values):
        super().__init__(**values)
        self.post_process = post_process
        self.parameters = OrderedDict(parameters or {})


class Reweighting(_Record):
    """How frames from several states were weighted (``post_process``: ``RescoreStep``)."""

    category = "mdsho_reweighting"
    keys = ("id", "post_process_id")

    def __init__(self, post_process, **values):
        super().__init__(**values)
        self.post_process = post_process


class EnsembleInfo(_Record):
    """Items of a cluster (``ensemble``: ``ihm.model.Ensemble``) that IHM has no place for."""

    category = "mdsho_ensemble"
    keys = ("ensemble_id",)

    def __init__(self, ensemble, **values):
        super().__init__(**values)
        self.ensemble = ensemble


class ModeSetRecord(_Record):
    """Essential modes of a cluster (``ensemble``) or of all frames (``ensemble`` None).

    ``atoms``: ``ihm.Atom`` objects (``asym.residue(seq_id).atom(name)``), in the order of the
    rows of ``eigenvectors`` (``(k, n_atoms, 3)``, unit vectors, mode 1 largest) and
    ``origin`` (``(n_atoms, 3)`` or None); ``eigenvalues`` ``(k,)``.
    """

    category = "mdsho_mode_set"
    keys = ("id", "ensemble_id")

    def __init__(self, ensemble, atoms, eigenvalues, eigenvectors, origin=None, **values):
        super().__init__(**values)
        self.ensemble = ensemble
        self.atoms = list(atoms)
        self.eigenvalues = np.asarray(eigenvalues, dtype=float)
        self.eigenvectors = np.asarray(eigenvectors, dtype=float)
        self.origin = None if origin is None else np.asarray(origin, dtype=float)
        if self.eigenvectors.shape != (len(self.eigenvalues), len(self.atoms), 3):
            raise ValueError(f"mode set: eigenvectors {self.eigenvectors.shape} do not match "
                             f"{len(self.eigenvalues)} modes x {len(self.atoms)} atoms x 3")
        if self.origin is not None and self.origin.shape != (len(self.atoms), 3):
            raise ValueError(f"mode set: origin {self.origin.shape} does not match "
                             f"{len(self.atoms)} atoms")


class Projection:
    """Frames on global modes 1-3: ``frames`` (int), ``times`` (ps, NaN = unknown),
    ``ensembles`` (``ihm.model.Ensemble`` or None per frame), ``coords`` ``(n, <=3)`` and
    ``weights`` (None when all frames count equally)."""

    category = "mdsho_projection"

    def __init__(self, frames, coords, ensembles, times=None, weights=None):
        self.frames = np.asarray(frames, dtype=int)
        self.coords = np.asarray(coords, dtype=float).reshape(len(self.frames), -1)
        self.ensembles = list(ensembles)
        self.times = None if times is None else np.asarray(times, dtype=float)
        self.weights = None if weights is None else np.asarray(weights, dtype=float)
        n = len(self.frames)
        if len(self.ensembles) != n or (self.times is not None and len(self.times) != n) \
                or (self.weights is not None and len(self.weights) != n):
            raise ValueError("projection: frames, ensembles, times and weights differ in length")


# ------------------------------------------------------------------ value checks

def check_record(rec: _Record, where: str) -> list[str]:
    """Problems with the values of ``rec`` against the dictionary (vocabulary, ranges, types,
    mandatory items, 'other' with a description)."""
    problems = []
    for it in _category_items(rec.category):
        if it.keyword in rec.keys:
            continue
        v = getattr(rec, it.keyword)
        if v is None:
            if it.mandatory:
                problems.append(f"{where}: {it.name} is mandatory")
            continue
        if it.type == "int":
            if isinstance(v, bool) or not float(v).is_integer():
                problems.append(f"{where}: {it.name} = {v!r} is not an integer")
                continue
        if it.type in ("int", "float"):
            try:
                x = float(v)
            except (TypeError, ValueError):
                problems.append(f"{where}: {it.name} = {v!r} is not a number")
                continue
            if not math.isfinite(x):
                problems.append(f"{where}: {it.name} = {v!r} is not finite")
            elif not it.in_range(x):
                problems.append(f"{where}: {it.name} = {v!r} is out of range "
                                f"{_describe_range(it)}")
        if it.enumeration:
            if v not in it.enumeration:
                problems.append(f"{where}: {it.name} = {v!r} is not an accepted value "
                                f"({', '.join(it.enumeration)})")
            elif v == vocab.OTHER and it.details_item:
                d = getattr(rec, it.details_item.split(".", 1)[1], None)
                if not d or str(d).strip().lower() in (vocab.NONE, "?", "."):
                    problems.append(f"{where}: {it.name} is 'other' but {it.details_item} "
                                    "does not describe it")
    return problems


def _describe_range(it):
    parts = []
    for lo, hi in it.ranges:
        if lo == hi and lo is not None:
            parts.append(f"= {lo:g}")
        else:
            parts.append(f"({'-inf' if lo is None else f'{lo:g}'}, "
                         f"{'inf' if hi is None else f'{hi:g}'})")
    return " or ".join(parts)


# ------------------------------------------------------------------ dumper

def _number(writer, value, digits=7, fixed=None):
    """A float for BinaryCIF; for mmCIF a string with enough digits (python-ihm writes 3
    decimals, too coarse for unit vectors or picosecond timesteps)."""
    if value is None:
        return None
    v = float(value)
    if not math.isfinite(v):
        return None
    if isinstance(writer, ihm.format_bcif.BinaryCifWriter):
        return v
    if fixed is not None:
        return f"{v:.{fixed}f}"
    if v != 0 and (abs(v) < 1e-4 or abs(v) >= 1e15):
        return f"{v:.{min(digits, 8)}g}"
    return np.format_float_positional(v, precision=digits, unique=True, fractional=False,
                                      trim="-")


def _row_values(writer, rec: _Record) -> dict:
    out = {}
    for it in _category_items(rec.category):
        if it.keyword in rec.keys:
            continue
        v = getattr(rec, it.keyword)
        if v is None:
            out[it.keyword] = None
        elif it.type == "int":
            out[it.keyword] = int(v)
        elif it.type == "float":
            out[it.keyword] = _number(writer, v)
        else:
            out[it.keyword] = str(v)
    return out


def _loop(writer, category, rows):
    """Write ``rows`` (dicts) with the category's items, in dictionary order, leaving out
    items with no value in any row."""
    if not rows:
        return
    names = [it.keyword for it in _category_items(category)]
    used = [n for n in names if any(r.get(n) is not None for r in rows)]
    with writer.loop("_" + category, used) as lp:
        for r in rows:
            lp.write(**{k: r.get(k) for k in used})


class MdshoDumper(ihm.dumper.Dumper):
    """Writes the ``_mdsho_`` categories of :func:`extension` (system)."""

    def finalize(self, system):
        ext = system.__dict__.get("mdsho")
        if not ext:
            return
        problems = []
        steps = {id(s): p for p in system._all_protocols() for s in p.steps}
        post = {id(s): s for s in system._all_analysis_steps()}
        ensembles = {id(e) for e in system.ensembles}
        asyms = {id(a) for a in system.asym_units}

        def need(obj, table, what):
            if id(obj) not in table:
                problems.append(f"{what} is not part of the system (add it before writing)")

        for i, sim in enumerate(ext.simulations, 1):
            sim._id = i
            need(sim.step, steps, f"simulation {i}: its protocol step")
            sim._protocol = steps.get(id(sim.step))
            problems += check_record(sim, f"simulation {i}")
            for j, ff in enumerate(sim.force_fields, 1):
                problems += check_record(ff, f"simulation {i} force field {j}")
        for i, c in enumerate(ext.clusterings, 1):
            c._id = i
            need(c.post_process, post, f"clustering {i}: its post-processing step")
            if not isinstance(c.post_process, ihm.analysis.ClusterStep):
                problems.append(f"clustering {i}: the post-processing step is not a cluster step")
            problems += check_record(c, f"clustering {i}")
        for i, r in enumerate(ext.reweightings, 1):
            r._id = i
            need(r.post_process, post, f"reweighting {i}: its post-processing step")
            if not isinstance(r.post_process, ihm.analysis.RescoreStep):
                problems.append(f"reweighting {i}: the post-processing step is not a rescore step")
            problems += check_record(r, f"reweighting {i}")
        seen = set()
        for e in ext.ensemble_info:
            need(e.ensemble, ensembles, "ensemble info: its ensemble")
            if id(e.ensemble) in seen:
                problems.append("ensemble info: two rows for one ensemble")
            seen.add(id(e.ensemble))
            problems += check_record(e, "ensemble info")
        seen = set()
        for i, m in enumerate(ext.mode_sets, 1):
            m._id = i
            if m.ensemble is not None:
                need(m.ensemble, ensembles, f"mode set {i}: its ensemble")
            if id(m.ensemble) in seen:
                problems.append(f"mode set {i}: a second mode set for the same "
                                f"{'ensemble' if m.ensemble is not None else 'global scope'}")
            seen.add(id(m.ensemble))
            for a in {id(a.asym): a.asym for a in m.atoms}.values():
                need(a, asyms, f"mode set {i}: atom chain {getattr(a, 'id', a)}")
            keys = [(id(a.asym), a.seq_id, a.id) for a in m.atoms]
            if len(set(keys)) != len(keys):
                problems.append(f"mode set {i}: an atom appears twice")
            problems += check_record(m, f"mode set {i}")
        p = ext.projection
        if p is not None:
            for e in {id(e): e for e in p.ensembles if e is not None}.values():
                need(e, ensembles, "projection: an ensemble")
            if len(set(p.frames.tolist())) != len(p.frames):
                problems.append("projection: a frame appears twice")
            if ext.global_mode_set is None:
                problems.append("projection without a global mode set")
        if problems:
            raise ValueError("cannot write the _mdsho_ categories:\n  " + "\n  ".join(problems))

    def dump(self, system, writer):
        ext = system.__dict__.get("mdsho")
        if not ext:
            return
        _loop(writer, "mdsho_simulation", [
            dict(id=s._id, protocol_id=s._protocol._id, step_id=s.step._id,
                 **_row_values(writer, s)) for s in ext.simulations])
        _loop(writer, "mdsho_force_field", [
            dict(simulation_id=s._id, ordinal=j, **_row_values(writer, ff))
            for s in ext.simulations for j, ff in enumerate(s.force_fields, 1)])
        _loop(writer, "mdsho_clustering", [
            dict(id=c._id, post_process_id=c.post_process._id, **_row_values(writer, c))
            for c in ext.clusterings])
        _loop(writer, "mdsho_clustering_parameter", [
            dict(clustering_id=c._id, name=str(k), value=_param(v))
            for c in ext.clusterings for k, v in c.parameters.items() if v is not None])
        _loop(writer, "mdsho_ensemble", [
            dict(ensemble_id=e.ensemble._id, **_row_values(writer, e))
            for e in sorted(ext.ensemble_info, key=lambda e: int(e.ensemble._id))])
        self._dump_modes(ext, writer)
        self._dump_projection(ext, writer)
        _loop(writer, "mdsho_reweighting", [
            dict(id=r._id, post_process_id=r.post_process._id, **_row_values(writer, r))
            for r in ext.reweightings])

    @staticmethod
    def _dump_modes(ext, writer):
        if not ext.mode_sets:
            return
        _loop(writer, "mdsho_mode_set", [
            dict(id=m._id, ensemble_id=m.ensemble._id if m.ensemble is not None else None,
                 **{**_row_values(writer, m),
                    "total_variance": _number(writer, m.total_variance, 7)})
            for m in ext.mode_sets])
        modes, vectors, origins = [], [], []
        mode_id = 0
        for m in ext.mode_sets:
            for k in range(len(m.eigenvalues)):  # largest eigenvalue first
                mode_id += 1
                modes.append(dict(id=mode_id, mode_set_id=m._id,
                                  eigenvalue=_number(writer, m.eigenvalues[k], 7)))
                for a, (dx, dy, dz) in zip(m.atoms, m.eigenvectors[k], strict=True):
                    vectors.append(dict(mode_id=mode_id, asym_id=a.asym._id, seq_id=a.seq_id,
                                        atom_id=a.id, dx=_number(writer, dx, 6),
                                        dy=_number(writer, dy, 6), dz=_number(writer, dz, 6)))
            if m.origin is not None:
                for a, (x, y, z) in zip(m.atoms, m.origin, strict=True):
                    origins.append(dict(mode_set_id=m._id, asym_id=a.asym._id, seq_id=a.seq_id,
                                        atom_id=a.id, x=_number(writer, x, fixed=3),
                                        y=_number(writer, y, fixed=3),
                                        z=_number(writer, z, fixed=3)))
        _loop(writer, "mdsho_mode", modes)
        _loop(writer, "mdsho_mode_vector", vectors)
        _loop(writer, "mdsho_mode_origin", origins)

    @staticmethod
    def _dump_projection(ext, writer):
        p = ext.projection
        if p is None:
            return
        rows = []
        for i in np.argsort(p.frames, kind="stable"):
            c = [p.coords[i, j] if j < p.coords.shape[1] else None for j in range(3)]
            rows.append(dict(
                frame=int(p.frames[i]),
                time=_number(writer, p.times[i]) if p.times is not None else None,
                ensemble_id=p.ensembles[i]._id if p.ensembles[i] is not None else None,
                proj_1=_number(writer, c[0], fixed=3), proj_2=_number(writer, c[1], fixed=3),
                proj_3=_number(writer, c[2], fixed=3),
                weight=_number(writer, p.weights[i], 6) if p.weights is not None else None))
        _loop(writer, "mdsho_projection", rows)


def _param(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return np.format_float_positional(v, precision=10, unique=True, fractional=False,
                                          trim="-")
    return str(v)


DUMPERS = [MdshoDumper]

DICTIONARY_URL = ("https://raw.githubusercontent.com/nami-rangana/mdCIF/main/src/mdsho/"
                  "dictionary/mdsho_ext.dic")


class _Rows_of(list):
    """Stands in for a writer: collects the rows another dumper writes."""

    def category(self, name):
        return self

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def write(self, **row):
        self.append(row)


class AuditConformDumper(ihm.dumper._AuditConformDumper):
    """``_audit_conform``: python-ihm's IHMCIF row, then the MDShO dictionary's, so that the
    file names every dictionary it follows (the category is keyed by dict_name and
    dict_version, so it takes one row per dictionary)."""

    def dump(self, system, writer):
        rows = _Rows_of()
        super().dump(system, rows)
        rows.append({"dict_name": vocab.DICTIONARY.name,
                     "dict_version": vocab.dictionary_version(),
                     "dict_location": DICTIONARY_URL})
        with writer.loop("_audit_conform",
                         ["dict_name", "dict_version", "dict_location"]) as lp:
            for row in rows:
                lp.write(**row)


class MdshoVariant(ihm.dumper.IHMVariant):
    """python-ihm's IHM output with :class:`AuditConformDumper` in place of its own."""

    _dumpers = [AuditConformDumper if d is ihm.dumper._AuditConformDumper else d
                for d in ihm.dumper.IHMVariant._dumpers]


# ------------------------------------------------------------------ handlers

class _Rows:
    """Rows of the ``_mdsho_`` categories of one data block, resolved once all are read."""

    def __init__(self):
        self.by_category: dict[str, list[dict]] = {}
        self.resolved = False


def _rows(sysr) -> _Rows:
    r = sysr.__dict__.get("_mdsho_rows")
    if r is None:
        r = sysr._mdsho_rows = _Rows()
    return r


def _make_handler(category, read_as=None):
    """Handler of ``_<category>``; with ``read_as``, of the category of that name in the
    file (``mdcif_simulation`` for ``mdsho_simulation``: files written before the rename),
    whose rows are kept as rows of ``category``."""
    items = _category_items(category)
    reference = {it.keyword for it in items if it.parent} | {"id"}

    class _Handler(ihm.reader.Handler):
        # '?' is read as None like '.': mdsho never writes unknown values
        unknown = None

        def __call__(self, *args):
            _rows(self.sysr).by_category.setdefault(category, []).append(
                dict(zip(self._keys, args, strict=True)))

        def finalize(self):
            rows = _rows(self.sysr)
            if not rows.resolved:
                rows.resolved = True
                _resolve(self.sysr, rows.by_category)

    _Handler.__name__ = _Handler.__qualname__ = \
        "".join(w.title() for w in category.split("_")) + "Handler"
    _Handler.category = "_" + (read_as or category)
    _Handler._keys = [it.keyword for it in items]
    # keys and references stay strings, as python-ihm stores the IDs it maps
    _Handler._int_keys = frozenset(it.keyword for it in items
                                   if it.type == "int" and it.keyword not in reference)
    _Handler._float_keys = frozenset(it.keyword for it in items if it.type == "float")
    return _Handler


CATEGORIES = ("mdsho_simulation", "mdsho_force_field", "mdsho_clustering",
              "mdsho_clustering_parameter", "mdsho_ensemble", "mdsho_mode_set", "mdsho_mode",
              "mdsho_mode_vector", "mdsho_mode_origin", "mdsho_projection", "mdsho_reweighting")
# The prefix of the extension's categories, and the one files had before the rename to
# MDShO (mdCIF 1.0 and draft 0.5); ``mdsho upgrade`` converts those files.
PREFIX, OLD_PREFIX = "mdsho", "mdcif"
# mdCIF 1.0 tables, read as the MDShO ones they are (the same items under the old prefix)
RENAMED_HANDLERS = [_make_handler(c, read_as=OLD_PREFIX + c[len(PREFIX):]) for c in CATEGORIES]


class LegacyFileError(ValueError):
    """A file written before MDShO 1.0: ``_mdcif_`` tables (mdCIF 1.0 or draft 0.5), or a
    draft-0.5 layout. Convert it with ``mdsho upgrade``."""


UPGRADE_HINT = "convert it with `mdsho upgrade OLD.cif -o NEW.cif`"


def _old_prefix_handler(category):
    """Refuses a file with ``_mdcif_<category>`` rows (written before the rename)."""

    class _Old(ihm.reader.Handler):
        def __call__(self, *args):
            raise LegacyFileError(
                f"this file has _{category} tables: it was written before the rename of "
                f"mdCIF to MDShO; {UPGRADE_HINT}")

    _Old.category = "_" + category
    _Old._keys = []
    _Old.__name__ = _Old.__qualname__ = \
        "Old" + "".join(w.title() for w in category.split("_")) + "Handler"
    return _Old


OLD_PREFIX_HANDLERS = [_old_prefix_handler(OLD_PREFIX + c[len(PREFIX):])
                       for c in (*CATEGORIES, "mdsho_ensemble_population")]
HANDLERS = [_make_handler(c) for c in CATEGORIES] + OLD_PREFIX_HANDLERS


def _values(rec_cls, row):
    """The item values of a row; floats to the 7 significant digits mdsho writes (BinaryCIF
    stores float32, whose 0.004 reads back as 0.004000000189989805)."""
    out = {}
    for k in rec_cls.value_items():
        v = row.get(k)
        if isinstance(v, float) and math.isfinite(v):
            v = float(f"{v:.7g}")
        out[k] = v
    return out


def _check_version(rows):
    old = []
    if any(r.get("step_id") is None for r in rows.get("mdsho_simulation", [])):
        old.append("_mdsho_simulation without step_id")
    if any(r.get("asym_id") is None for r in rows.get("mdsho_mode_vector", [])):
        old.append("_mdsho_mode_vector atoms given as _atom_site.id")
    if old:
        raise LegacyFileError(
            f"this file was written before MDShO 1.0 ({'; '.join(old)}); {UPGRADE_HINT}")


def _resolve(sysr, rows):
    """Turn the rows read into records attached to python-ihm objects."""
    _check_version(rows)
    ext = extension(sysr.system)
    problems = []

    def lookup(mapper, key, what):
        obj = mapper._obj_by_id.get(key) if key is not None else None
        if obj is None and key is not None:
            problems.append(f"{what} {key} is not in the file")
        return obj

    sims = {}
    for row in rows.get("mdsho_simulation", []):
        p = lookup(sysr.protocols, row["protocol_id"], "_mdsho_simulation: protocol")
        step = None
        if p is not None:
            step = next((s for s in p.steps if str(s._id) == str(row["step_id"])), None)
            if step is None:
                problems.append(f"_mdsho_simulation: protocol {row['protocol_id']} has no "
                                f"step {row['step_id']}")
        sim = Simulation(step, **_values(Simulation, row))
        sim._id = row["id"]
        sims[row["id"]] = sim
        ext.simulations.append(sim)
    for row in sorted(rows.get("mdsho_force_field", []), key=lambda r: int(r["ordinal"])):
        sim = sims.get(row["simulation_id"])
        if sim is None:
            problems.append(f"_mdsho_force_field: simulation {row['simulation_id']} is not "
                            "in the file")
            continue
        sim.force_fields.append(ForceField(row["name"], row["details"]))

    def post_process(row, cat):
        return lookup(sysr.analysis_steps, row["post_process_id"],
                      f"{cat}: post-processing step")

    clusterings = {}
    for row in rows.get("mdsho_clustering", []):
        c = Clustering(post_process(row, "_mdsho_clustering"), **_values(Clustering, row))
        c._id = row["id"]
        clusterings[row["id"]] = c
        ext.clusterings.append(c)
    for row in rows.get("mdsho_clustering_parameter", []):
        c = clusterings.get(row["clustering_id"])
        if c is None:
            problems.append(f"_mdsho_clustering_parameter: clustering {row['clustering_id']} "
                            "is not in the file")
            continue
        c.parameters[row["name"]] = row["value"]
    for row in rows.get("mdsho_reweighting", []):
        r = Reweighting(post_process(row, "_mdsho_reweighting"), **_values(Reweighting, row))
        r._id = row["id"]
        ext.reweightings.append(r)

    def ensemble(key, what):
        return lookup(sysr.ensembles, key, f"{what}: ensemble")

    for row in rows.get("mdsho_ensemble", []):
        ext.ensemble_info.append(EnsembleInfo(ensemble(row["ensemble_id"], "_mdsho_ensemble"),
                                              **_values(EnsembleInfo, row)))

    # the atoms of the deposited models, in model order: a mode atom must be one of them,
    # and a set's atoms are put in this order whatever the order of the rows
    atom_order = {}
    for model in sysr.models._obj_by_id.values():
        for a in model.get_atoms():
            asym = getattr(a.asym_unit, "_id", None)
            atom_order.setdefault((str(asym), str(a.seq_id), a.atom_id), len(atom_order))
    atom_cache = {}

    def atom(row, what):
        key = (str(row["asym_id"]), str(int(row["seq_id"])), row["atom_id"])
        if key not in atom_cache:
            asym = lookup(sysr.asym_units, row["asym_id"], f"{what}: chain")
            if asym is not None and atom_order and key not in atom_order:
                problems.append(f"{what}: atom {' '.join(key)} is not in the deposited models")
                asym = None
            atom_cache[key] = None if asym is None else \
                asym.residue(int(row["seq_id"])).atom(row["atom_id"])
        return key, atom_cache[key]

    modes_of = {}
    for row in rows.get("mdsho_mode", []):
        modes_of.setdefault(row["mode_set_id"], []).append(row)
    vectors_of = {}
    for row in rows.get("mdsho_mode_vector", []):
        vectors_of.setdefault(row["mode_id"], []).append(row)
    origin_of = {}
    for row in rows.get("mdsho_mode_origin", []):
        origin_of.setdefault(row["mode_set_id"], []).append(row)
    set_ids = {row["id"] for row in rows.get("mdsho_mode_set", [])}
    for sid in set(modes_of) - set_ids:
        problems.append(f"_mdsho_mode: mode set {sid} is not in the file")
    for row in rows.get("mdsho_mode_set", []):
        sid = row["id"]
        ens = None if row["ensemble_id"] is None else \
            ensemble(row["ensemble_id"], f"_mdsho_mode_set {sid}")
        # mode 1 = largest eigenvalue
        mrows = sorted(modes_of.get(sid, []), key=lambda r: (-r["eigenvalue"], r["id"]))
        keys, atoms, vecs = None, None, []
        for m in mrows:
            comp = vectors_of.get(m["id"], [])
            resolved = [atom(r, f"_mdsho_mode_vector of mode {m['id']}") for r in comp]
            if any(a is None for _, a in resolved):
                continue
            k = [key for key, _ in resolved]
            if keys is None:
                ordered = sorted(resolved, key=lambda ka: atom_order.get(ka[0], 0))
                keys, atoms = [key for key, _ in ordered], [a for _, a in ordered]
            if set(k) != set(keys) or len(k) != len(keys):
                problems.append(f"_mdsho_mode_set {sid}: modes {mrows[0]['id']} and {m['id']} "
                                "have vectors on different atoms")
                continue
            order = {key: i for i, key in enumerate(k)}
            vecs.append([[comp[order[key]][c] for c in ("dx", "dy", "dz")] for key in keys])
        origin = None
        if sid in origin_of:
            orow = {(str(r["asym_id"]), str(int(r["seq_id"])), r["atom_id"]): r
                    for r in origin_of[sid]}
            if keys is None or set(orow) != set(keys):
                problems.append(f"_mdsho_mode_set {sid}: origin and vectors use different atoms")
            else:
                origin = [[orow[key][c] for c in ("x", "y", "z")] for key in keys]
        if problems:
            continue
        n_atoms = len(keys or [])
        ms = ModeSetRecord(ens, atoms or [], [m["eigenvalue"] for m in mrows],
                           np.asarray(vecs, dtype=float).reshape(len(vecs), n_atoms, 3),
                           origin, **_values(ModeSetRecord, row))
        ms._id = sid
        ms.mode_ids = [m["id"] for m in mrows]
        ext.mode_sets.append(ms)

    prow = sorted(rows.get("mdsho_projection", []), key=lambda r: int(r["frame"]))
    if prow:
        def f(v):
            return np.nan if v is None else v
        ens = [None if r["ensemble_id"] is None else ensemble(r["ensemble_id"],
                                                               "_mdsho_projection")
               for r in prow]
        weights = [r.get("weight") for r in prow]
        ext.projection = Projection(
            frames=[int(r["frame"]) for r in prow],
            coords=[[f(r["proj_1"]), f(r["proj_2"]), f(r["proj_3"])] for r in prow],
            ensembles=ens, times=[f(r.get("time")) for r in prow],
            weights=None if all(w is None for w in weights) else [f(w) for w in weights])
    if problems:
        raise ValueError("mdsho keys do not resolve:\n  " + "\n  ".join(problems))
