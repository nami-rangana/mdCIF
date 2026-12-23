"""Validate MDShO files: dictionaries, data rules and procedural rules.

1. **Dictionaries.** mmcif_pdbx_v50.dic (from mmcif.wwpdb.org) and mmcif_ihm.dic (from
   IHMCIF on GitHub), downloaded once per python-ihm version and cached, plus the mdsho
   extension dictionary (``mdsho/dictionary/mdsho_ext.dic``), read with
   ``ihm.dictionary.read`` and combined. The validator checks mandatory items, enumerations,
   item types and parent-child links.
2. **Data rules.** ``mdsho_data_rules.cif`` and ``mdsho_data_rules_generated.cif`` in the
   form python-ihm's ``ihm.data_rules`` reads (python-ihm after 2.13; until it is released,
   python-ihm from git, see environment.yml). Without that module the same value checks
   (ranges, 'other' needs a description) run on the records read by mdsho, and the
   cross-category rules are reported as skipped.
3. **Procedural rules.** Rules of family ``procedural`` name a function of this module in
   ``procedural_method`` (``mdsho.validate:unit_vectors``); ihm.data_rules skips them and
   :data:`PROCEDURES` runs them: unit vectors, orthonormal global modes, mode atoms that
   exist in the models, standard masses for quasi-harmonic atoms.

:func:`validate_mdsho` raises :class:`MdshoValidationError` listing every error; warnings
(rules of severity WARNING or INFO) are returned.
"""

from __future__ import annotations

import importlib.util
import os
import urllib.request
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import vocab

# IHM comes from IHMCIF's dist/, the dictionary python-ihm writes against: the copy on
# mmcif.wwpdb.org can lag a release behind (python-ihm 2.12 writes
# _pdbx_poly_seq_scheme.ihm_model_id_list, new in IHM 1.29, while wwpdb still had 1.28).
DICTIONARY_URLS = {
    "mmcif_pdbx_v50.dic": "https://mmcif.wwpdb.org/dictionaries/ascii/mmcif_pdbx_v50.dic",
    "mmcif_ihm.dic": "https://raw.githubusercontent.com/ihmwg/IHMCIF/master/dist/mmcif_ihm.dic",
}
EXTENSION_DICTIONARY = vocab.DICTIONARY
RULE_FILES = (vocab.RULES, vocab.RULES.with_name("mdsho_data_rules_generated.cif"))


class MdshoValidationError(Exception):
    """All problems found in a file, one per line; ``warnings`` lists the non-fatal ones."""

    def __init__(self, problems, warnings=()):
        self.problems = list(problems)
        self.warnings = list(warnings)
        super().__init__("\n".join(self.problems))


@dataclass
class ValidationReport:
    """What :func:`validate_mdsho` found besides errors."""

    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    rules_checked: int = 0


def cache_dir():
    base = os.environ.get("MDSHO_CACHE") or Path.home() / ".cache" / "mdsho"
    path = Path(base) / "dictionaries"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _dictionary(name):
    import ihm

    # one copy per python-ihm version: a newer python-ihm may write items that only a newer
    # dictionary defines, so a cached older one must not be reused after an upgrade
    path = cache_dir() / f"python-ihm-{ihm.__version__}" / name
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        with urllib.request.urlopen(DICTIONARY_URLS[name], timeout=300) as r:
            path.write_bytes(r.read())
    return path


def _resolve_extension_types(combined, extension_path):
    """Give the extension's items the item types of the combined dictionary.

    ``ihm.dictionary.read`` resolves an item's type only against the ``_item_type_list`` of
    the same file, which an extension dictionary does not repeat; without this, MDShO items
    would get no type check and their enumerations would compare case-sensitively whatever
    their type.
    """
    import gemmi

    block = gemmi.cif.read(str(extension_path))[0]
    for frame in block:
        f = frame.frame
        if f is None or not f.name.startswith("_"):
            continue
        name = gemmi.cif.as_string(f.find_value("_item.name"))
        code = f.find_value("_item_type.code")
        if code is None:
            continue
        cat, key = name[1:].split(".", 1)
        kw = combined.categories.get(cat.lower(), None)
        kw = kw.keywords.get(key.lower()) if kw is not None else None
        it = combined.item_types.get(gemmi.cif.as_string(code))
        if kw is not None and it is not None:
            kw.item_type = it
            if kw.enumeration:
                kw.enumeration.case_sensitive = it.case_sensitive


def load_dictionary(extension_dictionary=None):
    """PDBx + IHM + MDShO extension, combined into one ``ihm.dictionary.Dictionary``."""
    import ihm.dictionary

    combined = None
    ext = Path(extension_dictionary or EXTENSION_DICTIONARY)
    paths = [_dictionary(n) for n in DICTIONARY_URLS] + [ext]
    for p in paths:
        with open(p, encoding="utf-8", errors="replace") as fh:
            d = ihm.dictionary.read(fh)
        combined = d if combined is None else combined + d
    _resolve_extension_types(combined, ext)
    return combined


def data_rules_available() -> bool:
    """True when python-ihm has ``ihm.data_rules`` (after 2.13)."""
    return importlib.util.find_spec("ihm.data_rules") is not None


def load_rules():
    """All MDShO data rules as one ``ihm.data_rules.Rules``, or None without the module."""
    if not data_rules_available():
        return None
    import ihm.data_rules

    rules = None
    for path in RULE_FILES:
        with open(path, encoding="utf-8") as fh:
            r = ihm.data_rules.read(fh)
        rules = r if rules is None else rules + r
    return rules


def procedural_rules() -> list[tuple[str, str, str]]:
    """(rule id, function name, message) of every procedural rule, read with gemmi so that
    they run whether or not ihm.data_rules is available."""
    import gemmi

    out = []
    for path in RULE_FILES:
        block = gemmi.cif.read(str(path))[0]
        for r in block.find("_pdbx_data_rule.", ["id", "family", "procedural_method",
                                                  "message"]):
            if gemmi.cif.as_string(r[1]) != "procedural":
                continue
            method = gemmi.cif.as_string(r[2])
            module, _, fn = method.partition(":")
            if module != __name__:
                raise ValueError(f"rule {gemmi.cif.as_string(r[0])}: procedural method "
                                 f"{method} is not in {__name__}")
            out.append((gemmi.cif.as_string(r[0]), fn, gemmi.cif.as_string(r[3])))
    return out


# ------------------------------------------------------------------ procedural rules

def _sets(data):
    out = []
    if data.global_modes is not None:
        out.append(("global mode set", data.global_modes))
    out += [(f"mode set of model {mid}", ms) for mid, ms in sorted(data.mode_sets.items())]
    return out


def unit_vectors(data, tol=1e-3):
    problems = []
    for label, ms in _sets(data):
        norms = np.linalg.norm(ms.eigenvectors.reshape(ms.n_modes, -1), axis=1)
        for i, nrm in enumerate(norms):
            if abs(nrm - 1) > tol:
                problems.append(f"{label} mode {i + 1}: |v| = {nrm:.4f}, expected 1")
    return problems


def orthonormal_global_modes(data, tol=1e-3):
    g = data.global_modes
    if g is None:
        return []
    vecs = g.eigenvectors.reshape(g.n_modes, -1)
    if not np.allclose(vecs @ vecs.T, np.eye(g.n_modes), atol=10 * tol):
        return ["global modes are not orthonormal"]
    return []


def mode_atoms(data, tol=1e-3):
    """Duplicates; atoms missing from the models already fail in the reader."""
    problems = []
    for label, ms in _sets(data):
        if len(np.unique(ms.atom_indices)) != len(ms.atom_indices):
            problems.append(f"{label}: an atom appears twice in the mode vectors")
        if ms.origin is not None and ms.origin.shape != ms.eigenvectors.shape[1:]:
            problems.append(f"{label}: origin and vectors use different atoms")
    return problems


def quasi_harmonic_masses(data, tol=1e-3):
    problems = []
    for label, ms in _sets(data):
        if ms.mass_weighted and not np.all(np.isfinite(ms.cartesian_variance)):
            problems.append(f"{label}: quasi-harmonic modes on atoms without a standard mass "
                            "(type_symbol), so their size in angstroms is unknown")
    return problems


def keys_resolve(data, tol=1e-3):
    """Reading resolves every key (``ihm_ext``); a key that does not resolve fails there."""
    return []


PROCEDURES = {"keys_resolve": keys_resolve, "unit_vectors": unit_vectors,
              "orthonormal_global_modes": orthonormal_global_modes,
              "mode_atoms": mode_atoms, "quasi_harmonic_masses": quasi_harmonic_masses}


def _record_checks(data):
    """Values of the records against the dictionary: the fallback for the generated range
    and 'other' rules when ihm.data_rules is not available."""
    from .ihm_ext import check_record

    ext = data.extension
    problems = []
    for i, s in enumerate(ext.simulations, 1):
        problems += check_record(s, f"_mdsho_simulation {i}")
        for j, ff in enumerate(s.force_fields, 1):
            problems += check_record(ff, f"_mdsho_force_field {i}.{j}")
    for i, c in enumerate(ext.clusterings, 1):
        problems += check_record(c, f"_mdsho_clustering {i}")
    for e in ext.ensemble_info:
        problems += check_record(e, f"_mdsho_ensemble {e.ensemble._id}")
    for m in ext.mode_sets:
        problems += check_record(m, f"_mdsho_mode_set {m._id}")
    for r in ext.reweightings:
        problems += check_record(r, f"_mdsho_reweighting {r._id}")
    return problems


def check_modes(path, tol=1e-3):
    """The procedural rules on ``path``; returns a list of problems (empty if none)."""
    from .reader import read_mdsho

    try:
        data = read_mdsho(path)
    except ValueError as exc:
        return [f"ERROR mdsho-keys-resolve: {exc}"]
    problems = []
    for rid, fn, _ in procedural_rules():
        problems += [f"ERROR {rid}: {p}" for p in PROCEDURES[fn](data, tol)]
    return problems


# ------------------------------------------------------------------ validation

def _open(path):
    binary = path.suffix.lower() == ".bcif"
    fh = open(path, "rb" if binary else "r", **({} if binary else {"encoding": "utf-8"}))
    return fh, "BCIF" if binary else "mmCIF"


def validate_mdsho(path, extension_dictionary=None, context="deposition") -> ValidationReport:
    """Check ``path``; raise :class:`MdshoValidationError` listing every error.

    Returns a :class:`ValidationReport` with the warnings (data rules of severity WARNING or
    INFO in ``context``) and notes (rules that could not run).
    """
    import ihm.dictionary

    from .reader import read_mdsho

    path = Path(path)
    problems, report = [], ValidationReport()
    dictionary = load_dictionary(extension_dictionary)
    fh, fmt = _open(path)
    with fh:
        try:
            dictionary.validate(fh, format=fmt)
        except ihm.dictionary.ValidatorError as exc:
            problems.extend(str(exc).strip().splitlines())

    rules = load_rules()
    if rules is not None:
        import ihm.data_rules

        fh, fmt = _open(path)
        with fh, warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                rules.validate(fh, format=fmt, dictionary=dictionary, context=context)
            except ihm.data_rules.RuleError as exc:
                problems += [str(v) for v in exc.violations]
        for w in caught:
            if issubclass(w.category, ihm.data_rules.UnsupportedRuleWarning):
                continue      # the procedural rules, run below
            if issubclass(w.category, ihm.data_rules.RuleWarning):
                report.warnings.append(str(w.message))
        report.rules_checked = sum(1 for r in rules.rules.values()
                                   if context in r.contexts)
    else:
        report.notes.append(
            "data rules not run: this python-ihm has no ihm.data_rules (it arrives after "
            "2.13; install python-ihm from git, see environment.yml). Values were checked "
            "against the dictionary's ranges and 'other' descriptions instead.")

    try:
        data = read_mdsho(path)
    except ValueError as exc:
        problems.append(f"ERROR mdsho-keys-resolve: {exc}")
        data = None
    if data is not None:
        if rules is None:
            problems += _record_checks(data)
        for rid, fn, _ in procedural_rules():
            problems += [f"ERROR {rid}: {p}" for p in PROCEDURES[fn](data)]
    if problems:
        raise MdshoValidationError(problems, report.warnings)
    return report
