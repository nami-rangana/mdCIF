"""Controlled vocabularies of MDShO.

The values of every enumerated ``_mdsho_`` item are read from the extension dictionary
(``dictionary/mdsho_ext.dic``) and never copied into code. This module adds only what the
dictionary cannot hold:

* aliases: the names run files, MDDB and users write for a dictionary value
  (``amber99sb-ildn`` -> ``ff99SB-ILDN``, ``tip3p`` -> ``TIP3P``, ``v-rescale`` -> ``Bussi``);
* the controlled lists for IHM free-text items that MDShO fills: the MD engine
  (``_software.name`` of the simulation step) and the MD database of the trajectory
  (``_ihm_dataset_related_db_reference.details``). Data rules check them
  (``mdsho_data_rules.cif``, generated from these lists).

``normalize(item, value)`` returns the dictionary value or raises :class:`VocabularyError`
listing the accepted values and the nearest match.
"""

from __future__ import annotations

import difflib
import re
from dataclasses import dataclass
from functools import cache
from pathlib import Path

DICTIONARY = Path(__file__).resolve().parent / "dictionary" / "mdsho_ext.dic"
RULES = Path(__file__).resolve().parent / "dictionary" / "mdsho_data_rules.cif"
OTHER = "other"
NONE = "none"


class VocabularyError(ValueError):
    """A value outside a controlled vocabulary, or 'other' without a description."""


@dataclass(frozen=True)
class Item:
    """One ``_mdsho_`` item as the dictionary defines it."""

    name: str                       # '_mdsho_simulation.ensemble'
    category: str                   # 'mdsho_simulation'
    keyword: str                    # 'ensemble'
    description: str
    type: str                       # DDL2 type code: int, float, code, ucode, line, text, ...
    mandatory: bool
    units: str | None
    ranges: tuple[tuple[float | None, float | None], ...]   # _item_range rows
    enumeration: dict[str, str]    # value -> detail, dictionary order
    parent: str | None             # _item_linked.parent_name

    @property
    def details_item(self) -> str | None:
        """The sibling that describes an 'other' value ('ensemble' -> 'ensemble_details')."""
        if OTHER not in self.enumeration:
            return None
        sibling = "details" if self.name == "_mdsho_force_field.name" else \
            f"{self.keyword}_details"
        return f"_{self.category}.{sibling}"

    def in_range(self, value: float) -> bool:
        """DDL2: inside an open (min, max) interval, or equal to a min = max row."""
        if not self.ranges:
            return True
        for lo, hi in self.ranges:
            if lo is not None and hi is not None and lo == hi:
                if value == lo:
                    return True
            elif (lo is None or value > lo) and (hi is None or value < hi):
                return True
        return False


def _value(v):
    import gemmi

    return None if v in ("?", ".") else gemmi.cif.as_string(v)


@cache
def items() -> dict[str, Item]:
    """Every item of the extension dictionary, by full name."""
    import gemmi

    block = gemmi.cif.read(str(DICTIONARY))[0]
    out = {}
    for frame in block:
        if frame.frame is None or not frame.frame.name.startswith("_"):
            continue
        f = frame.frame
        name = _value(f.find_value("_item.name"))
        enum = f.find("_item_enumeration.", ["value", "detail"])
        rng = f.find("_item_range.", ["minimum", "maximum"])

        def num(v):
            v = _value(v)
            return None if v is None else float(v)

        units = f.find_value("_item_units.code")
        link = f.find_value("_item_linked.parent_name")
        out[name] = Item(
            name=name, category=_value(f.find_value("_item.category_id")),
            keyword=name.split(".", 1)[1],
            description=" ".join((_value(f.find_value("_item_description.description"))
                                  or "").split()),
            type=_value(f.find_value("_item_type.code")),
            mandatory=_value(f.find_value("_item.mandatory_code")) == "yes",
            units=_value(units) if units else None,
            ranges=tuple((num(r[0]), num(r[1])) for r in rng),
            enumeration={_value(r[0]): _value(r[1]) or "" for r in enum},
            parent=_value(link) if link else None)
    return out


def item(name: str) -> Item:
    """``item('_mdsho_simulation.ensemble')``, or ``item('mdsho_simulation.ensemble')``."""
    name = name if name.startswith("_") else "_" + name
    try:
        return items()[name]
    except KeyError:
        raise KeyError(f"{name} is not defined in {DICTIONARY.name}") from None


def values(name: str) -> list[str]:
    """The accepted values of an enumerated item, in dictionary order."""
    return list(item(name).enumeration)


@cache
def dictionary_version() -> str:
    import gemmi

    return gemmi.cif.read(str(DICTIONARY))[0].find_value("_dictionary.version")


# ------------------------------------------------------------------ lists for IHM items

# _software.name of the MD step: value -> aliases
MD_ENGINES = {
    "AMBER": ("pmemd", "pmemd.cuda", "pmemd.mpi", "pmemd.cuda.mpi", "pmemd.cuda_spfp",
              "pmemd.cuda_dpfp", "sander", "sander.mpi", "amber"),
    "GROMACS": ("gmx", "gmx_mpi", "mdrun", "gromacs"),
    "NAMD": ("namd2", "namd3"),
    "OpenMM": ("openmm", "simtk.openmm"),
    "CHARMM": ("charmm",),
    "LAMMPS": ("lmp", "lammps"),
    "Desmond": ("desmond",),
    "ACEMD": ("acemd", "acemd3"),
    "GENESIS": ("genesis", "spdyn", "atdyn"),
    "Tinker": ("tinker",),
    "Tinker-HP": ("tinkerhp",),
    "CP2K": ("cp2k",),
    "DL_POLY": ("dlpoly",),
    "HOOMD-blue": ("hoomd", "hoomdblue"),
    "Anton": ("anton", "anton2", "anton3"),
    "YASARA": ("yasara",),
    "MELD": ("meld",),
}

# _ihm_dataset_related_db_reference.details when db_name is Other: value -> aliases
MD_DATABASES = {
    "MDDB": ("mdposit", "mddb (mdposit)", "mdposit (mddb)", "mddb-mdposit"),
    "MoDEL": ("model database",),
    "mdCATH": ("mdcath",),
    "GPCRmd": ("gpcrmd",),
    "ATLAS": ("atlas",),
    "BigNASim": ("bignasim",),
    "NMRlipids": ("nmrlipids",),
    "MemProtMD": ("memprotmd",),
    "SCoV2-MD": ("scov2md",),
    OTHER: (),
}
# MDDB accession + MD number, global across MDDB nodes: MD-A007ZX.1
MDDB_ACCESSION = re.compile(r"^MD-[A-Z0-9]{6}(\.\d+)?$")


# ------------------------------------------------------------------ aliases of dictionary values

def _ff_aliases():
    a = {
        # Amber, as GROMACS / OpenMM / tleap / MDDB name them
        "amber94": "ff94", "amber96": "ff96", "amber99": "Parm99", "parm99": "Parm99",
        "ff99": "Parm99", "amber99sb": "ff99SB", "amber99sbildn": "ff99SB-ILDN",
        "amber99sb*ildn": "ff99SB*-ILDN", "amber99sbstarildn": "ff99SB*-ILDN",
        "ff99sbstarildn": "ff99SB*-ILDN", "amber99sbws": "ff99SBws", "amber03": "ff03",
        "amber03ws": "ff03ws", "ff03r1": "ff03", "amber12sb": "ff12SB", "amber14sb": "ff14SB",
        "amber14": "ff14SB", "amber14all": "ff14SB", "fb15": "ff15FB", "amberfb15": "ff15FB",
        "amber19sb": "ff19SB", "amber19": "ff19SB",
        "a99sbdisp": "a99SB-disp", "amber99sbdisp": "a99SB-disp", "desamber": "DES-Amber",
        "parmbsc0": "bsc0", "amberparmbsc0": "bsc0", "parmbsc1": "bsc1",
        "amberparmbsc1": "bsc1", "rnaol3": "OL3", "chiol3": "OL3", "dnaol15": "OL15",
        "dnaol21": "OL21", "lipid21": "Lipid21", "lipid17": "Lipid17", "lipid14": "Lipid14",
        "glycam06j": "GLYCAM06", "glycam06j1": "GLYCAM06", "glycam": "GLYCAM06",
        "glycam06ewh": "GLYCAM06-EWH",
        # CHARMM
        "charmm22star": "CHARMM22*", "c22*": "CHARMM22*", "c22star": "CHARMM22*",
        "charmm22cmap": "CHARMM27", "charmm27cmap": "CHARMM27", "c36": "CHARMM36",
        "charmm36jul2022": "CHARMM36", "charmm36feb2021": "CHARMM36",
        "charmm36jul2021": "CHARMM36", "charmm36jul2020": "CHARMM36",
        "charmm36mar2019": "CHARMM36", "charmm36nov2018": "CHARMM36",
        "c36m": "CHARMM36m", "charmm36mjul2022": "CHARMM36m", "cgenff": "CGenFF",
        "drude": "CHARMM-Drude", "charmmdrude2019": "CHARMM-Drude",
        # OPLS, GROMOS, others
        "oplsaa": "OPLS-AA", "opls": "OPLS-AA", "oplsaa/l": "OPLS-AA/L",
        "oplsaam": "OPLS-AA/M", "opls3e": "OPLS3e", "opls4": "OPLS4",
        "gromos43a1": "GROMOS-43A1", "gromos53a6": "GROMOS-53A6", "gromos54a7": "GROMOS-54A7",
        "gromos54a8": "GROMOS-54A8", "openff1": "OpenFF-Parsley", "parsley": "OpenFF-Parsley",
        "openff2": "OpenFF-Sage", "sage": "OpenFF-Sage", "amoebabio18": "AMOEBA",
        "amoeba2018": "AMOEBA", "martini": "Martini2", "martini22": "Martini2",
        "martini2.2": "Martini2", "martini30": "Martini3",
        "joungcheatham": "Joung-Cheatham", "ionsjc": "Joung-Cheatham",
        "ionslm": "Li-Merz", "limerz": "Li-Merz",
    }
    return a


_ALIASES = {
    "_mdsho_force_field.name": _ff_aliases(),
    "_mdsho_simulation.water_model": {
        "tip3": "TIP3P", "tp3": "TIP3P", "t3p": "TIP3P", "tips3p": "TIP3P-CHARMM",
        "charmmtip3p": "TIP3P-CHARMM", "tip3pcharmm": "TIP3P-CHARMM",
        "tip3p(charmm)": "TIP3P-CHARMM", "tip3pfb": "TIP3P-FB",
        "fb3": "TIP3P-FB", "tip4pew": "TIP4P-Ew", "t4e": "TIP4P-Ew", "tip4pd": "TIP4P-D",
        "tip4pfb": "TIP4P-FB", "fb4": "TIP4P-FB", "tip42005": "TIP4P/2005",
        "tip4p2005": "TIP4P/2005", "t4p": "TIP4P", "tp4": "TIP4P", "t5p": "TIP5P",
        "tp5": "TIP5P", "spce": "SPC/E", "spceb": "SPC/Eb", "opc3pol": "OPC3-pol",
    },
    "_mdsho_simulation.implicit_solvent_model": {
        "hct": "GB-HCT", "gbhct": "GB-HCT", "igb1": "GB-HCT", "obc1": "GB-OBC(I)",
        "gbobc1": "GB-OBC(I)", "gbobci": "GB-OBC(I)", "igb2": "GB-OBC(I)",
        "obc2": "GB-OBC(II)", "obc": "GB-OBC(II)", "gbobc2": "GB-OBC(II)",
        "gbobcii": "GB-OBC(II)", "igb5": "GB-OBC(II)", "gbneck": "GBn", "gbn": "GBn",
        "igb7": "GBn", "gbneck2": "GB-Neck2", "gbn2": "GB-Neck2", "igb8": "GB-Neck2",
        "gbsaobc": "GBSA", "poissonboltzmann": "PB",
    },
    "_mdsho_simulation.sampling_method": {
        "none": "unbiased", "md": "unbiased", "plainmd": "unbiased", "conventional": "unbiased",
        "cmd": "unbiased", "tremd": "T-REMD", "temperatureremd": "T-REMD",
        "temperaturereplicaexchange": "T-REMD", "remd": "T-REMD", "hremd": "H-REMD",
        "hamiltonianremd": "H-REMD", "hamiltonianreplicaexchange": "H-REMD",
        "phremd": "pH-REMD", "constantph": "constant-pH", "cphmd": "constant-pH",
        "multidimensionalremd": "multidimensional-REMD", "mremd": "multidimensional-REMD",
        "meld": "MELD", "meld:temperature+hamiltonianreplicaexchange": "MELD",
        "rest2": "REST2", "st": "simulated-tempering", "metad": "metadynamics",
        "wtmetad": "well-tempered-metadynamics", "wellteperedmetadynamics":
            "well-tempered-metadynamics", "us": "umbrella-sampling", "smd": "steered-MD",
        "we": "weighted-ensemble", "gamd": "GaMD", "amd": "aMD", "awh": "AWH", "opes": "OPES",
    },
    "_mdsho_simulation.thermostat": {
        "vrescale": "Bussi", "csvr": "Bussi", "bussidonadioparrinello": "Bussi",
        "stochasticvelocityrescaling": "Bussi", "nosehoover": "Nose-Hoover",
        "nhc": "Nose-Hoover-chain", "nosehooverchains": "Nose-Hoover-chain",
        "langevinmiddle": "Langevin-BAOAB", "baoab": "Langevin-BAOAB",
        "langevinmiddleintegrator": "Langevin-BAOAB", "sd": "Langevin",
        "langevinintegrator": "Langevin", "berendsenweakcoupling": "Berendsen",
    },
    "_mdsho_simulation.barostat": {
        "mc": "Monte-Carlo", "montecarlo": "Monte-Carlo", "montecarlobarostat": "Monte-Carlo",
        "pr": "Parrinello-Rahman", "crescale": "C-rescale", "stochasticcellrescaling":
            "C-rescale", "langevinpiston": "Langevin-piston",
        "nosehooverlangevinpiston": "Langevin-piston", "mttk": "MTTK",
    },
    "_mdsho_simulation.electrostatics": {
        "pme": "PME", "particlemeshewald": "PME", "spme": "PME", "ljpme": "PME",
        "rf": "reaction-field", "reactionfield": "reaction-field", "gb": "generalized-Born",
        "cutoffperiodic": "cutoff", "cutoffnonperiodic": "cutoff",
    },
    "_mdsho_simulation.constraints": {
        "hbonds": "h-bonds", "shake": "h-bonds", "allbonds": "all-bonds",
        "hangles": "h-angles", "no": "none",
    },
    "_mdsho_simulation.box_type": {
        "orthorhombic": "rectangular", "rectangle": "rectangular", "box": "rectangular",
        "octahedron": "truncated-octahedron", "truncatedoctahedral": "truncated-octahedron",
        "octahedral": "truncated-octahedron", "octahedric": "truncated-octahedron",
        "dodecahedron": "rhombic-dodecahedron", "rhombicdodecahedral": "rhombic-dodecahedron",
        "dodecahedral": "rhombic-dodecahedron", "cube": "cubic",
    },
    "_mdsho_simulation.ensemble": {"npgt": "NPgammaT", "npγt": "NPgammaT", "μvt": "muVT",
                                   "grandcanonical": "muVT", "canonical": "NVT",
                                   "microcanonical": "NVE", "isothermalisobaric": "NPT",
                                   "ntp": "NPT"},
    "_mdsho_simulation.hydrogen_mass_repartitioning": {
        "true": "YES", "y": "YES", "1": "YES", "false": "NO", "n": "NO", "0": "NO"},
    "_mdsho_clustering.method": {
        "kmeans": "k-means", "minibatchkmeans": "mini-batch-k-means",
        "kmedoids": "k-medoids", "pam": "k-medoids", "kcenters": "k-centers",
        "regspace": "regular-space", "single": "single-linkage",
        "complete": "complete-linkage", "average": "average-linkage",
        "upgma": "average-linkage", "averagelinkage": "average-linkage",
        "ward": "Ward", "centroid": "centroid-linkage", "daura": "gromos",
        "densitypeak": "density-peaks", "dpeaks": "density-peaks", "dpc": "density-peaks",
        "commonnearestneighbour": "CNN", "commonnearestneighbor": "CNN",
        "jarvispatrick": "Jarvis-Patrick", "affinitypropagation": "affinity-propagation",
        "gaussianmixture": "GMM", "pcca": "PCCA+", "pccaplus": "PCCA+",
        "hdbscan*": "HDBSCAN",
    },
    "_mdsho_clustering.feature": {
        "pca": "PCA-projection", "pcs": "PCA-projection", "tica": "TICA-projection",
        "xyz": "Cartesian", "coordinates": "Cartesian", "rmsd": "pairwise-RMSD",
        "drmsd": "distance-matrix", "torsions": "dihedrals", "contacts": "contact-map",
    },
    "_mdsho_mode_set.method": {"qha": "quasi-harmonic", "quasiharmonic": "quasi-harmonic",
                               "essentialdynamics": "PCA", "ed": "PCA"},
    "_mdsho_reweighting.method": {"pymbar": "MBAR", "fastmbar": "MBAR", "user": "user-supplied",
                                  "fep": "Zwanzig", "exponentialaveraging": "Zwanzig"},
    "_mdsho_clustering.selection_syntax": {"mda": "MDAnalysis", "mdanalysis": "MDAnalysis",
                                           "amber": "cpptraj", "mask": "cpptraj"},
}

# prefixes and suffixes of file names that name a force field or water model
_STRIP = re.compile(r"^(?:amber\s+)?(?:oldff/)?(?:leaprc\.)?"
                    r"(?:protein\.|dna\.|rna\.|water\.|lipid\.|gaff\.?)?"
                    r"|(?:\.xml|\.ff|\.prm|\.rtf|\.str|\.itp|\.top|\.frcmod)$", re.I)


def _key(text: str) -> str:
    """Case, spaces, '-', '_' and '.' do not tell values apart."""
    return re.sub(r"[\s_\-.]", "", str(text).lower())


@cache
def _lookup(name: str) -> dict[str, str]:
    table = {_key(v): v for v in item(name).enumeration}
    for alias, value in _ALIASES.get(name, {}).items():
        table.setdefault(_key(alias), value)
    return table


def aliases(name: str) -> dict[str, str]:
    """The alias table of an item (alias -> dictionary value)."""
    return dict(_ALIASES.get(name, {}))


def _nearest(text: str, accepted: list[str]) -> str:
    match = difflib.get_close_matches(str(text), accepted, n=1, cutoff=0.5) or \
        difflib.get_close_matches(_key(text), [_key(a) for a in accepted], n=1, cutoff=0.5)
    if not match:
        return ""
    best = match[0]
    if best not in accepted:  # matched on keys
        best = next(a for a in accepted if _key(a) == best)
    return f" Did you mean '{best}'?"


def _reject(name: str, text, accepted: list[str], where: str = "") -> VocabularyError:
    it = items().get(name)
    other = it is not None and it.details_item
    hint = (f" If it is genuinely not listed, give '{OTHER}' and describe it in "
            f"{it.details_item}." if other else "")
    return VocabularyError(
        f"{where or name}: {text!r} is not an accepted value.{_nearest(text, accepted)}"
        f" Accepted: {', '.join(accepted)}.{hint}")


def normalize(name: str, value, where: str = "") -> str | None:
    """The dictionary value ``value`` stands for (aliases resolved); None for an empty value.

    Raises :class:`VocabularyError` when nothing in the vocabulary matches.
    """
    if value is None or str(value).strip() in ("", "?", "."):
        return None
    name = name if name.startswith("_") else "_" + name
    text = str(value).strip()
    table = _lookup(name)
    for candidate in (text, _STRIP.sub("", text)):
        hit = table.get(_key(candidate))
        if hit is not None:
            return hit
    raise _reject(name, text, list(item(name).enumeration), where)


def details(name: str, value: str | None, text, where: str = "") -> str | None:
    """The ``*_details`` value that goes with ``value`` of enumerated item ``name``.

    'other' needs a description (raises without one); a listed value gets ``none`` unless
    something is added. Text that only names the value again ('generalized Born' for
    generalized-Born) adds nothing and is ``none`` too, so the file says it once.
    """
    if value is None:
        return None
    text = None if text is None else str(text).strip()
    if value == OTHER:
        if not text or text.lower() in (NONE, "?", "."):
            it = item(name)
            raise VocabularyError(
                f"{where or name} is '{OTHER}': describe it in {it.details_item}.")
        return text
    if not text or text.lower() in ("?", "."):
        return NONE
    word = re.escape(name.rsplit(".", 1)[-1])     # 'constraints=HBonds', 'h-bonds constraints'
    for candidate in (text, re.sub(rf"(?i)\b{word}\b\s*[=:]?", " ", text)):
        try:
            if normalize(name, candidate) == value:
                return NONE
        except VocabularyError:
            pass
    return text


def _normalize_list(table: dict[str, tuple[str, ...]], value, what: str) -> str | None:
    if value is None or str(value).strip() in ("", "?", "."):
        return None
    text = str(value).strip()
    lookup = {_key(v): v for v in table}
    for v, al in table.items():
        for a in al:
            lookup.setdefault(_key(a), v)
    hit = lookup.get(_key(text)) or lookup.get(_key(text.split()[0]))
    if hit is None:
        accepted = [v for v in table if v != OTHER]
        raise VocabularyError(f"{what}: {text!r} is not a listed value."
                              f"{_nearest(text, accepted)} Accepted: {', '.join(accepted)}.")
    return hit


def md_engine(value) -> str | None:
    """'pmemd.cuda' -> 'AMBER'; raises for an engine outside :data:`MD_ENGINES`."""
    return _normalize_list(MD_ENGINES, value, "MD engine")


def md_database(value) -> str | None:
    """'MDposit' -> 'MDDB'; 'other' for a database outside :data:`MD_DATABASES`."""
    try:
        return _normalize_list(MD_DATABASES, value, "MD database")
    except VocabularyError:
        return OTHER


# ------------------------------------------------------------------ IHM classes

_IHM_CLASS = re.compile(r"\[IHM: ([^\]]+)\]")


def ihm_class(name: str, value: str) -> str:
    """The IHM value a fine-grained mdsho value belongs to, from its dictionary detail.

    ``ihm_class('_mdsho_clustering.method', 'HELM')`` -> 'Hierarchical'.
    """
    m = _IHM_CLASS.search(item(name).enumeration[value])
    if m is None:
        raise KeyError(f"{name} value {value!r} names no IHM class")
    return m.group(1)


def describe_value(name: str, value: str) -> str:
    """The dictionary's detail of ``value`` without the IHM class note."""
    return _IHM_CLASS.sub("", item(name).enumeration.get(value, "")).strip()
