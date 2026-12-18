"""Download a simulation from the MDDB and draft its provenance from the entry's metadata.

The MDDB (Molecular Dynamics Data Bank, https://mddbr.eu) serves its simulations through a
REST API. ``mdposit.mddbr.eu`` is its global node: it answers metadata requests itself and
sends data requests on to the node that holds the entry. An entry (``MD-A000GI``) holds one
or more MDs (``MD-A000GI.1``, ``MD-A000GI.2``, ...), each one trajectory.

:func:`fetch` downloads one MD: its structure and an evenly strided trajectory, both cut down
to an atom selection by the server, so only what mdcif uses comes over the network. It also
turns the entry's metadata (engine, force field, water model, temperature, timestep, length,
authors, ...) into a :class:`~mdcif.provenance.Provenance` and writes it as a provenance YAML
for ``mdcif build``. What the MDDB doesn't hold stays empty in the YAML: the trajectory DOI
and the experimental reference entry (``reference_PDB_id``).
"""

import json
import math
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__
from .provenance import (
    ClusteringInfo,
    ForceFieldInfo,
    ModeAnalysisInfo,
    Provenance,
    SimulationInfo,
    from_labels,
    normalize,
    save_provenance,
)
from .units import to_amber

API = "https://mdposit.mddbr.eu/api/rest/v1"
DEFAULT_SELECTION = "protein and not _H"    # NGL syntax, applied by the server: protein heavy atoms


def _open(url, timeout):
    request = urllib.request.Request(url, headers={"User-Agent": f"mdcif/{__version__}"})
    return urllib.request.urlopen(request, timeout=timeout)


def _split(accession, md):
    """('MD-A000GI', 2) from 'MD-A000GI.2' or ('MD-A000GI', md=2); md None = reference MD."""
    acc, _, number = accession.strip().partition(".")
    if number:
        if md is not None and int(number) != md:
            raise ValueError(f"{accession} names MD {number}, but md={md}")
        md = int(number)
    return acc, md


def project(accession, md=None, *, api=API) -> dict:
    """The MDDB record of one MD of an entry (its simulation metadata is ``["metadata"]``).

    ``accession`` is an entry (``MD-A000GI``) or one of its MDs (``MD-A000GI.2``, the same as
    ``md=2``). Without an MD number: the entry's reference MD.
    """
    acc, md = _split(accession, md)
    name = acc + (f".{md}" if md else "")
    try:
        with _open(f"{api}/projects/{name}", timeout=120) as r:
            return json.load(r)
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise KeyError(f"{name} is not in the MDDB") from None
        raise


def _composition(m):
    parts = []
    for key, what in (("PROTRES", "protein"), ("DNARES", "DNA"), ("RNARES", "RNA"),
                      ("LIPIRES", "lipids"), ("CARBRES", "carbohydrates")):
        if m.get(key):
            parts.append(f"{what} ({m[key]} residues)")
    if m.get("LIGANDS"):
        parts.append(f"{len(m['LIGANDS'])} ligand(s)")
    ions = [f"{m[k]} {k.title()}" for k in ("NA", "CL") if m.get(k)]
    text = ", ".join(parts + ions)
    if m.get("WAT"):
        text += f" in {m['WAT']} water"
    return text


def provenance_from_mddb(record, *, stride=1, n_frames=None,
                         selection=DEFAULT_SELECTION) -> Provenance:
    """A :class:`~mdcif.provenance.Provenance` from an MDDB record (see :func:`project`).

    ``stride``, ``n_frames`` and ``selection`` describe what was downloaded (the frames used
    and the frame interval). Clustering and modes keep the template's defaults.
    """
    m = record["metadata"]
    acc, md = record["accession"], record.get("mdNumber") or 1
    several = (record.get("mdcount") or len(record.get("mds") or ())) > 1
    label = f"{acc}.{md}" if several else acc
    name = m.get("NAME") or acc
    total = m.get("mdFrames")
    n_frames = n_frames if n_frames is not None else (
        len(range(1, total + 1, stride)) if total else None)
    # This MD's own length (mdTime, ns); the entry's LENGTH can be stale (MoDEL entries were
    # extended from 10 ns to 1 us and still say 10).
    length = m.get("mdTime") or m.get("LENGTH")
    note = None
    if m.get("LENGTH") and length and abs(m["LENGTH"] - length) > 0.01 * length:
        note = (f"the MDDB entry says LENGTH {m['LENGTH']:g} ns, but this MD holds "
                f"{length:g} ns of frames; the latter is used")
    method = (m.get("METHOD") or "").strip()
    citation = " ".join((m.get("CITATION") or "").split())
    # the MDDB's own words, read leniently: a label outside the mdcif vocabulary becomes
    # 'other' with the label as details (MDDB times are in fs and ns, mdcif keeps ps)
    labels = {
        "engine": m.get("PROGRAM"), "engine_version": str(m.get("VERSION") or "") or None,
        "force_field": ", ".join(m.get("FF") or []) or None, "water_model": m.get("WAT"),
        "ensemble": m.get("ENSEMBLE"), "temperature": m.get("TEMP"),
        "timestep": None if m.get("TIMESTEP") is None else to_amber(m["TIMESTEP"], "fs"),
        "length": None if not length else to_amber(length, "ns"),
        "frame_interval": round(to_amber(m["FRAMESTEP"] * stride, "ns"), 6)
        if m.get("FRAMESTEP") else None,
        "box_type": m.get("BOXTYPE"), "num_replicas": 1,
        "sampling_method": "unbiased" if not method or "classical" in method.lower()
        else method}
    values, _ = from_labels({k: v for k, v in labels.items() if v not in (None, "")})
    details = "; ".join(x for x in (
        m.get("DESCRIPTION"),
        f"MD {md} of {record.get('mdcount')} ({m.get('mdName')})" if several else None,
        note,
        f"box {m['BOXTYPE'].lower()}" if m.get("BOXTYPE") and not values.get("box_type")
        else None,
        f"citation: {citation}" if citation and citation.lower() != "unpublished" else None,
        m.get("LICENSE")) if x)
    every = "every frame" if stride == 1 else f"1 frame in {stride}"
    return normalize(Provenance(
        title=f"{name} (MDDB {label}): MD cluster representatives and essential modes",
        authors=list(m.get("AUTHORS") or []),
        trajectory_database="MDDB",
        trajectory_accession=label,
        name=name,
        source_structure=(m.get("PDBIDS") or [""])[0],
        composition=_composition(m),
        frames_used=(f"{every} of the {total} frames of {label}, {n_frames} frames, strided "
                     f"by the MDDB server; atoms: {selection}"),
        simulation=SimulationInfo(
            **{k: v for k, v in values.items() if k != "force_fields"},
            force_fields=[ForceFieldInfo(f["name"], f["details"])
                          for f in values.get("force_fields", [])],
            details=details),
        clustering=ClusteringInfo(),
        modes=ModeAnalysisInfo()))


@dataclass
class MddbDownload:
    """What :func:`fetch` downloaded and wrote."""

    accession: str              # the MD, e.g. MD-A000GI.1
    name: str                   # the entry's name
    topology: Path              # structure (PDB) of the selected atoms
    trajectory: Path            # strided trajectory (XTC) of the same atoms
    provenance_path: Path
    provenance: Provenance
    stride: int
    n_frames: int               # frames downloaded
    n_frames_total: int         # frames of the MD in the MDDB
    n_atoms: int
    selection: str
    record: dict = field(repr=False, default_factory=dict)   # the MDDB record

    def report(self):
        m = self.record.get("metadata", {})
        size = self.trajectory.stat().st_size / 1024 ** 2
        return "\n".join([
            f"{self.accession}: {self.name}, {self.n_frames_total} frames "
            f"({m.get('mdTime') or '?'} ns) in the MDDB",
            f"  structure   {self.topology} ({self.n_atoms} atoms: {self.selection})",
            f"  trajectory  {self.trajectory} ({self.n_frames} frames, 1 in {self.stride}, "
            f"{size:.1f} MB)",
            f"  provenance  {self.provenance_path} (from the MDDB metadata; trajectory_doi and "
            "reference_PDB_id are yours to fill in)"])


def _download(url, dest, retries=3, timeout=1800):
    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(1, retries + 1):
        try:
            with _open(url, timeout) as r, open(tmp, "wb") as fh:
                while chunk := r.read(1 << 20):
                    fh.write(chunk)
            tmp.replace(dest)
            return dest
        except (OSError, urllib.error.URLError) as exc:   # network hiccups on long requests
            tmp.unlink(missing_ok=True)
            if attempt == retries:
                raise RuntimeError(f"could not download {url}: {exc}") from exc
            time.sleep(5 * attempt)


def _counts(topology, trajectory):
    import MDAnalysis as mda

    u = mda.Universe(str(topology), str(trajectory))
    return u.trajectory.n_frames, u.atoms.n_atoms


def fetch(accession, out="mddb", *, md=None, max_frames=10_000, selection=DEFAULT_SELECTION,
          provenance=None, api=API, verbose=False) -> MddbDownload:
    """Download one MD of an MDDB entry and write a provenance YAML from its metadata.

    :param accession: entry (``MD-A000GI``: its reference MD) or MD (``MD-A000GI.2``)
    :param out: folder for the downloads; files go to ``<out>/<entry>/md<N>.pdb`` and
        ``md<N>.xtc`` (plus ``md<N>.json``: the request and the MDDB record)
    :param md: MD number, instead of the ``.N`` suffix
    :param max_frames: at most this many frames: every k-th frame of the MD, k as small as
        that allows
    :param selection: atoms to download, in the server's NGL syntax (``protein and not _H`` =
        protein heavy atoms)
    :param provenance: where to write the YAML (default ``<out>/<entry>/md<N>_provenance.yaml``)
    :param verbose: print what is being downloaded

    Files already downloaded with the same request are not fetched again.
    """
    record = project(accession, md, api=api)
    acc, md = record["accession"], record.get("mdNumber") or 1
    total = record["metadata"]["mdFrames"]
    stride = max(1, math.ceil(total / max_frames))
    expected = len(range(1, total + 1, stride))
    dest = Path(out) / acc
    dest.mkdir(parents=True, exist_ok=True)
    top, xtc, info = dest / f"md{md}.pdb", dest / f"md{md}.xtc", dest / f"md{md}.json"
    request = {"md": f"{acc}.{md}", "selection": selection, "frames": f"1:{total}:{stride}"}
    say = print if verbose else (lambda *a, **k: None)
    done = (top.exists() and xtc.exists() and info.exists()
            and json.loads(info.read_text(encoding="utf-8")).get("request") == request)
    if done:
        say(f"{acc}.{md}: already downloaded ({xtc})")
    else:
        base, sel = f"{api}/projects/{acc}.{md}", urllib.parse.quote(selection)
        say(f"{acc}.{md}: {record['metadata'].get('NAME')}, downloading {expected} of {total} "
            f"frames (1 in {stride}), atoms: {selection}")
        _download(f"{base}/structure?selection={sel}", top)
        t0 = time.time()
        _download(f"{base}/trajectory?selection={sel}&frames=1:{total}:{stride}&format=xtc", xtc)
        say(f"  {xtc.name}: {xtc.stat().st_size / 1024 ** 2:.1f} MB in {time.time() - t0:.0f} s")
    n_frames, n_atoms = _counts(top, xtc)
    if n_frames != expected:
        raise RuntimeError(f"{xtc}: {n_frames} frames, expected {expected}")
    if not done:
        info.write_text(json.dumps({"request": request, "record": record}, indent=1,
                                   ensure_ascii=False), encoding="utf-8")
    prov = provenance_from_mddb(record, stride=stride, n_frames=n_frames, selection=selection)
    prov_path = Path(provenance) if provenance else dest / f"md{md}_provenance.yaml"
    several = (record.get("mdcount") or 1) > 1
    save_provenance(prov, prov_path, header=(
        f"Drafted by mdcif from the MDDB metadata of {acc}.{md}:\n{api}/projects/{acc}.{md}\n"
        "Check it, and fill in what the MDDB doesn't hold: trajectory_doi (if the trajectory\n"
        "has one) and reference_PDB_id (an experimental entry of the same molecule)."
        + ("" if not several else f"\nThe entry has {record['mdcount']} MDs; this is MD {md}.")))
    return MddbDownload(accession=f"{acc}.{md}", name=record["metadata"].get("NAME") or acc,
                        topology=top, trajectory=xtc, provenance_path=prov_path,
                        provenance=prov, stride=stride, n_frames=n_frames,
                        n_frames_total=total, n_atoms=n_atoms, selection=selection,
                        record=record)
