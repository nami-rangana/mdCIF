"""Command-line interface: ``mdsho provenance | fetch | reweight | build | validate | info |
landscape``."""

from pathlib import Path

import typer

app = typer.Typer(help="Build, validate and inspect MDShO files.", no_args_is_help=True)


def _read_labels(path):
    """One integer label per analysed frame (-1 = noise): .npy, or text with one per line."""
    import numpy as np

    labels = np.load(path) if path.suffix == ".npy" else np.loadtxt(path, dtype=float)
    labels = np.asarray(labels).ravel()
    if not np.all(labels == np.round(labels)):
        raise typer.BadParameter(f"{path}: labels must be integers (-1 = noise)")
    return labels.astype(int)


JOBS_HELP = ("CPU cores to use (default: every core this job may use, or the MDSHO_JOBS "
             "environment variable); the result is the same for any number.")


@app.command()
def build(
    topology: Path = typer.Argument(None, help="Topology (optional with --weights)."),
    trajectory: list[Path] = typer.Argument(
        None, help="One or more trajectory files (replicas); optional with --weights."),
    provenance: Path = typer.Option(None, help="Provenance YAML (see examples/)."),
    weights: Path = typer.Option(
        None, help="Reweighted replica-exchange frames from `mdsho reweight` (.npz): the "
                   "build is weighted (PCA, modes, populations at the target state); "
                   "TOPOLOGY/TRAJECTORY default to the reweighted run's."),
    min_population: float = typer.Option(
        0.01, help="With --weights: deposit only clusters holding at least this fraction of "
                   "the weight."),
    cluster_subset: int = typer.Option(
        25000, help="With --weights: HDBSCAN runs on as many frames as the Kish effective "
                    "number of frames, at most this many, drawn by weight; every frame then "
                    "joins its nearest drawn frame's cluster."),
    output: Path = typer.Option(Path("output.cif"), help="Output .cif or .bcif file."),
    labels: Path = typer.Option(
        None, help="Your own clustering instead of HDBSCAN: one integer label per analysed "
                   "frame (after --start/--stop/--step), -1 = noise; .npy or text."),
    labels_method: str = typer.Option(
        None, help="Name of the algorithm behind --labels (default: provenance "
                   "clustering.method)."),
    n_pcs: int = typer.Option(3, help="Number of global PCs HDBSCAN clusters on."),
    features: str = typer.Option("pca", help="What HDBSCAN clusters: pca | cartesian."),
    min_cluster_size: int = typer.Option(
        None, help="HDBSCAN: smallest cluster, in frames (default: 1% of the frames, "
                   "at least 25)."),
    min_samples: int = typer.Option(
        None, help="HDBSCAN: density smoothing (default: min_cluster_size)."),
    cluster_selection: str = typer.Option(
        "eom", help="HDBSCAN: eom (fewer, larger clusters) | leaf (finer substates)."),
    max_models: int = typer.Option(None, help="Deposit only the N most populated clusters."),
    n_modes: int = typer.Option(None, help="Essential modes per model (default: provenance, 3)."),
    min_cluster_frames: int = typer.Option(
        None, help="Fewest frames (Kish effective frames with --weights) a cluster needs for "
                   "its own modes (default 50; fewer give inflated eigenvalues)."),
    selection: str = typer.Option(None, help="Analysis atoms (default: provenance, 'name CA')."),
    deposit_selection: str = typer.Option(
        "protein and not name H* and not resname ACE NME NHE NH2",
        help="Atoms written for each model."),
    start: int = typer.Option(0, help="First frame used (0-based, e.g. to skip equilibration)."),
    stop: int = typer.Option(None, help="Stop before this frame."),
    step: int = typer.Option(1, help="Use every step-th frame."),
    traj_format: str = typer.Option(
        None, "--format", help="MDAnalysis trajectory format, if it can't be told from the "
                               "file (NetCDF, DCD, XTC and TRR are recognised by their "
                               "contents, e.g. meld.nc.001)."),
    reference: str = typer.Option(
        None, help="Experimental structure of the same molecule: PDB ID (downloaded from "
                   "RCSB) or PDBx/mmCIF file. Its entity, chains, source and citations are "
                   "reused, the models are superposed on it and their RMSD is recorded."),
    max_projection_points: int = typer.Option(
        5000, help="Frames stored in _mdsho_projection (regular subsample, plus each model's "
                   "medoid frame; 0 = none)."),
    mass_weighted: bool = typer.Option(None, help="Quasi-harmonic (mass-weighted) modes."),
    anm: bool = typer.Option(False, help="Report the cumulative overlap of each cluster's "
                                         "modes with the 10 lowest ANM modes of its medoid."),
    hdbscan_max_frames: int = typer.Option(
        None, help="Opt-in, for very long unweighted trajectories: HDBSCAN runs on at most "
                   "this many frames drawn at random and every frame joins its nearest drawn "
                   "frame's cluster (recorded in the file). Default: all frames."),
    jobs: int = typer.Option(None, "--jobs", "-j", help=JOBS_HELP),
) -> None:
    """Cluster a trajectory, compute global and per-cluster modes and write an MDShO file."""
    from .pipeline import build_mdsho
    from .provenance import Provenance, load_provenance

    prov = load_provenance(provenance) if provenance else Provenance()
    rw, extra = None, {}
    if weights is not None:
        from . import remd

        rw = remd.load(weights)
        changed = rw.changed_inputs()
        if changed and not trajectory:
            raise typer.BadParameter(
                f"{len(changed)} input file(s) changed since `mdsho reweight` ran (e.g. "
                f"{changed[0]}); reweight again", param_hint="--weights")
        if start or stop is not None or step != 1 or labels:
            raise typer.BadParameter("--weights picks the frames itself; drop --start/--stop/"
                                     "--step/--labels", param_hint="--weights")
        extra = {"reweighting": rw, "min_population": min_population,
                 "cluster_subset": cluster_subset}
    elif topology is None or not trajectory:
        raise typer.BadParameter("give TOPOLOGY and TRAJECTORY (or --weights)",
                                 param_hint="TOPOLOGY")
    if provenance is None:
        typer.echo("note: no --provenance; the file will have no dataset/system details")
    summary = build_mdsho(topology, trajectory or None, prov, output,
                          labels=_read_labels(labels) if labels else None, method=labels_method,
                          n_pcs=n_pcs, features=features, min_cluster_size=min_cluster_size,
                          min_samples=min_samples, cluster_selection=cluster_selection,
                          selection=selection, deposit_selection=deposit_selection, start=start,
                          stop=stop, step=step, traj_format=traj_format, n_modes=n_modes,
                          mass_weighted=mass_weighted, max_models=max_models,
                          reference=reference or prov.reference_PDB_id or None,
                          max_projection_points=max_projection_points, anm=anm,
                          min_cluster_frames=min_cluster_frames,
                          hdbscan_max_frames=hdbscan_max_frames, n_jobs=jobs, **extra)
    typer.echo(summary.report())


@app.command()
def reweight(
    paths: list[Path] = typer.Argument(
        None, help="Run directory (Amber: groupfile + rem.log; MELD: the folder holding "
                   "Data/), or, with --energies, the trajectory files the table refers to. An "
                   "Amber run continued in segments: the folder with all their groupfiles, or "
                   "several folders / groupfiles."),
    output: Path = typer.Option(Path("weights.npz"), "--output", "-o",
                                help="Where to save the weights (.npz; a .log goes next to it)."),
    temperature: float = typer.Option(
        None, help="T-REMD: reference temperature in K (asked for if not given)."),
    target_state: int = typer.Option(
        None, help="H-REMD: the state (1-based) to reweight to (asked for if not given)."),
    sections: str = typer.Option(
        None, help="MELD: constant-alpha sections to use, e.g. 8,9 or last3 (default: the "
                   "last 2). Steps inside the restraint RAMP are never used."),
    ramp_end: int = typer.Option(
        None, help="MELD: first step at full restraint strength (default: from the setup "
                   "script)."),
    burn_in: str = typer.Option(
        None, help="Steps dropped at the start of each section, or 'auto' (pymbar's "
                   "detect_equilibration; its suggestion is printed either way). Default 0."),
    stride: int = typer.Option(1, help="Use every n-th step."),
    engine: str = typer.Option(
        None, help="amber | gromacs | meld | generic (default: from the files)."),
    energies: Path = typer.Option(
        None, help="Table of energies for any engine (CSV/.npz; columns in docs/remd.md)."),
    temperatures: str = typer.Option(
        None, help="With --energies: the temperature ladder in K, comma-separated."),
    energy_unit: str = typer.Option(
        None, help="With --energies: the unit of the energy / e_K columns, kJ/mol | kcal/mol "
                   "(required for them: there is no default; u_K columns are in kT)."),
    topology: Path = typer.Option(None, help="Topology of the frames (default: the run's)."),
    yes: bool = typer.Option(False, "--yes", "-y",
                             help="Accept defaults and warnings without asking (batch jobs); "
                                  "the reference temperature / target state must be given."),
    quiet: bool = typer.Option(False, help="Print only the summary, not every step."),
    report: Path = typer.Option(None, help="Print the summary of a saved .npz and stop."),
    jobs: int = typer.Option(None, "--jobs", "-j", help=JOBS_HELP),
) -> None:
    """MBAR reweighting of a replica-exchange run (T-REMD, H-REMD, MELD) to one state.

    Prints what it found, the states, pymbar's own solver log, free energies, overlap and the
    effective number of frames, then the checks. The weights go to `mdsho build --weights`.
    """
    from . import remd
    from .remd import prompt

    if report is not None:
        typer.echo(remd.load(report).report())
        return
    paths = list(paths or [])
    kw = {}
    if energies is not None:
        kw.update(energies=energies, trajectories=paths, topology=topology,
                  energy_unit=energy_unit,
                  temperatures=([float(t) for t in temperatures.split(",")]
                                if temperatures else None))
        run_path = None
    else:
        if not paths:
            raise typer.BadParameter("give the run directory (or --energies)",
                                     param_hint="PATHS")
        runs = [p for p in paths if p.is_dir() or "groupfile" in p.name]
        if len(paths) > 1 and len(runs) == len(paths):      # segments of one Amber run
            run_path = paths
            kw.update(topology=topology)
        elif len(runs) > 1:
            raise typer.BadParameter("give several run folders / groupfiles (the segments of "
                                     "one run), or one run folder and its trajectory files",
                                     param_hint="PATHS")
        else:
            run_path = paths[0]
            kw.update(topology=topology, trajectories=paths[1:])
    try:
        rw = remd.reweight(run_path, engine=engine, temperature=temperature,
                           target_state=target_state, sections=sections, ramp_end=ramp_end,
                           burn_in=(None if burn_in is None else burn_in if burn_in == "auto"
                                    else int(burn_in)),
                           stride=stride, assume_yes=yes, verbose=not quiet, n_jobs=jobs,
                           **kw)
    except (remd.ReweightError, prompt.PromptError) as exc:
        typer.echo(f"no weights written: {exc}", err=True)
        raise typer.Exit(2) from None
    if quiet:
        typer.echo(rw.report())
    if rw.warnings and not yes:
        try:
            ok = prompt.ask_yes(f"{len(rw.warnings)} warning(s) above. Save the weights anyway?",
                                out=typer.echo)
        except prompt.PromptError:
            typer.echo(f"no weights written: {len(rw.warnings)} warning(s); read them and "
                       "rerun with --yes to accept", err=True)
            raise typer.Exit(3) from None
        if not ok:
            raise typer.Exit(3)
    rw.save(output)
    typer.echo(f"wrote {output} and {output.with_suffix('.log')}")
    typer.echo(f"next: mdsho build --weights {output} --provenance prov.yaml "
               "--output out.cif")


@app.command()
def fetch(
    accession: str = typer.Argument(
        ..., help="MDDB entry, e.g. MD-A000GI (its reference MD), or one MD: MD-A000GI.2."),
    out: Path = typer.Option(Path("mddb"), help="Folder for the downloads (one subfolder per "
                                                "entry)."),
    md: int = typer.Option(None, help="MD number, instead of the .N suffix."),
    max_frames: int = typer.Option(10000, help="Download at most this many frames (every k-th "
                                               "frame of the MD)."),
    selection: str = typer.Option("protein and not _H", help="Atoms to download, in NGL syntax "
                                  "(applied by the MDDB server; default: protein heavy atoms)."),
    provenance: Path = typer.Option(None, help="Where to write the provenance YAML (default: "
                                               "next to the trajectory)."),
) -> None:
    """Download one MD of an MDDB entry and draft its provenance YAML from the metadata."""
    from .mddb import fetch as fetch_mddb

    try:
        dl = fetch_mddb(accession, out, md=md, max_frames=max_frames, selection=selection,
                        provenance=provenance, verbose=True)
    except KeyError as exc:
        raise typer.BadParameter(exc.args[0], param_hint="ACCESSION") from None
    typer.echo(dl.report())
    typer.echo(f"next: mdsho build {dl.topology} {dl.trajectory} --provenance "
               f"{dl.provenance_path} --output {dl.accession.split('.')[0]}.cif")


@app.command("provenance")
def provenance_cmd(
    paths: list[Path] = typer.Argument(
        None, help="Run directory and/or run files (any mix); optional with --pdb/--mddb."),
    pdb: str = typer.Option(
        None, help="PDB ID of the simulated molecule: fills system (reference_PDB_id, name, "
                   "composition) from the RCSB PDB, after checking the simulated sequence, and "
                   "lists MDDB simulations and PDB-IHM entries of the same protein."),
    mddb: str = typer.Option(
        None, help="MDDB accession, if this trajectory is held by the MDDB: fills dataset "
                   "(authors, database, accession) and what the run files do not give."),
    related: bool = typer.Option(True, help="List MDDB / PDB-IHM entries of the same protein "
                                            "(with --pdb)."),
    output: Path = typer.Option(Path("provenance.yaml"), "--output", "-o",
                                help="Provenance YAML to write."),
    report: Path = typer.Option(
        None, help="Report with the source and confidence of every value: .md or .json "
                   "(default: <output>_report.md)."),
    engine: str = typer.Option(None, help="amber | gromacs | namd | openmm | meld (default: "
                                          "recognised from the files)."),
    exclude: list[str] = typer.Option(None, help="Skip files/folders matching this glob "
                                                 "(repeatable), e.g. --exclude '100cont'."),
    max_depth: int = typer.Option(4, help="How deep to look into sub-folders."),
    force: bool = typer.Option(False, help="Overwrite existing output files."),
    jobs: int = typer.Option(
        None, "--jobs", "-j", help="1 = read the files one after the other; otherwise their "
                                   "first bytes are read in parallel threads (faster on network "
                                   "file systems; the draft is the same)."),
) -> None:
    """Draft a provenance YAML from the files an MD run wrote and public databases.

    The simulation block comes from the run's own files (control files, logs, topologies,
    trajectories), never guessed: unknown values stay empty, conflicts are left empty or
    flagged. Python scripts are read statically and never run; pickles are never loaded.
    With --pdb / --mddb the dataset and system blocks are filled from the RCSB PDB and the
    MDDB (only public accessions are sent). Values are printed as they are found.
    """
    from .autoprov import draft
    from .runprov import ExtractionError

    if not paths and not pdb and not mddb:
        raise typer.BadParameter("give run files, --pdb or --mddb", param_hint="PATHS")
    report = report or output.with_name(output.stem + "_report.md")
    existing = [str(p) for p in (output, report) if p.exists()]
    if existing and not force:
        raise typer.BadParameter(f"{', '.join(existing)} exists (use --force to overwrite)",
                                 param_hint="--output/--report")
    try:
        d = draft(paths or None, pdb=pdb, mddb=mddb, engine=engine, max_depth=max_depth,
                  exclude=exclude or (), related=related, echo=typer.echo, n_jobs=jobs)
    except FileNotFoundError as exc:
        raise typer.BadParameter(str(exc), param_hint="PATHS") from None
    except KeyError as exc:
        raise typer.BadParameter(exc.args[0], param_hint="--pdb/--mddb") from None
    except ValueError as exc:
        raise typer.BadParameter(str(exc), param_hint="--engine") from None
    except ExtractionError as exc:
        typer.echo(f"no provenance written: {exc}", err=True)
        inv = exc.inventory
        if inv is not None:
            known = [f for f in inv.files if f.claims]
            typer.echo(f"  {len(inv.files)} files scanned, {len(known)} recognised:", err=True)
            for f in known[:20]:
                b = f.best
                typer.echo(f"    {f.rel}: {b.engine} {b.format}", err=True)
            if len(known) > 20:
                typer.echo(f"    ... {len(known) - 20} more", err=True)
        if exc.choice is not None and exc.choice.ambiguous:
            typer.echo("  choose one with --engine, or pass only that run's files", err=True)
        raise typer.Exit(2) from None
    d.write_yaml(output, report_name=report.name)
    d.write_report(report)
    typer.echo(f"wrote {output} and {report}")


@app.command()
def validate(
    path: Path,
    context: str = typer.Option(
        "deposition", help="Rule context: 'deposition' (strict) or 'archive' (some checks "
        "become notes)."),
) -> None:
    """Validate a file: PDBx + IHM + MDShO dictionaries, the MDShO data rules and the
    procedural mode checks."""
    from .validate import MdshoValidationError, validate_mdsho

    try:
        report = validate_mdsho(path, context=context)
    except MdshoValidationError as exc:
        typer.echo(f"{path}: {len(exc.problems)} problem(s)")
        for p in exc.problems:
            typer.echo(f"  {p}")
        for w in exc.warnings:
            typer.echo(f"  {w}")
        raise typer.Exit(1) from None
    rules = (f"{report.rules_checked} data rules" if report.rules_checked
             else "data rules skipped (needs python-ihm with ihm.data_rules)")
    typer.echo(f"{path}: valid (PDBx + IHM + MDShO dictionaries, {rules}, mode checks)")
    for w in report.warnings:
        typer.echo(f"  warning: {w}")
    for n in report.notes:
        typer.echo(f"  {n}")


@app.command("upgrade")
def upgrade_cmd(
    sources: list[Path] = typer.Argument(
        ..., help="Files written before MDShO 1.0 (mdCIF 1.0 or draft 0.5)."),
    output: Path = typer.Option(None, "--output", "-o", help="Where to write (one source)."),
    out_dir: Path = typer.Option(None, "--out-dir", help="Write each upgraded file here."),
    in_place: bool = typer.Option(False, "--in-place", help="Replace each source."),
    check: bool = typer.Option(True, "--validate/--no-validate",
                               help="Validate each upgraded file."),
) -> None:
    """Convert files written before MDShO 1.0 to 1.0: mdCIF 1.0 (the _mdcif_ tables renamed
    _mdsho_) or draft 0.5 (atom_site ids, model_id keys, fs/ns)."""
    import os
    import tempfile

    from .upgrade import UpgradeError, upgrade
    from .validate import MdshoValidationError, validate_mdsho

    if sum(x is not None and x is not False for x in (output, out_dir, in_place or None)) != 1:
        typer.echo("give exactly one of --output, --out-dir or --in-place", err=True)
        raise typer.Exit(2)
    if output is not None and len(sources) != 1:
        typer.echo("--output takes one source; use --out-dir for several", err=True)
        raise typer.Exit(2)
    failed = 0
    for src in sources:
        if in_place:
            fd, tmp = tempfile.mkstemp(suffix=src.suffix, dir=src.parent)
            os.close(fd)
            dst = Path(tmp)
        else:
            dst = output if output is not None else Path(out_dir) / src.name
            dst.parent.mkdir(parents=True, exist_ok=True)
        try:
            report = upgrade(src, dst)
        except (UpgradeError, ValueError) as exc:
            typer.echo(f"{src}: not upgraded: {exc}", err=True)
            if in_place:
                dst.unlink(missing_ok=True)
            failed += 1
            continue
        if in_place:
            os.replace(dst, src)
            dst = report.output = src
        typer.echo(str(report))
        if check:
            try:
                validate_mdsho(dst)
                typer.echo("  valid")
            except MdshoValidationError as exc:
                failed += 1
                for p in exc.problems:
                    typer.echo(f"  {p}")
    if failed:
        raise typer.Exit(1)


def _simulation_line(sim: dict) -> str:
    """'AMBER 22, T-REMD, ff19SB, implicit GB-Neck2, NVT, 300 K, 0.002 ps (2 fs), ...'."""
    from . import units
    from .provenance import QUANTITIES

    def val(key):
        v = sim.get(key)
        return sim.get(f"{key}_details") if v == "other" else v

    parts = [" ".join(str(x) for x in (sim.get("engine"), sim.get("engine_version")) if x),
             val("sampling_method"),
             ", ".join(d if n == "other" else n for n, d in sim.get("force_fields", [])),
             {"explicit": f"{val('water_model') or ''} water".strip(),
              "implicit": f"implicit {val('implicit_solvent_model') or ''}".strip(),
              "vacuum": "vacuum"}.get(sim.get("solvent_type"), ""),
             val("ensemble")]
    for key, quantity in QUANTITIES.items():
        if sim.get(key) is not None:
            parts.append(f"{key} {units.describe(sim[key], quantity)}")
    for key in ("num_replicas", "thermostat", "barostat", "electrostatics", "constraints",
                "box_type"):
        if sim.get(key) not in (None, ""):
            parts.append(f"{key} {val(key)}")
    if sim.get("hydrogen_mass_repartitioning") == "YES":
        parts.append("HMR")
    return ", ".join(p for p in parts if p)


def _var(ms):
    return "/".join(f"{100 * v:.0f}" for v in ms.variance_fraction)


@app.command()
def info(path: Path) -> None:
    """Summarize models, provenance and modes stored in an MDShO file."""
    from .reader import read_mdsho

    data = read_mdsho(path)
    system = data.system
    typer.echo(f"{path}: {system.title}")
    if data.simulation:
        typer.echo("  simulation: " + _simulation_line(data.simulation))
    c = data.clustering
    if c:
        method = c.get("method_details") if c.get("method") == "other" else c.get("method")
        feature = c.get("feature", "")
        if c.get("num_feature_dimensions"):
            feature += f" ({c['num_feature_dimensions']} dimensions)"
        params = ", ".join(f"{k}={v}" for k, v in c.get("parameters", {}).items())
        typer.echo(f"  clustering: {method} on {feature}"
                   + (f" [{params}]" if params else "")
                   + (f", atoms '{c['atom_selection']}'" if c.get("atom_selection") else ""))
    g = data.global_modes
    if g is not None:
        typer.echo(f"  global: {g.n_modes} {g.method} modes of {g.n_frames} frames on "
                   f"{len(g.atom_indices)} atoms, var% {_var(g)}")
    r = data.reweighting
    if r:
        target = r.get("target_state") or (f"{r['temperature']:g} K"
                                            if r.get("temperature") is not None else "?")
        quality = ", ".join(f"{label} {r[k]:{fmt}}" for k, label, fmt in (
            ("effective_sample_size", "ESS", ".0f"), ("overlap_scalar", "overlap", ".3f"),
            ("min_neighbour_overlap", "min neighbour overlap", ".3f")) if r.get(k) is not None)
        typer.echo(f"  reweighting: {r.get('method')} ({r.get('sampling_method', '')}) to "
                   f"{target}, {r.get('num_frames_used', '?')} frames from "
                   f"{r.get('num_states', '?')} states" + (f", {quality}" if quality else ""))
    p = data.projection
    if p is not None:
        noise = (p["model_id"] == 0).mean()
        typer.echo(f"  projections: {len(p['frame'])} frames on global modes 1-3"
                   + (f", {100 * noise:.1f}% in no deposited cluster" if noise else ""))
    ens = {id(e.model_group): e for e in system.ensembles}
    for group, model in system._all_models():
        e = ens.get(id(group))
        n_atoms = sum(1 for _ in model.get_atoms())
        line = f"  model {model._id}: {model.name}, {n_atoms} atoms"
        if e is not None:
            line += f", {e.num_models} frames, precision {e.precision:.2f} A"
        if int(model._id) in data.populations:
            pop, eff = data.populations[int(model._id)]
            line += f", {100 * pop:.1f}% weighted (ESS {eff:.0f})"
        ms = data.mode_sets.get(int(model._id))
        if ms is not None:
            line += (f", {ms.n_modes} {ms.method} modes on {len(ms.atom_indices)} atoms, "
                     f"var% {_var(ms)}")
        typer.echo(line)
        if group.details:
            typer.echo(f"      {group.details}")


@app.command()
def landscape(
    path: Path,
    output: Path = typer.Option(None, help="Image file (default: <file>_landscape.png)."),
    reference: str = typer.Option(
        None, help="Also project the models of a PDB entry (ID or mmCIF file) onto the PCs."),
    unweighted: bool = typer.Option(
        False, help="Reweighted files: show the raw sampling instead of shading by weight."),
) -> None:
    """Plot the frames on global PCs 1-3, coloured by cluster, from the file alone."""
    from .plot import plot_landscape

    out = output or path.with_name(path.stem + "_landscape.png")
    plot_landscape(path, out, reference=reference, unweighted=unweighted)
    typer.echo(f"wrote {out}")


if __name__ == "__main__":
    app()
