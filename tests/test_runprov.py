"""mdcif.runprov / `mdcif provenance`: provenance from MD run files.

Fixtures: tests/data/runprov/ (trimmed real runs, see its README) and the two read-only REMD
sets in tests/data/remd_*; ambiguous, conflicting, unsafe and partial inputs are built in
tmp_path from those files.
"""

import json
import pickle
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

pytest.importorskip("mddbmeta")

from typer.testing import CliRunner  # noqa: E402

from mdcif.cli import app  # noqa: E402
from mdcif.provenance import load_provenance, provenance_from_dict  # noqa: E402
from mdcif.runprov import ExtractionError, extract  # noqa: E402
from mdcif.runprov.evidence import Confidence, Evidence, resolve  # noqa: E402

DATA = Path(__file__).parent / "data"
RP = DATA / "runprov"
REPO = Path(__file__).resolve().parents[1]


def v(ex, name):
    return ex.results[name].value


def conf(ex, name):
    c = ex.results[name].chosen
    return c.confidence.value if c else None


def snapshot(d: Path):
    return sorted((str(p.relative_to(d)), p.stat().st_size, p.stat().st_mtime_ns)
                  for p in d.rglob("*"))


def copy(src: Path, dst: Path, names=None) -> Path:
    dst.mkdir(parents=True, exist_ok=True)
    for p in src.iterdir():
        if names is None or p.name in names:
            if p.is_dir():
                shutil.copytree(p, dst / p.name)
            else:
                shutil.copy(p, dst / p.name)
    return dst


# ---------------------------------------------------------------- evidence rules

def test_resolve_rules():
    hi = Evidence("timestep", 0.004, "a.out", method="log", confidence=Confidence.HIGH)
    md = Evidence("timestep", 0.002, "a.in", method="input", confidence=Confidence.MEDIUM)
    r = resolve("timestep", [md, hi])
    assert (r.value, r.status) == (0.004, "resolved") and r.chosen is hi
    assert "overruled" in r.notes[0]
    md2 = Evidence("timestep", 0.003, "b.in", method="input", confidence=Confidence.MEDIUM)
    r = resolve("timestep", [md, md2])
    assert r.value is None and r.status == "conflict"
    r = resolve("length", [Evidence("length", 403650.0, "x", method="log",
                                    confidence=Confidence.HIGH),
                           Evidence("length", 403648.0, "y", method="log",
                                    confidence=Confidence.HIGH)], tol=2.0 + 1e-9)
    assert r.value == 403650.0 and r.status == "found"
    assert resolve("engine", []).status == "missing"


# ---------------------------------------------------------------- AMBER

def test_gb1_meld_amber_matches_the_hand_written_yaml():
    """Trimmed copy of the real 3GB1 run (pmemd.cuda.MPI -rem 6): every value the GB1 tutorial
    YAML states, except temperature (a 300-550 K ladder: left empty on purpose)."""
    ex = extract([RP / "amber_meld_3gb1"])
    hand = load_provenance(REPO / "examples/create/1_basic/provenance.yaml").simulation
    found = provenance_from_dict({"simulation": ex.values()}).simulation
    for name in ("engine", "engine_version", "force_fields", "solvent_type",
                 "implicit_solvent_model", "ensemble", "timestep", "length", "num_replicas",
                 "sampling_method", "frame_interval"):
        assert getattr(found, name) == getattr(hand, name), name
    assert v(ex, "temperature") is None and v(ex, "pressure") is None
    assert any("ladder 300.00-550.00 K" in f.message for f in ex.flags if f.level == "review")
    assert conf(ex, "force_field") == "high"          # leap.log linked through HMR.in
    assert "reached 403650 ps (403.65 ns) of 500000 ps (500 ns) planned" in \
        " ".join(ex.results["length"].notes)
    assert "MELD restraints (restraints.indxf, restraints.disang)" in ex.details
    cont = [s for s in ex.facts.segments if s.name.startswith("100cont")]
    assert cont and cont[0].ran is False and cont[0] not in ex.selection.chosen


def test_amber_multistage_pipeline(tmp_path):
    """sander min -> heat -> equil -> prod1 -> prod2: stages recognised, prod1 + prod2 chained;
    NetCDF trajectories (written here) give the frame interval."""
    from scipy.io import netcdf_file

    d = copy(RP / "amber_npt", tmp_path / "run")
    for name, t0 in (("prod1.nc", 2.0), ("prod2.nc", 4.0)):
        with netcdf_file(d / name, "w", version=2) as nc:
            nc.Conventions, nc.ConventionVersion, nc.program = "AMBER", "1.0", "sander"
            nc.createDimension("frame", None)
            nc.createDimension("spatial", 3)
            nc.createDimension("atom", 2)
            t = nc.createVariable("time", "f", ("frame",))
            t.units = "picosecond"
            x = nc.createVariable("coordinates", "f", ("frame", "atom", "spatial"))
            t[:] = [t0 + 0.2 * (i + 1) for i in range(10)]
            x[:] = np.zeros((10, 2, 3), dtype="f4")
    ex = extract([d])
    stages = {s.name: s.stage for s in ex.facts.segments}
    assert stages == {"min.out": "minimization", "heat.out": "heating",
                      "equil.out": "equilibration", "prod1.out": "production",
                      "prod2.out": "production"}
    assert ex.selection.mode == "chain"
    assert (v(ex, "engine"), v(ex, "ensemble"), v(ex, "temperature"), v(ex, "pressure"),
            v(ex, "timestep"), v(ex, "length")) == ("AMBER", "NPT", 300.0, 1.0, 0.002, 4.0)
    assert (v(ex, "force_field"), v(ex, "water_model")) == ("ff14SB", "TIP3P")
    assert v(ex, "frame_interval") == 0.2
    assert ex.results["frame_interval"].chosen.method == "trajectory"
    assert v(ex, "sampling_method") == "none" and conf(ex, "num_replicas") == "low"
    values = ex.values()
    assert (values["barostat"], values["electrostatics"]) == ("Monte-Carlo", "PME")
    assert "Monte Carlo barostat" in values["barostat_details"]
    assert "barostat" not in ex.details                    # said once, in its own item
    assert "mdinfo" in " ".join(n for s in ex.facts.segments for n in s.notes)  # shared: unused


def test_amber_conflicts(tmp_path):
    # the mdout (what ran) overrules the mdin (what was asked): resolved, flagged
    d = copy(RP / "amber_npt", tmp_path / "a")
    for name in ("prod1.in", "prod2.in"):
        p = d / name
        p.write_text(p.read_text().replace("temp0=300.0", "temp0=310.0"))
    ex = extract([d])
    r = ex.results["temperature"]
    assert r.value == 300.0 and r.status == "resolved" and r.chosen.method == "log"
    assert any("310" in x for x in ex.review_items())
    # two production inputs, no logs, different dt: unresolved, left empty
    d = copy(RP / "amber_npt", tmp_path / "b", names={"prod1.in", "prod2.in"})
    p = d / "prod2.in"
    p.write_text(p.read_text().replace("dt=0.002", "dt=0.004"))
    ex = extract([d])
    assert ex.selection.mode == "ambiguous"
    assert v(ex, "timestep") is None and ex.results["timestep"].status == "conflict"
    assert v(ex, "temperature") == 300.0                 # agreed by both
    assert v(ex, "engine_version") is None                 # no mdout: no version
    assert v(ex, "length") is None                      # planned only
    assert v(ex, "sampling_method") is None              # a bare mdin cannot show -rem


def test_sander_trem_fixture_read_only():
    d = DATA / "remd_trem_2f4k"
    before = snapshot(d)
    ex = extract([d])
    assert snapshot(d) == before
    assert (v(ex, "engine"), v(ex, "timestep"), v(ex, "num_replicas"),
            v(ex, "sampling_method"), v(ex, "ensemble")) == ("AMBER", 0.002, 6, "T-REMD", "NVT")
    assert v(ex, "water_model") == "implicit: GB-OBC(II) (igb=5)"
    values = ex.values()
    assert (values["solvent_type"], values["implicit_solvent_model"],
            values["implicit_solvent_model_details"]) == ("implicit", "GB-OBC(II)", "igb=5")
    assert v(ex, "temperature") is None and ex.facts.ladder[:2] == [300.0, 308.5]
    assert v(ex, "engine_version") is None and v(ex, "force_field") is None
    assert v(ex, "length") is None                      # cpptraj copies, no mdout
    r = ex.results["frame_interval"]                     # ntwx x dt beats the cpptraj copy
    assert r.value == 0.5 and r.status == "resolved"
    missing = {role for _, role, _ in ex.missing_files}
    assert {"log", "build"} <= missing


def test_pmemd_meld_fixture():
    ex = extract([DATA / "remd_meld_2n2u"])
    assert (v(ex, "timestep"), v(ex, "num_replicas"), v(ex, "frame_interval")) == \
        (0.0035, 30, 50.001)
    assert v(ex, "sampling_method").startswith("MELD")
    assert "adaptive ladder" in ex.details


# ---------------------------------------------------------------- GROMACS

def test_gromacs_run():
    ex = extract([RP / "gromacs_npt"])
    stages = {s.name: s.stage for s in ex.facts.segments}
    assert stages["em.log"] == "minimization" and stages["nvt.log"] == "equilibration"
    assert [s.name for s in ex.selection.chosen] == ["md.log"]
    assert (v(ex, "engine"), v(ex, "ensemble"), v(ex, "temperature"), v(ex, "pressure"),
            v(ex, "timestep"), v(ex, "length"), v(ex, "frame_interval")) == \
        ("GROMACS", "NPT", 300.0, 1.0, 0.002, 2.0, 0.2)
    assert v(ex, "engine_version").startswith("2022.3")
    assert (v(ex, "force_field"), v(ex, "water_model")) == ("ff99SB-ILDN", "TIP3P")
    assert conf(ex, "pressure") == "high"              # ref-p matrix in md.log


def test_gromacs_mdp_only_is_partial(tmp_path):
    d = copy(RP / "gromacs_npt", tmp_path / "g", names={"md.mdp"})
    ex = extract([d])
    assert (v(ex, "engine"), conf(ex, "engine")) == ("GROMACS", "medium")
    assert v(ex, "engine_version") is None and v(ex, "force_field") is None
    assert v(ex, "length") is None
    assert "planned 2 ps" in " ".join(ex.results["length"].notes)
    assert v(ex, "pressure") == 1.0 and conf(ex, "pressure") == "medium"
    roles = {role for _, role, _ in ex.missing_files}
    assert {"log", "topology", "trajectory"} <= roles


# ---------------------------------------------------------------- NAMD

def test_namd_amber_mode():
    ex = extract([RP / "namd_amber"])
    assert (v(ex, "engine"), v(ex, "engine_version"), v(ex, "ensemble"),
            v(ex, "temperature"), v(ex, "pressure"), v(ex, "timestep"),
            v(ex, "length"), v(ex, "frame_interval")) == \
        ("NAMD", "2.14b1 (Linux-x86_64-verbs-smp)", "NPT", 300.0, 1.01325, 0.002, 1.0, 0.1)
    assert v(ex, "force_field") is None                   # amber on, no tleap files given
    assert "build" in {role for _, role, _ in ex.missing_files}


NAMD_CONF = """# CHARMM membrane-like test config
set temp 310
structure        sys.psf
coordinates      sys.pdb
paraTypeCharmm   on
parameters       par_all36m_prot.prm
parameters       toppar_water_ions.str
temperature      $temp
timestep         2.0
rigidBonds       all
langevin         on
langevinTemp     {temp}
langevinPiston   on
langevinPistonTarget 1.01325
useConstantArea  yes
dcdfreq          5000
run              500000
"""

PSF = """PSF

       1 !NTITLE
 REMARKS test

       6 !NATOM
       1 W1   1        TIP3 OH2  OT    -0.834000       15.9994           0
       2 W1   1        TIP3 H1   HT     0.417000        1.0080           0
       3 W1   1        TIP3 H2   HT     0.417000        1.0080           0
       4 W1   2        TIP3 OH2  OT    -0.834000       15.9994           0
       5 W1   2        TIP3 H1   HT     0.417000        1.0080           0
       6 W1   2        TIP3 H2   HT     0.417000        1.0080           0

       0 !NBOND: bonds
"""


def test_namd_charmm_config_only(tmp_path):
    d = tmp_path / "namd"
    d.mkdir()
    (d / "md.namd").write_text(NAMD_CONF.format(temp="$temp"))
    (d / "sys.psf").write_text(PSF)
    ex = extract([d])
    assert (v(ex, "force_field"), v(ex, "water_model"), v(ex, "ensemble"),
            v(ex, "temperature"), v(ex, "pressure"), v(ex, "timestep"),
            v(ex, "frame_interval")) == \
        ("CHARMM36m", "TIP3P (CHARMM)", "NPAT", 310.0, 1.01325, 0.002, 10.0)
    assert ex.values()["water_model"] == "TIP3P-CHARMM"
    assert conf(ex, "temperature") == "medium"
    assert v(ex, "length") is None and v(ex, "engine_version") is None


def test_namd_unresolved_tcl(tmp_path):
    d = tmp_path / "namd"
    d.mkdir()
    (d / "md.namd").write_text(NAMD_CONF.format(temp="[expr $temp*1.0]"))
    ex = extract([d])
    assert v(ex, "temperature") is None
    assert any("Tcl" in f.message for f in ex.flags)


# ---------------------------------------------------------------- OpenMM

def test_openmm_run():
    ex = extract([RP / "openmm_npt"])
    assert (v(ex, "engine"), v(ex, "engine_version"), v(ex, "force_field"),
            v(ex, "water_model"), v(ex, "ensemble"), v(ex, "temperature"),
            v(ex, "pressure"), v(ex, "timestep"), v(ex, "length"),
            v(ex, "frame_interval")) == \
        ("OpenMM", "7.7", "ff14SB", "TIP3P-FB", "NPT", 300.0, 1.01325, 0.004, 4.0, 0.4)
    assert conf(ex, "pressure") == "high"             # serialized barostat
    assert v(ex, "hydrogen_mass_repartitioning") is True
    assert "hydrogen mass" not in ex.details           # the structured item says it
    assert "state.chk" in ex.facts.not_read


def test_openmm_script_only(tmp_path):
    d = copy(RP / "openmm_npt", tmp_path / "o", names={"run_md.py"})
    ex = extract([d])
    assert v(ex, "pressure") == 1.01325               # 1 * atmosphere, converted
    assert ex.results["pressure"].chosen.raw.startswith("MonteCarloBarostat(1 * atmosphere")
    assert conf(ex, "timestep") == "medium" and v(ex, "timestep") == 0.004
    assert v(ex, "engine_version") is None and v(ex, "length") is None


# ---------------------------------------------------------------- MELD (OpenMM) and safety

SETUP = '''#!/usr/bin/env python
import pathlib
pathlib.Path("{sentinel}").touch()           # would run if the script were executed
import meld
from meld import unit as u
from meld.system.builders import AmberOptions, AmberSystemBuilder

N_REPLICAS = 8
N_STEPS = 2000
BLOCK_SIZE = 100


def setup_system():
    options = AmberOptions(forcefield="ff14sbside", implicit_solvent_model="gbNeck2",
                           use_big_timestep=True)
    builder = AmberSystemBuilder(options)
    s = builder.build_system([]).finalize()
    s.temperature_scaler = meld.GeometricTemperatureScaler(0, 0.3, 300.0 * u.kelvin,
                                                           450.0 * u.kelvin)
    run = meld.RunOptions(timesteps=11111, minimize_steps=20000)
    remd = meld.LeaderReplicaExchangeRunner(N_REPLICAS, max_steps=N_STEPS)
    store = meld.DataStore(None, N_REPLICAS, None, block_size=BLOCK_SIZE)
    return s

setup_system()
'''
REMD_LOG = """Launching replica exchange on leader
Meld version is 0.6.1
OpenMM_Meld version is 0.6.1
Using CUDA platform.
Running replica exchange step 1 of 2000.
Running replica exchange step 1500 of 2000.
"""


class _Evil:
    def __init__(self, path):
        self.path = path

    def __reduce__(self):
        return (Path.touch, (Path(self.path),))


def test_meld_openmm_never_runs_or_unpickles(tmp_path):
    d = tmp_path / "meld"
    (d / "Logs").mkdir(parents=True)
    (d / "Data").mkdir()
    sentinel = tmp_path / "EXECUTED"
    unpickled = tmp_path / "UNPICKLED"
    (d / "setup_meld.py").write_text(SETUP.format(sentinel=sentinel))
    (d / "Logs" / "remd_000.log").write_text(REMD_LOG)
    for name in ("system.dat", "data_store.dat", "run_options.dat"):
        (d / "Data" / name).write_bytes(pickle.dumps(_Evil(unpickled)))
    ex = extract([d])
    assert not sentinel.exists() and not unpickled.exists()
    assert set(ex.facts.not_read) >= {"Data/system.dat", "Data/data_store.dat"}
    assert (v(ex, "engine"), v(ex, "engine_version"), v(ex, "force_field"),
            v(ex, "water_model"), v(ex, "timestep"), v(ex, "num_replicas"),
            v(ex, "ensemble")) == \
        ("MELD", "0.6.1", "ff14SBonlysc", "implicit: GB-Neck2 (implicit_solvent_model=gbNeck2)",
         0.0035, 8, "NVT")
    assert v(ex, "temperature") is None                 # 300-450 K ladder
    assert v(ex, "length") == pytest.approx(1500 * 11111 * 0.0035)
    assert v(ex, "frame_interval") == pytest.approx(11111 * 0.0035)


def test_meld_data_store(tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    d = tmp_path / "meld"
    (d / "Data" / "Blocks").mkdir(parents=True)
    (d / "setup_meld.py").write_text(SETUP.format(sentinel=tmp_path / "EXECUTED"))
    with netCDF4.Dataset(d / "Data" / "Blocks" / "block_000000.nc", "w") as nc:
        nc.createDimension("n_replicas", 8)
        nc.createDimension("timesteps", None)
        a = nc.createVariable("alphas", "f8", ("n_replicas", "timesteps"))
        for t in range(5):
            a[:, t] = [i / 7 for i in range(8)]
    ex = extract([d])
    assert v(ex, "num_replicas") == 8 and conf(ex, "num_replicas") == "high"
    assert not (tmp_path / "EXECUTED").exists()


def test_openmm_script_is_not_executed(tmp_path):
    d = copy(RP / "openmm_npt", tmp_path / "o", names={"run_md.py"})
    sentinel = tmp_path / "EXECUTED"
    p = d / "run_md.py"
    p.write_text(f'import os\nos.system("touch {sentinel}")\n' + p.read_text())
    extract([d])
    assert not sentinel.exists()


# ---------------------------------------------------------------- unrecognised / ambiguous

def test_unrecognised_files(tmp_path):
    from scipy.io import netcdf_file

    d = tmp_path / "misc"
    d.mkdir()
    (d / "run.log").write_text("job started\nall good\n")
    (d / "config.xml").write_text('<?xml version="1.0"?>\n<settings a="1"/>\n')
    (d / "notes.dat").write_text("1 2 3\n")
    (d / "script.py").write_text("print('hello')\n")
    with netcdf_file(d / "data.nc", "w") as nc:
        nc.createDimension("x", 3)
        nc.createVariable("v", "f", ("x",))[:] = [1, 2, 3]
    with pytest.raises(ExtractionError) as err:
        extract([d])
    assert "no control or log file" in str(err.value)
    r = CliRunner().invoke(app, ["provenance", str(d), "-o", str(tmp_path / "p.yaml")])
    assert r.exit_code == 2 and not (tmp_path / "p.yaml").exists()
    # forcing an engine gives an empty draft that says why
    ex = extract([d], engine="amber")
    assert all(v(ex, f) is None for f in ex.results)
    assert "AMBER conventions" in ex.facts.ignored["data.nc"]


def test_two_engines_need_a_choice(tmp_path):
    d = tmp_path / "mixed"
    copy(RP / "amber_npt", d, names={"prod1.in", "prod1.out"})
    copy(RP / "gromacs_npt", d, names={"md.mdp", "md.log"})
    with pytest.raises(ExtractionError) as err:
        extract([d])
    assert err.value.choice.ambiguous and "amber" in str(err.value) and "gromacs" in str(err.value)
    r = CliRunner().invoke(app, ["provenance", str(d), "-o", str(tmp_path / "p.yaml")])
    assert r.exit_code == 2 and "--engine" in r.output
    ex = extract([d], engine="gromacs")
    assert v(ex, "engine") == "GROMACS" and "amber" in ex.facts.ignored["prod1.out"]


def test_file_claimed_by_two_engines(tmp_path):
    d = tmp_path / "x"
    d.mkdir()
    (d / "md.conf").write_text("integrator = md\nnsteps = 1000\ndt = 0.002\ntcoupl = V-rescale\n"
                               "structure x.psf\ntimestep 2.0\nlangevin on\ncutoff 12\n"
                               "run 1000\n")
    with pytest.raises(ExtractionError) as err:
        extract([d])
    f = err.value.inventory.files[0]
    assert {c.engine for c in f.ambiguous} == {"gromacs", "namd"}


# ---------------------------------------------------------------- CLI and outputs

def test_cli_writes_yaml_and_report(tmp_path):
    src = RP / "amber_meld_3gb1"
    before = snapshot(src)
    out, rep = tmp_path / "prov.yaml", tmp_path / "prov_report.md"
    r = CliRunner().invoke(app, ["provenance", str(src), "-o", str(out)])
    assert r.exit_code == 0, r.output
    assert snapshot(src) == before                        # nothing written into the run
    text = out.read_text()
    assert text.startswith("# Drafted by `mdcif provenance`")
    raw = yaml.safe_load(text)
    assert raw["simulation"]["temperature"] is None     # nulls kept in the file
    assert raw["simulation"]["length"] == 403650.0       # ps (Amber units)
    assert raw["simulation"]["force_fields"] == [{"name": "ff19SB", "details": "none"}]
    assert all(x is None for x in raw["modes"].values())  # no analysis choice pre-filled
    assert raw["dataset"]["authors"] == [] and raw["system"]["name"] == ""
    prov = load_provenance(out)                           # loads with mdcif's own reader
    assert prov.simulation.engine == "AMBER" and prov.simulation.num_replicas == 30
    report = rep.read_text()
    for word in ("## Values", "## For review", "## Not found", "## Run segments", "## Files",
                 "## Limits", "never executed"):
        assert word in report
    assert "example.org" not in text + report             # run.sh's --mail-user stays out
    # no overwrite without --force; JSON report on request
    r = CliRunner().invoke(app, ["provenance", str(src), "-o", str(out)])
    assert r.exit_code == 2 and "exists" in r.output
    js = tmp_path / "r.json"
    r = CliRunner().invoke(app, ["provenance", str(src), "-o", str(out), "--report", str(js),
                                 "--force"])
    assert r.exit_code == 0
    d = json.loads(js.read_text())
    assert d["fields"]["timestep"]["chosen"]["confidence"] == "high"
    assert d["fields"]["timestep"]["unit"] == "ps"


def test_cli_exclude_and_missing_path(tmp_path):
    r = CliRunner().invoke(app, ["provenance", str(RP / "amber_meld_3gb1"), "-o",
                                 str(tmp_path / "p.yaml"), "--exclude", "100cont"])
    assert r.exit_code == 0
    rep = (tmp_path / "p_report.md").read_text()
    assert "100cont/ (excluded (--exclude))" in rep
    r = CliRunner().invoke(app, ["provenance", str(tmp_path / "nope"), "-o",
                                 str(tmp_path / "q.yaml")])
    assert r.exit_code == 2


def test_docs_list_every_engine():
    doc = REPO / "docs" / "runprov.md"
    if not doc.exists():
        pytest.skip("docs/runprov.md not in this checkout")
    from mdcif.runprov.requirements import REQUIREMENTS
    text = doc.read_text()
    for engine in ("AMBER", "GROMACS", "NAMD", "OpenMM", "MELD"):
        assert engine in text
    assert set(REQUIREMENTS) == {"amber", "gromacs", "namd", "openmm", "meld"}
