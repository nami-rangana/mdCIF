"""Which run files each engine needs (the table in docs/runprov.md, as data).

``minimum``: either group alone gives a partial result. ``complete``: what each extra file
adds. Each item is (role, description); roles match :mod:`.inventory`. The report lists the
items whose role was not found among the files read.
"""

from __future__ import annotations

REQUIREMENTS: dict[str, dict[str, list[tuple[str, str]]]] = {
    "amber": {
        "minimum": [
            ("log", "mdout: version, echoed and resolved control data, achieved time"),
            ("control", "mdin: settings only (no version, no achieved length)"),
        ],
        "complete": [
            ("build", "tleap input or leap.log: force field and water model (a prmtop does "
                      "not record them)"),
            ("topology", "prmtop: atoms, box, water residues"),
            ("trajectory", "NetCDF trajectory: frame interval and achieved time"),
            ("info", "mdinfo: latest time when the mdout is still buffered"),
            ("restart", "restart rst7/ncrst: continuity between segments"),
            ("replica_exchange", "groupfile + rem.log (REMD only): exchange type, replicas, "
                                 "ladder"),
        ],
    },
    "gromacs": {
        "minimum": [
            ("log", "md.log: version, all resolved Input Parameters, achieved steps"),
            ("control", ".mdp: settings only"),
        ],
        "complete": [
            ("topology", "topol.top (+ .itp includes): force field and water model; .tpr "
                         "header: version, atoms"),
            ("trajectory", ".xtc/.trr: frame interval and achieved time"),
            ("structure", ".gro: box"),
            ("checkpoint", ".cpt: marks a continuation (not parsed)"),
        ],
    },
    "namd": {
        "minimum": [
            ("log", "NAMD log: version, Info: settings, steps run"),
            ("control", "config: settings (Tcl `set` substitution only)"),
        ],
        "complete": [
            ("topology", "psf: water residue names"),
            ("build", "CHARMM parameter / stream files named in the config: force field"),
            ("trajectory", ".dcd header: frame interval, frames"),
            ("restart", ".xsc/.coor/.vel: end step"),
        ],
    },
    "openmm": {
        "minimum": [
            ("control", "the run script (read statically): force field, integrator, barostat, "
                        "reporters, steps"),
        ],
        "complete": [
            ("log", "StateDataReporter CSV: achieved steps and time"),
            ("serialized", "serialized System/Integrator/State XML: openmmVersion (the only "
                           "version source), barostat pressure, step size"),
            ("trajectory", "DCD/XTC: frame interval, frames"),
            ("topology", "the topology the script reads (prmtop/psf/top) and its build log"),
            ("checkpoint", ".chk (listed, binary, not read)"),
        ],
    },
    "meld": {
        "minimum": [
            ("control", "setup_meld.py (read statically): replicas, steps, builder and run "
                        "options, temperature scaler"),
        ],
        "complete": [
            ("log", "Logs/remd_*.log or remd.log: MELD version, steps done"),
            ("data_store", "Data/Blocks/block_*.nc: replicas, frames, alphas (needs netCDF4)"),
            ("pickle", "Data/*.dat: pickles, never read (settings stored only there stay "
                       "unknown)"),
        ],
    },
}
