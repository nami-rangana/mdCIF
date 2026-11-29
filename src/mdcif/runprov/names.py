"""Canonical labels for what the run files name: engines, force fields, water and solvent models.

Force-field and water tables come from mddbmeta (its tleap, GROMACS, NAMD and OpenMM tables);
this module only shortens them to the style of the mdcif examples ("ff19SB", "TIP3P").
"""

from __future__ import annotations

ENGINES = {"amber": "AMBER", "gromacs": "GROMACS", "namd": "NAMD", "openmm": "OpenMM",
           "meld": "MELD"}

# Amber igb -> generalized Born model (Amber manual, &cntrl igb)
AMBER_GB = {1: "GB-HCT", 2: "GB-OBC(I)", 5: "GB-OBC(II)", 7: "GBn", 8: "GB-Neck2"}

# MELD implicit_solvent_model / OpenMM implicit xml -> model
MELD_GB = {"obc": "GB-OBC(II)", "gbneck": "GBn", "gbneck2": "GB-Neck2"}
OPENMM_IMPLICIT = {"hct": "GB-HCT", "obc1": "GB-OBC(I)", "obc2": "GB-OBC(II)", "gbn": "GBn",
                   "gbn2": "GB-Neck2"}

# Amber thermostats (ntt) and barostats (barostat), for details
AMBER_THERMOSTATS = {1: "Berendsen", 2: "Andersen", 3: "Langevin", 9: "OIN", 10: "SINR",
                     11: "Bussi"}
AMBER_BAROSTATS = {1: "Berendsen", 2: "Monte Carlo"}

# Amber -rem values (groupfile / command line), sander and pmemd manuals; 6 is the lab's
# pmemd MELD port (rem.log: "MELD: combined temperature + Hamiltonian exchange")
AMBER_REM = {1: "T-REMD", 3: "H-REMD", 4: "pH-REMD", 5: "E-REMD", -1: "multidimensional REMD",
             6: "MELD: temperature + Hamiltonian replica exchange"}

MELD_SAMPLING = "MELD: temperature + Hamiltonian replica exchange"


def short_ff(label: str) -> str:
    """'Amber ff19SB' -> 'ff19SB'; other labels unchanged."""
    return label[len("Amber "):] if label.startswith("Amber ff") else label


def join(labels: list[str]) -> str:
    out: list[str] = []
    for lab in labels:
        if lab and lab not in out:
            out.append(lab)
    return ", ".join(out)


def implicit(model: str, extra: str = "") -> str:
    """The water_model text for implicit solvent, as in the GB1 example."""
    return f"implicit: {model}" + (f" ({extra})" if extra else "")
