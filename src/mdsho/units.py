"""Units: mdsho stores simulation data in the Amber unit system.

Coordinates, mode vectors and projections are in angstroms, as in every mmCIF file. Simulation
quantities use Amber's units, the same everywhere in the file and declared item by item in the
extension dictionary (``_item_units.code``):

============  ==========  ==============================================
quantity      unit        items (examples)
============  ==========  ==============================================
length        angstrom    nonbonded cutoff, coordinates, projections
time          ps          timestep (0.002), length, frame interval
temperature   K           reference temperature
pressure      bar         reference pressure
energy        kcal/mol    energies read for reweighting
mass          amu         element masses of quasi-harmonic modes
rate          1/ps        Langevin collision frequency
============  ==========  ==============================================

Values read from other engines are converted here, and nowhere else: :func:`to_amber` for a
number with a known unit, :func:`parse` for user text such as ``"2 fs"`` or ``"1 atm"`` (a bare
number is taken to be in Amber units already).
"""

from __future__ import annotations

import math
import re

#: The Amber unit of each quantity mdsho stores.
AMBER = {"length": "angstrom", "time": "ps", "temperature": "K", "pressure": "bar",
         "energy": "kcal/mol", "mass": "amu", "rate": "1/ps"}

# unit (lower case, as written by engines and people) -> (quantity, factor to the Amber unit)
_FACTORS = {
    # length
    "angstrom": ("length", 1.0), "angstroms": ("length", 1.0), "a": ("length", 1.0),
    "å": ("length", 1.0), "ang": ("length", 1.0), "nm": ("length", 10.0),
    "nanometer": ("length", 10.0), "nanometers": ("length", 10.0),
    "nanometre": ("length", 10.0), "nanometres": ("length", 10.0), "pm": ("length", 0.01),
    # time
    "fs": ("time", 1e-3), "femtosecond": ("time", 1e-3), "femtoseconds": ("time", 1e-3),
    "ps": ("time", 1.0), "picosecond": ("time", 1.0), "picoseconds": ("time", 1.0),
    "ns": ("time", 1e3), "nanosecond": ("time", 1e3), "nanoseconds": ("time", 1e3),
    "us": ("time", 1e6), "µs": ("time", 1e6), "μs": ("time", 1e6),
    "microsecond": ("time", 1e6), "microseconds": ("time", 1e6),
    "ms": ("time", 1e9), "millisecond": ("time", 1e9), "milliseconds": ("time", 1e9),
    "s": ("time", 1e12),
    # temperature (absolute scales only; Celsius has an offset, see to_amber)
    "k": ("temperature", 1.0), "kelvin": ("temperature", 1.0), "kelvins": ("temperature", 1.0),
    # pressure
    "bar": ("pressure", 1.0), "bars": ("pressure", 1.0), "atm": ("pressure", 1.01325),
    "atmosphere": ("pressure", 1.01325), "atmospheres": ("pressure", 1.01325),
    "pa": ("pressure", 1e-5), "kpa": ("pressure", 1e-2), "mpa": ("pressure", 10.0),
    "gpa": ("pressure", 1e4), "mbar": ("pressure", 1e-3),
    # energy (per mole)
    "kcal/mol": ("energy", 1.0), "kcal mol-1": ("energy", 1.0), "kcal": ("energy", 1.0),
    "kj/mol": ("energy", 1.0 / 4.184), "kj mol-1": ("energy", 1.0 / 4.184),
    "kj": ("energy", 1.0 / 4.184), "j/mol": ("energy", 1.0 / 4184.0),
    "cal/mol": ("energy", 1e-3), "ev": ("energy", 23.060547830619),
    # mass
    "amu": ("mass", 1.0), "da": ("mass", 1.0), "dalton": ("mass", 1.0), "daltons": ("mass", 1.0),
    "g/mol": ("mass", 1.0), "kda": ("mass", 1e3),
    # rate
    "1/ps": ("rate", 1.0), "ps^-1": ("rate", 1.0), "ps-1": ("rate", 1.0),
    "1/fs": ("rate", 1e3), "fs^-1": ("rate", 1e3), "1/ns": ("rate", 1e-3), "ns^-1": ("rate", 1e-3),
}
_CELSIUS = {"c", "°c", "degc", "celsius", "deg c"}
_NUMBER = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?)\s*(.*?)\s*$")


class UnitError(ValueError):
    """A unit that is unknown, or that measures a different quantity than expected."""


def quantity_of(unit: str) -> str:
    """The quantity a unit measures ('time' for 'ns')."""
    u = unit.strip().lower()
    if u in _CELSIUS:
        return "temperature"
    if u not in _FACTORS:
        raise UnitError(f"unknown unit {unit!r}")
    return _FACTORS[u][0]


def to_amber(value, unit: str, quantity: str | None = None) -> float | None:
    """``value`` in ``unit`` converted to the Amber unit of its quantity.

    ``quantity`` (optional) is checked against the unit, so that a pressure in "ps" is an error
    rather than a silent mistake. ``None`` stays ``None``.
    """
    if value is None:
        return None
    u = unit.strip().lower()
    q = quantity_of(unit)
    if quantity is not None and q != quantity:
        raise UnitError(f"{unit!r} is a unit of {q}, not of {quantity}")
    value = float(value)
    if u in _CELSIUS:
        return clean(value + 273.15)
    return clean(value * _FACTORS[u][1])


def from_amber(value, unit: str) -> float | None:
    """The inverse of :func:`to_amber`: an Amber-unit value expressed in ``unit``."""
    if value is None:
        return None
    u = unit.strip().lower()
    if u in _CELSIUS:
        return clean(float(value) - 273.15)
    if u not in _FACTORS:
        raise UnitError(f"unknown unit {unit!r}")
    return clean(float(value) / _FACTORS[u][1])


def parse(text, quantity: str) -> float | None:
    """A provenance value as a number in Amber units.

    ``text`` is a number (taken to be in Amber units already), or a string with a unit such as
    ``"2 fs"``, ``"1 us"``, ``"1 atm"``, ``"4 nm"``. Empty values give ``None``.
    """
    if text is None or text == "":
        return None
    if isinstance(text, bool):
        raise UnitError(f"expected a {quantity}, got {text!r}")
    if isinstance(text, (int, float)):
        return float(text)
    m = _NUMBER.match(str(text))
    if not m:
        raise UnitError(f"cannot read a {quantity} from {text!r} (expected e.g. "
                        f"'{_example(quantity)}')")
    number, unit = float(m.group(1).replace("d", "e").replace("D", "E")), m.group(2)
    if not unit:
        return number
    return to_amber(number, unit, quantity)


def _example(quantity):
    return {"time": "2 fs", "length": "9 A", "temperature": "300 K", "pressure": "1 bar",
            "energy": "1 kcal/mol", "mass": "12 amu", "rate": "1 1/ps"}.get(quantity, "1")


def clean(x: float, digits: int = 12) -> float:
    """Round away binary noise from unit conversion (0.004 * 1000 -> 4.0)."""
    return float(f"{x:.{digits}g}")


def describe(value, quantity: str) -> str:
    """The value in its Amber unit with a readable echo: ``1000000 ps (1 µs)``."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "—"
    unit = AMBER[quantity]
    text = f"{value:g} {'A' if unit == 'angstrom' else unit}"
    if quantity == "time" and value:
        for name, factor in (("µs", 1e6), ("ns", 1e3), ("fs", 1e-3)):
            v = value / factor
            if (factor > 1 and v >= 1) or (factor < 1 and abs(value) < 1):
                return f"{text} ({v:g} {name})"
    return text
