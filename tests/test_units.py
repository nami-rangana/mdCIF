"""mdsho.units: one conversion table to the Amber units mdsho stores (Å, ps, K, bar, ...)."""

import pytest

from mdsho import units


@pytest.mark.parametrize("value, unit, expected", [
    (2, "fs", 0.002), (1, "ns", 1000.0), (1, "us", 1e6), (1, "µs", 1e6), (0.5, "ps", 0.5),
    (0.9, "nm", 9.0), (12, "A", 12.0), (1, "atm", 1.01325), (100, "kPa", 1.0),
    (4.184, "kJ/mol", 1.0), (27, "C", 300.15), (300, "K", 300.0)])
def test_to_amber(value, unit, expected):
    assert units.to_amber(value, unit) == pytest.approx(expected)


@pytest.mark.parametrize("unit", ["fs", "ns", "us", "nm", "atm", "kJ/mol", "kPa"])
def test_round_trip(unit):
    assert units.from_amber(units.to_amber(3.7, unit), unit) == pytest.approx(3.7)


def test_parse_text():
    assert units.parse("2 fs", "time") == pytest.approx(0.002)
    assert units.parse("1 us", "time") == pytest.approx(1e6)
    assert units.parse("1 atm", "pressure") == pytest.approx(1.01325)
    assert units.parse(300, "temperature") == 300            # bare numbers: Amber units
    assert units.parse("0.002", "time") == pytest.approx(0.002)
    assert units.parse(None, "time") is None and units.parse("", "time") is None


def test_unit_errors():
    with pytest.raises(units.UnitError):
        units.parse("2 fs", "pressure")                    # a time given for a pressure
    with pytest.raises(units.UnitError):
        units.parse("2 parsecs", "length")
    with pytest.raises(units.UnitError):
        units.to_amber(1, "furlong")


def test_describe_echo():
    assert units.describe(0.002, "time") == "0.002 ps (2 fs)"
    assert units.describe(1e6, "time") == "1e+06 ps (1 µs)"
    assert units.describe(403650.0, "time") == "403650 ps (403.65 ns)"
    assert units.describe(300, "temperature") == "300 K"
