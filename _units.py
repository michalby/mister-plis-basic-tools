"""Unit tables shared by the calculators (files starting with "_" are not tools)."""

from __future__ import annotations

from mister_plis.toolkit import ToolError, fmt

# unit: (family, factor to the family's base unit)
CONC = {
    "M": ("molar", 1.0), "mM": ("molar", 1e-3), "µM": ("molar", 1e-6), "nM": ("molar", 1e-9), "pM": ("molar", 1e-12),
    "g/L": ("mass", 1.0), "mg/mL": ("mass", 1.0), "µg/mL": ("mass", 1e-3), "ng/mL": ("mass", 1e-6), "µg/µL": ("mass", 1.0),
    "% (w/v)": ("percent", 1.0), "×": ("times", 1.0),
}
MOLAR = ["M", "mM", "µM", "nM", "pM"]
VOLUME = {"L": 1.0, "mL": 1e-3, "µL": 1e-6, "nL": 1e-9}
MASS = {"kg": 1e3, "g": 1.0, "mg": 1e-3, "µg": 1e-6, "ng": 1e-9}

VOL_UNITS = list(VOLUME)
CONC_UNITS = list(CONC)
MASS_UNITS = list(MASS)


def conc_base(value: float, unit: str) -> tuple[float, str]:
    family, factor = CONC[unit]
    return value * factor, family


def same_family(*units: str) -> str:
    fams = {CONC[u][0] for u in units}
    if len(fams) > 1:
        raise ToolError("Concentrations must use compatible units (molar with molar, mass/volume with mass/volume).")
    return fams.pop()


def best(value_base: float, table: dict, family: str | None = None) -> tuple[float, str]:
    """Pick the unit that shows ``value_base`` as a number between 1 and 1000 where possible."""
    options = [(u, f[1]) for u, f in table.items() if f[0] == family] if family else list(table.items())
    options.sort(key=lambda t: -t[1])
    seen = set()
    options = [o for o in options if not (o[1] in seen or seen.add(o[1]))]
    for unit, factor in options:
        if abs(value_base) / factor >= 1:
            return value_base / factor, unit
    unit, factor = options[-1]
    return value_base / factor, unit


def show(value_base: float, table: dict, family: str | None = None) -> str:
    v, u = best(value_base, table, family)
    return f"{fmt(v)} {u}"
