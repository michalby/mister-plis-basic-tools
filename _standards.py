"""What a standard curve needs: the standards' units, the curve models, and a typed series of concentrations."""

from __future__ import annotations

import re

from mister_plis.toolkit import ToolError

# standard units: unit → (what the per-mL base is, factor to it)
CONC_UNITS = {
    "µg/mL": ("µg", 1.0), "mg/mL": ("µg", 1000.0), "µg/µL": ("µg", 1000.0), "mg/L": ("µg", 1.0), "ng/µL": ("µg", 1.0),
    "g/L": ("µg", 1000.0), "µM": ("nmol", 1.0), "mM": ("nmol", 1000.0), "nM": ("nmol", 1e-3),
}
AMOUNT_UNITS = {"µg in cuvette": ("µg", 1.0), "ng in cuvette": ("µg", 1e-3), "nmol in cuvette": ("nmol", 1.0)}
UNIT_OPTIONS = list(CONC_UNITS) + list(AMOUNT_UNITS)
MODELS = [("linear", "Linear"), ("linear0", "Linear through zero"), ("quadratic", "Quadratic"), ("4pl", "4-parameter logistic")]


def num(s: str) -> float:
    return float(s.replace(",", "."))


def parse_series(text: str) -> list[float]:
    """'0, 125, 250' / '0 125 250' → [0, 125, 250]; with semicolons commas are decimal: '0; 0,5; 1' → [0, 0.5, 1]."""
    text = str(text or "").strip()
    tokens = re.split(r"[;\s]+", text) if ";" in text else re.split(r"[,\s]+", text)
    out = []
    for t in tokens:
        if not t:
            continue
        try:
            out.append(num(t))
        except ValueError:
            raise ToolError(f"“{t}” in the standard series is not a number — separate values with spaces or semicolons, e.g. 0; 125; 250") from None
    return out
