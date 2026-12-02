"""What a standard curve needs: the standards' units, the curve models, and a typed series of concentrations."""

from __future__ import annotations

import re

from mister_plis.toolkit import ToolError

from ._curves import MODELS  # noqa: F401 (the tools import it from here)
from ._units import AMOUNT_UNITS, CONC_UNITS

UNIT_OPTIONS = list(CONC_UNITS) + list(AMOUNT_UNITS)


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
