"""Shared helpers for spectra and photometer files: reading two-column spectra and Shimadzu photometric tables,
naming, background, windows, plots. (The lab tools' own spectra helpers — excitation letters, marker lines' wavelengths,
normalisation, Gaussian fits — are in their source's _lab_spectra.py.)"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np
import plotly.graph_objects as go

from mister_plis.toolkit import PALETTE, ToolError

SPECTRUM_SUFFIXES = (".asc", ".txt", ".csv", ".dat", ".prn")

_NUM = r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)(?:[eE][+-]?\d+)?"
_LINE = re.compile(rf"^\s*({_NUM})\s*(?:[,;\t ]\s*)({_NUM})")


_COMMA_NUM = re.compile(r"^[+-]?(?:\d+|\d*,\d+)(?:[eE][+-]?\d+)?$")  # a number with a decimal comma (or whole)


def _num(s: str) -> float:
    return float(s.replace(",", "."))


_trapezoid = getattr(np, "trapezoid", None) or getattr(np, "trapz")  # NumPy 2 renamed trapz; the tools run on NumPy 1.x too


def read_xy(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Two-column spectrum (wavelength, value) — comma, tab, space or semicolon separated.

    Header lines are skipped, the result is sorted by wavelength and duplicates averaged.
    """
    xs, ys = [], []
    with Path(path).open("r", encoding="utf-8-sig", errors="ignore") as f:  # -sig: a BOM isn't part of the first line
        for line in f:
            line = line.strip().strip('"')
            # "600.0,   13.988" or "600,0;13,988" (decimal comma with ; separator)
            if ";" in line:
                parts = [p.strip().strip('"') for p in line.split(";")]
            elif "\t" in line:
                parts = [p.strip().strip('"') for p in line.split("\t")]
            elif (len(ws := line.split()) >= 2 and all(_COMMA_NUM.match(w) for w in ws[:2])
                  and any("," in w for w in ws[:2])):
                parts = ws  # "400,0 0,1234": decimal commas, spaces between the columns
            elif line.count(",") == 1 or (line.count(",") > 1 and " " not in line):
                parts = [p.strip().strip('"') for p in line.split(",")]
            else:
                parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                xs.append(_num(parts[0]))
                ys.append(_num(parts[1]))
            except ValueError:
                continue
    if len(xs) < 3:
        raise ToolError(f"{Path(path).name}: no wavelength/value columns found")
    x, y = np.asarray(xs), np.asarray(ys)
    bad = int(np.sum(~(np.isfinite(x) & np.isfinite(y))))
    if bad:
        raise ToolError(f"{Path(path).name}: {bad} of its values are not numbers (NaN or infinite) — check the file.")
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    if np.any(np.diff(x) == 0):
        ux, inv = np.unique(x, return_inverse=True)
        y = np.bincount(inv, weights=y) / np.bincount(inv)
        x = ux
    return x, y


def read_shimadzu(path: str | Path) -> list[tuple[str, dict[float, float]]] | None:
    """A Shimadzu photometric table: a row "WL/nm" with the wavelengths, a header row with "Sample Name", then one row
    per sample → [(sample name, {wavelength: absorbance (NaN where the cell is empty)})]. Commas, semicolons or tabs
    between columns, decimal points or commas. None when the file is not such a table (e.g. a spectrum)."""
    lines = Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines()
    for h, line in enumerate(lines):
        if not line.strip().strip('"').lower().startswith("wl"):
            continue
        sep = ";" if ";" in line else "\t" if "\t" in line else ","  # with ";" or tabs between columns, commas are decimal
        rows = list(csv.reader(lines, delimiter=sep))
        cols = {}
        for i, cell in enumerate(rows[h][1:], start=1):
            try:
                cols[i] = _num(cell.strip())
            except ValueError:
                continue
        if not cols:
            continue
        start, name_col = h + 1, 1  # the header search: "Sample Name" in one of the next rows names the column
        for k in range(h + 1, min(h + 4, len(rows))):
            lower = [c.strip().lower() for c in rows[k]]
            if "sample name" in lower:
                start, name_col = k + 1, lower.index("sample name")
                break
        out = []
        for r in rows[start:]:
            if not any(c.strip() for c in r):
                continue
            vals = {}
            for i, wl in cols.items():
                try:
                    vals[wl] = _num(r[i].strip())
                except (ValueError, IndexError):
                    vals[wl] = float("nan")
            name = r[name_col].strip() if len(r) > name_col else ""
            if not name and not any(v == v for v in vals.values()):
                continue
            out.append((name or f"row {len(out) + 1}", vals))
        return out
    return None


def split_name(stem: str) -> tuple[str, str]:
    """'col0_2' / 'col0_r2' / 'col0 R2' → ('col0', '2'); 'WTR2' → ('WT', '2'); 'mut' → ('mut', '1'); 'pgr5' → ('pgr5', '1').

    A replicate is "_R2" / "-r2" / " 2" after a separator, or a capital "R2" straight after the name — never a
    lower-case "r" + digit, which ends many mutant names (pgr5, lhcr1)."""
    m = re.search(r"[_\- ][Rr](\d+)$", stem) or re.search(r"R(\d+)$", stem) or re.search(r"[_\- ](\d+)$", stem)
    if m and m.start() > 0:
        return stem[:m.start()].rstrip("_- ") or stem, m.group(1)
    return stem, "1"


def unique_label(label: str, taken: set) -> str:
    """``label``, or "label (2)", "label (3)"… when another spectrum already has it (same sample and replicate)."""
    out, n = label, 2
    while out in taken:
        out = f"{label} ({n})"
        n += 1
    taken.add(out)
    return out


BACKGROUND_NAMES = ("BLAN", "BLNK", "BLK", "BUF", "BACKGROUND", "BKG")  # blank, BLNK, buf / bufor / buffer, background


def is_background(name: str) -> bool:
    """A background (buffer / blank) measurement, judged by its file name."""
    u = name.upper()
    return any(t in u for t in BACKGROUND_NAMES)


def on_grid(x: np.ndarray, y: np.ndarray, grid: np.ndarray) -> np.ndarray:
    if len(x) == len(grid) and np.allclose(x, grid):
        return y
    return np.interp(grid, x, y, left=np.nan, right=np.nan)


def window_max(x: np.ndarray, y: np.ndarray, lo: float, hi: float) -> tuple[float, float]:
    """(value, wavelength) of the maximum inside [lo, hi]."""
    m = (x >= lo) & (x <= hi) & np.isfinite(y)
    if not m.any():
        raise ToolError(f"No data between {lo:g} and {hi:g} nm")
    i = np.flatnonzero(m)[np.argmax(y[m])]
    return float(y[i]), float(x[i])


def window_area(x: np.ndarray, y: np.ndarray, lo: float, hi: float) -> float:
    m = (x >= lo) & (x <= hi) & np.isfinite(y)
    if m.sum() < 2:
        raise ToolError(f"No data between {lo:g} and {hi:g} nm")
    return float(_trapezoid(y[m], x[m]))


def blank_problem(y: np.ndarray, background: np.ndarray | None) -> str | None:
    """Why a spectrum has no signal left after background subtraction, or None if it's fine."""
    if background is not None and np.allclose(y, background, rtol=0, atol=1e-9, equal_nan=True):
        return ("is identical to the background (blank) measurement, so nothing is left after subtracting it. "
                "Check that the right file was uploaded, or mark it as the background.")
    yc = y - background if background is not None else y
    if not np.isfinite(yc).any() or np.nanmax(np.abs(yc)) == 0:
        return ("is flat (all zero) after subtracting the background." if background is not None
                else "contains only zeros.")
    return None


# --- plotting ----------------------------------------------------------------------------

def rgba(hex_color: str, alpha: float) -> str:
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r},{g},{b},{alpha})"


def color_for(i: int) -> str:
    return PALETTE[i % len(PALETTE)]


def add_mean_sd(fig: go.Figure, x, mean, sd, name: str, color: str, row=None, col=None, show_sd=True, group: str | None = None):
    """Mean line with a shaded ±SD band. Band hides from hover; the line shows mean ± SD.

    ``group`` ties the band, line and any replicate traces together (legend toggling, colour changes)."""
    kw = dict(row=row, col=col) if row else {}
    group = group or name
    sd = np.nan_to_num(np.asarray(sd, dtype=float)) if sd is not None else np.zeros_like(mean)
    if show_sd and np.any(sd > 0):
        fig.add_trace(go.Scatter(x=x, y=mean - sd, mode="lines", line=dict(width=0), hoverinfo="skip", showlegend=False,
                                 legendgroup=group), **kw)
        fig.add_trace(go.Scatter(x=x, y=mean + sd, mode="lines", line=dict(width=0), fill="tonexty", fillcolor=rgba(color, 0.2),
                                 hoverinfo="skip", showlegend=False, legendgroup=group), **kw)
    fig.add_trace(go.Scatter(x=x, y=mean, mode="lines", name=name, legendgroup=group, line=dict(color=color, width=2),
                             customdata=sd, hovertemplate="%{y:.4g} ± %{customdata:.2g}" if show_sd and np.any(sd > 0) else "%{y:.4g}"), **kw)


def add_markers(fig: go.Figure, markers, x_range=None):
    """Dotted vertical lines with rotated labels at the top, like the lab's figures."""
    lo, hi = x_range if x_range else (-np.inf, np.inf)
    for wl, label in markers:
        if not lo <= wl <= hi:
            continue
        fig.add_shape(type="line", x0=wl, x1=wl, y0=0, y1=1, yref="paper", line=dict(color="#898781", width=1, dash="dot"), layer="below")
        fig.add_annotation(x=wl, y=1, yref="paper", text=f"{label} · {wl:g}", textangle=-90, showarrow=False,
                           xanchor="center", yanchor="bottom", font=dict(size=10.5), yshift=4)


def crosshair(fig: go.Figure) -> go.Figure:
    """Vertical + horizontal guide lines following the cursor; hover lists every curve at that wavelength."""
    fig.update_layout(hovermode="x unified")
    fig.update_xaxes(showspikes=True, spikemode="across", spikesnap="cursor", spikethickness=1, spikedash="solid")
    fig.update_yaxes(showspikes=True, spikemode="across", spikesnap="cursor", spikethickness=1, spikedash="dot")
    return fig
