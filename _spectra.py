"""Shared helpers for spectra tools: reading files, naming, background, normalisation, Gaussians, plots."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from scipy import optimize

from mister_plis.toolkit import PALETTE, ToolError

SPECTRUM_SUFFIXES = (".asc", ".txt", ".csv", ".dat", ".prn")

# Letter A–F at the start (or, rarely, the end) of the fluorimeter file name → excitation / slit (from the lab's naming scheme)
MODES = {
    "A": ("412", "412 nm, slit 5"), "B": ("440", "440 nm, slit 5"), "C": ("470", "470 nm, slit 5"),
    "D": ("412", "412 nm, slit 10"), "E": ("440", "440 nm, slit 10"), "F": ("470", "470 nm, slit 10"),
}
EXCITATIONS = [("440", "440 nm"), ("412", "412 nm"), ("470", "470 nm"), ("other", "other")]

MARKERS = {
    "green": [(680, "free LHCII"), (685, "PSII core"), (695, "PSII-bound LHCII"), (700, "LHCII aggregates"),
              (720, "PSI core"), (737, "PSI-bound LHCI")],
    "etiolated": [(632, "free Pchlide"), (653, "Pchlide:LPOR:NADPH"), (670, "Pchlide aggregates"),
                  (680, "Chlide (after Shibata shift)"), (690, "Chlide:LPOR")],
    "pchlide": [(637, "Pchlide"), (655, "Chl b"), (670, "Chlide a"), (672, "Chl a")],
}

_NUM = r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)(?:[eE][+-]?\d+)?"
_LINE = re.compile(rf"^\s*({_NUM})\s*(?:[,;\t ]\s*)({_NUM})")


def _num(s: str) -> float:
    return float(s.replace(",", "."))


def read_xy(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Two-column spectrum (wavelength, value) — comma, tab, space or semicolon separated.

    Header lines are skipped, the result is sorted by wavelength and duplicates averaged.
    """
    xs, ys = [], []
    with Path(path).open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip().strip('"')
            # "600.0,   13.988" or "600,0;13,988" (decimal comma with ; separator)
            if ";" in line:
                parts = [p.strip().strip('"') for p in line.split(";")]
            elif "\t" in line:
                parts = [p.strip().strip('"') for p in line.split("\t")]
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
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    if np.any(np.diff(x) == 0):
        ux, inv = np.unique(x, return_inverse=True)
        y = np.bincount(inv, weights=y) / np.bincount(inv)
        x = ux
    return x, y


def mode_of(name: str, where: str = "first") -> str | None:
    """Excitation mode from an UPPER-case letter A–F at the start ('EC3R1.ASC', ``where="first"``) or the end
    ('C3R1E.ASC', ``where="last"``) of the file name; ``where="none"`` → never."""
    stem = Path(name).stem
    c = stem[:1] if where == "first" else stem[-1:] if where == "last" else ""
    return c if c in MODES else None


def split_name(stem: str, strip_mode: bool = True, where: str = "first") -> tuple[str, str]:
    """'EC3R2' → ('C3', '2'); 'col0_2' / 'col0_r2' → ('col0', '2'); 'mut' → ('mut', '1'); 'pgr5' → ('pgr5', '1').

    A replicate is "_R2" / "-r2" / " 2" after a separator, or a capital "R2" straight after the name (fluorimeter
    names) — never a lower-case "r" + digit, which ends many mutant names (pgr5, lhcr1).
    With ``where="last"`` the mode letter is taken off the end instead: 'C3R2E' / 'C3_R2_E' → ('C3', '2')."""
    name = stem
    if strip_mode and mode_of(stem, where) and len(stem) > 2:
        name = stem[1:].lstrip("_- ") if where == "first" else stem[:-1].rstrip("_- ")
    m = re.search(r"[_\- ][Rr](\d+)$", name) or re.search(r"R(\d+)$", name) or re.search(r"[_\- ](\d+)$", name)
    if m and m.start() > 0:
        return name[:m.start()].rstrip("_- ") or name, m.group(1)
    return name, "1"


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
    return float(np.trapezoid(y[m], x[m]))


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


_NORM_LABELS = {"psii": "PSII", "psi": "PSI", "free": "free Pchlide", "complex": "Pchlide:LPOR:NADPH", "peak": "peak"}


def normalise(x: np.ndarray, y: np.ndarray, how: str, windows: dict) -> tuple[np.ndarray, str]:
    """Returns (normalised y, y-axis label). Raises ToolError when there is nothing positive to divide by."""
    if how == "none":
        return y, "Fluorescence (background-subtracted)"
    if how == "area":
        v, what, label = np.trapezoid(np.nan_to_num(y), x), "total area", "Fluorescence (area = 1)"
    elif how == "max":
        v, what, label = np.nanmax(y), "maximum", "Fluorescence (max = 1)"
    else:
        lo, hi = windows[how]
        v, _ = window_max(x, y, lo, hi)
        name = _NORM_LABELS.get(how, how)
        what, label = f"{name} maximum ({lo:g}–{hi:g} nm)", f"Fluorescence (max at {name} = 1)"
    if not np.isfinite(v) or v <= 0:
        state = "zero" if v == 0 else "negative" if v < 0 else "missing"
        raise ToolError(f"can't normalise — its {what} is {state} after background subtraction "
                        f"(the sample is no brighter than the blank there). Check the file, or choose another normalisation.")
    return y / v, label


# --- Gaussian decomposition -------------------------------------------------------------

def gauss(x, a, mu, sigma):
    return a * np.exp(-((x - mu) ** 2) / (2 * sigma**2))


def fit_gaussians(x, y, centers, tol=2.0, fwhm=(4.0, 40.0), pad=25.0):
    """Fit a sum of Gaussians whose centres may move ±tol nm. Returns dict or raises ToolError."""
    centers = sorted(centers)
    lo_x, hi_x = centers[0] - pad, centers[-1] + pad + 15
    in_range = (x >= lo_x) & (x <= hi_x)
    m = in_range & np.isfinite(y)
    xs, ys = x[m], y[m]
    if len(xs) < 3 * len(centers):
        why = (f"the spectrum doesn't cover {lo_x:g}–{hi_x:g} nm" if not in_range.any()
               else f"it has no usable values between {lo_x:g} and {hi_x:g} nm" if not m.any()
               else f"only {len(xs)} points between {lo_x:g} and {hi_x:g} nm")
        raise ToolError(f"can't fit {len(centers)} Gaussians — {why}; at least {3 * len(centers)} are needed.")
    if np.nanmax(np.abs(ys)) == 0:
        raise ToolError(f"can't fit Gaussians — the spectrum is flat (all zero) between {lo_x:g} and {hi_x:g} nm.")
    k = 2 * np.sqrt(2 * np.log(2))
    p0, lo, hi = [], [], []
    ymax = float(np.nanmax(ys)) or 1.0
    for c in centers:
        p0 += [max(float(np.interp(c, xs, ys)) * 0.5, ymax * 0.05), c, 10.0 / k]
        lo += [0.0, c - tol, fwhm[0] / k]
        hi += [ymax * 3, c + tol, fwhm[1] / k]

    def model(xx, *p):
        return sum(gauss(xx, *p[i:i + 3]) for i in range(0, len(p), 3))

    try:
        popt, _ = optimize.curve_fit(model, xs, ys, p0=p0, bounds=(lo, hi), maxfev=40000)
    except (RuntimeError, ValueError) as e:
        raise ToolError(f"Gaussian fit did not converge: {e}") from None
    fit = model(xs, *popt)
    ss_res = float(np.sum((ys - fit) ** 2))
    ss_tot = float(np.sum((ys - ys.mean()) ** 2)) or 1.0
    comps = []
    for i, c in enumerate(centers):
        a, mu, s = popt[3 * i:3 * i + 3]
        comps.append({"nominal": c, "center": mu, "fwhm": s * k, "amplitude": a, "area": a * abs(s) * np.sqrt(2 * np.pi)})
    total = sum(c["area"] for c in comps) or 1.0
    for c in comps:
        c["fraction"] = c["area"] / total
    return {"components": comps, "r2": 1 - ss_res / ss_tot, "x": xs, "fit": fit, "params": popt}


def parse_centers(text: str, default: list[float]) -> list[float]:
    if not text.strip():
        return default
    try:
        return sorted(float(t) for t in re.split(r"[,;\s]+", text.strip()) if t)
    except ValueError:
        raise ToolError("Gaussian centres must be numbers, e.g. 680, 685, 695") from None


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
