"""Standard curves of the assays (the only curve fitter: Colorimetric assay, Plate assay and the presets built on it):
fit A = f(C), invert C = g(A), residuals, LOD / LOQ. A flat curve — standards that all read the same — is refused."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy import optimize

from mister_plis.toolkit import ToolError

MODELS = [("linear", "Linear"), ("linear0", "Linear through zero"), ("quadratic", "Quadratic"), ("4pl", "4-parameter logistic")]
MIN_POINTS = {"linear": 2, "linear0": 1, "quadratic": 3, "4pl": 4}
NAMES = {"linear": "linear", "linear0": "linear", "quadratic": "quadratic", "4pl": "4PL"}
FLAT = 1e-6  # a curve rising less than this share of the absorbances across the standards is flat
FLAT_MESSAGE = ("The standard curve is flat — the standards give (almost) the same absorbance, so no concentration can be "
                "read from it. Check the standard wells or cuvettes and their concentrations.")


@dataclass
class Curve:
    model: str
    f: Callable  # concentration → absorbance
    g: Callable  # absorbance → concentration (NaN where the curve has no answer)
    params: dict
    equation: str
    r2: float = float("nan")
    n_params: int = 2
    residuals: np.ndarray = field(default_factory=lambda: np.array([]))

    @property
    def sy(self) -> float:
        """Residual standard deviation (standard error of the fit)."""
        dof = len(self.residuals) - self.n_params
        return float(np.sqrt(np.sum(self.residuals**2) / dof)) if dof > 0 else float("nan")

    def lod_loq(self) -> tuple[float, float]:
        """3.3·s/slope and 10·s/slope (ICH), slope at zero — linear-ish models only."""
        slope = self.slope_at_zero()
        if not slope or self.sy != self.sy:
            return float("nan"), float("nan")
        return 3.3 * self.sy / abs(slope), 10 * self.sy / abs(slope)

    def slope_at_zero(self) -> float:
        if self.model in ("linear", "linear0", "manual"):
            return self.params["slope"]
        if self.model == "quadratic":
            return self.params["b (C)"]
        return float("nan")


def _r2(y, pred) -> float:
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1 - ss_res / ss_tot if ss_tot else float("nan")


def _sign(v: float) -> str:
    return f"− {abs(v):.4g}" if v < 0 else f"+ {v:.4g}"


def linear(slope: float, intercept: float, model: str = "manual", span: float | None = None, scale: float | None = None) -> Curve:
    """A = slope·C + intercept. ``span`` (the standards' concentration range) and ``scale`` (their absorbances' size)
    judge whether the slope is negligible; without them (a typed line) only a slope of practically 0 is refused."""
    slope, intercept = float(slope), float(intercept)
    if not (np.isfinite(slope) and np.isfinite(intercept)):
        raise ToolError("The slope and intercept of the standard curve must be numbers.")
    negligible = abs(slope) * span <= FLAT * scale if span and scale else abs(slope) < 1e-12
    if negligible:
        raise ToolError("The slope of the standard curve is zero — the standards give the same absorbance." if model == "manual" else FLAT_MESSAGE)
    return Curve(model, lambda c: slope * np.asarray(c, float) + intercept, lambda a: (np.asarray(a, float) - intercept) / slope,
                 {"slope": slope, "intercept": intercept}, f"A = {slope:.4g}·C {_sign(intercept)}", n_params=2 if model == "linear" else 1)


def fit(model: str, conc, absb) -> Curve:
    if model not in MIN_POINTS:
        raise ToolError(f"Unknown curve model {model!r}")
    conc, absb = np.asarray(conc, float), np.asarray(absb, float)
    if not (np.isfinite(conc).all() and np.isfinite(absb).all()):
        raise ToolError("A standard has no number for its concentration or absorbance.")
    need = MIN_POINTS[model]
    if len(set(conc.tolist())) < need:
        raise ToolError(f"The {NAMES[model]} curve needs at least {need} different standard concentrations.")
    span = float(np.ptp(conc)) or float(np.abs(conc).max())
    scale = max(float(np.ptp(absb)), float(np.abs(absb).max()))
    if np.ptp(absb) <= FLAT * scale or not scale:  # every standard reads the same: any line through them has R² = 1
        raise ToolError(FLAT_MESSAGE)
    if model == "linear":
        m, b = np.polyfit(conc, absb, 1)
        curve = linear(float(m), float(b), "linear", span, scale)
    elif model == "linear0":
        denom = float(np.sum(conc * conc))
        if not denom:
            raise ToolError("All standards are at zero.")
        curve = linear(float(np.sum(conc * absb) / denom), 0.0, "linear0", span, scale)
        curve.equation = f"A = {curve.params['slope']:.4g}·C"
    elif model == "quadratic":
        qa, qb, qc = (float(v) for v in np.polyfit(conc, absb, 2))
        top = float(conc.max()) * 1.5 or 1.0

        def g(a):
            a = np.atleast_1d(np.asarray(a, float))
            out = np.full(a.shape, np.nan)
            for i, ai in enumerate(a):
                if not np.isfinite(ai):
                    continue
                roots = np.roots([qa, qb, qc - ai]) if qa else np.array([(ai - qc) / qb])
                real = sorted(r.real for r in roots if abs(r.imag) < 1e-9 and -0.25 * top <= r.real <= top)
                if real:
                    out[i] = real[0]
            return out

        curve = Curve("quadratic", lambda c: qa * np.asarray(c, float) ** 2 + qb * np.asarray(c, float) + qc, g,
                      {"a (C²)": qa, "b (C)": qb, "c": qc}, f"A = {qa:.4g}·C² {_sign(qb)}·C {_sign(qc)}", n_params=3)
    elif model == "4pl":
        pos = conc > 0
        p0 = [float(absb.min()), 1.0, float(np.median(conc[pos])) if pos.any() else 1.0, float(absb.max())]

        def f4(c, a, b, cc, d):
            return d + (a - d) / (1 + np.power(np.abs(np.asarray(c, float) / cc), b))

        try:
            (a4, b4, c4, d4), _ = optimize.curve_fit(f4, conc, absb, p0=p0, maxfev=20000)
        except (RuntimeError, ValueError):
            raise ToolError("The 4PL curve did not converge — try quadratic or linear.") from None

        def g(a):
            with np.errstate(all="ignore"):
                return c4 * np.power((a4 - d4) / (np.asarray(a, float) - d4) - 1, 1 / b4)

        curve = Curve("4pl", lambda c: f4(c, a4, b4, c4, d4), g, {"bottom": a4, "Hill slope": b4, "EC50": c4, "top": d4},
                      f"A = {d4:.4g} + ({a4:.4g} − {d4:.4g}) / (1 + (C/{c4:.4g})^{b4:.4g})", n_params=4)
    pred = curve.f(conc)
    if float(np.ptp(curve.f(np.linspace(conc.min(), conc.max(), 64)))) <= FLAT * scale or not np.isfinite(pred).all():
        raise ToolError(FLAT_MESSAGE)  # a curve that hardly rises across the standards: concentrations from it are noise
    curve.residuals = absb - pred
    curve.r2 = _r2(absb, pred)
    return curve
