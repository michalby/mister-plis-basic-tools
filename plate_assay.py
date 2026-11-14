"""Concentrations from a 96-well plate read with a standard curve: blank, standards, samples with replicates. Any
assay with a standard curve (absorbance or fluorescence): Bradford, BCA, Lowry/DC, …"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy import optimize

from mister_plis.toolkit import SEQUENTIAL, Tool, ToolError, fmt, md_escape, inputs as I, outputs as O, write_workbook
from ._spectra import color_for

ROWS = "ABCDEFGHIJKLMNOP"
UNITS = {"µg/mL": 1e-3, "mg/mL": 1.0, "µg/µL": 1.0}  # → µg/µL
DECIMAL_COMMA = re.compile(r"^\s*[+-]?\d*,\d+(?:[eE][+-]?\d+)?\s*$")

tool = Tool(
    id="plate-assay",
    name="Plate assay (96-well, standard curve)",
    category="Assays",
    icon="grid",
    description="Mark blank, standard and sample wells on the plate, fit the standard curve and get concentrations — any "
                "assay with a standard curve (e.g. Bradford, BCA, Lowry/DC). Reads Multiskan and other plate-reader exports.",
    tags=("plate reader", "multiskan", "standard curve", "96 well", "microplate", "colorimetric", "bradford", "bca", "lowry", "protein"),
    submit_label="Calculate",
    wide=True,
    order=10,
    inputs=[
        I.File("plate", "Plate reader export", accept=".xlsx,.xls,.csv,.txt", help="Any file with the 8 × 12 grid of values (rows A–H, columns 1–12)."),
        I.PlateLayout("layout", "Plate layout", source="plate", unit="",
                      help="Select wells (drag, or click row/column labels), choose what they are, Apply. Same sample name = replicate wells. "
                           "Layouts are remembered in this browser; save named ones for plates you reuse."),
        I.Section("Calculation"),
        I.Select("unit", "Standard unit", options=list(UNITS), default="µg/mL"),
        I.Select("model", "Standard curve", options=[("linear", "Linear"), ("linear0", "Linear through zero"), ("quadratic", "Quadratic"), ("4pl", "4-parameter logistic")]),
        I.Checkbox("subtract_blank", "Subtract the mean blank", default=True),
        I.Checkbox("in_range_only", "Average only wells inside the standard range", default=True,
                   help="With a dilution series (1×, 2×, 4×…), wells too concentrated or too dilute for the curve are left out of the mean."),
        I.Number("target_ug", "Amount per sample", required=False, min=0, unit="µg", placeholder="optional",
                 help="Adds the volume of each sample that contains this much, e.g. for loading a gel."),
    ],
)


# ---------------------------------------------------------------- reading plates
def _find_grid(df: pd.DataFrame) -> dict | None:
    vals = df.to_numpy(dtype=object)
    R, C = vals.shape
    for r in range(R):
        for c in range(C):
            if str(vals[r, c]).strip().upper() != "A":
                continue
            n_rows = 1
            while r + n_rows < R and n_rows < 16 and str(vals[r + n_rows, c]).strip().upper() == ROWS[n_rows]:
                n_rows += 1
            if n_rows < 2 or r == 0:
                continue
            n_cols = 0
            while c + 1 + n_cols < C:
                try:
                    if int(float(vals[r - 1, c + 1 + n_cols])) != n_cols + 1:
                        break
                except (TypeError, ValueError):
                    break
                n_cols += 1
            if n_cols < 2:
                continue
            out = {}
            for i in range(n_rows):
                for j in range(n_cols):
                    try:
                        v = float(vals[r + i, c + 1 + j])
                    except (TypeError, ValueError):
                        continue
                    if v == v:
                        out[f"{ROWS[i]}{j + 1}"] = v
            if out:
                return out
    return None


def _long_format(df: pd.DataFrame) -> dict | None:
    """'Well' column (A1 / A 1) next to a value column, as in 'Raw data' sheets."""
    vals = df.to_numpy(dtype=object)
    well_re = re.compile(r"^\s*([A-P])\s*0?(\d{1,2})\s*$")
    for c in range(vals.shape[1] - 1):
        out = {}
        for r in range(vals.shape[0]):
            m = well_re.match(str(vals[r, c]))
            if not m:
                continue
            for cc in range(c + 1, vals.shape[1]):
                try:
                    v = float(vals[r, cc])
                except (TypeError, ValueError):
                    continue
                if v == v and not (cc == c + 1 and 300 <= v <= 1000 and v.is_integer()):  # skip a wavelength column
                    out[f"{m.group(1)}{int(m.group(2))}"] = v
                    break
        if len(out) >= 8:
            return out
    return None


def read_plate(path: Path) -> dict:
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xls", ".xlsm"):
        with pd.ExcelFile(path) as xf:
            names = sorted(xf.sheet_names, key=lambda s: (0 if "result" in s.lower() else 1 if "raw" not in s.lower() else 2))
            frames = [pd.read_excel(xf, s, header=None) for s in names]
    else:
        text = path.read_text(encoding="utf-8", errors="replace")
        sep = "\t" if text.count("\t") > text.count(";") and text.count("\t") > text.count(",") else (";" if text.count(";") > text.count(",") else ",")
        rows = [line.split(sep) for line in text.splitlines()]
        width = max(map(len, rows)) if rows else 0
        frames = [pd.DataFrame([r + [""] * (width - len(r)) for r in rows])]
        if sep != ",":  # ";" or tab between columns: numbers may use a decimal comma ("0,123")
            frames[0] = frames[0].map(lambda s: s.replace(",", ".") if isinstance(s, str) and DECIMAL_COMMA.match(s) else s)
    for df in frames:
        g = _find_grid(df)
        if g:
            return g
    for df in frames:
        g = _long_format(df)
        if g:
            return g
    raise ToolError(f"{path.name}: no plate grid (rows A–H, columns 1–12) found.")


@tool.suggest("layout")
def suggest(files, params):
    return {"values": read_plate(files[0].path) if files else {}}


# ---------------------------------------------------------------- curve models
def fit_curve(model: str, conc: np.ndarray, absb: np.ndarray):
    """Returns (forward f(C) → A, inverse g(A) → C, params dict, R²)."""
    if model in ("linear", "linear0"):
        if model == "linear":
            m, b = np.polyfit(conc, absb, 1)
        else:
            m, b = float(np.sum(conc * absb) / np.sum(conc * conc)), 0.0
        f = lambda c: m * c + b  # noqa: E731
        g = lambda a: (a - b) / m  # noqa: E731
        params = {"slope": m, "intercept": b}
    elif model == "quadratic":
        qa, qb, qc = np.polyfit(conc, absb, 2)
        f = lambda c: qa * c**2 + qb * c + qc  # noqa: E731
        top = conc.max() * 1.5

        def g(a):
            a = np.atleast_1d(np.asarray(a, float))
            out = np.full(a.shape, np.nan)
            for i, ai in enumerate(a):
                roots = np.roots([qa, qb, qc - ai]) if qa else np.array([(ai - qc) / qb])
                real = sorted(r.real for r in roots if abs(r.imag) < 1e-9 and -0.1 * top <= r.real <= top)
                if real:
                    out[i] = real[0]
            return out

        params = {"a (C²)": qa, "b (C)": qb, "c": qc}
    else:  # 4PL: A = d + (a − d) / (1 + (C/c)^b)
        pos = conc > 0
        p0 = [absb.min(), 1.0, np.median(conc[pos]) if pos.any() else 1.0, absb.max()]

        def f4(c, a, b, cc, d):
            return d + (a - d) / (1 + np.power(np.abs(c / cc), b))

        try:
            (a4, b4, c4, d4), _ = optimize.curve_fit(f4, conc, absb, p0=p0, maxfev=20000)
        except (RuntimeError, ValueError):
            raise ToolError("The 4PL curve did not converge — try quadratic or linear.") from None
        f = lambda c: f4(c, a4, b4, c4, d4)  # noqa: E731

        def g(a):
            with np.errstate(all="ignore"):
                return c4 * np.power((a4 - d4) / (np.asarray(a, float) - d4) - 1, 1 / b4)

        params = {"bottom": a4, "Hill": b4, "EC50": c4, "top": d4}
    pred = f(conc)
    ss_res = float(np.sum((absb - pred) ** 2))
    ss_tot = float(np.sum((absb - absb.mean()) ** 2)) or 1.0
    return f, g, params, 1 - ss_res / ss_tot


# ---------------------------------------------------------------- run
@tool.runner
def run(p, ctx):
    values = read_plate(p.plate.path)
    layout = p.layout
    missing = [w for w in layout if w not in values]
    if missing:
        raise ToolError(f"No reading for wells {', '.join(missing[:8])}{'…' if len(missing) > 8 else ''} — is the layout for this plate?")
    blanks = [values[w] for w, i in layout.items() if i["role"] == "blank"]
    stds = [(w, i["value"], values[w]) for w, i in layout.items() if i["role"] == "standard"]
    samples = [(w, i["name"], i.get("dilution", 1.0), values[w]) for w, i in layout.items() if i["role"] == "sample"]
    if len({c for _, c, _ in stds}) < (4 if p.model == "4pl" else 3 if p.model == "quadratic" else 2):
        raise ToolError("Not enough different standard concentrations for this curve.")
    if not samples:
        raise ToolError("Mark at least one sample well.")
    outputs = []
    blank = float(np.mean(blanks)) if blanks and p.subtract_blank else 0.0
    if p.subtract_blank and not blanks:
        outputs.append(O.Alert("No blank wells marked — nothing subtracted.", "warning"))

    sc = np.array([c for _, c, _ in stds], float)
    sa = np.array([a for _, _, a in stds], float) - blank
    f, g, params, r2 = fit_curve(p.model, sc, sa)
    a_lo, a_hi = sa.min(), sa.max()

    unit = p.unit
    well_rows = []
    for w, name, dil, a in samples:
        ac = a - blank
        c_well = float(np.atleast_1d(g(ac))[0])
        flag = "above top standard" if ac > a_hi else "below lowest standard" if ac < a_lo else ""
        well_rows.append({"well": w, "sample": name, "A": a, "A − blank": round(ac, 4), "in well": round(c_well, 4),
                          "dilution ×": dil, f"conc. [{unit}]": round(c_well * dil, 4), "note": flag})
    wdf = pd.DataFrame(well_rows)
    order = list(dict.fromkeys(wdf["sample"]))
    col = f"conc. [{unit}]"
    res = []
    for s in order:
        sub = wdf[wdf["sample"] == s]
        used = sub
        if p.in_range_only and (sub["note"] == "").any() and (sub["note"] != "").any():
            used = sub[sub["note"] == ""]
        v = used[col].to_numpy(float)
        ok = v[np.isfinite(v)]
        mean = float(ok.mean()) if len(ok) else np.nan
        sd = float(ok.std(ddof=1)) if len(ok) > 1 else np.nan
        row = {"Sample": s, "wells": f"{len(used)} of {len(sub)}" if len(used) < len(sub) else len(sub),
               "mean A − blank": round(float(used["A − blank"].mean()), 4),
               "dilution ×": ", ".join(fmt(d) for d in sorted({float(d) for d in used["dilution ×"]})),
               f"Concentration [{unit}]": round(mean, 3), "SD": round(sd, 3) if sd == sd else None,
               "CV %": round(100 * sd / mean, 1) if sd == sd and mean else None,
               "note": ("some wells outside the range were left out" if len(used) < len(sub)
                        else "; ".join(sorted({n for n in sub["note"] if n})))}
        if p.target_ug:
            ugul = mean * UNITS[unit]
            row[f"µL for {fmt(p.target_ug)} µg"] = round(p.target_ug / ugul, 2) if ugul > 0 else None
        if not len(ok):
            row["note"] = (row["note"] + "; " if row["note"] else "") + "no value from the curve"
        res.append(row)
    rdf = pd.DataFrame(res)

    outputs += [
        O.Metric("R²", r2, sig=5, highlight=True, help=dict(tool.input_map()["model"].options)[p.model]),
        O.Metric("Blank (mean A)", blank if blanks else 0, help=f"{len(blanks)} wells"),
        O.Metric("Standards", len(stds), help=f"{len(set(sc))} concentrations, {fmt(sc.min())}–{fmt(sc.max())} {unit}"),
        O.Metric("Samples", len(order), help=f"{len(samples)} wells"),
    ]
    out_of_range = rdf.loc[rdf["note"].str.contains("standard|curve"), "Sample"].tolist()
    if out_of_range:
        outputs.append(O.Alert(f"Outside the standard range: **{', '.join(map(md_escape, out_of_range))}** — dilute and re-measure, or treat as estimates.", "warning"))
    outputs.append(O.Table(rdf, title="Concentration", download="concentrations.xlsx"))

    # standard curve plot
    xs = np.linspace(0, sc.max() * 1.05, 300)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=xs, y=f(xs), mode="lines", name="fit", line=dict(color="#52514e", width=2), hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=sc, y=sa, mode="markers", name="standards", marker=dict(color=color_for(0), size=9),
                             text=[w for w, _, _ in stds], hovertemplate="%{text}: %{x:.4g} " + unit + " → A %{y:.4f}<extra></extra>"))
    for i, s in enumerate(order):
        sub = wdf[wdf["sample"] == s]
        fig.add_trace(go.Scatter(x=sub["in well"], y=sub["A − blank"], mode="markers", name=s, marker=dict(symbol="diamond", size=10, color=color_for(i + 1)),
                                 text=sub["well"], hovertemplate=s + " %{text}: A %{y:.4f} → %{x:.4g} " + unit + " in well<extra></extra>"))
    fig.update_layout(height=460, xaxis_title=f"concentration in well [{unit}]", yaxis_title="absorbance − blank" if blanks else "absorbance",
                      legend=dict(orientation="h", y=-0.2, x=0))
    outputs.append(O.Plot(fig, title="Standard curve"))

    # plate heatmap
    nr = max(ROWS.index(w[0]) for w in values) + 1
    nc = max(int(w[1:]) for w in values)
    z = np.full((nr, nc), np.nan)
    text = [["" for _ in range(nc)] for _ in range(nr)]
    for w, v in values.items():
        r, c = ROWS.index(w[0]), int(w[1:]) - 1
        z[r, c] = v
        info = layout.get(w)
        tag = "" if not info else "blank" if info["role"] == "blank" else fmt(info["value"]) if info["role"] == "standard" else info["name"]
        text[r][c] = f"{v:.3f}<br>{tag}"
    heat = go.Figure(go.Heatmap(z=z, x=[str(i) for i in range(1, nc + 1)], y=list(ROWS[:nr]), text=text, texttemplate="%{text}", textfont=dict(size=10),
                                colorscale=[[i / (len(SEQUENTIAL) - 1), c] for i, c in enumerate(SEQUENTIAL)], hovertemplate="%{y}%{x}: %{z:.4f}<extra></extra>",
                                colorbar=dict(title="A")))
    heat.update_yaxes(autorange="reversed", showgrid=False)
    heat.update_xaxes(side="top", showgrid=False)
    heat.update_layout(height=420)
    outputs.append(O.Plot(heat, title="Plate"))

    sdf = pd.DataFrame({"well": [w for w, _, _ in stds], f"conc. [{unit}]": sc, "A − blank": np.round(sa, 4),
                        "back-calculated": np.round(np.atleast_1d(g(sa)), 4)})
    outputs.append(O.Table(sdf.sort_values(f"conc. [{unit}]"), title="Standards", download="standards.xlsx"))
    outputs.append(O.Table(wdf, title="Every sample well", download="sample_wells.xlsx"))
    pdf = pd.DataFrame([{"parameter": k, "value": float(f"{v:.6g}")} for k, v in params.items()] + [{"parameter": "R²", "value": round(r2, 6)}])
    book = write_workbook(ctx.out("plate_results.xlsx"), {"Results": rdf, "Sample wells": wdf, "Standards": sdf, "Curve": pdf},
                          [("Curve", p.model), ("Blank", f"mean of {len(blanks)} wells = {blank:.4f}" if blanks else "none"), ("Unit", unit),
                           ("Concentration", "curve(A − blank) × dilution")])
    outputs.insert(0, O.File(book, label="Results workbook (.xlsx)", primary=True))
    return outputs
