"""A 96-well plate read with a standard curve: reading plate-reader exports, the form, and the calculation. "Plate
assay" is this with generic labels; another tool source can make a preset of it with its own id and labels (the lab's
"Protein assay" keeps a byte-identical copy of this file, as a tool can only import its own source's helpers)."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from mister_plis.toolkit import PALETTE, SEQUENTIAL, ToolError, fmt, md_escape, inputs as I, outputs as O, write_workbook

try:  # toolkit 1.3 and newer; these tools still load on 1.0
    from mister_plis.toolkit import TOOLKIT_VERSION
except ImportError:
    TOOLKIT_VERSION = "1.0"
from ._curves import MODELS, fit
from ._units import PLATE_UNITS

ROWS = "ABCDEFGHIJKLMNOP"
# a server whose results can have a receipt (toolkit 1.5: outputs.Table/Metric(receipt=...)) — older ones show the table only
RECEIPTS = tuple(int(x) for x in TOOLKIT_VERSION.split(".")[:2]) >= (1, 5)
DECIMAL_COMMA = re.compile(r"^\s*[+-]?\d*,\d+(?:[eE][+-]?\d+)?\s*$")

# what a preset changes: its texts, its result column and table, and its workbook (named after the tool's id)
GENERIC = {
    "amount_label": "Amount per sample", "amount_help": "Adds the volume of each sample that contains this much, e.g. for loading a gel.",
    "result": "Concentration", "table": "Concentration", "download": "concentrations.xlsx", "workbook": "plate-assay_results.xlsx",
}


def color_for(i: int) -> str:
    return PALETTE[i % len(PALETTE)]


def plate_inputs(labels: dict = GENERIC) -> list:
    return [
        I.File("plate", "Plate reader export", accept=".xlsx,.xls,.csv,.txt", help="Any file with the 8 × 12 grid of values (rows A–H, columns 1–12)."),
        I.PlateLayout("layout", "Plate layout", source="plate", unit="",
                      help="Select wells (drag, or click row/column labels), choose what they are, Apply. Same sample name = replicate wells. "
                           "Layouts are remembered in this browser; save named ones for plates you reuse."),
        I.Section("Calculation"),
        I.Select("unit", "Standard unit", options=list(PLATE_UNITS), default="µg/mL"),
        I.Select("model", "Standard curve", options=MODELS),
        I.Checkbox("subtract_blank", "Subtract the mean blank", default=True),
        I.Checkbox("in_range_only", "Average only wells inside the standard range", default=True,
                   help="With a dilution series (1×, 2×, 4×…), wells too concentrated or too dilute for the curve are left out of the mean."),
        I.Number("target_ug", labels["amount_label"], required=False, min=0, unit="µg", placeholder="optional", help=labels["amount_help"]),
        I.Select("equalise", "Bring samples to", default="none",
                 options=[("none", "no common concentration — volumes only"), ("lowest", "the concentration of the most dilute sample"),
                          ("fixed", "a chosen concentration")],
                 help="With an amount per sample: the buffer to add to each sample so that all have the same concentration."),
        I.Number("pre_conc", "Common concentration", default=1, min=0.0001, unit="µg/µL", show_if={"equalise": "fixed"}),
        I.Integer("decimals", "Round volumes to", default=2, min=0, max=3, unit="decimals"),
    ]


def _equalise(p, res: list, amount_col: str, decimals: int):
    """Every sample brought to one concentration with buffer, the amount per sample in each: adds "+ buffer [µL]" and
    "= volume [µL]" to the rows. → (the concentration in µg/µL, the volume of each, the samples too dilute for it)."""
    ugul = [r.get("_ugul") for r in res]
    valid = [c for c in ugul if c is not None and np.isfinite(c) and c > 0]
    if not valid:
        return None
    pre = min(valid) if p.equalise == "lowest" else float(p.pre_conc)
    if not pre or pre <= 0:
        raise ToolError("The common concentration must be above 0.")
    total = p.target_ug / pre
    low = []
    for r, c in zip(res, ugul):
        if c is None or not np.isfinite(c) or c <= 0:
            r["+ buffer [µL]"] = r["= volume [µL]"] = None
            continue
        vs = p.target_ug / c
        if total - vs < -1e-9:
            low.append(r["Sample"])
        r["+ buffer [µL]"] = round(max(total - vs, 0.0), decimals)
        r["= volume [µL]"] = round(max(total, vs), decimals)
    return pre, round(total, decimals), low


# ---------------------------------------------------------------- reading plates
def _number(v) -> float | None:
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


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
                    v = _number(vals[r + i, c + 1 + j])
                    if v is not None:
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
                v = _number(vals[r, cc])
                if v is not None and not (cc == c + 1 and 300 <= v <= 1000 and v.is_integer()):  # skip a wavelength column
                    out[f"{m.group(1)}{int(m.group(2))}"] = v
                    break
        if len(out) >= 8:
            return out
    return None


def read_plate(path: Path) -> dict:
    """{"A1": 0.123, …}: the plate's readings (only wells with a number in them)."""
    path = Path(path)
    try:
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
    except ToolError:
        raise
    except Exception as e:  # a damaged or foreign file
        raise ToolError(f"{path.name}: could not be read ({e}).") from None
    for df in frames:
        g = _find_grid(df)
        if g:
            return g
    for df in frames:
        g = _long_format(df)
        if g:
            return g
    raise ToolError(f"{path.name}: no plate grid (rows A–H, columns 1–12) found.")


def suggest_values(files) -> dict:
    return {"values": read_plate(files[0].path) if files else {}}


# ---------------------------------------------------------------- the calculation
def run_plate(p, ctx, labels: dict = GENERIC) -> list:
    values = read_plate(p.plate.path)
    source = p.plate.name
    layout = p.layout or {}
    if not layout:
        raise ToolError("Mark the blank, standard and sample wells on the plate.")
    missing = [w for w in layout if w not in values]
    if missing:
        raise ToolError(f"{source}: no reading for wells {', '.join(missing[:8])}{'…' if len(missing) > 8 else ''} — is the layout for this plate?")
    blanks = [values[w] for w, i in layout.items() if i["role"] == "blank"]
    stds = [(w, i.get("value"), values[w]) for w, i in layout.items() if i["role"] == "standard"]
    samples = [(w, i.get("name") or w, i.get("dilution") or 1.0, values[w]) for w, i in layout.items() if i["role"] == "sample"]
    no_conc = [w for w, c, _ in stds if c is None or not np.isfinite(float(c))]
    if no_conc:
        raise ToolError(f"No concentration for the standard wells {', '.join(no_conc[:8])} — give every standard its concentration.")
    bad_dil = [w for w, _, d, _ in samples if not (np.isfinite(float(d)) and float(d) > 0)]
    if bad_dil:
        raise ToolError(f"The dilution of wells {', '.join(bad_dil[:8])} must be above 0 (1 = not diluted).")
    if not stds:
        raise ToolError("Mark the standard wells.")
    if not samples:
        raise ToolError("Mark at least one sample well.")
    outputs = []
    blank = float(np.mean(blanks)) if blanks and p.subtract_blank else 0.0
    blank_used = bool(blanks) and p.subtract_blank
    if p.subtract_blank and not blanks:
        outputs.append(O.Alert("No blank wells marked — nothing subtracted.", "warning"))

    sc = np.array([c for _, c, _ in stds], float)
    sa = np.array([a for _, _, a in stds], float) - blank
    curve = fit(p.model, sc, sa)
    a_lo, a_hi = sa.min(), sa.max()

    unit = p.unit
    well_rows = []
    for w, name, dil, a in samples:
        ac = a - blank
        c_well = float(np.atleast_1d(curve.g(ac))[0])
        flag = "above top standard" if ac > a_hi else "below lowest standard" if ac < a_lo else ""
        well_rows.append({"well": w, "sample": name, "A": a, "A − blank": round(ac, 4), "in well": round(c_well, 4),
                          "dilution ×": dil, f"conc. [{unit}]": round(c_well * dil, 4), "note": flag})
    wdf = pd.DataFrame(well_rows)
    order = list(dict.fromkeys(wdf["sample"]))
    col = f"conc. [{unit}]"
    res = []
    amount_col = f"µL for {fmt(p.target_ug)} µg" if p.target_ug else ""
    decimals = 2 if p.get("decimals") is None else int(p.decimals)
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
               f"{labels['result']} [{unit}]": round(mean, 3), "SD": round(sd, 3) if sd == sd else None,
               "CV %": round(100 * sd / abs(mean), 1) if sd == sd and mean else None,
               "note": ("some wells outside the range were left out" if len(used) < len(sub)
                        else "; ".join(sorted({n for n in sub["note"] if n})))}
        if p.target_ug:
            ugul = mean * PLATE_UNITS[unit]
            row[amount_col] = round(p.target_ug / ugul, decimals) if ugul > 0 else None
            row["_ugul"] = ugul
        if not len(ok):
            row["note"] = (row["note"] + "; " if row["note"] else "") + "no value from the curve"
        res.append(row)
    equal = _equalise(p, res, amount_col, decimals) if p.target_ug and p.get("equalise") in ("lowest", "fixed") else None
    for row in res:
        row.pop("_ugul", None)
    rdf = pd.DataFrame(res)
    conc_col = f"{labels['result']} [{unit}]"

    no_receipt = {"receipt": False} if RECEIPTS else {}
    outputs += [
        O.Metric("R²", curve.r2, sig=5, highlight=True, help=dict(MODELS)[p.model], **no_receipt),
        O.Metric("Curve", curve.equation, help=f"C = concentration in the well [{unit}]"),
        O.Metric("Blank (mean A)", blank, help=f"{len(blanks)} wells" if blank_used else "not subtracted"),
        O.Metric("Standards", len(stds), help=f"{len(set(sc))} concentrations, {fmt(sc.min())}–{fmt(sc.max())} {unit}"),
        O.Metric("Samples", len(order), help=f"{len(samples)} wells"),
    ]
    if curve.model in ("linear", "linear0", "quadratic"):
        lod, loq = curve.lod_loq()
        if lod == lod:
            outputs.append(O.Metric("LOD / LOQ", f"{fmt(lod, 3)} / {fmt(loq, 3)}",
                                    help=f"{unit} in the well: 3.3·s / slope, 10·s / slope (s = residual SD {fmt(curve.sy, 3)})"))
    if equal:
        pre, each, low = equal
        outputs += [O.Metric("Final concentration", pre, unit="µg/µL", highlight=True,
                             help="the most dilute sample" if p.equalise == "lowest" else "chosen"),
                    O.Markdown(f"Each sample: sample + buffer = **{fmt(each)} µL** → **{fmt(pre, 3)} µg/µL** ({fmt(p.target_ug)} µg).")]
        if low:
            outputs.append(O.Alert(f"Too dilute to reach {fmt(pre, 3)} µg/µL: **{', '.join(map(md_escape, map(str, low)))}** — "
                                   "use the whole stated volume with no buffer; their concentration stays lower.", "warning"))
    out_of_range = rdf.loc[rdf["note"].str.contains("standard|curve"), "Sample"].tolist()
    if out_of_range:
        outputs.append(O.Alert(f"Outside the standard range: **{', '.join(map(md_escape, map(str, out_of_range)))}** — dilute and re-measure, or treat as estimates.", "warning"))
    receipt = None
    if RECEIPTS and p.target_ug:  # the volumes to pipette, on a strip of paper for the bench
        receipt = {"Sample": "Sample", conc_col: "", amount_col: "Sample µL"}
        if equal:
            receipt["+ buffer [µL]"] = "Buffer µL"
    outputs.append(O.Table(rdf, title=labels["table"], download=labels["download"], **({"receipt": receipt} if receipt else {})))

    # standard curve with its residuals
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.74, 0.26], vertical_spacing=0.05)
    xs = np.linspace(min(0.0, float(sc.min())), float(sc.max()) * 1.05, 300)
    resid = sa - curve.f(sc)
    fig.add_trace(go.Scatter(x=xs, y=curve.f(xs), mode="lines", name="fit", line=dict(color="#52514e", width=2), hoverinfo="skip"), row=1, col=1)
    fig.add_trace(go.Scatter(x=sc, y=sa, mode="markers", name="standards", marker=dict(color=color_for(0), size=9),
                             customdata=np.c_[resid, [w for w, _, _ in stds]],
                             hovertemplate="%{customdata[1]}: %{x:.4g} " + unit + " → A %{y:.4f}<br>residual %{customdata[0]:.4f}<extra></extra>"),
                  row=1, col=1)
    for i, s in enumerate(order):
        sub = wdf[wdf["sample"] == s]
        fig.add_trace(go.Scatter(x=sub["in well"], y=sub["A − blank"], mode="markers", name=str(s), marker=dict(symbol="diamond", size=10, color=color_for(i + 1)),
                                 text=sub["well"], hovertemplate=str(s) + " %{text}: A %{y:.4f} → %{x:.4g} " + unit + " in well<extra></extra>"), row=1, col=1)
    stem_x, stem_y = [], []
    for x0, r0 in zip(sc, resid):
        stem_x += [x0, x0, None]
        stem_y += [0, r0, None]
    fig.add_trace(go.Scatter(x=[xs[0], xs[-1]], y=[0, 0], mode="lines", line=dict(color="#52514e", width=1), showlegend=False, hoverinfo="skip"), row=2, col=1)
    fig.add_trace(go.Scatter(x=stem_x, y=stem_y, mode="lines", line=dict(color="#898781", width=1.3, dash="dot"), showlegend=False, hoverinfo="skip"), row=2, col=1)
    fig.add_trace(go.Scatter(x=sc, y=resid, mode="markers", marker=dict(color=color_for(0), size=7), showlegend=False,
                             hovertemplate="%{x:.4g} " + unit + ": residual %{y:.4f}<extra></extra>"), row=2, col=1)
    fig.update_yaxes(title_text="absorbance − blank" if blank_used else "absorbance", row=1, col=1)
    fig.update_yaxes(title_text="residual", row=2, col=1)
    fig.update_xaxes(title_text=f"concentration in well [{unit}]", row=2, col=1)
    fig.update_layout(height=560, legend=dict(orientation="h", y=-0.14, x=0))
    outputs.append(O.Plot(fig, title=f"Standard curve — {curve.equation}, R² = {curve.r2:.5f}"))

    # plate heatmap
    nr = max(ROWS.index(w[0]) for w in values) + 1
    nc = max(int(w[1:]) for w in values)
    z = np.full((nr, nc), np.nan)
    text = [["" for _ in range(nc)] for _ in range(nr)]
    for w, v in values.items():
        r, c = ROWS.index(w[0]), int(w[1:]) - 1
        z[r, c] = v
        info = layout.get(w)
        tag = "" if not info else "blank" if info["role"] == "blank" else fmt(info["value"]) if info["role"] == "standard" else str(info.get("name") or "")
        text[r][c] = f"{v:.3f}<br>{tag}"
    heat = go.Figure(go.Heatmap(z=z, x=[str(i) for i in range(1, nc + 1)], y=list(ROWS[:nr]), text=text, texttemplate="%{text}", textfont=dict(size=10),
                                colorscale=[[i / (len(SEQUENTIAL) - 1), c] for i, c in enumerate(SEQUENTIAL)], hovertemplate="%{y}%{x}: %{z:.4f}<extra></extra>",
                                colorbar=dict(title="A")))
    heat.update_yaxes(autorange="reversed", showgrid=False)
    heat.update_xaxes(side="top", showgrid=False)
    heat.update_layout(height=420)
    outputs.append(O.Plot(heat, title="Plate"))

    back = np.atleast_1d(curve.g(sa))
    sdf = pd.DataFrame({"well": [w for w, _, _ in stds], f"conc. [{unit}]": sc, "A − blank": np.round(sa, 4),
                        "fitted A": np.round(curve.f(sc), 4), "residual": np.round(resid, 4), "back-calculated": np.round(back, 4)})
    outputs.append(O.Table(sdf.sort_values(f"conc. [{unit}]"), title="Standards", download="standards.xlsx"))
    outputs.append(O.Table(wdf, title="Every sample well", download="sample_wells.xlsx"))
    pdf = pd.DataFrame([{"parameter": k, "value": float(f"{v:.6g}")} for k, v in curve.params.items()]
                       + [{"parameter": "R²", "value": round(curve.r2, 6)}, {"parameter": "residual SD", "value": float(f"{curve.sy:.6g}")}])
    book = write_workbook(ctx.out(labels["workbook"]), {"Results": rdf, "Sample wells": wdf, "Standards": sdf, "Curve": pdf},
                          [("File", source), ("Curve", f"{p.model}: {curve.equation}"),
                           ("Blank", f"mean of {len(blanks)} wells = {blank:.4f}" if blank_used else "not subtracted"), ("Unit", unit),
                           ("Concentration", "curve(A − blank) × dilution")])
    outputs.insert(0, O.File(book, label="Results workbook (.xlsx)", primary=True))
    return outputs
