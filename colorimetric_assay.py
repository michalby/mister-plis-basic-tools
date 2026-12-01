"""Concentrations from any colorimetric assay read in cuvettes with a standard curve: residuals, samples, dilutions.

A method (Bradford, BCA, Lowry…, or one the lab saved in "Assay reagents") sets the wavelength, unit, curve and
standard series; "Other / new method" leaves them to the fields of this form."""

from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from mister_plis.toolkit import Tool, ToolError, fmt, md_escape, inputs as I, outputs as O, write_workbook
from ._assays import (AMOUNT_UNITS, CONC_UNITS, CUSTOM, MODELS, UNIT_OPTIONS, all_methods, method_options, num, on_change, parse_series,
                      series_text)
from ._curves import fit, linear
from ._spectra import color_for, is_background, read_xy, split_name

ROLES = [("sample", "sample"), ("standard", "standard"), ("blank", "blank"), ("ignore", "ignore")]


def _method_inputs(key: str, m: dict) -> list:
    """A built-in or saved method's own settings, prefilled from it (shown when it is picked)."""
    show = {"method": key}
    std = m.get("standard") or "standard"
    return [
        I.Section("Method settings", show_if=show, description=f"Range: {m['range']}." if m.get("range") else ""),
        I.Number(f"{key}__wl", "Wavelength", default=m.get("wavelength"), required=False, min=190, max=1100, unit="nm", show_if=show,
                 help="Files with a single wavelength are used whatever it is." + ("" if m.get("wavelength") else " Empty = the only wavelength in the file.")),
        I.Select(f"{key}__unit", "Standard unit", options=UNIT_OPTIONS, default=m.get("unit") or "µg/mL", show_if=show,
                 help="“… in cuvette”: the standards are amounts per cuvette (results come out per µL of sample)."),
        I.Select(f"{key}__model", "Standard curve", options=MODELS, default=m.get("model") or "linear", show_if=show),
        I.Text(f"{key}__series", f"{std[:1].upper() + std[1:]} series", default=series_text(m.get("series")), show_if=show,
               placeholder="e.g. 0, 125, 250, 500",
               help="Fills standard rows left without a concentration, in table order — rows with the same name are replicates of one standard."),
    ]


def build_inputs() -> list:
    inputs = [
        I.File("files", "Measurements", accept=".csv,.txt,.asc,.dat,.prn", multiple=True,
               help="Shimadzu photometric CSVs (sample names + one column per wavelength) or full spectra (one file per cuvette)."),
        I.SampleTable("samples", "Cuvettes", source="files",
                      help="Pick what each cuvette is. Same sample name = replicates (averaged). Drag down a column to change several cells at once.",
                      columns=[
                          I.col("source", "Source", "readonly"),
                          I.col("role", "Role", "select", ROLES, width=100),
                          I.col("sample", "Name", "text", help="Same name = replicates; for standards it only groups replicates"),
                          I.col("conc", "Standard", "number", width=90, help="Concentration of a standard (in the standard unit); empty → from the series"),
                          I.col("dilution", "Diluted ×", "number", width=80, help="Dilution of the sample before it went into the cuvette (10 = 1:10)."),
                          I.col("ul", "µL", "number", width=70,
                                help="Volume pipetted into the cuvette; empty = same as the standards. Fill in only when samples and standards differ."),
                          I.col("tissue", "Tissue mg", "number", width=80, help="Optional: mg of tissue extracted (see “Per gram of tissue”)."),
                          I.col("A", "Absorbance", "readonly", width=110),
                      ]),
        I.Select("method", "Method", options=method_options, default=CUSTOM,
                 help="Sets the wavelength, unit, curve and standard series; ★ = saved in the lab (Assay reagents → Save as a lab method). "
                      "“Other / new method”: set them below."),
    ]
    for key, m in all_methods().items():
        if key != CUSTOM:
            inputs += _method_inputs(key, m)
    custom = {"method": CUSTOM}
    inputs += [
        I.Section("Standards", show_if=custom),
        I.Number("wl", "Wavelength", default=None, required=False, min=190, max=1100, unit="nm", show_if=custom,
                 help="Files with a single wavelength are used whatever it is. Empty = the only wavelength in the file."),
        I.Select("unit", "Standard unit", options=UNIT_OPTIONS, default="µg/mL", show_if=custom,
                 help="“… in cuvette”: the standards are amounts per cuvette (results come out per µL of sample)."),
        I.Select("model", "Standard curve", options=MODELS, default="linear", show_if=custom),
        I.Text("series", "Standard series", default="", placeholder="e.g. 0, 125, 250, 500", show_if=custom,
               help="Fills standard rows left without a concentration, in table order — rows with the same name are replicates of one standard."),
        I.Number("sample_ul", "Volume of each standard in the cuvette", default=20, min=0.01, unit="µL", show_if=custom,
                 help="Samples pipetted in another volume: fill in the µL column for them."),
        I.Section("Calculation"),
        I.Select("curve_from", "Standard curve from", options=[("file", "standards in these files"), ("manual", "a saved line: slope and intercept")]),
        I.Number("slope", "Slope", default=None, required=False, show_if={"curve_from": "manual"}, help="A = slope · C + intercept (C in the standard unit)."),
        I.Number("intercept", "Intercept", default=0, required=False, show_if={"curve_from": "manual"}),
        I.Checkbox("subtract_blank", "Subtract the mean blank", default=True,
                   help="From every reading. Leave on even when you zeroed against the blank — with no blank rows nothing is subtracted."),
        I.Number("ref_wl", "Subtract a reference wavelength", default=None, required=False, min=190, max=1100, unit="nm", placeholder="optional",
                 help="E.g. a turbidity correction, when the file has that wavelength too."),
        I.Checkbox("in_range_only", "Average only readings inside the standard range", default=True,
                   help="With several dilutions of a sample, cuvettes above the top or below the lowest standard are left out of the mean."),
        I.Section("Per gram of tissue / loading", collapsed=True),
        I.Number("extract_ml", "Extract volume", default=None, required=False, min=0, unit="mL",
                 help="Volume the tissue (Tissue mg column) was extracted in → content per g of tissue."),
        I.Number("target", "Amount per sample", default=None, required=False, min=0, unit="µg (nmol for molar units)", placeholder="optional",
                 help="Adds the volume of each sample containing this much, e.g. for loading a gel."),
    ]
    return inputs


tool = Tool(
    id="colorimetric-assay",
    name="Colorimetric assay (standard curve)",
    category="Assays",
    icon="chart",
    description="Concentrations from any colorimetric assay read in cuvettes with a standard curve — Bradford, Bio-Rad DC, Lowry, BCA, "
                "Folin–Ciocalteu phenolics, a method saved in the lab, or your own. Reads spectrophotometer tables (Shimadzu) or full "
                "spectra; fits the curve, shows residuals, back-calculates the original sample.",
    tags=("standard curve", "cuvette", "colorimetric", "absorbance", "spectrophotometer", "shimadzu", "bradford", "lowry", "bca", "folin",
          "dc", "phenolics", "gallic acid", "protein"),
    submit_label="Calculate",
    wide=True,
    order=30,
    inputs=build_inputs(),
)
on_change(lambda: tool.inputs.__setitem__(slice(None), build_inputs()))  # a method saved or removed in Assay reagents


# ---------------------------------------------------------------- reading
def _shimadzu_table(path: Path):
    """Shimadzu photometric CSV: a 'WL/nm' row with wavelengths, a header row with 'Sample Name', one row per cuvette."""
    with path.open(newline="", encoding="utf-8-sig", errors="replace") as fh:
        rows = list(csv.reader(fh))
    for h, row in enumerate(rows):
        lower = [c.strip().lower() for c in row]
        if "sample name" not in lower or h == 0 or not rows[h - 1] or "wl" not in rows[h - 1][0].lower():
            continue
        name_col = lower.index("sample name")
        cols = {}
        for i, cell in enumerate(rows[h - 1]):
            try:
                cols[i] = float(cell)
            except ValueError:
                continue
        if not cols:
            return None
        out = []
        for r in rows[h + 1:]:
            if len(r) <= name_col or not any(c.strip() for c in r):
                continue
            vals = {}
            for i, wl in cols.items():
                try:
                    vals[wl] = float(r[i].replace(",", "."))
                except (ValueError, IndexError):
                    vals[wl] = np.nan
            out.append((r[name_col].strip() or f"row {len(out) + 1}", vals, None))
        return out
    return None


def read_cuvettes(path: Path):
    """[(name, {wavelength: A} or None, (x, y) spectrum or None)] for one file."""
    rows = _shimadzu_table(path) if path.suffix.lower() in (".csv", ".txt") else None
    if rows is not None:
        return rows
    x, y = read_xy(path)
    return [(path.stem, None, (x, y))]


def absorbance(entry, wl: float | None, source: str) -> tuple[float, float]:
    """(A, wavelength used) from one cuvette's readings."""
    _, vals, spec = entry
    if spec is not None:
        x, y = spec
        if wl is None:
            raise ToolError("Enter the wavelength — full spectra have no single one.")
        if not x.min() <= wl <= x.max():
            raise ToolError(f"{source}: the spectrum ({x.min():g}–{x.max():g} nm) does not cover {wl:g} nm.")
        return float(np.interp(wl, x, y)), wl
    if len(vals) == 1:
        (w, a), = vals.items()
        return a, w
    if wl is None:
        raise ToolError(f"{source} has several wavelengths ({', '.join(f'{w:g}' for w in vals)} nm) — enter which one to use.")
    near = min(vals, key=lambda w: abs(w - wl))
    if abs(near - wl) > 1:
        raise ToolError(f"{source}: no {wl:g} nm column (found {', '.join(f'{w:g}' for w in vals)} nm).")
    return vals[near], near


_UNIT = r"\s*(?:µg|ug|mg|ng|g|µm|um|mm|nmol)?\s*(?:/\s*(?:m?l|µl|ul))?"
STD_RE = re.compile(rf"^\s*(?:std|st|stand|standard|wz|wzorzec|bsa|gae|ga|gallic|cal|kal)\s*[_\-\s.:]?\s*(\d+(?:[.,]\d+)?){_UNIT}\s*(?:[_\-\s]+[rR]?\d+)?\s*$", re.I)
STD_NAME_RE = re.compile(r"^\s*(?:std|st|stand|standard|wz|wzorzec|bsa|gae|gallic|cal|kal)(?:[_\-\s.]*\d+)?(?:[_\-\s]+[rR]?\d+)?\s*$", re.I)
NUM_RE = re.compile(rf"^\s*(\d+(?:[.,]\d+)?){_UNIT}\s*(?:[_\-\s]+[rR]?\d+)?\s*$", re.I)
BLANK_RE = re.compile(r"^\s*(blank|blk|bl|ref|reference|zero|water|h2o|ślepa|slepa|ślepy|slepy|odnośnik|odnosnik|buffer|bufor|buf)[_\-\s]*\d*\s*$", re.I)
DIL_RE = re.compile(r"(?:[_\-\s]+(?:x|×)\s*|\s*[_\-]?\s*1\s*[:/]\s*)(\d+(?:[.,]\d+)?)\s*$", re.I)


def guess(name: str) -> dict:
    """Role, name, standard concentration and dilution from the name typed at the spectrophotometer."""
    raw = name.strip()
    if BLANK_RE.match(raw) or (is_background(raw) and not NUM_RE.match(raw)):
        return {"role": "blank", "sample": "blank", "conc": None, "dilution": 1}
    m = NUM_RE.match(raw)
    if m:
        return {"role": "standard", "sample": f"std {num(m.group(1)):g}", "conc": num(m.group(1)), "dilution": 1}
    m = STD_RE.match(raw)
    # "std 0.5", "BSA 250 ug/ml", "std_250", "wz 0" → a concentration; "std3" (a whole number 1–20, no unit) → a tube number
    if m and ("." in m.group(1) or "," in m.group(1) or not 1 <= num(m.group(1)) <= 20
              or re.search(r"[a-zµ]\s*(?:/|$)", raw[m.end(1):].split("_")[0], re.I)):
        return {"role": "standard", "sample": f"std {num(m.group(1)):g}", "conc": num(m.group(1)), "dilution": 1}
    if STD_NAME_RE.match(raw):  # "std1", "std 3_2": an index (+ replicate) — the concentration comes from the series
        m = re.match(r"^\s*([^\d_\-\s.]+)[_\-\s.]*(\d+)?", raw)
        return {"role": "standard", "sample": f"{m.group(1)} {m.group(2)}" if m.group(2) else m.group(1), "conc": None, "dilution": 1}
    dil = 1.0
    m = DIL_RE.search(raw)
    base = raw
    if m and m.start() > 0:
        dil, base = num(m.group(1)), raw[:m.start()]
    base, _ = split_name(base, strip_mode=False)
    if dil == 1:
        m = DIL_RE.search(base)
        if m and m.start() > 0:
            dil, base = num(m.group(1)), base[:m.start()]
    return {"role": "sample", "sample": base.strip("_- ") or raw, "conc": None, "dilution": dil}


def _show_a(entry) -> str:
    _, vals, spec = entry
    if spec is not None:
        return f"spectrum {spec[0].min():g}–{spec[0].max():g} nm"
    if len(vals) == 1:
        return f"{next(iter(vals.values())):.4f}"
    return " · ".join(f"{w:g}: {a:.3f}" for w, a in vals.items())


@tool.suggest("samples")
def suggest(files, params):
    rows = []
    for f in sorted(files, key=lambda f: f.name):
        entries = read_cuvettes(f.path)
        for i, e in enumerate(entries):
            rows.append({"key": f"{f.id}:{i}", "source": f.name if len(entries) == 1 else f"{f.name} · {i + 1}: {e[0]}",
                         **guess(e[0]),
                         "ul": None, "tissue": None, "A": _show_a(e)})
    return rows


# ---------------------------------------------------------------- calculation
@tool.runner
def run(p, ctx):
    methods = all_methods()
    if p.method not in methods:
        raise ToolError("That method is no longer in the list — reload the page.")
    key, m = p.method, methods[p.method]
    if key == CUSTOM:  # the form's own fields (and every result from before there were methods)
        wl, unit, model, series_txt, v_nom = p.wl, p.unit, p.model, p.series, float(p.sample_ul or 20)
    else:
        wl, unit, model, series_txt = p[f"{key}__wl"], p[f"{key}__unit"], p[f"{key}__model"], p[f"{key}__series"]
        v_nom = float(m.get("sample_ul") or 20)
    series = parse_series(series_txt)
    amount_mode = unit in AMOUNT_UNITS
    base_unit, base_factor = (AMOUNT_UNITS if amount_mode else CONC_UNITS)[unit]
    # results come out in the standard unit, or per µL of sample (µg/µL, nmol/µL = mM) for amounts in the cuvette
    res_unit = {"µg": "µg/µL", "nmol": "mM"}[base_unit] if amount_mode else unit
    res_to_base = 1000.0 if amount_mode else base_factor  # result unit → amount (µg or nmol) per mL

    files = {f.id: f for f in p.files}
    cache: dict = {}
    cuv, used_wl = [], set()
    for r in p.samples:
        role = r.get("role") or "sample"
        if role == "ignore":
            continue
        fid, idx = r["key"].rsplit(":", 1)
        if fid not in files:
            continue
        if fid not in cache:
            cache[fid] = read_cuvettes(files[fid].path)
        entry = cache[fid][int(idx)]
        source = r.get("source") or files[fid].name
        a, w = absorbance(entry, wl, source)
        used_wl.add(w)
        if p.ref_wl:
            a -= absorbance(entry, p.ref_wl, source)[0]
        dil = 1.0 if r.get("dilution") in (None, "") else float(r["dilution"])
        ul = v_nom if r.get("ul") in (None, "") else float(r["ul"])
        if dil <= 0 or ul <= 0:
            raise ToolError(f"{source}: the dilution and volume must be above 0.")
        if not np.isfinite(a):
            raise ToolError(f"{source}: no absorbance value.")
        cuv.append({"role": role, "name": (r.get("sample") or "").strip() or ("blank" if role == "blank" else "?"), "source": source,
                    "A_raw": a, "conc": r.get("conc"), "dil": dil, "ul": ul, "tissue": r.get("tissue")})
    if not cuv:
        raise ToolError("No cuvettes — upload the Shimadzu file and check the roles in the table.")

    outputs = []
    blanks = [c["A_raw"] for c in cuv if c["role"] == "blank"]
    blank = float(np.mean(blanks)) if blanks and p.subtract_blank else 0.0
    for c in cuv:
        c["A"] = c["A_raw"] - blank

    # ---- standards
    stds = [c for c in cuv if c["role"] == "standard"]
    missing = [c for c in stds if c["conc"] in (None, "")]
    if missing:
        names = list(dict.fromkeys(c["name"] for c in missing))
        if not series:
            raise ToolError(f"No concentration for the standards {', '.join(names[:6])} — type them into the Standard column or fill in the series.")
        if len(names) != len(series):
            raise ToolError(f"{len(series)} concentrations in the series, but {len(names)} differently named standards without a concentration "
                            f"({', '.join(names[:8])}{'…' if len(names) > 8 else ''}). Give replicates the same name, or type the concentrations into the Standard column.")
        for c in missing:
            c["conc"] = series[names.index(c["name"])]
    for c in stds:
        c["conc"] = float(c["conc"])
        c["x"] = c["conc"] if amount_mode else c["conc"] * c["ul"] / v_nom  # what the cuvette got, at the nominal volume
    if p.curve_from == "manual":
        if not p.slope:
            raise ToolError("Enter the slope of the saved standard curve.")
        curve = linear(p.slope, p.intercept or 0.0)
        if stds:
            outputs.append(O.Alert("Using the saved line — the standards in the files are shown on the plot but not fitted.", "info"))
    else:
        if not stds:
            raise ToolError("Mark the standard cuvettes (Role = standard), or use a saved line (Calculation → Standard curve from).")
        curve = fit(model, [c["x"] for c in stds], [c["A"] for c in stds])
    sx = np.array([c["x"] for c in stds], float)
    sa = np.array([c["A"] for c in stds], float)
    a_lo, a_hi = (float(sa.min()), float(sa.max())) if len(sa) else (-np.inf, np.inf)
    x_word = "in cuvette" if amount_mode else "standard"

    # ---- samples
    samples = [c for c in cuv if c["role"] == "sample"]
    if not samples:
        raise ToolError("Mark at least one sample (Role = sample).")
    if any(c["tissue"] not in (None, "") for c in samples) and not p.extract_ml:
        raise ToolError("Some samples have a tissue mass — enter the extract volume (Per gram of tissue).")
    per_g_unit = {"µg": "mg/g", "nmol": "µmol/g"}[base_unit]
    for c in samples:
        x = float(np.atleast_1d(curve.g(c["A"]))[0])
        c["x"] = x
        c["result"] = (x * base_factor / c["ul"] if amount_mode else x * v_nom / c["ul"]) * c["dil"]
        c["note"] = "above top standard" if c["A"] > a_hi else "below lowest standard" if c["A"] < a_lo else ""
        if not np.isfinite(x):
            c["note"] = (c["note"] + "; " if c["note"] else "") + "no value from the curve"
        c["per_g"] = (c["result"] * res_to_base * p.extract_ml / float(c["tissue"])) if c["tissue"] not in (None, "") and float(c["tissue"]) > 0 else None

    order = list(dict.fromkeys(c["name"] for c in samples))
    res_rows = []
    for s in order:
        sub = [c for c in samples if c["name"] == s]
        used = sub
        if p.in_range_only and any(not c["note"] for c in sub) and any(c["note"] for c in sub):
            used = [c for c in sub if not c["note"]]
        vals = np.array([c["result"] for c in used], float)
        ok = vals[np.isfinite(vals)]
        mean = float(ok.mean()) if len(ok) else np.nan
        sd = float(ok.std(ddof=1)) if len(ok) > 1 else np.nan
        row = {"Sample": s, "n": f"{len(used)} of {len(sub)}" if len(used) < len(sub) else len(sub),
               "mean A": round(float(np.mean([c["A"] for c in used])), 4),
               "diluted ×": ", ".join(fmt(d) for d in sorted({c["dil"] for c in used})),
               f"Concentration [{res_unit}]": round(mean, 4) if mean == mean else None,
               "SD": round(sd, 4) if sd == sd else None,
               "CV %": round(100 * sd / mean, 1) if sd == sd and mean else None}
        pg = np.array([c["per_g"] for c in used if c["per_g"] is not None], float)
        if len(pg):
            row[f"per g tissue [{per_g_unit}]"] = round(float(pg.mean()), 4)
            row[f"± SD [{per_g_unit}]"] = round(float(pg.std(ddof=1)), 4) if len(pg) > 1 else None
        if p.target:
            per_ul = mean * res_to_base / 1000  # amount per µL
            row[f"µL for {fmt(p.target)} {base_unit}"] = round(p.target / per_ul, 2) if per_ul > 0 else None
        notes = sorted({c["note"] for c in sub if c["note"]})
        row["note"] = "readings outside the range left out" if len(used) < len(sub) else "; ".join(notes)
        res_rows.append(row)
    rdf = pd.DataFrame(res_rows)
    if not any(f"per g tissue [{per_g_unit}]" in r for r in res_rows):
        rdf = rdf.drop(columns=[c for c in rdf.columns if c.startswith(("per g", "± SD ["))], errors="ignore")

    # ---- summary
    wl_txt = ", ".join(f"{w:g}" for w in sorted(used_wl))
    outputs[:0] = [
        O.Metric("R²", curve.r2 if p.curve_from == "file" else "—", sig=5, highlight=True, help=dict(MODELS).get(curve.model, "saved line")),
        O.Metric("Curve", curve.equation, help=f"C = {x_word} [{unit}]" + ("" if amount_mode else f" at {fmt(v_nom)} µL")),
        O.Metric("Blank", blank, help=f"mean of {len(blanks)}" if blanks and p.subtract_blank else "not subtracted"),
        O.Metric("Wavelength", f"{wl_txt} nm", help=f"− {fmt(p.ref_wl)} nm" if p.ref_wl else ("" if key == CUSTOM else m["name"].split(" — ")[0])),
    ]
    if p.curve_from == "file" and curve.model in ("linear", "linear0", "quadratic"):
        lod, loq = curve.lod_loq()
        if lod == lod:
            outputs.append(O.Metric("LOD / LOQ", f"{fmt(lod, 3)} / {fmt(loq, 3)}", help=f"{unit} {x_word}: 3.3·s / slope, 10·s / slope (s = residual SD {fmt(curve.sy, 3)})"))
    outside = [r["Sample"] for r in res_rows if r["note"] and "left out" not in r["note"]]
    if outside:
        outputs.append(O.Alert(f"Outside the standard range: **{', '.join(map(md_escape, outside))}** — dilute and re-measure, or treat as estimates.", "warning"))
    neg = [c for c in stds if c["conc"] < 0]
    if neg:
        outputs.append(O.Alert("Some standards have a negative concentration — check the Standard column.", "warning"))
    outputs.append(O.Table(rdf, title="Concentration in the original sample", download="concentrations.xlsx"))

    # ---- curve + residuals plot
    fitted = p.curve_from == "file"
    fig = make_subplots(rows=2 if fitted else 1, cols=1, shared_xaxes=True, row_heights=[0.74, 0.26] if fitted else None, vertical_spacing=0.05)
    xmax = max([float(sx.max()) if len(sx) else 0.0] + [c["x"] for c in samples if np.isfinite(c["x"])] + [1e-9]) * 1.05
    xmin = min([0.0] + ([float(sx.min())] if len(sx) else []))
    xs = np.linspace(xmin, xmax, 300)
    fig.add_trace(go.Scatter(x=xs, y=curve.f(xs), mode="lines", name="fit", line=dict(color="#52514e", width=2), hoverinfo="skip"), row=1, col=1)
    if len(sx):
        pred = curve.f(sx)
        seg_x, seg_y = [], []
        for x0, a0, p0 in zip(sx, sa, pred):
            seg_x += [x0, x0, None]
            seg_y += [a0, p0, None]
        fig.add_trace(go.Scatter(x=seg_x, y=seg_y, mode="lines", name="residuals", line=dict(color="#898781", width=1.3, dash="dot"),
                                 hoverinfo="skip"), row=1, col=1)
        fig.add_trace(go.Scatter(x=sx, y=sa, mode="markers", name="standards", marker=dict(color=color_for(0), size=9),
                                 customdata=np.c_[sa - pred, [c["name"] for c in stds]],
                                 hovertemplate="%{customdata[1]}: %{x:.4g} " + unit + " → A %{y:.4f}<br>residual %{customdata[0]:.4f}<extra></extra>"),
                      row=1, col=1)
    for i, s in enumerate(order):
        sub = [c for c in samples if c["name"] == s and np.isfinite(c["x"])]
        if not sub:
            continue
        fig.add_trace(go.Scatter(x=[c["x"] for c in sub], y=[c["A"] for c in sub], mode="markers", name=s,
                                 marker=dict(symbol="diamond", size=10, color=color_for(i + 1)), text=[f"{s} · {c['source']}" for c in sub],
                                 hovertemplate="%{text}<br>A %{y:.4f} → %{x:.4g} " + unit + "<extra></extra>"), row=1, col=1)
    if fitted and len(sx):
        res = sa - curve.f(sx)
        stem_x, stem_y = [], []
        for x0, r0 in zip(sx, res):
            stem_x += [x0, x0, None]
            stem_y += [0, r0, None]
        fig.add_trace(go.Scatter(x=[xmin, xmax], y=[0, 0], mode="lines", line=dict(color="#52514e", width=1), showlegend=False, hoverinfo="skip"), row=2, col=1)
        fig.add_trace(go.Scatter(x=stem_x, y=stem_y, mode="lines", line=dict(color="#898781", width=1.3, dash="dot"), showlegend=False, hoverinfo="skip"),
                      row=2, col=1)
        fig.add_trace(go.Scatter(x=sx, y=res, mode="markers", marker=dict(color=color_for(0), size=7), showlegend=False,
                                 hovertemplate="%{x:.4g} " + unit + ": residual %{y:.4f}<extra></extra>"), row=2, col=1)
        fig.update_yaxes(title_text="residual", row=2, col=1)
        fig.update_xaxes(title_text=f"{x_word} [{unit}]", row=2, col=1)
    else:
        fig.update_xaxes(title_text=f"{x_word} [{unit}]", row=1, col=1)
    fig.update_yaxes(title_text="absorbance − blank" if blank else "absorbance", row=1, col=1)
    fig.update_layout(height=560 if fitted else 440, legend=dict(orientation="h", y=-0.14, x=0))
    outputs.append(O.Plot(fig, title=f"Standard curve — {curve.equation}" + (f", R² = {curve.r2:.5f}" if fitted else "")))

    # ---- detail tables
    if stds:
        back = np.atleast_1d(curve.g(sa))
        sdf = pd.DataFrame({"name": [c["name"] for c in stds], "source": [c["source"] for c in stds], f"{x_word} [{unit}]": np.round(sx, 4),
                            "A": np.round(sa, 4), "fitted A": np.round(curve.f(sx), 4), "residual": np.round(sa - curve.f(sx), 4),
                            "back-calculated": np.round(back, 4),
                            "recovery %": [round(100 * b / x, 1) if x else None for b, x in zip(back, sx)]})
        outputs.append(O.Table(sdf.sort_values(f"{x_word} [{unit}]"), title="Standards", download="standards.xlsx"))
    cdf = pd.DataFrame([{"sample": c["name"], "source": c["source"], "A": round(c["A_raw"], 4), "A − blank": round(c["A"], 4),
                         f"{x_word} [{unit}]": round(c["x"], 4) if np.isfinite(c["x"]) else None, "µL": c["ul"], "diluted ×": c["dil"],
                         f"conc. [{res_unit}]": round(c["result"], 4) if np.isfinite(c["result"]) else None,
                         **({f"per g [{per_g_unit}]": round(c["per_g"], 4) if c["per_g"] is not None else None} if p.extract_ml else {}),
                         "note": c["note"]} for c in samples])
    outputs.append(O.Table(cdf, title="Every sample cuvette", download="cuvettes.xlsx"))

    params = pd.DataFrame([{"parameter": k, "value": float(f"{v:.6g}")} for k, v in curve.params.items()]
                          + ([{"parameter": "R²", "value": round(curve.r2, 6)}, {"parameter": "residual SD", "value": float(f"{curve.sy:.6g}")}] if fitted else []))
    notes = ([] if key == CUSTOM else [("Method", m["name"])]) + [("Wavelength (nm)", wl_txt + (f" − {p.ref_wl:g}" if p.ref_wl else "")), ("Curve", curve.equation),
             ("Blank", f"mean of {len(blanks)} = {blank:.4f}" if blank else "not subtracted"), ("Standard unit", unit),
             ("Sample volume of the standards (µL)", v_nom),
             ("Concentration", ("amount from curve / µL pipetted" if amount_mode else "curve(A − blank) × standard µL / sample µL") + " × dilution")]
    if p.extract_ml:
        notes.append(("Per g tissue", f"concentration × {fmt(p.extract_ml)} mL extract / mg tissue"))
    sheets = {"Results": rdf, "Cuvettes": cdf, "Curve": params}
    if stds:
        sheets["Standards"] = sdf
    book = write_workbook(ctx.out("assay_results.xlsx"), sheets, notes)
    outputs.insert(0, O.File(book, label="Results workbook (.xlsx)", description="results, standards, every cuvette, settings", primary=True))
    return outputs
