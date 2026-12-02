"""How much of each reagent (and standard) to prepare for a colorimetric assay in cuvettes."""

from __future__ import annotations

import re
from collections import defaultdict

import pandas as pd

from mister_plis.toolkit import Tool, ToolError, fmt, md_escape, tn, tr, trc, inputs as I, outputs as O
from ._assays import (CONC_UNITS, CUSTOM, MODELS, all_methods, check_name, lab_methods, mass, method_options, nice_up, num,
                           on_change, parse_recipe, parse_reagent_lines, parse_series, remove_lab_method, save_lab_method, serial_dilution, series_text, vol)


def _method_inputs(key: str, m: dict) -> list:
    show = {"method": key}
    out = [I.Section("Volumes per cuvette", show_if=show,
                     description=(m.get("range") and f"Range: {m['range']}. ") + (m.get("notes") or ""))]
    out.append(I.Number(f"{key}__sample", "Sample / standard", default=m["sample_ul"], min=0.01, unit="µL", show_if=show))
    if key == CUSTOM:
        out += [
            I.TextArea(f"{key}__reagents", "Reagents", default="", rows=4, monospace=False, show_if=show,
                       help="One per line: name, µL per cuvette, recipe (optional). Recipes: volume parts — “1 dye concentrate + 4 water” — "
                            "or a solid — “20 % w/v Na2CO3”, “5 g/L gallic acid”."),
            I.Number(f"{key}__wl", "Wavelength", default=None, required=False, min=190, max=1100, unit="nm", show_if=show),
            I.Text(f"{key}__std", "Standard compound", default="", show_if=show),
            I.Select(f"{key}__unit", "Standard unit", options=list(CONC_UNITS), default="µg/mL", show_if=show),
            I.Select(f"{key}__model", "Usual standard curve", options=MODELS, show_if=show),
            I.TextArea(f"{key}__steps", "Protocol (optional)", default="", rows=3, monospace=False, show_if=show,
                       help="One step per line. {sample}, {r0}, {r1}… are replaced by the volumes above."),
        ]
    else:
        for i, r in enumerate(m["reagents"]):
            out.append(I.Number(f"{key}__r{i}", r["name"], default=r["ul"], min=0, unit="µL", show_if=show,
                                help=" · ".join(t for t in (r.get("recipe"), r.get("note")) if t)))
    std = m.get("standard") or "Standard"
    out += [
        I.Section("Standard series", show_if=show),
        I.Text(f"{key}__series", f"{std[:1].upper() + std[1:]} concentrations", default=series_text(m["series"]), show_if=show,
               placeholder="e.g. 0, 125, 250, 500, 1000",
               help=("In the standard unit" if key == CUSTOM else f"In {m['unit']}") + " — separate with commas or spaces (with semicolons, commas are decimal)."),
        I.Number(f"{key}__stock", "Stock concentration", default=m.get("stock"), required=False, min=0,
                 unit="(standard unit)" if key == CUSTOM else m["unit"], show_if=show, help=f"The {std} solution the standards are diluted from."),
    ]
    return out


def build_inputs() -> list:
    inputs = [I.Select("method", "Method", options=method_options, default="bradford",
                       help="★ = saved by someone in the lab. Pick “Other / new method” to type in your own reagents.")]
    for key, m in all_methods().items():
        inputs += _method_inputs(key, m)
    inputs += [
        I.Section("How many"),
        I.Integer("n_samples", "Samples", default=10, min=0),
        I.Integer("sample_reps", "Cuvettes per sample", default=2, min=1, help="Technical replicates (or dilutions) of each sample."),
        I.Checkbox("with_curve", "Measure a standard curve", default=True, help="Untick when you use a curve saved from an earlier run."),
        I.Integer("std_reps", "Cuvettes per standard", default=2, min=1, show_if={"with_curve": True}),
        I.Integer("n_blanks", "Blanks", default=1, min=0, help="Reagent blanks (buffer instead of sample) — e.g. to zero the spectrophotometer."),
        I.Number("extra", "Extra", default=10, min=0, max=200, unit="%", help="Added to every reagent for pipetting losses."),
        I.Select("std_prep", "Make the standards", show_if={"with_curve": True}, options=[
            ("direct", "each straight from the stock"),
            ("serial", "serial dilution — the top one from the stock, then a portion into the next tube")],
            help="Serial: fewer pipettings of concentrated stock, but an error in one tube carries into all lower ones."),
        I.Number("std_ul", "Volume of each standard to prepare", default=None, required=False, min=0, unit="µL", placeholder="auto",
                 show_if={"with_curve": True}, help="Empty = enough for its cuvettes, 1.5× over, at least 100 µL."),
        I.Section("Save as a lab method", collapsed=True,
                  description="Saves the method with the volumes and standards above under a new name, for everyone in the lab "
                              "(both in this calculator and in Colorimetric assay)."),
        I.Text("new_name", "Name"),
        I.Button("save", "Save as lab method", action=save_method, reload=True),
        I.Select("remove_which", "Saved method", required=False,
                 options=lambda: [(k, m["name"]) for k, m in lab_methods().items()] or [("", "— none saved yet —")]),
        I.Button("remove", "Remove from the list", action=lambda raw: remove_lab_method(str(raw.get("remove_which") or "")), reload=True),
    ]
    return inputs


def _raw_num(raw: dict, name: str, label: str, default=None, required=True):
    v = raw.get(name, default)
    if v in (None, ""):
        if required:
            raise ToolError(f"Fill in “{label}” first.")
        return None
    try:
        return num(str(v)) if isinstance(v, str) else float(v)
    except ValueError:
        raise ToolError(f"“{v}” ({label}) is not a number.") from None


def save_method(raw: dict) -> str:
    key = str(raw.get("method") or "")
    methods = all_methods()
    if key not in methods:
        raise ToolError("Pick a method first.")
    base = methods[key]
    check_name(raw.get("new_name"))
    out = {k: base.get(k) for k in ("wavelength", "standard", "unit", "model", "diluent", "range", "steps", "notes")}
    out["sample_ul"] = _raw_num(raw, f"{key}__sample", "Sample / standard")
    if key == CUSTOM:
        out["reagents"] = parse_reagent_lines(raw.get(f"{key}__reagents"))
        if not out["reagents"]:
            raise ToolError("Add at least one reagent (one per line: name, µL per cuvette).")
        out["wavelength"] = _raw_num(raw, f"{key}__wl", "Wavelength")
        out["standard"] = str(raw.get(f"{key}__std") or "").strip() or "standard"
        out["unit"] = raw.get(f"{key}__unit") if raw.get(f"{key}__unit") in CONC_UNITS else "µg/mL"
        out["model"] = raw.get(f"{key}__model") if raw.get(f"{key}__model") in dict(MODELS) else "linear"
        out["steps"] = [s.strip() for s in str(raw.get(f"{key}__steps") or "").splitlines() if s.strip()]
        out["notes"] = ""
    else:
        out["reagents"] = [{**r, "ul": _raw_num(raw, f"{key}__r{i}", r["name"], r["ul"])} for i, r in enumerate(base["reagents"])]
    out["series"] = parse_series(raw.get(f"{key}__series", ""))
    out["stock"] = _raw_num(raw, f"{key}__stock", "Stock concentration", required=False)
    out["based_on"] = base["name"] if key != CUSTOM else ""
    return save_lab_method({**out, "name": raw.get("new_name")})


tool = Tool(
    id="assay-reagents",
    name="Assay reagents",
    category="Assays",
    icon="beaker",
    description="Bradford, Bio-Rad DC, Lowry, BCA, Folin–Ciocalteu phenolics or your own method: set the volumes per cuvette and "
                "get how much of each reagent and standard to prepare for a number of samples.",
    tags=("bradford", "dc", "lowry", "bca", "folin", "phenolics", "reagent", "master mix", "standard curve", "cuvette", "protein"),
    live=True,
    protocol=True,
    order=20,
    inputs=build_inputs(),
)
on_change(lambda: tool.inputs.__setitem__(slice(None), build_inputs()))


@tool.label
def label(p):
    """The label of the reagents made from this result: the method, and for how many cuvettes."""
    m = all_methods().get(p.method)
    name = (m or {}).get("name", "").split(" — ")[0] if p.method != CUSTOM else ""
    try:
        n = p.n_samples * p.sample_reps + p.n_blanks + (len(parse_series(p[f"{p.method}__series"])) * p.std_reps if p.with_curve else 0)
    except (ToolError, KeyError, AttributeError, TypeError, ValueError):
        n = 0
    return {"name": name or tr("Assay reagents"), "detail": tn(n, "{n} cuvette", "{n} cuvettes") if n else ""}


def _fill(step: str, sample_ul: float, reagents: list[dict]) -> str:
    step = step.replace("{sample}", f"**{vol(sample_ul)}**")
    return re.sub(r"\{r(\d+)\}", lambda mm: f"**{vol(reagents[int(mm.group(1))]['ul'])}**" if int(mm.group(1)) < len(reagents) else mm.group(0), step)


def _serial(series, stock, each, std, unit, m) -> list:
    if max(series) > stock:
        return [O.Alert(f"{fmt(max(series))} {unit} is above the stock concentration ({fmt(stock)} {unit}).", "error")]
    tubes = serial_dilution(series, stock, each)
    rows = []
    for i, t in enumerate(tubes, 1):
        rows.append({"tube": i, f"{std} [{unit}]": t["conc"], "diluent [µL]": round(t["diluent"], 2),
                     "add [µL]": round(t["transfer"], 2) if t["from"] is not None else None,
                     "of": "stock" if t["from"] == "stock" else f"tube {i - 1} ({fmt(t['from'])})" if t["from"] is not None else "—",
                     "mix, then pass on [µL]": round(t["pass_on"], 2) if t["pass_on"] else None, "left [µL]": each})
    out = [O.Table(pd.DataFrame(rows), title=f"Serial dilution from {fmt(stock)} {unit} stock", download="standards_serial.xlsx"),
           O.Markdown(f"Put the diluent (**{md_escape(m.get('diluent') or 'the sample buffer')}**) into every tube first. Add the stock to tube 1, "
                      f"mix well, move the stated volume to tube 2, mix, and so on down — every tube ends with {vol(each)}. "
                      f"{vol(tubes[0]['transfer'])} of stock in total.")]
    small = [r for r in rows if r["add [µL]"] is not None and 0 < r["add [µL]"] < 2]
    if small:
        out.append(O.Alert(f"Less than 2 µL to pipette into tube {', '.join(str(r['tube']) for r in small)} — make a larger volume of each standard.", "warning"))
    return out


@tool.runner
def run(p, ctx):
    methods = all_methods()
    key = p.method
    if key not in methods:
        raise ToolError("That method is no longer in the list — reload the page.")
    m = methods[key]
    sample_ul = p[f"{key}__sample"]
    if key == CUSTOM:
        reagents = parse_reagent_lines(p[f"{key}__reagents"])
        if not reagents:
            return O.Alert("Type the reagents, one per line: name, µL per cuvette, recipe (optional) — e.g. “Bradford dye, 1000, 1 concentrate + 4 water”.", "info")
        unit, std, wl = p[f"{key}__unit"], p[f"{key}__std"] or "standard", p[f"{key}__wl"]
        steps = [s for s in p[f"{key}__steps"].splitlines() if s.strip()]
    else:
        reagents = [{**r, "ul": p[f"{key}__r{i}"]} for i, r in enumerate(m["reagents"])]
        unit, std, wl, steps = m["unit"], m["standard"], m["wavelength"], m["steps"]
    series = parse_series(p[f"{key}__series"]) if p.with_curve else []
    if p.with_curve and not series:
        raise ToolError("Enter the standard concentrations (or untick “Measure a standard curve”).")
    n_std = len(series) * p.std_reps
    n_smp = p.n_samples * p.sample_reps
    n = n_smp + n_std + p.n_blanks
    if n == 0:
        raise ToolError("Nothing to measure — set the number of samples, standards or blanks.")
    factor = 1 + (p.extra or 0) / 100

    # ---- reagents
    rows, parts_total = [], defaultdict(float)
    solids = defaultdict(float)
    for r in reagents:
        need = r["ul"] * n
        prep = nice_up(need * factor)
        kind, parts = parse_recipe(r.get("recipe", ""))
        if kind == "parts":
            tot = sum(a for a, _ in parts)
            how = " + ".join(f"{vol(prep * a / tot)} {trc('recipe', name)}" for a, name in parts)  # "of …": genitive in Polish
            for a, name in parts:
                parts_total[name] += prep * a / tot
        elif kind == "solid":
            g_per_ml, what = parts[0]
            how = tr("{mass} {what} in water, made up to {volume}", mass=mass(g_per_ml * prep / 1000), what=trc("recipe", what), volume=vol(prep))
            solids[what] += g_per_ml * prep / 1000
        else:
            how = r.get("recipe") or "as is"
            parts_total[r["name"]] += prep
        rows.append({"Reagent": r["name"], "per cuvette": vol(r["ul"]), f"× {n} cuvettes": vol(need),
                     f"prepare (+{fmt(p.extra or 0)} %)": vol(prep), "how": how, "note": r.get("note", "")})
    rtable = pd.DataFrame(rows)
    total_cuv = sample_ul + sum(r["ul"] for r in reagents)

    parts = [tr("{n} × {k}", n=tn(p.n_samples, "{n} sample", "{n} samples"), k=p.sample_reps)]
    if series:
        parts.append(tr("{n} × {k}", n=tn(len(series), "{n} standard", "{n} standards"), k=p.std_reps))
    if p.n_blanks:
        parts.append(tn(p.n_blanks, "{n} blank", "{n} blanks"))
    outputs = [O.Metric("Cuvettes", n, highlight=True, help=" + ".join(parts)),
               O.Metric("Volume in each cuvette", total_cuv / 1000, unit="mL", help=f"{vol(sample_ul)} sample + reagents")]
    for r in rows[:3]:
        outputs.append(O.Metric(r["Reagent"], r[f"prepare (+{fmt(p.extra or 0)} %)"], help=f"{r['per cuvette']} per cuvette"))
    outputs.append(O.Table(rtable, title="Reagents to prepare", download="reagents.xlsx"))
    shopping = [{"Component": k, "Amount": vol(v)} for k, v in parts_total.items()] + [{"Component": k, "Amount": mass(v)} for k, v in solids.items()]
    if any(parse_recipe(r.get("recipe", ""))[0] for r in reagents):
        outputs.append(O.Table(pd.DataFrame(shopping), title="Components in total", download="components.xlsx"))

    # ---- standards
    stock = p[f"{key}__stock"]
    if series:
        each = p.std_ul or max(100.0, nice_up(p.std_reps * sample_ul * 1.5))
        srows, tiny, too_high = [], [], []
        direct = series
        if p.std_prep == "serial" and stock:
            outputs += _serial(series, stock, each, std, unit, m)
            direct = []  # done (the names below still list every standard)
        for c in direct:
            if stock:
                s_ul = c / stock * each
                if c > stock:
                    too_high.append(c)
                elif 0 < s_ul < 2:
                    tiny.append(c)
                srows.append({f"{std} [{unit}]": c, "stock [µL]": round(s_ul, 2) if c <= stock else None,
                              "diluent [µL]": round(each - s_ul, 2) if c <= stock else None, "total [µL]": each})
            else:
                srows.append({f"{std} [{unit}]": c, "total [µL]": each})
        if srows:
            outputs.append(O.Table(pd.DataFrame(srows), title=f"Standard series from {fmt(stock)} {unit} stock" if stock else "Standard series",
                                   download="standards.xlsx"))
        diluent = md_escape(m.get('diluent') or 'the sample buffer')
        if stock and srows:
            outputs.append(O.Markdown(f"Dilute the {md_escape(std)} stock with **{diluent}** — "
                                      f"{vol(sum(c / stock * each for c in direct if c <= stock))} of stock in total."))
        elif srows:  # no stock given: still say what the standards are made in
            outputs.append(O.Markdown(f"Make the {md_escape(std)} standards in **{diluent}**."))
        if too_high:
            outputs.append(O.Alert(f"{', '.join(fmt(c) for c in too_high)} {unit} is above the stock concentration ({fmt(stock)} {unit}).", "error"))
        if tiny:
            outputs.append(O.Alert(f"Less than 2 µL of stock for {', '.join(fmt(c) for c in tiny)} {unit} — make a larger volume of each standard "
                                   f"or an intermediate dilution of the stock.", "warning"))

    # ---- protocol
    lines = [f"{i}. {_fill(s, sample_ul, reagents)}" for i, s in enumerate(steps, 1)]
    if wl and not any("nm" in s for s in steps):
        lines.append(f"{len(lines) + 1}. Read at **{fmt(wl)} nm**.")
    if lines:
        outputs.append(O.Markdown("**Protocol**\n\n" + "\n".join(lines)))
    about = [t for t in (m.get("range") and f"Range: {m['range']}.", m.get("notes")) if t]
    if about:  # also shown above the form, but the printout needs it too
        outputs.append(O.Markdown("**Notes**\n\n" + "\n\n".join(md_escape(t) for t in about)))
    names = (["blank"] * min(p.n_blanks, 1) + [f"{c:g}" for c in series for _ in range(p.std_reps)]
             + [f"S{i + 1}_{j + 1}" for i in range(p.n_samples) for j in range(p.sample_reps)])
    outputs.append(O.Text("\n".join(names), title="Names for the spectrophotometer (Colorimetric assay recognises them: "
                                                  "“blank”, numbers = standards, S1_1, S1_2 = replicates of S1)"))
    return outputs
