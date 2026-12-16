"""Solutions: how much reagent to weigh or measure for a concentration (molar, % w/v, % v/v, % w/w, v:v parts, mg/mL)
and a volume — or the volume a given amount makes — and diluting a stock (C₁·V₁ = C₂·V₂).

This one tool replaced the "Molar solution" and "Stock solution" (dilution.py) calculators."""

from __future__ import annotations

import json
import threading
import time

from mister_plis.toolkit import Tool, ToolError, alphabetical_key, fmt, lab_reagents, md_escape, tool_data_file, tool_data_json, inputs as I, outputs as O
from ._units import CONC, MASS, MOLAR, VOL_UNITS, VOLUME, best, show

# Compounds people add from the page. Stored on the server (not in git), shared by the whole lab.
USER_FILE = tool_data_file("molarity", "compounds.json", legacy="compounds.json")
_lock = threading.Lock()


def user_compounds() -> dict[str, float]:
    try:
        return {str(k): float(v) for k, v in json.loads(USER_FILE.read_text(encoding="utf-8")).items()}
    except (OSError, ValueError):
        return {}


def _write(data: dict) -> None:
    USER_FILE.parent.mkdir(parents=True, exist_ok=True)
    tmp = USER_FILE.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(sorted(data.items(), key=lambda kv: kv[0].lower())), indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(USER_FILE)


# The compounds the list had before it showed the lab's own reagents: not offered, but results made with one still open.
COMPOUNDS = {  # g/mol
    "nacl": ("NaCl", 58.44), "kcl": ("KCl", 74.55), "mgcl2_6h2o": ("MgCl₂·6H₂O", 203.30), "mgcl2": ("MgCl₂ (anhydrous)", 95.21),
    "cacl2_2h2o": ("CaCl₂·2H₂O", 147.01), "mgso4_7h2o": ("MgSO₄·7H₂O", 246.47), "kno3": ("KNO₃", 101.10), "nh4no3": ("NH₄NO₃", 80.04),
    "nahco3": ("NaHCO₃", 84.01), "na2hpo4": ("Na₂HPO₄", 141.96), "na2hpo4_12h2o": ("Na₂HPO₄·12H₂O", 358.14),
    "nah2po4_h2o": ("NaH₂PO₄·H₂O", 137.99), "kh2po4": ("KH₂PO₄", 136.09), "k2hpo4": ("K₂HPO₄", 174.18),
    "tris": ("Tris base", 121.14), "tris_hcl": ("Tris-HCl", 157.60), "hepes": ("HEPES", 238.30), "mes": ("MES monohydrate", 213.25),
    "tricine": ("Tricine", 179.17), "bis_tris": ("Bis-Tris", 209.24), "edta_na2": ("EDTA disodium dihydrate", 372.24), "egta": ("EGTA", 380.35),
    "sucrose": ("Sucrose", 342.30), "sorbitol": ("Sorbitol", 182.17), "glucose": ("D-Glucose", 180.16), "glycerol": ("Glycerol", 92.09),
    "glycine": ("Glycine", 75.07), "sds": ("SDS", 288.38), "dtt": ("DTT", 154.25), "pmsf": ("PMSF", 174.19), "imidazole": ("Imidazole", 68.08),
    "urea": ("Urea", 60.06), "guhcl": ("Guanidine HCl", 95.53), "ddm": ("n-Dodecyl-β-D-maltoside (DDM)", 510.62),
    "digitonin": ("Digitonin", 1229.31), "aminocaproic": ("6-Aminocaproic acid", 131.17), "bistris": ("BisTris-HCl", 245.70),
}


# The inventory's reagents used here, for the whole lab: number → {"name", "molar_mass", "purity", "used": time}. All are
# kept (an older result needs its reagent); the list shows the ones used last.
LISTED = 20


def _used():
    return tool_data_json("molarity", "reagents.json", default={})


def used_reagents() -> dict[str, dict]:
    data = _used().load()
    return {str(k): v for k, v in data.items() if isinstance(v, dict) and v.get("name")} if isinstance(data, dict) else {}


def reagents() -> dict[str, dict]:
    """The inventory now, by number."""
    return {r["no"]: r for r in lab_reagents()}


def find_reagent(no: str) -> dict | None:
    """As the inventory has it now, else (no longer there) as it was when last used."""
    return reagents().get(no) or used_reagents().get(no)


def remember(no: str) -> None:
    r = reagents().get(no)
    if r:
        entry = {"name": r["name"], "molar_mass": r["molar_mass"], "purity": r["purity"], "used": time.time()}
        _used().update(lambda data: {**(data if isinstance(data, dict) else {}), no: entry})


def _reagent_label(no: str, r: dict) -> str:
    mw = r.get("molar_mass")
    return r["name"] + (f"  ·  {mw:g} g/mol" if mw else "") + f"  ·  #{no}"


def compound_options():
    """The reagents used last and the compounds the lab added, in one alphabetical list; then the rest of the
    inventory, and "Other"."""
    now = reagents()
    last = sorted(((no, r) for no, r in used_reagents().items() if no in now), key=lambda x: -float(x[1].get("used") or 0))[:LISTED]
    out = [(f"reagent:{no}", _reagent_label(no, now[no])) for no, _ in last]
    out += [(f"user:{name}", f"{name}  ·  {mw:g} g/mol  ★") for name, mw in user_compounds().items()]
    return sorted(out, key=lambda o: alphabetical_key(o[1])) + ([("more", "Another reagent from the inventory…")] if now else []) \
        + [("custom", "Other — enter name and molar mass…")]


def older_compounds():
    """What an older result may have been made with: a reagent not used lately, or one of the former built-in list."""
    now = reagents()
    return [(f"reagent:{no}", _reagent_label(no, now.get(no) or r)) for no, r in used_reagents().items()] \
        + [(k, f"{name}  ·  {mw:g} g/mol") for k, (name, mw) in COMPOUNDS.items()] + [("more", "Another reagent from the inventory…")]


def reagent_options():
    return sorted([(no, _reagent_label(no, r)) for no, r in reagents().items()], key=lambda o: alphabetical_key(o[1])) \
        or [("", "— no reagents in the inventory —")]


def older_reagents():
    return [(no, _reagent_label(no, r)) for no, r in used_reagents().items()]


def reagent_no(p) -> str:
    """The number of the inventory's reagent chosen, "" for any other compound."""
    if p.compound == "more":
        return p.reagent or ""
    return p.compound[8:] if p.compound.startswith("reagent:") else ""


def saved_options():
    return sorted([(f"user:{n}", f"{n}  ·  {m:g} g/mol") for n, m in user_compounds().items()], key=lambda o: alphabetical_key(o[1])) \
        or [("", "— none saved yet —")]


def molar_mass(key: str, p) -> tuple[float | None, str]:
    if key.startswith("user:"):
        name = key[5:]
        return user_compounds().get(name), name
    no = reagent_no(p)
    if no:
        r = find_reagent(no) or {}
        return r.get("molar_mass"), r.get("name") or f"#{no}"
    if key == "custom":
        return p.mw, (p.new_name or "the compound")
    if key in COMPOUNDS:
        return COMPOUNDS[key][1], COMPOUNDS[key][0]
    return None, key


def save_compound(raw: dict) -> str:
    name = str(raw.get("new_name") or "").strip()
    try:
        mw = float(str(raw.get("mw") or "").replace(",", "."))
    except ValueError:
        mw = 0
    if not name:
        raise ToolError("Type the compound's name first.")
    if mw <= 0:
        raise ToolError("Enter a molar mass greater than zero.")
    with _lock:
        data = user_compounds()
        existed = name in data
        data[name] = mw
        _write(data)
    return f"{'Updated' if existed else 'Saved'} {name} ({mw:g} g/mol) — reloading the list…"


def remove_compound(raw: dict) -> str:
    key = str(raw.get("remove_which") or "")
    name = key[5:] if key.startswith("user:") else key
    with _lock:
        data = user_compounds()
        if name not in data:
            raise ToolError("Pick a saved compound to remove.")
        del data[name]
        _write(data)
    return f"Removed {name} — reloading…"


# ---------------------------------------------------------------- the form
MODES = [("dissolve", "Make it from the reagent (weigh or measure it)"), ("dilute", "Dilute a stock solution (C₁·V₁ = C₂·V₂)")]
KINDS = [
    ("molar", "Molar — mol/L"),
    ("wv", "% w/v — g per 100 mL"),
    ("vv", "% v/v — mL per 100 mL"),
    ("ww", "% w/w — g per 100 g of solution"),
    ("ratio", "v:v ratio — parts of reagent : parts of diluent"),
    ("mass", "Mass per volume — g/L, mg/mL…"),
]
WEIGHED = ["molar", "wv", "ww", "mass"]  # the reagent is weighed (purity is a mass fraction)
MEASURED = ["vv", "ratio"]  # the reagent is measured by volume
BY_VOLUME = ["molar", "wv", "vv", "ratio", "mass"]  # the final amount is a volume (w/w: a mass)
FIND = [("amount", "Reagent to weigh or measure — from the final volume"), ("total", "Final volume — from the reagent I have")]
DILUTE_FOR = [("v1", "Stock volume to use (V₁)"), ("c2", "Final concentration (C₂)"), ("v2", "Final volume (V₂)"), ("c1", "Stock concentration (C₁)")]

MASS_CONC = {u: f for u, f in CONC.items() if f[0] == "mass"}
AMOUNT = {**{u: ("mass", f) for u, f in MASS.items()}, **{u: ("volume", f) for u, f in VOLUME.items()}}  # g or L
# dilution: molar (mol/L), mass (g/L, % w/v = 10 g/L), v/v (a fraction) and × each convert within their family
DIL = {**{u: f for u, f in CONC.items() if f[0] in ("molar", "mass")}, "% (w/v)": ("mass", 10.0), "% (v/v)": ("vv", 0.01), "×": ("times", 1.0)}
DIL_UNITS = MOLAR + ["g/L", "mg/mL", "µg/mL", "ng/mL", "% (w/v)", "% (v/v)", "×"]
MOLES = {"mol": 1, "mmol": 1e-3, "µmol": 1e-6, "nmol": 1e-9}

# The base's inventory opens this tool from a reagent's page ("Make a solution") with
# ?compound=more&reagent=<its number>&purity=…&density=, or for a calculator without its list with
# ?compound=custom&new_name=…&mw=… (modules/inventory/calculator.py): keep those input names.
tool = Tool(
    id="molarity",  # kept from the old "Molar solution": links and the saved compounds stay
    name="Solution & dilution",
    category="Calculators",
    icon="beaker",
    description="Make a solution: molar, % w/v, % v/v, % w/w, v:v parts or mg/mL — how much to weigh or measure, or the "
                "volume it makes; or dilute a stock (C₁·V₁ = C₂·V₂).",
    tags=("molar", "mass", "weigh", "mw", "buffer", "percent", "w/v", "v/v", "w/w", "ratio", "solution",
          "c1v1", "dilution", "dilute", "stock", "pipette"),
    live=True,
    protocol=True,
    order=10,
    inputs=[
        I.Select("mode", "How", options=MODES),
        I.Select("compound", "Compound", options=compound_options, more=older_compounds, default="custom", sort=True,
                 help="The reagents used here last, from the lab's inventory. ★ = added by someone in the lab. "
                      "Pick “Other” for one that isn't in the inventory."),
        I.Select("reagent", "Reagent", options=reagent_options, more=older_reagents, sort=True, required=False,
                 show_if={"compound": "more"}, help="Once used, it is in the list above."),
        I.Text("new_name", "Name", show_if={"compound": "custom"}),
        I.Number("mw", "Molar mass", min=0, unit="g/mol", required=False, show_if={"compound": "custom"},
                 help="Needed for molar concentrations; optional otherwise."),
        I.Button("save", "Save to the compound list", action=save_compound, reload=True, show_if={"compound": "custom"},
                 help="Adds it to the dropdown for everyone in the lab."),

        # --- from the reagent
        I.Select("kind", "Concentration as", options=KINDS, show_if={"mode": "dissolve"}),
        I.Number("conc", "Concentration", default=150, min=0, units=MOLAR, default_unit="mM", required=False,
                 show_if={"mode": "dissolve", "kind": "molar"}),
        I.Number("percent", "Percentage", default=10, min=0, unit="%", required=False,
                 show_if={"mode": "dissolve", "kind": ["wv", "vv", "ww"]}),
        I.Number("mass_conc", "Mass concentration", default=1, min=0, units=list(MASS_CONC), default_unit="mg/mL", required=False,
                 show_if={"mode": "dissolve", "kind": "mass"}),
        I.Number("parts_reagent", "Parts of reagent", default=1, min=0, required=False, show_if={"mode": "dissolve", "kind": "ratio"}),
        I.Number("parts_diluent", "Parts of diluent", default=4, min=0, required=False, show_if={"mode": "dissolve", "kind": "ratio"},
                 help="1 : 4 = 1 part reagent + 4 parts diluent (5 parts in all)."),
        I.Select("find", "Calculate", options=FIND, show_if={"mode": "dissolve"}),
        I.Number("volume", "Final volume", default=500, min=0, units=VOL_UNITS, default_unit="mL", required=False,
                 show_if={"mode": "dissolve", "find": "amount", "kind": BY_VOLUME}),
        I.Number("total_mass", "Final mass of the solution", default=100, min=0, units=list(MASS), default_unit="g", required=False,
                 show_if={"mode": "dissolve", "find": "amount", "kind": "ww"}),
        I.Number("reagent_mass", "Reagent I have", default=1, min=0, units=list(MASS) + VOL_UNITS, default_unit="g", required=False,
                 show_if={"mode": "dissolve", "find": "total", "kind": WEIGHED},
                 help="As weighed. A volume (mL, µL) needs the density below."),
        I.Number("reagent_vol", "Reagent I have", default=10, min=0, units=VOL_UNITS + list(MASS), default_unit="mL", required=False,
                 show_if={"mode": "dissolve", "find": "total", "kind": MEASURED},
                 help="As measured. A mass (g, mg) needs the density below."),

        # --- dilute a stock
        I.Select("solve", "Solve for", options=DILUTE_FOR, show_if={"mode": "dilute"}),
        I.Number("c1", "Stock concentration C₁", default=1, min=0, units=DIL_UNITS, default_unit="M", required=False,
                 show_if={"mode": "dilute", "solve": ["v1", "c2", "v2"]}),
        I.Number("v1", "Stock volume V₁", default=500, min=0, units=VOL_UNITS, default_unit="µL", required=False,
                 show_if={"mode": "dilute", "solve": ["c2", "v2", "c1"]}),
        I.Number("c2", "Final concentration C₂", default=10, min=0, units=DIL_UNITS, default_unit="mM", required=False,
                 show_if={"mode": "dilute", "solve": ["v1", "v2", "c1"]}),
        I.Number("v2", "Final volume V₂", default=50, min=0, units=VOL_UNITS, default_unit="mL", required=False,
                 show_if={"mode": "dilute", "solve": ["v1", "c2", "c1"]},
                 help="Molar and mass units can be mixed (e.g. a mg/mL stock to a mM solution) when the compound has a molar mass."),

        I.Section("Purity and density", collapsed=True, show_if={"mode": "dissolve"},
                  description="For reagents that are not pure, and for liquids you measure instead of weigh."),
        I.Number("purity", "Reagent purity", default=100, min=0.1, max=100, unit="%", required=False,
                 help="Weigh (or measure) proportionally more of a less pure reagent: e.g. 37 % (w/w) HCl, 96 % ethanol. "
                      "A mass fraction for weighed reagents, a volume fraction for % v/v. Not used for v:v ratios."),
        I.Number("density", "Reagent density", min=0, unit="g/mL", required=False,
                 help="Optional. Turns a mass into a volume to pipette (e.g. glycerol 1.26, 37 % HCl 1.19, ethanol 0.79) and back."),
        I.Section("Saved compounds", collapsed=True, description="Compounds added from this page (shared by the whole lab)."),
        I.Select("remove_which", "Compound", required=False, sort=True,
                 options=saved_options),
        I.Button("remove", "Remove from the list", action=remove_compound, reload=True),
    ],
)


def _need(p, *names, zero=False):
    """The values these inputs hold — all filled in and above zero (or zero too, with ``zero=True``)."""
    m = tool.input_map()
    missing = [m[n].label for n in names if p[n] is None]
    if missing:
        raise ToolError(f"Fill in: {', '.join(missing)}.")
    for n in names:
        if p[n] < 0 or (p[n] == 0 and not zero):
            raise ToolError(f"{m[n].label} must be greater than zero.")
    return [p[n] for n in names]


def _compound(p):
    if p.compound == "more" and not p.reagent:
        raise ToolError("Pick a reagent.")
    mw, name = molar_mass(p.compound, p)
    if p.compound.startswith("user:") and mw is None:
        raise ToolError("That compound is no longer in the list — reload the page.")
    return (mw or None), name


def _amount(value, unit, want, density):
    """A reagent amount typed in grams or litres, in ``want`` ("mass" → g, "volume" → L)."""
    family, factor = AMOUNT[unit]
    x = value * factor
    if family == want:
        return x
    if not density:
        raise ToolError("Enter the reagent's density to convert between its mass and volume.")
    return x * density * 1000 if want == "mass" else x / density / 1000


def _concentration(p) -> str:
    """What is being made, as on the label: 150 mM, 10 % (w/v), 1 : 4 (v:v), 1 mg/mL."""
    if p.kind == "molar":
        return f"{fmt(p.conc)} {p.conc_unit}" if p.conc is not None else ""
    if p.kind in ("wv", "vv", "ww"):
        return f"{fmt(p.percent)} % ({p.kind[0]}/{p.kind[1]})" if p.percent is not None else ""
    if p.kind == "ratio":
        return f"{fmt(p.parts_reagent)} : {fmt(p.parts_diluent)} (v:v)" if p.parts_reagent and p.parts_diluent is not None else ""
    return f"{fmt(p.mass_conc)} {p.mass_conc_unit}" if p.mass_conc is not None else ""


# ---------------------------------------------------------------- from the reagent
def dissolve(p):
    mw, name = _compound(p)
    kind, density = p.kind, p.density or None
    basis = "volume" if kind in MEASURED else "mass"
    purity = 1.0 if kind == "ratio" else (p.purity or 100) / 100
    zero = p.find == "amount"  # 0 mM needs 0 g; but no volume can be made from it
    if kind == "molar":
        (c,) = _need(p, "conc", zero=zero)
        if not mw:
            raise ToolError("Enter the molar mass." if p.compound == "custom" else
                            "The inventory has no molar mass for this reagent. Add it there, or pick “Other” and enter it."
                            if reagent_no(p) else "Pick a compound with a molar mass.")
        per_l = c * CONC[p.conc_unit][1] * mw  # g of pure compound per L of solution
    elif kind == "mass":
        (c,) = _need(p, "mass_conc", zero=zero)
        per_l = c * CONC[p.mass_conc_unit][1]  # g/L
    elif kind == "wv":
        (pct,) = _need(p, "percent", zero=zero)
        per_l = pct * 10  # g/L
    elif kind == "vv":
        (pct,) = _need(p, "percent", zero=zero)
        if pct > 100:
            raise ToolError("A percentage v/v cannot be above 100 %.")
        per_l = pct / 100  # L per L
    elif kind == "ratio":
        (a,), (b,) = _need(p, "parts_reagent"), _need(p, "parts_diluent", zero=True)
        per_l = a / (a + b)
    else:  # ww: g per g of solution
        (pct,) = _need(p, "percent", zero=zero)
        if pct >= 100:
            raise ToolError("A percentage w/w must be below 100 %.")
        per_l = pct / 100

    if p.find == "amount":
        if kind == "ww":
            (total,) = _need(p, "total_mass")
            total *= MASS[p.total_mass_unit]  # g of solution
        else:
            (total,) = _need(p, "volume")
            total *= VOLUME[p.volume_unit]  # L
        pure = per_l * total
        reagent = pure / purity  # as weighed (g) or measured (L)
    else:
        src = "reagent_vol" if kind in MEASURED else "reagent_mass"
        (have,) = _need(p, src)
        reagent = _amount(have, p[f"{src}_unit"], basis, density)
        pure = reagent * purity
        total = pure / per_l
    return dict(kind=kind, mw=mw, name=name, basis=basis, purity=purity, density=density, total=total, pure=pure, reagent=reagent)


def run_dissolve(p):
    r = dissolve(p)
    kind, mw, name, total, pure, reagent, density = r["kind"], r["mw"], r["name"], r["total"], r["pure"], r["reagent"], r["density"]
    out = []
    find_total = p.find == "total"
    as_mass = reagent if r["basis"] == "mass" else (reagent * density * 1000 if density else None)  # g of the reagent as it is
    as_vol = reagent if r["basis"] == "volume" else (reagent / density / 1000 if density else None)  # L
    if kind == "ww" and as_mass > total:
        return [O.Alert("The reagent alone weighs more than the final solution — check its purity.", "error")]
    if kind != "ww" and as_vol is not None and as_vol > total:
        return [O.Alert("The reagent alone is more than the final volume — check the concentration, the purity and the units.", "error")]
    # 1. the answer
    if find_total:
        if kind == "ww":
            out.append(O.Metric("Final mass of the solution", *best(total, MASS), highlight=True))
        else:
            out.append(O.Metric("Final volume", *best(total, VOLUME), highlight=True))
    hint = f"at {fmt(p.purity)} % purity" if r["purity"] < 1 else name
    if r["basis"] == "mass":
        out.append(O.Metric("Weigh out", *best(as_mass, MASS), highlight=not find_total, help=hint))
        if as_vol is not None:
            out.append(O.Metric("or pipette", *best(as_vol, VOLUME), help=f"at {fmt(density)} g/mL"))
    else:
        out.append(O.Metric("Measure", *best(as_vol, VOLUME), highlight=not find_total, help=hint))
        if as_mass is not None:
            out.append(O.Metric("or weigh", *best(as_mass, MASS), help=f"at {fmt(density)} g/mL"))

    # 2. what to add it to
    if kind == "ww":
        solvent = total - as_mass
        out.append(O.Metric("Solvent to add", *best(solvent, MASS), help="weigh it: final mass − reagent"))
    elif kind == "ratio":
        out.append(O.Metric("Diluent to add", *best(total - as_vol, VOLUME), help="final volume − reagent"))

    # 3. the same solution in other units
    if kind == "ww":
        if mw:
            out.append(O.Metric("Molality", *best(pure / mw / ((total - pure) / 1000), {"mol/kg": 1, "mmol/kg": 1e-3}),
                                help="mol per kg of solvent"))
    else:
        grams = pure if r["basis"] == "mass" else (pure * density * 1000 if density else None)  # g of the compound
        if kind == "ratio":
            out.append(O.Metric("Percentage", pure / total * 100, unit="% (v/v)"))
            out.append(O.Metric("Dilution factor", f"1 : {fmt(total / pure)}", help=f"{fmt(total / pure)}× dilution"))
        if grams is not None:
            if kind != "wv":
                out.append(O.Metric("Percentage", grams / (total * 1000) * 100, unit="% (w/v)", help="grams per 100 mL"))
            if kind != "mass":
                out.append(O.Metric("Mass concentration", *best(grams / total, CONC, "mass")))
            if mw:
                if kind != "molar":
                    out.append(O.Metric("Molar concentration", *best(grams / mw / total, CONC, "molar")))
                out.append(O.Metric("Amount of substance", *best(grams / mw, MOLES)))

    # 4. the recipe
    what = md_escape(name)
    conc = _concentration(p)
    if kind == "ww":
        text = f"Weigh **{show(as_mass, MASS)}** of {what} and add **{show(total - as_mass, MASS)}** of solvent → " \
               f"**{show(total, MASS)}** at **{conc}**."
    elif kind == "ratio":
        text = f"Mix **{show(as_vol, VOLUME)}** of {what} with **{show(total - as_vol, VOLUME)}** of diluent → " \
               f"**{show(total, VOLUME)}** at **{conc}**."
    elif r["basis"] == "volume":
        text = f"Measure **{show(as_vol, VOLUME)}** of {what} and fill up to **{show(total, VOLUME)}** → **{conc}**."
    elif mw:
        text = f"Dissolve **{show(as_mass, MASS)}** of {what} ({fmt(mw)} g/mol) and fill up to **{show(total, VOLUME)}** → **{conc}**."
    else:
        text = f"Dissolve **{show(as_mass, MASS)}** of {what} and fill up to **{show(total, VOLUME)}** → **{conc}**."
    out.append(O.Markdown(text))

    known = (find_reagent(reagent_no(p)) or {}).get("purity") if reagent_no(p) and kind != "ratio" else None
    if known and abs(known - (p.purity or 100)) > 1e-9:
        out.append(O.Alert(f"The inventory gives this reagent's purity as {fmt(known)} %, the calculation uses {fmt(p.purity or 100)} %.", "warning"))
    if kind == "vv":
        out.append(O.Alert("Volumes of liquids do not add up exactly (e.g. ethanol and water shrink when mixed): fill up to the final "
                           "volume rather than adding a calculated volume of water.", "info"))
    if as_vol is not None and 0 < as_vol < 0.5e-6:
        out.append(O.Alert(f"{show(as_vol, VOLUME)} is hard to pipette accurately. Make a larger volume or start from a stock.", "warning"))
    return out


# ---------------------------------------------------------------- dilute a stock
def _dil_show(value, family, like):
    """A concentration in the family's base unit, shown like the unit the person used (%, × as they are, else scaled)."""
    if like in ("% (w/v)", "% (v/v)", "×"):
        return value / DIL[like][1], like
    return best(value, {u: f for u, f in CONC.items() if u != "µg/µL"}, family)


def _convert(value, have, want, mw):
    if have == want:
        return value
    if {have, want} == {"molar", "mass"}:
        if not mw:
            raise ToolError("To mix molar and mass units, pick a compound with a molar mass (or enter one under “Other”).")
        return value * mw if want == "mass" else value / mw
    raise ToolError("Concentrations must use compatible units (molar with molar, mass/volume with mass/volume).")


def dilute(p):
    """C₁, V₁, C₂, V₂ (C in the family of the stock's unit, one value computed), that family and its display unit."""
    needed = {"v1": ["c1", "c2", "v2"], "c2": ["c1", "v1", "v2"], "v2": ["c1", "v1", "c2"], "c1": ["v1", "c2", "v2"]}[p.solve]
    _need(p, *needed)
    mw, _ = _compound(p)
    like = p.c1_unit if p.solve != "c1" else p.c2_unit  # the given concentration the answer is shown like
    family = DIL[like][0]
    c1 = _convert(p.c1 * DIL[p.c1_unit][1], DIL[p.c1_unit][0], family, mw) if "c1" in needed else None
    c2 = _convert(p.c2 * DIL[p.c2_unit][1], DIL[p.c2_unit][0], family, mw) if "c2" in needed else None
    v1 = p.v1 * VOLUME[p.v1_unit] if "v1" in needed else None
    v2 = p.v2 * VOLUME[p.v2_unit] if "v2" in needed else None
    if p.solve == "v1":
        v1 = c2 * v2 / c1
    elif p.solve == "v2":
        v2 = c1 * v1 / c2
    elif p.solve == "c2":
        c2 = c1 * v1 / v2
    else:
        c1 = c2 * v2 / v1
    return c1, v1, c2, v2, family, mw


def _dil_text(p, which, value, family):
    """C₁ or C₂ as text, in the unit the person typed it in (or, computed, like the other one)."""
    unit = p[f"{which}_unit"] if p.solve != which else (p.c1_unit if which == "c2" else p.c2_unit)
    if DIL[unit][0] != family:  # typed in another family (mM stock, mg/mL target): show it as typed
        return f"{fmt(p[which])} {unit}"
    v, u = _dil_show(value, family, unit)
    return f"{fmt(v)} {u}"


def run_dilute(p):
    c1, v1, c2, v2, family, mw = dilute(p)
    _, name = _compound(p)
    out = []
    if p.solve in ("v1", "v2"):
        out.append(O.Metric(dict(DILUTE_FOR)[p.solve], *best(v1 if p.solve == "v1" else v2, VOLUME), highlight=True))
    else:
        val = c2 if p.solve == "c2" else c1
        like = p.c1_unit if p.solve == "c2" else p.c2_unit
        out.append(O.Metric(dict(DILUTE_FOR)[p.solve], *_dil_show(val, family, like), highlight=True))
    if v1 > v2:
        out.append(O.Alert("The stock volume is larger than the final volume — the stock is less concentrated than the target.", "error"))
        return out
    diluent = v2 - v1
    factor = c1 / c2
    out += [
        O.Metric("Diluent to add", *best(diluent, VOLUME), help="V₂ − V₁"),
        O.Metric("Dilution factor", f"1 : {fmt(factor)}", help=f"{fmt(factor)}× dilution"),
    ]
    typed = DIL[p.c2_unit if p.solve != "c2" else p.c1_unit][0]  # how the final concentration is shown
    if mw and typed in ("molar", "mass"):  # …and the same in the other family
        other = "mass" if typed == "molar" else "molar"
        out.append(O.Metric("Final concentration by mass" if other == "mass" else "Final molar concentration",
                            *best(_convert(c2, family, other, mw), CONC, other)))
    label = "" if name == "the compound" else f" {md_escape(name)}"
    out.append(O.Markdown(
        f"**Recipe:** take **{show(v1, VOLUME)}** of the {_dil_text(p, 'c1', c1, family)}{label} stock and add "
        f"**{show(diluent, VOLUME)}** of diluent → **{show(v2, VOLUME)}** at **{_dil_text(p, 'c2', c2, family)}**."))
    if v1 < 0.5e-6:
        out.append(O.Alert(f"{show(v1, VOLUME)} is hard to pipette accurately. Consider an intermediate dilution.", "warning"))
    return out


@tool.runner
def run(p, ctx):
    out = run_dilute(p) if p.mode == "dilute" else run_dissolve(p)
    if reagent_no(p):
        remember(reagent_no(p))
    return out


@tool.label
def label(p):
    _, name = molar_mass(p.compound, p)
    name = COMPOUNDS[p.compound][0].split(" (")[0] if p.compound in COMPOUNDS else name  # "MgCl₂ (anhydrous)" → "MgCl₂"
    name = "" if name == "the compound" else name
    if p.mode == "dilute":
        c1, v1, c2, v2, family, mw = dilute(p)
        return {"name": name, "detail": _dil_text(p, "c2", c2, family)}
    return {"name": name, "detail": _concentration(p)}
