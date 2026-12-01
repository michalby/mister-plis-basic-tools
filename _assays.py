"""Colorimetric methods shared by "Assay reagents" and "Colorimetric assay": volumes, reagent recipes, standards.

A method is a plain dict (built-in ones below, lab ones saved from the page in data/assays.json)::

    {"name": "Bradford", "wavelength": 595, "sample_ul": 20, "standard": "BSA", "unit": "µg/mL",
     "series": [0, 125, ...], "stock": 2000, "model": "linear", "diluent": "water",
     "reagents": [{"name": "Bradford dye (1×)", "ul": 1000, "recipe": "1 dye concentrate + 4 water", "note": ""}],
     "steps": ["Pipette {sample} of standard or sample", ...], "notes": "...", "range": "..."}

``recipe`` is either volume parts ("1 dye concentrate + 4 water", "50 reagent A + 1 reagent B") or a solid
dissolved in water ("20 % w/v Na2CO3", "5 g/L gallic acid"). In ``steps`` {sample} and {r0}, {r1}… become
the volumes chosen on the page.
"""

from __future__ import annotations

import json
import math
import re
import threading

from mister_plis.toolkit import ToolError, fmt, tool_data_file

from ._standards import AMOUNT_UNITS, CONC_UNITS, MODELS, UNIT_OPTIONS, num, parse_series  # noqa: F401 (the tools import them from here)

BUILTIN: dict[str, dict] = {
    "bradford": {
        "name": "Bradford — 1 mL cuvette (Bio-Rad / Quick Start)",
        "wavelength": 595, "sample_ul": 20, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 125, 250, 500, 750, 1000], "stock": 2000, "model": "quadratic", "diluent": "the sample buffer (or water)",
        "range": "125–1000 µg/mL (BSA)",
        "reagents": [{"name": "Bradford dye reagent (1×)", "ul": 1000, "recipe": "1 Bio-Rad dye reagent concentrate + 4 water",
                      "note": "filter (Whatman #1) or spin; keeps ~2 weeks at RT. Quick Start 1× dye is ready to use."}],
        "steps": ["Pipette {sample} of each standard, sample and blank (buffer) into a tube or plastic cuvette.",
                  "Add {r0} of 1× dye reagent and mix by inverting / pipetting (no foam).",
                  "Incubate at room temperature for at least 5 min (read within 1 h).",
                  "Read at 595 nm in plastic cuvettes — the dye stains quartz and glass."],
        "notes": "The Bradford response is curved: a quadratic fit is usually better than a line above ~500 µg/mL.",
    },
    "bradford_micro": {
        "name": "Bradford microassay — 1 mL cuvette (Bio-Rad concentrate)",
        "wavelength": 595, "sample_ul": 800, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 2.5, 5, 10, 15, 20], "stock": 100, "model": "linear", "diluent": "the sample buffer (or water)",
        "range": "~1–20 µg/mL (BSA) — for dilute samples",
        "reagents": [{"name": "Bio-Rad dye reagent concentrate", "ul": 200, "recipe": "", "note": "used undiluted"}],
        "steps": ["Pipette {sample} of each standard, sample (diluted in buffer) and blank into a tube or plastic cuvette.",
                  "Add {r0} of dye reagent concentrate and mix well.",
                  "Incubate at room temperature for at least 5 min (read within 1 h).",
                  "Read at 595 nm in plastic cuvettes."],
        "notes": "For dilute samples: the sample makes up 80 % of the cuvette. Use a 100 µg/mL BSA working stock for the standards.",
    },
    "dc": {
        "name": "Bio-Rad DC (modified Lowry) — microfuge tube, 1 mL cuvette",
        "wavelength": 750, "sample_ul": 25, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 200, 400, 600, 800, 1000, 1500], "stock": 2000, "model": "linear", "diluent": "the sample buffer",
        "range": "200–1500 µg/mL (BSA)",
        "reagents": [{"name": "Reagent A′ (A + S)", "ul": 125, "recipe": "50 reagent A + 1 reagent S",
                      "note": "20 µL S per mL A — S is only needed when samples contain detergent, otherwise use A alone. A′ keeps 1 week."},
                     {"name": "Reagent B", "ul": 1000, "recipe": "", "note": "ready to use"}],
        "steps": ["Pipette {sample} of each standard, sample and blank (buffer) into clean 1.5 mL tubes.",
                  "Add {r0} of reagent A′ and vortex.",
                  "Add {r1} of reagent B and vortex immediately.",
                  "Wait 15 min at room temperature (colour stable for ~1 h).",
                  "Read at 750 nm."],
        "notes": "DC is a detergent-compatible Lowry: alkaline copper tartrate (A) + Folin reagent (B). Make the standards in the sample buffer.",
    },
    "dc_tube": {
        "name": "Bio-Rad DC (modified Lowry) — test tube, 5 mL",
        "wavelength": 750, "sample_ul": 100, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 200, 400, 600, 800, 1000, 1500], "stock": 2000, "model": "linear", "diluent": "the sample buffer",
        "range": "200–1500 µg/mL (BSA)",
        "reagents": [{"name": "Reagent A′ (A + S)", "ul": 500, "recipe": "50 reagent A + 1 reagent S",
                      "note": "20 µL S per mL A — S is only needed when samples contain detergent, otherwise use A alone. A′ keeps 1 week."},
                     {"name": "Reagent B", "ul": 4000, "recipe": "", "note": "ready to use"}],
        "steps": ["Pipette {sample} of each standard, sample and blank (buffer) into clean test tubes.",
                  "Add {r0} of reagent A′ and vortex.",
                  "Add {r1} of reagent B and vortex immediately.",
                  "Wait 15 min at room temperature (colour stable for ~1 h).",
                  "Read at 750 nm."],
        "notes": "The standard Bio-Rad DC protocol (4.6 mL per tube).",
    },
    "lowry": {
        "name": "Lowry (classic, Folin–Ciocalteu)",
        "wavelength": 750, "sample_ul": 200, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 50, 100, 200, 300, 400, 500], "stock": 1000, "model": "linear", "diluent": "the sample buffer (or water)",
        "range": "~25–500 µg/mL (5–100 µg per tube)",
        "reagents": [{"name": "Reagent C (alkaline copper)", "ul": 1000,
                      "recipe": "50 solution A (2 % Na2CO3 in 0.1 M NaOH) + 1 solution B (0.5 % CuSO4·5H2O in 1 % Na/K tartrate)",
                      "note": "mix fresh on the day"},
                     {"name": "Folin–Ciocalteu reagent (1 N)", "ul": 100, "recipe": "1 Folin–Ciocalteu reagent (2 N) + 1 water",
                      "note": "dilute fresh"}],
        "steps": ["Pipette {sample} of each standard, sample and blank into test tubes.",
                  "Add {r0} of reagent C, mix and leave 10 min at room temperature.",
                  "Add {r1} of 1 N Folin reagent while vortexing (mix immediately).",
                  "Leave 30 min at room temperature in the dark.",
                  "Read at 750 nm (500 nm for concentrated samples)."],
        "notes": "Lowry et al. (1951). Many buffer components (Tris, detergents, reducing agents, K⁺) interfere — make the standards in the same buffer.",
    },
    "bca": {
        "name": "BCA (Pierce) — 1 mL cuvette",
        "wavelength": 562, "sample_ul": 50, "standard": "BSA", "unit": "µg/mL",
        "series": [0, 125, 250, 500, 750, 1000, 1500, 2000], "stock": 2000, "model": "linear", "diluent": "the sample buffer",
        "range": "20–2000 µg/mL (BSA)",
        "reagents": [{"name": "BCA working reagent", "ul": 1000, "recipe": "50 BCA reagent A + 1 BCA reagent B",
                      "note": "green when mixed; keeps several days at RT"}],
        "steps": ["Pipette {sample} of each standard, sample and blank into tubes.",
                  "Add {r0} of working reagent and mix.",
                  "Incubate 30 min at 37 °C (or 2 h at RT), cool to room temperature.",
                  "Read at 562 nm within 10 min."],
        "notes": "The Pierce test-tube protocol (sample : working reagent = 1 : 20) scaled to a 1 mL cuvette. Reducing agents and chelators interfere.",
    },
    "folin_phenolics": {
        "name": "Total phenolics (Folin–Ciocalteu, gallic acid)",
        "wavelength": 765, "sample_ul": 20, "standard": "gallic acid (GAE)", "unit": "mg/L",
        "series": [0, 50, 100, 150, 250, 500], "stock": 5000, "model": "linear", "diluent": "the extraction solvent (or water)",
        "range": "50–500 mg/L gallic acid",
        "reagents": [{"name": "Water", "ul": 1580, "recipe": "", "note": "distilled"},
                     {"name": "Folin–Ciocalteu reagent", "ul": 100, "recipe": "", "note": "undiluted (2 N)"},
                     {"name": "Sodium carbonate 20 %", "ul": 300, "recipe": "20 % w/v Na2CO3",
                      "note": "anhydrous; dissolve in hot water, cool, filter after a day"}],
        "steps": ["Pipette {sample} of each standard, extract and blank (solvent) into tubes or cuvettes.",
                  "Add {r0} of water and {r1} of Folin–Ciocalteu reagent, mix.",
                  "After 30 s – 8 min add {r2} of 20 % Na2CO3 and mix.",
                  "Leave 2 h at room temperature (or 30 min at 40 °C).",
                  "Read at 765 nm against the blank."],
        "notes": "Waterhouse micro-method. Gallic acid stock 5 g/L: 0.5 g in 10 mL ethanol, made up to 100 mL with water (keeps 2 weeks at 4 °C). "
                 "Results are gallic acid equivalents (GAE).",
    },
}

CUSTOM = "custom"
CUSTOM_DEFAULT = {
    "name": "Other / new method", "wavelength": None, "sample_ul": 20, "standard": "standard", "unit": "µg/mL",
    "series": [], "stock": None, "model": "linear", "diluent": "water", "range": "", "reagents": [], "steps": [], "notes": "",
}

# ---------------------------------------------------------------- lab methods (saved from the page)
USER_FILE = tool_data_file("assay-reagents", "assays.json", legacy="assays.json")
_lock = threading.Lock()
_listeners: list = []


def on_change(fn) -> None:
    """``fn()`` runs after a lab method is saved or removed (tools rebuild their per-method inputs)."""
    _listeners.append(fn)


def lab_methods() -> dict[str, dict]:
    try:
        data = json.loads(USER_FILE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return {k: {**CUSTOM_DEFAULT, **v} for k, v in data.items() if isinstance(v, dict) and k.startswith("lab_")}


def all_methods() -> dict[str, dict]:
    """Built-in, then lab methods, then "Other" (typed in on the page)."""
    return {**BUILTIN, **lab_methods(), CUSTOM: CUSTOM_DEFAULT}


def method_options():
    return [(k, m["name"] + ("  ★" if k.startswith("lab_") else "")) for k, m in all_methods().items()]


def _slug(name: str) -> str:
    return "lab_" + (re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_") or "method")[:40]


def check_name(name) -> str:
    name = str(name or "").strip()
    if not name:
        raise ToolError("Type a name for the method first.")
    if any(m["name"].lower() == name.lower() for m in (*BUILTIN.values(), CUSTOM_DEFAULT)):
        raise ToolError("A built-in method already has that name — choose another.")
    return name


def save_lab_method(method: dict) -> str:
    name = check_name(method.get("name"))
    key = _slug(name)
    with _lock:
        try:
            data = json.loads(USER_FILE.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            data = {}
        existed = key in data
        data[key] = {**method, "name": name}
        _write(data)
    _changed()
    return f"{'Updated' if existed else 'Saved'} “{name}” for the whole lab — reloading…"


def remove_lab_method(key: str) -> str:
    with _lock:
        try:
            data = json.loads(USER_FILE.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            data = {}
        if key not in data:
            raise ToolError("Pick a saved method to remove.")
        name = data.pop(key).get("name", key)
        _write(data)
    _changed()
    return f"Removed “{name}” — reloading…"


def _write(data: dict) -> None:
    USER_FILE.parent.mkdir(parents=True, exist_ok=True)
    tmp = USER_FILE.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(USER_FILE)


def _changed() -> None:
    for fn in _listeners:
        fn()


# ---------------------------------------------------------------- parsing what people type
_NUM = r"\d+(?:[.,]\d+)?"


def series_text(values) -> str:
    return "; ".join(f"{v:g}" for v in values or [])


def parse_recipe(recipe: str) -> tuple[str, list]:
    """("parts", [(1.0, "dye concentrate"), (4.0, "water")]) · ("solid", [(grams per mL, "Na2CO3")]) · ("", [])."""
    text = str(recipe or "").strip()
    if not text:
        return "", []
    m = re.match(rf"^({_NUM})\s*%\s*(?:\(?\s*w\s*/\s*v\s*\)?)?\s+(.+)$", text, re.I)
    if m:
        return "solid", [(num(m.group(1)) / 100, m.group(2).strip())]
    m = re.match(rf"^({_NUM})\s*(g|mg)\s*/\s*(l|ml)\s+(.+)$", text, re.I)
    if m:
        g_per_ml = num(m.group(1)) * (1e-3 if m.group(2).lower() == "mg" else 1) / (1000 if m.group(3).lower() == "l" else 1)
        return "solid", [(g_per_ml, m.group(4).strip())]
    parts = []
    for chunk in re.split(r"\s+\+\s+", text):
        m = re.match(rf"^({_NUM})\s*(?:parts?|vol(?:umes?)?\.?|×|x)?\s+(.+)$", chunk.strip(), re.I)
        if not m:
            return "", []  # free text — shown as is
        parts.append((num(m.group(1)), m.group(2).strip()))
    return ("parts", parts) if len(parts) > 1 else ("", [])


def parse_reagent_lines(text: str) -> list[dict]:
    """One reagent per line: "name, µL per cuvette[, recipe]" (also tab or ; separated)."""
    out = []
    for n, line in enumerate(str(text or "").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        sep = "\t" if "\t" in line else ";" if ";" in line else ","
        cells = [c.strip() for c in line.split(sep)]
        if sep == "," and len(cells) > 3:  # commas inside the recipe
            cells = cells[:2] + [", ".join(cells[2:])]
        if len(cells) < 2:
            raise ToolError(f"Reagents, line {n}: write “name, µL per cuvette”, e.g. “Bradford dye, 1000”.")
        try:
            ul = num(re.sub(r"\s*µ?u?l\s*$", "", cells[1], flags=re.I))
        except ValueError:
            raise ToolError(f"Reagents, line {n}: “{cells[1]}” is not a volume in µL.") from None
        out.append({"name": cells[0], "ul": ul, "recipe": cells[2] if len(cells) > 2 else "", "note": ""})
    return out


def reagent_lines(reagents: list[dict]) -> str:
    return "\n".join(", ".join([r["name"], f"{r['ul']:g}"] + ([r["recipe"]] if r.get("recipe") else [])) for r in reagents)


def serial_dilution(series, stock: float, each: float) -> list[dict]:
    """Top standard from the stock, every lower one from a portion of the tube before it; each tube keeps ``each`` µL.

    Worked out from the lowest standard up: a tube must hold ``each`` plus what is passed on to the next.
    Zero (or negative) concentrations are diluent only. Returns the tubes from the most concentrated down."""
    conc = sorted({float(c) for c in series if c > 0}, reverse=True)
    tubes, carry = [], 0.0  # carry: µL the next (lower) tube takes from this one
    for i in range(len(conc) - 1, -1, -1):
        total = each + carry
        source = conc[i - 1] if i else stock
        take = total * conc[i] / source
        tubes.append({"conc": conc[i], "from": "stock" if i == 0 else conc[i - 1], "transfer": take, "diluent": total - take,
                      "total": total, "pass_on": carry})
        carry = take
    tubes.reverse()
    if any(c <= 0 for c in series):
        tubes.append({"conc": 0.0, "from": None, "transfer": 0.0, "diluent": each, "total": each, "pass_on": 0.0})
    return tubes


# ---------------------------------------------------------------- numbers for people
def nice_up(ul: float) -> float:
    """Round a volume (µL) up to something easy to measure."""
    if ul <= 0:
        return 0.0
    for limit, step in ((200, 10), (1000, 50), (5000, 250), (20000, 500), (100000, 1000), (math.inf, 5000)):
        if ul <= limit:
            return math.ceil(ul / step - 1e-9) * step
    return ul  # pragma: no cover


def vol(ul: float) -> str:
    """µL → '850 µL' or '12.5 mL'."""
    return f"{fmt(ul / 1000)} mL" if abs(ul) >= 1000 else f"{fmt(ul)} µL"


def mass(g: float) -> str:
    return f"{fmt(g)} g" if g >= 1 else f"{fmt(g * 1000)} mg"
