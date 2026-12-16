"""The basic tools end to end, on synthetic data with known answers; inside MISTER PLIS (pages, Polish); and the
toolkit boundary."""

import ast
import html
import importlib
import json
import re
from pathlib import Path

import numpy as np
import pytest

from mister_plis import toolkit
from mister_plis.jobs import JobManager, UploadStore
from mister_plis.registry import registry
from conftest import FOLDER, HERE

IDS = {"molarity", "plate-assay", "colorimetric-assay", "assay-reagents"}


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("data")
    uploads = UploadStore(root / "uploads")
    jobs = JobManager(root, uploads, max_workers=2)
    registry.load([FOLDER])
    assert not registry.broken, registry.broken[0].error

    def upload(*paths: Path) -> list[str]:
        ids = []
        for path in paths:
            with Path(path).open("rb") as f:
                ids.append(uploads.save(Path(path).name, f).id)
        return ids

    def suggest(tool_id, table, ids, params=None):
        return registry.get(tool_id).suggesters[table]([uploads.get(i) for i in ids], params or {})

    def run(tool_id, params, timeout=120):
        job = jobs.submit(registry.get(tool_id), params)
        jobs.wait(job, timeout)
        assert job.done.is_set(), f"{tool_id} timed out"
        return job

    return upload, suggest, run


def ok(job):
    assert job.status == "done", f"{job.error}\n{job.traceback}"
    return job


def table(job, title):
    t = next(o for o in job.outputs if o["kind"] == "table" and o["title"].startswith(title))
    return [dict(zip(t["columns"], r)) for r in t["rows"]]


def metric(job, label):
    return next(o for o in job.outputs if o["kind"] == "metric" and o["label"].startswith(label))


def test_the_source_loads_its_four_tools():
    registry.load([FOLDER])
    assert set(registry.tools) == IDS and not registry.broken
    assert [c for c, _ in registry.by_category()] == ["Calculators", "Assays"]


# ---------------------------------------------------------------- solutions
def test_solution_and_dilution(env):
    _, _, run = env
    job = ok(run("molarity", {"compound": "nacl", "conc": "150", "conc__unit": "mM", "volume": "1", "volume__unit": "L"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("8.766", "g")
    job = ok(run("molarity", {"compound": "custom", "mw": "100", "conc": "1", "conc__unit": "M", "volume": "10", "volume__unit": "mL", "purity": "50"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("2", "g")  # 1 g pure at 50 % purity
    job = ok(run("molarity", {"compound": "sucrose", "kind": "wv", "percent": "10", "volume": "200", "volume__unit": "mL"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("20", "g")
    job = ok(run("molarity", {"mode": "dilute", "solve": "v1", "c1": 1, "c2": 10, "v2": 50}))
    assert job.outputs


# (from the lab tools' tests, where molarity was until the basic tools reached the lab server)
def test_molarity(env):
    _, _, run = env
    job = ok(run("molarity", {"compound": "nacl", "conc": "150", "conc__unit": "mM", "volume": "1", "volume__unit": "L"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("8.766", "g")
    assert metric(job, "Percentage")["value"] == "0.8766"
    job = ok(run("molarity", {"compound": "custom", "mw": "100", "conc": "1", "conc__unit": "M", "volume": "10", "volume__unit": "mL", "purity": "50"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("2", "g")  # 1 g pure at 50 % purity
    assert metric(job, "Percentage")["value"] == "10"


def test_solution_by_percent_ratio_and_density(env):
    _, _, run = env
    # % w/v both ways: 10 % in 200 mL = 20 g; 5 g makes 50 mL
    job = ok(run("molarity", {"compound": "sucrose", "kind": "wv", "percent": "10", "volume": "200", "volume__unit": "mL"}))
    assert (metric(job, "Weigh out")["value"], metric(job, "Weigh out")["unit"]) == ("20", "g")
    assert metric(job, "Molar concentration")["value"] == "292.1"
    job = ok(run("molarity", {"compound": "sucrose", "kind": "wv", "percent": "10", "find": "total", "reagent_mass": "5", "reagent_mass__unit": "g"}))
    assert (job.outputs[0]["label"], job.outputs[0]["value"], job.outputs[0]["unit"]) == ("Final volume", "50", "mL")
    # % v/v from 96 % ethanol: 70 % in 100 mL = 72.92 mL
    job = ok(run("molarity", {"compound": "custom", "new_name": "Ethanol", "kind": "vv", "percent": "70", "volume": "100", "purity": "96"}))
    assert (metric(job, "Measure")["value"], metric(job, "Measure")["unit"]) == ("72.92", "mL")
    # % w/w: 20 % in 50 g = 10 g + 40 g solvent; 10 g makes 50 g
    job = ok(run("molarity", {"compound": "sucrose", "kind": "ww", "percent": "20", "total_mass": "50", "total_mass__unit": "g"}))
    assert metric(job, "Weigh out")["value"] == "10" and metric(job, "Solvent to add")["value"] == "40"
    job = ok(run("molarity", {"compound": "sucrose", "kind": "ww", "percent": "20", "find": "total", "reagent_mass": "10"}))
    assert (job.outputs[0]["value"], job.outputs[0]["unit"]) == ("50", "g")
    # v:v 1 : 4 → 10 mL + 40 mL in 50 mL
    job = ok(run("molarity", {"compound": "custom", "kind": "ratio", "parts_reagent": "1", "parts_diluent": "4", "volume": "50"}))
    assert metric(job, "Measure")["value"] == "10" and metric(job, "Diluent to add")["value"] == "40"
    # 1 M HCl from 37 % (w/w), 1.19 g/mL: 8.281 mL per 100 mL
    job = ok(run("molarity", {"compound": "custom", "new_name": "HCl", "mw": "36.46", "conc": "1", "conc__unit": "M", "volume": "100",
                              "purity": "37", "density": "1.19"}))
    assert (metric(job, "or pipette")["value"], metric(job, "or pipette")["unit"]) == ("8.281", "mL")
    # glycerol I have 5 mL of: a volume needs the density
    bad = run("molarity", {"compound": "glycerol", "conc": "1", "conc__unit": "M", "find": "total", "reagent_mass": "5", "reagent_mass__unit": "mL"})
    assert bad.status == "failed" and "density" in bad.error and not bad.traceback
    job = ok(run("molarity", {"compound": "glycerol", "conc": "1", "conc__unit": "M", "find": "total", "reagent_mass": "5",
                              "reagent_mass__unit": "mL", "density": "1.26"}))
    assert job.outputs[0]["value"] == "68.41"
    bad = run("molarity", {"compound": "nacl", "kind": "vv", "percent": "150", "volume": "100"})
    assert bad.status == "failed" and "100 %" in bad.error


def test_stock_solution(env):
    _, _, run = env
    dil = {"mode": "dilute", "compound": "custom"}
    job = ok(run("molarity", {**dil, "solve": "v1", "c1": "1", "c1__unit": "M", "c2": "10", "c2__unit": "mM", "v2": "50", "v2__unit": "mL"}))
    assert (job.outputs[0]["value"], job.outputs[0]["unit"]) == ("500", "µL")
    assert (metric(job, "Diluent")["value"], metric(job, "Diluent")["unit"]) == ("49.5", "mL")
    bad = run("molarity", {**dil, "solve": "v1", "c1": "1", "c1__unit": "M", "c2": "10", "c2__unit": "mg/mL", "v2": "50"})
    assert bad.status == "failed" and "molar mass" in bad.error and not bad.traceback
    bad = run("molarity", {**dil, "solve": "v1", "c1": "1", "c1__unit": "M", "c2": "10", "c2__unit": "×", "v2": "50"})
    assert bad.status == "failed" and "compatible" in bad.error and not bad.traceback
    # with a molar mass, a molar stock can be diluted to a mg/mL target: 10 mg/mL NaCl = 171.1 mM → 8.556 mL of 1 M in 50 mL
    job = ok(run("molarity", {"mode": "dilute", "compound": "nacl", "solve": "v1", "c1": "1", "c1__unit": "M", "c2": "10",
                              "c2__unit": "mg/mL", "v2": "50", "v2__unit": "mL"}))
    assert (job.outputs[0]["value"], job.outputs[0]["unit"]) == ("8.556", "mL")
    assert metric(job, "Final molar concentration")["value"] == "171.1"
    # percentages and × stay as they are
    job = ok(run("molarity", {**dil, "solve": "v1", "c1": "96", "c1__unit": "% (v/v)", "c2": "70", "c2__unit": "% (v/v)", "v2": "100", "v2__unit": "mL"}))
    assert job.outputs[0]["value"] == "72.92"
    job = ok(run("molarity", {**dil, "solve": "c2", "c1": "10", "c1__unit": "×", "v1": "5", "v1__unit": "mL", "v2": "50", "v2__unit": "mL"}))
    assert (job.outputs[0]["value"], job.outputs[0]["unit"]) == ("1", "×")


def test_a_zero_concentration_gives_a_valid_result(env):
    """NaN results (nothing to weigh) must still give a valid, JSON-serialisable result."""
    import json

    _, _, run = env
    job = ok(run("molarity", {"compound": "nacl", "conc": "0", "volume": "1", "volume__unit": "L"}))
    json.dumps(job.to_dict(), allow_nan=False)


def test_settings_summary_uses_the_chosen_unit():
    from mister_plis.report import describe_settings

    registry.load([FOLDER])
    molarity = importlib.import_module("basic_tools.molarity")

    s = dict(describe_settings(molarity.tool, {"compound": "nacl", "conc": 1, "conc__unit": "M", "volume": 2, "volume__unit": "L"}))
    assert s["Concentration"] == "1 M" and s["Final volume"] == "2 L"
    assert "Stock volume V₁" not in s  # the dilution's inputs are hidden in the other mode


# ---------------------------------------------------------------- a 96-well plate
def _plate_csv(path, grid):
    lines = ["," + ",".join(map(str, range(1, 13)))]
    lines += [r + "," + ",".join(f"{grid.get(f'{r}{c}', 0.04):.6f}" for c in range(1, 13)) for r in "ABCDEFGH"]
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def test_plate_assay(env, tmp_path):
    upload, suggest, run = env
    f = lambda c: 0.05 + 0.0006 * c - 1.2e-7 * c**2  # noqa: E731
    grid, layout = {}, {}
    for i, c in enumerate([0, 125, 250, 500, 750, 1000, 1500, 2000]):
        for col in (1, 2):
            grid[f"{'ABCDEFGH'[i]}{col}"] = f(c)
            layout[f"{'ABCDEFGH'[i]}{col}"] = {"role": "standard", "value": c}
    for r in "AB":
        grid[f"{r}3"] = 0.05
        layout[f"{r}3"] = {"role": "blank"}
    for j, (name, c) in enumerate((("WT", 800), ("mut", 1300))):
        for r in "ABC":
            grid[f"{r}{5 + j}"] = f(c / 4)
            layout[f"{r}{5 + j}"] = {"role": "sample", "name": name, "dilution": 4}
    (uid,) = upload(_plate_csv(tmp_path / "plate.csv", grid))
    assert suggest("plate-assay", "layout", [uid])["values"]["A1"] == pytest.approx(0.05)
    job = ok(run("plate-assay", {"plate": [uid], "layout": layout, "unit": "µg/mL", "model": "quadratic", "subtract_blank": True, "target_ug": 20}))
    res = {r["Sample"]: r for r in table(job, "Concentration")}
    assert float(res["WT"]["Concentration [µg/mL]"]) == pytest.approx(800, rel=0.001)
    assert float(res["mut"]["Concentration [µg/mL]"]) == pytest.approx(1300, rel=0.001)
    assert float(res["WT"]["µL for 20 µg"]) == pytest.approx(25, rel=0.01)
    # every sample brought to the most dilute one's concentration (0.8 µg/µL): 20 µg in 25 µL each
    job = ok(run("plate-assay", {"plate": [uid], "layout": layout, "unit": "µg/mL", "model": "quadratic", "subtract_blank": True,
                                 "target_ug": 20, "equalise": "lowest", "decimals": 2}))
    res = {r["Sample"]: r for r in table(job, "Concentration")}
    assert float(metric(job, "Final concentration")["raw"]) == pytest.approx(0.8, rel=0.001)
    assert float(res["mut"]["+ buffer [µL]"]) == pytest.approx(25 - 20 / 1.3, abs=0.01)
    assert float(res["WT"]["+ buffer [µL]"]) == 0 and float(res["mut"]["= volume [µL]"]) == pytest.approx(25)
    fixed = ok(run("plate-assay", {"plate": [uid], "layout": layout, "unit": "µg/mL", "model": "quadratic", "subtract_blank": True,
                                   "target_ug": 20, "equalise": "fixed", "pre_conc": 1}))
    assert any(o["kind"] == "alert" and "WT" in o.get("html", "") for o in fixed.outputs)  # 0.8 µg/µL can't reach 1
    for model in ("linear", "linear0", "4pl"):
        ok(run("plate-assay", {"plate": [uid], "layout": layout, "model": model}))
    bad = run("plate-assay", {"plate": [uid], "layout": {"A1": {"role": "sample", "name": "x"}}})
    assert bad.status == "failed" and not bad.traceback


def test_plate_readers_exports(tmp_path):
    """The Multiskan export layout (title rows, grid with row letters, extra sheets); a text export with decimal commas."""
    import pandas as pd

    registry.load([FOLDER])
    read_plate = importlib.import_module("basic_tools.plate_assay").read_plate
    grid = pd.DataFrame([["Measurement results", *[None] * 12], [None] * 13, [None, *range(1, 13)],
                         *[[r, *[0.1 * (i + 1) + 0.001 * c for c in range(12)]] for i, r in enumerate("ABCDEFGH")]])
    path = tmp_path / "plate.xlsx"
    with pd.ExcelWriter(path) as xw:
        pd.DataFrame([["General information"]]).to_excel(xw, sheet_name="General information", header=False, index=False)
        grid.to_excel(xw, sheet_name="Absorbance results", header=False, index=False)
    v = read_plate(path)
    assert len(v) == 96 and v["A1"] == pytest.approx(0.1) and v["H12"] == pytest.approx(0.811)
    lines = ["Plate 1", "\t" + "\t".join(str(c) for c in range(1, 13))]
    lines += [r + "\t" + "\t".join(f"0,{100 + c}" for c in range(12)) for r in "ABCDEFGH"]
    (tmp_path / "plate.txt").write_text("\n".join(lines), encoding="utf-8")
    v = read_plate(tmp_path / "plate.txt")
    assert len(v) == 96 and v["A1"] == pytest.approx(0.1) and v["H12"] == pytest.approx(0.111)


def _std_layout(conc=(0, 250, 500, 1000)):
    return {f"{'ABCDEFGH'[i]}1": {"role": "standard", "value": c} for i, c in enumerate(conc)}


def test_plate_assay_refuses_a_flat_curve_and_gives_lod(env, tmp_path):
    """December 2026 audit T1: standards that all read the same are a flat curve — an error, not R² = 1."""
    upload, _, run = env
    layout = {**_std_layout(), "A3": {"role": "blank"}, "A5": {"role": "sample", "name": "x"}}
    flat = {"A1": 0.2, "B1": 0.2, "C1": 0.2, "D1": 0.2, "A3": 0.05, "A5": 0.3}
    (uid,) = upload(_plate_csv(tmp_path / "flat.csv", flat))
    for model in ("linear", "linear0", "quadratic"):
        bad = run("plate-assay", {"plate": [uid], "layout": layout, "model": model})
        assert bad.status == "failed" and "flat" in bad.error and not bad.traceback, model
    good = {"A1": 0.05, "B1": 0.301, "C1": 0.549, "D1": 1.052, "A3": 0.05, "A5": 0.3}
    (uid,) = upload(_plate_csv(tmp_path / "good.csv", good))
    job = ok(run("plate-assay", {"plate": [uid], "layout": layout, "model": "linear"}))
    assert "/" in metric(job, "LOD / LOQ")["value"]
    assert job.outputs[0]["kind"] == "file" and job.outputs[0]["label"] == "Results workbook (.xlsx)"
    assert job.outputs[0]["name"].endswith("plate-assay_results.xlsx")
    assert {"fitted A", "residual"} <= set(table(job, "Standards")[0])


def test_plate_assay_empty_wells_and_nan(env, tmp_path):
    """Wells without a number (empty, "NaN", "OVER") are no reading; the error names the file."""
    upload, _, run = env
    path = tmp_path / "holes.csv"
    lines = ["," + ",".join(map(str, range(1, 13)))]
    lines += [r + "," + ",".join("NaN" if (r, c) == ("B", 1) else "" if (r, c) == ("C", 1) else "0.1" for c in range(1, 13)) for r in "ABCDEFGH"]
    path.write_text("\n".join(lines), encoding="utf-8")
    (uid,) = upload(path)
    bad = run("plate-assay", {"plate": [uid], "layout": {**_std_layout(), "A5": {"role": "sample", "name": "x"}}, "model": "linear"})
    assert bad.status == "failed" and "holes.csv" in bad.error and "B1" in bad.error and not bad.traceback
    (tmp_path / "empty.csv").write_text("", encoding="utf-8")
    (uid,) = upload(tmp_path / "empty.csv")
    bad = run("plate-assay", {"plate": [uid], "layout": _std_layout(), "model": "linear"})
    assert bad.status == "failed" and "empty.csv" in bad.error and not bad.traceback


def test_one_curve_fitter():
    """_curves.fit is the only fitter: a negligible slope is refused, not only an exact 0."""
    registry.load([FOLDER])
    curves = importlib.import_module("basic_tools._curves")
    with pytest.raises(toolkit.ToolError, match="flat"):
        curves.fit("linear", [0, 1, 2, 3], [0.2, 0.2 + 1e-12, 0.2, 0.2 - 1e-12])
    with pytest.raises(toolkit.ToolError, match="flat"):
        curves.fit("linear", [0, 1, 2, 3], [0.0, 0.0, 0.0, 0.0])
    with pytest.raises(toolkit.ToolError):
        curves.linear(1e-15, 0.1)
    with pytest.raises(toolkit.ToolError, match="number"):
        curves.fit("linear", [0, 1, 2], [0.1, float("nan"), 0.3])
    c = curves.fit("quadratic", [0, 1, 2, 3], [0.1, 0.3, 0.48, 0.65])
    assert c.r2 > 0.99 and np.isfinite(c.g(0.4)[0])
    assert importlib.import_module("basic_tools.plate_assay").read_plate is importlib.import_module("basic_tools._plate").read_plate


# ---------------------------------------------------------------- cuvettes
def shimadzu_csv(path, rows, wavelengths=(595.0,)):
    head = ['"x.PHO"', '"WL/nm",,' + ",".join(f"{w:.1f}" for w in wavelengths),
            '"No.","Sample Name",' + ",".join(f'"A{i + 1}"' for i in range(len(wavelengths)))]
    path.write_text("\n".join(head + [f'{i + 1},"{n}",' + ",".join(f"{a:.4f}" for a in vals) for i, (n, *vals) in enumerate(rows)]) + "\n", encoding="utf-8")
    return path


def test_colorimetric_assay(env, tmp_path):
    upload, suggest, run = env
    f = lambda c: 0.04 + 0.0009 * c  # noqa: E731  (A − blank in the cuvette)
    blank = 0.05
    rows = [("blank", blank)]
    for c in (0, 125, 250, 500, 750, 1000):
        rows += [(f"{c}", blank + f(c) - 0.001), (f"{c}_2", blank + f(c) + 0.001)]
    rows += [("WT_1", blank + f(400)), ("WT_2", blank + f(400)), ("mut x10", blank + f(60)), ("mut x10_2", blank + f(60)),
             ("conc", blank + f(1600)), ("conc x2", blank + f(800))]
    (fid,) = upload(shimadzu_csv(tmp_path / "assay.CSV", rows))
    table_rows = suggest("colorimetric-assay", "samples", [fid])
    by = {r["source"].split(": ", 1)[1]: r for r in table_rows}
    assert by["blank"]["role"] == "blank" and by["250_2"]["role"] == "standard" and by["250_2"]["conc"] == 250
    assert by["WT_2"]["sample"] == "WT" and by["mut x10"]["dilution"] == 10 and by["mut x10_2"]["sample"] == "mut"
    by["conc x2"]["sample"] = "conc"  # a 1× and a 2× dilution of one sample
    params = {"files": [fid], "samples": table_rows, "wl": 595, "unit": "µg/mL", "model": "linear", "target": 20}
    job = ok(run("colorimetric-assay", params))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["WT"]["Concentration [µg/mL]"]) == pytest.approx(400, rel=0.01)
    assert float(res["mut"]["Concentration [µg/mL]"]) == pytest.approx(600, rel=0.01)
    assert res["conc"]["n"] == "1 of 2" and float(res["conc"]["Concentration [µg/mL]"]) == pytest.approx(1600, rel=0.01)
    assert float(res["WT"]["µL for 20 µg"]) == pytest.approx(50, rel=0.01)
    assert float(metric(job, "R²")["raw"]) > 0.999
    assert len(table(job, "Standards")) == 12

    # half the volume of WT in the cuvette → twice the concentration; amounts per cuvette → per µL
    half = [{**r, "ul": 10} if r["sample"] == "WT" else r for r in table_rows]
    res = {r["Sample"]: r for r in table(ok(run("colorimetric-assay", {**params, "samples": half})), "Concentration in the original")}
    assert float(res["WT"]["Concentration [µg/mL]"]) == pytest.approx(800, rel=0.01)
    amount = [{**r, "conc": r["conc"] * 0.02} if r["role"] == "standard" else r for r in table_rows]  # 20 µL of each standard
    res = {r["Sample"]: r for r in table(ok(run("colorimetric-assay", {**params, "samples": amount, "unit": "µg in cuvette"})),
                                         "Concentration in the original")}
    assert float(res["WT"]["Concentration [µg/µL]"]) == pytest.approx(0.4, rel=0.01)

    # standards named by index get their concentrations from the series; per gram of tissue
    idx = [{**r, "conc": None, "sample": f"std{[0, 125, 250, 500, 750, 1000].index(r['conc']) + 1}"} if r["role"] == "standard" else r for r in table_rows]
    idx = [{**r, "tissue": 50} if r["sample"] == "WT" else r for r in idx]
    job = ok(run("colorimetric-assay", {**params, "samples": idx, "series": "0, 125, 250, 500, 750, 1000", "extract_ml": 1.5}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["WT"]["per g tissue [mg/g]"]) == pytest.approx(400 * 1.5 / 50, rel=0.01)
    bad = run("colorimetric-assay", {**params, "samples": idx, "series": "0, 125"})
    assert bad.status == "failed" and "series" in bad.error and not bad.traceback

    # a saved line instead of standards; the other curves run
    job = ok(run("colorimetric-assay", {**params, "curve_from": "manual", "slope": 0.0009, "intercept": 0.04}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["WT"]["Concentration [µg/mL]"]) == pytest.approx(400, rel=0.01)
    for model in ("quadratic", "linear0", "4pl"):
        run_ = run("colorimetric-assay", {**params, "model": model})
        assert run_.status == "done" or "4PL" in run_.error


def test_colorimetric_assay_several_wavelengths_and_spectra(env, tmp_path):
    upload, suggest, run = env
    rows = [("0", 0.10, 0.01), ("100", 0.30, 0.01), ("200", 0.50, 0.01), ("x", 0.42, 0.02)]
    (fid,) = upload(shimadzu_csv(tmp_path / "phenolics.CSV", rows, wavelengths=(765.0, 850.0)))
    table_rows = suggest("colorimetric-assay", "samples", [fid])
    assert table_rows[0]["A"] == "765: 0.100 · 850: 0.010"
    job = ok(run("colorimetric-assay", {"files": [fid], "samples": table_rows, "wl": 765, "unit": "mg/L", "ref_wl": 850}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["x"]["Concentration [mg/L]"]) == pytest.approx(155, rel=0.01)  # (0.42 − 0.02 − 0.09) / 0.002
    bad = run("colorimetric-assay", {"files": [fid], "samples": table_rows})  # two wavelengths, none chosen
    assert bad.status == "failed" and "765" in bad.error and not bad.traceback
    # a full spectrum per cuvette
    x = np.arange(800, 399, -1.0)
    files = []
    for name, a in (("blank", 0.0), ("0", 0.05), ("50", 0.30), ("100", 0.55), ("leaf_1", 0.43)):
        path = tmp_path / f"{name}.CSV"
        path.write_text('"s.SPC"\n"WL/nm","Abs"\n' + "\n".join(f"{w:.2f},{a * np.exp(-((w - 595) / 80) ** 2):.5f}" for w in x), encoding="utf-8")
        files.append(path)
    ids = upload(*files)
    table_rows = suggest("colorimetric-assay", "samples", ids)
    job = ok(run("colorimetric-assay", {"files": ids, "samples": table_rows, "wl": 595, "model": "linear", "unit": "µg/mL"}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["leaf"]["Concentration [µg/mL]"]) == pytest.approx(76, rel=0.01)


def test_colorimetric_assay_decimal_commas_empty_cells_and_flat(env, tmp_path):
    """A Shimadzu table saved with ";" and decimal commas reads; an empty cell is an error naming the cuvette; a flat
    standard curve is refused (December 2026 audit T1, T3)."""
    upload, suggest, run = env
    rows = [("blank", "0,05"), ("0", "0,09"), ("100", "0,18"), ("200", "0,27"), ("x", "0,15"), ("hole", "")]
    text = "\n".join(['"x.PHO"', '"WL/nm";;595,0', '"No.";"Sample Name";"A1"'] + [f'{i + 1};"{n}";{a}' for i, (n, a) in enumerate(rows)])
    (tmp_path / "comma.csv").write_text(text, encoding="utf-8")
    (fid,) = upload(tmp_path / "comma.csv")
    table_rows = suggest("colorimetric-assay", "samples", [fid])
    by = {r["source"].split(": ", 1)[1]: r for r in table_rows}
    assert by["100"]["conc"] == 100 and by["x"]["A"] == "0.1500"
    bad = run("colorimetric-assay", {"files": [fid], "samples": table_rows, "unit": "µg/mL", "model": "linear"})
    assert bad.status == "failed" and "hole" in bad.error and not bad.traceback
    used = [{**r, "role": "ignore"} if r["source"].endswith("hole") else r for r in table_rows]
    job = ok(run("colorimetric-assay", {"files": [fid], "samples": used, "unit": "µg/mL", "model": "linear"}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["x"]["Concentration [µg/mL]"]) == pytest.approx(66.67, rel=0.01)
    assert job.outputs[0]["label"] == "Results workbook (.xlsx)" and job.outputs[0]["name"].endswith("colorimetric-assay_results.xlsx")
    (fid2,) = upload(shimadzu_csv(tmp_path / "flat.CSV", [("0", 0.2), ("100", 0.2), ("200", 0.2), ("x", 0.3)]))
    bad = run("colorimetric-assay", {"files": [fid2], "samples": suggest("colorimetric-assay", "samples", [fid2]), "unit": "µg/mL"})
    assert bad.status == "failed" and "flat" in bad.error and not bad.traceback


def test_colorimetric_blank_of_exactly_zero_is_subtracted(env, tmp_path):
    upload, suggest, run = env
    (fid,) = upload(shimadzu_csv(tmp_path / "zero.CSV", [("blank", 0.0), ("0", 0.0), ("100", 0.1), ("200", 0.2), ("x", 0.15)]))
    job = ok(run("colorimetric-assay", {"files": [fid], "samples": suggest("colorimetric-assay", "samples", [fid]), "unit": "µg/mL"}))
    assert metric(job, "Blank")["help"] == "mean of 1"


def test_assay_reagents_go_into_the_protocol_with_a_label():
    registry.load([FOLDER])
    t = registry.get("assay-reagents")
    assert t.protocol and t.labeler is not None
    p = t.parse({"method": "bradford", "n_samples": 3, "sample_reps": 2, "n_blanks": 1}, lambda _: None)
    assert t.labeler(p) == {"name": "Bradford", "detail": "19 cuvettes"}  # 3 × 2 + 6 standards × 2 + 1 blank


# ---------------------------------------------------------------- inside MISTER PLIS, in English and Polish
# ---------------------------------------------------------------- methods and reagents
def test_assay_reagents(env):
    upload, suggest, run = env
    job = ok(run("assay-reagents", {"method": "bradford", "n_samples": 10, "sample_reps": 2, "std_reps": 2, "n_blanks": 1, "extra": 10}))
    assert metric(job, "Cuvettes")["raw"] == 33  # 10 × 2 + 6 standards × 2 + 1 blank
    (dye,) = table(job, "Reagents to prepare")
    assert dye["prepare (+10 %)"] == "37 mL"  # 33 mL + 10 % = 36.3 → rounded up
    assert dye["how"] == "7.4 mL Bio-Rad dye reagent concentrate + 29.6 mL water"
    stds = {r["BSA [µg/mL]"]: r for r in table(job, "Standard series")}
    assert stds[1000]["stock [µL]"] == 50 and stds[1000]["diluent [µL]"] == 50 and stds[0]["stock [µL]"] == 0
    # serial dilution: each tube keeps 100 µL after passing a portion down
    job = ok(run("assay-reagents", {"method": "bradford", "std_prep": "serial", "bradford__series": "0, 250, 500, 1000", "std_ul": 100}))
    tubes = table(job, "Serial dilution")
    assert [t["BSA [µg/mL]"] for t in tubes] == [1000, 500, 250, 0]
    # tube 3 (250): 50 µL from tube 2 + 50 diluent; tube 2 (500): 150 total, 75 from tube 1; tube 1: 175 total, 87.5 stock (2000)
    assert (tubes[2]["add [µL]"], tubes[2]["diluent [µL]"]) == (50, 50)
    assert (tubes[1]["add [µL]"], tubes[1]["diluent [µL]"], tubes[1]["mix, then pass on [µL]"]) == (75, 75, 50)
    assert (tubes[0]["add [µL]"], tubes[0]["of"], tubes[0]["mix, then pass on [µL]"]) == (87.5, "stock", 75)
    assert tubes[3]["diluent [µL]"] == 100 and tubes[3]["add [µL]"] is None
    # changed volumes per cuvette; DC has two reagents, A′ split into A + S
    job = ok(run("assay-reagents", {"method": "dc", "dc__sample": 25, "dc__r0": 100, "dc__r1": 800, "n_samples": 4, "sample_reps": 1,
                                    "with_curve": False, "n_blanks": 0, "extra": 0}))
    a, b = table(job, "Reagents to prepare")
    assert a["× 4 cuvettes"] == "400 µL" and b["× 4 cuvettes"] == "3.2 mL"
    comps = {r["Component"]: r["Amount"] for r in table(job, "Components")}
    assert set(comps) == {"reagent A", "reagent S", "Reagent B"}
    # Folin phenolics: sodium carbonate as a solid to weigh
    job = ok(run("assay-reagents", {"method": "folin_phenolics", "n_samples": 20, "sample_reps": 1, "with_curve": False, "n_blanks": 0, "extra": 0}))
    na = {r["Reagent"]: r for r in table(job, "Reagents to prepare")}["Sodium carbonate 20 %"]
    assert na["how"] == "1.2 g Na2CO3 in water, made up to 6 mL"
    # a method typed in on the page
    job = ok(run("assay-reagents", {"method": "custom", "custom__sample": 50, "custom__reagents": "Anthrone, 1000, 2 g/L anthrone\nWater, 450",
                                    "custom__series": "0, 50, 100", "custom__stock": 1000, "n_samples": 3, "sample_reps": 1, "std_reps": 1, "n_blanks": 0, "extra": 0}))
    assert metric(job, "Cuvettes")["raw"] == 6
    assert table(job, "Reagents to prepare")[0]["how"] == "12 mg anthrone in water, made up to 6 mL"


def test_lab_methods_saved_from_the_page(env):
    upload, suggest, run = env
    reagents, cuvette = registry.get("assay-reagents"), registry.get("colorimetric-assay")
    save = reagents.input_map()["save"].action
    msg = save({"method": "bradford", "new_name": "Bradford 10 µL", "bradford__sample": "10", "bradford__r0": "500",
                "bradford__series": "0, 100, 200", "bradford__stock": "2000"})
    assert "Saved" in msg
    key = next(k for k in reagents.input_map()["method"].current() if k[0].startswith("lab_"))[0]
    assert f"{key}__r0" in reagents.input_map() and f"{key}__wl" in cuvette.input_map()
    job = ok(run("assay-reagents", {"method": key, "n_samples": 2, "sample_reps": 1, "std_reps": 1, "n_blanks": 0, "extra": 0}))
    assert table(job, "Reagents to prepare")[0]["× 5 cuvettes"] == "2.5 mL"
    with pytest.raises(Exception, match="built-in"):
        save({"method": "bradford", "new_name": registry.get("assay-reagents").input_map()["method"].current()[0][1]})
    reagents.input_map()["remove"].action({"remove_which": key})
    assert f"{key}__r0" not in reagents.input_map() and f"{key}__wl" not in cuvette.input_map()


def test_colorimetric_assay_with_a_method(env, tmp_path):
    """A built-in method sets the wavelength, unit and standard series; standards named by index take it."""
    upload, suggest, run = env
    f = lambda c: 0.04 + 0.0009 * c  # noqa: E731  (A − blank in the cuvette, BSA µg/mL)
    rows = [("blank", 0.05)] + [(f"std{i + 1}", 0.05 + f(c)) for i, c in enumerate((0, 125, 250, 500, 750, 1000))]
    rows += [("WT_1", 0.05 + f(400)), ("WT_2", 0.05 + f(400))]
    (fid,) = upload(shimadzu_csv(tmp_path / "bradford.CSV", rows))
    table_rows = suggest("colorimetric-assay", "samples", [fid])
    job = ok(run("colorimetric-assay", {"files": [fid], "samples": table_rows, "method": "bradford", "bradford__model": "linear"}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["WT"]["Concentration [µg/mL]"]) == pytest.approx(400, rel=0.01)
    assert "Bradford" in metric(job, "Wavelength")["help"]
    bad = run("colorimetric-assay", {"files": [fid], "samples": table_rows, "method": "bradford", "bradford__series": "0, 125"})
    assert bad.status == "failed" and "series" in bad.error and not bad.traceback
    gone = run("colorimetric-assay", {"files": [fid], "samples": table_rows, "method": "lab_removed_meanwhile"})
    assert gone.status == "failed" and "lab_removed_meanwhile" in gone.error


def test_assay_reagents_on_paper(client):
    """The report people print and take to the bench: volumes, the standard series, names for the spectrophotometer."""
    import pypdfium2 as pdfium

    job = client.post("/api/tools/assay-reagents/run", json={"params": {"method": "bradford", "n_samples": 3}}).json()
    assert job["status"] == "done" and job["report"]
    doc = pdfium.PdfDocument(client.get(job["report"]).content)
    t = "".join(doc[i].get_textpage().get_text_range() for i in range(len(doc)))
    for s in ("Assay reagents", "Cuvettes", "Reagents to prepare", "Standard series", "S3_2", "595 nm",
              "Dilute the BSA stock with", "Range: 125", "quadratic fit"):
        assert s in t, s
    # serial dilution: the standards are still in the names for the spectrophotometer; no stock → still says the diluent
    job = client.post("/api/tools/assay-reagents/run", json={"params": {"method": "bradford", "n_samples": 1, "std_prep": "serial"}}).json()
    names = next(o["text"] for o in job["outputs"] if o["kind"] == "text").split()
    assert names[:4] == ["blank", "0", "0", "125"] and "1000" in names
    job = client.post("/api/tools/assay-reagents/run", json={"params": {"method": "dc", "n_samples": 1, "dc__stock": None}}).json()
    assert any("Make the BSA standards in" in o.get("html", "") for o in job["outputs"])


def test_every_page_opens_in_both_languages(client, polish):
    for tid, polish_name in (("molarity", "Roztwory i rozcieńczenia"), ("plate-assay", "Oznaczenie na płytce"),
                             ("colorimetric-assay", "Oznaczenie kolorymetryczne")):
        assert client.get(f"/tool/{tid}").status_code == 200
        page = polish.get(f"/tool/{tid}").text
        assert polish_name in page, tid


def _form_texts(tool) -> set[str]:
    out = {tool.name, tool.description, tool.category, tool.submit_label or ""}

    def walk(inp):
        for attr in ("label", "help", "placeholder", "description"):
            v = getattr(inp, attr, None)
            if isinstance(v, str):
                out.add(v)
        opts = getattr(inp, "options", None)
        for opt in (opts() if callable(opts) else opts) or []:
            if isinstance(opt, (list, tuple)) and len(opt) == 2 and isinstance(opt[1], str) and inp.name != "compound":
                out.add(opt[1])
        for col in getattr(inp, "columns", None) or []:
            for k in ("label", "help"):
                if isinstance(col.get(k) if isinstance(col, dict) else None, str):
                    out.add(col[k])
            for opt in (col.get("options") if isinstance(col, dict) else None) or []:
                if isinstance(opt, (list, tuple)) and len(opt) == 2:
                    out.add(opt[1])

    for inp in tool.inputs:
        walk(inp)
    return {t for t in out if t and re.search(r"[A-Za-z]{2}", t)}


def test_every_form_text_has_polish():
    from mister_plis import i18n

    registry.load([FOLDER])
    import locale as _  # noqa: F401  (the standard library's, not ours)

    ns: dict = {}
    exec((HERE / "locale" / "pl.py").read_text(encoding="utf-8"), ns)
    ours = ns["PL"]
    missing = sorted(t for tid in IDS for t in _form_texts(registry.get(tid))
                     if t not in ours and i18n.tr(t, "pl") == t and not t.startswith(("e.g. 0", "µg", "mg", "ng", "nmol", "nM", "µM", "mM", "g/L")))
    assert not missing, missing


@pytest.mark.parametrize("path", sorted(HERE.glob("*.py")) + sorted((HERE / "locale").glob("*.py")), ids=lambda p: p.name)
def test_tools_import_only_the_toolkit(path):
    """Tools use only mister_plis.toolkit, the API MISTER PLIS promises tools; helpers are imported relatively."""
    bad = []
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            found = [(a.name, []) for a in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            found = [(node.module, [a.name for a in node.names])]
        else:
            continue
        for module, names in found:
            if module == "mister_plis" or (module.startswith("mister_plis.") and module != "mister_plis.toolkit"):
                bad.append(f"line {node.lineno}: {module}")
            unknown = [n for n in names if module == "mister_plis.toolkit" and n not in toolkit.__all__]
            if unknown:
                bad.append(f"line {node.lineno}: {unknown} are not in toolkit.__all__")
    assert not bad, bad


# ---------------------------------------------------------------- Solution & dilution inside MISTER PLIS
def _pdf_text(pdf: bytes) -> str:
    import pypdfium2 as pdfium

    doc = pdfium.PdfDocument(pdf)
    return "".join(doc[i].get_textpage().get_text_range() for i in range(len(doc)))


def test_molar_compound_list(client):
    page = client.get("/tool/molarity").text
    assert "Putrescine dihydrochloride" not in page
    r = client.post("/api/tools/molarity/action/save", json={"params": {"new_name": "Putrescine dihydrochloride", "mw": "161.07"}})
    assert r.status_code == 200 and r.json()["reload"] and "Saved" in r.json()["message"]
    assert "Putrescine dihydrochloride" in client.get("/tool/molarity").text
    job = client.post("/api/tools/molarity/run", json={"params": {"compound": "user:Putrescine dihydrochloride", "conc": "1", "conc__unit": "M",
                                                                   "volume": "10", "volume__unit": "mL"}}).json()
    assert job["status"] == "done" and job["outputs"][0]["value"] == "1.611"
    assert client.post("/api/tools/molarity/action/save", json={"params": {"new_name": "", "mw": "1"}}).status_code == 422
    r = client.post("/api/tools/molarity/action/remove", json={"params": {"remove_which": "user:Putrescine dihydrochloride"}})
    assert r.status_code == 200
    assert "Putrescine dihydrochloride" not in client.get("/tool/molarity").text


def test_the_list_is_the_inventorys_reagents_used_last(client, monkeypatch):
    """No built-in compounds: the 20 reagents used last, alphabetical; any other one from the inventory; an older
    result's reagent is still known."""
    from mister_plis.toolkit import alphabetical_key

    molarity = importlib.import_module(registry.get("molarity").run_fn.__module__)
    stock = [{"no": str(i), "name": f"Salt {chr(64 + i)}", "molar_mass": 100.0 + i, "purity": None} for i in range(1, 26)]
    stock += [{"no": "30", "name": "Agar", "molar_mass": None, "purity": None}, {"no": "31", "name": "HCl", "molar_mass": 36.46, "purity": 37.0}]
    monkeypatch.setattr(molarity, "lab_reagents", lambda: stock)
    clock = iter(range(1000))
    monkeypatch.setattr(molarity.time, "time", lambda: float(next(clock)))

    def spec(name="compound"):
        page = client.get("/tool/molarity").text
        s = json.loads(re.search(r'<script type="application/json" id="tool-spec">(.*?)</script>', page, re.S).group(1))
        return next(i for i in s["inputs"] if i.get("name") == name)

    def make(**params):
        return client.post("/api/tools/molarity/run", json={"params": {"conc": 1, "conc__unit": "M", "volume": 1, "volume__unit": "L", **params}}).json()

    assert [o[0] for o in spec()["options"]] == ["more", "custom"]  # nothing used yet
    assert len(spec("reagent")["options"]) == 27
    for i in range(25, 0, -1):
        job = make(compound="more", reagent=str(i))
        assert job["status"] == "done" and job["outputs"][0]["value"] == f"{100 + i}", job
    opts = spec()["options"]
    assert [o[0] for o in opts] == [f"reagent:{i}" for i in range(1, 21)] + ["more", "custom"]
    assert [o[1] for o in opts[:-2]] == sorted((o[1] for o in opts[:-2]), key=alphabetical_key)
    assert {"reagent:25", "nacl"} <= {o[0] for o in spec()["more"]}
    assert make(compound="reagent:25")["heading"] == "Salt Y · 1 M"
    assert "reagent:25" in [o[0] for o in spec()["options"]]  # used again: back in the list, the oldest one out
    assert "reagent:20" not in [o[0] for o in spec()["options"]]
    assert "no molar mass" in make(compound="more", reagent="30")["error"]
    assert make(compound="more", reagent="30", kind="wv", percent=1)["status"] == "done"
    assert any("37 %" in o.get("html", "") + o.get("text", "") for o in make(compound="more", reagent="31")["outputs"])
    stock[:] = [r for r in stock if r["no"] != "25"]  # disposed of: not offered, but its results still open
    assert "reagent:25" not in [o[0] for o in spec()["options"]]
    assert make(compound="reagent:25")["outputs"][0]["value"] == "125"


def test_molar_compound_list_is_utf8(client):
    """Saved compounds are a UTF-8 file, whatever the system's code page (Windows): subscripts and Greek letters too."""
    from mister_plis.toolkit import tool_data_file

    name = "Spermidyna·3HCl β-MgCl₂"
    r = client.post("/api/tools/molarity/action/save", json={"params": {"new_name": name, "mw": "254.6"}})
    assert r.status_code == 200, r.text
    path = tool_data_file("molarity", "compounds.json")
    assert json.loads(path.read_bytes().decode("utf-8"))[name] == 254.6
    assert html.escape(name, quote=False) in client.get("/tool/molarity").text
    r = client.post("/api/tools/molarity/action/remove", json={"params": {"remove_which": f"user:{name}"}})
    assert r.status_code == 200 and name not in json.loads(path.read_bytes().decode("utf-8"))


def test_calculators_on_paper(client):
    items = []
    for tid, params in [("molarity", {"compound": "nacl", "conc": 150, "volume": 500}),
                        ("molarity", {"mode": "dilute", "compound": "nacl", "solve": "v1", "c1": 1, "c2": 10, "v2": 50})]:
        j = client.post(f"/api/tools/{tid}/run", json={"params": params}).json()
        assert j["status"] == "done" and j["report"]
        items.append({"tool_id": tid, "params": params, "outputs": j["outputs"], "heading": j["tool_name"]})
    r = client.post("/api/protocol.pdf", data={"data": json.dumps({"title": "Buffers", "items": items})})
    t = _pdf_text(r.content)
    for s in ("Buffers", "1. NaCl · 150 mM", "Solution & dilution", "4.383", "2. NaCl · 10 mM", "49.5"):
        assert s in t, s


def test_protocol_headings_and_labels(client):
    dil = {"mode": "dilute", "compound": "custom"}
    j = client.post("/api/tools/molarity/run", json={"params": {**dil, "new_name": "Tris-HCl pH 8", "solve": "v1", "c1": 1, "c2": 50, "v2": 500}}).json()
    assert j["heading"] == "Tris-HCl pH 8 · 50 mM"
    assert "Tris-HCl pH 8 stock" in next(o["html"] for o in j["outputs"] if o["kind"] == "html")
    j = client.post("/api/tools/molarity/run", json={"params": {**dil, "solve": "v1", "c1": 1, "c2": 50, "v2": 500}}).json()
    assert j["heading"] == "Solution & dilution · 50 mM"
    j = client.post("/api/tools/molarity/run", json={"params": {"compound": "mgcl2", "conc": 1, "volume": 1}}).json()
    assert j["heading"] == "MgCl₂ · 1 mM"
    r = client.post("/api/tools/molarity/label", json={"params": {"compound": "mgcl2", "conc": 150, "conc__unit": "mM", "volume": 1, "volume__unit": "L"}})
    f = r.json()["fields"]
    assert f["name"] == "MgCl₂" and f["detail"] == "150 mM"
    r = client.post("/api/tools/molarity/label", json={"params": {**dil, "solve": "c2", "c1": 1, "c1__unit": "M", "v1": 1, "v1__unit": "mL", "v2": 100, "v2__unit": "mL"}})
    assert r.json()["fields"]["detail"] == "10 mM"
    specs = {t["id"]: t for t in client.get("/api/tools").json()["tools"]}
    assert specs["molarity"]["label"] and not specs["plate-assay"]["label"]
    r = client.post("/api/tools/molarity/label", json={"params": {"compound": "sucrose", "kind": "wv", "percent": 10, "volume": 100}})
    assert r.json()["fields"] == {**r.json()["fields"], "name": "Sucrose", "detail": "10 % (w/v)"}


def test_solution_and_dilution_in_polish(polish, client):
    page = polish.get("/tool/molarity").text
    assert "Roztwory i rozcieńczenia" in page and "Masa molowa" in page
    job = polish.post("/api/tools/molarity/run", json={"params": {"compound": "sucrose", "conc": 250, "volume": 100}}).json()
    labels = [o.get("label") for o in job["outputs"] if o["kind"] == "metric"]
    assert labels[0] == "Masa naważki" and "Stężenie procentowe" in labels
    assert "Sacharoza (342.3 g/mol): odważyć" in next(o["html"] for o in job["outputs"] if o["kind"] == "html")
    assert job["heading"] == "Sacharoza · 250 mM"
    bad = polish.post("/api/tools/molarity/run", json={"params": {"compound": "sucrose", "conc": "abc", "volume": 100}}).json()
    assert bad["status"] == "failed" and "Stężenie" in bad["error"] and "nie jest liczbą" in bad["error"]

    from mister_plis.toolkit import alphabetical_key

    for lang in ("en", "pl"):
        page = client.get("/tool/molarity", cookies={"lang": lang}).text
        spec = json.loads(re.search(r'<script type="application/json" id="tool-spec">(.*?)</script>', page, re.S).group(1))
        opts = next(i for i in spec["inputs"] if i.get("name") == "compound")["options"]
        names = [o[1] for o in opts[:-1]]
        assert names == sorted(names, key=alphabetical_key), lang
        assert opts[-1][0] == "custom"


def test_numbered_standards_take_the_series_in_their_numbers_order(env, tmp_path):
    """std1 … std10, listed std1, std10, std2 … (as files sort): each gets its own number's concentration."""
    upload, suggest, run = env
    series = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90]
    rows = [(f"std{i + 1}", 0.05 + 0.01 * c) for i, c in sorted(enumerate(series), key=lambda x: str(x[0] + 1))]
    rows += [("x", 0.05 + 0.01 * 85)]  # off the middle: a fit to shuffled points still passes through the mean
    (fid,) = upload(shimadzu_csv(tmp_path / "tubes.CSV", rows))
    table_rows = suggest("colorimetric-assay", "samples", [fid])
    job = ok(run("colorimetric-assay", {"files": [fid], "samples": table_rows, "series": ", ".join(map(str, series)),
                                        "unit": "µg/mL", "model": "linear", "subtract_blank": False}))
    res = {r["Sample"]: r for r in table(job, "Concentration in the original")}
    assert float(res["x"]["Concentration [µg/mL]"]) == pytest.approx(85, rel=0.01)



def test_a_spectrum_with_decimal_commas_and_spaces(env, tmp_path):
    """"400,0 0,1234" (decimal commas, a space between the columns) and a BOM: read, not as zeros or one point short."""
    read_xy = importlib.import_module(f"{FOLDER['package']}._spectra").read_xy
    for name, text in (("comma.txt", "400,0 0,1234\n401,0 0,2\n402,0 0,3\n"), ("bom.txt", "\ufeff400\t0.1234\n401\t0.2\n402\t0.3\n"),
                       ("three.csv", "400, 0.1234, 5\n401, 0.2, 5\n402, 0.3, 5\n")):
        (tmp_path / name).write_text(text, encoding="utf-8")
        x, y = read_xy(tmp_path / name)
        assert list(x) == [400, 401, 402] and list(y) == pytest.approx([0.1234, 0.2, 0.3]), name
