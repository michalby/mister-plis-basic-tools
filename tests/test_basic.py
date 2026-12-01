"""The basic tools end to end, on synthetic data with known answers; inside MISTER PLIS (pages, Polish); and the
toolkit boundary."""

import ast
import importlib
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
