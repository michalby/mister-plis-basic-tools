# MISTER PLIS — basic tools

The tools every lab gets with [MISTER PLIS](https://github.com/michalby/MISTER_PLIS): a *tool source* the
server loads by itself (its `bundled-tools.toml`). A lab's own tools live in a repository of its own.

| Tool | What it does |
|---|---|
| **Solution & dilution** (`molarity`) | how much to weigh or measure for a solution — molar, % w/v, % v/v, % w/w, v:v parts, mg/mL — or how to dilute a stock (C₁·V₁ = C₂·V₂); the lab's own compounds are kept for everyone; prints labels. The inventory's "Make a solution" button opens it. |
| **Plate assay** (`plate-assay`) | a 96-well plate read with a standard curve: mark blank, standard and sample wells, fit the curve (linear, through zero, quadratic, 4PL), get concentrations with replicates and dilutions. Reads Multiskan and other plate-reader exports (xlsx, csv, txt). |
| **Colorimetric assay** (`colorimetric-assay`) | any colorimetric assay read in cuvettes with a standard curve: spectrophotometer tables (Shimadzu) or full spectra, a reference wavelength, residuals, dilutions, per gram of tissue, a saved line instead of standards. |

## Files

| Path | What it is |
|---|---|
| `mister-plis-tools.toml` | this source's manifest: name `basic`, which toolkit API it needs, its requirements and translations |
| `*.py` | one tool each; `_*.py` are helpers shared by the tools |
| `locale/pl.py` | the tools' texts in Polish |
| `requirements.txt` | packages the tools need beyond MISTER PLIS's own |
| `tests/` | end-to-end tests on synthetic data with known answers, the pages in both languages, the toolkit boundary |

Tools import only `mister_plis.toolkit` (the API MISTER PLIS promises tools); helpers are imported relatively. A
tool's `id` never changes: links to old results and the data it saves use it.

## Tests

With MISTER PLIS installed (or its checkout on `PYTHONPATH`) and this source's requirements:

```bash
python -m venv .venv && .venv/bin/pip install "mister-plis @ git+https://github.com/michalby/MISTER_PLIS@stable" -r requirements.txt pytest httpx
.venv/bin/python -m pytest tests
```

## Licence

GNU General Public License v3.0 or later — see [LICENSE](LICENSE).
