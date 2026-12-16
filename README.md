# MISTER PLIS — basic tools

The tools every lab gets with [MISTER PLIS](https://github.com/michalby/mister-plis): a *tool source* the
server loads by itself (its `bundled-tools.toml`). A lab's own tools live in a repository of its own.

| Tool | What it does |
|---|---|
| **Solution & dilution** (`molarity`) | how much to weigh or measure for a solution — molar, % w/v, % v/v, % w/w, v:v parts, mg/mL — or how to dilute a stock (C₁·V₁ = C₂·V₂); lists the 20 reagents of the lab's inventory used last, and the lab's own compounds, for everyone; prints labels. The inventory's "Make a solution" button opens it. |
| **Plate assay** (`plate-assay`) | a 96-well plate read with a standard curve: mark blank, standard and sample wells, fit the curve (linear, through zero, quadratic, 4PL), get concentrations with replicates and dilutions. Reads Multiskan and other plate-reader exports (xlsx, csv, txt). |
| **Colorimetric assay** (`colorimetric-assay`) | any colorimetric assay read in cuvettes with a standard curve: pick a method (Bradford, Bio-Rad DC, Lowry, BCA, Folin–Ciocalteu phenolics, one the lab saved, or your own) and it sets the wavelength, unit, curve and standard series; spectrophotometer tables (Shimadzu) or full spectra, a reference wavelength, residuals, dilutions, per gram of tissue, a saved line instead of standards. |
| **Assay reagents** (`assay-reagents`) | how much of each reagent and standard to prepare for a colorimetric assay in cuvettes: volumes for the number of samples, recipes (volume parts or a solid to weigh), the standard series straight from the stock or as a serial dilution, names to type into the spectrophotometer. A method set up here can be saved for the whole lab; it then appears in Colorimetric assay too. |

## Files

| Path | What it is |
|---|---|
| `mister-plis-tools.toml` | this source's manifest: name `basic`, which toolkit API it needs, its requirements and translations |
| `*.py` | one tool each; `_*.py` are helpers shared by the tools |
| `_curves.py` | the standard curves (linear, through zero, quadratic, 4PL): fit, inverse, residuals, LOD/LOQ; a flat curve is refused |
| `_plate.py` | Plate assay's work: reading plate-reader exports, the form and the calculation — another source can make a preset of it |
| `_units.py` | every unit table: the calculators', the standard curves' and the plate's |
| `_spectra.py` | reading spectra and Shimadzu photometric tables (decimal commas too), naming replicates, windows, plots |
| `locale/pl.py` | the tools' texts in Polish |
| `requirements.txt` | packages the tools need beyond MISTER PLIS's own |
| `tests/` | end-to-end tests on synthetic data with known answers, the pages in both languages, the toolkit boundary |

Tools import only `mister_plis.toolkit` (the API MISTER PLIS promises tools); helpers are imported relatively. A
tool's `id` never changes: links to old results and the data it saves use it. A tool source can only import its
own helpers, so another source that builds on one of these (e.g. a lab's own preset of Plate assay, on `_plate.py`)
keeps a byte-identical copy and a test that it stays so.

## Tests

With MISTER PLIS installed (or its checkout on `PYTHONPATH`) and this source's requirements:

```bash
python -m venv .venv && .venv/bin/pip install "mister-plis @ git+https://github.com/michalby/mister-plis@stable" -r requirements.txt pytest httpx
.venv/bin/python -m pytest tests
```

Or with a MISTER PLIS checkout next to this one and its own environment:
`PYTHONPATH=../mister-plis ../mister-plis/.venv/bin/python -m pytest tests`.

## Licence

GNU General Public License v3.0 or later — see [LICENSE](LICENSE).
