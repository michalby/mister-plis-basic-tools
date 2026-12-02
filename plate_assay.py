"""Concentrations from a 96-well plate read with a standard curve: blank, standards, samples with replicates. Any
assay with a standard curve (absorbance or fluorescence): Bradford, BCA, Lowry/DC, … The work is done in _plate.py."""

from __future__ import annotations

from mister_plis.toolkit import Tool
from ._plate import GENERIC, plate_inputs, read_plate, run_plate, suggest_values  # noqa: F401 (read_plate: the tests use it from here)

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
    inputs=plate_inputs(GENERIC),
)


@tool.suggest("layout")
def suggest(files, params):
    return suggest_values(files)


@tool.runner
def run(p, ctx):
    return run_plate(p, ctx, GENERIC)
