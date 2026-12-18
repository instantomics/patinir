"""From a ChromatinHD model's output to an accessibility store.

ChromatinHD keeps what a *diff* model says per position as a folder (``RegionPositional``): one
small zarr store a gene under ``probs/``, with links to the folders of its regions and its
clustering. ``convert`` reads that folder as it is (ChromatinHD itself is not needed) and writes
one file the viewer opens.
"""

from __future__ import annotations

import csv
import pickle
from pathlib import Path

import numpy as np
import zarr

from . import store
from .genes import Annotation

UNIT = "insertions per 100 cells per 100 bp"


def convert(
    regionpositional: str | Path,
    out: str | Path,
    *,
    genome: str,
    annotation: Annotation | None = None,
    labels: dict[str, str] | None = None,
    positions: dict[str, float] | None = None,
    axis: dict | None = None,
    progress=None,
) -> Path:
    """Write the store ``out`` from a ``RegionPositional`` folder (a model's ``scoring/
    regionpositional``). ``annotation`` gives the genes their names (without it they keep their
    ids), ``labels`` the groups theirs (``{"KO_PBS": "Lhx2 KO + PBS"}``). Groups that are steps
    along an axis get ``positions`` (``{"Hep_PV": 0, "Hep_Mid": 0.5, "Hep_CV": 1}``) and ``axis``
    its name and ends (``{"label": "Lobule position", "low": "portal", "high": "central"}``). Genes the model was not
    scored for are left out. Values are kept as ChromatinHD draws them: the chance of an insertion
    at a position, per 100 cells and 100 bp (not its logarithm, which the folder holds)."""
    import pandas as pd  # the clustering's table is a pandas pickle

    folder = Path(regionpositional)
    with open(folder / "regions" / "coordinates.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(folder / "regions" / "window.pkl", "rb") as handle:
        window = tuple(int(x) for x in pickle.load(handle))
    clusters = pd.read_pickle(folder / "clustering" / "var.pkl")
    groups = [
        {"id": str(c), "label": (labels or {}).get(str(c), str(clusters.loc[c].get("label", c))),
         **({"cells": int(clusters.loc[c, "n_cells"])} if "n_cells" in clusters.columns else {})}
        for c in clusters.index
    ]
    in_file = [g["id"] for g in groups]
    order = list(range(len(groups)))
    if positions:  # steps along an axis: in its order, each with where it lies
        order.sort(key=lambda i: positions[groups[i]["id"]])
        groups = [{**groups[i], "position": float(positions[groups[i]["id"]])} for i in order]
    key = "gene" if "gene" in rows[0] else next(iter(rows[0]))
    scored = [r for r in rows if (folder / "probs" / f"{r[key]}.zarr").exists()]
    step = None

    def windows():
        nonlocal step
        for n, r in enumerate(scored):
            z = zarr.open_group(folder / "probs" / f"{r[key]}.zarr", mode="r")
            name = next(k for k in z.array_keys() if k not in ("cluster", "coord"))
            if [str(c) for c in z["cluster"][:]] != in_file:
                raise ValueError(f"{r[key]}: its clusters are not the clustering's")
            coord = z["coord"][:]
            if step is None:
                step = int(coord[1] - coord[0])
            if int(coord[0]) != window[0] or int(coord[-1]) != window[1] or int(coord[1] - coord[0]) != step:
                raise ValueError(f"{r[key]}: positions {coord[0]}..{coord[-1]} do not fit the window {window}")
            gene = annotation.gene(r[key]) if annotation else None
            where = {"id": r[key], "symbol": gene["name"] if gene else r[key], "chrom": r["chrom"],
                     "start": int(float(r["start"])), "end": int(float(r["end"])), "tss": int(float(r["tss"])),
                     "strand": int(float(r["strand"]))}
            if progress:
                progress(n + 1, len(scored))
            yield where, np.exp(z[name][:]).astype(np.float32)[order]

    first = zarr.open_group(folder / "probs" / f"{scored[0][key]}.zarr", mode="r")["coord"][:2]
    return store.write(
        out, windows(), n_windows=len(scored), genome=genome, groups=groups,
        step=int(first[1] - first[0]), window=window, unit=UNIT, axis=axis,
        source={"made_by": "ChromatinHD", "from": "RegionPositional", "genes_not_scored": len(rows) - len(scored)},
    )
