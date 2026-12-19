"""A model's accessibility as rates per bin, cell type and position along an axis (the answer
of Instantomics' differential accessibility task: ``rates.parquet``), as stores the viewer
opens: one a cell type. A cell type predicted at several positions of the axis becomes a track
along that axis (a trend over a continuous band); one without an axis a track of one row.

``rates.parquet`` has a row per cell type, axis position and bin: ``cell_type``, ``coordinate``
(0 to 1, empty without an axis), ``region``, ``chrom``, ``start`` (the bin's), ``rate`` (expected
insertions in the bin per 10,000 fragments of a cell). The windows are those of the BED the
model was given (chrom, start, end, name, score, strand): a gene's start each, modelled with a
flank to both sides.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from . import store as stores

#: the model's unit, made the viewer's: per 100 bp and 100 cells, at 10,000 fragments a cell
UNIT = "insertions per 100 cells per 100 bp, at 10,000 fragments a cell"


def _slug(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-") or "x"


def read_starts(bed: str | Path) -> dict[str, dict]:
    """The windows' genes: name -> chrom, tss, strand (a BED of transcription starts)."""
    out = {}
    for line in Path(bed).read_text().splitlines():
        c = line.split("\t")
        if len(c) < 4 or line.startswith(("#", "track", "browser")):
            continue
        out[c[3]] = {"chrom": c[0], "tss": int(c[1]), "strand": -1 if len(c) > 5 and c[5] == "-" else 1}
    return out


def convert(
    rates: str | Path,
    bed: str | Path,
    out: str | Path,
    genome: str,
    *,
    axis: dict | None = None,
    labels: dict[str, str] | None = None,
    source: dict | None = None,
    progress=None,
) -> dict[str, Path]:
    """Write ``<out>/<cell type>.zarr.zip`` for each cell type of ``rates``; returns them by
    cell type. ``axis`` names the axis of the types that have one
    (``{"label": "Zonation", "low": "portal", "high": "central"}``); ``labels`` gives a cell
    type the name it is shown under."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    starts = read_starts(bed)
    table = pq.read_table(rates, columns=["cell_type", "coordinate", "region", "chrom", "start", "rate"])
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    made = {}
    for cell_type in pc.unique(table["cell_type"]).to_pylist():
        part = table.filter(pc.equal(table["cell_type"], cell_type))
        coordinate = part["coordinate"].to_numpy(zero_copy_only=False).astype(np.float64)
        along = not np.isnan(coordinate).all()
        coords = np.unique(coordinate[~np.isnan(coordinate)]) if along else np.array([np.nan])
        if along and len(coords) < 2:
            along = False
        region = part["region"].to_numpy(zero_copy_only=False)
        start = part["start"].to_numpy(zero_copy_only=False).astype(np.int64)
        rate = part["rate"].to_numpy(zero_copy_only=False).astype(np.float32)
        step = None
        windows, window = [], None
        for name in dict.fromkeys(region.tolist()):
            gene = starts.get(name)
            if gene is None:
                raise ValueError(f"the region {name!r} is not a window of {bed}")
            rows = region == name
            s, r, c = start[rows], rate[rows], coordinate[rows]
            bins = np.unique(s)
            step = step or int(np.diff(bins).min())
            # a bin is drawn at its middle; counted from the gene's start, in its direction
            rel = (bins + step // 2 + (gene["strand"] == -1) - gene["tss"]) * gene["strand"]
            order = np.argsort(rel)
            rel = rel[order]
            if not np.all(np.diff(rel) == step):
                raise ValueError(f"{name}: its bins are not every {step} bases")
            if window is None:
                window = (int(rel[0]), int(rel[-1]))
            elif (int(rel[0]), int(rel[-1])) != window:
                raise ValueError(f"{name}: its window ({rel[0]:,} to {rel[-1]:,} from the start) is not "
                                 f"the others' ({window[0]:,} to {window[1]:,})")
            values = np.zeros((len(coords), len(bins)), np.float32)
            at = np.searchsorted(bins, s)
            for gi, coord in enumerate(coords):
                keep = np.isnan(c) if np.isnan(coord) else c == coord
                values[gi, at[keep]] = r[keep]
            # the model's rate is per bin and 10,000 fragments: per 100 bp and 100 cells
            values = values[:, order] * (100.0 / step) * 100.0
            where = {"id": name, "symbol": name, "chrom": gene["chrom"], "tss": gene["tss"],
                     "strand": gene["strand"], "start": gene["tss"] + min(window) * 1,
                     "end": gene["tss"] + max(window)}
            windows.append((where, values))
            if progress:
                progress(cell_type, name)
        label = (labels or {}).get(cell_type, cell_type)
        if along:
            low, high = (axis or {}).get("low", "0"), (axis or {}).get("high", "1")
            groups = [{"id": f"{c:.3g}", "position": float(c),
                       "label": low if i == 0 else high if i == len(coords) - 1 else f"{c:.2g}"}
                      for i, c in enumerate(coords)]
        else:
            groups = [{"id": "all", "label": label}]
        path = out / f"{_slug(cell_type)}.zarr.zip"
        stores.write(path, windows, n_windows=len(windows), genome=genome, groups=groups, step=step,
                     window=window, unit=UNIT, source={**(source or {}), "cell_type": cell_type},
                     axis={"label": (axis or {}).get("label", "Axis"), "low": groups[0]["label"],
                           "high": groups[-1]["label"]} if along else None)
        made[cell_type] = path
    return made
