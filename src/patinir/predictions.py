"""A model's prediction along one locus for several versions of its sequence (the genome's own
and variants of it: AlphaGenome's tracks), as a store the viewer opens: a group a version, the
first the reference, one window around the gene. The store says where each variant's sequence
differs, and that thin bands suit it when the variants are many."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from . import store as stores


def write(
    out: str | Path,
    *,
    genome: str,
    gene: dict,
    groups: list[dict],
    values: np.ndarray,
    start: int,
    unit: str,
    step: int = 10,
    reach: int = 100_000,
    variants: list[dict] | None = None,
    draw: str | None = None,
    source: dict | None = None,
) -> Path:
    """``values``: groups x bases, a value a base in the genome's order from ``start`` (0-based),
    covering the gene's start (``gene``: ``id``, ``symbol``, ``chrom``, ``tss``, ``strand``) by
    ``reach`` and half a step to both sides. Kept as the mean of every ``step`` bases. ``variants``:
    per group that is one, ``{"id": <the group's>, "chrom", "edits": [[position, base, new base]]}``.
    ``draw``: ``"rows"`` or ``"band"``, how the viewer draws it unless someone chooses."""
    values = np.asarray(values)
    if values.ndim != 2 or values.shape[0] != len(groups):
        raise ValueError(f"values are {values.shape}, expected {len(groups)} groups x bases")
    tss, strand, half = int(gene["tss"]), int(gene["strand"]), step // 2
    first = tss + strand * np.arange(-reach, reach + 1, step) - half - start
    if first.min() < 0 or first.max() + step > values.shape[1]:
        raise ValueError("the values do not cover the gene's start by the reach asked")
    summed = np.concatenate([np.zeros((len(groups), 1)), np.cumsum(values, axis=1, dtype=np.float64)], axis=1)
    kept = ((summed[:, first + step] - summed[:, first]) / step).astype(np.float32)
    where = {"id": gene["id"], "symbol": gene["symbol"], "chrom": gene["chrom"], "start": tss - reach,
             "end": tss + reach, "tss": tss, "strand": strand}
    about = {**(source or {}), "kept": f"the mean of every {step} bases"}
    if variants:
        about["variants"] = variants
    if draw:
        about["draw"] = draw
    return stores.write(out, [(where, kept)], n_windows=1, genome=genome, groups=groups, step=step,
                        window=(-reach, reach), unit=unit, source=about)
