"""Signal extents for scripts that choose the windows of a figure."""

from __future__ import annotations

import numpy as np


def peak_extent(edges, signal, target, *, threshold: float, max_gap: float = 0) -> tuple[float, float]:
    """Extend a half-open target to the signal runs touching it, in the units of edges.

    edges has one more entry than there are bins. signal is a vector, or a
    groups × bins array on a common scale. A bin is active if any finite
    value exceeds threshold. Join active runs separated by at most max_gap
    before intersecting them with the target. Always retain the full target,
    even for flat or missing profiles. The caller chooses the assay, cutoff,
    margins and any boundaries between nearby targets.
    """
    x = np.asarray(edges, dtype=float)
    y = np.asarray(signal, dtype=float)
    left, right = map(float, target)
    if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all() or not (np.diff(x) > 0).all():
        raise ValueError("edges must be finite and strictly increasing")
    if y.ndim not in (1, 2) or y.shape[-1] != len(x) - 1:
        raise ValueError("expected one value per bin in each profile")
    if not np.isfinite([left, right, threshold, max_gap]).all() or right <= left or max_gap < 0:
        raise ValueError("expected a nonempty target, finite threshold and nonnegative gap")
    y = np.atleast_2d(y)
    active = np.flatnonzero((np.isfinite(y) & (y > threshold)).any(axis=0))
    if not active.size:
        return left, right
    breaks = np.flatnonzero(x[active[1:]] - x[active[:-1] + 1] > max_gap)
    starts = x[active[np.r_[0, breaks + 1]]]
    ends = x[active[np.r_[breaks, len(active) - 1]] + 1]
    overlap = (ends > left) & (starts < right)
    if not overlap.any():
        return left, right
    return min(left, float(starts[overlap][0])), max(right, float(ends[overlap][-1]))
