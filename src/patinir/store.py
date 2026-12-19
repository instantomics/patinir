"""An accessibility store: how open the chromatin is along the genome, per group of cells, as a
model estimates it in windows around genes (ChromatinHD's positional output).

One file, a zarr store kept as its zip (``<name>.zarr.zip``), read by parts:

- ``values``: windows x groups x positions, as the model gave them; the store's attributes say
  which window is which gene and where, which groups there are and what a value means.
- ``along/<chromosome>/<bin size>/``: the same landscape **by place in the genome**, at
  coarser and coarser zoom (bins of 200 bp, then four times wider each level), so that any
  stretch of any length is read at once. Where the windows of two genes overlap, a place
  belongs to the nearer gene's window. Nothing is averaged: a bin keeps the model's own values
  at two of its positions, the most open one (``open``, at ``open_at``) and the one where the
  groups differ most (``change``, at ``change_at``).
"""

from __future__ import annotations

import zipfile
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import zarr
from zarr.codecs import BloscCodec
from zarr.storage import ZipStore

FORMAT = 2
#: the bin sizes of the landscape along the chromosomes, finest first
LEVELS = (200, 800, 3200, 12800, 51200, 204800, 819200)
CHUNK = 8192


class AccessibilityStore:
    """An accessibility store, open for reading."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._store = ZipStore(self.path, mode="r")
        self._group = zarr.open_group(self._store, mode="r")
        about = dict(self._group.attrs)["patinir"]
        if about.get("kind") != "accessibility":
            raise ValueError(f"{self.path.name} is not an accessibility store")
        self.about = {k: v for k, v in about.items() if k != "regions"}
        self.genome: str = about["genome"]
        self.groups: list[dict] = about["groups"]
        self.step: int = about["step"]
        self.window: tuple[int, int] = tuple(about["window"])
        self.unit: str = about.get("unit", "")
        #: when the groups are steps along an axis (each with a ``position``): its ``label`` and
        #: the names of its ``low`` and ``high`` ends
        self.axis: dict | None = about.get("axis")
        self.regions: dict[str, list] = about["regions"]
        self._values = self._group["values"]
        self._owners: dict[str, list[tuple[int, int, int]]] = {}
        self._by_id = {g: i for i, g in enumerate(self.regions["id"])}
        self._by_symbol = {s.lower(): i for i, s in reversed(list(enumerate(self.regions["symbol"])))}

    def __len__(self) -> int:
        return len(self.regions["id"])

    @property
    def positions(self) -> int:
        return (self.window[1] - self.window[0]) // self.step + 1

    def index(self, gene: str) -> int | None:
        """A window by its gene's id, or its name in any case."""
        return self._by_id.get(gene, self._by_symbol.get(gene.lower()))

    def region(self, i: int) -> dict:
        """Where window ``i`` lies: the gene, its chromosome, the window's ends, the gene's start
        (``tss``) and strand. Positions run from ``window[0]`` to ``window[1]`` around ``tss``,
        in the gene's direction."""
        r = self.regions
        return {"id": r["id"][i], "symbol": r["symbol"][i], "chrom": r["chrom"][i], "start": r["start"][i],
                "end": r["end"][i], "tss": r["tss"][i], "strand": r["strand"][i]}

    def values(self, i: int) -> np.ndarray:
        """Window ``i``: groups x positions."""
        return np.asarray(self._values[i], dtype=np.float32)

    def search(self, text: str, limit: int = 20) -> list[int]:
        """Windows whose gene's name starts with the text, then those that hold it, then by id."""
        text = text.lower().strip()
        if not text:
            return []
        names = [s.lower() for s in self.regions["symbol"]]
        first = sorted((n, i) for i, n in enumerate(names) if n.startswith(text))
        rest = sorted((n, i) for i, n in enumerate(names) if text in n and not n.startswith(text)) if len(text) >= 3 else []
        ids = [(g, i) for i, g in enumerate(self.regions["id"]) if g.lower().startswith(text)] if len(text) >= 6 else []
        return list(dict.fromkeys(i for _, i in first + rest + ids))[:limit]

    # ---- by place in the genome ----------------------------------------------------
    @property
    def chromosomes(self) -> dict[str, int]:
        """How far the windows reach on each chromosome."""
        return dict(self.about.get("along", {}).get("chromosomes", {}))

    def owners(self, chrom: str) -> list[tuple[int, int, int]]:
        """The stretches of a chromosome and the window each belongs to: ``(first, last,
        window)``, in order."""
        if chrom not in self._owners:
            self._owners[chrom] = owners(self.regions, self.window)[chrom] if chrom in self.chromosomes else []
        return self._owners[chrom]

    def exact(self, chrom: str, start: int, end: int) -> tuple[np.ndarray, np.ndarray]:
        """The model's own values in ``[start, end)``: their positions (ascending) and positions
        x groups."""
        at, values = [], []
        for first, last, i in self.owners(chrom):
            if last < start or first >= end:
                continue
            positions = sample_positions(self.region(i), self.window, self.step)
            keep = (positions >= max(first, start)) & (positions <= min(last, end - 1))
            order = np.argsort(positions[keep])
            at.append(positions[keep][order])
            values.append(self.values(i)[:, keep].T[order])
        if not at:
            return np.zeros(0, np.int32), np.zeros((0, len(self.groups)), np.float32)
        return np.concatenate(at).astype(np.int32), np.concatenate(values)

    def along(self, chrom: str, start: int, end: int, bins: int = 2000) -> dict:
        """The landscape of ``[start, end)`` for a drawing ``bins`` wide: the model's own values
        when the stretch is short enough to show them all (``level`` 0), else a level of the
        zoom whose bins are no wider than a column of the drawing."""
        span = max(1, end - start)
        if span / self.step <= 2.5 * bins or chrom not in self.chromosomes:
            at, values = self.exact(chrom, start, end)
            return {"level": 0, "open_at": at, "open": values, "change_at": None, "change": None}
        level = max((b for b in LEVELS if span / b >= 0.6 * bins), default=LEVELS[0])
        group = self._group[f"along/{chrom}/{level}"]
        a, b = max(0, start // level), min(group["open_at"].shape[0], end // level + 1)
        out = {"level": level}
        for name in ("open", "change"):
            at = np.asarray(group[f"{name}_at"][a:b])
            keep = at >= 0
            out[f"{name}_at"] = at[keep]
            out[name] = np.asarray(group[name][a:b])[keep]
        return out

    def changes(self, group: str, reference: str, *, fold: float = 1.5, limit: int = 200) -> list[dict]:
        """The stretches where a group differs most from another (or from ``mean``, the groups'
        mean), over the whole genome: the largest differences first. A stretch is 200 bp bins
        next to each other that differ the same way by at least ``fold``."""
        ids = [g["id"] for g in self.groups]
        g = ids.index(group)
        found = []
        for chrom in self.chromosomes:
            node = self._group[f"along/{chrom}/{LEVELS[0]}"]
            at = np.asarray(node["change_at"][:])
            bins = np.nonzero(at >= 0)[0]
            values = np.asarray(node["change"][:])[bins]
            other = (np.exp(np.log(np.maximum(values, 1e-4)).mean(axis=1)) if reference == "mean"
                     else values[:, ids.index(reference)])
            delta = values[:, g] - other
            ratio = (values[:, g] + 0.05) / (other + 0.05)
            keep = np.maximum(ratio, 1 / ratio) >= fold
            bins, delta, ratio, where = bins[keep], delta[keep], ratio[keep], at[bins][keep]
            if not len(bins):
                continue
            # bins next to each other that go the same way are one stretch
            new = np.r_[True, (np.diff(bins) > 2) | (np.sign(delta[1:]) != np.sign(delta[:-1]))]
            starts = np.nonzero(new)[0]
            for a, b in zip(starts, np.r_[starts[1:], len(bins)], strict=True):
                top = a + int(np.argmax(np.abs(delta[a:b])))
                found.append((float(abs(delta[top])), chrom, int(bins[a]) * LEVELS[0],
                              (int(bins[b - 1]) + 1) * LEVELS[0], int(where[top]), float(delta[top]),
                              float(ratio[top])))
        found.sort(reverse=True)
        out = []
        for _, chrom, start, end, where, delta, ratio in found[:limit]:
            owner = next((i for first, last, i in self.owners(chrom) if first <= where <= last), None)
            out.append({"chrom": chrom, "start": start, "end": end, "at": where, "delta": round(delta, 3),
                        "fold": round(ratio, 2), "gene": self.regions["symbol"][owner] if owner is not None else ""})
        return out

    def close(self) -> None:
        self._store.close()


def sample_positions(region: dict, window: tuple[int, int], step: int) -> np.ndarray:
    """Where in the genome a window's values lie, in the order they are kept."""
    return region["tss"] + region["strand"] * np.arange(window[0], window[1] + 1, step)


def owners(regions: dict[str, list], window: tuple[int, int]) -> dict[str, list[tuple[int, int, int]]]:
    """Per chromosome, the stretch each window owns: a place in two windows belongs to the one
    whose gene starts nearer (``(first, last, window)``, in order along the chromosome)."""
    by_chrom: dict[str, list[int]] = {}
    for i, chrom in enumerate(regions["chrom"]):
        by_chrom.setdefault(chrom, []).append(i)
    reach = max(abs(window[0]), abs(window[1]))
    out = {}
    for chrom, members in by_chrom.items():
        members.sort(key=lambda i: regions["tss"][i])
        rows = []
        for n, i in enumerate(members):
            tss, strand = regions["tss"][i], regions["strand"][i]
            ends = sorted((tss + strand * window[0], tss + strand * window[1]))
            first, last = max(0, ends[0]), ends[1]
            if n:
                first = max(first, (regions["tss"][members[n - 1]] + tss) // 2 + 1)
            if n + 1 < len(members):
                last = min(last, (tss + regions["tss"][members[n + 1]]) // 2)
            if first <= last and last - first <= 2 * reach:
                rows.append((first, last, i))
        out[chrom] = rows
    return out


def _pick(bins: np.ndarray, key: np.ndarray) -> np.ndarray:
    """Per bin (ascending), the index of its highest key."""
    order = np.lexsort((key, bins))
    last = np.r_[bins[order][1:] != bins[order][:-1], True]
    return order[last]


def write(
    path: str | Path,
    windows: Iterable[tuple[dict, np.ndarray]],
    *,
    n_windows: int,
    genome: str,
    groups: list[dict],
    step: int,
    window: tuple[int, int],
    unit: str,
    source: dict | None = None,
    axis: dict | None = None,
) -> Path:
    """Write an accessibility store. ``windows`` gives, one by one, where a window lies (``id``,
    ``symbol``, ``chrom``, ``start``, ``end``, ``tss``, ``strand``) and its values (groups x
    positions); ``n_windows`` how many will come. Groups that are steps along an axis (a
    position in the lobule, a time) are given in its order, each with a ``position``, and
    ``axis`` names it: ``{"label": "Lobule position", "low": "portal", "high": "central"}``.
    A zip is written once: an existing file is replaced."""
    path = Path(path)
    n_positions = (window[1] - window[0]) // step + 1
    tmp = path.with_name(path.name + ".part")
    tmp.unlink(missing_ok=True)
    # the values go into a store of their own first: the attributes can only be written once
    # every window is known, and a zip's entry cannot be written twice
    regions = {k: [] for k in ("id", "symbol", "chrom", "start", "end", "tss", "strand")}
    blocks: list[np.ndarray] = []
    for where, values in windows:
        values = np.asarray(values, dtype=np.float32)
        if values.shape != (len(groups), n_positions):
            raise ValueError(f"{where['id']}: {values.shape}, expected {(len(groups), n_positions)}")
        for key, column in regions.items():
            column.append(where[key] if key in ("id", "symbol", "chrom") else int(where[key]))
        blocks.append(values)
    if len(blocks) != n_windows:
        raise ValueError(f"{len(blocks)} windows came, {n_windows} were announced")
    owned = owners(regions, window)
    reach = {chrom: max(last for _, last, _ in rows) + 1 for chrom, rows in owned.items() if rows}
    about = {"kind": "accessibility", "format": FORMAT, "genome": genome, "groups": groups, "step": step,
             "window": list(window), "unit": unit, "source": source or {}, "regions": regions,
             "along": {"levels": list(LEVELS), "chromosomes": reach}, **({"axis": axis} if axis else {}),
             # how high an open place of this store is (its 99.9th percentile): a stretch where
             # nothing comes near it is drawn low, not stretched to fill its row
             "high": float(np.percentile(np.concatenate([b.ravel() for b in blocks]), 99.9)) if blocks else 0.0}
    codec = BloscCodec(cname="zstd", clevel=5, shuffle="bitshuffle")
    store = ZipStore(tmp, mode="w", compression=zipfile.ZIP_STORED)
    group = zarr.create_group(store, attributes={"patinir": about})
    array = group.create_array(
        "values", shape=(len(blocks), len(groups), n_positions), chunks=(1, len(groups), n_positions),
        dtype="float32", compressors=codec,
    )
    for i, values in enumerate(blocks):
        array[i] = values
    # the landscape by place: per chromosome the owned values in order, then level by level
    for chrom, rows in owned.items():
        if not rows:
            continue
        at, values = [], []
        for first, last, i in rows:
            region = {key: column[i] for key, column in regions.items()}
            positions = sample_positions(region, window, step)
            keep = (positions >= first) & (positions <= last)
            at.append(positions[keep])
            values.append(blocks[i][:, keep].T)
        candidates = {"open": (np.concatenate(at), np.concatenate(values))}
        candidates["change"] = candidates["open"]
        for level in LEVELS:
            n_bins = reach[chrom] // level + 1
            node = group.create_group(f"along/{chrom}/{level}")
            for name, (positions, rows_) in list(candidates.items()):
                spread = rows_.max(axis=1) if name == "open" else rows_.max(axis=1) - rows_.min(axis=1)
                chosen = _pick(positions // level, spread)
                positions, rows_ = positions[chosen], rows_[chosen]
                candidates[name] = (positions, rows_)
                where = np.full(n_bins, -1, dtype=np.int32)
                where[positions // level] = positions
                kept = np.full((n_bins, len(groups)), np.nan, dtype=np.float32)
                kept[positions // level] = rows_
                node.create_array(f"{name}_at", shape=where.shape, chunks=(CHUNK,), dtype="int32",
                                  fill_value=-1, compressors=codec)[:] = where
                node.create_array(name, shape=kept.shape, chunks=(CHUNK, len(groups)), dtype="float32",
                                  fill_value=np.nan, compressors=codec)[:] = kept
    store.close()
    tmp.replace(path)
    return path
