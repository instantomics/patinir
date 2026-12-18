"""An accessibility store: how open the chromatin is along the genome, per group of cells, as a
model estimates it in windows around genes (ChromatinHD's positional output).

One file, a zarr store kept as its zip (``<name>.zarr.zip``): ``values`` is windows x groups x
positions, and the store's attributes say which window is which gene and where, which groups
there are and what a value means. A window is read without reading the rest.
"""

from __future__ import annotations

import zipfile
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import zarr
from zarr.codecs import BloscCodec
from zarr.storage import ZipStore

FORMAT = 1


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
        self.regions: dict[str, list] = about["regions"]
        self._values = self._group["values"]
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

    def close(self) -> None:
        self._store.close()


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
) -> Path:
    """Write an accessibility store. ``windows`` gives, one by one, where a window lies (``id``,
    ``symbol``, ``chrom``, ``start``, ``end``, ``tss``, ``strand``) and its values (groups x
    positions); ``n_windows`` how many will come. A zip is written once: an existing file is
    replaced."""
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
    about = {"kind": "accessibility", "format": FORMAT, "genome": genome, "groups": groups, "step": step,
             "window": list(window), "unit": unit, "source": source or {}, "regions": regions}
    store = ZipStore(tmp, mode="w", compression=zipfile.ZIP_STORED)
    group = zarr.create_group(store, attributes={"patinir": about})
    array = group.create_array(
        "values", shape=(len(blocks), len(groups), n_positions), chunks=(1, len(groups), n_positions),
        dtype="float32", compressors=BloscCodec(cname="zstd", clevel=5, shuffle="bitshuffle"),
    )
    for i, values in enumerate(blocks):
        array[i] = values
    store.close()
    tmp.replace(path)
    return path
