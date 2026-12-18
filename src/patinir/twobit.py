"""A genome's sequence, read from a ``.2bit`` file (UCSC's format: two bits a base, any stretch
read without the rest). Only what a viewer needs: the chromosomes and a stretch of one."""

from __future__ import annotations

import struct
import threading
from pathlib import Path

import numpy as np

_SIGNATURE = 0x1A412743
#: the format's order of the four bases, and the code this package uses for them: A C G T = 0 1 2 3
_TO_ACGT = np.array([3, 1, 0, 2], dtype=np.uint8)  # T C A G -> 3 1 0 2
N = 4
LETTERS = np.frombuffer(b"ACGTN", dtype=np.uint8)


def alias(chrom: str, known) -> str:
    """A chromosome's name as ``known`` has it: files differ in ``chr2`` or ``2``, ``chrM`` or ``MT``."""
    if chrom in known:
        return chrom
    for other in (chrom.removeprefix("chr"), "chr" + chrom, {"chrM": "MT", "MT": "chrM", "M": "MT"}.get(chrom, chrom)):
        if other in known:
            return other
    return chrom


class TwoBit:
    """A ``.2bit`` file. ``codes("chr2", 100, 200)`` gives the bases as numbers (A C G T = 0 to 3,
    4 where the genome has no base), ``sequence`` the same as text."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._file = open(self.path, "rb")  # noqa: SIM115 (kept open: stretches are read from it)
        self._lock = threading.Lock()
        head = self._file.read(16)
        signature, _, count, _ = struct.unpack("<IIII", head)
        self._order = "<"
        if signature != _SIGNATURE:
            signature, _, count, _ = struct.unpack(">IIII", head)
            self._order = ">"
            if signature != _SIGNATURE:
                raise ValueError(f"{self.path} is not a .2bit file")
        self._offsets: dict[str, int] = {}
        for _ in range(count):
            size = self._file.read(1)[0]
            name = self._file.read(size).decode()
            (self._offsets[name],) = struct.unpack(self._order + "I", self._file.read(4))
        self._records: dict[str, tuple[int, np.ndarray, np.ndarray, int]] = {}

    def _record(self, chrom: str):
        chrom = alias(chrom, self._offsets)
        if chrom not in self._records:
            if chrom not in self._offsets:
                raise KeyError(f"no chromosome {chrom!r} in {self.path.name}")
            f, o = self._file, self._order
            f.seek(self._offsets[chrom])
            size, n_blocks = struct.unpack(o + "II", f.read(8))
            starts = np.frombuffer(f.read(4 * n_blocks), dtype=o + "u4").astype(np.int64)
            sizes = np.frombuffer(f.read(4 * n_blocks), dtype=o + "u4").astype(np.int64)
            (masks,) = struct.unpack(o + "I", f.read(4))
            f.seek(8 * masks + 4, 1)  # the lower-case stretches and a reserved word
            self._records[chrom] = (size, starts, sizes, f.tell())
        return self._records[chrom]

    @property
    def chromosomes(self) -> dict[str, int]:
        """Every chromosome's length."""
        with self._lock:
            return {name: self._record(name)[0] for name in self._offsets}

    def codes(self, chrom: str, start: int, end: int) -> np.ndarray:
        """The bases of ``[start, end)`` (0-based) as numbers; beyond the chromosome's ends, 4."""
        with self._lock:
            size, n_starts, n_sizes, packed = self._record(chrom)
            a, b = max(0, start), min(size, end)
            out = np.full(max(0, end - start), N, dtype=np.uint8)
            if b <= a:
                return out
            self._file.seek(packed + a // 4)
            raw = np.frombuffer(self._file.read((b + 3) // 4 - a // 4), dtype=np.uint8)
        two = np.stack([(raw >> 6) & 3, (raw >> 4) & 3, (raw >> 2) & 3, raw & 3], axis=1).ravel()
        bases = _TO_ACGT[two[a % 4 : a % 4 + (b - a)]]
        first = np.searchsorted(n_starts + n_sizes, a, side="right")
        for i in range(first, len(n_starts)):
            if n_starts[i] >= b:
                break
            bases[max(n_starts[i], a) - a : min(n_starts[i] + n_sizes[i], b) - a] = N
        out[a - start : b - start] = bases
        return out

    def sequence(self, chrom: str, start: int, end: int) -> str:
        return LETTERS[self.codes(chrom, start, end)].tobytes().decode()

    def composition(self, stretches: int = 400, length: int = 25_000) -> np.ndarray:
        """The chance of A, C, G and T in this genome, the same for a base and the one it pairs
        with: counted in stretches spread over the chromosomes, always the same ones."""
        sizes = {name: size for name, size in self.chromosomes.items() if size > 10 * length}
        total, rng, counts = sum(sizes.values()), np.random.default_rng(0), np.ones(4)
        for name, size in sizes.items():
            for start in rng.integers(0, size - length, max(1, round(stretches * size / total))):
                codes = self.codes(name, int(start), int(start) + length)
                counts += np.bincount(codes[codes < 4], minlength=4)
        gc = (counts[1] + counts[2]) / counts.sum()
        return np.array([(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])

    def close(self) -> None:
        self._file.close()
