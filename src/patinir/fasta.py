"""A genome's sequence, read from a FASTA file with its index (``<file>.fai``, as ``samtools
faidx`` writes it): the form a lab's genome folder usually keeps. Any stretch is read without
the rest, as from a ``.2bit`` file (``twobit.TwoBit``), with the same answers."""

from __future__ import annotations

import threading
from pathlib import Path

import numpy as np

from .twobit import LETTERS, N, TwoBit, alias

_CODE = np.full(256, N, dtype=np.uint8)
for _i, _letter in enumerate("ACGT"):
    _CODE[ord(_letter)] = _CODE[ord(_letter.lower())] = _i


class Fasta:
    """A FASTA file with its ``.fai``. ``codes("chr2", 100, 200)`` gives the bases as numbers
    (A C G T = 0 to 3, 4 where the genome has no base), ``sequence`` the same as text."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._index: dict[str, tuple[int, int, int, int]] = {}
        with open(str(self.path) + ".fai") as index:
            for line in index:
                name, length, offset, bases, width = line.rstrip("\n").split("\t")[:5]
                self._index[name] = (int(length), int(offset), int(bases), int(width))
        self._file = open(self.path, "rb")  # noqa: SIM115 (kept open: stretches are read from it)
        self._lock = threading.Lock()

    @property
    def chromosomes(self) -> dict[str, int]:
        return {name: row[0] for name, row in self._index.items()}

    def codes(self, chrom: str, start: int, end: int) -> np.ndarray:
        """The bases of ``[start, end)`` (0-based) as numbers; beyond the chromosome's ends, 4."""
        chrom = alias(chrom, self._index)
        if chrom not in self._index:
            raise KeyError(f"no chromosome {chrom!r} in {self.path.name}")
        length, offset, bases, width = self._index[chrom]
        a, b = max(0, start), min(length, end)
        out = np.full(max(0, end - start), N, dtype=np.uint8)
        if b <= a:
            return out
        first = offset + (a // bases) * width + a % bases
        last = offset + ((b - 1) // bases) * width + (b - 1) % bases + 1
        with self._lock:
            try:
                self._file.seek(first)
                raw = self._file.read(last - first)
            except OSError:  # a share mounted again since the file was opened: once more
                self._file.close()
                self._file = open(self.path, "rb")  # noqa: SIM115
                self._file.seek(first)
                raw = self._file.read(last - first)
        raw = np.frombuffer(raw, dtype=np.uint8)
        out[a - start : b - start] = _CODE[raw[raw > 32]][: b - a]  # without the line ends
        return out

    def sequence(self, chrom: str, start: int, end: int) -> str:
        return LETTERS[self.codes(chrom, start, end)].tobytes().decode()

    composition = TwoBit.composition

    def close(self) -> None:
        self._file.close()
