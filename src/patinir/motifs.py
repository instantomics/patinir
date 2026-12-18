"""Motif sites: where a transcription factor's motif matches a stretch of the genome.

Motifs are read from a file in MEME's format (JASPAR and HOCOMOCO both give one). A stretch is
scanned when it is looked at, on both strands, and a site is a match whose score has a chance
below ``p`` in sequence of the stretch's base composition. That is the rule FIMO uses, with its
pseudocount; matches right at the cut-off can still differ from FIMO's, which rounds scores its
own way.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


@dataclass
class Motif:
    id: str
    name: str
    #: a row a position, the chance of A, C, G and T there
    probabilities: np.ndarray
    #: how many sites the motif was made from (what a pseudocount is weighed against)
    sites: float = 20.0
    _cut: dict = field(default_factory=dict, repr=False)

    @property
    def width(self) -> int:
        return len(self.probabilities)


def read_meme(path: str | Path) -> list[Motif]:
    """The motifs of a MEME file, in its order."""
    motifs, lines = [], Path(path).read_text().splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].startswith("MOTIF"):
            i += 1
            continue
        words = lines[i].split()
        ident, name = words[1], (words[2] if len(words) > 2 else words[1])
        i += 1
        while i < len(lines) and not lines[i].startswith("letter-probability matrix"):
            i += 1
        if i == len(lines):
            break
        width = int(re.search(r"w=\s*(\d+)", lines[i]).group(1))
        sites = re.search(r"nsites=\s*([\d.]+)", lines[i])
        rows = [[float(x) for x in lines[i + 1 + r].split()] for r in range(width)]
        motifs.append(Motif(ident, name, np.array(rows, dtype=float), float(sites.group(1)) if sites else 20.0))
        i += 1 + width
    return motifs


def _scores(motif: Motif, background: np.ndarray) -> np.ndarray:
    """Log-odds of each base at each position against the background, in bits."""
    p = (motif.probabilities * motif.sites + 0.1 * background) / (motif.sites + 0.1)  # FIMO's pseudocount
    return np.log2(p / background)


def _cutoff(motif: Motif, background: np.ndarray, p: float) -> float:
    """The lowest score whose chance in background sequence is below ``p``."""
    key = (round(float(p), 12), tuple(np.round(background, 3)))
    if key not in motif._cut:
        scores = np.round(_scores(motif, background) * 100).astype(int)  # hundredths of a bit
        low, high = int(scores.min(axis=1).sum()), int(scores.max(axis=1).sum())
        chance = np.zeros(high - low + 1)
        chance[0] = 1.0
        # chance[k]: the chance of a score of k hundredths above the lowest one, so far
        for row in scores:
            row = row - row.min()
            new = np.zeros_like(chance)
            for base in range(4):
                shift = int(row[base])
                new[shift:] += chance[: len(chance) - shift] * background[base]
            chance = new
        tail = np.cumsum(chance[::-1])[::-1]  # the chance of at least this score
        ok = np.nonzero(tail < p)[0]
        motif._cut[key] = (ok[0] + low) / 100 if len(ok) else np.inf
    return motif._cut[key]


def scan(codes: np.ndarray, motif: Motif, *, p: float = 1e-4, background: np.ndarray | None = None):
    """The sites of a motif in a stretch given as base numbers (``TwoBit.codes``).

    Returns the sites' starts in the stretch, their strands (1, or -1 when the match is on the
    other strand) and their scores in bits; one site a start, the better strand. A motif of six
    bases or fewer cannot reach ``p`` = 0.0001 and is given ten times that, as FIMO users do.
    ``background`` is the chance of A, C, G and T (a genome's: ``TwoBit.composition``); give the
    same one for every stretch of a genome, or a site would come and go with the stretch asked
    for. Without one, the stretch's own composition is taken.
    """
    n, w = len(codes), motif.width
    if n < w:
        return np.zeros(0, int), np.zeros(0, np.int8), np.zeros(0, np.float32)
    if background is None:
        counts = np.bincount(codes[codes < 4], minlength=4).astype(float) + 1
        gc = (counts[1] + counts[2]) / counts.sum()
        background = np.array([(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])  # the same on both strands
    table = _scores(motif, background)
    cut = _cutoff(motif, background, p * 10 if w <= 6 else p)
    if not np.isfinite(cut):
        return np.zeros(0, int), np.zeros(0, np.int8), np.zeros(0, np.float32)
    forward = np.hstack([table, np.full((w, 1), -1e6)])  # a place without a base never matches
    reverse = np.hstack([table[::-1, ::-1], np.full((w, 1), -1e6)])
    plus, minus = np.zeros(n - w + 1), np.zeros(n - w + 1)
    for j in range(w):
        window = codes[j : n - w + 1 + j]
        plus += forward[j][window]
        minus += reverse[j][window]
    best = np.maximum(plus, minus)
    at = np.nonzero(best >= cut)[0]
    return at, np.where(plus[at] >= minus[at], 1, -1).astype(np.int8), best[at].astype(np.float32)
