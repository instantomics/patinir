"""Where things are in a project, and what lies there: a gene's place, the motif sites of a
stretch, the table of values per base that covers it. What the page's server answers with and
what a drawing is gathered from (``model.py``); nothing here needs a web server.
"""

from __future__ import annotations

import threading
from collections import OrderedDict

import numpy as np

from .project import Project

#: the longest stretch one request may ask motif sites for
MOTIF_SPAN = 1_000_000


class _Sites:
    """Motif sites already found, by stretch and motif: looking around one locus asks again and
    again for the same ones."""

    def __init__(self, size: int = 512):
        self.kept: OrderedDict = OrderedDict()
        self.size, self.lock = size, threading.Lock()

    def get(self, key, make):
        with self.lock:
            if key in self.kept:
                self.kept.move_to_end(key)
                return self.kept[key]
        value = make()
        with self.lock:
            self.kept[key] = value
            while len(self.kept) > self.size:
                self.kept.popitem(last=False)
        return value


_SITES = _Sites()


def locus(project: Project, gene: str) -> dict:
    """Where a gene is and which tracks have a window for it. A gene has one zero point: its
    start in the genome's genes (the canonical transcript's), whatever start each track's model
    took, so the same number of bases from the start is the same place in every view. The
    locus is the first track's window, counted from that start; without the genome's genes the
    first track's own start is the zero point."""
    with_window = []
    for t in project.tracks:
        if t.store is None:
            continue
        i = t.store.index(gene)
        if i is not None:
            with_window.append({"track": t.id, **t.store.region(i), "window": list(t.store.window)})
    known = project.genome.genes.gene(gene) if project.genome.genes is not None else None
    if with_window:
        first = with_window[0]
        tss, window = int(first["tss"]), list(first["window"])
        same = known is not None and known["strand"] == first["strand"] and (
            str(known["chrom"]).removeprefix("chr") == str(first["chrom"]).removeprefix("chr"))
        if same and int(known["tss"]) != tss:
            shift = (tss - int(known["tss"])) * int(first["strand"])
            tss, window = int(known["tss"]), [window[0] + shift, window[1] + shift]
        return {"gene": {"id": first["id"], "name": first["symbol"]}, "chrom": first["chrom"], "tss": tss,
                "strand": first["strand"], "window": window, "tracks": with_window}
    if known is None:
        raise LookupError(f"No gene {gene!r} here")
    return {"gene": {"id": known["gene_id"], "name": known["name"]}, "chrom": known["chrom"], "tss": known["tss"],
            "strand": known["strand"], "window": [-100_000, 100_000], "tracks": []}


def _per_base(project: Project, chrom: str, start: int, end: int):
    from .twobit import alias

    return next((b for b in project.per_base if alias(chrom, {b.chrom}) == b.chrom and b.end > start and b.start < end), None)


def sites(project: Project, chrom: str, start: int, end: int, ids: list[str], p: float = 1e-4, keep: bool = True) -> dict:
    """Motif sites in a stretch, per motif: starts (genome positions), strands and scores (bits)."""
    from .motifs import scan

    genome = project.genome
    if genome.sequence is None:
        raise LookupError("This genome has no sequence here, so no motif sites")
    if end - start > MOTIF_SPAN:
        raise ValueError(f"At most {MOTIF_SPAN:,} bp at a time")
    codes = None
    out = {}
    for ident in ids:
        motif = genome.motif(ident)
        if motif is None:
            continue

        def make(motif=motif):
            nonlocal codes
            if codes is None:
                codes = genome.sequence.codes(chrom, start, end)
            at, strands, scores = scan(codes, motif, p=p, background=genome.background)
            return {"name": motif.name, "width": motif.width, "starts": (at + start).tolist(),
                    "strands": strands.tolist(), "scores": np.round(scores, 2).tolist()}

        out[motif.id] = _SITES.get((str(genome.sequence.path), chrom, start, end, motif.id, p), make) if keep else make()
    return out
