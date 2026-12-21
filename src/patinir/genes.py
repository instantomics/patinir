"""A genome's genes: transcripts with their exons and coding parts, read once from a GTF
(Ensembl's or GENCODE's) and kept as one small file that loads in well under a second."""

from __future__ import annotations

import bisect
import gzip
import re
from pathlib import Path

import numpy as np

from .twobit import alias

_ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')


class Annotation:
    """Transcripts by chromosome. Coordinates are 0-based, a stretch is ``[start, end)``."""

    def __init__(self, columns: dict[str, np.ndarray]):
        self._c = columns
        chroms = columns["chrom"]
        self.chromosomes = [c.decode() for c in columns["chromosomes"]]
        # transcripts are kept ordered by chromosome, then start
        self._range = {
            name: (int(np.searchsorted(chroms, i)), int(np.searchsorted(chroms, i, side="right")))
            for i, name in enumerate(self.chromosomes)
        }
        canonical = np.nonzero(columns["canonical"])[0]
        self._names = sorted((columns["gene_name"][i].decode().lower(), int(i)) for i in canonical)
        self._ids = {columns["gene_id"][i].decode(): int(i) for i in canonical}
        self._by_transcript: dict[str, int] | None = None

    # ---- making and keeping one --------------------------------------------------------
    @classmethod
    def from_gtf(cls, path: str | Path) -> Annotation:
        """Read a GTF (plain or gzipped). A gene's canonical transcript is the one the file tags
        ``Ensembl_canonical``; in a file without that tag, its longest."""
        rows: dict[str, dict] = {}
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 9 or c[2] not in ("transcript", "exon", "CDS"):
                    continue
                a = dict(_ATTRIBUTE.findall(c[8]))
                tid = a.get("transcript_id")
                if not tid:
                    continue
                row = rows.setdefault(tid, {"exons": [], "cds": []})
                if c[2] == "transcript":
                    row.update(
                        chrom=c[0], start=int(c[3]) - 1, end=int(c[4]), strand=1 if c[6] == "+" else -1,
                        gene_id=a.get("gene_id", ""), gene_name=a.get("gene_name") or a.get("gene_id", ""),
                        biotype=a.get("gene_biotype") or a.get("gene_type", ""),
                        canonical="Ensembl_canonical" in c[8],
                        # what people call the transcript (Ensembl's "Cdh5-202"), to name one
                        transcript_name=a.get("transcript_name") or tid,
                    )
                else:
                    row["exons" if c[2] == "exon" else "cds"].append((int(c[3]) - 1, int(c[4])))
        rows = {t: r for t, r in rows.items() if "chrom" in r}
        if not any(r["canonical"] for r in rows.values()):
            longest: dict[str, str] = {}
            for t, r in rows.items():
                best = longest.get(r["gene_id"])
                if best is None or r["end"] - r["start"] > rows[best]["end"] - rows[best]["start"]:
                    longest[r["gene_id"]] = t
            for t in longest.values():
                rows[t]["canonical"] = True
        chromosomes = sorted({r["chrom"] for r in rows.values()})
        number = {name: i for i, name in enumerate(chromosomes)}
        order = sorted(rows, key=lambda t: (number[rows[t]["chrom"]], rows[t]["start"]))
        exons, cds, exon_at, cds_at = [], [], [0], [0]
        for t in order:
            exons += sorted(rows[t]["exons"])
            cds += sorted(rows[t]["cds"])
            exon_at.append(len(exons))
            cds_at.append(len(cds))
        text = lambda key: np.array([rows[t][key].encode() for t in order])
        return cls({
            "chromosomes": np.array([c.encode() for c in chromosomes]),
            "chrom": np.array([number[rows[t]["chrom"]] for t in order], dtype=np.int32),
            "start": np.array([rows[t]["start"] for t in order], dtype=np.int64),
            "end": np.array([rows[t]["end"] for t in order], dtype=np.int64),
            "strand": np.array([rows[t]["strand"] for t in order], dtype=np.int8),
            "canonical": np.array([rows[t]["canonical"] for t in order], dtype=bool),
            "transcript_id": np.array([t.encode() for t in order]),
            "transcript_name": text("transcript_name"),
            "gene_id": text("gene_id"), "gene_name": text("gene_name"), "biotype": text("biotype"),
            "exons": np.array(exons, dtype=np.int64).reshape(-1, 2), "exon_at": np.array(exon_at, dtype=np.int64),
            "cds": np.array(cds, dtype=np.int64).reshape(-1, 2), "cds_at": np.array(cds_at, dtype=np.int64),
        })

    def save(self, path: str | Path) -> None:
        with open(path, "wb") as handle:  # the name as given: numpy would add .npz
            np.savez_compressed(handle, **self._c)

    @classmethod
    def load(cls, path: str | Path) -> Annotation:
        with np.load(path) as data:
            return cls({key: data[key] for key in data.files})

    # ---- asking it ---------------------------------------------------------------------
    def __len__(self) -> int:
        return len(self._c["start"])

    def _row(self, i: int) -> dict:
        c = self._c
        return {
            "id": c["transcript_id"][i].decode(), "gene_id": c["gene_id"][i].decode(),
            # what people call this transcript ("Cdh5-202"); the id, in a file that says no name
            "transcript": (c["transcript_name"][i].decode() if "transcript_name" in c
                           else c["transcript_id"][i].decode()),
            "name": c["gene_name"][i].decode(), "biotype": c["biotype"][i].decode(),
            "chrom": self.chromosomes[c["chrom"][i]], "start": int(c["start"][i]), "end": int(c["end"][i]),
            "strand": int(c["strand"][i]), "canonical": bool(c["canonical"][i]),
            "exons": c["exons"][c["exon_at"][i] : c["exon_at"][i + 1]].tolist(),
            "cds": c["cds"][c["cds_at"][i] : c["cds_at"][i + 1]].tolist(),
        }

    def overlapping(self, chrom: str, start: int, end: int, *, canonical: bool = True) -> list[dict]:
        """The transcripts that touch ``[start, end)``: each gene's canonical one, or all."""
        chrom = alias(chrom, self._range)
        if chrom not in self._range:
            return []
        a, b = self._range[chrom]
        c = self._c
        keep = (c["start"][a:b] < end) & (c["end"][a:b] > start)
        if canonical:
            keep &= c["canonical"][a:b]
        return [self._row(a + int(i)) for i in np.nonzero(keep)[0]]

    def gene(self, name: str) -> dict | None:
        """A gene by its name (any case) or id: its canonical transcript, with ``tss``."""
        i = self._ids.get(name)
        if i is None:
            at = bisect.bisect_left(self._names, (name.lower(), -1))
            if at < len(self._names) and self._names[at][0] == name.lower():
                i = self._names[at][1]
        if i is None:
            return None
        row = self._row(i)
        row["tss"] = row["start"] if row["strand"] == 1 else row["end"]
        return row

    def every(self) -> list[dict]:
        """Every transcript it holds, as they lie: for a GTF of one's own, read whole."""
        return [self._row(i) for i in range(len(self))]

    def transcript(self, name: str) -> dict | None:
        """One transcript by what people call it (``Cdh5-202``, any case) or by its id, with
        ``tss``: for a view that draws some of a gene's transcripts instead of its canonical one.
        A file that names no transcripts (``transcript_name``) knows them by their ids only."""
        if self._by_transcript is None:
            c = self._c
            by: dict[str, int] = {}
            for key in ("transcript_id", "transcript_name"):
                if key in c:
                    for i, text in enumerate(c[key]):
                        by.setdefault(text.decode().lower(), i)
            self._by_transcript = by
        i = self._by_transcript.get(name.strip().lower())
        if i is None:
            return None
        row = self._row(i)
        row["tss"] = row["start"] if row["strand"] == 1 else row["end"]
        return row

    def transcripts_of(self, name: str) -> list[dict]:
        """Every transcript of a gene (by its name or id), the canonical one first, then as they
        lie: what a view can name instead of showing the canonical one alone."""
        found = self.gene(name)
        if found is None:
            return []
        c = self._c
        a, b = self._range[self.chromosomes[int(c["chrom"][self._ids[found["gene_id"]]])]]
        gene_id = found["gene_id"].encode()
        rows = [self._row(a + int(i)) for i in np.nonzero(c["gene_id"][a:b] == gene_id)[0]]
        for row in rows:
            row["tss"] = row["start"] if row["strand"] == 1 else row["end"]
        return sorted(rows, key=lambda r: (not r["canonical"], r["start"]))

    def search(self, text: str, limit: int = 20) -> list[dict]:
        """Genes whose name starts with the text, then those that hold it."""
        text = text.lower().strip()
        if not text:
            return []
        at, found = bisect.bisect_left(self._names, (text, -1)), []
        while at < len(self._names) and self._names[at][0].startswith(text) and len(found) < limit:
            found.append(self._names[at][1])
            at += 1
        if len(found) < limit and len(text) >= 3:
            seen = set(found)
            for name, i in self._names:
                if text in name and i not in seen:
                    found.append(i)
                    if len(found) >= limit:
                        break
        c = self._c
        return [{"id": c["gene_id"][i].decode(), "name": c["gene_name"][i].decode(),
                 "chrom": self.chromosomes[c["chrom"][i]], "biotype": c["biotype"][i].decode()} for i in found]
