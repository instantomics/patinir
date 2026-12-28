"""A view, made in Python: tracks added and removed, stretches marked, then saved, drawn or
served. What a script builds step by step and builds again when something changes::

    import patinir

    view = patinir.View("Wnt2", chrom="chr6", tss=18030584, strand=-1, genome="GRCm39")
    view.add_track("Accessibility", values, groups=names, start=17930579)   # sequences x bases
    view.add_track("Measured", store="lsec.zarr.zip", compare="CTL")        # a store there is
    view.add_boxes("Peaks", [("chr6", 17991550, 17991970, "intron peak")])  # stretches, as boxes
    view.mark("chr6", 17991550, 17991970, "intron stretch")
    view.remove("Measured")
    view.picture("wnt2.png")            # a PNG of it
    view.save("wnt2-ets", "/out")       # the view's file and its tracks' stores

``View.around(store, gene)`` takes the gene's place from a store that has it. A saved view is
``<name>.chromatin.yaml`` with a store a track beside it (``<name>.<track>.zarr.zip``): what the
viewer opens (``patinir serve``), and what a host keeps as its own view.
"""

from __future__ import annotations

import json
import math
import re
import tempfile
from pathlib import Path

import numpy as np

from . import predictions
from .project import Boxes, Genome, Project, Track, read_transcripts
from .store import AccessibilityStore

SUFFIX = ".chromatin.yaml"


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-") or "track"


class View:
    """Tracks around one gene, each drawn as said, with marked stretches."""

    def __init__(self, gene: str, *, chrom: str, tss: int, strand: int, genome: str, title: str = "",
                 gene_id: str | None = None, genes: str | Path | None = None):
        self.gene, self.chrom, self.tss, self.strand = gene, chrom, int(tss), 1 if int(strand) >= 0 else -1
        self.genome, self.title, self.gene_id = genome, title or gene, gene_id or gene
        #: a genome folder, or its genes file (``patinir genes``), for the genes in a picture
        self.genes = Path(genes) if genes else None
        self.tracks: list[dict] = []
        self.marks: list[dict] = []
        self.figures: dict[str, dict] = {}
        self.regions: dict[str, dict] = {}
        #: the mRNAs drawn in the gene row beside the genome's genes: a name of the genome's own
        #: (``show_transcripts``) or one said here (``add_transcript``)
        self.transcripts: list = []
        self._made: tempfile.TemporaryDirectory | None = None

    @classmethod
    def around(cls, store: str | Path | AccessibilityStore, gene: str, **more) -> View:
        """A view around a gene as a store has it (its chromosome, start and direction)."""
        opened = store if isinstance(store, AccessibilityStore) else AccessibilityStore(store)
        i = opened.index(gene)
        if i is None:
            raise KeyError(f"{opened.path.name} has no window for {gene!r}")
        r = opened.region(i)
        return cls(r["symbol"], chrom=r["chrom"], tss=r["tss"], strand=r["strand"], genome=opened.genome,
                   gene_id=r["id"], **more)

    # --- what it holds ------------------------------------------------------------------------

    def add_track(self, label: str, values=None, *, groups: list | None = None, start: int | None = None,
                  step: int = 10, unit: str = "", changes: list[str] | None = None, notes: list[str] | None = None,
                  store: str | Path | None = None, data: str | None = None, draw: str | None = None,
                  compare: str | None = None, full_at: float | None = None, id: str | None = None,
                  source: dict | None = None) -> View:
        """A track. One of:

        - ``values``: numbers along the genome, groups x bases (the first group is what the others
          are compared with unless ``compare`` says otherwise), the first base at ``start``
          (0-based, in the genome's order); ``groups`` their names (or dicts with ``id``,
          ``label``, ``note``); kept as the mean of every ``step`` bases. ``changes``: per group
          where its sequence differs, ``"17942483-17942484 TC>CT | …"`` (one-based);
        - ``store``: a store that exists (a model's, another view's);
        - ``data``: the id a host knows such a store by (not drawn here, kept in the saved view).

        ``draw``: ``"rows"`` or ``"band"``; ``compare``: a group's id, ``"mean"`` or ``"above"``;
        ``full_at``: the change at which the colour is full (2: twice or half)."""
        if sum(x is not None for x in (values, store, data)) != 1:
            raise ValueError("a track is values, a store or a data id: one of them")
        tid = id or _slug(label)
        if any(t["id"] == tid for t in self.tracks):
            raise ValueError(f"there is a track {tid!r} already: remove it first, or give another id")
        track = {"id": tid, "label": label, "draw": draw, "compare": compare, "full_at": full_at}
        if values is not None:
            values = np.asarray(values, dtype=np.float32)
            if values.ndim == 1:
                values = values[None]
            if start is None:
                raise ValueError("values need start: the genome position (0-based) of their first base")
            names = list(groups) if groups is not None else [f"group {i + 1}" for i in range(len(values))]
            if len(names) != len(values):
                raise ValueError(f"{len(values)} rows of values, {len(names)} groups")
            made, seen = [], set()
            for i, g in enumerate(names):
                g = dict(g) if isinstance(g, dict) else {"label": str(g)}
                gid = str(g.get("id") or _slug(str(g.get("label", i))))
                while gid in seen:
                    gid += "-2"
                seen.add(gid)
                g = {"id": gid, "label": str(g.get("label", gid)), **{k: v for k, v in g.items() if k not in ("id", "label")}}
                if notes and notes[i]:
                    g["note"] = str(notes[i])
                made.append(g)
            variants = []
            for g, change in zip(made, changes or [], strict=False):
                edits = []
                for a, _b, ref, alt in re.findall(r"(\d+)(?:-(\d+))? ([ACGTNacgtn]+)>([ACGTNacgtn]+)", change or ""):
                    edits += [[int(a) - 1 + i, r.upper(), n.upper()] for i, (r, n) in enumerate(zip(ref, alt, strict=False))
                              if r.upper() != n.upper()]
                if edits:
                    variants.append({"id": g["id"], "chrom": self.chrom, "edits": edits})
            track.update(values=values, groups=made, start=int(start), step=int(step), unit=unit or label,
                         variants=variants, source=source or {})
        elif store is not None:
            track["store"] = Path(store)
        else:
            track["data"] = str(data)
        self.tracks.append(track)
        return self

    def add_boxes(self, label: str, boxes=None, *, bed: str | Path | None = None, data: str | None = None,
                  id: str | None = None, draw: str | None = None) -> View:
        """A track of boxes: stretches of the genome with a few words each (peaks, elements,
        anything with a start and an end). ``boxes``: rows of (chrom, start, end[, words[,
        score]]) in the genome's own positions (one-based, both ends in), a higher score a
        darker box; or ``bed``: a BED file; or ``data``: the id a host knows such a file by.
        ``draw``: ``"arcs"`` draws each stretch as a bow from its start to its end (two places
        that are linked), ``"points"`` as a pin at its middle, taller for a higher score."""
        if draw not in (None, "boxes", "links", "arcs", "points"):
            raise ValueError("a track of boxes is drawn as boxes, links or points")
        if sum(x is not None for x in (boxes, bed, data)) != 1:
            raise ValueError("a track of boxes is rows, a BED file or a data id: one of them")
        tid = id or _slug(label)
        if any(t["id"] == tid for t in self.tracks):
            raise ValueError(f"there is a track {tid!r} already: remove it first, or give another id")
        track: dict = {"id": tid, "label": label, "draw": None if draw == "boxes" else draw, "compare": None,
                       "full_at": None}
        if data is not None:
            track["boxes_data"] = str(data)
        elif bed is not None:
            track["boxes"] = Boxes.from_bed(bed)
        else:
            rows = []
            for row in boxes:
                chrom, start, end, *rest = row
                rows.append((chrom, int(start) - 1, int(end), rest[0] if rest else "", rest[1] if len(rest) > 1 else None))
            track["boxes"] = Boxes(rows)
        self.tracks.append(track)
        return self

    def remove(self, track: str) -> View:
        """Take a track out, by its id or its label."""
        kept = [t for t in self.tracks if track not in (t["id"], t["label"])]
        if len(kept) == len(self.tracks):
            raise KeyError(f"no track {track!r}: there are {', '.join(t['id'] for t in self.tracks) or 'none'}")
        self.tracks = kept
        return self

    def mark(self, chrom: str, start: int, end: int, label: str = "") -> View:
        """Mark a stretch of the genome (its own positions, one-based, both ends in) on every
        track, with a few words."""
        if end < start:
            raise ValueError("a marked stretch ends after it starts")
        self.marks.append({"chrom": chrom, "start": int(start), "end": int(end), "label": label})
        return self

    def figure(self, name: str, *, context=None, views=None, dna=None, overview=None, show=None, logos=None,
               effect: bool = False, motifs=None, proportional: bool = False) -> View:
        """Say how a figure of this view opens out, under a name: kept in the view's file, so a
        text shows it by that name (``?figure=<name>``) and the page opens as it. ``context``: the
        wider stretch above; ``views``: one or several stretches side by side; ``dna``: a piece of
        a view as its bases; ``proportional``: use one horizontal scale for all views; ``overview``: the tracks drawn over the context (two in a list of
        their own: over each other); ``show``: the tracks the views draw; ``logos``: motifs under
        the bases; ``motifs``: motifs whose sites are a row each over the views (and logos on the
        bases); ``effect``: each row's change as a number. A stretch is (from, to) in bases from
        the gene's start, or the genome's own positions as ``"chr6:17991186-17992335"`` (which
        stay right whichever start the gene is counted from); a track is its label, id or place."""
        said = {"context": context, "views": views, "dna": dna, "overview": overview, "show": show, "logos": logos,
                "motifs": motifs, "effect": effect or None, "proportional": proportional or None}
        self.figures[name] = {k: v for k, v in said.items() if v is not None}
        return self

    def region(self, name: str, chrom: str, start: int, end: int, label: str = "") -> View:
        """Name a region (an enhancer, a promoter: ``"E1"``), in the genome's own positions (one-based,
        both ends in), with a few words on what it is. It is said once: every figure draws it
        with its name, a figure may name it instead of positions (``views=["E1", "E2"]``), and a
        text refers to it by that name."""
        if end < start:
            raise ValueError("a region ends after it starts")
        self.regions[str(name)] = {"chrom": chrom, "start": int(start), "end": int(end), "label": label}
        return self

    def unmark(self, label: str | None = None) -> View:
        """Take marks away: those with this label, or all."""
        self.marks = [] if label is None else [m for m in self.marks if m["label"] != label]
        return self

    def show_transcripts(self, *names: str) -> View:
        """Draw these transcripts of the genome's own genes in full, each on a line of its own
        with its name (``view.show_transcripts("Cdh5-201", "Cdh5-202")``), instead of the gene's
        canonical one alone: for a gene whose promoters are used by different cells. They are
        looked up in the genome's genes, so the view needs them (``genes=`` or a host's)."""
        self.transcripts += [str(n) for n in names]
        return self

    def add_transcript(self, name: str, *, chrom: str, strand: int | str, exons: list,
                       coding: tuple[int, int] | None = None, gene: str = "") -> View:
        """An mRNA of your own in the gene row, beside the genome's genes: one a GTF of the lab's
        says, or that reads show and the genome's annotation has wrong or not at all. ``exons``:
        (start, end) in the genome's own positions, one-based, both ends in; ``coding``: from the
        first base of the start codon through the last of the stop, taken over the exons (none: an
        mRNA that makes no protein). Its name is drawn as given, upright: it is no gene's name."""
        self.transcripts.append({"name": name, "chrom": chrom, "strand": strand,
                                 "exons": [[int(a), int(b)] for a, b in exons],
                                 **({"coding": [int(coding[0]), int(coding[1])]} if coding else {}),
                                 **({"gene": gene} if gene else {})})
        return self

    def add_transcripts_from_gtf(self, path: str | Path, names: list[str] | None = None) -> View:
        """Every transcript of a GTF of your own (or those it names), drawn beside the genome's
        genes. The GTF is read now, so the view carries the transcripts themselves and its file
        does not need it."""
        from .project import Transcript

        for t in Transcript.from_gtf(path, names):
            self.transcripts.append({
                "name": t.name, "chrom": t.chrom, "strand": "+" if t.strand == 1 else "-",
                "exons": [[a + 1, b] for a, b in t.exons],
                **({"coding": [min(c[0] for c in t.cds) + 1, max(c[1] for c in t.cds)]} if t.cds else {}),
                **({"gene": t.gene} if t.gene else {})})
        return self

    # --- what is made of it -------------------------------------------------------------------

    def _window(self, start: int, n: int, step: int) -> tuple[int, int]:
        half = step // 2
        lo, hi = start + half, start + n - half
        if not lo <= self.tss <= hi:
            raise ValueError(f"the values ({self.chrom}:{start:,}-{start + n:,}) do not cover the start of "
                             f"{self.gene} ({self.tss:,})")
        before, after = (self.tss - lo, hi - self.tss) if self.strand == 1 else (hi - self.tss, self.tss - lo)
        return -math.floor(before / step) * step, math.floor(after / step) * step

    def _write(self, track: dict, path: Path) -> Path:
        gene = {"id": self.gene_id, "symbol": self.gene, "chrom": self.chrom, "tss": self.tss, "strand": self.strand}
        return predictions.write(
            path, genome=self.genome, gene=gene, groups=track["groups"], values=track["values"], start=track["start"],
            unit=track["unit"], step=track["step"], window=self._window(track["start"], track["values"].shape[1], track["step"]),
            variants=track["variants"] or None, draw=track["draw"], source=track["source"])

    def project(self) -> Project:
        """The view as the viewer's project (tracks named only by a host's data id are left out:
        only the host can open those)."""
        if self._made is None:
            self._made = tempfile.TemporaryDirectory(prefix="patinir-view-")
        folder = Path(self._made.name)
        tracks = []
        for i, t in enumerate(self.tracks):
            if "data" in t or "boxes_data" in t:
                continue
            if "boxes" in t:
                tracks.append(Track(t["id"], t["label"], kind="boxes", boxes=t["boxes"], draw=t["draw"]))
                continue
            path = self._write(t, folder / f"{i}-{t['id']}.zarr.zip") if "values" in t else t["store"]
            tracks.append(Track(t["id"], t["label"], store=AccessibilityStore(path), reference=t["compare"],
                                draw=t["draw"], full_at=t["full_at"]))
        genome = Genome(self.genome)
        if self.genes is not None:
            genome = Genome.from_folder(self.genes) if self.genes.is_dir() else genome
            if self.genes.is_file():
                from .genes import Annotation

                genome.genes = Annotation.load(self.genes)
        marks = [{**m, "start": m["start"] - 1} for m in self.marks]
        return Project(self.title, genome, tracks, {"gene": self.gene}, [], marks, dict(self.figures),
                       dict(self.regions), read_transcripts(self.transcripts, genome.genes))

    def picture(self, path: str | Path | None = None, **how) -> bytes:
        """The view as a PNG (``picture.draw`` says what ``how`` may be: ``view=(from, to)`` …);
        written to ``path`` when given."""
        from .picture import picture

        png = picture(self.project(), self.gene, **how)
        if path is not None:
            Path(path).write_bytes(png)
        return png

    def layout(self, **how) -> dict:
        """Where things are in the picture, in its pixels (``picture.draw``)."""
        from .picture import draw

        return draw(self.project(), self.gene, **how)[1]

    def save(self, name: str, folder: str | Path = ".") -> Path:
        """Write the view: ``<folder>/<name>.chromatin.yaml`` and, beside it, a store for each track
        made of values (``<name>.<track>.zarr.zip``). Returns the view's file."""
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        stem = _slug(name)
        lines = [f"title: {json.dumps(self.title, ensure_ascii=False)}", f"gene: {json.dumps(self.gene)}",
                 f"genome: {json.dumps(self.genome)}", "tracks:"]
        for t in self.tracks:
            if "boxes" in t or "boxes_data" in t:
                if "boxes" in t:
                    (folder / f"{stem}.{t['id']}.bed").write_text(t["boxes"].bed(), encoding="utf-8")
                named = t.get("boxes_data") or f"{stem}.{t['id']}.bed"
                lines.append(f"- boxes: {json.dumps(named)}")
                lines.append(f"  label: {json.dumps(t['label'], ensure_ascii=False)}")
                if t["draw"]:
                    lines.append(f"  draw: {json.dumps(t['draw'])}")
                continue
            if "values" in t:
                where = ("store", self._write(t, folder / f"{stem}.{t['id']}.zarr.zip").name)
            elif "store" in t:
                where = ("store", str(t["store"]))
            else:
                where = ("data", t["data"])
            lines.append(f"- {where[0]}: {json.dumps(where[1])}")
            lines.append(f"  label: {json.dumps(t['label'], ensure_ascii=False)}")
            for key, name_ in (("draw", "draw"), ("compare", "compare"), ("full_at", "full_at")):
                if t[key] is not None:
                    lines.append(f"  {name_}: {json.dumps(t[key])}")
        if self.marks:
            lines.append("annotations:")
            lines += [f"- {json.dumps(m, ensure_ascii=False)}" for m in self.marks]
        if self.transcripts:
            lines.append("transcripts:")
            lines += [f"- {json.dumps(t, ensure_ascii=False)}" for t in self.transcripts]
        if self.regions:
            lines.append("regions:")
            for called, r in self.regions.items():
                said = {"at": f"{r['chrom']}:{r['start']}-{r['end']}", **({"label": r["label"]} if r["label"] else {})}
                lines.append(f"  {json.dumps(called)}: {json.dumps(said, ensure_ascii=False)}")
        if self.figures:
            # in the file a track is named by its label: that is what whoever opens the file knows it by
            labels = {t["id"]: t["label"] for t in self.tracks}
            named = lambda x: [named(y) for y in x] if isinstance(x, (list, tuple)) else labels.get(x, x)
            lines.append("figures:")
            for called, said in self.figures.items():
                lines.append(f"  {json.dumps(called)}:")
                for key, value in said.items():
                    value = named(value) if key in ("overview", "show") and value is not True else value
                    lines.append(f"    {key}: {json.dumps(value, ensure_ascii=False)}")
        out = folder / f"{stem}{SUFFIX}"
        out.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return out
