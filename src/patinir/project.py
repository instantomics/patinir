"""What the viewer opens: a genome and tracks on it."""

from __future__ import annotations

import re
import tomllib
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from .fasta import Fasta
from .genes import Annotation
from .motifs import Motif, read_meme
from .store import AccessibilityStore
from .twobit import TwoBit


@dataclass
class Genome:
    """A genome by its name (``GRCm39``), with what is known of it. Each part may be missing:
    the viewer then leaves out the genes, the sequence or the motif sites."""

    name: str
    genes: Annotation | None = None
    sequence: TwoBit | Fasta | None = None
    motifs: list[Motif] = field(default_factory=list)

    @classmethod
    def from_folder(cls, folder: str | Path, name: str | None = None) -> Genome:
        """A genome kept as a folder: ``*.2bit`` its sequence (or ``*.fa`` with its ``.fai``), ``genes.npz`` its genes (made here
        from the folder's ``*.gtf`` or ``*.gtf.gz`` the first time), ``*.meme`` its motifs."""
        return _genome(str(Path(folder).resolve()), name)

    @property
    def background(self):
        """The chance of A, C, G and T in this genome (what a motif match is weighed against)."""
        if getattr(self, "_background", None) is None and self.sequence is not None:
            self._background = self.sequence.composition()
        return getattr(self, "_background", None)

    def motif(self, ident: str) -> Motif | None:
        """A motif by its id, or else by its name in any case (the first of that name)."""
        for m in self.motifs:
            if m.id == ident:
                return m
        for m in self.motifs:
            if m.name.lower() == ident.lower():
                return m
        return None


@lru_cache(maxsize=8)
def _genome(folder: str, name: str | None) -> Genome:
    root = Path(folder)
    genome = Genome(name or root.name)
    kept = root / "genes.npz"
    if kept.exists():
        genome.genes = Annotation.load(kept)
    else:
        gtfs = sorted(root.glob("*.gtf.gz")) + sorted(root.glob("*.gtf"))
        if gtfs:
            genome.genes = Annotation.from_gtf(gtfs[0])
            try:
                genome.genes.save(kept)
            except OSError:
                pass  # a folder that cannot be written: read the GTF again next time
    twobits = sorted(root.glob("*.2bit"))
    fastas = [f for f in sorted(root.glob("*.fa")) if Path(str(f) + ".fai").exists()]
    if twobits:
        genome.sequence = TwoBit(twobits[0])
    elif fastas:  # a FASTA with its index, as a lab's genome folder keeps it
        genome.sequence = Fasta(fastas[0])
    for meme in sorted(root.glob("*.meme")):
        genome.motifs += read_meme(meme)
    return genome


@dataclass
class PerBase:
    """A value a base over a stretch of the genome, a column a track: how much a model says each
    base counts for something (an importance). Kept as an ``.npz`` of ``chrom``, ``start``
    (0-based), ``values`` (bases x tracks) and ``names`` (the tracks')."""

    title: str
    chrom: str
    start: int
    values: np.ndarray
    names: list[str]

    @classmethod
    def load(cls, path: str | Path, title: str | None = None) -> PerBase:
        with np.load(path, allow_pickle=False) as z:
            values = np.asarray(z["values"], dtype=np.float32)
            return cls(title or (str(z["about"]) if "about" in z.files else Path(path).stem), str(z["chrom"]),
                       int(z["start"]), values, [str(n) for n in z["names"]])

    @property
    def end(self) -> int:
        return self.start + len(self.values)

    @property
    def strongest(self) -> float:
        """What a tall letter stands for: nearly the largest value of all (the 99.95th percentile)."""
        if not hasattr(self, "_strongest"):
            self._strongest = float(np.percentile(np.abs(self.values), 99.95)) or 1.0
        return self._strongest

    def piece(self, start: int, end: int) -> np.ndarray:
        """Bases x tracks of ``[start, end)``; nothing where it has no value."""
        out = np.zeros((max(0, end - start), self.values.shape[1]), dtype=np.float32)
        a, b = max(start, self.start), min(end, self.end)
        if b > a:
            out[a - start : b - start] = self.values[a - self.start : b - self.start]
        return out


def read_regions(said) -> dict:
    """The regions a view's file names: ``{name: "chr6:17991186-17992335"}`` or ``{name: {at: …,
    label: …}}`` (the genome's own positions, one-based, both ends in), as name -> {chrom, start,
    end, label}."""
    out = {}
    for name, value in (said or {}).items():
        place, label = (value.get("at"), value.get("label")) if isinstance(value, dict) else (value, "")
        found = re.fullmatch(r"\s*([\w.]+):\s*([\d,]+)\s*[-–]\s*([\d,]+)\s*", str(place))
        if found is None:
            raise ValueError(f"the region {name!r} is at the genome's own positions (chr6:17991186-17992335), not {place!r}")
        first, last = sorted(int(x.replace(",", "")) for x in found.groups()[1:])
        out[str(name)] = {"chrom": found[1], "start": first, "end": last, "label": str(label or "")}
    return out


#: how many transcripts a GTF of one's own may bring in without naming them
MAX_FROM_GTF = 2000


@dataclass
class Transcript:
    """One mRNA drawn in the gene row, beside (or in place of) what the genome's own genes say.

    Two kinds, both in a view's ``transcripts``:

    - **the genome's own**, named (``Cdh5-202``): a transcript of its GTF, drawn in full rather
      than as a tick. Naming any transcript of a gene puts those in the place of its canonical
      one, so a gene with two promoters shows both.
    - **its own** (``own``): an mRNA the view itself says, from reads, a GTF of its own or a
      model, drawn beside the genome's and named as it is given (not in a gene's italics).

    Coordinates are 0-based, a stretch ``[start, end)``, as the genome's genes are."""

    name: str
    chrom: str
    start: int
    end: int
    strand: int
    exons: list[list[int]] = field(default_factory=list)
    #: the part of its exons that is read into protein (none: an mRNA that makes none)
    cds: list[list[int]] = field(default_factory=list)
    #: the gene it belongs to, for one of the genome's own: its canonical transcript steps aside
    gene: str = ""
    own: bool = True

    @classmethod
    def of_row(cls, row: dict) -> Transcript:
        """A transcript of the genome's annotation (``Annotation.transcript``), as it is named."""
        return cls(name=row.get("transcript") or row["id"], chrom=row["chrom"], start=row["start"],
                   end=row["end"], strand=row["strand"], exons=[list(e) for e in row["exons"]],
                   cds=[list(c) for c in row["cds"]], gene=row["name"], own=False)

    @classmethod
    def of_said(cls, said: dict) -> Transcript:
        """An mRNA of the view's own, as a file says it: ``{name, chrom, strand, exons, coding}``
        with the genome's own positions (one-based, both ends in). ``coding`` is where it is read
        into protein, from the first base of the start codon through the last of the stop
        (``[104839531, 104869630]``), taken over its exons; a transcript without it makes no
        protein. Its start and end are its exons', unless they are given."""
        exons = []
        for e in said.get("exons") or []:
            a, b = (e["start"], e["end"]) if isinstance(e, dict) else (e[0], e[1])
            if int(b) < int(a):
                raise ValueError(f"an exon of {said.get('name')!r} ends before it starts")
            exons.append([int(a) - 1, int(b)])
        if not exons:
            raise ValueError(f"the transcript {said.get('name')!r} needs exons: [[start, end], …] "
                             "(the genome's own positions, one-based, both ends in)")
        exons.sort()
        way = str(said.get("strand") or "+")
        if way not in ("+", "-", "1", "-1", 1, -1):
            raise ValueError(f"the strand of {said.get('name')!r} is + or -")
        coding = said.get("coding")
        cds = []
        if coding is not None:
            c0, c1 = (coding["start"], coding["end"]) if isinstance(coding, dict) else coding
            c0, c1 = sorted((int(c0) - 1, int(c1)))
            cds = [[max(a, c0), min(b, c1)] for a, b in exons if b > c0 and a < c1]
        name = str(said.get("name") or said.get("label") or "").strip()
        if not name:
            raise ValueError("a transcript of the view's own needs a name, as it is to be drawn")
        return cls(name=name, chrom=str(said["chrom"]), start=exons[0][0], end=exons[-1][1],
                   strand=-1 if str(way) in ("-", "-1") else 1, exons=exons, cds=cds,
                   gene=str(said.get("gene") or ""), own=True)

    @classmethod
    def from_gtf(cls, path: str | Path, names: list[str] | None = None) -> list[Transcript]:
        """Every transcript of a GTF of one's own (a model of the mRNAs from reads, StringTie's
        or IsoQuant's output), or those it names; drawn beside the genome's genes."""
        from .genes import Annotation

        annotation = Annotation.from_gtf(path)
        if names:
            found = [annotation.transcript(n) for n in names]
            rows = [r for r in found if r is not None]
            if len(rows) < len(names):
                missing = [n for n, r in zip(names, found, strict=True) if r is None]
                raise ValueError(f"{Path(path).name} holds no transcript {', '.join(missing)}")
        else:
            rows = annotation.every()
            if len(rows) > MAX_FROM_GTF:
                raise ValueError(f"{Path(path).name} holds {len(rows):,} transcripts: name the ones "
                                 f"to draw (names: […]), {MAX_FROM_GTF} at most")
        made = [cls.of_row(r) for r in rows]
        for t in made:
            t.own = True  # a GTF of one's own: not what the genome says
        return made


def read_transcripts(said, genes=None, gtf=None) -> list[Transcript]:
    """The transcripts a view's file names, in the order they are given::

        transcripts:
          - Cdh5-201                      # of the genome's own genes, drawn in full
          - Cdh5-202
          - name: Cdh5 KC (reads)         # an mRNA of the view's own
            chrom: chr8
            strand: +
            exons: [[104837939, 104838146], [104839512, 104839734]]
            coding: [104839531, 104869630]
          - gtf: assembled.gtf            # every transcript of a GTF of one's own
            names: [MSTRG.42.3]           # or only these

    ``genes`` is the genome's annotation, in which a named transcript is looked up; ``gtf`` says
    how a ``gtf:`` entry is read (a host's: its data id to a list of transcripts), without one it
    is a file beside the view."""
    out: list[Transcript] = []
    for item in said or []:
        if isinstance(item, str):
            row = genes.transcript(item) if genes is not None else None
            if row is None:
                known = " (the genome's genes are not on this server yet)" if genes is None else ""
                raise ValueError(f"the genome knows no transcript {item!r}{known}: name one of its "
                                 "own (Cdh5-202), or say the exons of an mRNA of your own")
            out.append(Transcript.of_row(row))
        elif isinstance(item, dict) and item.get("gtf"):
            names = [str(n) for n in (item.get("names") or [])]
            found = gtf(str(item["gtf"]), names) if gtf is not None else Transcript.from_gtf(
                item["gtf"], names)
            out += list(found)
        elif isinstance(item, dict):
            out.append(Transcript.of_said(item))
        else:
            raise ValueError("a transcript is a name of the genome's own (Cdh5-202), an mRNA of "
                             "your own ({name, chrom, strand, exons}), or {gtf: …}")
    return out


class Boxes:
    """Stretches of the genome with a few words each (peaks, elements, anything with a start
    and an end): what a track of the kind ``boxes`` draws. Kept in memory, by chromosome."""

    def __init__(self, rows: list[tuple]):
        """``rows``: (chrom, start, end, label, score) with ``start`` 0-based and ``end`` not
        included (BED's way); label and score may be "" and None."""
        self.by_chrom: dict[str, list[dict]] = {}
        for chrom, start, end, label, score in rows:
            self.by_chrom.setdefault(str(chrom), []).append(
                {"start": int(start), "end": int(end), "label": str(label or ""), "score": score})
        for found in self.by_chrom.values():
            found.sort(key=lambda b: b["start"])

    def __len__(self) -> int:
        return sum(len(v) for v in self.by_chrom.values())

    @classmethod
    def from_rows(cls, rows: list) -> Boxes:
        """Stretches as a view's file says them, in the genome's own positions (one-based, both
        ends in): mappings ``{chrom, start, end, label, score}`` (the last two may be left out),
        or lists in that order."""
        made = []
        for row in rows:
            if isinstance(row, dict):
                chrom, start, end, label, score = row["chrom"], row["start"], row["end"], row.get("label"), row.get("score")
            else:
                chrom, start, end, *rest = row
                label, score = (rest[0] if rest else ""), (rest[1] if len(rest) > 1 else None)
            if int(end) < int(start):
                raise ValueError(f"a stretch ends after it starts ({chrom}:{start}-{end})")
            made.append((chrom, int(start) - 1, int(end), label or "", None if score is None else float(score)))
        return cls(made)

    @classmethod
    def from_bed(cls, text_or_path: str | Path) -> Boxes:
        """A BED file, or its text: chrom, start, end, and if there, name and score."""
        text = str(text_or_path)
        if "\n" not in text and "\t" not in text and Path(text).is_file():
            text = Path(text).read_text(encoding="utf-8")
        rows = []
        for line in text.splitlines():
            c = line.rstrip("\r").split("\t")
            if len(c) < 3 or line.startswith(("#", "track", "browser")):
                continue
            try:
                score = float(c[4]) if len(c) > 4 and c[4] not in ("", ".") else None
                rows.append((c[0], int(c[1]), int(c[2]), c[3] if len(c) > 3 and c[3] != "." else "", score))
            except ValueError:
                continue
        return cls(rows)

    def bed(self) -> str:
        return "".join(
            f"{chrom}\t{b['start']}\t{b['end']}\t{b['label'] or '.'}\t{'.' if b['score'] is None else b['score']}\n"
            for chrom, found in self.by_chrom.items() for b in found)

    def on(self, chrom: str) -> list[dict]:
        """The boxes of a chromosome (named with or without ``chr``), in order."""
        bare = str(chrom).removeprefix("chr")
        return next((v for k, v in self.by_chrom.items() if k.removeprefix("chr") == bare), [])


@dataclass
class Track:
    """One track. ``kind`` ``accessibility``: a model's accessibility per group (``store``),
    the others coloured against the group ``reference`` when the viewer opens (a group's id,
    ``"mean"`` or ``"above"``). ``draw``: ``"rows"`` (a row a group) or ``"band"`` (the compared
    group as a row, a thin band for each other). ``full_at``: the change at which the colour is
    full, as a ratio (2: twice or half as open; 8 for changes that go much further)."""

    id: str
    label: str
    kind: str = "accessibility"
    store: AccessibilityStore | None = None
    reference: str | None = None
    draw: str | None = None
    full_at: float | None = None
    #: of the kind ``boxes``: stretches with a few words, drawn as boxes, or (``draw``) as
    #: ``"arcs"`` (a bow from each stretch's start to its end: what is linked) or ``"points"``
    #: (a pin at each stretch's middle, taller for a higher score)
    boxes: Boxes | None = None


@dataclass
class Project:
    title: str
    genome: Genome
    tracks: list[Track] = field(default_factory=list)
    #: what the viewer opens with: ``gene`` and ``motifs`` (names or ids)
    start: dict = field(default_factory=dict)
    #: values per base, shown in the DNA a piece opens out into
    per_base: list[PerBase] = field(default_factory=list)
    #: stretches of the genome marked on every track, each with a few words:
    #: ``{"chrom": "chr6", "start": 17991550, "end": 17991970, "label": "intron stretch"}``
    annotations: list[dict] = field(default_factory=list)
    #: figures of this project by name: how a picture of it opens out (``picture.draw`` with
    #: ``figure=<name>``): ``{"context": …, "views": […], "dna": […], "overview": […], "show": […],
    #: "logos": […], "effect": true}``, stretches as [from, to] from the gene's start or as
    #: ``"chr6:17991186-17992335"``, tracks by their label, id or place
    figures: dict = field(default_factory=dict)
    #: named regions (an enhancer, a promoter): said once, drawn with their name in every figure,
    #: and what a figure may name instead of positions: name -> {chrom, start, end, label}
    regions: dict = field(default_factory=dict)
    #: the mRNAs the view draws in the gene row beside the genome's genes, or in the place of a
    #: gene's canonical transcript (``read_transcripts``)
    transcripts: list = field(default_factory=list)

    @classmethod
    def from_file(cls, path: str | Path) -> Project:
        """A project written as TOML::

            title = "BMP9 rescue"
            genome = "genomes/GRCm39"            # a folder, see Genome.from_folder
            [[tracks]]
            id = "lsec"
            label = "Sinusoidal endothelial cells"
            store = "lsec.zarr.zip"
            reference = "CTL"
            [start]
            gene = "Dll4"
            motifs = ["LHX2", "GATA4"]

        Paths are taken from the file's folder."""
        path = Path(path)
        if path.suffix in (".yaml", ".yml"):
            return cls.from_view(path)
        with open(path, "rb") as handle:
            spec = tomllib.load(handle)
        here = path.parent
        tracks = [
            Track(id=t["id"], label=t.get("label", t["id"]), kind=t.get("kind", "accessibility"),
                  store=AccessibilityStore(here / t["store"]) if t.get("store") else None,
                  reference=t.get("reference"), draw=t.get("draw"), full_at=t.get("full_at"))
            for t in spec.get("tracks", [])
        ]
        genome = Genome.from_folder(here / spec["genome"]) if spec.get("genome") else Genome(
            tracks[0].store.genome if tracks and tracks[0].store else "")
        per_base = [PerBase.load(here / b["file"], b.get("title")) for b in spec.get("per_base", [])]
        return cls(spec.get("title", path.stem), genome, tracks, spec.get("start", {}), per_base,
                   list(spec.get("annotations", [])))

    @classmethod
    def from_view(cls, path: str | Path, genome: str | Path | None = None) -> Project:
        """A saved view (``View.save``: ``<name>.chromatin.yaml`` with its tracks' stores beside
        it). Tracks named by a host's data id are left out: only the host opens those."""
        try:
            import yaml
        except ImportError:
            raise ImportError("reading a view's file needs PyYAML: pip install 'patinir[view]'") from None
        path = Path(path)
        spec = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        tracks = []
        for i, t in enumerate(spec.get("tracks") or []):
            if isinstance(t.get("boxes"), list):  # the stretches themselves, written in the file
                tracks.append(Track(f"track{i + 1}", t.get("label") or f"Stretches {i + 1}", kind="boxes",
                                    draw=t.get("draw"), boxes=Boxes.from_rows(t["boxes"])))
                continue
            if t.get("boxes") and not str(t["boxes"]).startswith("dat_"):
                tracks.append(Track(f"track{i + 1}", t.get("label") or Path(t["boxes"]).stem, kind="boxes",
                                    draw=t.get("draw"), boxes=Boxes.from_bed(path.parent / t["boxes"])))
                continue
            if not t.get("store"):
                continue
            store = AccessibilityStore(path.parent / t["store"])
            tracks.append(Track(f"track{i + 1}", t.get("label") or store.path.stem, store=store, reference=t.get("compare"),
                                draw=t.get("draw"), full_at=t.get("full_at")))
        name = spec.get("genome") or (tracks[0].store.genome if tracks else "")
        marks = [{**m, "start": int(m["start"]) - 1} for m in spec.get("annotations") or []]
        opened = Genome.from_folder(genome) if genome else Genome(name)
        return cls(spec.get("title") or path.stem, opened, tracks,
                   {"gene": spec["gene"]} if spec.get("gene") else {}, [], marks, dict(spec.get("figures") or {}),
                   read_regions(spec.get("regions")),
                   read_transcripts(spec.get("transcripts"), opened.genes,
                                    lambda f, names: Transcript.from_gtf(path.parent / f, names)))

    @classmethod
    def of_store(cls, store: str | Path, genome: str | Path | None = None, title: str | None = None) -> Project:
        """A project of one accessibility store, as ``patinir serve <store>`` opens it."""
        opened = AccessibilityStore(store)
        name = title or Path(store).name.removesuffix(".zip").removesuffix(".zarr")
        return cls(name, Genome.from_folder(genome) if genome else Genome(opened.genome),
                   [Track(id="model", label=name, store=opened)])

    def track(self, ident: str) -> Track | None:
        return next((t for t in self.tracks if t.id == ident), None)
