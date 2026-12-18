"""What the viewer opens: a genome and tracks on it."""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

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
    sequence: TwoBit | None = None
    motifs: list[Motif] = field(default_factory=list)

    @classmethod
    def from_folder(cls, folder: str | Path, name: str | None = None) -> Genome:
        """A genome kept as a folder: ``*.2bit`` its sequence, ``genes.npz`` its genes (made here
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
    if twobits:
        genome.sequence = TwoBit(twobits[0])
    for meme in sorted(root.glob("*.meme")):
        genome.motifs += read_meme(meme)
    return genome


@dataclass
class Track:
    """One track. ``kind`` ``accessibility``: a model's accessibility per group (``store``),
    the others coloured against the group ``reference`` when the viewer opens."""

    id: str
    label: str
    kind: str = "accessibility"
    store: AccessibilityStore | None = None
    reference: str | None = None


@dataclass
class Project:
    title: str
    genome: Genome
    tracks: list[Track] = field(default_factory=list)
    #: what the viewer opens with: ``gene`` and ``motifs`` (names or ids)
    start: dict = field(default_factory=dict)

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
        with open(path, "rb") as handle:
            spec = tomllib.load(handle)
        here = path.parent
        tracks = [
            Track(id=t["id"], label=t.get("label", t["id"]), kind=t.get("kind", "accessibility"),
                  store=AccessibilityStore(here / t["store"]) if t.get("store") else None,
                  reference=t.get("reference"))
            for t in spec.get("tracks", [])
        ]
        genome = Genome.from_folder(here / spec["genome"]) if spec.get("genome") else Genome(
            tracks[0].store.genome if tracks and tracks[0].store else "")
        return cls(spec.get("title", path.stem), genome, tracks, spec.get("start", {}))

    @classmethod
    def of_store(cls, store: str | Path, genome: str | Path | None = None, title: str | None = None) -> Project:
        """A project of one accessibility store, as ``patinir serve <store>`` opens it."""
        opened = AccessibilityStore(store)
        name = title or Path(store).name.removesuffix(".zip").removesuffix(".zarr")
        return cls(name, Genome.from_folder(genome) if genome else Genome(opened.genome),
                   [Track(id="model", label=name, store=opened)])

    def track(self, ident: str) -> Track | None:
        return next((t for t in self.tracks if t.id == ident), None)
