"""patinir: a genome viewer for chromatin landscapes.

A **project** is what the viewer opens: a genome (its genes, its sequence, a collection of
motifs) and tracks, the first kind being a model's accessibility per group of cells
(``store.AccessibilityStore``, made from a ChromatinHD model with ``chromatinhd.convert``).
``server.create_app`` serves the viewer on a project; ``server.create_router`` gives a host
(a lab notebook, a portal) the same pages and answers to mount under its own access rules.
"""

from .fasta import Fasta
from .genes import Annotation
from .motifs import Motif, read_meme, scan
from .peaks import peak_extent
from .project import Boxes, Genome, PerBase, Project, Track, Transcript, read_transcripts
from .store import AccessibilityStore
from .twobit import TwoBit
from .view import View

__all__ = ["AccessibilityStore", "Annotation", "Boxes", "Fasta", "Genome", "Motif", "PerBase", "Project", "Track", "Transcript", "TwoBit", "View", "peak_extent", "read_meme", "read_transcripts", "scan"]
