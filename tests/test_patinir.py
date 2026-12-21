"""What someone does with patinir, start to end, on a genome small enough to write here."""

import gzip
import struct

import numpy as np
from fastapi.testclient import TestClient

import patinir
from patinir import Annotation, Fasta, Genome, Motif, Project, Track, TwoBit, scan
from patinir import store as stores
from patinir.server import create_app
from patinir.store import AccessibilityStore

CODE = {"T": 0, "C": 1, "A": 2, "G": 3}


def write_twobit(path, chromosomes: dict[str, str]) -> None:
    """A .2bit file of these chromosomes (N where a base is missing)."""
    records = []
    for sequence in chromosomes.values():
        blocks, start = [], None
        for i, base in enumerate(sequence + "A"):
            if base == "N" and start is None:
                start = i
            elif base != "N" and start is not None:
                blocks.append((start, i - start))
                start = None
        padded = sequence.replace("N", "T") + "T" * (-len(sequence) % 4)
        packed = bytes(
            (CODE[padded[i]] << 6) | (CODE[padded[i + 1]] << 4) | (CODE[padded[i + 2]] << 2) | CODE[padded[i + 3]]
            for i in range(0, len(padded), 4))
        records.append(struct.pack("<II", len(sequence), len(blocks)) + b"".join(struct.pack("<I", s) for s, _ in blocks)
                       + b"".join(struct.pack("<I", n) for _, n in blocks) + struct.pack("<II", 0, 0) + packed)
    offset = 16 + sum(1 + len(name) + 4 for name in chromosomes)
    with open(path, "wb") as handle:
        handle.write(struct.pack("<IIII", 0x1A412743, 0, len(chromosomes), 0))
        for name, record in zip(chromosomes, records):
            handle.write(bytes([len(name)]) + name.encode() + struct.pack("<I", offset))
            offset += len(record)
        handle.write(b"".join(records))


def test_a_stretch_of_a_genome_and_the_motif_sites_in_it(tmp_path):
    rng = np.random.default_rng(1)
    letters = "".join(rng.choice(list("ACGT"), 3000))
    letters = letters[:1000] + "GGGTATAAAAGG" + letters[1012:2000] + "NNNNN" + letters[2005:2500] + "CCTTTTATACCC" + letters[2512:]
    write_twobit(tmp_path / "tiny.2bit", {"chr1": letters, "chr2": "ACGTACGTAC"})
    genome = TwoBit(tmp_path / "tiny.2bit")
    assert genome.chromosomes == {"chr1": 3000, "chr2": 10}
    assert genome.sequence("chr1", 995, 1017) == letters[995:1017]
    assert genome.sequence("1", 1998, 2007) == letters[1998:2007]  # a name without chr, and no base there
    assert genome.sequence("chr2", 7, 13) == "TAC" + "NNN"  # beyond its end

    # the same genome as a lab keeps it, a FASTA with its index (lines of 60), reads the same
    with open(tmp_path / "tiny.fa", "w") as fasta, open(tmp_path / "tiny.fa.fai", "w") as index:
        for name, sequence in {"chr1": letters, "chr2": "ACGTACGTAC"}.items():
            fasta.write(f">{name}\n")
            index.write(f"{name}\t{len(sequence)}\t{fasta.tell()}\t60\t61\n")
            fasta.write("".join(sequence[i:i + 60].lower() + "\n" for i in range(0, len(sequence), 60)))
    lab = Fasta(tmp_path / "tiny.fa")
    assert lab.chromosomes == genome.chromosomes
    for chrom, start, end in [("chr1", 995, 1017), ("1", 1998, 2007), ("chr2", 7, 13), ("chr1", 0, 3000)]:
        assert lab.sequence(chrom, start, end) == genome.sequence(chrom, start, end)

    perfect = np.full((12, 4), 0.001)
    for i, base in enumerate("GGGTATAAAAGG"):
        perfect[i, "ACGT".index(base)] = 0.997
    at, strands, _ = scan(genome.codes("chr1", 0, 3000), Motif("M1", "TATA", perfect), p=1e-6, background=np.full(4, 0.25))
    assert at.tolist() == [1000, 2500] and strands.tolist() == [1, -1]  # the second on the other strand


def test_a_model_is_opened_in_the_viewer(tmp_path):
    gtf = tmp_path / "genes.gtf.gz"
    with gzip.open(gtf, "wt") as handle:
        for line in [
            'chr1\tx\ttranscript\t1001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "Abc1"; gene_biotype "protein_coding"; tag "Ensembl_canonical";',
            'chr1\tx\texon\t1001\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
            'chr1\tx\tCDS\t1101\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
            'chr1\tx\ttranscript\t5001\t6000\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "Abd2"; gene_biotype "lncRNA"; tag "Ensembl_canonical";',
        ]:
            handle.write(line + "\n")
    genes = Annotation.from_gtf(gtf)
    genes.save(tmp_path / "genes.npz")
    genes = Annotation.load(tmp_path / "genes.npz")
    assert genes.gene("abc1")["tss"] == 1000 and genes.gene("G2")["tss"] == 6000
    assert [t["name"] for t in genes.overlapping("1", 900, 5500)] == ["Abc1", "Abd2"]

    groups = [{"id": "a", "label": "Control", "cells": 10}, {"id": "b", "label": "Knock-out", "cells": 12}]
    values = np.random.default_rng(0).random((2, 2, 41)).astype(np.float32)
    where = [{"id": "G1", "symbol": "Abc1", "chrom": "chr1", "start": 0, "end": 2000, "tss": 1000, "strand": 1},
             {"id": "G2", "symbol": "Abd2", "chrom": "chr1", "start": 5000, "end": 7000, "tss": 6000, "strand": -1}]
    path = stores.write(tmp_path / "model.zarr.zip", zip(where, values), n_windows=2, genome="tiny", groups=groups,
                        step=50, window=(-1000, 1000), unit="insertions per 100 cells per 100 bp")
    # the same groups as steps along an axis keep its name and their places
    along = [{**g, "position": float(i)} for i, g in enumerate(groups)]
    axis = {"label": "Time", "low": "before", "high": "after"}
    timed = stores.write(tmp_path / "timed.zarr.zip", zip(where, values), n_windows=2, genome="tiny", groups=along,
                         step=50, window=(-1000, 1000), unit="x", axis=axis)
    assert AccessibilityStore(timed).axis == axis and AccessibilityStore(timed).groups[1]["position"] == 1.0
    opened = AccessibilityStore(path)
    assert len(opened) == 2 and opened.index("abd2") == 1 and np.array_equal(opened.values(1), values[1])
    # by place in the genome: the model's own values, the second gene's the other way round
    at, got = opened.exact("chr1", 5000, 7001)
    assert at.tolist() == list(range(5000, 7001, 50)) and np.array_equal(got, values[1][:, ::-1].T)
    far = opened.along("chr1", 0, 7001, bins=10)  # too long to show them all: bins, each a real position
    assert far["level"] == 800 and set(far["open_at"].tolist()) <= set(range(0, 7001, 50))
    top = opened.changes("b", "a", fold=1.05, limit=3)[0]
    assert top["gene"] in ("Abc1", "Abd2") and top["start"] <= top["at"] < top["end"]

    project = Project("Trial", Genome("tiny", genes=genes), [Track("model", "Trial", store=opened, reference="a")])
    client = TestClient(create_app(project))
    about = client.get("/api/project").json()
    assert about["tracks"][0]["groups"] == groups and about["start"] == {"gene": "Abc1"}
    assert [g["name"] for g in client.get("/api/search", params={"q": "ab"}).json()] == ["Abc1", "Abd2"]
    locus = client.get("/api/locus", params={"gene": "abd2"}).json()
    assert (locus["tss"], locus["strand"], locus["tracks"][0]["track"]) == (6000, -1, "model")
    window = client.get("/api/tracks/model/window", params={"gene": "G2"}).json()
    assert window["shape"] == [2, 41] and len(window["values"]) == 440  # 2 x 41 float32 as base64
    stretch = client.get("/api/tracks/model/along", params={"chrom": "chr1", "start": 0, "end": 2001}).json()
    assert stretch["level"] == 0 and stretch["groups"] == 2
    assert client.get("/api/tracks/model/changes", params={"group": "b", "reference": "a"}).status_code == 200
    assert client.get("/api/locus", params={"gene": "nothing"}).status_code == 404
    # what the page draws the place from, itself: the stretches, each track's values over each
    made = client.get("/api/model", params={"gene": "Abc1", "view": "-400,-100;100,400", "pad": 0}).json()
    assert made["panels"] == [[-400, -100], [100, 400]] and len(made["tracks"][0]["panels"]) == 2
    # a value a base (an importance) of a short piece, for the DNA a piece opens out into
    from patinir import PerBase
    project.per_base.append(PerBase("How much a base counts", "chr1", 900, np.arange(400, dtype=np.float32).reshape(200, 2), ["one", "two"]))
    per = client.get("/api/bases", params={"chrom": "chr1", "start": 890, "end": 910}).json()
    assert [t["label"] for t in per["tracks"]] == ["one", "two"] and per["largest"] == 399.0
    page = client.get("/")
    assert "frame-ancestors 'self'" in page.headers["content-security-policy"]


def test_a_view_is_built_in_python_and_saved(tmp_path):
    """Tracks added and removed, a stretch marked, then a picture and the view's file: what a
    script does, and does again when something changes."""
    from patinir import View
    from patinir.project import Project

    rng = np.random.default_rng(2)
    values = rng.random((3, 4000)).astype(np.float32)
    values[1, 1900:2100] *= 0.2  # the first variant closes the gene's start
    view = View("Abc1", chrom="chr1", tss=5000, strand=-1, genome="tiny", title="Variants of Abc1")
    view.add_track("Accessibility", values, groups=["Reference", "GG>CC", "site off"], start=3000,
                   changes=["", "4501-4502 GG>CC", "4601 A>T"], full_at=8)
    view.add_track("RNA", values * 2, groups=["Reference", "GG>CC", "site off"], start=3000, draw="band")
    view.add_track("A model the host keeps", data="dat_abc")
    view.add_boxes("Peaks", [("chr1", 4400, 4600, "a peak", 3.0), ("chr1", 5200, 5300, "another", 1.0)])
    view.mark("chr1", 4501, 4502, "the change").remove("RNA")
    assert [t["id"] for t in view.tracks] == ["accessibility", "a-model-the-host-keeps", "peaks"]

    png = view.picture(tmp_path / "abc1.png", view=(-800, 800))
    assert png[:8] == b"\x89PNG\r\n\x1a\n" and (tmp_path / "abc1.png").stat().st_size == len(png)
    rows = view.layout(view=(-800, 800))["rows"]
    assert [r.get("group") or r["what"] for r in rows] == ["reference", "gg-cc", "site-off", "boxes"]
    # two close views side by side, opening out of the stretch that holds both
    opened = view.layout(view=[(-700, -300), (300, 700)], overview=["accessibility"], show=["accessibility"])
    assert [p["from"] for p in opened["panels"]] == [-700, 300] and opened["context"]["to"] == 700
    assert [r.get("group") or r["what"] for r in opened["rows"]] == ["reference", "gg-cc", "site-off", "overview"]
    # two places that are linked, as a bow; the change of each row as a number
    view.add_boxes("Links", [("chr1", 4450, 5000, "linked", -0.4)], draw="links")
    assert view.layout(view=(-800, 800), effect=True)["rows"][-1]["what"] == "arcs"
    view.remove("Links")
    # a region named once: a figure names it instead of positions, and every drawing has its row
    view.region("E1", "chr1", 4301, 4700, "the near one")
    named = view.layout(view=["E1"])
    shown = named["panels"][0]  # the region (301 to 701 from the start, the other strand) with room around it
    assert shown["from"] < 301 and shown["to"] > 701 and named["rows"][-2]["what"] == "regions"
    # a figure said once, under a name, with the genome's own positions: the view's file keeps it
    view.figure("two", views=["chr1:4301-4700", "chr1:5301-5700"], overview=[["accessibility"]], show=["accessibility"])
    assert [p["from"] for p in view.layout(figure="two")["panels"]] == [-699, 301]  # the gene reads the other strand

    # the same as SVG, sharp at any size, its letters inside it
    from patinir.picture import svg

    vector = svg(view.project(), "Abc1", figure="two")[0]
    assert vector.startswith("<svg ") and "@font-face" in vector and "data:image/png;base64," in vector
    # a picture needs no web server: a script's environment has the picture's packages only
    import subprocess
    import sys

    alone = "import sys, patinir.picture, patinir.model, patinir.places; assert 'fastapi' not in sys.modules"
    assert subprocess.run([sys.executable, "-c", alone], check=False).returncode == 0
    saved = view.save("Abc1 variants", tmp_path)
    assert saved.name == "abc1-variants.chromatin.yaml" and (tmp_path / "abc1-variants.accessibility.zarr.zip").is_file()
    again = Project.from_file(saved)  # what the viewer opens: the track with its store, the mark
    assert [(t.label, t.kind) for t in again.tracks] == [("Accessibility", "accessibility"), ("Peaks", "boxes")]
    assert (again.tracks[0].full_at, len(again.tracks[0].store.groups)) == (8, 3)
    assert again.tracks[1].boxes.on("1") == [{"start": 4399, "end": 4600, "label": "a peak", "score": 3.0},
                                             {"start": 5199, "end": 5300, "label": "another", "score": 1.0}]
    assert again.annotations == [{"chrom": "chr1", "start": 4500, "end": 4502, "label": "the change"}]
    assert again.figures["two"]["show"] == ["Accessibility"]  # in the file a track goes by its label
    assert again.regions["E1"] == {"chrom": "chr1", "start": 4301, "end": 4700, "label": "the near one"}
    edits = again.tracks[0].store.about["source"]["variants"]
    assert [v["edits"] for v in edits] == [[[4500, "G", "C"], [4501, "G", "C"]], [[4600, "A", "T"]]]


def test_two_mrnas_of_a_gene_are_drawn_apart(tmp_path):
    """A gene whose two promoters are used by different cells: both of the genome's transcripts
    drawn in full, and beside them an mRNA of one's own, from reads the annotation has wrong."""
    from patinir import View
    from patinir.model import model

    lines = [
        'chr1\tx\ttranscript\t1001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; transcript_name "Abc1-201"; gene_name "Abc1"; gene_biotype "protein_coding"; tag "Ensembl_canonical";',
        'chr1\tx\texon\t1001\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
        'chr1\tx\texon\t2001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
        'chr1\tx\tCDS\t2001\t2900\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
        # the second promoter, as the annotation has it: it breaks off in the first intron
        'chr1\tx\ttranscript\t1501\t1800\t.\t+\t.\tgene_id "G1"; transcript_id "T2"; transcript_name "Abc1-202"; gene_name "Abc1"; gene_biotype "protein_coding";',
        'chr1\tx\texon\t1501\t1800\t.\t+\t.\tgene_id "G1"; transcript_id "T2";',
    ]
    folder = tmp_path / "genome"
    folder.mkdir()
    (folder / "genes.gtf").write_text("\n".join(lines) + "\n")
    write_twobit(folder / "tiny.2bit", {"chr1": "ACGT" * 750})
    genes = Annotation.from_gtf(folder / "genes.gtf")
    assert [t["transcript"] for t in genes.transcripts_of("Abc1")] == ["Abc1-201", "Abc1-202"]
    assert genes.transcript("abc1-202")["start"] == 1500 and genes.transcript("T2")["end"] == 1800

    view = View("Abc1", chrom="chr1", tss=1000, strand=1, genome="tiny", genes=folder)
    view.add_track("Accessibility", np.zeros((1, 3000), dtype=np.float32), groups=["Control"], start=500)
    def labels():
        piece = model(view.project(), "Abc1", view=(400, 900), dna=(500, 540), bins=600)
        return [(row["label"], row["found"][0]) for row in piece["on_pieces"]]

    assert labels() == [("In Abc1", [[0, 39, "intron"]])]
    view.show_transcripts("Abc1-201", "Abc1-202")
    # what the reads say: the second promoter's exon, spliced into the first one's last exon
    view.add_transcript("Abc1 KC (reads)", gene="Abc1", chrom="chr1", strand="+",
                        exons=[(1501, 1800), (2001, 3000)], coding=(2001, 2900))
    drawn = model(view.project(), "Abc1", view=(0, 2000), bins=600)["genes"]
    # the gene's canonical transcript is not drawn twice: the named ones stand in its place
    assert [g["name"] for g in drawn] == ["Abc1-201", "Abc1-202", "Abc1 KC (reads)"]
    assert [g["opened"] for g in drawn] == [True, False, False]   # the first stands for the gene
    assert [g.get("own") for g in drawn] == [False, False, True]  # drawn as an mRNA, not a gene
    assert drawn[1]["a"] == 500 and drawn[1]["b"] == 800          # where the annotation breaks off
    assert drawn[2]["exons"] == [[500, 800], [1000, 2000]] and drawn[2]["cds"] == [[1000, 1900]]

    # Reordering the same transcripts only reorders their annotations.
    expected = [("Abc1-201", [[0, 39, "intron"]]),
                ("Abc1-202", [[0, 39, "exon (no protein)"]]),
                ("Abc1 KC (reads)", [[0, 39, "5′ UTR"]])]
    assert labels() == expected
    view.transcripts.reverse()
    assert labels() == expected[::-1]
    view.transcripts.reverse()

    saved = view.save("abc1 mrnas", tmp_path)
    again = Project.from_view(saved, genome=folder)
    assert [(t.name, t.own) for t in again.transcripts] == [
        ("Abc1-201", False), ("Abc1-202", False), ("Abc1 KC (reads)", True)]
    # a GTF of one's own brings its transcripts in, named as it names them
    assert [t.name for t in patinir.Transcript.from_gtf(folder / "genes.gtf", ["Abc1-202"])] == ["Abc1-202"]

