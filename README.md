# patinir

A genome viewer for chromatin landscapes: how open the chromatin is along a locus, per group of
cells, with the genes, the motif sites and the sequence under it. Named after Joachim Patinir,
who painted wide landscapes seen from above.

The first thing it opens is the positional output of a [ChromatinHD](https://github.com/DeplanckeLab/ChromatinHD)
*diff* model: the plot ChromatinHD draws per gene, as something to move around in.

## What it shows

- **The change**, a row a group: where it is more open (red) or less open (blue) than the group
  you compare it with: the difference filled in full colour (at 2-fold), the landscape itself
  a pale shape and a hairline.
- **Changes along an axis** (a position in the lobule, a time): when a model's groups are steps
  along one, a row shows the trend from its low end to its high end, over a band in which the
  colour runs continuously along the axis.
- **Along the whole chromosome**: from one gene's surroundings out to the chromosome and back,
  read at the zoom that fits (a few milliseconds a look).
- **The largest changes in the genome**, as a list to jump from: you need not know the gene
  beforehand.
- **Genes** (each one's canonical transcript, exons and coding parts) and **motif sites** (scanned
  when a stretch is looked at, from any motif file in MEME's format).
- **The DNA of a piece**: click a place and it opens out below the tracks, as the stretches open
  out of the genes: its bases and every motif with a site on them, and, where the project has
  a table of values per base (an importance from AlphaGenome or another model), each base's
  letter as tall as it counts; a row in the tracks shows where such bases are.
- **Along the chromosome** around a gene, or **only its open stretches** side by side, as
  ChromatinHD's own figures do; both zoom and move.
- Several models at once: each is a track with its own groups and its own scale.

## From a ChromatinHD model to the viewer

```bash
# once per genome: a folder with its sequence, its genes and a motif collection
mkdir -p genomes/GRCm39 && cd genomes/GRCm39
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.2bit   # or <name>.fa with its .fa.fai
curl -O https://ftp.ensembl.org/pub/release-110/gtf/mus_musculus/Mus_musculus.GRCm39.110.gtf.gz
cp <JASPAR or HOCOMOCO in MEME's format> motifs.meme
patinir genes Mus_musculus.GRCm39.110.gtf.gz genes.npz

# a model's output as one file (5,600 genes x 3 groups: 150 MB, half a minute)
patinir convert chromatinhd <model>/scoring/regionpositional lsec.zarr.zip \
    --genome GRCm39 --genes genomes/GRCm39/genes.npz --labels '{"KO_PBS": "Lhx2 KO + PBS"}'

patinir serve lsec.zarr.zip --genome genomes/GRCm39      # http://127.0.0.1:8765
```

Several models, and what the viewer opens with, are a project file (`patinir serve project.toml`):

```toml
title = "BMP9 rescue"
genome = "genomes/GRCm39"

[[tracks]]
id = "lsec"
label = "Sinusoidal endothelial cells"
store = "lsec.zarr.zip"
reference = "CTL"            # the group the others are coloured against ("above": each against the row above it)

[start]
gene = "Dll4"
motifs = ["LHX2", "GATA4"]

[[per_base]]                 # values per base: an .npz of chrom, start, values (bases x tracks), names
file = "importance/Wnt2.npz"
title = "AlphaGenome: how much each base counts for Wnt2's expression"
```

A place in the viewer is its address: `#gene=Dll4&view=-12000,8000&mode=open&motifs=MA0700.3`.

## The store

`<name>.zarr.zip`: a zarr store kept as its zip, written once, read by parts
(`patinir.AccessibilityStore`).

- `values`: windows x groups x positions (float32: what ChromatinHD draws, insertions per 100
  cells per 100 bp, not its logarithm); the attributes say which window is which gene and
  where, the groups, the step and the window around a gene's start.
- `along/<chromosome>/<bin size>/`: the same landscape by place in the genome, in bins of
  200 bp and then four times wider each level, so any stretch of any length is one read
  (`along`), and the largest changes between two groups are one query (`changes`). Where two
  genes' windows overlap, a place belongs to the nearer gene. Nothing is averaged: a bin keeps
  the model's own values at two of its positions, the most open one and the one where the
  groups differ most; close up, the viewer shows every value the model gave.

## In another application

`patinir.server.create_router(project_of, frame_ancestors=...)` gives a host the viewer's page
and its answers to mount under a path of its own; `project_of` is the host's FastAPI dependency
that checks who asks and gives the project. The page asks for everything beside its own
address, so the path does not matter as long as it ends in a slash.

## Working on it

```bash
uv venv && uv pip install -e ".[dev]"
.venv/bin/python -m pytest -q && .venv/bin/ruff check src tests
cd frontend && npm install && npm run build      # writes src/patinir/web
```
