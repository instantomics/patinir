# patinir

A genome viewer for chromatin landscapes: how open the chromatin is along a locus, per group of
cells, with the genes, the motif sites and the sequence under it. Named after Joachim Patinir,
who painted wide landscapes seen from above.

The first thing it opens is the positional output of a [ChromatinHD](https://github.com/DeplanckeLab/ChromatinHD)
*diff* model: the plot ChromatinHD draws per gene, as something to move around in.

```bash
pip install "patinir[serve,picture,view]"
```

## A view, in Python

A view is built step by step in a script, and built again when something changes: tracks added
and removed, stretches marked, then saved, drawn or served.

```python
import patinir

view = patinir.View("Wnt2", chrom="chr6", tss=18030584, strand=-1, genome="GRCm39")
# numbers along the genome, groups x bases: a model's predictions for a sequence and variants
# of it, coverage, anything; the first group is what the others are compared with
view.add_track("Accessibility", values, groups=["Reference", "GATA swap"], start=17930579,
               changes=["", "17942483-17942484 TC>CT"], draw="rows", full_at=8)
view.add_track("Measured", store="lsec.zarr.zip", compare="CTL")   # a store that exists
view.add_boxes("Peaks", [("chr6", 17991550, 17991970, "intron peak")])   # stretches, as boxes
view.add_boxes("Links", [("chr6", 17991760, 18030584, "Wnt2 −86 %", -0.86)], draw="links")   # or "points"
view.region("E1", "chr6", 17991550, 17991969, "Wnt2 intron region")   # named once, drawn everywhere
view.mark("chr6", 17991550, 17991970, "intron stretch")
view.remove("Measured")

view.picture("wnt2.png", view=(30000, 95000))   # a PNG of a stretch (bases from the gene's start)
view.save("wnt2-variants", "out")               # out/wnt2-variants.chromatin.yaml and its stores
```

`patinir serve out/wnt2-variants.chromatin.yaml --genome genomes/GRCm39` opens it in the viewer.
The page's address keeps the place (`#gene=Wnt2&view=30000,95000`); `stretches=38250,39400;87450,88500`
opens it on those stretches side by side, as a picture's several views, and `dna=38780,38835`
with that piece opened into its bases.

**One drawing.** The page and the pictures are drawn by the same code (`frontend/src/draw.ts`):
in the browser on a canvas, and for a picture by Python handing the same data (`patinir.model`) to
the same code, run in a small JavaScript engine, which answers SVG (`picture.svg`); the PNG is
that SVG with the fonts this package carries. So a picture in a text and the page it opens
cannot differ. `pip install "patinir[picture]"` brings the engine and the SVG renderer.

A view's file can say a whole drawing without a script: its tracks (a store, or stretches written
in the file itself), marked stretches, and figures by name:

```yaml
title: Wnt2, the two regions
gene: Wnt2
tracks:
  - store: wnt2.accessibility.zarr.zip
    label: Predicted accessibility
    compare: reference
  - boxes:                                   # stretches written here (or a BED file's name)
      - {chrom: chr6, start: 17991186, end: 17992335, label: intron region}
    label: Regions
  - boxes: [{chrom: chr6, start: 17991760, end: 18030584, label: acts on Wnt2}]
    label: Links
    draw: arcs                               # a bow from start to end; points: a pin
regions:                                     # named once; every figure draws them with their names
  E1: {at: "chr6:17991550-17991969", label: Wnt2 intron region}
  E2: "chr6:17942437-17942777"
figures:
  regions:
    context: "chr6:17939085-18034885"
    views: [E1, E2]                          # a region by its name (shown with room around it), or positions
    dna: ["chr6:17991751-17991803"]
    motifs: [Erg]                            # their sites as a row, and as logos on the bases
    effect: true
```

A view that shows a named region is headed with its name, so the same name stands in every
figure and a text can refer to it. `draw: links` (first called `arcs`) draws each stretch as a
line from its start to its end on a level of its own, its words on it; the score says how much
(the line's thickness) and, below zero, that it is less (blue; above zero more, red).

`patinir.picture.svg(Project.from_view("x.chromatin.yaml", genome), "Wnt2", figure="regions")` draws it.

In the page each part (the stretch above, each view, each piece of bases) is zoomed with its −
and +, with Ctrl and the wheel or a pinch, and moved by dragging; the plain wheel scrolls the
page. A click in a view opens its bases there; pointing at a row says what it holds at that
place and the change from what it is compared with. Its address keeps the place:
`#gene=Wnt2&figure=<name>` opens a figure the view keeps under that name, `mode=open` the gene's
open stretches side by side, `motifs=Erg,GATA4` those motifs' sites.
`View.around(store, "Wnt2")` takes the gene's place from a store that has it; `view.layout()`
says where the rows are in the picture, in pixels, for whoever draws on it.

A picture can open out in steps, each fanning into the next: the genes over a wider stretch
(with some tracks as a quiet row each), several close views side by side, and a piece of each
view as its bases, with the boxes on them and what each variant changes:

```python
view.picture("wnt2.png", context=(-4300, 91500), overview=["accessibility", "regions"],
             view=[(38250, 39400), (87450, 88500)],      # two panels, same rows and scale
             show=["accessibility", "motifs"],           # the tracks the panels show (all when left out)
             dna=[(38780, 38835), (88030, 88125)],       # a piece of each panel, to the base
             logos=["Erg", "GATA4"],                     # those motifs as logos where they match the bases
             effect=True)                                # each row's change in its panel, as a number
```

A figure can be said once, under a name, and kept in the view's file (`figures:` there): then a
picture, a text and the page all show it by that name. Stretches may be the genome's own
positions, which stay right whichever start the gene is counted from:

```python
view.figure("regions", context="chr6:17939085-18034885", overview=[["measured", "predicted"], "regions"],
            views=["chr6:17991186-17992335", "chr6:17942086-17943135"], dna=["chr6:17991751-17991803"],
            logos=["Erg"], effect=True)
view.picture("wnt2.png", figure="regions")      # and the page: #figure=regions&gene=Wnt2
```

Two ids in a list of their own in `overview` (`[["measured", "predicted"], "regions"]`) are drawn
over each other in one row, each to its own top.

**A gene has one zero point**: its start in the genome's genes (the canonical transcript's),
whatever start each track's model took. So the same number of bases from the start is the same
place in every view of that gene; a genome without genes takes the first track's own start.

### Several peaks and DNA details in one figure

Pass the ordered intervals in `views` and the sequence intervals in `dna`.
Set `proportional=True` in `view.figure(...)` to give the panels one shared
bp scale. A 2 kb interval then occupies twice the width of a 1 kb interval.
By default the panels have equal widths where space permits.
A figure accepts up to 120 explicit views and 120 DNA intervals. Wide figures
scroll horizontally in the viewer. Exports include all columns. If two views
overlap, the DNA goes to the view with the greatest overlap, then the nearest
centre. Each DNA interval needs 8–400 bases inside its view.

Click a peak to move its nearest DNA detail. Shift-click to add another one.
Each detail can be zoomed or closed independently. **Keep** saves the intervals.

To set view widths from a signal, choose the rules in your analysis script.
For example, with bin edges in base pairs and comparable profiles across conditions,

```python
from patinir import peak_extent

left, right = peak_extent(
    edges, profiles, (start, end), threshold=cutoff, max_gap=200
)
flank = max(1000, int((right - left) / 2))
window = (left - flank, right + flank)
```

The helper keeps the original half-open interval and extends it along runs
above the cutoff in any profile. It bridges gaps of up to 200 bp in this
example. The script chooses the tracks, threshold, flanks and any boundaries
between neighbouring windows. Use the same window for every condition.

### Two mRNAs of one gene, and an annotation of your own

The gene row shows a gene's canonical transcript. Where that is not the mRNA you mean — a gene
whose two promoters are used by different cells, or one the reference has wrong — a view says
which transcripts to draw, each on a line of its own with its name:

```python
view.show_transcripts("Cdh5-201", "Cdh5-202")       # of the genome's own genes, both in full
view.add_transcript("Cdh5 KC (reads)", gene="Cdh5", chrom="chr8", strand="+",   # an mRNA of your own
                    exons=[(104837939, 104838146), (104839512, 104839734)],
                    coding=(104839531, 104869630))  # the start codon through the stop
view.add_transcripts_from_gtf("assembled.gtf", ["MSTRG.42.3"])     # or from a GTF of your own
```

or in the view's file:

```yaml
transcripts:
  - Cdh5-201                                 # a transcript of the genome's, by its name or id
  - Cdh5-202
  - name: Cdh5 KC (reads)                    # an mRNA of your own, drawn beside them
    gene: Cdh5
    chrom: chr8
    strand: +
    exons: [[104837939, 104838146], [104839512, 104839734]]
    coding: [104839531, 104869630]           # left out: an mRNA that makes no protein
  - gtf: assembled.gtf                       # every transcript of a GTF of your own
    names: [MSTRG.42.3]                      # or only these
```

The named reference transcripts replace the default canonical transcript. The first transcript
of the open gene supplies the landmarks on the ruler. Under the DNA, each overlapping transcript
of that gene gets its own annotation row. The same bases can be intronic in one transcript and
part of the 5′ UTR in another. Set `gene` on a custom model to include it in this comparison.
With no transcript selected, the DNA row follows the canonical transcript.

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
  when a stretch is looked at, from any motif file in MEME's format). A view can draw several
  transcripts of a gene, and mRNAs of its own, each on a line of its own.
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

### A portable figure with a linked cursor

For an ordered set of non-overlapping panels and one DNA detail per named element,
`patinir.explorer` exports the same proportional drawing as HTML or SVG. Several
elements may share one panel. Hover to trace a base, click to pin, drag a range
or use the arrow keys. On a touchscreen, swipe to pan and pinch to zoom around
the point between your fingers. Tap to pin a base. Hold for half a second and
drag to select a range. The HTML runs offline.

```python
from patinir.model import model
from patinir.explorer import render

m = model(project, gene, figure="combined", bins=3600)
# sequence covers m["context"] in transcription order, including gaps between panels.
fig = render(m, sequence=sequence, comparisons=[
    dict(track="atac", groups=["a", "b"], title="ATAC", labels=["A", "B"], limits=[5])
])
fig.save("locus.html")
fig.save("locus.svg")
```

Define windows, merges, comparisons and statistics in your analysis script.
All offsets are zero-based, half-open and relative to the TSS in transcription order.
Optional inputs to `render` include

- `scale_breaks=[3]` starts a new scale at the fourth panel. Supply two limits per
  comparison in that case. Its optional `changes` maps element names to signed percentages.
- `conservation=dict(name="Score", label="alignment", bin=25, scores=scores)`
  takes one signed value per context base. Use `None` for missing bases.
- `links=dict(labels=["RNA", "Odds ratio"], data=[dict(a=300, b=500, label="1.7")])`
  connects supplied intervals to the TSS.
- `profiles=dict(title="Tn5", labels=["A", "B"], rows=["Day 1"], limit=1, data=data)`
  maps each element name in `data` to `dict(a=..., b=..., profile=..., counts=...)`.
  Supply two arrays per row in label order, one value per base in the interval.
  Counts are optional and used only for the readout.
- `theme=dict(accent="#00766f", window_colors={1: "#654487"}, alternatives=0.28)`
  sets the default and per-panel colours and opacity of alternative PWM letters.
  Only use trusted HTML for optional `notes_html`.

The HTML toolbar includes **Edit** for element columns, signal rows, motif
tracks, guides and genes. Use `pinned_genes=["GeneA", "GeneB"]` to prioritise
full labels. The remaining genes share available space. Filtering leaves the
data and window boundaries intact, including windows shared by several elements.

For switchable axes, replace the comparison's `limits` with an ordered
`scales` mapping. Use the same choice names in each switchable comparison.
The first choice is used in the SVG. For example, for two panels

```python
scales = {
    "Local linear": dict(local=True, limits=[2, 6]),
    "Shared linear": dict(limits=[6], ticks=[3]),
    "Shared symlog": dict(limits=[6], symlog=0.2, ticks=[0.2, 1]),
}
```

All limits and tick labels are in original units. The symlog transform is
`sign(x) * log1p(abs(x) / c)`, with `c` supplied as `symlog`. Choose limits
and constants in the analysis script. The viewer keeps them fixed when
hiding tracks. A host may listen for `patinir-change` and dispatch
`patinir-restore` with the saved `detail.state` as its detail.
