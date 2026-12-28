"""What a drawing of a place is made of: everything the one drawing code (``frontend/src/draw.ts``)
needs to draw a view or a figure, gathered here once, as plain values. The page asks for it
(``api/model``) and draws it in the browser; ``picture`` hands the same to the same code to make
the picture for a text. So the drawing has one source, and Python keeps what it is good at:
reading the stores, the genome, the motifs, and saying which figure is meant.

Everything along the genome is counted in bases from the gene's start, in its direction.
"""

from __future__ import annotations

import base64
import math
import re
from typing import Any

import numpy as np

from .project import Project, Transcript

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _transcript_parts(t: Transcript, pieces: list[dict], strand: int) -> list[list]:
    """Runs of equal annotation in display order. UTR polarity follows the transcript."""
    first = min((a for a, _ in t.cds), default=None)
    last = max((b for _, b in t.cds), default=None)

    def part(pos: int) -> str:
        if not t.start <= pos < t.end:
            return ""
        if not any(a <= pos < b for a, b in t.exons):
            return "intron"
        if first is None or last is None:
            return "exon (no protein)"
        if any(a <= pos < b for a, b in t.cds):
            return "coding"
        before = pos < first if t.strand == 1 else pos >= last
        return "5′ UTR" if before else "3′ UTR"

    out = []
    for q in pieces:
        positions = range(q["start"], q["end"])
        runs = []
        for i, pos in enumerate(positions if strand == 1 else reversed(positions)):
            kind = part(pos)
            if not kind:
                continue
            if runs and runs[-1][1] == i - 1 and runs[-1][2] == kind:
                runs[-1][1] = i
            else:
                runs.append([i, i, kind])
        out.append(runs)
    return out


def _spans(value) -> list[tuple[float, float]]:
    """One (from, to) or several of them, as a list in the order they lie."""
    if value is None:
        return []
    if len(value) == 2 and all(isinstance(x, (int, float)) for x in value):
        value = [value]
    return sorted((float(min(x)), float(max(x))) for x in value)


def _stretch(value, tss: int, strand: int) -> tuple[float, float]:
    """A stretch as a figure says it: (from, to) in bases from the gene's start, or the genome's own
    positions ``chr6:17,991,186-17,992,335`` (one-based, both ends in)."""
    if isinstance(value, str):
        found = re.fullmatch(r"\s*(?:[\w.]+:)?\s*([\d,]+)\s*[-–]\s*([\d,]+)\s*", value)
        if found is None:
            raise ValueError(f"{value!r} is not a stretch: [from, to] from the gene's start, or chr6:17991186-17992335")
        first, last = sorted(int(x.replace(",", "")) for x in found.groups())
        return (first - 1 - tss, last - tss) if strand == 1 else (tss - last + 1, tss - first + 2)
    a, b = value
    return float(min(a, b)), float(max(a, b))


def _placed(project: Project, value, tss: int, strand: int, kind: str) -> tuple[float, float]:
    """A stretch as it may be said: (from, to), the genome's own positions, or the name of a region
    the project has. A region named as a view is shown with room around it (it takes the middle
    third); as bases it is itself, or its middle when it is long."""
    if isinstance(value, str) and value.strip() in project.regions:
        r = project.regions[value.strip()]
        a, b = _stretch(f"{r['chrom']}:{r['start']}-{r['end']}", tss, strand)
        if kind == "view":
            room = max(b - a, (600 - (b - a)) / 2)
            return a - room, b + room
        if kind == "dna" and b - a > 400:
            return (a + b) / 2 - 40, (a + b) / 2 + 40
        return a, b
    if isinstance(value, str) and re.fullmatch(r"\s*-?[\d.]+\s*,\s*-?[\d.]+\s*", value):
        a, b = (float(x) for x in value.split(","))
        return min(a, b), max(a, b)
    if isinstance(value, str) and not re.search(r"\d\s*[-–]\s*[\d,]", value):
        raise ValueError(f"no region {value.strip()!r} in this view (it names: {', '.join(project.regions) or 'none'})")
    return _stretch(value, tss, strand)


def _listed(value) -> list | None:
    """One stretch or several, as a list (None stays None)."""
    if value is None:
        return None
    one = isinstance(value, str) or (len(value) == 2 and all(isinstance(x, (int, float)) for x in value))
    return [value] if one else list(value)


def figure_how(project: Project, gene: str, said: dict) -> dict:
    """A figure as a view's file says it (``Project.figures``), as ``draw`` takes it."""

    def track(ref) -> str:
        for t in project.tracks:
            if ref == t.id or str(ref).strip().lower() == t.label.lower():
                return t.id
        if str(ref).isdigit() and 1 <= int(ref) <= len(project.tracks):
            return project.tracks[int(ref) - 1].id
        raise ValueError(f"no track {ref!r} in this view (a track's label, id or place: 1 is the first)")

    def stretches(value) -> list:
        # as they were said (positions, or a region's name): ``model`` counts them from the gene's start
        return _listed(value) or []

    unknown = set(said) - {"gene", "context", "views", "view", "dna", "overview", "show", "logos", "effect", "motifs", "proportional"}
    if unknown:
        raise ValueError(f"a figure does not take {', '.join(sorted(unknown))}")
    how: dict[str, Any] = {"effect": bool(said.get("effect")), "proportional": bool(said.get("proportional"))}
    if said.get("views") or said.get("view"):
        how["view"] = stretches(said.get("views") or said["view"])
    if said.get("context"):
        how["context"] = stretches(said["context"])[0]
    if said.get("dna"):
        how["dna"] = stretches(said["dna"])
    if said.get("overview"):
        over = said["overview"]
        how["overview"] = True if over in (True, "all") else [
            [track(x) for x in row] if isinstance(row, (list, tuple)) else track(row) for row in over]
    if said.get("show"):
        how["show"] = [track(x) for x in said["show"]]
    if said.get("logos"):
        how["logos"] = [str(x) for x in said["logos"]]
    if said.get("motifs"):
        how["motifs"] = [str(x) for x in said["motifs"]]
    return how


def _b64(values: np.ndarray) -> str:
    return base64.b64encode(np.ascontiguousarray(values, dtype="<f4").tobytes()).decode()


def open_stretches(project: Project, gene: str) -> list[tuple[float, float]]:
    """The stretches of a gene's window where some group of some track is open, and the gene's
    start: what *open stretches only* shows, side by side. A place is open when its most open group
    reaches a fifth of the track's top there (0.6 at least); stretches nearer than 1 kb are one."""
    from .places import locus as locus_of
    from .store import sample_positions

    where = locus_of(project, gene)
    tss, strand = int(where["tss"]), int(where["strand"])
    low, high = float(min(where["window"])), float(max(where["window"]))
    runs: list[tuple[float, float]] = [(-1000.0, 1000.0)]
    for t in project.tracks:
        i = t.store.index(gene) if t.store is not None else None
        if i is None:
            continue
        at = (sample_positions(t.store.region(i), t.store.window, t.store.step) - tss) * strand
        most = t.store.values(i).max(axis=0)
        order = np.argsort(at)
        at, most = at[order], most[order]
        on = most >= max(0.6, 0.2 * float(most.max(initial=0)))
        edges = np.flatnonzero(np.diff(np.r_[False, on, False].astype(np.int8)))
        runs += [(float(at[s]) - 400, float(at[e - 1]) + 400) for s, e in zip(edges[::2], edges[1::2], strict=True)]
    out: list[list[float]] = []
    for a, b in sorted(runs):
        a, b = max(low, a), min(high, b)
        if b <= a:
            continue
        if out and a - out[-1][1] < 1000:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def model(project: Project, gene: str, *, view=None, ref: dict[str, str] | None = None,
          draw: dict[str, str] | None = None, full: dict[str, float] | None = None, annotations: list[dict] | None = None,
          context=None, dna=None, overview=None, show: list[str] | None = None, effect: bool = False,
          logos: list[str] | None = None, figure: str | dict | None = None, bins: int = 1000, pad: float = 0.0,
          motifs: list[str] | None = None, open: bool = False, proportional: bool = False) -> dict:
    """A place of a project as the drawing code takes it. What may be said is what a figure may
    say (``picture.draw``): ``view`` (one stretch or several), ``context``, ``overview``, ``show``,
    ``dna``, ``logos``, ``effect``, or ``figure`` (one the project keeps by name); ``ref``, ``draw``
    and ``full`` per track id. ``bins``: how many columns the whole drawing has for its tracks;
    ``pad``: how much of each stretch's width is read beyond its ends, so a move shows at once.
    ``motifs`` (names or ids): their sites as a row each over the views, and as logos on the bases.
    ``open``: the views are the gene's open stretches, laid end to end (``joined``), each read whole."""
    from .places import _per_base
    from .places import locus as locus_of
    from .places import sites as sites_of

    if figure is not None:
        said = figure if isinstance(figure, dict) else project.figures.get(figure)
        if said is None:
            raise ValueError(f"no figure {figure!r} in this view (it has: {', '.join(project.figures) or 'none'})")
        own = figure_how(project, gene, said)
        view = view if view is not None else own.get("view")
        context = context if context is not None else own.get("context")
        dna = dna if dna is not None else own.get("dna")
        overview = overview if overview is not None else own.get("overview")
        show = show if show is not None else own.get("show")
        logos = logos if logos is not None else own.get("logos")
        motifs = motifs if motifs is not None else own.get("motifs")
        effect = effect or own["effect"]
        proportional = proportional or own["proportional"]
    where = locus_of(project, gene)
    tss, strand, chrom = int(where["tss"]), int(where["strand"]), where["chrom"]
    window = (float(min(where["window"])), float(max(where["window"])))
    # stretches as they were said (the genome's own positions, a region's name): counted from the gene's start here
    view, context, dna = (
        None if said is None else [_placed(project, v, tss, strand, kind) for v in _listed(said)]
        for said, kind in ((view, "view"), (context, "context"), (dna, "dna")))
    joined = bool(open) and view is None
    if joined:
        spans, wide, pad = open_stretches(project, gene)[:120], [window], 0.0
    else:
        spans = _spans(view) or [window]
        wide = _spans(context)
    # Bound server-side work like the open-stretches mode, without losing
    # part of a requested figure or changing what gets saved.
    if len(spans) > 120 or len(dna or []) > 120:
        raise ValueError(f"Requested {len(spans)} views and {len(dna or [])} DNA intervals. "
                         "A figure supports up to 120 of each.")
    opens = bool(wide) or len(spans) > 1
    ca = min([s[0] for s in spans] + [s[0] for s in wide])
    cb = max([s[1] for s in spans] + [s[1] for s in wide])
    rel = lambda position: (position - tss) * strand
    each = max(100, min(40000, bins // len(spans)))
    chosen = [m for m in (project.genome.motif(name) for name in motifs or []) if m is not None][:12]

    def fetch(t, a: float, b: float, columns: int) -> dict:
        """What a track holds over a stretch, read a little beyond it."""
        beyond = (b - a) * pad
        a, b = a - beyond, b + beyond
        lo, hi = (tss + a, tss + b) if strand == 1 else (tss - b, tss - a)
        got = t.store.along(chrom, max(0, math.floor(lo)), math.ceil(hi) + 1, max(100, min(round(columns * (1 + 2 * pad)), 40000)))
        n = len(t.store.groups)
        at = (np.asarray(got["open_at"]).astype(np.float64) - tss) * strand
        out = {"from": a, "to": b, "n": len(at), "gap": float(got["level"] or t.store.step), "at": _b64(at),
               "open": _b64(np.asarray(got["open"], np.float32).reshape(len(at), n)), "change_at": None, "change": None}
        if got.get("change_at") is not None:
            change_at = (np.asarray(got["change_at"]).astype(np.float64) - tss) * strand
            out.update(m=len(change_at), change_at=_b64(change_at),
                       change=_b64(np.asarray(got["change"], np.float32).reshape(len(change_at), n)))
        return out

    # the overview's rows: tracks over the context (two or three in a row: over each other)
    rows: list[list[str]] = []
    if opens and overview:
        wanted = [[t.id] for t in project.tracks] if overview is True else [
            [e] if isinstance(e, str) else list(e) for e in overview]
        known = {t.id for t in project.tracks}
        rows = [[i for i in ids if i in known][:3] for ids in wanted]
        rows = [ids for ids in rows if ids]
    in_overview = {i for ids in rows for i in ids}

    tracks: list[dict[str, Any]] = []
    for t in project.tracks:
        shown = show is None or t.id in show
        about: dict[str, Any] = {"id": t.id, "label": t.label, "shown": shown}
        if t.store is not None:
            groups, axis = t.store.groups, t.store.axis
            source = t.store.about.get("source", {}) or {}
            how = (draw or {}).get(t.id) or t.draw or source.get("draw") or ("band" if len(groups) > 8 else "rows")
            if axis or len(groups) < 3:
                how = "axis" if axis else "rows"
            about.update(
                kind="values", groups=groups, axis=axis, draw=how, unit=t.store.unit,
                compare=(ref or {}).get(t.id) or t.reference or groups[0]["id"],
                full=float((full or {}).get(t.id) or t.full_at or 2), high=float(t.store.about.get("high") or 0),
                # open stretches are read whole (every value the model has), so zooming in never reads again
                panels=[fetch(t, a, b, max(each, math.ceil((b - a) / t.store.step) + 2) if joined else each)
                        for a, b in spans] if shown else [],
                over=fetch(t, ca, cb, bins) if t.id in in_overview else None)
        elif t.boxes is not None:
            found = t.boxes.on(chrom)
            scores = [bx["score"] for bx in found if bx["score"] is not None]
            low, high = (min(scores), max(scores)) if scores else (0.0, 0.0)
            items = []
            for bx in found:
                a, b = sorted((rel(bx["start"]), rel(bx["end"])))
                a1, b1 = sorted((rel(bx["start"]), rel(bx["end"] - 1)))  # its first and its last base
                item = {"a": a, "b": b, "a1": a1, "b1": b1, "label": bx["label"],
                        "shade": 1.0 if bx["score"] is None or high <= low else (bx["score"] - low) / (high - low)}
                if t.draw in ("arcs", "links") and bx["score"] is not None:
                    # a link says how much (its line is as thick as that, against the largest of the
                    # track) and, when the track has scores below zero, which way: less or more
                    most = max(abs(s) for s in scores) or 1.0
                    item["shade"] = abs(bx["score"]) / most
                    item["way"] = (-1 if bx["score"] < 0 else 1) if low < 0 else 0
                items.append(item)
            # links were first drawn as bows and called arcs: a file that says arcs means links
            about.update(kind="boxes", draw="arcs" if t.draw in ("arcs", "links") else t.draw if t.draw == "points" else "boxes",
                         items=sorted(items, key=lambda it: it["a"]))
        else:
            continue
        tracks.append(about)

    genes = []
    # the mRNAs the view draws itself: some of the genome's own (in the place of a gene's
    # canonical transcript) and ones of its own, beside them
    said_of: dict[str, list] = {}
    for t_ in project.transcripts:
        if t_.gene and not t_.own:
            said_of.setdefault(t_.gene, []).append(t_)
    bare = str(chrom).removeprefix("chr")
    selected = [t for t in project.transcripts if t.gene == where["gene"]["name"]
                and str(t.chrom).removeprefix("chr") == bare]
    stands_for = selected[0] if selected else None
    if project.genome.genes is not None:
        reach = (cb - ca) * pad
        g0, g1 = (tss + ca - reach, tss + cb + reach) if strand == 1 else (tss - cb - reach, tss - ca + reach)
        lo_g, hi_g = max(0, math.floor(g0)), math.ceil(g1) + 1
        found = project.genome.genes.overlapping(chrom, lo_g, hi_g)
        # where a gene's other transcripts start (not asked of a stretch crowded with genes)
        others: dict[str, set[int]] = {}
        if len(found) <= 60:
            for t_ in project.genome.genes.overlapping(chrom, lo_g, hi_g, canonical=False):
                if not t_["canonical"]:
                    others.setdefault(t_["gene_id"], set()).add(t_["start"] if t_["strand"] == 1 else t_["end"])
        for g in found:
            if g["name"] in said_of:  # the view says which of its transcripts are drawn
                continue
            a, b = sorted((rel(g["start"]), rel(g["end"])))
            own = g["start"] if g["strand"] == 1 else g["end"]
            genes.append({"name": g["name"], "a": a, "b": b, "forward": g["strand"] * strand == 1,
                          "opened": g["name"] == where["gene"]["name"] and stands_for is None,
                          "exons": [sorted((rel(e0), rel(e1))) for e0, e1 in g["exons"]],
                          # the part of its exons that is read into protein (none: not a coding gene)
                          "cds": [sorted((rel(c0), rel(c1))) for c0, c1 in g["cds"]],
                          "starts": sorted(rel(s) for s in others.get(g["gene_id"], ()) if abs(s - own) > 5)[:40]})
    for t_ in project.transcripts:
        if str(t_.chrom).removeprefix("chr") != bare:
            continue
        a, b = sorted((rel(t_.start), rel(t_.end)))
        genes.append({"name": t_.name, "a": a, "b": b, "forward": t_.strand * strand == 1,
                      # said: one the view draws itself (drawn before the genes around it);
                      # own: an mRNA of its own, not what the genome's genes say
                      "opened": t_ is stands_for, "said": True, "own": t_.own,
                      "exons": [sorted((rel(e0), rel(e1))) for e0, e1 in t_.exons],
                      "cds": [sorted((rel(c0), rel(c1))) for c0, c1 in t_.cds], "starts": []})
    # where each track's model put the gene's start, when that is not where the genome's genes put it
    labels = {t.id: t.label for t in project.tracks}
    starts = [{"at": rel(int(r["tss"])), "label": labels.get(r["track"], "")} for r in where.get("tracks", [])
              if abs(rel(int(r["tss"]))) > 5]

    marks = []
    for m in project.annotations if annotations is None else annotations:
        if str(m.get("chrom", "")).removeprefix("chr") != str(chrom).removeprefix("chr"):
            continue
        a, b = sorted((rel(int(m["start"])), rel(int(m["end"]))))
        marks.append({"a": a, "b": b, "label": str(m.get("label") or "")})

    # the chosen motifs' sites over each view, a stronger match darker (not over a view too long to scan)
    site_rows = []
    if chosen and project.genome.sequence is not None:
        found_all = []
        for a, b in spans:
            lo, hi = (tss + a, tss + b) if strand == 1 else (tss - b, tss - a)
            lo, hi = max(0, math.floor(lo)), math.ceil(hi) + 1
            found_all.append(sites_of(project, chrom, lo, hi, [m.id for m in chosen]) if hi - lo <= 300_000 else {})
        for motif in chosen:
            scores = [s for found in found_all for s in found.get(motif.id, {}).get("scores", [])]
            low_s, high_s = (min(scores), max(scores)) if scores else (0.0, 0.0)
            per_panel = []
            for found in found_all:
                got = found.get(motif.id) or {"starts": [], "scores": []}
                per_panel.append([[*sorted((rel(s), rel(s + motif.width))),
                                   round(1.0 if high_s <= low_s else (score - low_s) / (high_s - low_s), 3)]
                                  for s, score in zip(got["starts"], got["scores"], strict=True)])
            site_rows.append({"id": motif.id, "name": motif.name, "panels": per_panel})
    # where the bases that count are (a table of values per base), over each view
    counts = []
    if project.per_base:
        for a, b in spans:
            lo, hi = (tss + a, tss + b) if strand == 1 else (tss - b, tss - a)
            lo, hi = max(0, math.floor(lo)), math.ceil(hi) + 1
            table = _per_base(project, chrom, lo, hi)
            if table is None:
                counts.append(None)
                continue
            values = np.abs(table.piece(lo, hi)[:, 0])
            edges = np.linspace(0, len(values), min(each, max(1, len(values))) + 1).astype(int)
            most = np.maximum.reduceat(values, np.minimum(edges[:-1], len(values) - 1)) if len(values) else np.zeros(1)
            most = np.clip(most / table.strongest, 0, 1)
            counts.append({"from": a, "to": b, "title": table.title,
                           "values": np.round(most if strand == 1 else most[::-1], 3).tolist()})
        counts = counts if any(c is not None for c in counts) else []

    # a piece of a view as its bases: the letters as the gene's strand reads them, what lies on them
    pieces: list[dict[str, Any]] = []
    if project.genome.sequence is not None and spans:
        for s0, s1 in _spans(dna):
            # A flank of another panel may also contain this motif. Prefer
            # the largest overlap, breaking ties by proximity to the centre.
            overlap, _, panel = max((min(s1, b) - max(s0, a), -abs(s0 + s1 - a - b), i)
                                    for i, (a, b) in enumerate(spans))
            if overlap <= 0:
                continue
            d0, d1 = math.floor(max(spans[panel][0], s0)), math.ceil(min(spans[panel][1], s1))
            if not 8 <= d1 - d0 <= 400:
                continue
            lo, hi = (tss + d0, tss + d1) if strand == 1 else (tss - d1 + 1, tss - d0 + 1)
            letters = project.genome.sequence.sequence(chrom, lo, hi).upper()
            if strand == -1:
                letters = letters[::-1].translate(COMPLEMENT)
            piece: dict[str, Any] = {"panel": panel, "from": d0, "to": d1, "letters": letters, "chrom": chrom,
                                     "start": int(lo), "end": int(hi), "values": None}
            table = _per_base(project, chrom, lo, hi)
            if table is not None:  # how much each base counts: a row a track of the table
                values = table.piece(lo, hi)
                values = values if strand == 1 else values[::-1]
                piece["values"] = {"title": table.title, "strongest": float(table.strongest),
                                   "largest": float(np.abs(table.values).max()) or 1.0,
                                   "tracks": [{"label": name, "values": np.round(values[:, k].astype(float), 5).tolist()}
                                              for k, name in enumerate(table.names)]}
            pieces.append(piece)
    changed, on_pieces, logo_rows = [], [], []
    if pieces:
        from .motifs import scan

        for name in [*(logos or []), *(m.id for m in chosen)]:
            motif = project.genome.motif(name)
            if motif is None:
                raise ValueError(f"no motif {name!r} among this genome's motifs")
            if any(row["id"] == motif.id for row in logo_rows):
                continue
            sites = []
            for q in pieces:
                codes = np.array(["ACGT".find(c) for c in q["letters"]], np.int64)
                codes[codes < 0] = 4
                at, strands, scores = scan(codes, motif, p=1e-3, background=project.genome.background)
                kept: list[tuple[int, int]] = []  # the best sites that do not lie over each other
                for j in np.argsort(-scores):
                    if all(abs(int(at[j]) - k[0]) >= motif.width for k in kept):
                        kept.append((int(at[j]), int(strands[j])))
                sites.append(sorted(kept))
            if any(sites):
                logo_rows.append({"id": motif.id, "name": motif.name, "sites": sites,
                                  "chances": np.round(np.asarray(motif.probabilities, float), 4).tolist()})
        seen = set()
        for t in project.tracks:
            if t.store is None or not (show is None or t.id in show):
                continue
            names = {g["id"]: g["label"] for g in t.store.groups}
            for v in (t.store.about.get("source") or {}).get("variants") or []:
                if v["id"] in seen:
                    continue
                at_pieces = []
                for q in pieces:
                    at = {}
                    for pos, _ref, alt in v["edits"]:
                        i = (int(pos) - tss) * strand - q["from"]
                        if 0 <= i < q["to"] - q["from"]:
                            at[int(i)] = alt if strand == 1 else alt.translate(COMPLEMENT)
                    at_pieces.append(at)
                if any(at_pieces):
                    seen.add(v["id"])
                    changed.append({"name": names.get(v["id"], v["id"]), "at": at_pieces})
        changed = changed[:12]
        for t in project.tracks:
            # boxes drawn as boxes lie on the bases; a bow or a pin says something of a wider place
            if t.boxes is None or t.draw in ("arcs", "links", "points") or not (show is None or t.id in show):
                continue
            found_pieces = []
            for q in pieces:
                found = []
                for bx in t.boxes.on(chrom):
                    r0, r1 = sorted((rel(bx["start"]), rel(bx["end"] - 1)))
                    if r1 >= q["from"] and r0 < q["to"]:
                        found.append([max(0, r0 - q["from"]), min(q["to"] - q["from"] - 1, r1 - q["from"]), bx["label"]])
                found_pieces.append(sorted(found))
            if any(found_pieces):
                on_pieces.append({"label": t.label, "found": found_pieces})
        # Classify the same DNA separately for each transcript. The first transcript
        # controls the ruler only. Keep the canonical row for views without a selection.
        annotations = [(t.name, t) for t in selected if t.exons]
        if not annotations and project.genome.genes is not None:
            canonical = project.genome.genes.gene(where["gene"]["name"])
            if canonical and str(canonical["chrom"]).removeprefix("chr") == bare:
                annotations.append((f"In {canonical['name']}", Transcript.of_row(canonical)))
        rows_on_dna = []
        for label, transcript in annotations:
            found = _transcript_parts(transcript, pieces, strand)
            if any(found):
                rows_on_dna.append({"label": label, "found": found})
        on_pieces[:0] = rows_on_dna

    return {"gene": where["gene"]["name"], "chrom": chrom, "tss": tss, "strand": strand, "genome": project.genome.name,
            "window": list(window), "context": [ca, cb], "opens": opens, "joined": joined, "proportional": proportional, "sites": site_rows,
            "counts": counts, "starts": starts,
            # the named regions of this chromosome: drawn with their names in every drawing
            "regions": [{"name": name, "label": r["label"], **dict(zip("ab", sorted((rel(r["start"] - 1), rel(r["end"]))), strict=True))}
                        for name, r in project.regions.items()
                        if str(r["chrom"]).removeprefix("chr") == str(chrom).removeprefix("chr")],
            "panels": [list(s) for s in spans], "overview": rows, "tracks": tracks, "genes": genes, "marks": marks,
            "pieces": pieces, "changed": changed, "on_pieces": on_pieces, "logos": logo_rows, "effect": bool(effect),
            "sequence": project.genome.sequence is not None}
