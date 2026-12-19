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
from typing import Any

import numpy as np

from .project import Project

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _b64(values: np.ndarray) -> str:
    return base64.b64encode(np.ascontiguousarray(values, dtype="<f4").tobytes()).decode()


def model(project: Project, gene: str, *, view=None, ref: dict[str, str] | None = None,
          draw: dict[str, str] | None = None, full: dict[str, float] | None = None, annotations: list[dict] | None = None,
          context=None, dna=None, overview=None, show: list[str] | None = None, effect: bool = False,
          logos: list[str] | None = None, figure: str | dict | None = None, bins: int = 1000, pad: float = 0.0) -> dict:
    """A place of a project as the drawing code takes it. What may be said is what a figure may
    say (``picture.draw``): ``view`` (one stretch or several), ``context``, ``overview``, ``show``,
    ``dna``, ``logos``, ``effect``, or ``figure`` (one the project keeps by name); ``ref``, ``draw``
    and ``full`` per track id. ``bins``: how many columns the whole drawing has for its tracks;
    ``pad``: how much of each stretch's width is read beyond its ends, so a move shows at once."""
    from .picture import _spans, figure_how
    from .server import locus as locus_of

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
        effect = effect or own["effect"]
    where = locus_of(project, gene)
    tss, strand, chrom = int(where["tss"]), int(where["strand"]), where["chrom"]
    spans = _spans(view)[:6] or [(float(min(where["window"])), float(max(where["window"])))]
    wide = _spans(context)
    opens = bool(wide) or len(spans) > 1
    ca = min([s[0] for s in spans] + [s[0] for s in wide])
    cb = max([s[1] for s in spans] + [s[1] for s in wide])
    rel = lambda position: (position - tss) * strand
    each = max(100, min(40000, bins // len(spans)))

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
                panels=[fetch(t, a, b, each) for a, b in spans] if shown else [],
                over=fetch(t, ca, cb, bins) if t.id in in_overview else None)
        elif t.boxes is not None:
            found = t.boxes.on(chrom)
            scores = [bx["score"] for bx in found if bx["score"] is not None]
            low, high = (min(scores), max(scores)) if scores else (0.0, 0.0)
            items = []
            for bx in found:
                a, b = sorted((rel(bx["start"]), rel(bx["end"])))
                a1, b1 = sorted((rel(bx["start"]), rel(bx["end"] - 1)))  # its first and its last base
                items.append({"a": a, "b": b, "a1": a1, "b1": b1, "label": bx["label"],
                              "shade": 1.0 if bx["score"] is None or high <= low else (bx["score"] - low) / (high - low)})
            about.update(kind="boxes", draw=t.draw if t.draw in ("arcs", "points") else "boxes",
                         items=sorted(items, key=lambda it: it["a"]))
        else:
            continue
        tracks.append(about)

    genes = []
    if project.genome.genes is not None:
        reach = (cb - ca) * pad
        g0, g1 = (tss + ca - reach, tss + cb + reach) if strand == 1 else (tss - cb - reach, tss - ca + reach)
        for g in project.genome.genes.overlapping(chrom, max(0, math.floor(g0)), math.ceil(g1) + 1):
            a, b = sorted((rel(g["start"]), rel(g["end"])))
            genes.append({"name": g["name"], "a": a, "b": b, "forward": g["strand"] * strand == 1,
                          "opened": g["name"] == where["gene"]["name"],
                          "exons": [sorted((rel(e0), rel(e1))) for e0, e1 in g["exons"]]})

    marks = []
    for m in project.annotations if annotations is None else annotations:
        if str(m.get("chrom", "")).removeprefix("chr") != str(chrom).removeprefix("chr"):
            continue
        a, b = sorted((rel(int(m["start"])), rel(int(m["end"]))))
        marks.append({"a": a, "b": b, "label": str(m.get("label") or "")})

    # a piece of a view as its bases: the letters as the gene's strand reads them, what lies on them
    pieces: list[dict[str, Any]] = []
    if project.genome.sequence is not None:
        for s0, s1 in _spans(dna):
            panel = next((i for i, (a, b) in enumerate(spans) if s0 < b and s1 > a), None)
            if panel is None or any(q["panel"] == panel for q in pieces):
                continue
            d0, d1 = math.floor(max(spans[panel][0], s0)), math.ceil(min(spans[panel][1], s1))
            if not 8 <= d1 - d0 <= 400:
                continue
            lo, hi = (tss + d0, tss + d1) if strand == 1 else (tss - d1 + 1, tss - d0 + 1)
            letters = project.genome.sequence.sequence(chrom, lo, hi).upper()
            if strand == -1:
                letters = letters[::-1].translate(COMPLEMENT)
            pieces.append({"panel": panel, "from": d0, "to": d1, "letters": letters})
    changed, on_pieces, logo_rows = [], [], []
    if pieces:
        from .motifs import scan

        for name in logos or []:
            motif = project.genome.motif(name)
            if motif is None:
                raise ValueError(f"no motif {name!r} among this genome's motifs")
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
                logo_rows.append({"name": motif.name, "sites": sites,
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
            if t.boxes is None or not (show is None or t.id in show):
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

    return {"gene": where["gene"]["name"], "chrom": chrom, "tss": tss, "strand": strand, "genome": project.genome.name,
            "window": [float(min(where["window"])), float(max(where["window"]))], "context": [ca, cb], "opens": opens,
            "panels": [list(s) for s in spans], "overview": rows, "tracks": tracks, "genes": genes, "marks": marks,
            "pieces": pieces, "changed": changed, "on_pieces": on_pieces, "logos": logo_rows, "effect": bool(effect),
            "sequence": project.genome.sequence is not None}
