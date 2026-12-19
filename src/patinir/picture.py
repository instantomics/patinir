"""A place of a project as a picture (PNG): what the viewer shows there, still, for a text or a
figure. The same reading of the data as the page's (a column shows a track at its most open
position and at the one where it differs most; red more, blue less, full colour at the track's
``full_at``), drawn with Pillow: the whole window or a part of it, every track as the viewer
would open it (rows, bands, or along its axis). A picture can open out in steps: the genes
over a wider stretch, several close views side by side fanning out of it, and a piece of each
fanning out into its bases."""

from __future__ import annotations

import io
import math
import re
from typing import Any

import numpy as np

from .project import Project

INK, INK2, INK3 = (24, 28, 33), (77, 86, 96), (138, 146, 155)
PAPER, WELL, RULE = (255, 255, 255), (243, 244, 246), (217, 221, 226)
LO, HI = (47, 111, 181), (194, 65, 45)
ABOVE = "above"


def _font(px: float, bold: bool = False, italic: bool = False):
    from PIL import ImageFont

    name = "DejaVuSans" + ("-Bold" if bold else "") + ("Oblique" if italic and bold else "-Oblique" if italic else "")
    for path in (f"/usr/share/fonts/dejavu-sans-fonts/{name}.ttf", f"/usr/share/fonts/truetype/dejavu/{name}.ttf", f"{name}.ttf"):
        try:
            return ImageFont.truetype(path, round(px))
        except OSError:
            continue
    return ImageFont.load_default(round(px))


def _dist(rel: float) -> str:
    if abs(rel) < 0.5:
        return "TSS"
    sign = "+" if rel > 0 else "−"
    kb = abs(rel) / 1000
    return f"{sign}{kb / 1000:g} Mb" if kb >= 1000 else f"{sign}{kb:g} kb"


def _columns(rel_open, open_, rel_change, change, a: float, b: float, cols: int, gi: int, ref: np.ndarray | None,
             ref_change: np.ndarray | None, gap: float = 0):
    """Per column: a group's value and its reference's at the most open position, and both at the
    position where they differ most (as the page's ``columns``)."""
    has = np.zeros(cols, bool)
    v, r, cv, cr = (np.zeros(cols, np.float32) for _ in range(4))
    if len(rel_open) == 0:
        return has, v, r, cv, cr
    col = np.floor((rel_open - a) / (b - a) * cols).astype(int)
    keep = (col >= 0) & (col < cols)
    mx = open_.max(axis=1)
    order = np.lexsort((mx, col))  # within a column the most open comes last
    last = np.r_[col[order][1:] != col[order][:-1], True] & keep[order]
    at = order[last]
    has[col[at]] = True
    v[col[at]] = open_[at, gi]
    r[col[at]] = ref[at] if ref is not None else open_[at, gi]
    cv[:], cr[:] = v, r
    if rel_change is not None and ref_change is not None and len(rel_change):
        col2 = np.floor((rel_change - a) / (b - a) * cols).astype(int)
        keep2 = (col2 >= 0) & (col2 < cols)
        d = np.abs(change[:, gi] - ref_change)
        order2 = np.lexsort((d, col2))
        last2 = np.r_[col2[order2][1:] != col2[order2][:-1], True] & keep2[order2]
        at2 = order2[last2]
        cv[col2[at2]] = change[at2, gi]
        cr[col2[at2]] = ref_change[at2]
    elif ref is not None:
        d = np.abs(open_[:, gi] - ref)
        order2 = np.lexsort((d, col))
        last2 = np.r_[col[order2][1:] != col[order2][:-1], True] & keep[order2]
        at2 = order2[last2]
        cv[col[at2]] = open_[at2, gi]
        cr[col[at2]] = ref[at2]
    # closer in than the points lie: joined between two neighbours (never across a hole)
    filled = np.flatnonzero(has)
    reach = 2 * gap / (b - a) * cols + 1  # a level keeps one point a bin, anywhere in it: two lie up to two bins apart
    if gap and len(filled) > 1 and reach > 1:
        every = np.arange(cols)
        left = np.searchsorted(filled, every, side="right") - 1
        inside = (left >= 0) & (left < len(filled) - 1) & ~has
        near = np.zeros(cols, bool)
        near[inside] = (filled[left[inside] + 1] - filled[left[inside]]) <= reach
        for values in (v, r, cv, cr):
            values[near] = np.interp(every[near], filled, values[filled])
        has |= near
    return has, v, r, cv, cr


def _mix(strength: np.ndarray, less: np.ndarray) -> np.ndarray:
    pole = np.where(less[..., None], np.array(LO, np.float32), np.array(HI, np.float32))
    return np.array(WELL, np.float32) + (pole - np.array(WELL, np.float32)) * strength[..., None]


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


def figure_how(project: Project, gene: str, said: dict) -> dict:
    """A figure as a view's file says it (``Project.figures``), as ``draw`` takes it."""
    from .server import locus as locus_of

    where = locus_of(project, gene)
    tss, strand = int(where["tss"]), int(where["strand"])

    def track(ref) -> str:
        for t in project.tracks:
            if ref == t.id or str(ref).strip().lower() == t.label.lower():
                return t.id
        if str(ref).isdigit() and 1 <= int(ref) <= len(project.tracks):
            return project.tracks[int(ref) - 1].id
        raise ValueError(f"no track {ref!r} in this view (a track's label, id or place: 1 is the first)")

    def stretches(value) -> list[tuple[float, float]]:
        one = isinstance(value, str) or (len(value) == 2 and all(isinstance(x, (int, float)) for x in value))
        return [_stretch(v, tss, strand) for v in ([value] if one else value)]

    unknown = set(said) - {"gene", "context", "views", "view", "dna", "overview", "show", "logos", "effect"}
    if unknown:
        raise ValueError(f"a figure does not take {', '.join(sorted(unknown))}")
    how: dict[str, Any] = {"effect": bool(said.get("effect"))}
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
    return how


def picture(project: Project, gene: str, **how) -> bytes:
    """The PNG of ``gene``'s surroundings in a project (``draw`` says what ``how`` may be)."""
    return draw(project, gene, **how)[0]


def draw(project: Project, gene: str, *, view=None, ref: dict[str, str] | None = None,
         draw: dict[str, str] | None = None, full: dict[str, float] | None = None, width: int = 1000,
         scale: int = 2, annotations: list[dict] | None = None, context: tuple[float, float] | None = None,
         dna=None, overview=None, show: list[str] | None = None, effect: bool = False,
         logos: list[str] | None = None, fast: bool = False, figure: str | dict | None = None) -> tuple[bytes, dict]:
    """The PNG of ``gene``'s surroundings in a project: its window, or ``view`` (from, to: bases
    from the gene's start, in its direction). ``ref``, ``draw`` and ``full`` say, per track id,
    what the page's *Compare with*, *Draw* and *Full colour at* would; ``annotations`` marks
    stretches of the genome (the project's own when not given); ``show`` (track ids) leaves the
    other tracks out of the views.

    A picture can open out in steps, each fanning into the next:

    - ``context`` (from, to) draws the genes over that wider stretch above, with the view fanning
      out of it to the tracks, so a close view says where it lies. ``overview`` (track ids, or
      True for all) also draws those tracks over the context, one quiet row each: what the track
      is compared with, or its boxes. Two or three ids in a list of their own are drawn over
      each other in one row, each to its own top (what is measured as a shape, what is predicted
      as a line on it).
    - ``view`` may be several stretches (a list of (from, to), at most six): each fans out of the
      context into a panel of its own, side by side, all with the same rows and the same scale.
    - ``dna`` (from, to: at most a few hundred bases inside a view; one for each view at most)
      fans a piece out below the tracks into its bases, as the gene's strand reads them, with
      the boxes on them and what each variant changes. ``logos`` (names or ids of the genome's
      motifs) draws each of those motifs as a logo under the bases where it has a site.

    ``effect`` writes in each row of a view how much the row has in that view against what it
    is compared with (−78 %): the change as a number, where the picture shows it as a colour.

    ``figure``: a figure of the project by its name (``Project.figures``, what a view's file
    keeps under ``figures``), or such a figure itself: all of the above said once, by name.
    What is given here beside it is taken instead of the figure's own.

    Also answers where things are in the picture, in its pixels, for whoever draws on it: the
    left and right edge of the tracks and the bases they stand for (``x = left + (base - from)
    / (to - from) * (right - left)``, bases counted from the gene's start in its direction; with
    several views the same for each in ``panels``, for the stretch above in ``context`` and for
    each piece of DNA in ``pieces``), and each row's or band's top and bottom. ``fast`` writes
    the PNG quickly rather than small, for a page that draws it again at every move."""
    from PIL import Image, ImageDraw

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
    opens = bool(wide) or len(spans) > 1  # the views fan out of a wider stretch
    ca = min([s[0] for s in spans] + [s[0] for s in wide])
    cb = max([s[1] for s in spans] + [s[1] for s in wide])
    S = scale
    G, W = 150 * S, width * S
    total = W - G - S
    between = 14 * S
    each = (total - (len(spans) - 1) * between) // len(spans)
    # a panel: a stretch (bases from the gene's start) and where it is drawn
    P = [{"a": a, "b": b, "x0": G + i * (each + between), "cols": each} for i, (a, b) in enumerate(spans)]
    C = {"a": ca, "b": cb, "x0": G, "cols": total}
    xp = lambda p, rel: p["x0"] + (rel - p["a"]) / (p["b"] - p["a"]) * p["cols"]
    shown = [t for t in project.tracks if show is None or t.id in show]
    tracks = [t for t in shown if t.store is not None]
    several = len(tracks) > 1
    TH, BAND, SH, OH = 54 * S, 34 * S, 9 * S, 38 * S

    def fetch(t, p: dict) -> dict:
        """What a track holds over a panel."""
        lo, hi = (tss + p["a"], tss + p["b"]) if strand == 1 else (tss - p["b"], tss - p["a"])
        got = t.store.along(chrom, max(0, math.floor(lo)), math.ceil(hi) + 1, max(100, min(p["cols"], 40000)))
        n = len(t.store.groups)
        rel_open = (np.asarray(got["open_at"]).astype(np.float64) - tss) * strand
        out = {"rel_open": rel_open, "open": np.asarray(got["open"], np.float32).reshape(len(rel_open), n),
               "rel_change": None, "change": None, "gap": float(got["level"] or t.store.step)}
        if got.get("change_at") is not None:
            out["rel_change"] = (np.asarray(got["change_at"]).astype(np.float64) - tss) * strand
            out["change"] = np.asarray(got["change"], np.float32).reshape(len(out["rel_change"]), n)
        out["mean"] = out["open"].mean(axis=1) if len(out["open"]) else np.zeros(0, np.float32)
        out["mean_change"] = out["change"].mean(axis=1) if out["change"] is not None else None
        return out

    def columns(d: dict, p: dict, gi: int, r, rc, values=None, changes: bool = True):
        return _columns(d["rel_open"], d["open"] if values is None else values, d["rel_change"] if changes else None,
                        d["change"] if changes else None, p["a"], p["b"], p["cols"], gi, r, rc, gap=d["gap"])

    measure = ImageDraw.Draw(Image.new("RGB", (4, 4)))
    f_words = _font(9.5 * S)

    def place_boxes(t, p: dict) -> tuple[list, int]:
        """A track's boxes over a panel, and how high their row is: each box in the first of four
        lanes with room for it and its words; as arcs, a bow from each stretch's start to its end;
        as points, a pin at each stretch's middle."""
        found = t.boxes.on(chrom)
        scores = [bx["score"] for bx in found if bx["score"] is not None]
        lo_s, hi_s = (min(scores), max(scores)) if scores else (0.0, 0.0)
        placed, ends = [], []
        edge = p["x0"] + p["cols"]
        if t.draw in ("arcs", "points"):
            for bx in found:
                r0, r1 = sorted(((bx["start"] - tss) * strand, (bx["end"] - 1 - tss) * strand))
                shade = 1.0 if bx["score"] is None or hi_s <= lo_s else (bx["score"] - lo_s) / (hi_s - lo_s)
                tw = measure.textlength(bx["label"], font=f_words) if bx["label"] else 0
                if t.draw == "arcs" and r1 >= p["a"] and r0 <= p["b"]:
                    placed.append((xp(p, r0), xp(p, r1), 0, bx["label"], shade, False, tw))
                elif t.draw == "points" and p["a"] <= (r0 + r1) / 2 <= p["b"]:
                    x = xp(p, (r0 + r1) / 2)
                    placed.append((x, x, 0, bx["label"], shade, bool(tw) and x + 6 * S + tw > edge, tw))
            if t.draw == "arcs":
                # each bow's words over its top, on the first line with room: the lines above the bows
                lines: list[float] = []
                for i, (x0, x1, _l, words, shade, _o, tw) in sorted(enumerate(placed), key=lambda e: e[1][0] + e[1][1]):
                    mid = (x0 + x1) / 2
                    if not tw or not p["x0"] <= mid <= edge:
                        continue
                    lx = min(edge - tw, max(p["x0"], mid - tw / 2))
                    line = next((k for k, end in enumerate(lines) if end + 8 * S <= lx), len(lines))
                    lines[line:line + 1] = [lx + tw]
                    placed[i] = (x0, x1, line, words, shade, False, tw)
                return placed, max(1, min(4, len(lines))) * 11 * S + 23 * S
            return placed, 34 * S
        for bx in sorted(found, key=lambda bx: min((bx["start"] - tss) * strand, (bx["end"] - tss) * strand)):
            r0, r1 = sorted(((bx["start"] - tss) * strand, (bx["end"] - tss) * strand))
            if r1 < p["a"] or r0 > p["b"]:
                continue
            x0 = xp(p, max(p["a"], r0))
            x1 = max(xp(p, min(p["b"], r1)), x0 + 2 * S)
            words = bx["label"]
            tw = measure.textlength(words, font=f_words) if words else 0
            # its words on its right when the panel has room there, else on its left; in a panel
            # too narrow for them on either side they are cut short, never drawn past its edge
            on_left = bool(tw) and x1 + 4 * S + tw > edge
            room = (x0 - p["x0"] if on_left else edge - x1) - 4 * S
            if tw > room and tw:
                on_left = x0 - p["x0"] > edge - x1
                room = (x0 - p["x0"] if on_left else edge - x1) - 4 * S
                while len(words) > 1 and measure.textlength(words + "…", font=f_words) > room:
                    words = words[:-1].rstrip()
                words = words + "…" if len(words) > 1 else ""
                tw = measure.textlength(words, font=f_words) if words else 0
            left = x0 - (tw + 4 * S if on_left else 0)
            right = x1 + (tw + 4 * S if tw and not on_left else 0)
            lane = next((i for i, e in enumerate(ends) if e + 4 * S <= left), None)
            if lane is None:
                lane = len(ends) if len(ends) < 4 else min(range(len(ends)), key=lambda i: ends[i])
                if lane == len(ends):
                    ends.append(0)
            ends[lane] = right
            shade = 1.0 if bx["score"] is None or hi_s <= lo_s else (bx["score"] - lo_s) / (hi_s - lo_s)
            placed.append((x0, x1, lane, words, shade, on_left, tw))
        return placed, max(1, len(ends)) * 13 * S + 2 * S

    # genes over the context (the view itself without one), in lanes, each with room for its name
    # beside it (placed in pixels, so names never run into a neighbour)
    height = 72 * S
    genes = []
    if project.genome.genes is not None:
        gc0, gc1 = (tss + ca, tss + cb) if strand == 1 else (tss - cb, tss - ca)
        genes = project.genome.genes.overlapping(chrom, math.floor(gc0), math.ceil(gc1) + 1)
    f_gene, f_gene_bold = _font(10.5 * S, False, True), _font(10.5 * S, True, True)
    cx = lambda rel: xp(C, rel)
    lanes: list[list[tuple[float, float, float, float, float, str, dict]]] = []
    opened_first = sorted(genes, key=lambda x: (x["name"] != where["gene"]["name"], -(x["end"] - x["start"])))
    for t_ in opened_first[:60]:
        q0, q1 = sorted((cx((t_["start"] - tss) * strand), cx((t_["end"] - tss) * strand)))
        q0, q1 = max(G, q0), min(W - S, q1)
        if q1 < G or q0 > W - S:
            continue
        forward = t_["strand"] * strand == 1
        text = f"{t_['name']} →" if forward else f"← {t_['name']}"
        tw = measure.textlength(text, font=f_gene_bold if t_["name"] == where["gene"]["name"] else f_gene)
        tx = q0 - tw - 5 * S if q0 - tw - 5 * S > G else q1 + 5 * S
        if tx + tw > W:
            tx, text = q0, ""
        left, right = min(tx, q0) - 6 * S, max(q1, tx + tw) + 6 * S
        for lane in lanes:
            if all(right < x0 or left > x1 for x0, x1, *_ in lane):
                lane.append((left, right, q0, q1, tx, text, t_))
                break
        else:
            if len(lanes) < 3:
                lanes.append([(left, right, q0, q1, tx, text, t_)])
    gene_y = height
    height += max(1, len(lanes)) * 17 * S + 10 * S

    # the overview: tracks over the context, a quiet row each
    over = []
    if opens and overview:
        wanted = [[t.id] for t in project.tracks] if overview is True else [
            [e] if isinstance(e, str) else list(e) for e in overview]
        for ids in wanted:
            found = [t for i in ids for t in project.tracks if t.id == i]
            if not found:
                continue
            t = found[0]
            if t.boxes is not None:
                placed, h = place_boxes(t, C)
                over.append({"t": t, "y": height, "placed": placed, "h": h})
                height += h + 6 * S
            elif t.store is not None:
                # others of the same row: drawn as lines over the first, each to its own top
                more = [(x, fetch(x, C)) for x in found[1:3] if x.store is not None]
                over.append({"t": t, "y": height, "data": fetch(t, C), "with": more, "h": 58 * S if more else OH})
                height += over[-1]["h"] + 6 * S
    fan_y = height
    if opens:
        height += 34 * S + 26 * S  # the fans from the context down to the views, and the views' own rulers

    # what each track holds in each view, and how it is drawn
    plan: list[dict[str, Any]] = []
    for t in tracks:
        groups = t.store.groups
        axis = t.store.axis
        source = t.store.about.get("source", {}) or {}
        how = (draw or {}).get(t.id) or t.draw or source.get("draw") or ("band" if len(groups) > 8 else "rows")
        if axis or len(groups) < 3:
            how = "axis" if axis else "rows"
        compare = (ref or {}).get(t.id) or t.reference or groups[0]["id"]
        item = {"t": t, "data": [fetch(t, p) for p in P], "how": how, "compare": compare,
                "full": float((full or {}).get(t.id) or t.full_at or 2), "y": height,
                "high": float(t.store.about.get("high") or 0)}
        if several:
            height += 16 * S
            item["y"] = height
        n = len(groups)
        if how == "axis":
            height += TH + 5 * S + BAND + 8 * S
        elif how == "band":
            first = next((i for i, g in enumerate(groups) if g["id"] == compare), 0)
            item["first"] = first
            item["strips"] = [i for i in range(n) if i != first or compare == "mean"]
            item["sh"] = 5 * S if n > 40 else SH
            height += TH + 5 * S + len(item["strips"]) * (item["sh"] + (0 if n > 40 else S)) + 8 * S
        else:
            height += n * (TH + 7 * S)
        plan.append(item)
    box_plan = []
    for t in shown:
        if t.boxes is None:
            continue
        per = [place_boxes(t, p) for p in P]
        box_h = max(h for _placed, h in per)
        box_plan.append({"t": t, "y": height, "h": box_h, "placed": [placed for placed, _h in per]})
        height += box_h + 6 * S

    # the DNA of a piece of a view, below it: its bases, the boxes on them, what each variant changes
    pieces: list[dict[str, Any]] = []
    if project.genome.sequence is not None:
        for s0, s1 in _spans(dna):
            p = next((p for p in P if s0 < p["b"] and s1 > p["a"]), None)
            if p is None or any(q["p"] is p for q in pieces):
                continue
            d0, d1 = math.floor(max(p["a"], s0)), math.ceil(min(p["b"], s1))
            if not 8 <= d1 - d0 <= 400:
                continue
            lo_p, hi_p = (tss + d0, tss + d1) if strand == 1 else (tss - d1 + 1, tss - d0 + 1)
            letters = project.genome.sequence.sequence(chrom, lo_p, hi_p).upper()
            if strand == -1:
                letters = letters[::-1].translate(str.maketrans("ACGT", "TGCA"))
            pieces.append({"p": p, "d0": d0, "d1": d1, "letters": letters})
    changed: list[tuple[str, list[dict[int, str]]]] = []  # a variant's name, and per piece {base index: new letter}
    on_pieces: list[tuple[str, list[list]]] = []  # a boxes track's name, and per piece [(first base, last, words)]
    logo_rows: list[tuple[str, Any, list[list]]] = []  # a motif's name, the motif, and per piece [(first base, strand)]
    piece_y = height
    if pieces:
        from .motifs import scan

        for name in logos or []:
            motif = project.genome.motif(name)
            if motif is None:
                raise ValueError(f"no motif {name!r} among this genome's motifs")
            per_piece = []
            for q in pieces:
                codes = np.array(["ACGT".find(c) for c in q["letters"]], np.int64)
                codes[codes < 0] = 4
                at, strands, scores = scan(codes, motif, p=1e-3, background=project.genome.background)
                kept: list[tuple[int, int]] = []  # the best sites that do not lie over each other
                for j in np.argsort(-scores):
                    if all(abs(int(at[j]) - k[0]) >= motif.width for k in kept):
                        kept.append((int(at[j]), int(strands[j])))
                per_piece.append(sorted(kept))
            if any(per_piece):
                logo_rows.append((motif.name, motif, per_piece))
        seen = set()
        for t in tracks:
            names = {g["id"]: g["label"] for g in t.store.groups}
            for v in (t.store.about.get("source") or {}).get("variants") or []:
                if v["id"] in seen:
                    continue
                per_piece = []
                for q in pieces:
                    at = {}
                    for pos, _ref, alt in v["edits"]:
                        i = (int(pos) - tss) * strand - q["d0"]
                        if 0 <= i < q["d1"] - q["d0"]:
                            at[i] = alt if strand == 1 else alt.translate(str.maketrans("ACGT", "TGCA"))
                    per_piece.append(at)
                if any(per_piece):
                    seen.add(v["id"])
                    changed.append((names.get(v["id"], v["id"]), per_piece))
        changed = changed[:12]
        for t in shown:
            if t.boxes is None:
                continue
            per_piece = []
            for q in pieces:
                found = []
                for bx in t.boxes.on(chrom):
                    r0, r1 = sorted(((bx["start"] - tss) * strand, (bx["end"] - 1 - tss) * strand))
                    if r1 >= q["d0"] and r0 < q["d1"]:
                        found.append((max(0, r0 - q["d0"]), min(q["d1"] - q["d0"] - 1, r1 - q["d0"]), bx["label"]))
                per_piece.append(sorted(found))
            if any(per_piece):
                on_pieces.append((t.label, per_piece))
        height += 30 * S + 20 * S + 22 * S + len(on_pieces) * 17 * S + len(changed) * 19 * S + 6 * S
        height += len(logo_rows) * 34 * S
    height += 8 * S
    marks = []
    for m in project.annotations if annotations is None else annotations:
        if str(m.get("chrom", "")).removeprefix("chr") != str(chrom).removeprefix("chr"):
            continue
        m0, m1 = sorted(((int(m["start"]) - tss) * strand, (int(m["end"]) - tss) * strand))
        marks.append((m0, m1, str(m.get("label") or "")))
    layout_rows: list[dict] = []
    over_rows: list[dict] = []

    image = Image.new("RGB", (W, height), PAPER)
    pen = ImageDraw.Draw(image, "RGBA")
    f_name, f_small, f_label, f_mono = _font(19 * S / 1, True, True), _font(10.5 * S), _font(12 * S), _font(10 * S)

    # the gene, where this is, and the scale of the colours
    pen.text((0, 4 * S), where["gene"]["name"], font=f_name, fill=INK)
    lo_g, hi_g = (tss + ca, tss + cb) if strand == 1 else (tss - cb, tss - ca)
    pen.text((0, 30 * S), f"{chrom}:{int(lo_g):,}–{int(hi_g):,} · {project.genome.name} · in the direction of "
             f"{where['gene']['name']}", font=f_small, fill=INK3)

    def legend(item: dict, y: int) -> None:
        """What a track's colours say, at the right end of a line: compared with what, and the
        change at which the colour is full."""
        groups = item["t"].store.groups
        axis = item["t"].store.axis
        full_ = 2 if axis else item["full"]
        if not axis and len(groups) < 2:
            return
        name = {"mean": "the mean", ABOVE: "the row above"}.get(item["compare"]) or next(
            (g["label"] for g in groups if g["id"] == item["compare"]), groups[0]["label"])
        left = f"more open towards {axis['low']}" if axis else f"less than {name}"
        right = f"towards {axis['high']}" if axis else "more"
        lo_text = {2: "½×", 4: "¼×", 8: "⅛×"}.get(full_, f"1/{full_:g}×")
        x = W - pen.textlength(right, font=f_small)
        pen.text((x, y), right, font=f_small, fill=INK2)
        x -= 6 * S + pen.textlength(f"{full_:g}×", font=f_mono)
        pen.text((x, y), f"{full_:g}×", font=f_mono, fill=INK3)
        x -= 6 * S + 70 * S
        ramp = _mix(np.abs(np.linspace(-1, 1, 70 * S)), np.linspace(-1, 1, 70 * S) < 0)
        image.paste(Image.fromarray(np.repeat(ramp[None].astype(np.uint8), 7 * S, axis=0)), (int(x), y + 3 * S))
        x -= 6 * S + pen.textlength(lo_text, font=f_mono)
        pen.text((x, y), lo_text, font=f_mono, fill=INK3)
        x -= 6 * S + pen.textlength(left, font=f_small)
        pen.text((x, y), left, font=f_small, fill=INK2)

    if plan and not several:
        legend(plan[0], 8 * S)

    def ruler(y: int, p: dict) -> None:
        """A line over a panel with ticks, each with how far it is from the gene's start."""
        x0, x1 = p["x0"], p["x0"] + p["cols"]
        pen.line([(x0, y), (x1, y)], fill=RULE, width=S)
        span = p["b"] - p["a"]
        ticks = max(2, min(7, p["cols"] // (95 * S)))
        step = 10 ** math.floor(math.log10(span / 4))
        step = next(m * step for m in (1, 2, 5, 10, 20, 50, 100) if span / (m * step) <= ticks)
        tick = math.ceil(p["a"] / step) * step
        while tick <= p["b"]:
            x = xp(p, tick)
            pen.line([(x, y - 4 * S), (x, y)], fill=INK3, width=S)
            label = _dist(tick)
            lw = pen.textlength(label, font=f_mono)
            pen.text((min(x1 - lw, max(x0, x - lw / 2)), y - 17 * S), label, font=f_mono, fill=INK if label == "TSS" else INK3)
            tick += step

    def fan(x0: float, x1: float, y0: int, x2: float, x3: float, y1: int, alpha: int = 18) -> None:
        """A stretch opening out: from x0..x1 at y0 to x2..x3 at y1."""
        ts = np.linspace(0, 1, 24)
        ease = ts * ts * (3 - 2 * ts)
        left = [(x0 + (x2 - x0) * e, y0 + (y1 - y0) * t) for t, e in zip(ts, ease, strict=True)]
        right = [(x1 + (x3 - x1) * e, y0 + (y1 - y0) * t) for t, e in zip(ts, ease, strict=True)]
        pen.polygon(left + right[::-1], fill=(*INK, alpha))

    ry = 68 * S
    ruler(ry, C)
    pen.text((0, ry - 17 * S), "from the start", font=f_small, fill=INK3)

    # genes: the transcript as a line, its exons as boxes, its name beside it
    for li, lane in enumerate(lanes):
        y = gene_y + li * 17 * S + 8 * S
        for _left, _right, x0, x1, tx, text, t_ in lane:
            opened = t_["name"] == where["gene"]["name"]
            colour = INK if opened else INK3
            pen.line([(x0, y), (x1, y)], fill=colour, width=S)
            for e0, e1 in t_["exons"]:
                q0, q1 = sorted((cx((e0 - tss) * strand), cx((e1 - tss) * strand)))
                if q1 >= G and q0 <= W:
                    pen.rectangle([max(G, q0), y - 4 * S, min(W - S, max(q1, q0 + S)), y + 4 * S], fill=colour)
            if text:
                pen.text((tx, y - 7 * S), text, font=f_gene_bold if opened else f_gene, fill=INK if opened else INK2)
    if lanes:
        pen.text((0, gene_y + S), "Genes", font=f_small, fill=INK3)

    def scale_mark(y: int, most: float, th: int = TH) -> None:
        """The value at about half a row's height, at its right end."""
        half = most * 0.5
        mag = 10 ** math.floor(math.log10(half)) if half > 0 else 1
        nice = next(m * mag for m in (5, 2, 1) if m * mag <= half) if half > 0 else 0
        label = f"{nice:g}"
        pen.text((W - S - pen.textlength(label, font=f_mono) - 3 * S, y + th - (nice / most) * (th - 4 * S) - 12 * S),
                 label, font=f_mono, fill=INK3)

    def row(y: int, p: dict, has, quiet, v, cv, cr, most: float, is_ref: bool, full_: float, th: int = TH) -> None:
        """A row over a panel: the compared shape pale, the change from it filled, the group's own line thin."""
        grid = np.empty((th, p["cols"], 3), np.float32)
        grid[:] = WELL
        ys = np.arange(th)[:, None]
        top = lambda value: (th - 1) - np.minimum(value, most) / most * (th - 4 * S)
        yq = top(quiet)[None, :]
        shade = 0.14 if is_ref else 0.07
        under = (ys >= yq) & has[None, :]
        grid[under] = grid[under] * (1 - shade) + np.array(INK, np.float32) * shade
        if not is_ref:
            ya, yb = top(cv)[None, :], top(cr)[None, :]
            lo_, hi_ = np.minimum(ya, yb), np.maximum(ya, yb)
            t_ = np.clip(np.log2((cv + 0.03) / (cr + 0.03)) / math.log2(full_), -1, 1)
            strength = np.where(np.abs(t_) < 0.05, 0, 0.55 + 0.45 * np.abs(t_))
            colour = _mix(strength, t_ < 0)
            fill = (ys >= lo_) & (ys <= hi_) & has[None, :] & ((hi_ - lo_) >= 0.3 * S)
            grid[fill] = np.broadcast_to(colour[None], grid.shape)[fill]
        line = np.abs(ys - top(v)[None, :]) <= 0.5 * S
        line &= has[None, :]
        alpha = 0.45 if is_ref else 0.3
        grid[line] = grid[line] * (1 - alpha) + np.array(INK, np.float32) * alpha
        image.paste(Image.fromarray(grid.astype(np.uint8)), (p["x0"], y))

    def label_lines(y: int, lines: list[tuple[str, Any, tuple]], limit: int, indent: int = 0) -> int:
        for text, font, colour in lines:
            words, line = text.split(" "), ""
            for word in words + [None]:
                if word is not None and pen.textlength(f"{line} {word}".strip(), font=font) <= G - 12 * S - indent:
                    line = f"{line} {word}".strip()
                    continue
                if line and y <= limit:
                    pen.text((indent, y), line, font=font, fill=colour)
                    y += int(font.size * 1.25)
                line = word or ""
        return y

    def boxes_row(y: int, h: int, per_panel: list[tuple[dict, list]], kind: str | None = None) -> None:
        f_box = _font(9.5 * S)
        for p, placed in per_panel:
            if kind in ("arcs", "points"):
                # on a layer of the panel's own size: a bow that leaves the panel is cut at its edge
                layer = Image.new("RGB", (p["cols"], h), WELL)
                lp = ImageDraw.Draw(layer, "RGBA")
                base = h - 3 * S
                for x0, x1, _lane, label, shade, on_left, tw in placed:
                    ink = (*INK, int(255 * (0.4 + 0.5 * shade)))
                    a0, a1 = x0 - p["x0"], x1 - p["x0"]
                    if kind == "arcs":
                        rise = min(17 * S, max(7 * S, (a1 - a0) * 0.3))
                        lp.arc([a0, base - rise, max(a1, a0 + 2 * S), base + rise], 180, 360, fill=ink, width=max(2, round(1.4 * S)))
                        for foot in (a0, a1):
                            lp.ellipse([foot - 2 * S, base - 2 * S, foot + 2 * S, base + 2 * S], fill=ink)
                        if label and 0 <= (a0 + a1) / 2 <= p["cols"]:
                            lx = min(p["cols"] - tw, max(0, (a0 + a1) / 2 - tw / 2))
                            if _lane < 4:  # the line its row gave it (place_boxes)
                                lp.text((lx, _lane * 11 * S), label, font=f_box, fill=INK2)
                    else:
                        top = base - (0.35 + 0.65 * shade) * (h - 12 * S)
                        lp.line([(a0, base), (a0, top)], fill=ink, width=max(2, round(1.2 * S)))
                        lp.ellipse([a0 - 3 * S, top - 3 * S, a0 + 3 * S, top + 3 * S], fill=ink)
                        if label:
                            lp.text((a0 - 6 * S - tw if on_left else a0 + 6 * S, top - 6 * S), label, font=f_box, fill=INK2)
                lp.line([(0, base), (p["cols"], base)], fill=(*INK, 40), width=S)
                image.paste(layer, (p["x0"], y))
                continue
            pen.rectangle([p["x0"], y, p["x0"] + p["cols"], y + h], fill=WELL)
            for x0, x1, lane, label, shade, on_left, tw in placed:
                top = y + 2 * S + lane * 13 * S
                pen.rectangle([x0, top, x1, top + 10 * S], fill=(*INK, int(255 * (0.35 + 0.5 * shade))))
                if label:
                    pen.text((x0 - 4 * S - tw if on_left else x1 + 4 * S, top - S), label, font=f_box, fill=INK2)

    def most_of(datas: list[dict], panels: list[dict], high: float, values=lambda d: d["open"]) -> float:
        """The top of a track's rows: its largest value in what is shown (a closed place is not drawn as noise)."""
        most = 0.0
        for d, p in zip(datas, panels, strict=True):
            inside = (d["rel_open"] >= p["a"]) & (d["rel_open"] <= p["b"])
            if inside.any():
                most = max(most, float(values(d)[inside].max()))
        return max(most, high / 20) or 1.0

    # the overview's rows: what each track is compared with, over the whole context
    f_over = _font(10.5 * S, True)
    for item in over:
        t, y = item["t"], item["y"]
        if "placed" in item:
            boxes_row(y, item["h"], [(C, item["placed"])], t.draw)
            label_lines(y, [(t.label, f_over, INK2)], y + item["h"] - 13 * S)
            over_rows.append({"track": t.id, "what": "overview", "top": y, "bottom": y + item["h"]})
            continue
        d, groups = item["data"], t.store.groups
        chosen = next((p_ for p_ in plan if p_["t"] is t), None)
        compare = chosen["compare"] if chosen else groups[0]["id"]
        at = next((i for i, g in enumerate(groups) if g["id"] == compare), None)
        if t.store.axis or compare == "mean" or (at is None and compare != ABOVE):
            values, name = d["mean"][:, None], "mean" if not t.store.axis else t.store.axis["label"]
        else:
            values, name = d["open"][:, [at or 0]], groups[at or 0]["label"]
        oh = item["h"]
        most = most_of([d], [C], float(t.store.about.get("high") or 0), lambda _d: values)
        has, v, *_ = columns(d, C, 0, None, None, values=values, changes=False)
        row(y, C, has, v, v, v, v, most, True, 2, th=oh)
        over_rows.append({"track": t.id, "what": "overview", "top": y, "bottom": y + oh})
        if not item["with"]:
            scale_mark(y, most, oh)
            label_lines(y + 2 * S, [(t.label, f_over, INK2), (name, f_small, INK3)], y + oh - 10 * S)
            continue
        # the others over it as lines, each to its own top: where they agree, not how much they hold
        f_key = _font(9.5 * S)
        keys = [(t.label, (*INK3, 255))]
        for (other, d2), colour in zip(item["with"], ((120, 60, 150), (20, 120, 110)), strict=False):
            g2 = other.store.groups
            chosen2 = next((p_ for p_ in plan if p_["t"] is other), None)
            at2 = next((i for i, g in enumerate(g2) if g["id"] == (chosen2["compare"] if chosen2 else g2[0]["id"])), 0)
            values2 = d2["mean"][:, None] if other.store.axis else d2["open"][:, [at2]]
            most2 = most_of([d2], [C], float(other.store.about.get("high") or 0), lambda _d, values2=values2: values2)
            has2, v2, *_ = columns(d2, C, 0, None, None, values=values2, changes=False)
            ys = y + (oh - 1) - np.minimum(v2, most2) / most2 * (oh - 4 * S)
            run: list[tuple[float, float]] = []
            for i in range(C["cols"] + 1):
                if i < C["cols"] and has2[i]:
                    run.append((C["x0"] + i, float(ys[i])))
                    continue
                if len(run) > 1:
                    pen.line(run, fill=(*colour, 230), width=max(2, round(1.2 * S)), joint="curve")
                run = []
            keys.append((other.label, (*colour, 255)))
        # each one's name in the words' own ink, its mark beside it in the colour it is drawn in
        ky = y + S
        for i, (words, colour) in enumerate(keys):
            if ky > y + oh - 10 * S:
                break
            pen.rectangle([0, ky + 4 * S, 7 * S, ky + (8 if i == 0 else 6) * S], fill=colour)
            ky = label_lines(ky, [(words, f_key, INK2)], y + oh - 10 * S, indent=11 * S)
        label_lines(ky, [("each to its own top", f_key, INK3)], y + oh - 10 * S)

    if opens:
        # where each view lies in its surroundings, opening out into its tracks below
        vy = fan_y + 34 * S + 20 * S
        for p in P:
            xa = cx(p["a"])
            xb = max(cx(p["b"]), xa + 2 * S)
            pen.rectangle([xa, ry, xb, fan_y], fill=(*INK, 18))
            fan(xa, xb, fan_y, p["x0"], p["x0"] + p["cols"], fan_y + 34 * S)
            ruler(vy, p)

    for item in plan:
        t, y, datas = item["t"], item["y"], item["data"]
        groups, how, compare, full_ = t.store.groups, item["how"], item["compare"], item["full"]
        most = most_of(datas, P, item["high"])
        colour_ref = max(most, item["high"] / 3)
        if several:
            pen.text((0, y - 15 * S), t.label, font=_font(10.5 * S, True), fill=INK2)
            legend(item, y - 16 * S)

        def reference(d: dict, gi: int):
            if compare == "mean":
                return d["mean"], d["mean_change"]
            at = max(0, gi - 1) if compare == ABOVE else next((i for i, g in enumerate(groups) if g["id"] == compare), 0)
            return d["open"][:, at], (d["change"][:, at] if d["change"] is not None else None)

        def strip(yy: int, gi: int, sh: int) -> None:
            for p, d in zip(P, datas, strict=True):
                r_, rc_ = reference(d, gi)
                has, _v, _r, cv, cr = columns(d, p, gi, r_, rc_)
                dd = np.clip(np.log2((cv + 0.03) / (cr + 0.03)) / math.log2(full_), -1, 1)
                strength = np.abs(dd) * np.minimum(1, np.maximum(cv, cr) / (0.12 * colour_ref)) * has
                image.paste(Image.fromarray(np.repeat(_mix(strength, dd < 0)[None].astype(np.uint8), sh, axis=0)),
                            (p["x0"], yy))

        if how == "axis":
            n = len(groups)
            layout_rows.append({"track": t.id, "what": "trend", "top": y, "bottom": y + TH})
            layout_rows.append({"track": t.id, "what": "band", "top": y + TH + 5 * S, "bottom": y + TH + 5 * S + BAND})
            by = y + TH + 5 * S
            at = np.array([g.get("position", i) for i, g in enumerate(groups)], np.float64)
            for p, d in zip(P, datas, strict=True):
                has, v, r, cv, cr = columns(d, p, n - 1, d["open"][:, 0], d["change"][:, 0] if d["change"] is not None else None)
                _h, quiet, *_ = columns(d, p, n, None, None, values=np.c_[d["open"], d["mean"]], changes=False)
                row(y, p, has, quiet, quiet, cv, cr, most, False, full_)
                per = [columns(d, p, gi, d["mean"], None, changes=False) for gi in range(n)]
                values = np.stack([x[1] for x in per])  # groups x columns
                m = per[0][2]
                pos = at[0] + (at[-1] - at[0]) * np.arange(BAND) / (BAND - 1)
                lower = np.clip(np.searchsorted(at, pos, side="right") - 1, 0, n - 2)
                w = ((pos - at[lower]) / np.maximum(at[lower + 1] - at[lower], 1e-9))[:, None]
                value = values[lower] * (1 - w) + values[lower + 1] * w
                dd = np.clip(np.log2((value + 0.03) / (m[None] + 0.03)), -1, 1)
                strength = np.abs(dd) * np.minimum(1, np.maximum(value, m[None]) / (0.12 * colour_ref)) * per[0][0][None]
                image.paste(Image.fromarray(_mix(strength, dd < 0).astype(np.uint8)), (p["x0"], by))
            scale_mark(y, most)
            label_lines(y + 3 * S, [(t.store.axis["label"], f_label, INK),
                                    (f"from {t.store.axis['low']} to {t.store.axis['high']}", f_small, INK3)], y + TH)
            pen.text((0, by), t.store.axis["low"], font=f_small, fill=INK2)
            pen.text((0, by + BAND - 13 * S), t.store.axis["high"], font=f_small, fill=INK2)
            continue
        if how == "band":
            first = item["first"]
            layout_rows.append({"track": t.id, "group": groups[first]["id"], "top": y, "bottom": y + TH})
            for p, d in zip(P, datas, strict=True):
                has, v, *_ = columns(d, p, first, None, None)
                row(y, p, has, v, v, v, v, most, True, full_)
            scale_mark(y, most)
            label_lines(y + 3 * S, [(groups[first]["label"], f_label, INK), (groups[first].get("note", ""), f_small, INK3)],
                        y + TH)
            yy = y + TH + 5 * S
            sh = item["sh"]
            for gi in item["strips"]:
                strip(yy, gi, sh)
                layout_rows.append({"track": t.id, "group": groups[gi]["id"], "top": yy, "bottom": yy + sh})
                if sh >= 8 * S:
                    text = groups[gi]["label"]
                    while len(text) > 4 and pen.textlength(text, font=_font(9.5 * S)) > G - 8 * S:
                        text = text[:-2].rstrip() + "…"
                    pen.text((0, yy - S), text, font=_font(9.5 * S), fill=INK2)
                yy += sh + (0 if len(groups) > 40 else S)
            continue
        for gi, g in enumerate(groups):
            layout_rows.append({"track": t.id, "group": g["id"], "top": y, "bottom": y + TH})
            is_ref = gi == 0 if compare == ABOVE else g["id"] == compare
            for p, d in zip(P, datas, strict=True):
                r_, rc_ = reference(d, gi)
                has, v, r, cv, cr = columns(d, p, gi, r_, rc_)
                row(y, p, has, r if not is_ref else v, v, cv, cr, most, is_ref, full_)
                inside = (d["rel_open"] >= p["a"]) & (d["rel_open"] <= p["b"])
                if effect and not is_ref and inside.any() and float(r_[inside].sum()) > 0:
                    # how much this row holds in this view against what it is compared with
                    change = 100 * (float(d["open"][inside, gi].sum()) / float(r_[inside].sum()) - 1)
                    # to the percent; nearly all gone is not all gone: −99.6 %, never a rounded −100 %
                    digits = 1 if 99.5 <= abs(change) < 100 else 0
                    said = ("+" if change >= 0.5 else "−" if change <= -0.5 else "") + f"{abs(change):.{digits}f} %"
                    f_said = _font(10.5 * S, True)
                    sx = p["x0"] + p["cols"] - pen.textlength(said, font=f_said) - (22 if p is P[-1] else 5) * S
                    pen.text((sx, y + 3 * S), said, font=f_said, fill=INK2)
            scale_mark(y, most)
            against = "the mean" if compare == "mean" else groups[max(0, gi - 1)]["label"] if compare == ABOVE else next(
                (x["label"] for x in groups if x["id"] == compare), "")
            count = g.get("note") or (f"{g['cells']:,} cells" if g.get("cells") is not None else "")
            label_lines(y + 3 * S, [(g["label"], f_label, INK), (count, f_small, INK3),
                                    ("" if is_ref else f"vs {against}", f_small, INK3)], y + TH - 8 * S)
            y += TH + 7 * S

    for item in box_plan:
        t, y, box_h = item["t"], item["y"], item["h"]
        boxes_row(y, box_h, list(zip(P, item["placed"], strict=True)), t.draw)
        label_lines(y, [(t.label, f_label, INK)], y + box_h - 13 * S)
        layout_rows.append({"track": t.id, "what": t.draw if t.draw in ("arcs", "points") else "boxes", "top": y,
                            "bottom": y + box_h})

    # marked stretches: a light band over every track, its words above the first
    if marks and layout_rows:
        top, bottom = min(r["top"] for r in layout_rows), max(r["bottom"] for r in layout_rows)
        f_mark = _font(10 * S, True)
        for p in P:
            for m0, m1, label in marks:
                if m1 < p["a"] or m0 > p["b"]:
                    continue
                x0 = xp(p, max(p["a"], m0))
                x1 = max(xp(p, min(p["b"], m1)), x0 + 2 * S)
                pen.rectangle([x0, top, x1, bottom], fill=(214, 150, 20, 46), outline=(170, 110, 0, 150), width=1)
                if label:
                    tw = pen.textlength(label, font=f_mark)
                    tx = min(p["x0"] + p["cols"] - tw, max(p["x0"], (x0 + x1) / 2 - tw / 2))
                    pen.rectangle([tx - 2 * S, top - 13 * S, tx + tw + 2 * S, top - S], fill=(255, 255, 255, 215))
                    pen.text((tx, top - 13 * S), label, font=f_mark, fill=(130, 84, 0))
    if pieces and layout_rows:
        top = min(r["top"] for r in layout_rows)
        base = {"A": (52, 152, 90), "C": (47, 111, 181), "G": (222, 150, 40), "T": (200, 62, 62)}
        f_row = _font(10.5 * S)
        y_seq = piece_y + 30 * S + 18 * S
        for q in pieces:
            p, d0, d1 = q["p"], q["d0"], q["d1"]
            n = d1 - d0
            q["cw"] = cw = p["cols"] / n
            q["font"] = _font(min(13 * S, cw * 1.25), True)
            xa = xp(p, d0)
            xb = max(xp(p, d1), xa + 2 * S)
            pen.rectangle([xa, top, xb, piece_y], fill=(*INK, 16))
            fan(xa, xb, piece_y, p["x0"], p["x0"] + p["cols"], piece_y + 30 * S)
            ticks = max(2, min(9, p["cols"] // (75 * S)))
            every = next((m for m in (10, 20, 50, 100, 200) if n / m <= ticks), 200)
            for r in range(math.ceil(d0 / every) * every, d1, every):
                x = p["x0"] + (r - d0 + 0.5) * cw
                pen.line([(x, y_seq - 4 * S), (x, y_seq)], fill=INK3, width=S)
                label = "TSS" if r == 0 else f"{'+' if r > 0 else '−'}{abs(r):,}"  # to the base: these are bases
                lw = pen.textlength(label, font=f_mono)
                pen.text((min(p["x0"] + p["cols"] - lw, max(p["x0"], x - lw / 2)), y_seq - 17 * S), label, font=f_mono,
                         fill=INK3)

        def cell(q: dict, i: int, yy: int, letter: str, strong: bool) -> None:
            cw, x0 = q["cw"], q["p"]["x0"]
            colour = base.get(letter, INK3)
            pen.rectangle([x0 + i * cw, yy, x0 + (i + 1) * cw - S, yy + 18 * S], fill=(*colour, 105 if strong else 42))
            if cw >= 3.8 * S:
                lw = pen.textlength(letter, font=q["font"])
                pen.text((x0 + i * cw + (cw - S - lw) / 2, yy + 9 * S - q["font"].size * 0.62), letter, font=q["font"],
                         fill=INK if strong else colour)

        y = y_seq
        for q in pieces:
            for i, letter in enumerate(q["letters"]):
                cell(q, i, y, letter, False)
        pen.text((0, y + 2 * S), "Sequence", font=f_row, fill=INK2)
        y += 22 * S
        # motifs as logos under the bases they match: a letter as tall as it is certain there
        LH = 30 * S
        masks: dict[str, Any] = {}
        f_glyph = _font(64, True)
        for letter in "ACGT":
            drawn = Image.new("L", (96, 96), 0)
            ImageDraw.Draw(drawn).text((16, 8), letter, font=f_glyph, fill=255)
            masks[letter] = drawn.crop(drawn.getbbox())
        for name, motif, per_piece in logo_rows:
            pen.text((0, y + LH / 2 - 7 * S), name if pen.textlength(name, font=f_row) < G - 8 * S else name[:18] + "…",
                     font=f_row, fill=INK2)
            for q, sites in zip(pieces, per_piece, strict=True):
                wide = max(1, int(q["cw"] - S))
                for first, on in sites:
                    table = motif.probabilities if on == 1 else motif.probabilities[::-1, ::-1]
                    for j in range(motif.width):
                        chance = np.clip(np.asarray(table[j], np.float64), 1e-6, 1)
                        chance /= chance.sum()
                        certain = 2 + float((chance * np.log2(chance)).sum())  # bits: 2 when one base only
                        yy = float(y + LH)
                        for k in np.argsort(chance):
                            tall = chance[k] * certain / 2 * LH
                            if tall < 1:
                                continue
                            size = (wide, max(1, round(tall)))
                            x = round(q["p"]["x0"] + (first + j) * q["cw"])
                            image.paste(Image.new("RGB", size, base["ACGT"[k]]), (x, round(yy - tall)),
                                        masks["ACGT"[k]].resize(size))
                            yy -= tall
            y += LH + 4 * S
        for name, per_piece in on_pieces:
            pen.text((0, y), name if pen.textlength(name, font=f_row) < G - 8 * S else name[: 18] + "…", font=f_row, fill=INK2)
            for q, found in zip(pieces, per_piece, strict=True):
                left, right = q["p"]["x0"], q["p"]["x0"] + q["p"]["cols"]
                told = left  # where the words before these end: words under neighbours never touch
                for i0, i1, words in found:
                    x0, x1 = left + i0 * q["cw"], left + (i1 + 1) * q["cw"] - S
                    pen.rectangle([x0, y + 2 * S, x1, y + 5 * S], fill=(*INK, 200))
                    if words:
                        lw = pen.textlength(words, font=f_mono)
                        tx = max(told, min(right - lw, (x0 + x1) / 2 - lw / 2))
                        if tx + lw > right:  # no room left beside its neighbours' words: the bar alone
                            continue
                        pen.text((tx, y + 5 * S), words, font=f_mono, fill=INK2)
                        told = tx + lw + 5 * S
            y += 17 * S
        for name, per_piece in changed:
            text = name
            while len(text) > 4 and pen.textlength(text, font=f_row) > G - 8 * S:
                text = text[:-2].rstrip() + "…"
            pen.text((0, y + 2 * S), text, font=f_row, fill=INK2)
            for q, at in zip(pieces, per_piece, strict=True):
                for i, letter in at.items():
                    cell(q, i, y, letter, True)
            y += 19 * S
    out = io.BytesIO()
    if fast:
        image.save(out, "PNG", compress_level=1)
    else:
        image.save(out, "PNG", optimize=True)
    tracks_top = fan_y if opens else 0
    panels = [{"left": p["x0"], "right": p["x0"] + p["cols"], "from": p["a"], "to": p["b"], "top": tracks_top,
               "bottom": piece_y} for p in P]
    layout = {"width": W, "height": height, "scale": S, **panels[0], "panels": panels, "gene": where["gene"]["name"],
              "chrom": chrom, "tss": tss, "strand": strand, "rows": layout_rows + over_rows,
              "pieces": [{"panel": P.index(q["p"]), "left": q["p"]["x0"], "right": q["p"]["x0"] + q["p"]["cols"],
                          "from": q["d0"], "to": q["d1"], "top": piece_y, "bottom": height} for q in pieces]}
    if opens:
        layout["context"] = {"left": G, "right": G + total, "from": ca, "to": cb, "top": 0, "bottom": fan_y}
    return out.getvalue(), layout
