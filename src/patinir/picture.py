"""A place of a project as a picture (PNG): what the viewer shows there, still, for a text or a
figure. The same reading of the data as the page's (a column shows a track at its most open
position and at the one where it differs most; red more, blue less, full colour at the track's
``full_at``), drawn with Pillow: the whole window or a part of it, every track as the viewer
would open it (rows, bands, or along its axis). No motif sites, no DNA."""

from __future__ import annotations

import io
import math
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
    reach = 1.5 * gap / (b - a) * cols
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


def picture(project: Project, gene: str, **how) -> bytes:
    """The PNG of ``gene``'s surroundings in a project (``draw`` says what ``how`` may be)."""
    return draw(project, gene, **how)[0]


def draw(project: Project, gene: str, *, view: tuple[float, float] | None = None, ref: dict[str, str] | None = None,
         draw: dict[str, str] | None = None, full: dict[str, float] | None = None, width: int = 1000,
         scale: int = 2, annotations: list[dict] | None = None, context: tuple[float, float] | None = None,
         dna: tuple[float, float] | None = None) -> tuple[bytes, dict]:
    """The PNG of ``gene``'s surroundings in a project: its window, or ``view`` (from, to: bases
    from the gene's start, in its direction). ``ref``, ``draw`` and ``full`` say, per track id,
    what the page's *Compare with*, *Draw* and *Full colour at* would; ``annotations`` marks
    stretches of the genome (the project's own when not given).

    ``context`` (from, to) draws the genes over that wider stretch above, with the view fanning out
    of it to the tracks, so a close view says where it lies. ``dna`` (from, to: at most a few
    hundred bases inside the view) fans a piece out below the tracks into its bases, as the
    gene's strand reads them, with the boxes on them and what each variant changes.

    Also answers where things are in the picture, in its pixels, for whoever draws on it: the
    left and right edge of the tracks and the bases they stand for (``x = left + (base - from)
    / (to - from) * (right - left)``, bases counted from the gene's start in its direction), and
    each row's or band's top and bottom."""
    from .server import locus as locus_of

    where = locus_of(project, gene)
    tss, strand, chrom = int(where["tss"]), int(where["strand"]), where["chrom"]
    a, b = view or tuple(where["window"])
    a, b = float(min(a, b)), float(max(a, b))
    g0, g1 = (tss + a, tss + b) if strand == 1 else (tss - b, tss - a)
    g0, g1 = math.floor(g0), math.ceil(g1) + 1
    ca, cb = (float(min(context)), float(max(context))) if context else (a, b)
    ca, cb = min(ca, a), max(cb, b)
    S = scale
    G, W = 150 * S, width * S
    cols = W - G - S
    tracks = [t for t in project.tracks if t.store is not None]
    several = len(tracks) > 1
    TH, BAND, SH = 54 * S, 34 * S, 9 * S

    # what each track holds here, and how it is drawn
    plan: list[dict[str, Any]] = []
    height = 72 * S
    genes = []
    if project.genome.genes is not None:
        gc0, gc1 = (tss + ca, tss + cb) if strand == 1 else (tss - cb, tss - ca)
        genes = project.genome.genes.overlapping(chrom, math.floor(gc0), math.ceil(gc1) + 1)
    # genes in lanes, each with room for its name beside it (placed in pixels, so names never
    # run into a neighbour)
    from PIL import Image, ImageDraw

    measure = ImageDraw.Draw(Image.new("RGB", (4, 4)))
    f_gene, f_gene_bold = _font(10.5 * S, False, True), _font(10.5 * S, True, True)
    x_at = lambda rel: G + (rel - a) / (b - a) * cols
    cx = lambda rel: G + (rel - ca) / (cb - ca) * cols  # on the context above (the view itself without one)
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
    fan_y = height
    if context:
        height += 34 * S + 26 * S  # the fan from the context down to the view, and the view's own ruler
    for t in tracks:
        got = t.store.along(chrom, max(0, g0), g1, max(100, min(cols, 40000)))
        rel_open = (np.asarray(got["open_at"]).astype(np.float64) - tss) * strand
        open_ = np.asarray(got["open"], np.float32).reshape(len(rel_open), -1)
        rel_change = change = None
        if got.get("change_at") is not None:
            rel_change = (np.asarray(got["change_at"]).astype(np.float64) - tss) * strand
            change = np.asarray(got["change"], np.float32).reshape(len(rel_change), -1)
        groups = t.store.groups
        axis = t.store.axis
        source = t.store.about.get("source", {}) or {}
        how = (draw or {}).get(t.id) or t.draw or source.get("draw") or ("band" if len(groups) > 8 else "rows")
        if axis or len(groups) < 3:
            how = "axis" if axis else "rows"
        compare = (ref or {}).get(t.id) or t.reference or groups[0]["id"]
        item = {"t": t, "rel_open": rel_open, "open": open_, "rel_change": rel_change, "change": change, "how": how,
                "compare": compare, "full": float((full or {}).get(t.id) or t.full_at or 2), "y": height,
                "high": float(t.store.about.get("high") or 0), "gap": float(got["level"] or t.store.step)}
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
    # tracks of boxes: each box in the first of three lanes with room for it
    box_plan = []
    for t in project.tracks:
        if t.boxes is None:
            continue
        found = t.boxes.on(chrom)
        scores = [bx["score"] for bx in found if bx["score"] is not None]
        lo_s, hi_s = (min(scores), max(scores)) if scores else (0.0, 0.0)
        placed, ends = [], []
        f_words = _font(9.5 * S)
        for bx in sorted(found, key=lambda bx: min((bx["start"] - tss) * strand, (bx["end"] - tss) * strand)):
            r0, r1 = sorted(((bx["start"] - tss) * strand, (bx["end"] - tss) * strand))
            if r1 < a or r0 > b:
                continue
            x0 = x_at(max(a, r0))
            x1 = max(x_at(min(b, r1)), x0 + 2 * S)
            tw = measure.textlength(bx["label"], font=f_words) if bx["label"] else 0
            # its words on its right when the picture has room there, else on its left
            on_left = bool(tw) and x1 + 4 * S + tw > W - S
            left = x0 - (tw + 4 * S if on_left else 0)
            right = x1 + (tw + 4 * S if tw and not on_left else 0)
            lane = next((i for i, e in enumerate(ends) if e + 4 * S <= left), None)
            if lane is None:
                lane = len(ends) if len(ends) < 4 else min(range(len(ends)), key=lambda i: ends[i])
                if lane == len(ends):
                    ends.append(0)
            ends[lane] = right
            shade = 1.0 if bx["score"] is None or hi_s <= lo_s else (bx["score"] - lo_s) / (hi_s - lo_s)
            placed.append((x0, x1, lane, bx["label"], shade, on_left, tw))
        box_lanes = max(1, len(ends))
        box_plan.append({"t": t, "y": height, "lanes": box_lanes, "placed": placed})
        height += box_lanes * 13 * S + 8 * S
    # the DNA of a piece, below: its bases, the boxes on them, what each variant changes
    piece = None
    if dna and project.genome.sequence is not None:
        d0, d1 = math.floor(max(a, min(dna))), math.ceil(min(b, max(dna)))
        if 8 <= d1 - d0 <= 400:
            lo_p, hi_p = (tss + d0, tss + d1) if strand == 1 else (tss - d1 + 1, tss - d0 + 1)
            letters = project.genome.sequence.sequence(chrom, lo_p, hi_p).upper()
            if strand == -1:
                letters = letters[::-1].translate(str.maketrans("ACGT", "TGCA"))
            changed = []  # (the variant's name, {base index: new letter})
            seen = set()
            for t in tracks:
                names = {g["id"]: g["label"] for g in t.store.groups}
                for v in (t.store.about.get("source") or {}).get("variants") or []:
                    at = {}
                    for pos, _ref, alt in v["edits"]:
                        i = (int(pos) - tss) * strand - d0
                        if 0 <= i < d1 - d0:
                            at[i] = alt if strand == 1 else alt.translate(str.maketrans("ACGT", "TGCA"))
                    if at and v["id"] not in seen:
                        seen.add(v["id"])
                        changed.append((names.get(v["id"], v["id"]), at))
            on_piece = []  # (the track's name, [(first base index, last, words)])
            for t in project.tracks:
                if t.boxes is None:
                    continue
                found = []
                for bx in t.boxes.on(chrom):
                    r0, r1 = sorted(((bx["start"] - tss) * strand, (bx["end"] - 1 - tss) * strand))
                    if r1 >= d0 and r0 < d1:
                        found.append((max(0, r0 - d0), min(d1 - d0 - 1, r1 - d0), bx["label"]))
                if found:
                    on_piece.append((t.label, sorted(found)))
            piece = {"d0": d0, "d1": d1, "letters": letters, "changed": changed[:10], "boxes": on_piece, "y": height}
            height += 30 * S + 20 * S + 22 * S + len(on_piece) * 17 * S + len(piece["changed"]) * 19 * S + 6 * S
    height += 8 * S
    marks = []
    for m in project.annotations if annotations is None else annotations:
        if str(m.get("chrom", "")).removeprefix("chr") != str(chrom).removeprefix("chr"):
            continue
        m0, m1 = sorted(((int(m["start"]) - tss) * strand, (int(m["end"]) - tss) * strand))
        if m1 >= a and m0 <= b:
            marks.append((max(a, m0), min(b, m1), str(m.get("label") or "")))
    layout_rows: list[dict] = []

    image = Image.new("RGB", (W, height), PAPER)
    pen = ImageDraw.Draw(image, "RGBA")
    x_of = lambda rel: G + (rel - a) / (b - a) * cols
    f_name, f_small, f_label, f_mono = _font(19 * S / 1, True, True), _font(10.5 * S), _font(12 * S), _font(10 * S)

    # the gene, where this is, and the scale of the colours
    pen.text((0, 4 * S), where["gene"]["name"], font=f_name, fill=INK)
    lo_g, hi_g = (tss + a, tss + b) if strand == 1 else (tss - b, tss - a)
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

    # the ruler: bases from the gene's start
    ry = 68 * S
    pen.line([(G, ry), (W - S, ry)], fill=RULE, width=S)
    def ruler(y: int, r0: float, r1: float, place) -> None:
        """Ticks along a stretch, each with how far it is from the gene's start."""
        step = 10 ** math.floor(math.log10((r1 - r0) / 4))
        step = next(m * step for m in (1, 2, 5, 10) if (r1 - r0) / (m * step) <= 7)
        tick = math.ceil(r0 / step) * step
        while tick <= r1:
            x = place(tick)
            pen.line([(x, y - 4 * S), (x, y)], fill=INK3, width=S)
            label = _dist(tick)
            lw = pen.textlength(label, font=f_mono)
            pen.text((min(W - lw, max(G, x - lw / 2)), y - 17 * S), label, font=f_mono, fill=INK if label == "TSS" else INK3)
            tick += step

    def fan(x0: float, x1: float, y0: int, x2: float, x3: float, y1: int, alpha: int = 18) -> None:
        """A stretch opening out: from x0..x1 at y0 to x2..x3 at y1."""
        ts = np.linspace(0, 1, 24)
        ease = ts * ts * (3 - 2 * ts)
        left = [(x0 + (x2 - x0) * e, y0 + (y1 - y0) * t) for t, e in zip(ts, ease, strict=True)]
        right = [(x1 + (x3 - x1) * e, y0 + (y1 - y0) * t) for t, e in zip(ts, ease, strict=True)]
        pen.polygon(left + right[::-1], fill=(*INK, alpha))

    ruler(ry, ca, cb, cx)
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
    if context:
        # where the view lies in its surroundings, opening out into the tracks below
        xa = cx(a)
        xb = max(cx(b), xa + 2 * S)
        pen.rectangle([xa, ry, xb, fan_y], fill=(*INK, 18))
        fan(xa, xb, fan_y, G, W - S, fan_y + 34 * S)
        vy = fan_y + 34 * S + 20 * S
        pen.line([(G, vy), (W - S, vy)], fill=RULE, width=S)
        ruler(vy, a, b, x_of)

    def row(y: int, has, quiet, v, cv, cr, most: float, is_ref: bool, full_: float) -> None:
        """A row: the compared shape pale, the change from it filled, the group's own line thin."""
        grid = np.empty((TH, cols, 3), np.float32)
        grid[:] = WELL
        ys = np.arange(TH)[:, None]
        top = lambda value: (TH - 1) - np.minimum(value, most) / most * (TH - 4 * S)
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
        image.paste(Image.fromarray(grid.astype(np.uint8)), (G, y))
        half = most * 0.5
        mag = 10 ** math.floor(math.log10(half)) if half > 0 else 1
        nice = next(m * mag for m in (5, 2, 1) if m * mag <= half) if half > 0 else 0
        label = f"{nice:g}"
        pen.text((W - S - pen.textlength(label, font=f_mono) - 3 * S, y + TH - (nice / most) * (TH - 4 * S) - 12 * S),
                 label, font=f_mono, fill=INK3)

    def label_lines(y: int, lines: list[tuple[str, Any, tuple]], limit: int) -> None:
        for text, font, colour in lines:
            words, line = text.split(" "), ""
            for word in words + [None]:
                if word is not None and pen.textlength(f"{line} {word}".strip(), font=font) <= G - 12 * S:
                    line = f"{line} {word}".strip()
                    continue
                if line and y <= limit:
                    pen.text((0, y), line, font=font, fill=colour)
                    y += int(font.size * 1.25)
                line = word or ""

    for item in plan:
        t, y = item["t"], item["y"]
        groups, how, compare, full_ = t.store.groups, item["how"], item["compare"], item["full"]
        rel_open, open_, rel_change, change = item["rel_open"], item["open"], item["rel_change"], item["change"]
        inside = (rel_open >= a) & (rel_open <= b)
        most = float(open_[inside].max()) if inside.any() else 0.0
        most = max(most, item["high"] / 20) or 1.0
        colour_ref = max(most, item["high"] / 3)
        if several:
            pen.text((0, y - 15 * S), t.label, font=_font(10.5 * S, True), fill=INK2)
            legend(item, y - 16 * S)
        mean = open_.mean(axis=1) if len(open_) else np.zeros(0, np.float32)
        mean_change = change.mean(axis=1) if change is not None else None

        def reference(gi: int):
            if compare == "mean":
                return mean, mean_change
            at = max(0, gi - 1) if compare == ABOVE else next((i for i, g in enumerate(groups) if g["id"] == compare), 0)
            return open_[:, at], (change[:, at] if change is not None else None)

        def strip(yy: int, gi: int, sh: int) -> None:
            r_, rc_ = reference(gi)
            has, _v, _r, cv, cr = _columns(rel_open, open_, rel_change, change, a, b, cols, gi, r_, rc_, gap=item["gap"])
            d = np.clip(np.log2((cv + 0.03) / (cr + 0.03)) / math.log2(full_), -1, 1)
            strength = np.abs(d) * np.minimum(1, np.maximum(cv, cr) / (0.12 * colour_ref)) * has
            image.paste(Image.fromarray(np.repeat(_mix(strength, d < 0)[None].astype(np.uint8), sh, axis=0)), (G, yy))

        if how == "axis":
            n = len(groups)
            layout_rows.append({"track": t.id, "what": "trend", "top": y, "bottom": y + TH})
            layout_rows.append({"track": t.id, "what": "band", "top": y + TH + 5 * S, "bottom": y + TH + 5 * S + BAND})
            has, v, r, cv, cr = _columns(rel_open, open_, rel_change, change, a, b, cols, n - 1, open_[:, 0],
                                         change[:, 0] if change is not None else None, gap=item["gap"])
            _h, quiet, *_ = _columns(rel_open, np.c_[open_, mean], None, None, a, b, cols, n, None, None, gap=item["gap"])
            row(y, has, quiet, quiet, cv, cr, most, False, full_)
            label_lines(y + 3 * S, [(t.store.axis["label"], f_label, INK),
                                    (f"from {t.store.axis['low']} to {t.store.axis['high']}", f_small, INK3)], y + TH)
            by = y + TH + 5 * S
            at = np.array([g.get("position", i) for i, g in enumerate(groups)], np.float64)
            per = [_columns(rel_open, open_, None, None, a, b, cols, gi, mean, None, gap=item["gap"]) for gi in range(n)]
            values = np.stack([p[1] for p in per])  # groups x columns
            m = per[0][2]
            pos = at[0] + (at[-1] - at[0]) * np.arange(BAND) / (BAND - 1)
            lower = np.clip(np.searchsorted(at, pos, side="right") - 1, 0, n - 2)
            w = ((pos - at[lower]) / np.maximum(at[lower + 1] - at[lower], 1e-9))[:, None]
            value = values[lower] * (1 - w) + values[lower + 1] * w
            d = np.clip(np.log2((value + 0.03) / (m[None] + 0.03)), -1, 1)
            strength = np.abs(d) * np.minimum(1, np.maximum(value, m[None]) / (0.12 * colour_ref)) * per[0][0][None]
            image.paste(Image.fromarray(_mix(strength, d < 0).astype(np.uint8)), (G, by))
            pen.text((0, by), t.store.axis["low"], font=f_small, fill=INK2)
            pen.text((0, by + BAND - 13 * S), t.store.axis["high"], font=f_small, fill=INK2)
            continue
        if how == "band":
            first = item["first"]
            layout_rows.append({"track": t.id, "group": groups[first]["id"], "top": y, "bottom": y + TH})
            has, v, r, cv, cr = _columns(rel_open, open_, rel_change, change, a, b, cols, first, None, None, gap=item["gap"])
            row(y, has, v, v, v, v, most, True, full_)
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
            r_, rc_ = reference(gi)
            has, v, r, cv, cr = _columns(rel_open, open_, rel_change, change, a, b, cols, gi, r_, rc_, gap=item["gap"])
            row(y, has, r if not is_ref else v, v, cv, cr, most, is_ref, full_)
            against = "the mean" if compare == "mean" else groups[max(0, gi - 1)]["label"] if compare == ABOVE else next(
                (x["label"] for x in groups if x["id"] == compare), "")
            count = g.get("note") or (f"{g['cells']:,} cells" if g.get("cells") is not None else "")
            label_lines(y + 3 * S, [(g["label"], f_label, INK), (count, f_small, INK3),
                                    ("" if is_ref else f"vs {against}", f_small, INK3)], y + TH - 8 * S)
            y += TH + 7 * S

    for item in box_plan:
        t, y, box_lanes = item["t"], item["y"], item["lanes"]
        pen.rectangle([G, y, W - S, y + box_lanes * 13 * S + 2 * S], fill=WELL)
        f_box = _font(9.5 * S)
        for x0, x1, lane, label, shade, on_left, tw in item["placed"]:
            top = y + 2 * S + lane * 13 * S
            pen.rectangle([x0, top, x1, top + 10 * S], fill=(*INK, int(255 * (0.35 + 0.5 * shade))))
            if label:
                pen.text((x0 - 4 * S - tw if on_left else x1 + 4 * S, top - S), label, font=f_box, fill=INK2)
        label_lines(y, [(t.label, f_label, INK)], y + box_lanes * 13 * S)
        layout_rows.append({"track": t.id, "what": "boxes", "top": y, "bottom": y + box_lanes * 13 * S + 2 * S})

    # marked stretches: a light band over every track, its words above the first
    if marks and layout_rows:
        top, bottom = min(r["top"] for r in layout_rows), max(r["bottom"] for r in layout_rows)
        f_mark = _font(10 * S, True)
        for m0, m1, label in marks:
            x0, x1 = x_of(m0), max(x_of(m1), x_of(m0) + 2 * S)
            pen.rectangle([x0, top, x1, bottom], fill=(214, 150, 20, 46), outline=(170, 110, 0, 150), width=1)
            if label:
                tw = pen.textlength(label, font=f_mark)
                tx = min(W - tw - S, max(G, (x0 + x1) / 2 - tw / 2))
                pen.rectangle([tx - 2 * S, top - 13 * S, tx + tw + 2 * S, top - S], fill=(255, 255, 255, 215))
                pen.text((tx, top - 13 * S), label, font=f_mark, fill=(130, 84, 0))
    if piece is not None and layout_rows:
        d0, d1, letters = piece["d0"], piece["d1"], piece["letters"]
        n = d1 - d0
        cw = cols / n
        top, bottom = min(r["top"] for r in layout_rows), max(r["bottom"] for r in layout_rows)
        y = piece["y"]
        pen.rectangle([x_of(d0), top, max(x_of(d1), x_of(d0) + 2 * S), y], fill=(*INK, 16))
        fan(x_of(d0), max(x_of(d1), x_of(d0) + 2 * S), y, G, W - S, y + 30 * S)
        y += 30 * S + 18 * S
        every = next(m for m in (10, 20, 50, 100) if n / m <= 9)
        for r in range(math.ceil(d0 / every) * every, d1, every):
            x = G + (r - d0 + 0.5) * cw
            pen.line([(x, y - 4 * S), (x, y)], fill=INK3, width=S)
            label = "TSS" if r == 0 else f"{'+' if r > 0 else '−'}{abs(r):,}"  # to the base: these are bases
            lw = pen.textlength(label, font=f_mono)
            pen.text((min(W - lw, max(G, x - lw / 2)), y - 17 * S), label, font=f_mono, fill=INK3)
        base = {"A": (52, 152, 90), "C": (47, 111, 181), "G": (222, 150, 40), "T": (200, 62, 62)}
        f_base = _font(min(13 * S, cw * 1.25), True)
        f_row = _font(10.5 * S)

        def cell(i: int, yy: int, letter: str, strong: bool) -> None:
            colour = base.get(letter, INK3)
            pen.rectangle([G + i * cw, yy, G + (i + 1) * cw - S, yy + 18 * S], fill=(*colour, 105 if strong else 42))
            if cw >= 5 * S:
                lw = pen.textlength(letter, font=f_base)
                pen.text((G + i * cw + (cw - S - lw) / 2, yy + 9 * S - f_base.size * 0.62), letter, font=f_base,
                         fill=INK if strong else colour)

        for i, letter in enumerate(letters):
            cell(i, y, letter, False)
        pen.text((0, y + 2 * S), "Sequence", font=f_row, fill=INK2)
        y += 22 * S
        for name, found in piece["boxes"]:
            pen.text((0, y), name if pen.textlength(name, font=f_row) < G - 8 * S else name[: 18] + "…", font=f_row, fill=INK2)
            for i0, i1, words in found:
                x0, x1 = G + i0 * cw, G + (i1 + 1) * cw - S
                pen.rectangle([x0, y + 2 * S, x1, y + 5 * S], fill=(*INK, 200))
                if words:
                    lw = pen.textlength(words, font=f_mono)
                    pen.text((min(W - lw, max(G, (x0 + x1) / 2 - lw / 2)), y + 5 * S), words, font=f_mono, fill=INK2)
            y += 17 * S
        for name, at in piece["changed"]:
            text = name
            while len(text) > 4 and pen.textlength(text, font=f_row) > G - 8 * S:
                text = text[:-2].rstrip() + "…"
            pen.text((0, y + 2 * S), text, font=f_row, fill=INK2)
            for i, letter in at.items():
                cell(i, y, letter, True)
            y += 19 * S
    out = io.BytesIO()
    image.save(out, "PNG", optimize=True)
    layout = {"width": W, "height": height, "left": G, "right": G + cols, "from": a, "to": b, "gene": where["gene"]["name"],
              "chrom": chrom, "tss": tss, "strand": strand, "rows": layout_rows}
    return out.getvalue(), layout
