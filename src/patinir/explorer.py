"""Export a multi-scale Patinir model with a linked cursor and range selector."""

from __future__ import annotations

import base64
import json
import math
import re
from dataclasses import dataclass
from html import escape
from importlib import resources
from pathlib import Path

import numpy as np

from .picture import _letters


@dataclass
class Explorer:
    """A portable figure. The SVG in both formats has the same coordinate map."""

    svg: str
    layout: dict
    title: str
    notes_html: str
    alternatives: dict

    @property
    def html(self) -> str:
        template = resources.files("patinir").joinpath("explorer.html").read_text(encoding="utf-8")
        data = json.dumps(self.layout, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
        editor = resources.files("patinir").joinpath("explorer.js").read_text(encoding="utf-8")
        figure = self.svg
        for anchor, extra in self.alternatives.items():
            figure = figure.replace(anchor, extra + anchor, 1)
        fields = {
            "EDITOR": editor,
            "TITLE": escape(self.title),
            "FIGURE": figure,
            "NOTES": self.notes_html,
            "DATA": data,
        }
        return re.sub(r"__(TITLE|FIGURE|NOTES|DATA|EDITOR)__", lambda m: fields[m[1]], template)

    def save(self, path: str | Path):
        """Write a standalone .html or .svg file."""
        path = Path(path)
        if path.suffix not in (".html", ".svg"):
            raise ValueError("Expected an .html or .svg path")
        path.write_text(self.svg if path.suffix == ".svg" else self.html, encoding="utf-8")


def _details(m, seq, profiles):
    """Match by containment, allowing many motifs in one merged panel."""
    lo, hi = map(int, m["context"])
    spans = m["panels"]
    if not spans or not m["pieces"] or len(seq) != hi - lo:
        raise ValueError("Supply the context DNA and at least one panel with a sequence detail")
    end = lo
    for a, b in spans:
        if not end <= a < b <= hi:
            raise ValueError("Use ordered, disjoint panels inside the context")
        end = b
    details = []
    end = lo
    for i, p in enumerate(m["pieces"]):
        j = p["panel"]
        a, b = p["from"], p["to"]
        if not p["letters"] or seq[a - lo : b - lo].upper() != p["letters"].upper():
            raise ValueError("Detail DNA differs from context DNA in transcription order")
        matches = [r for r in m["regions"] if r["a"] <= a and b <= r["b"]]
        if len(matches) > 1:
            raise ValueError("A detail falls in more than one named region")
        reg = (
            matches[0]
            if matches
            else {"name": str(i + 1), "label": f"{(a + b) / 2000:+.1f} kb", "a": a, "b": b}
        )
        name = reg["name"]
        if not name or any(q["id"] == name for q in details):
            raise ValueError("Use one DNA detail per uniquely named region")
        q = {
            "id": name,
            "panel": j,
            "lo": a,
            "hi": b,
            "dna": p["letters"].upper(),
            "reg": reg,
            "a": a,
            "b": b,
        }
        if profiles:
            entry = profiles["data"][name]
            left, right = entry["a"], entry["b"]
            q.update(a=left, b=right)
            for key in ("profile", "counts"):
                if key == "counts" and key not in entry:
                    continue
                values = np.asarray(entry[key])
                if (
                    values.shape != (2 * len(profiles["rows"]), right - left)
                    or not np.isfinite(values).all()
                    or values.min() < 0
                ):
                    raise ValueError(
                        f"{name}: expected two finite nonnegative {key} arrays per row, one value per base"
                    )
                q[key] = values.tolist()
            if np.max(q["profile"]) > profiles["limit"]:
                raise ValueError(f"{name}: increase profile limit")
        start, stop = spans[j]
        if not (
            start <= q["a"] <= a < b <= q["b"] <= stop
            and q["a"] >= end
            and start <= reg["a"] < reg["b"] <= stop
        ):
            raise ValueError(f"{name}: details must be ordered, disjoint and inside their parent panel")
        end = q["b"]
        details.append(q)
    return details


def render(
    m,
    *,
    sequence,
    comparisons=(),
    scale_breaks=(),
    conservation=None,
    profiles=None,
    links=None,
    theme=None,
    pinned_genes=None,
    width=1900,
    title=None,
    notes_html="",
) -> Explorer:
    """Draw a Patinir model with precomputed tracks and coordinate-linked fans.

    All intervals are half-open offsets from the TSS in transcription order.
    Supply context DNA in the same orientation. Each DNA detail identifies a
    named region. Profiles and changes are keyed by region name. For each
    comparison, give the track id, two group ids, labels, and one positive
    limit per block of panels. Breaks index the first panel of each new block.
    A comparison may instead supply an ordered scales mapping. The first
    entry is the static default. Each setting specifies limits, optional
    ticks, and either a symlog constant or a local axis per panel.
    Optional link labels, scores, profiles and contrasts come from the caller.
    Only pass trusted markup as notes_html, which is embedded verbatim.
    """
    theme = {
        "accent": "#00766f",
        "tss": "#99570e",
        "alternatives": 0.28,
        "window_colors": {},
        "blue": "#2667ae",
        "red": "#bb4228",
        "links": "#60478e",
        **(theme or {}),
    }
    for c in [theme[k] for k in ("accent", "tss", "blue", "red", "links")] + list(
        theme["window_colors"].values()
    ):
        if not re.fullmatch(r"#[a-fA-F0-9]{6}", c):
            raise ValueError("Use six-digit hex colours")
    if not 0 <= theme["alternatives"] <= 1:
        raise ValueError("Alternative letter opacity must be between zero and one")
    if profiles and (not profiles["rows"] or len(profiles["labels"]) != 2 or profiles["limit"] <= 0):
        raise ValueError("Give profile rows, two conditions and a positive limit")
    details = _details(m, sequence, profiles)
    spans = m["panels"]
    blocks = [0, *scale_breaks]
    if blocks != sorted(set(blocks)) or blocks[-1] >= len(spans):
        raise ValueError("Use increasing, internal panel indices for scale breaks")
    modes = []
    for row in comparisons:
        scales = row.get("scales", {})
        if scales:
            if modes and list(scales) != modes:
                raise ValueError("Use the same ordered scale choices for switchable comparisons")
            modes = list(scales)
        for settings in scales.values() if scales else [row]:
            limits = settings["limits"]
            expected = len(spans) if settings.get("local") else len(blocks)
            if (
                len(limits) != expected
                or not all(math.isfinite(x) and x > 0 for x in limits)
                or len(row["labels"]) != 2
            ):
                raise ValueError("Give two labels and a positive limit per block or local panel")
            c = settings.get("symlog")
            if c is not None and (not math.isfinite(c) or c <= 0):
                raise ValueError("A symlog constant must be positive and finite")
            if any(not 0 < x < min(limits) for x in settings.get("ticks", ())):
                raise ValueError("Intermediate ticks must lie inside the axis")
    phy = [] if not conservation else list(conservation["scores"])
    if conservation and (len(phy) != len(sequence) or conservation["bin"] < 1):
        raise ValueError("Supply one score per context base and a positive bin size")
    layout = {
        "modes": modes,
        "ctx": m["context"],
        "chrom": m["chrom"],
        "tss": m["tss"],
        "strand": m["strand"],
        "seq": sequence,
        "phy": phy,
        "score": conservation["name"] if conservation else "",
        "profiles": profiles["rows"] if profiles else None,
        "conditions": profiles["labels"] if profiles else None,
        "details": details,
        "peaks": [],
        "pinned": list(pinned_genes if pinned_genes is not None else [m["gene"]]),
        "bands": [],
        "genes": [],
        "blocks": blocks,
        "panelsGap": 18,
        "axisGap": 36,
        "hits": [],
        "rows": [],
    }
    alternatives = {}
    svg = _draw(m, layout, width, theme, comparisons, blocks, conservation, profiles, links, alternatives)
    return Explorer(svg, layout, title or m["gene"], notes_html, alternatives)


def _axis_fraction(value, limit, constant=None):
    """Signed log1p scale, approximately linear near zero, in data units."""
    if constant is None:
        return value / limit
    return np.sign(value) * np.log1p(np.abs(value) / constant) / np.log1p(limit / constant)


def _gene_rows(genes, scale, low, high, *, detail=False):
    """Keep exon spans, arrows and labels together in the first free row.

    Repack at each scale. A gene clipped to the edge of a detail panel gets
    a label only when its transcription start is visible there.
    """
    occupied = []
    order = sorted(genes, key=lambda g: (not g["opened"], g["a"] - g["b"], g["a"]))
    for g in order:
        start, stop = max(low, g["a"]), min(high, g["b"])
        if start >= stop:
            continue
        x1, x2 = scale(start), scale(stop)
        tss = g["a"] if g["forward"] else g["b"]
        name = g["name"]
        if detail:
            label = name if low <= tss < high else ""
        else:
            label = name + " →" if g["forward"] else "← " + name
        # Reserve a generous advance for italic and bold glyphs and extra
        # room for the strand arrow. Never move a label into a neighbour.
        half = sum(15 if c in "WwMm" else 11 for c in label) / 2
        if detail and 2 * half > scale(high) - scale(low):
            label, half = "", 0
        centre = min(scale(high) - half, max(scale(low) + half, (x1 + x2) / 2))
        left, right = min(x1, centre - half), max(x2, centre + half)
        for row, intervals in enumerate(occupied):
            if all(right + 12 <= a or left >= b + 12 for a, b in intervals):
                break
        else:
            row = len(occupied)
            occupied.append([])
        occupied[row].append((left, right))
        yield g, row, centre, label


def _draw(m, layout, width, theme, comparisons, blocks, conservation, profiles, links, alternatives):
    ink, muted, light = "#192e40", "#4b6273", "#c7d2da"
    red, blue, trackColor = theme["red"], theme["blue"], theme["links"]
    W, L, R = int(width), 191, int(width) - 17
    details = layout["details"]
    spans = m["panels"]
    lo, hi = map(int, m["context"])
    gap, axis_space = layout["panelsGap"], layout["axisGap"]
    step = (R - L - gap * (len(spans) - 1) - axis_space * (len(blocks) - 1)) / sum(b - a for a, b in spans)
    if step <= 0 or min(b - a for a, b in spans) * step < 22:
        raise ValueError("Increase width for these panels")
    faded = float(theme["alternatives"])
    items = []
    out = items.append

    # Tag logical layers once. The portable editor can rearrange the same
    # paths as the static SVG without reading pixels or recomputing signals.
    def wrap(start, y=None, **attrs):
        if y is not None:
            attrs["y"] = y
        fields = " ".join(f'data-{key}="{escape(str(value))}"' for key, value in attrs.items())
        items[start:] = [f"<g {fields}>", "".join(items[start:]), "</g>"]

    def band(key, name, y, height):
        layout["bands"].append([key, name, y, height])

    def color(j):
        return theme["window_colors"].get(j, theme["accent"])

    def hit(x, y, w, h, q):
        layout["hits"].append([x - w / 2, y - h / 2, x + w / 2, y + h / 2, (q["lo"] + q["hi"]) // 2])

    def text(x, y, s, size=13, c=ink, weight=400, anchor="start", italic=False):
        style = "italic" if italic else "normal"
        out(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{c}" text-anchor="{anchor}" font-weight="{weight}" font-style="{style}">{escape(str(s))}</text>'
        )

    def rect(x, y, width, height, c, opacity=1, stroke="none"):
        out(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height}" fill="{c}" opacity="{opacity}" stroke="{stroke}"/>'
        )

    def path(d, c, stroke="none", sw=1, opacity=1):
        out(
            f'<path d="{d}" fill="{c}" stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round" opacity="{opacity}"/>'
        )

    def line(x, y, x1, y1, c, width=1, opacity=1):
        path(f"M{x:.2f} {y:.2f}L{x1:.2f} {y1:.2f}", "none", c, width, opacity)

    def curve(x, y):
        return "M" + "L".join(f"{a:.2f} {b:.2f}" for a, b in zip(x, y))

    def unpack(value):
        return np.frombuffer(base64.b64decode(value), "<f4").astype(float)

    def gene(g, scale, low, high, y):
        a = max(g["a"], low)
        b = min(g["b"], high)
        if b <= a:
            return
        c = ink if g["name"] in layout["pinned"] else "#788c9a"
        line(scale(a), y, scale(b), y, c, 1.7)
        for l, r in g["exons"]:
            if r > low and l < high:
                rect(
                    scale(max(low, l)),
                    y - 4,
                    max(1.6, scale(min(r, high)) - scale(max(l, low))),
                    8,
                    c,
                )

    def fan(a, b, y, c, d, y2, color, opacity):
        # Both sides follow the same interpolation, so ordered spans never cross.
        handle = (y2 - y) * 0.50
        left = f"M{a:.2f} {y} C{a:.2f} {y + handle} {c:.2f} {y2 - handle} {c:.2f} {y2}"
        right = f"M{b:.2f} {y} C{b:.2f} {y + handle} {d:.2f} {y2 - handle} {d:.2f} {y2}"
        path(
            left + f"L{d:.2f} {y2} C{d:.2f} {y2 - handle} {b:.2f} {y + handle} {b:.2f} {y}Z",
            color,
            opacity=opacity,
        )
        for edge in [left, right]:
            path(edge, "none", color, 0.8, 0.42)

    def draw_pair(t, j, xp, base, height, maximum, columns, key, constant):
        q = t["panels"][j]
        idx = np.argsort(unpack(q["at"]))
        x = xp(unpack(q["at"])[idx])
        yy = unpack(q["open"]).reshape(q["n"], -1)[idx]
        ref, other = yy[:, columns[0]], yy[:, columns[1]]
        if max(ref.max(), other.max()) > maximum:
            raise ValueError(f"Increase limit for {t['id']} panel {j}")
        a = base - height * _axis_fraction(ref, maximum, constant)
        b = base - height * _axis_fraction(other, maximum, constant)

        # Draw both profiles at their native bin centres. Clip their contributions
        # to the difference by the opposing curve, retaining exact intersections.
        def area(values):
            return curve(x, values) + f"L{x[-1]:.2f} {base}H{x[0]:.2f}Z"

        out(f'<defs><clipPath id="{key}"><path d="{area(a)}"/></clipPath></defs>')
        path(area(a), blue)
        path(area(b), red)
        out(f'<g clip-path="url(#{key})">')
        path(area(b), "#ffffff")
        out("</g>")
        path(curve(x, a), "none", "#7a8995", 1.25)
        path(curve(x, b), "none", ink, 1.05)
        return x, np.minimum(a, b)

    def range_label(panel, ceiling, x, upper, top):
        # Keep the label on the left unless the other corner gives a tall
        # peak more room. Include the segments crossing both label edges.
        label = f"0–{ceiling:g}"
        pad = 8 + 7 * len(label)
        l, r = panel["x"], panel["x2"]
        left = upper[: np.searchsorted(x, l + pad) + 1].min()
        right = upper[max(0, np.searchsorted(x, r - pad) - 1) :].min()
        flip = left < top + 12 and right > left
        out('<g paint-order="stroke" stroke="#f1f4f6" stroke-width="2.5" stroke-linejoin="round">')
        text(r - 4 if flip else l + 4, top + 9, label, 11, muted, 400, "end" if flip else "start")
        out("</g>")

    def leftaxis(y, h, limit, start, constant=None, ticks=()):
        x = start - 7
        tick = muted
        line(x, y, x, y + h, tick, 1.15, 0.76)
        for value in (0, *ticks, limit):
            yp = y + h * (1 - _axis_fraction(value, limit, constant))
            line(x - 4, yp, x, yp, tick)
            text(x - 6, yp + 4, f"{value:g}", 13.5, tick, 700, "end")

    # Same normalized letter outlines as frontend/src/draw.ts.
    glyphs = {
        "A": "M0,1 L0.39,0 L0.61,0 L1,1 L0.78,1 L0.705,0.77 L0.295,0.77 L0.22,1 Z M0.355,0.59 L0.645,0.59 L0.5,0.17 Z",
        "C": "M0.94,0.26 A0.5,0.5 0 1,0 0.94,0.74 L0.76,0.65 A0.3,0.31 0 1,1 0.76,0.35 Z",
        "G": "M0.94,0.26 A0.5,0.5 0 1,0 0.94,0.74 L0.94,0.47 L0.52,0.47 L0.52,0.63 L0.76,0.63 L0.76,0.66 A0.3,0.31 0 1,1 0.76,0.35 Z",
        "T": "M0,0 L1,0 L1,0.17 L0.61,0.17 L0.61,1 L0.39,1 L0.39,0.17 L0,0.17 Z",
    }
    bases = {"A": "#218152", "T": "#bc353a", "G": "#b4700d", "C": "#2769ae"}
    letter_width = 11.2
    logo_height = 33
    logo_step = 39

    def logos(i, xmid, y):
        piece = m["pieces"][i]
        seq = piece["letters"].upper()
        cw = letter_width
        x0 = xmid - len(seq) * cw / 2
        bases_start = len(items)
        for k, base in enumerate(seq):
            text(x0 + (k + 0.5) * cw, y, base, 14, bases.get(base, muted), 700, "middle")
        wrap(bases_start, y, dna=i, bases=1)
        for row, logo in enumerate(m["logos"]):
            mark = len(items)
            for start, strand in logo["sites"][i]:
                mat = np.array(logo["chances"], dtype=float)
                if strand == -1:
                    mat = mat[::-1, ::-1]
                mat = np.clip(mat, 1e-6, 1)
                mat /= mat.sum(axis=1, keepdims=True)
                bits = 2 + (mat * np.log2(mat)).sum(axis=1)
                for k, probs in enumerate(mat):
                    idx = start + k
                    nx = x0 + cw * idx
                    ny = y + 10 + row * logo_step + logo_height
                    for j in np.argsort(probs, kind="stable"):
                        letter = "ACGT"[j]
                        ht = logo_height * max(0, bits[k]) / 2 * probs[j]
                        ny -= ht
                        match = letter == seq[idx]
                        opacity = 1 if match else faded

                        out(
                            f'<path d="{glyphs[letter]}" fill="{bases[letter]}" fill-opacity="{opacity}" fill-rule="evenodd" transform="matrix({cw - 0.65},0,0,{ht:.7f},{nx:.3f},{ny:.5f})"/>'
                        )

            if len(items) > mark:
                wrap(mark, y + 10 + row * logo_step, dna=i, track="logo" + str(row))

    def nice_tick(span):
        base = 10 ** math.floor(math.log10(span))
        return max(1, min(v * base for v in (1, 2, 5, 10) if v * base >= span))

    def spread(labels):
        """Separate adjacent centred labels while preserving their order."""
        ordered = sorted(labels)
        last = L - 10
        positions = {}
        for x, w, i in ordered:
            positions[i] = max(x, last + w / 2)
            last = positions[i] + w / 2
        last = R + 10
        for x, w, i in reversed(ordered):
            positions[i] = min(positions[i], last - w / 2)
            last = positions[i] - w / 2
        return positions

    def u(v):
        return L + (R - L) * (v - lo) / (hi - lo)

    text(10, 22, m["gene"], 20, ink, 700, italic=True)
    text(10, 42, m["chrom"] + "  ·  " + m["genome"], 13, muted)
    line(L, 25, R, 25, light)
    tick = nice_tick((hi - lo) * 100 / (R - L))
    for k in range(math.ceil(lo / tick) * tick, hi, tick):
        x = u(k)
        if x < L + 24 or x > R - 24:
            continue
        lab = (f"{k / 1000:+g} kb" if tick >= 1000 else f"{k:+} bp").replace("-", "−")
        text(
            x,
            16,
            lab if k else m["gene"] + " TSS",
            14,
            muted if k else theme["tss"],
            400 if k else 700,
            "middle",
        )
        line(x, 21, x, 28, ink if k == 0 else muted)
    genes = [g for g in m["genes"] if g["a"] < hi and g["b"] > lo]
    layout["genes"] = [g["name"] for g in genes]
    layout["focus"] = m["gene"]
    last_row = 0
    for g, row, centre, label in _gene_rows(genes, u, lo, hi):
        mark = len(items)
        last_row = max(last_row, row)
        y = 42 + 37 * row
        gene(g, u, lo, hi, y)
        text(
            centre,
            y + 20,
            label,
            15,
            ink if g["name"] in layout["pinned"] else muted,
            700 if g["name"] in layout["pinned"] else 400,
            "middle",
            True,
        )
        wrap(mark, y, gene=genes.index(g), lane=row)
    layout["overviewLanes"] = last_row + 1
    link_y = 148 + 37 * last_row
    if links:
        mark = len(items)
        for k, label in enumerate(links["labels"]):
            text(10, link_y - 48 + k * 19, label, 13 if k else 15, muted if k else ink, 400 if k else 700)
        origin = u(0)
        text(origin - 15, link_y - 8, m["gene"], 14, trackColor, 700, "end", True)
        ordered = sorted(links["data"], key=lambda l: abs(l["a"] + l["b"]))
        for i, link in enumerate(ordered):
            if not lo <= link["a"] < link["b"] <= hi or not lo <= 0 < hi:
                raise ValueError("Links and TSS must be inside the context")
            left, right = u(link["a"]), u(link["b"])
            centre = (left + right) / 2
            h = 46 + 80 * i / max(1, len(ordered) - 1)
            arc = len(items)
            path(
                f"M{origin} {link_y} Q{(centre + origin) / 2} {link_y - h} {centre} {link_y}",
                "none",
                trackColor,
                2,
            )
            rect(left, link_y - 4, right - left, 8, trackColor)
            side = 1 if centre >= origin else -1
            text(
                centre + side * 9,
                link_y - 5,
                link["label"],
                14,
                trackColor,
                700,
                "start" if side == 1 else "end",
            )
            for element_id, q in enumerate(details):
                if link["a"] <= q["lo"] and q["hi"] <= link["b"]:
                    size = 10 * len(link["label"]) + 16
                    wrap(arc, element=element_id)
                    hit(centre + side * (size / 2 - 5), link_y - 8, size, 32, q)
                    break
        wrap(mark, link_y, track="links")
        band("links", "ATAC–RNA links", link_y - 75, 90)
    bar = link_y + (51 if links else -39)
    top = bar + 77
    layout["rows"].append([20, bar])
    maps = []
    pos = L
    caps = []
    for j, (a, b) in enumerate(spans):
        if j and j in blocks:
            pos += axis_space

        def xp(v, p=pos, a=a):
            return p + (v - a) * step

        maps.append(xp)
        layout["peaks"].append({"a": int(a), "b": int(b), "x": pos, "x2": xp(b)})
        left, right = u(a), u(b)
        accent = color(j)
        mark = len(items)
        rect(left, bar - 8, max(2, right - left), 8, accent)
        wrap(mark, bar, cap=j)
        mark = len(items)
        fan(left, right, bar, pos, xp(b), top, accent, 0.17)
        wrap(mark, bar, fan="panel", index=j)
        mark = len(items)
        line(pos, top, xp(b), top, accent, 1.5, 0.85)
        wrap(mark, top, panel=j)
        pos = xp(b) + gap
        members = [q for q in details if q["panel"] == j]
        if members:
            cap = members[0]["id"] + ("–" + members[-1]["id"] if len(members) > 1 else "")
            caps.append((j, cap, members))
    labels = spread(
        [
            (u(0) - 39 if a <= 0 < b else u((a + b) / 2), max(38, len(cap) * 10 + 12), j)
            for j, cap, _ in caps
            for a, b in [spans[j]]
        ]
    )
    for j, cap, members in caps:
        a, b = spans[j]
        mark = len(items)
        xc = labels[j]
        line(u((a + b) / 2), bar - 8, xc, bar - 16, color(j), 1.15)
        text(xc, bar - 19, cap, 15, color(j), 700, "middle")
        wrap(mark, bar, cap=j)
        if len(members) == 1:
            hit(xc, bar - 24, 30, 26, members[0])
    mark = len(items)
    text(10, top + 21, "Element", 14, ink, 700)
    text(10, top + 39, "From TSS", 14, muted)
    wrap(mark, top)
    mark = len(items)
    scale = nice_tick(30 / step)
    line(11, top + 61, 11 + step * scale, top + 61, ink, 2)
    for x in (11, 11 + step * scale):
        line(x, top + 57, x, top + 65, ink)
    text(20 + step * scale, top + 65, f"{scale:g} bp", 12, muted)
    wrap(mark, top, scale=scale)
    gene_bottom = top + 64
    for j, (a, b) in enumerate(spans):
        xp = maps[j]
        for g, row, centre, label in _gene_rows(genes, xp, a, b, detail=True):
            mark = len(items)
            y = top + 64 + row * 39
            gene_bottom = max(gene_bottom, y)
            gene(g, xp, a, b, y)
            tss = g["a"] if g["forward"] else g["b"]
            if a <= tss < b:
                x = xp(tss)
                sign = 1 if g["forward"] else -1
                line(x, y - 11, x, y + 4, ink, 1.5)
                path(f"M{x} {y - 11}h{sign * 10}l{-4 * sign} -3m{4 * sign} 3l{-4 * sign} 3", "none", ink, 1.4)
                if label:
                    text(centre, y + 17, label, 13, ink, 700, "middle", True)
                    gene_bottom = max(gene_bottom, y + 17)
            wrap(mark, y, gene=genes.index(g), lane=row, panel=j)
    layout["geneBottom"] = gene_bottom
    centers = []
    for q in details:
        j = q["panel"]
        reg = q["reg"]
        x1, x2 = maps[j](reg["a"]), maps[j](reg["b"])
        x = (x1 + x2) / 2
        centers.append(x)
        mark = len(items)
        text(x, top + 19, q["id"], 17, color(j), 700, "middle")
        text(x, top + 36, reg["label"], 13.5, ink, 400, "middle")
        rect(x1, top + 41, x2 - x1, 4, color(j))
        wrap(mark, top, panel=j, element=len(centers) - 1)
        hit(x, top + 20, 50, 37, q)

    def legend(y, labels, stroke=False):
        for x, label, col in zip((10, 74), labels, (blue, red)):
            if stroke:
                line(x, y + 5, x + 11, y + 5, col, 2)
            else:
                rect(x, y, 10, 10, col)
            text(x + 15, y + 10, label, 12.5 if stroke else 13.5, col, 700)

    y = gene_bottom + 21
    by_id = {t["id"]: t for t in m["tracks"]}
    for k, row in enumerate(comparisons):
        t = by_id[row["track"]]
        groups = [g["id"] for g in t["groups"]]
        first, second = row["groups"]
        columns = (groups.index(first), groups.index(second))
        changes = row.get("changes")
        choices = list(row.get("scales", {}).values()) or [row]
        h = 80 if row.get("scales") or row.get("symlog") else (69 if changes else 54)
        mark = len(items)
        text(10, y + 7, row["title"], 14 if len(row["title"]) < 16 else 13.5, ink, 700)
        if row.get("subtitle"):
            text(10, y + 26, row["subtitle"], 13, muted)
        legend(y + (38 if row.get("subtitle") else 21), row["labels"])
        if row.get("unit"):
            text(10, y + (66 if row.get("subtitle") else 51), row["unit"], 12, muted)
        for mode, settings in enumerate(choices):
            start = len(items)
            constant = settings.get("symlog")
            ticks = settings.get("ticks", ())
            local = settings.get("local", False)
            if constant:
                text(10, y + (80 if row.get("subtitle") else 66), "symlog", 12, muted)
            corners = []
            for j, r in enumerate(layout["peaks"]):
                if local:
                    limit = settings["limits"][j]
                elif j in blocks:
                    limit = settings["limits"][blocks.index(j)]
                    axes = len(items)
                    leftaxis(y, h, limit, r["x"], constant, ticks)
                    wrap(axes, axis=j)
                panel_start = len(items)
                rect(r["x"], y - 3, r["x2"] - r["x"], h + 3, "#f1f4f6")
                for tick in ticks:
                    ty = y + h - h * _axis_fraction(tick, limit, constant)
                    line(r["x"], ty, r["x2"], ty, "#d1dce3", 0.8)
                x, upper = draw_pair(
                    t, j, maps[j], y + h, h, limit, columns, f"track{k}panel{j}mode{mode}", constant
                )
                if local:
                    corners.append((j, r, limit, x, upper))
                line(r["x"], y + h, r["x2"], y + h, "#8b9aa4", 0.8)
                wrap(panel_start, panel=j)
            for i, q in enumerate(details):
                elem = len(items)
                j = q["panel"]
                reg = q["reg"]
                x1, x2 = maps[j](reg["a"]), maps[j](reg["b"])
                begin = y - 3
                rect(x1, begin, x2 - x1, y + h - begin, color(j), 0.075)
                for edge in (x1, x2):
                    line(edge, begin, edge, y + h, color(j), 0.85, 0.42)
                wrap(elem, panel=j, element=i)
            for j, r, limit, x, upper in corners:
                label_start = len(items)
                range_label(r, limit, x, upper, y)
                wrap(label_start, panel=j)
            if len(choices) > 1:
                anchor = f'<g data-comparison="{k}" data-variant="0">'
                wrap(start, comparison=k, variant=mode)
                if mode:
                    # Alternatives are HTML-only. Keep the SVG and its labels unique.
                    extra = "".join(items[start:]).replace(">", ' style="display:none">', 1)
                    alternatives[anchor] = alternatives.get(anchor, "") + extra
                    del items[start:]
        if changes:
            for i, (x, q) in enumerate(zip(centers, details)):
                elem = len(items)
                value = changes[q["id"]]
                text(
                    x,
                    y + h + 17,
                    f"{value:+g}%".replace("-", "−") if value else "0%",
                    16,
                    red if value > 0 else blue if value < 0 else muted,
                    700,
                    "middle",
                )
                wrap(elem, panel=q["panel"], element=i)
        key = "track" + str(k)
        wrap(mark, y, track=key)
        spacing = h + (33 if changes else 17)
        band(key, row["title"], y, spacing)
        y += spacing

    def score_bar(x, y, w, val, unit):
        if val is not None:
            rect(x, y - max(0, val) * unit, w, abs(val) * unit, "#188275" if val >= 0 else "#bd8441")

    if conservation:
        mark = len(items)
        band("conservation", conservation["name"] + " · windows", y, 60)
        y += 20
        size = conservation["bin"]
        text(10, y - 6, conservation["name"] + "  ·  " + conservation["label"], 14, ink, 700)
        text(10, y + 12, f"{size} bp mean", 13, muted)
        for j, ((a, b), xp) in enumerate(zip(spans, maps)):
            panel_start = len(items)
            for l in range(int(a), int(b), size):
                r = min(int(b), l + size)
                values = [v for v in layout["phy"][l - lo : r - lo] if v is not None]
                if values:
                    score_bar(xp(l), y, xp(r) - xp(l), np.mean(values), 8)
            line(xp(a), y, xp(b), y, muted, 0.65)
            wrap(panel_start, panel=j)
        for offset, lab in [(-16, "+2"), (16, "−2")]:
            text(L - 8, y + offset + 4, lab, 11.5, muted, 400, "end")
        wrap(mark, y, track="conservation")
        y += 40
    site_top = y
    for k, row in enumerate(m["sites"]):
        mark = len(items)
        text(10, y + 5, row["name"], 14, muted)
        for j, r in enumerate(layout["peaks"]):
            panel_start = len(items)
            line(r["x"], y, r["x2"], y, "#d7e0e5")
            for l, h, score in row["panels"][j]:
                x = maps[j]((l + h) / 2)
                line(x, y - 5, x, y + 5, ink, 2.4, 0.48 + 0.52 * score)
            wrap(panel_start, panel=j)
        key = "site" + str(k)
        wrap(mark, y, track=key)
        band(key, row["name"] + " · sites", y, 16)
        y += 16
    bottom = y + 11
    layout["rows"].append([top, bottom])
    if lo <= 0 < hi:
        mark = len(items)
        x = u(0)
        d = f"M{x:.2f} 22 V{bar}"
        for j, (a, b) in enumerate(spans):
            if a <= 0 < b:
                xx = maps[j](0)
                mid = (bar + top) / 2
                d += f" C{x:.2f} {mid} {xx:.2f} {mid} {xx:.2f} {top} V{bottom - 4}"
                out(f'<circle cx="{xx:.2f}" cy="{top + 64}" r="2.7" fill="{theme["tss"]}"/>')
        for c, sw, alpha in [("#fff", 3.3, 0.72), (theme["tss"], 1.65, 1)]:
            out(
                f'<path d="{d}" fill="none" stroke="{c}" stroke-opacity="{alpha}" stroke-width="{sw}" stroke-dasharray="5 4"/>'
            )
        out(f'<circle cx="{x:.2f}" cy="42" r="2.7" fill="{theme["tss"]}"/>')
        wrap(mark, tss=1)
    n = len(details)
    if profiles:
        ft = bottom + 41
        fb = ft + 28 + 59 * len(profiles["rows"])
        layout["rows"].append([ft, fb])
        fw = (R - L - 14 * (n - 1)) / n
        mark = len(items)
        text(10, ft + 21, profiles["title"], 14, ink, 700)
        wrap(mark, ft, track="profiles")
        for k, label in enumerate(profiles["rows"]):
            mark = len(items)
            y = ft + 36 + 59 * k
            text(10, y + 11, label, 14, ink, 700)
            legend(y + 23, profiles["labels"], True)
            leftaxis(y, 45, profiles["limit"], L)
            key = "cuts" + str(k)
            wrap(mark, y, track=key)
            band(key, profiles["title"] + " · " + label, y, 59)
    else:
        fb = bottom
    dna_top = fb + 44
    baseline = dna_top + 78 + logo_step * len(m["logos"])
    start = 113
    letters = sum(len(q["dna"]) for q in details)
    letter_width = min(letter_width, (R - start - 18 * (n - 1)) / letters)
    if letter_width < 8:
        raise ValueError("Increase width to fit sequence letters")
    spacer = (R - start - letters * letter_width) / max(1, n - 1)
    if n == 1:
        start += spacer / 2
    for i, q in enumerate(details):
        sw = letter_width * len(q["dna"])
        x = start + sw / 2
        xp = maps[q["panel"]]
        accent = color(q["panel"])
        left, right = xp(q["a"]), xp(q["b"])
        mark = len(items)
        rect(left, bottom - 4, right - left, 3, accent)
        if m["sites"]:
            line((left + right) / 2, site_top - 7, (left + right) / 2, bottom - 3, accent, 1, 0.46)
        wrap(mark, bottom, panel=q["panel"], element=i, source=1)
        if profiles:
            fl = L + i * (fw + 14)
            fr = fl + fw
            q.update(x=fl, x2=fr)
            mark = len(items)
            fan(left, right, bottom, fl, fr, ft, accent, 0.15)
            wrap(mark, bottom, fan="cuts", index=i)
            mark = len(items)
            text((fl + fr) / 2, ft + 20, q["id"], 13, accent, 700, "middle")
            wrap(mark, ft, cuts=i, track="profiles")
            hit((fl + fr) / 2, ft + 14, 48, 26, q)
            scale = fw / (q["b"] - q["a"])
            left = fl + (q["lo"] - q["a"]) * scale
            right = fl + (q["hi"] - q["a"]) * scale
            xx = fl + (np.arange(q["b"] - q["a"]) + 0.5) * scale
            for k in range(len(profiles["rows"])):
                mark = len(items)
                y = ft + 36 + 59 * k
                rect(fl, y, fw, 45, "#f1f4f6")
                rect(left, y, right - left, 45, accent, 0.16)
                for t, col in enumerate((blue, red)):
                    p = np.array(q["profile"][2 * k + t])
                    path(curve(xx, y + 45 - 44 * p / profiles["limit"]), "none", col, 1.35, 0.93)
                line(fl, y + 45, fr, y + 45, muted, 0.65)
                wrap(mark, y, cuts=i, track="cuts" + str(k))
            mark = len(items)
            rect(left, fb - 3, right - left, 3, accent)
            wrap(mark, fb, cuts=i, track="profiles")
        mark = len(items)
        fan(left, right, fb, start, start + sw, dna_top, accent, 0.15)
        wrap(mark, fb, fan="dna", index=i)
        mark = len(items)
        q.update(dx=start, dx2=start + sw)
        text(x, dna_top + 18, q["id"], 15, accent, 700, "middle")
        hit(x, dna_top + 12, 48, 22, q)
        wrap(mark, dna_top, dna=i)
        logos(i, x, dna_top + 39)
        if conservation:
            mark = len(items)
            for col, val in enumerate(layout["phy"][q["lo"] - lo : q["hi"] - lo]):
                score_bar(start + letter_width * col + 0.5, baseline, letter_width - 1, val, 10)
            line(start, baseline, start + sw, baseline, muted, 0.85)
            wrap(mark, baseline, dna=i, track="scores")
        start += sw + spacer
    if conservation:
        mark = len(items)
        text(10, baseline - 3, conservation["name"], 14, ink, 700)
        text(10, baseline + 16, conservation["label"], 13, muted)
        for dy, lab in [(-20, "+2"), (20, "−2")]:
            text(104, baseline + dy + 4, lab, 12, muted, 400, "end")
        wrap(mark, baseline, track="scores")
        band("scores", conservation["name"] + " · bases", baseline - 30, 64)
    mark = len(items)
    text(10, dna_top + 18, "Element", 14, muted)
    wrap(mark, dna_top)
    mark = len(items)
    text(10, dna_top + 39, "Sequence", 15, ink, 700)
    wrap(mark, dna_top + 39, bases=1)
    for k, row in enumerate(m["logos"]):
        mark = len(items)
        text(10, dna_top + 72 + k * logo_step, row["name"], 15, muted)
        key = "logo" + str(k)
        wrap(mark, dna_top + 49 + k * logo_step, track=key)
        band(key, row["name"] + " · PWM", dna_top + 49 + k * logo_step, logo_step)
    H = baseline + (56 if conservation else -8)
    layout["rows"].append([dna_top, H - 14])
    layout.update(width=W, height=H, left=L, right=R, mask=[dna_top + 29, logo_step * len(m["logos"]) + 34])
    body = "".join(items).replace('font-weight="700"', 'font-weight="bold"')
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Patinir Sans,DejaVu Sans,sans-serif">'
        + _letters(body)
        + f'<rect width="{W}" height="{H}" fill="white"/>'
        + body
        + "</svg>"
    )
