"""The viewer's server: its page and the answers the page asks for.

``create_app(project)`` is the whole thing for one project (``patinir serve``).
``create_router(project_of)`` is the same for a host: ``project_of`` is a FastAPI dependency of
the host's that gives the project a request is about, after the host's own check of who asks.
The page finds its files and its answers beside its own address, so a host may mount the router
under any path (``/datasets/{id}/viewer``) as long as the page's address ends in a slash.
"""

from __future__ import annotations

import base64
import threading
from collections import OrderedDict
from collections.abc import Callable
from importlib import resources

import numpy as np
from fastapi import APIRouter, Depends, FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, JSONResponse, Response

from .project import Project

#: the longest stretch one request may ask motif sites and sequence for
MOTIF_SPAN = 1_000_000
SEQUENCE_SPAN = 20_000
GENE_SPAN = 12_000_000
MEDIA = {".js": "text/javascript", ".css": "text/css", ".html": "text/html", ".svg": "image/svg+xml",
         ".woff2": "font/woff2", ".map": "application/json"}


class _Sites:
    """Motif sites already found, by stretch and motif: looking around one locus asks again and
    again for the same ones."""

    def __init__(self, size: int = 512):
        self.kept: OrderedDict = OrderedDict()
        self.size, self.lock = size, threading.Lock()

    def get(self, key, make):
        with self.lock:
            if key in self.kept:
                self.kept.move_to_end(key)
                return self.kept[key]
        value = make()
        with self.lock:
            self.kept[key] = value
            while len(self.kept) > self.size:
                self.kept.popitem(last=False)
        return value


_SITES = _Sites()


def web_dir():
    """The folder of the built page (``index.html`` and ``assets/``)."""
    return resources.files("patinir") / "web"


def describe(project: Project) -> dict:
    """What the page needs to know of a project before it shows anything."""
    genome = project.genome
    tracks = []
    for t in project.tracks:
        about = {"id": t.id, "kind": t.kind, "label": t.label}
        if t.store is not None:
            s = t.store
            about.update(groups=s.groups, step=s.step, window=list(s.window), unit=s.unit, windows=len(s),
                         reference=t.reference or s.groups[0]["id"], source=s.about.get("source", {}),
                         chromosomes=s.chromosomes, axis=s.axis, draw=t.draw, full_at=t.full_at,
                         high=s.about.get("high"))
        elif t.boxes is not None:
            about.update(kind="boxes", count=len(t.boxes), draw=t.draw)
        tracks.append(about)
    start = dict(project.start)
    if "gene" not in start:  # a first gene to open on: the first one a track has
        first = next((t.store for t in project.tracks if t.store is not None and len(t.store)), None)
        if first is not None:
            start["gene"] = first.region(0)["symbol"]
    return {
        "title": project.title,
        "genome": {"name": genome.name, "genes": genome.genes is not None, "sequence": genome.sequence is not None},
        "tracks": tracks,
        "motifs": [{"id": m.id, "name": m.name, "width": m.width} for m in genome.motifs],
        "start": start,
        "per_base": [{"title": b.title, "chrom": b.chrom, "start": b.start, "end": b.end, "tracks": b.names}
                     for b in project.per_base],
        "annotations": project.annotations,
    }


def search(project: Project, text: str, limit: int = 20) -> list[dict]:
    """Genes by the start of their name: first those a track has a window for."""
    found: dict[str, dict] = {}
    for t in project.tracks:
        if t.store is None:
            continue
        for i in t.store.search(text, limit):
            r = t.store.region(i)
            found.setdefault(r["id"], {"id": r["id"], "name": r["symbol"], "chrom": r["chrom"], "tracks": []})["tracks"].append(t.id)
    if project.genome.genes is not None and len(found) < limit:
        for g in project.genome.genes.search(text, limit):
            chrom = g["chrom"] if g["chrom"].startswith("chr") or len(g["chrom"]) > 2 else "chr" + g["chrom"]
            found.setdefault(g["id"], {"id": g["id"], "name": g["name"], "chrom": chrom, "tracks": []})
    text = text.lower()
    return sorted(found.values(), key=lambda g: (not g["tracks"], not g["name"].lower().startswith(text), g["name"].lower()))[:limit]


def locus(project: Project, gene: str) -> dict:
    """Where a gene is and which tracks have a window for it. A gene has one zero point: its
    start in the genome's genes (the canonical transcript's), whatever start each track's model
    took, so the same number of bases from the start is the same place in every view. The
    locus is the first track's window, counted from that start; without the genome's genes the
    first track's own start is the zero point."""
    with_window = []
    for t in project.tracks:
        if t.store is None:
            continue
        i = t.store.index(gene)
        if i is not None:
            with_window.append({"track": t.id, **t.store.region(i), "window": list(t.store.window)})
    known = project.genome.genes.gene(gene) if project.genome.genes is not None else None
    if with_window:
        first = with_window[0]
        tss, window = int(first["tss"]), list(first["window"])
        same = known is not None and known["strand"] == first["strand"] and (
            str(known["chrom"]).removeprefix("chr") == str(first["chrom"]).removeprefix("chr"))
        if same and int(known["tss"]) != tss:
            shift = (tss - int(known["tss"])) * int(first["strand"])
            tss, window = int(known["tss"]), [window[0] + shift, window[1] + shift]
        return {"gene": {"id": first["id"], "name": first["symbol"]}, "chrom": first["chrom"], "tss": tss,
                "strand": first["strand"], "window": window, "tracks": with_window}
    if known is None:
        raise HTTPException(404, f"No gene {gene!r} here")
    return {"gene": {"id": known["gene_id"], "name": known["name"]}, "chrom": known["chrom"], "tss": known["tss"],
            "strand": known["strand"], "window": [-100_000, 100_000], "tracks": []}


def _stretches(name: str, text: str) -> list:
    out: list = []
    for part in [p for p in text.split(";") if p.strip()]:
        if ":" in part:  # the genome's own positions (chr6:17991186-17992335): the model counts them
            out.append(part.strip())
            continue
        try:
            a, b = (float(x) for x in part.split(","))
        except ValueError:
            raise HTTPException(422, f"{name} is from,to in bases from the gene's start (several with ; between)") from None
        if b > a:
            out.append((a, b))
    return out


def _named(project: Project, name: str, text: str, together: bool = False):
    """Tracks by their id or their place (1 is the first): ``all``, or ``1,3``; with ``together``
    ``1+2`` is two tracks in one row."""
    ids = [t.id for t in project.tracks]
    if text.strip() == "all":
        return True
    rows = []
    for part in [p for p in text.split(",") if p.strip()]:
        row = []
        # in an address a + arrives as a space: both put tracks in one row
        for one in part.replace("+", " ").split() if together else [part]:
            one = one.strip()
            if one in ids:
                row.append(one)
            elif one.isdigit() and 1 <= int(one) <= len(ids):
                row.append(ids[int(one) - 1])
            else:
                raise HTTPException(422, f"{name}: no track {one!r} (an id, or its place: 1 is the first of {len(ids)})")
        rows.append(row if len(row) > 1 else row[0])
    return rows


def _per_track(project: Project, text: str, number: bool = False) -> dict | None:
    """``value`` for every track, or ``track:value;track:value``."""
    if not text.strip():
        return None
    out = {}
    for part in text.split(";"):
        track, colon, value = part.rpartition(":")
        for t in project.tracks:
            if not colon or t.id == track:
                out[t.id] = float(value) if number else value
    return out


def _said(project: Project, *, view: str = "", context: str = "", dna: str = "", overview: str = "", show: str = "",
          effect: bool = False, logos: str = "", ref: str = "", draw: str = "", scale: str = "", named: str = "",
          motifs: str = "", open: bool = False) -> dict:
    """What an address says of a figure (``view=a,b;c,d&context=…&overview=1+2,3&…``), as ``model`` and
    ``picture.draw`` take it; tracks are named by their id or their place."""
    views = _stretches("view", view)
    wide = _stretches("context", context)
    return {
        "view": views[:6] or None, "context": wide[0] if wide else None, "dna": _stretches("dna", dna)[:6] or None,
        "overview": _named(project, "overview", overview, together=True) if overview.strip() else None,
        "show": (None if (found := _named(project, "show", show)) is True else found) if show.strip() else None,
        "effect": effect, "logos": [m.strip() for m in logos.split(",") if m.strip()][:6] or None,
        "ref": _per_track(project, ref), "draw": _per_track(project, draw), "full": _per_track(project, scale, number=True),
        "figure": named or None, "motifs": [m.strip() for m in motifs.split(",") if m.strip()][:12] or None,
        "open": open}


def draw_figure(project: Project, gene: str, *, width: int = 1000, density: int = 2, **said) -> dict:
    """A place as the picture draws it, with where things are in it (``picture.draw``)."""
    try:
        from .picture import draw as draw_picture
    except ImportError:
        raise HTTPException(501, "a figure needs Pillow: pip install 'patinir[picture]'") from None
    try:
        how = {k: v for k, v in _said(project, **said).items() if k not in ("motifs", "open")}
        png, layout = draw_picture(project, gene, **how, width=max(480, min(1600, width)),
                                   scale=2 if density >= 2 else 1, fast=True)
    except ValueError as e:
        raise HTTPException(422, str(e)) from None
    return {"png": base64.b64encode(png).decode(), "layout": layout}


def figure_model(project: Project, gene: str, *, bins: int = 1000, pad: float = 0.5, **said) -> dict:
    """What the page draws a place from (``model.model``): asked again when the place changes."""
    from .model import model

    try:
        return model(project, gene, **_said(project, **said), bins=max(200, min(6000, bins)), pad=max(0.0, min(2.0, pad)))
    except ValueError as e:
        raise HTTPException(422, str(e)) from None


def values_at(project: Project, gene: str, at: float) -> list[dict]:
    """What each track holds at a place (``at``: bases from the gene's start, in its direction):
    its groups' values at the model's position nearest to it, for whoever points at a picture."""
    where = locus(project, gene)
    place = round(int(where["tss"]) + int(where["strand"]) * at)
    out = []
    for t in project.tracks:
        if t.store is None:
            continue
        reach = max(3 * int(t.store.step), 30)
        positions, values = t.store.exact(where["chrom"], max(0, place - reach), place + reach + 1)
        if not len(positions):
            continue
        nearest = int(np.argmin(np.abs(positions.astype(np.int64) - place)))
        out.append({"track": t.id, "position": int(positions[nearest]),
                    "values": [round(float(v), 4) for v in values[nearest]]})
    return out


def window(project: Project, track: str, gene: str) -> dict:
    """A track's values around a gene: groups x positions, little-endian float32 as base64."""
    t = project.track(track)
    if t is None or t.store is None:
        raise HTTPException(404, f"No track {track!r}")
    i = t.store.index(gene)
    if i is None:
        raise HTTPException(404, f"{t.label} has no window for {gene!r}")
    values = np.ascontiguousarray(t.store.values(i), dtype="<f4")
    return {"region": t.store.region(i), "shape": list(values.shape),
            "values": base64.b64encode(values.tobytes()).decode()}


def _b64(array: np.ndarray, dtype: str) -> str:
    return base64.b64encode(np.ascontiguousarray(array, dtype=dtype).tobytes()).decode()


def along(project: Project, track: str, chrom: str, start: int, end: int, bins: int) -> dict:
    """A track's landscape in a stretch of a chromosome, for a drawing ``bins`` columns wide
    (``AccessibilityStore.along``): positions as int32, values as float32 (positions x
    groups), both little-endian base64."""
    t = project.track(track)
    if t is None or t.store is None:
        raise HTTPException(404, f"No track {track!r}")
    got = t.store.along(chrom, max(0, start), end, max(100, min(bins, 40000)))
    out = {"level": got["level"], "chrom": chrom, "start": start, "end": end, "groups": len(t.store.groups)}
    for name in ("open", "change"):
        out[f"{name}_at"] = None if got[f"{name}_at"] is None else _b64(got[f"{name}_at"], "<i4")
        out[name] = None if got[name] is None else _b64(got[name], "<f4")
    return out


def changes(project: Project, track: str, group: str, reference: str, fold: float, limit: int) -> list[dict]:
    """The stretches where a group differs most from another, genome-wide, largest first."""
    t = project.track(track)
    if t is None or t.store is None:
        raise HTTPException(404, f"No track {track!r}")
    ids = [g["id"] for g in t.store.groups]
    if group not in ids or (reference != "mean" and reference not in ids):
        raise HTTPException(400, f"{t.label} has the groups {', '.join(ids)}")
    key = ("changes", str(t.store.path), group, reference, round(fold, 3), limit)
    return _SITES.get(key, lambda: t.store.changes(group, reference, fold=fold, limit=limit))


def _per_base(project: Project, chrom: str, start: int, end: int):
    from .twobit import alias

    return next((b for b in project.per_base if alias(chrom, {b.chrom}) == b.chrom and b.end > start and b.start < end), None)


def bases(project: Project, chrom: str, start: int, end: int) -> dict:
    """The values per base of a short piece: a row a track, float32 as base64, and what a tall
    letter stands for (``strongest``)."""
    if end - start > 2000:
        raise HTTPException(400, "Values per base: at most 2,000 bp at a time")
    b = _per_base(project, chrom, start, end)
    if b is None:
        return {"title": "", "strongest": 1.0, "largest": 1.0, "tracks": []}
    values = b.piece(start, end)
    return {"title": b.title, "strongest": b.strongest, "largest": float(np.abs(b.values).max()) or 1.0,
            "tracks": [{"label": name, "values": _b64(values[:, i], "<f4")} for i, name in enumerate(b.names)]}


def bases_overview(project: Project, chrom: str, start: int, end: int, bins: int) -> dict:
    """Where the bases that count are, for a drawing ``bins`` wide: per bin the largest value of
    the first track, 0 to 255 of ``strongest``."""
    b = _per_base(project, chrom, start, end)
    bins = max(10, min(bins, 8000))
    if b is None:
        return {"bins": 0, "values": ""}
    values = np.abs(b.piece(start, end)[:, 0])
    edges = np.linspace(0, len(values), bins + 1).astype(int)
    most = np.maximum.reduceat(values, np.minimum(edges[:-1], len(values) - 1)) if len(values) else np.zeros(bins)
    return {"bins": bins, "values": _b64(np.clip(most / b.strongest * 255, 0, 255), "u1")}


def sites(project: Project, chrom: str, start: int, end: int, ids: list[str], p: float = 1e-4, keep: bool = True) -> dict:
    """Motif sites in a stretch, per motif: starts (genome positions), strands and scores (bits)."""
    from .motifs import scan

    genome = project.genome
    if genome.sequence is None:
        raise HTTPException(404, "This genome has no sequence here, so no motif sites")
    if end - start > MOTIF_SPAN:
        raise HTTPException(400, f"At most {MOTIF_SPAN:,} bp at a time")
    codes = None
    out = {}
    for ident in ids:
        motif = genome.motif(ident)
        if motif is None:
            continue

        def make(motif=motif):
            nonlocal codes
            if codes is None:
                codes = genome.sequence.codes(chrom, start, end)
            at, strands, scores = scan(codes, motif, p=p, background=genome.background)
            return {"name": motif.name, "width": motif.width, "starts": (at + start).tolist(),
                    "strands": strands.tolist(), "scores": np.round(scores, 2).tolist()}

        out[motif.id] = _SITES.get((str(genome.sequence.path), chrom, start, end, motif.id, p), make) if keep else make()
    return out


def create_router(project_of: Callable[..., Project], *, frame_ancestors: str | None = None) -> APIRouter:
    """The viewer for a host to mount. ``frame_ancestors``: who may show the page in a frame
    (the value of that word in the page's content-security-policy, ``'self' https://lab.org``)."""
    router = APIRouter()
    policy = ("default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; "
              "frame-ancestors " + (frame_ancestors or "'self'"))
    headers = {"content-security-policy": policy, "x-content-type-options": "nosniff"}
    ProjectDep = Depends(project_of)

    @router.get("/", include_in_schema=False)
    def page(project: Project = ProjectDep) -> Response:
        index = web_dir() / "index.html"
        if not index.is_file():
            return JSONResponse({"detail": "patinir's page is not built here (npm run build in frontend/)"}, 503)
        return Response(index.read_bytes(), media_type="text/html", headers={**headers, "cache-control": "no-cache"})

    @router.get("/assets/{name}", include_in_schema=False)
    def asset(name: str, project: Project = ProjectDep) -> Response:
        file = web_dir() / "assets" / name
        if "/" in name or name.startswith(".") or not file.is_file():
            raise HTTPException(404)
        media = MEDIA.get("." + name.rsplit(".", 1)[-1], "application/octet-stream")
        return FileResponse(str(file), media_type=media, headers={**headers, "cache-control": "public, max-age=31536000, immutable"})

    @router.get("/api/project")
    def get_project(project: Project = ProjectDep) -> dict:
        return describe(project)

    @router.get("/api/picture")
    def get_picture(gene: str, view: str = "", context: str = "", dna: str = "", overview: str = "", show: str = "",
                    effect: bool = False, logos: str = "", ref: str = "", draw: str = "", scale: str = "",
                    width: int = 1000, density: int = 2, figure: str = "", project: Project = ProjectDep) -> dict:
        # ``figure``: a figure the view keeps under that name; what is given beside it is taken instead
        return draw_figure(project, gene, view=view, context=context, dna=dna, overview=overview, show=show,
                           effect=effect, logos=logos, ref=ref, draw=draw, scale=scale, width=width, density=density,
                           named=figure)

    @router.get("/api/model")
    def get_model(gene: str, view: str = "", context: str = "", dna: str = "", overview: str = "", show: str = "",
                  effect: bool = False, logos: str = "", ref: str = "", draw: str = "", scale: str = "",
                  bins: int = 1000, pad: float = 0.5, figure: str = "", motifs: str = "", open: bool = False,
                  project: Project = ProjectDep) -> dict:
        return figure_model(project, gene, view=view, context=context, dna=dna, overview=overview, show=show,
                            effect=effect, logos=logos, ref=ref, draw=draw, scale=scale, named=figure, bins=bins, pad=pad,
                            motifs=motifs, open=open)

    @router.get("/api/at")
    def get_at(gene: str, at: float, project: Project = ProjectDep) -> list[dict]:
        return values_at(project, gene, at)

    @router.get("/api/search")
    def get_search(q: str = Query(""), project: Project = ProjectDep) -> list[dict]:
        return search(project, q)

    @router.get("/api/locus")
    def get_locus(gene: str, project: Project = ProjectDep) -> dict:
        return locus(project, gene)

    @router.get("/api/tracks/{track}/window")
    def get_window(track: str, gene: str, project: Project = ProjectDep) -> dict:
        return window(project, track, gene)

    @router.get("/api/tracks/{track}/along")
    def get_along(track: str, chrom: str, start: int, end: int, bins: int = 2000,
                  project: Project = ProjectDep) -> dict:
        return along(project, track, chrom, start, end, bins)

    @router.get("/api/tracks/{track}/changes")
    def get_changes(track: str, group: str, reference: str = "mean", fold: float = 1.5, limit: int = 100,
                    project: Project = ProjectDep) -> list[dict]:
        return changes(project, track, group, reference, max(1.05, fold), max(1, min(limit, 1000)))

    @router.get("/api/tracks/{track}/boxes")
    def get_boxes(track: str, chrom: str, project: Project = ProjectDep) -> list[dict]:
        t = project.track(track)
        if t is None or t.boxes is None:
            raise HTTPException(404, f"No track of boxes {track!r}")
        return t.boxes.on(chrom)

    @router.get("/api/genes")
    def get_genes(chrom: str, start: int, end: int, every: bool = False, project: Project = ProjectDep) -> list[dict]:
        if project.genome.genes is None or end - start > GENE_SPAN:
            return []
        return project.genome.genes.overlapping(chrom, start, end, canonical=not every)

    @router.get("/api/motifs")
    def get_motifs(chrom: str, start: int, end: int, ids: str = "", project: Project = ProjectDep) -> dict:
        if ids == "*":  # every motif with a site in a short piece: what is on this DNA
            if end - start > 2000:
                raise HTTPException(400, "Every motif at once: at most 2,000 bp")
            found = sites(project, chrom, start, end, [m.id for m in project.genome.motifs], keep=False)
            return {ident: m for ident, m in found.items() if m["starts"]}
        return sites(project, chrom, start, end, [i for i in ids.split(",") if i][:40])

    @router.get("/api/bases")
    def get_bases(chrom: str, start: int, end: int, project: Project = ProjectDep) -> dict:
        return bases(project, chrom, start, end)

    @router.get("/api/bases/overview")
    def get_bases_overview(chrom: str, start: int, end: int, bins: int = 2000, project: Project = ProjectDep) -> dict:
        return bases_overview(project, chrom, start, end, bins)

    @router.get("/api/sequence")
    def get_sequence(chrom: str, start: int, end: int, project: Project = ProjectDep) -> dict:
        if project.genome.sequence is None:
            raise HTTPException(404, "This genome has no sequence here")
        if end - start > SEQUENCE_SPAN:
            raise HTTPException(400, f"At most {SEQUENCE_SPAN:,} bp at a time")
        return {"chrom": chrom, "start": start, "sequence": project.genome.sequence.sequence(chrom, start, end)}

    return router


def create_app(project: Project, *, frame_ancestors: str | None = None) -> FastAPI:
    """The viewer on one project, at ``/``."""
    app = FastAPI(title="patinir", docs_url=None, redoc_url=None)
    app.include_router(create_router(lambda: project, frame_ancestors=frame_ancestors))
    return app
