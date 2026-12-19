"""A place of a project as a picture, for a text or a figure: what the viewer shows there, still.

There is one drawing code, the viewer's own (``frontend/src/draw.ts``). Python gathers what the
place is made of (``model.model``), hands it to that code, bundled as ``draw.js`` and run here in a
small JavaScript engine, and gets back the drawing as SVG and where its parts are. The PNG is that
SVG, drawn with the fonts this package carries. So a picture in a text and the viewer cannot
differ, and nothing is drawn in Python.

    pip install "patinir[picture]"
"""

from __future__ import annotations

import base64
import json
import re
import struct
import threading
import zlib
from importlib import resources

from .model import _spans, _stretch, figure_how, model  # noqa: F401 (what a figure says is read there)
from .project import Project

ABOVE = "above"
_engine = None
_lock = threading.Lock()


def _fonts() -> list[str]:
    return sorted(str(f) for f in resources.files("patinir").joinpath("fonts").iterdir() if f.name.endswith(".ttf"))


def _run(made: dict, how: dict) -> dict:
    """The drawing code on what a place is made of: the SVG (its pixels still to pack), the layout."""
    global _engine
    try:
        from py_mini_racer import MiniRacer
    except ImportError:
        raise ImportError("a picture needs a JavaScript engine and an SVG renderer: pip install 'patinir[picture]'") from None
    here = resources.files("patinir")
    with _lock:
        if _engine is None:
            _engine = MiniRacer()
            _engine.eval(here.joinpath("draw.js").read_text(encoding="utf-8"))
        answer = _engine.call("patinir.picture", json.dumps(made), json.dumps(how),
                              here.joinpath("fonts", "metrics.json").read_text(encoding="utf-8"))
    return json.loads(answer)


def _png(width: int, height: int, rgba: bytes) -> bytes:
    """Pixels (RGBA, a byte each) as a PNG."""
    row = width * 4
    raw = b"".join(b"\x00" + rgba[y * row:(y + 1) * row] for y in range(height))
    chunk = lambda kind, data: struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def _letters(text: str) -> str:
    """The fonts a drawing's words use, inside the SVG itself: shown as a picture on a page, an SVG
    reads no font from elsewhere, and its words must be as wide there as they were laid out here."""
    here = resources.files("patinir").joinpath("fonts")
    faces = []
    for name, weight, style, used in (
            ("DejaVuSans.ttf", "normal", "normal", True),
            ("DejaVuSans-Bold.ttf", "bold", "normal", 'font-weight="bold"' in text),
            ("DejaVuSans-Oblique.ttf", "normal", "italic", 'font-style="italic"' in text),
            ("DejaVuSans-BoldOblique.ttf", "bold", "italic", 'font-weight="bold" font-style="italic"' in text)):
        if used:
            packed = base64.b64encode(here.joinpath(name).read_bytes()).decode()
            faces.append(f'@font-face{{font-family:"Patinir Sans";font-weight:{weight};font-style:{style};'
                         f'src:url(data:font/ttf;base64,{packed}) format("truetype")}}')
    return f"<style>{''.join(faces)}</style>"


def svg(project: Project, gene: str, *, width: int = 1000, scale: int = 2, dark: bool = False, fonts: bool = True,
        **how) -> tuple[str, dict]:
    """A place as SVG, sharp at any size, and where its parts are in it (in its own units: a unit
    is a pixel of the page at its natural size). ``width``: how wide; ``scale``: how many pixels of
    the tracks a unit (the tracks' own pixels are pictures inside the SVG); ``how``: what
    ``model.model`` takes (``view``, ``context``, ``overview``, ``show``, ``dna``, ``logos``,
    ``effect``, ``motifs``, ``figure``, and ``ref``, ``draw``, ``full`` per track id). ``fonts``:
    carry the letters inside the SVG, so it reads the same wherever it is shown (a picture on a
    page reads no font from elsewhere)."""
    made = model(project, gene, **how, bins=width * scale, pad=0.0)
    out = _run(made, {"width": width, "dens": scale, "dark": dark})
    packed = ["data:image/png;base64," + base64.b64encode(_png(r["w"], r["h"], base64.b64decode(r["pixels"]))).decode()
              for r in out["rasters"]]
    text = re.sub(r"@@(\d+)@@", lambda found: packed[int(found[1])], out["svg"])
    if fonts:
        text = re.sub(r"(<svg [^>]*>)", lambda found: found[1] + _letters(text), text, count=1)
    return text, out["layout"]


def draw(project: Project, gene: str, *, width: int = 1000, scale: int = 2, fast: bool = False, **how) -> tuple[bytes, dict]:
    """The PNG of ``gene``'s surroundings in a project: its window, or ``view`` (from, to: bases
    from the gene's start, in its direction; or several, side by side). What may be said is what a
    figure may say (``model.model``): ``context``, ``overview``, ``show``, ``dna``, ``logos``,
    ``effect``, ``motifs``, ``figure`` (one the project keeps by name), ``annotations``, and per
    track id ``ref``, ``draw`` and ``full`` (the page's *Compare with*, *Draw*, *Full colour at*).

    Also answers where things are in the picture, in its pixels, for whoever draws on it: the
    left and right edge of the tracks and the bases they stand for (``x = left + (base - from)
    / (to - from) * (right - left)``, bases counted from the gene's start in its direction; with
    several views the same for each in ``panels``, for the stretch above in ``context`` and for
    each piece of DNA in ``pieces``), and each row's or band's top and bottom."""
    try:
        import resvg_py
    except ImportError:
        raise ImportError("a picture needs an SVG renderer: pip install 'patinir[picture]'") from None
    text, layout = svg(project, gene, width=width, scale=scale, fonts=False, **how)
    png = bytes(resvg_py.svg_to_bytes(svg_string=text, zoom=float(scale), font_files=_fonts(), sans_serif_family="DejaVu Sans",
                                      font_family="DejaVu Sans"))

    def sized(box: dict | None) -> dict | None:
        return box and {k: (v * scale if k in ("left", "right", "top", "bottom", "width", "height") else v) for k, v in box.items()}

    layout = {**sized(layout), "scale": scale, "panels": [sized(p) for p in layout["panels"]],
              "context": sized(layout.get("context")), "pieces": [sized(p) for p in layout["pieces"]],
              "rows": [sized(r) for r in layout["rows"]]}
    layout.update({k: layout["panels"][0][k] for k in ("left", "right", "from", "to")})
    if layout["context"] is None:
        del layout["context"]
    return png, layout


def picture(project: Project, gene: str, **how) -> bytes:
    """The PNG of ``gene``'s surroundings in a project (``draw`` says what ``how`` may be)."""
    return draw(project, gene, **how)[0]
