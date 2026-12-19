// The page opened as a figure (`#figure=1&view=…;…&context=…&dna=…`): what a picture of the place
// shows, drawn by the server's own picture code at every move, so the page and the picture in a
// text are the same thing. Each part of it is zoomed and moved on its own: the stretch above,
// each view, each piece of DNA. A click in a view opens its bases there. The wheel is the page's
// own (a figure is tall: it has to scroll): a part is zoomed with its − and +, with Ctrl and the
// wheel or a pinch, and moved by dragging or scrolling sideways.
import { get, type ProjectInfo } from "./api";

type Span = [number, number];
interface Box { left: number; right: number; from: number; to: number; top: number; bottom: number }
interface Layout {
  width: number; height: number; scale: number; tss: number; strand: number; chrom: string; gene: string;
  panels: Box[]; context?: Box; pieces: (Box & { panel: number })[];
  rows: { track: string; group?: string; what?: string; top: number; bottom: number }[];
}
type Hit = { kind: "context" | "panel" | "piece"; i: number; box: Box };

/** what is passed on to the picture as it was asked (tracks, logos, how rows are compared) */
const KEPT = ["overview", "show", "effect", "logos", "ref", "draw", "scale"];
const ZOOM = 1.6;
const MIN = { context: 400, panel: 60, piece: 8 };
const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;

const spans = (text: string | null): Span[] =>
  (text ?? "").split(";").map((r) => r.split(",").map(Number))
    .filter((r) => r.length === 2 && r.every(Number.isFinite) && r[1] > r[0]) as Span[];
const told = (list: Span[]) => list.map(([a, b]) => `${Math.round(a)},${Math.round(b)}`).join(";");

export function figure(want: URLSearchParams, project: ProjectInfo): void {
  document.documentElement.dataset.figure = "true";
  const stage = $("fig-stage");
  const img = $<HTMLImageElement>("fig-img");
  const line = $("fig-line");
  const readout = $("fig-readout");
  const note = $("fig-note");
  const zoomer = $("fig-zoom");
  const how = $("fig-how");
  $("figure").hidden = false;
  // a figure the view keeps under a name (`figure=<name>`): the server knows what it says
  const named = want.get("figure") && want.get("figure") !== "1" ? want.get("figure")! : "";

  const gene = want.get("gene") ?? project.start.gene ?? "";
  const first = { views: spans(want.get("view")), context: spans(want.get("context"))[0] ?? null, dna: spans(want.get("dna")) };
  let views = first.views.map((v) => [...v] as Span);
  let context: Span | null = first.context ? [...first.context] : null;
  let dna = first.dna.map((v) => [...v] as Span);
  const kept: Record<string, string> = {};
  for (const k of KEPT) if (want.get(k)) kept[k] = want.get(k)!;
  let layout: Layout | null = null;
  let asked = 0;
  let timer = 0;

  const remember = () => {
    const p = new URLSearchParams({ figure: named || "1", gene });
    if (views.length) p.set("view", told(views));
    if (context) p.set("context", told([context]));
    if (dna.length) p.set("dna", told(dna));
    for (const [k, v] of Object.entries(kept)) p.set(k, v);
    history.replaceState(null, "", `#${p.toString().replace(/%2C/g, ",").replace(/%3A/g, ":").replace(/%3B/g, ";").replace(/%2B/g, "+")}`);
  };

  async function render(): Promise<void> {
    const mine = ++asked;
    stage.dataset.busy = "true";
    try {
      const out = await get<{ png: string; layout: Layout }>("picture", {
        gene, figure: named, view: told(views), context: context ? told([context]) : "", dna: told(dna), ...kept,
        width: Math.max(560, Math.min(1500, Math.round(stage.clientWidth))), density: 2,
      });
      if (mine !== asked) return;
      img.src = `data:image/png;base64,${out.png}`;
      layout = out.layout;
      // what the picture shows is what the next move starts from (a piece its view no longer holds is gone)
      views = layout.panels.map((p) => [p.from, p.to]);
      if (layout.context) context = [layout.context.from, layout.context.to];
      dna = layout.pieces.map((p) => [p.from, p.to]);
      note.hidden = true;
      // the part under the pointer moved with the picture: its − and + go with it
      if (over) place(over.kind === "context" ? (layout.context ? { ...over, box: layout.context } : null)
        : over.kind === "panel" ? (layout.panels[over.i] ? { ...over, box: layout.panels[over.i] } : null)
        : (layout.pieces[over.i] ? { ...over, box: layout.pieces[over.i] } : null));
      remember();
    } catch (error) {
      if (mine !== asked) return;
      note.hidden = false;
      note.textContent = error instanceof Error ? error.message : String(error);
    } finally {
      if (mine === asked) delete stage.dataset.busy;
    }
  }
  const soon = (ms = 70) => {
    clearTimeout(timer);
    timer = window.setTimeout(() => void render(), ms);
  };

  // where the pointer is, in the picture's own pixels, and which part of the picture that is
  const at = (e: { clientX: number; clientY: number }) => {
    const r = img.getBoundingClientRect();
    const k = layout ? layout.width / Math.max(1, r.width) : 1;
    return { x: (e.clientX - r.left) * k, y: (e.clientY - r.top) * k, k };
  };
  const hit = (x: number, y: number): Hit | null => {
    if (!layout) return null;
    const inside = (b: Box) => x >= b.left && x <= b.right && y >= b.top && y <= b.bottom;
    for (const [i, p] of layout.pieces.entries()) if (inside(p)) return { kind: "piece", i, box: p };
    for (const [i, p] of layout.panels.entries()) if (inside(p)) return { kind: "panel", i, box: p };
    if (layout.context && inside(layout.context)) return { kind: "context", i: 0, box: layout.context };
    return null;
  };
  const baseAt = (b: Box, x: number) => b.from + ((x - b.left) / (b.right - b.left)) * (b.to - b.from);
  const spanOf = (h: Hit): Span => (h.kind === "context" ? context! : h.kind === "panel" ? views[h.i] : dna[h.i]);
  const put = (h: Hit, a: number, b: number): void => {
    const least = MIN[h.kind];
    const most = h.kind === "piece" ? 400 : Infinity;
    const width = Math.max(least, Math.min(most, b - a));
    const mid = (a + b) / 2;
    const next: Span = [mid - width / 2, mid + width / 2];
    if (h.kind === "context") context = next;
    else if (h.kind === "panel") views[h.i] = next;
    else dna[h.i] = next;
  };

  const zoom = (h: Hit, f: number, c?: number): void => {
    const [a, b] = spanOf(h);
    const mid = c ?? (a + b) / 2;
    put(h, mid - (mid - a) * f, mid + (b - mid) * f);
  };
  let told_ = 0;
  stage.addEventListener("wheel", (e) => {
    const { x, y } = at(e);
    const h = hit(x, y);
    if (!h) return;
    if (e.ctrlKey || e.metaKey) {
      // Ctrl and the wheel, or a pinch on a trackpad: this part, around the pointer
      e.preventDefault();
      zoom(h, Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.01), baseAt(h.box, x));
      soon();
    } else if (Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      // sideways: along this part
      e.preventDefault();
      const [a, b] = spanOf(h);
      const by = (e.deltaX / (h.box.right - h.box.left)) * (b - a) * at(e).k;
      put(h, a + by, b + by);
      soon();
    } else {
      // up and down is the page's: say once in a while how a part is zoomed
      how.hidden = false;
      clearTimeout(told_);
      told_ = window.setTimeout(() => (how.hidden = true), 1800);
    }
  }, { passive: false });

  // the − and + of the part under the pointer, at its top right
  let over: Hit | null = null;
  const place = (h: Hit | null): void => {
    over = h;
    if (!h || !layout) {
      zoomer.hidden = true;
      return;
    }
    const r = img.getBoundingClientRect();
    const s = stage.getBoundingClientRect();
    const k = r.width / layout.width;
    zoomer.hidden = false;
    zoomer.style.left = `${r.left - s.left + h.box.right * k - zoomer.offsetWidth - 4}px`;
    zoomer.style.top = `${r.top - s.top + h.box.top * k + 4}px`;
  };
  for (const [id, f] of [["fig-out", ZOOM], ["fig-in", 1 / ZOOM]] as const)
    $(id).onclick = () => {
      if (!over) return;
      zoom(over, f);
      soon(0);
    };
  const onButtons = (e: Event) => !!(e.target as HTMLElement).closest?.(".fig-zoom");

  let drag: { h: Hit; x: number; k: number; start: Span; moved: boolean } | null = null;
  let resting = 0;
  let pointed = 0;
  stage.addEventListener("pointerdown", (e) => {
    const { x, y, k } = at(e);
    const h = hit(x, y);
    if (!h || e.button !== 0 || onButtons(e)) return;
    drag = { h, x: e.clientX, k, start: [...spanOf(h)] as Span, moved: false };
    stage.setPointerCapture(e.pointerId);
    stage.classList.add("grab");
  });
  stage.addEventListener("pointermove", (e) => {
    const { x, y } = at(e);
    if (drag) {
      const dx = (e.clientX - drag.x) * drag.k;
      if (Math.abs(e.clientX - drag.x) > 3) drag.moved = true;
      if (drag.moved) {
        const b = drag.h.box;
        const by = (-dx / (b.right - b.left)) * (drag.start[1] - drag.start[0]);
        put(drag.h, drag.start[0] + by, drag.start[1] + by);
        soon(40);
      }
      return;
    }
    const h = hit(x, y);
    if (!over || !h || over.kind !== h.kind || over.i !== h.i) place(h);
    if (!h || !layout || onButtons(e)) {
      line.hidden = true;
      readout.textContent = "";
      return;
    }
    const r = img.getBoundingClientRect();
    const s = stage.getBoundingClientRect();
    const k = r.width / layout.width;
    line.hidden = false;
    line.style.left = `${e.clientX - s.left}px`;
    line.style.top = `${r.top - s.top + h.box.top * k}px`;
    line.style.height = `${(h.box.bottom - h.box.top) * k}px`;
    const rel = Math.round(baseAt(h.box, x));
    const where = `${rel === 0 ? "the start" : `${rel > 0 ? "+" : "−"}${Math.abs(rel).toLocaleString("en-US")} from the start`} · ${layout.chrom}:${(layout.tss + layout.strand * rel).toLocaleString("en-US")}`;
    const row = layout.rows.find((q) => y >= q.top && y <= q.bottom);
    const track = row ? project.tracks.find((t) => t.id === row.track) : undefined;
    const group = row?.group ? track?.groups?.find((g) => g.id === row.group)?.label : "";
    const said = [where, track?.label, group].filter(Boolean).join(" · ");
    readout.textContent = said;
    // what the row holds there, once the pointer rests: its value, and the change from what it is compared with
    clearTimeout(resting);
    if (h.kind === "piece" || !track?.groups?.length) return;
    resting = window.setTimeout(async () => {
      const mine = ++pointed;
      let found: { track: string; position: number; values: number[] }[];
      try {
        found = await get("at", { gene, at: rel });
      } catch {
        return;
      }
      const here = found.find((f) => f.track === track.id);
      if (mine !== pointed || !here || readout.textContent !== said) return;
      const groups = track.groups;
      const n = (v: number) => (v >= 100 ? v.toFixed(0) : v >= 1 ? v.toFixed(1) : v.toPrecision(2));
      const gi = row?.group ? groups.findIndex((g) => g.id === row.group) : -1;
      let more: string;
      if (gi < 0 && track.axis) {
        // a track along an axis: its two ends there
        more = `${groups[0].label} ${n(here.values[0])} · ${groups[groups.length - 1].label} ${n(here.values[groups.length - 1])}`;
      } else if (gi < 0) {
        // a row of the overview: what the track is compared with
        const ri = Math.max(0, groups.findIndex((g) => g.id === (kept.ref ?? track.reference)));
        more = `${groups[ri].label} ${n(here.values[ri])}`;
      } else {
        const against = kept.ref ?? track.reference ?? groups[0].id;
        const ri = against === "above" ? Math.max(0, gi - 1) : groups.findIndex((g) => g.id === against);
        const v = here.values[gi];
        const r = against === "mean" ? here.values.reduce((a, c) => a + c, 0) / here.values.length : ri >= 0 ? here.values[ri] : NaN;
        more = n(v);
        if (Number.isFinite(r) && ri !== gi && r > 0) {
          const change = 100 * (v / r - 1);
          const digits = Math.abs(change) >= 99.5 && Math.abs(change) < 100 ? 1 : 0;
          more += ` · ${against === "mean" ? "the mean" : groups[ri].label} ${n(r)} · ${change >= 0 ? "+" : "−"}${Math.abs(change).toFixed(digits)} %`;
        }
      }
      readout.textContent = `${said}: ${more}`;
    }, 110);
  });
  const up = (e: PointerEvent) => {
    stage.classList.remove("grab");
    const d = drag;
    drag = null;
    if (!d || d.moved || e.type !== "pointerup" || !layout || onButtons(e)) return;
    // a click in a view: its bases open there (as wide as the piece it had, or what reads well)
    if (d.h.kind !== "panel" || !project.genome.sequence) return;
    const { x } = at(e);
    const c = Math.round(baseAt(d.h.box, x));
    const had = layout.pieces.findIndex((p) => p.panel === d.h.i);
    const width = had >= 0 ? dna[had][1] - dna[had][0] : Math.max(30, Math.min(80, Math.round((d.h.box.right - d.h.box.left) / (14 * layout.scale))));
    const next: Span = [c - Math.floor(width / 2), c - Math.floor(width / 2) + width];
    if (had >= 0) dna[had] = next;
    else dna.push(next);
    soon(0);
  };
  stage.addEventListener("pointerup", up);
  stage.addEventListener("pointercancel", up);
  stage.addEventListener("pointerleave", () => {
    if (drag) return;
    line.hidden = true;
    place(null);
  });
  stage.addEventListener("dblclick", (e) => {
    const { x, y } = at(e);
    const h = hit(x, y);
    if (!h || h.kind === "piece" || onButtons(e)) return;
    zoom(h, 0.5, baseAt(h.box, x));
    soon(0);
  });

  $("fig-reset").onclick = () => {
    views = first.views.map((v) => [...v] as Span);
    context = first.context ? ([...first.context] as Span) : null;
    dna = first.dna.map((v) => [...v] as Span);
    void render();
  };
  $("fig-full").onclick = () => {
    // the viewer with all its controls, on the same stretches
    const p = new URLSearchParams({ gene });
    if (views.length > 1) p.set("stretches", told(views));
    else if (views.length) p.set("view", told(views));
    if (dna.length) p.set("dna", told([dna[0]]));
    location.hash = p.toString().replace(/%2C/g, ",").replace(/%3B/g, ";");
    location.reload();
  };
  if ("ResizeObserver" in window) {
    let wide = stage.clientWidth;
    new ResizeObserver(() => {
      if (Math.abs(stage.clientWidth - wide) < 8) return;
      wide = stage.clientWidth;
      soon(150);
    }).observe(stage);
  }
  void render();
}
