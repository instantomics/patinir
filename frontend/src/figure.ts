// The page opened as a figure (`#figure=<name>&gene=…`, or `figure=1` with `view=…;…&context=…&dna=…`):
// the place drawn here, in the browser, by the one drawing (draw.ts) from what the server
// gathered (`api/model`). A move is drawn at once from what is already here, and what the new
// place needs is read behind it. Each part is zoomed and moved on its own: the stretch above,
// each view, each piece of DNA. A click in a view opens its bases there. The wheel is the page's
// own (a figure is tall: it has to scroll): a part is zoomed with its − and +, with Ctrl and the
// wheel or a pinch, and moved by dragging or scrolling sideways.
import { get, type ProjectInfo } from "./api";
import { DARK, LIGHT, draw, read, type Layout, type Model, type Placed, type Span, type Stretch } from "./draw";
import { canvasPen } from "./pens";

type Hit = { kind: "context" | "panel" | "piece"; i: number; box: Placed };

/** what is passed on to the model as it was asked (tracks, logos, how rows are compared) */
const KEPT = ["overview", "show", "effect", "logos", "ref", "draw", "scale"];
const MIN = { context: 400, panel: 60, piece: 8 };
const ZOOM = 1.6;
const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;

const spans = (text: string | null): Span[] =>
  (text ?? "").split(";").map((r) => r.split(",").map(Number))
    .filter((r) => r.length === 2 && r.every(Number.isFinite) && r[1] > r[0]) as Span[];
const told = (list: Span[]) => list.map(([a, b]) => `${Math.round(a)},${Math.round(b)}`).join(";");

export function figure(want: URLSearchParams, project: ProjectInfo): void {
  document.documentElement.dataset.figure = "true";
  const stage = $("fig-stage");
  const cv = $<HTMLCanvasElement>("fig-cv");
  const ctx = cv.getContext("2d")!;
  const pen = canvasPen(ctx);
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
  let model: Model | null = null;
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
  const dark = () => {
    const theme = document.documentElement.dataset.theme;
    return theme === "dark" || (theme !== "light" && window.matchMedia?.("(prefers-color-scheme: dark)").matches);
  };

  /** Draw what is here now: the model as it was last read, at the stretches as they are now. */
  function paint(): void {
    if (!model) return;
    const width = Math.max(480, Math.round(stage.clientWidth));
    const ratio = Math.max(1, Math.min(3, window.devicePixelRatio || 1));
    const same = views.length === model.panels.length;
    const said = {
      width, dens: ratio >= 1.5 ? 2 : 1, palette: dark() ? DARK : LIGHT,
      panels: same ? views : undefined, context: same && model.opens && context ? context : undefined,
    };
    const once = () => {
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
      layout = draw(pen, model!, said);
    };
    if (cv.width !== Math.round(width * ratio)) {
      cv.width = Math.round(width * ratio);
      cv.style.width = `${width}px`;
    }
    once();
    if (Math.round(layout!.height * ratio) !== cv.height) {
      cv.height = Math.round(layout!.height * ratio);
      cv.style.height = `${layout!.height}px`;
      once();
    }
    if (over) place(again(over));
  }

  /** Read what the place as it is now is made of, and draw it when it is here. */
  async function fetchModel(): Promise<void> {
    const mine = ++asked;
    const sent = told(views) + told(dna) + (context ? told([context]) : "");
    stage.dataset.busy = "true";
    try {
      const ratio = Math.max(1, Math.min(3, window.devicePixelRatio || 1));
      const raw = await get("model", {
        gene, figure: named, view: told(views), context: context ? told([context]) : "", dna: told(dna), ...kept,
        bins: Math.round(Math.max(480, stage.clientWidth) * (ratio >= 1.5 ? 2 : 1)), pad: 0.5,
      });
      if (mine !== asked) return;
      model = read(raw);
      // nothing moved while it was read: the place is what the server made of it (a named figure
      // says its own stretches; a piece its view no longer holds is gone)
      if (sent === told(views) + told(dna) + (context ? told([context]) : "")) {
        views = model.panels.map((p) => [...p] as Span);
        context = model.opens ? ([...model.context] as Span) : null;
        dna = model.pieces.map((q) => [q.from, q.to]);
      }
      note.hidden = true;
      paint();
      remember();
    } catch (error) {
      if (mine !== asked) return;
      note.hidden = false;
      note.textContent = error instanceof Error ? error.message : String(error);
    } finally {
      if (mine === asked) delete stage.dataset.busy;
    }
  }
  /** A move: drawn at once, and read behind it. */
  const moved = (ms = 90) => {
    paint();
    clearTimeout(timer);
    timer = window.setTimeout(() => void fetchModel(), ms);
  };

  // where the pointer is, in the drawing's own units, and which part of the drawing that is
  const at = (e: { clientX: number; clientY: number }) => {
    const r = cv.getBoundingClientRect();
    const k = layout ? layout.width / Math.max(1, r.width) : 1;
    return { x: (e.clientX - r.left) * k, y: (e.clientY - r.top) * k, k };
  };
  const hit = (x: number, y: number): Hit | null => {
    if (!layout) return null;
    const inside = (b: Placed) => x >= b.left && x <= b.right && y >= b.top && y <= b.bottom;
    for (const [i, p] of layout.pieces.entries()) if (inside(p)) return { kind: "piece", i, box: p };
    for (const [i, p] of layout.panels.entries()) if (inside(p)) return { kind: "panel", i, box: p };
    if (layout.context && inside(layout.context)) return { kind: "context", i: 0, box: layout.context };
    return null;
  };
  /** the same part after a redraw */
  const again = (h: Hit): Hit | null => {
    if (!layout) return null;
    const box = h.kind === "context" ? layout.context : h.kind === "panel" ? layout.panels[h.i] : layout.pieces[h.i];
    return box ? { ...h, box } : null;
  };
  const baseAt = (b: Placed, x: number) => b.from + ((x - b.left) / (b.right - b.left)) * (b.to - b.from);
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

  let howTimer = 0;
  stage.addEventListener("wheel", (e) => {
    const { x, y, k } = at(e);
    const h = hit(x, y);
    if (!h) return;
    if (e.ctrlKey || e.metaKey) {
      // Ctrl and the wheel, or a pinch on a trackpad: this part, around the pointer
      e.preventDefault();
      zoom(h, Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.01), baseAt(h.box, x));
      moved();
    } else if (Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      // sideways: along this part
      e.preventDefault();
      const [a, b] = spanOf(h);
      const by = ((e.deltaX * k) / (h.box.right - h.box.left)) * (b - a);
      put(h, a + by, b + by);
      moved();
    } else {
      // up and down is the page's: say once in a while how a part is zoomed
      how.hidden = false;
      clearTimeout(howTimer);
      howTimer = window.setTimeout(() => (how.hidden = true), 1800);
    }
  }, { passive: false });

  // the − and + of the part under the pointer, at its top right
  let over: Hit | null = null;
  function place(h: Hit | null): void {
    over = h;
    if (!h || !layout) {
      zoomer.hidden = true;
      return;
    }
    const r = cv.getBoundingClientRect();
    const s = stage.getBoundingClientRect();
    const k = r.width / layout.width;
    zoomer.hidden = false;
    zoomer.style.left = `${r.left - s.left + h.box.right * k - zoomer.offsetWidth - 4}px`;
    zoomer.style.top = `${r.top - s.top + h.box.top * k + 4}px`;
  }
  for (const [id, f] of [["fig-out", ZOOM], ["fig-in", 1 / ZOOM]] as const)
    $(id).onclick = () => {
      if (!over) return;
      zoom(over, f);
      moved(0);
    };
  const onButtons = (e: Event) => !!(e.target as HTMLElement).closest?.(".fig-zoom");

  /** what a row holds at a place: its value, what it is compared with, and the change */
  const valuesAt = (h: Hit, rel: number, y: number): string => {
    if (!layout || !model || h.kind === "piece") return "";
    const row = layout.rows.find((q) => y >= q.top && y <= q.bottom && (h.kind === "context") === (q.what === "overview"));
    const t = row ? model.tracks.find((x) => x.id === row.track) : undefined;
    if (!row || !t) return "";
    const d: Stretch | null | undefined = h.kind === "context" ? t.over : t.panels?.[h.i];
    const groups = t.groups;
    if (!d || !groups || !d.n) return t.label;
    let i = 0;
    for (let j = 1; j < d.n; j++) if (Math.abs(d.at[j] - rel) < Math.abs(d.at[i] - rel)) i = j;
    if (Math.abs(d.at[i] - rel) > Math.max(3 * d.gap, 30)) return t.label;
    const n = (v: number) => (v >= 100 ? v.toFixed(0) : v >= 1 ? v.toFixed(1) : v.toPrecision(2));
    const val = (g: number) => d.open[i * d.groups + g];
    const gi = row.group ? groups.findIndex((g) => g.id === row.group) : -1;
    if (gi < 0 && t.axis) return `${t.label}: ${groups[0].label} ${n(val(0))} · ${groups[groups.length - 1].label} ${n(val(groups.length - 1))}`;
    if (gi < 0) {
      const ri = Math.max(0, groups.findIndex((g) => g.id === t.compare));
      return `${t.label}: ${groups[ri].label} ${n(val(ri))}`;
    }
    const ri = t.compare === "above" ? Math.max(0, gi - 1) : groups.findIndex((g) => g.id === t.compare);
    const r = t.compare === "mean" ? d.mean[i] : ri >= 0 ? val(ri) : NaN;
    let more = `${t.label} · ${groups[gi].label}: ${n(val(gi))}`;
    if (Number.isFinite(r) && ri !== gi && r > 0) {
      const change = 100 * (val(gi) / r - 1);
      const digits = Math.abs(change) >= 99.5 && Math.abs(change) < 100 ? 1 : 0;
      more += ` · ${t.compare === "mean" ? "the mean" : groups[ri].label} ${n(r)} · ${change >= 0 ? "+" : "−"}${Math.abs(change).toFixed(digits)} %`;
    }
    return more;
  };

  let drag: { h: Hit; x: number; k: number; start: Span; moved: boolean } | null = null;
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
        moved(60);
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
    const r = cv.getBoundingClientRect();
    const s = stage.getBoundingClientRect();
    const k = r.width / layout.width;
    line.hidden = false;
    line.style.left = `${e.clientX - s.left}px`;
    line.style.top = `${r.top - s.top + h.box.top * k}px`;
    line.style.height = `${(h.box.bottom - h.box.top) * k}px`;
    const rel = Math.round(baseAt(h.box, x));
    const where = `${rel === 0 ? "the start" : `${rel > 0 ? "+" : "−"}${Math.abs(rel).toLocaleString("en-US")} from the start`} · ${layout.chrom}:${(layout.tss + layout.strand * rel).toLocaleString("en-US")}`;
    readout.textContent = [where, valuesAt(h, rel, y)].filter(Boolean).join(" · ");
  });
  const up = (e: PointerEvent) => {
    stage.classList.remove("grab");
    const d = drag;
    drag = null;
    if (!d || d.moved || e.type !== "pointerup" || !layout || !model || onButtons(e)) return;
    // a click in a view: its bases open there (as wide as the piece it had, or what reads well)
    if (d.h.kind !== "panel" || !model.sequence) return;
    const { x } = at(e);
    const c = Math.round(baseAt(d.h.box, x));
    const had = layout.pieces.findIndex((p) => p.panel === d.h.i);
    const width = had >= 0 ? dna[had][1] - dna[had][0] : Math.max(30, Math.min(80, Math.round((d.h.box.right - d.h.box.left) / 14)));
    const next: Span = [c - Math.floor(width / 2), c - Math.floor(width / 2) + width];
    if (had >= 0) dna[had] = next;
    else dna.push(next);
    moved(0);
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
    moved(0);
  });

  $("fig-reset").onclick = () => {
    views = first.views.map((v) => [...v] as Span);
    context = first.context ? ([...first.context] as Span) : null;
    dna = first.dna.map((v) => [...v] as Span);
    void fetchModel();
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
      moved(150);
    }).observe(stage);
  }
  void fetchModel();
}
