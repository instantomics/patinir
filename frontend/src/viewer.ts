// The viewer: a place of a project, drawn here in the browser by the one drawing (draw.ts) from what
// the server gathered (`api/model`), and everything one does with it. A place is a gene's window, a
// stretch of it, its open stretches side by side, or a figure (several views fanning out of a
// stretch, a piece as its bases). A move is drawn at once from what is already here, and what the
// new place needs is read behind it. Each part is zoomed and moved on its own: the stretch above,
// each view, each piece of DNA. A click in a view opens its bases there. The wheel is the page's
// own (the drawing is tall: it has to scroll): a part is zoomed with its − and +, with Ctrl and the
// wheel or a pinch, and moved by dragging or scrolling sideways.
import { get, type Change, type Found, type MotifInfo, type ProjectInfo, type TrackInfo } from "./api";
import { DARK, LIGHT, draw, drawingWidth, read, type Layout, type Model, type Placed, type Span, type Stretch } from "./draw";
import { canvasPen, lettersCss, pixelsUrl } from "./pens";
import { svgPen } from "./svg";

type Hit = { kind: "context" | "panel" | "piece"; i: number; box: Placed };

/** what a figure says beside its stretches, passed on as it was asked */
const KEPT = ["overview", "show", "effect", "logos", "proportional"];
const MIN = { context: 400, panel: 60, piece: 8 };
const ZOOM = 1.6;
/** open stretches side by side: a base takes a tenth of a pixel at most, so few of them are not blown up */
const OPEN_SCALE = 0.1;
const ABOVE = "above";
const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;
const esc = (s: string) => s.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
const num = (v: number) => Math.round(v).toLocaleString("en-US");

const spans = (text: string | null): Span[] =>
  (text ?? "").split(";").map((r) => r.split(",").map(Number))
    .filter((r) => r.length === 2 && r.every(Number.isFinite) && r[1] > r[0]) as Span[];
const told = (list: Span[]) => list.map(([a, b]) => `${Math.round(a)},${Math.round(b)}`).join(";");
/** `value` for every track, or `track:value;track:value` */
function perTrack(text: string | null, tracks: TrackInfo[]): Record<string, string> {
  const out: Record<string, string> = {};
  for (const part of (text ?? "").split(";").filter(Boolean)) {
    const at = part.lastIndexOf(":");
    for (const t of tracks) if (at < 0 || t.id === part.slice(0, at)) out[t.id] = part.slice(at + 1);
  }
  return out;
}

/** A box to type in with a list under it: arrows and Enter pick, Escape closes. */
function finder<T>(input: HTMLInputElement, menu: HTMLElement, find: (text: string) => Promise<T[]> | T[], row: (item: T) => string, pick: (item: T) => void): void {
  let items: T[] = [];
  let at = 0;
  let turn = 0;
  const choose = (i: number) => {
    const item = items[i];
    if (!item) return;
    menu.hidden = true;
    input.value = "";
    input.blur();
    pick(item);
  };
  const show = () => {
    menu.innerHTML = items.length ? "" : `<div class="none">Nothing by that name</div>`;
    items.forEach((item, i) => {
      const b = document.createElement("button");
      b.type = "button";
      b.setAttribute("aria-selected", String(i === at));
      b.innerHTML = row(item);
      b.onmousedown = (e) => {
        e.preventDefault();
        choose(i);
      };
      menu.appendChild(b);
    });
    menu.hidden = false;
  };
  input.addEventListener("input", () => {
    const text = input.value.trim();
    const mine = ++turn;
    if (!text) {
      menu.hidden = true;
      return;
    }
    window.setTimeout(async () => {
      if (mine !== turn) return;
      try {
        const found = await find(text);
        if (mine !== turn) return;
        items = found;
        at = 0;
        show();
      } catch {
        /* the next keystroke asks again */
      }
    }, 110);
  });
  input.addEventListener("keydown", (e) => {
    if (menu.hidden) return;
    if (e.key === "ArrowDown" || e.key === "ArrowUp") {
      at = (at + (e.key === "ArrowDown" ? 1 : items.length - 1)) % Math.max(1, items.length);
      show();
      e.preventDefault();
    } else if (e.key === "Enter") {
      choose(at);
      e.preventDefault();
    } else if (e.key === "Escape") menu.hidden = true;
  });
  input.addEventListener("blur", () => window.setTimeout(() => (menu.hidden = true), 120));
}

export function viewer(want: URLSearchParams, project: ProjectInfo): void {
  const stage = $("fig-stage");
  const scroll = $("fig-scroll");
  const cv = $<HTMLCanvasElement>("fig-cv");
  const ctx = cv.getContext("2d")!;
  const pen = canvasPen(ctx);
  const line = $("fig-line");
  const readout = $("fig-readout");
  const note = $("fig-note");
  const zoomer = $("fig-zoom");
  const how = $("fig-how");
  const store = {
    get<T>(key: string, otherwise: T): T {
      try {
        const text = localStorage.getItem(`patinir.${key}.${project.title}`);
        return text ? (JSON.parse(text) as T) : otherwise;
      } catch {
        return otherwise;
      }
    },
    set(key: string, value: unknown): void {
      try {
        localStorage.setItem(`patinir.${key}.${project.title}`, JSON.stringify(value));
      } catch {
        /* a browser that keeps nothing: nothing is kept */
      }
    },
  };

  // ---- the place ------------------------------------------------------------------------------
  let gene = want.get("gene") ?? project.start.gene ?? store.get<string[]>("recent", [])[0] ?? "";
  // a figure the view keeps under a name (`figure=<name>`): the server knows what it says
  let named = want.get("figure") && want.get("figure") !== "1" ? want.get("figure")! : "";
  const asked1 = spans(want.get("stretches") ?? want.get("view"));
  /** the place as the page was opened on it: what its reset goes back to */
  let first: { gene: string; named: string; views: Span[]; context: Span | null; dna: Span[]; open: boolean } = {
    gene, named, views: asked1, context: spans(want.get("context"))[0] ?? null, dna: spans(want.get("dna")),
    open: want.get("mode") === "open" && !asked1.length,
  };
  let views = first.views.map((v) => [...v] as Span);
  let context: Span | null = first.context ? [...first.context] : null;
  let noDna = want.get("dna") === "none";
  let dna = first.dna.map((v) => [...v] as Span);
  /** a place given in the genome's own positions, until the server has counted it from the gene's start */
  let place1: string | null = null;
  // the gene's open stretches side by side: all of them are here, and a window along them is shown
  let open = first.open;
  let along: Span = [0, 0];
  let kept: Record<string, string> = {};
  for (const k of KEPT) if (want.get(k)) kept[k] = want.get(k)!;
  // how each track is drawn: what it is compared with, rows or bands, the change at which the colour is full
  const valued = project.tracks.filter((t) => t.groups?.length);
  const drawOf = (t: TrackInfo) => (t.draw ?? t.source?.draw ?? (t.groups.length > 8 ? "band" : "rows")) as string;
  const refs: Record<string, string> = Object.fromEntries(valued.map((t) => [t.id, t.axis ? "mean" : t.reference]));
  const draws: Record<string, string> = Object.fromEntries(valued.map((t) => [t.id, drawOf(t)]));
  const fulls: Record<string, string> = Object.fromEntries(valued.map((t) => [t.id, String(t.full_at && t.full_at > 1 ? t.full_at : 2)]));
  Object.assign(refs, perTrack(want.get("ref"), valued));
  Object.assign(draws, perTrack(want.get("draw"), valued));
  Object.assign(fulls, perTrack(want.get("scale"), valued));
  const byName = (name: string): MotifInfo | undefined =>
    project.motifs.find((m) => m.id === name) ?? project.motifs.find((m) => m.name.toLowerCase() === name.toLowerCase());
  let chosen = [...new Set((want.get("motifs")?.split(",") ?? store.get<string[] | null>("motifs", null) ?? project.start.motifs ?? [])
    .map((name) => byName(name)?.id).filter((id): id is string => !!id))];

  let model: Model | null = null;
  let layout: Layout | null = null;
  let asked = 0;
  let timer = 0;
  const packed = (values: Record<string, string>) => Object.entries(values).map(([id, v]) => `${id}:${v}`).join(";");

  const remember = () => {
    const p = new URLSearchParams({ gene });
    if (named) p.set("figure", named);
    if (open) p.set("mode", "open");
    else {
      if (views.length) p.set("view", told(views));
      if (context) p.set("context", told([context]));
    }
    if (dna.length || noDna) p.set("dna", dna.length ? told(dna) : "none");
    for (const [k, v] of Object.entries(kept)) p.set(k, v);
    const differs = (now: Record<string, string>, usual: (t: TrackInfo) => string) =>
      valued.filter((t) => now[t.id] !== usual(t)).map((t) => `${t.id}:${now[t.id]}`).join(";");
    const r = differs(refs, (t) => (t.axis ? "mean" : t.reference));
    const d = differs(draws, drawOf);
    const f = differs(fulls, (t) => String(t.full_at && t.full_at > 1 ? t.full_at : 2));
    if (r) p.set("ref", r);
    if (d) p.set("draw", d);
    if (f) p.set("scale", f);
    if (chosen.length) p.set("motifs", chosen.join(","));
    history.replaceState(null, "", `#${p.toString().replace(/%2C/g, ",").replace(/%3A/g, ":").replace(/%3B/g, ";").replace(/%2B/g, "+")}`);
  };
  const dark = () => {
    const theme = document.documentElement.dataset.theme;
    return theme === "dark" || (theme !== "light" && window.matchMedia?.("(prefers-color-scheme: dark)").matches);
  };
  const widthNow = () => {
    const width = Math.max(320, Math.round(scroll.clientWidth));
    return model ? drawingWidth(model, width) : width;
  };

  // ---- open stretches side by side: the window along them -------------------------------------
  const total = () => (model?.joined ? model.panels.reduce((u, [a, b]) => u + (b - a), 0) : 0);
  /** what of the open stretches the window along them shows */
  const shownOf = (): Span[] => {
    const out: Span[] = [];
    let cum = 0;
    for (const [a, b] of model!.panels) {
      const from = Math.max(along[0], cum);
      const to = Math.min(along[1], cum + (b - a));
      if (to - from >= 1) out.push([a + from - cum, a + to - cum]);
      cum += b - a;
    }
    return out;
  };
  /** the stretches as they first show: all of them when they fit at the scale, else those around the gene's start */
  const alongStart = (): Span => {
    const all = total();
    const fits = (widthNow() - 151) / OPEN_SCALE;
    if (all <= fits) return [0, all];
    let cum = 0;
    let start = 0;
    for (const [a, b] of model!.panels) {
      if (b >= 0) {
        start = cum + Math.max(0, -a);
        break;
      }
      cum += b - a;
    }
    const from = Math.max(0, Math.min(all - fits, start - fits / 2));
    return [from, from + fits];
  };

  /** How the drawing is asked for what is here now. */
  function saidNow(dens: number, dark_: boolean) {
    const same = !model!.joined && views.length === model!.panels.length;
    return {
      width: widthNow(), dens, palette: dark_ ? DARK : LIGHT,
      panels: model!.joined ? shownOf() : same ? views : undefined,
      context: same && model!.opens && context ? context : undefined,
      most: model!.joined && along[1] - along[0] >= total() - 1 ? OPEN_SCALE : undefined,
    };
  }
  /** Draw what is here now: the model as it was last read, at the stretches as they are now. */
  function paint(): void {
    if (!model) return;
    const width = widthNow();
    const ratio = Math.max(1, Math.min(3, window.devicePixelRatio || 1));
    const said = saidNow(ratio >= 1.5 ? 2 : 1, dark());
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
    const state = () => gene + named + open + told(views) + told(dna) + (context ? told([context]) : "");
    const sent = state();
    stage.dataset.busy = "true";
    try {
      const ratio = Math.max(1, Math.min(3, window.devicePixelRatio || 1));
      const raw = await get("model", {
        gene, figure: named, view: place1 ?? (open ? "" : told(views)), context: !open && context ? told([context]) : "",
        dna: noDna && !dna.length ? "none" : told(dna), ...kept, ref: packed(refs), draw: packed(draws), scale: packed(fulls), motifs: chosen.join(","),
        open: open ? "true" : "false", bins: Math.round(Math.max(480, widthNow()) * (ratio >= 1.5 ? 2 : 1)), pad: 0.5,
      });
      if (mine !== asked) return;
      const before = model;
      model = read(raw);
      place1 = null;
      // nothing moved while it was read: the place is what the server made of it (a named figure
      // says its own stretches; a piece its view no longer holds is gone)
      if (sent === state()) {
        if (model.joined) {
          views = [];
          context = null;
          if (!before?.joined || before.gene !== model.gene) along = alongStart();
        } else {
          views = model.panels.map((p) => [...p] as Span);
          context = model.opens ? ([...model.context] as Span) : null;
        }
        dna = model.pieces.map((q) => [q.from, q.to]);
      }
      if (gene !== model.gene) gene = model.gene;
      note.hidden = true;
      const recent = store.get<string[]>("recent", []).filter((g) => g !== model!.gene);
      store.set("recent", [model.gene, ...recent].slice(0, 8));
      paint();
      words();
      remember();
    } catch (error) {
      if (mine !== asked) return;
      note.hidden = false;
      note.textContent = error instanceof Error ? error.message : String(error);
    } finally {
      if (mine === asked) delete stage.dataset.busy;
    }
  }
  /** A move: drawn at once, and read behind it (open stretches are all here: nothing to read). */
  const moved = (ms = 90, read_ = true) => {
    paint();
    words();
    clearTimeout(timer);
    if (read_) timer = window.setTimeout(() => void fetchModel(), ms);
    else remember();
  };
  /** Go to a gene: its window, or a place in it (from, to; or the genome's own positions). */
  const go = (name: string, at?: Span | string): void => {
    gene = name;
    named = "";
    noDna = false;
    kept = {};
    open = false;
    views = Array.isArray(at) ? [at] : [];
    place1 = typeof at === "string" ? at : null;
    context = null;
    dna = [];
    first = { gene, named, views: views.map((v) => [...v] as Span), context: null, dna: [], open: false };
    hereChips([]);
    void fetchModel();
  };

  // ---- pointing at the drawing ----------------------------------------------------------------
  const at = (e: { clientX: number; clientY: number }) => {
    const r = cv.getBoundingClientRect();
    const k = layout ? layout.width / Math.max(1, r.width) : 1;
    return { x: (e.clientX - r.left) * k, y: (e.clientY - r.top) * k, k };
  };
  const hit = (x: number, y: number): Hit | null => {
    if (!layout) return null;
    const inside = (b: Placed) => x >= b.left && x <= b.right && y >= b.top && y <= b.bottom;
    for (const p of layout.pieces) if (inside(p)) return { kind: "piece", i: p.index, box: p };
    for (const [i, p] of layout.panels.entries()) if (inside(p)) return { kind: "panel", i, box: p };
    if (layout.context && !model?.joined && inside(layout.context)) return { kind: "context", i: 0, box: layout.context };
    return null;
  };
  /** the same part after a redraw */
  const again = (h: Hit): Hit | null => {
    if (!layout) return null;
    const box = h.kind === "context" ? layout.context : h.kind === "panel" ? layout.panels[h.i] : layout.pieces.find(p => p.index === h.i);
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
  /** the window along the open stretches: kept inside them */
  const setAlong = (a: number, b: number): void => {
    const all = total();
    const width = Math.max(200, Math.min(all, b - a));
    const mid = (a + b) / 2;
    let from = mid - width / 2;
    from = Math.max(0, Math.min(all - width, from));
    along = [from, from + width];
  };
  /** how many bases a unit of the drawing is, along the open stretches as they are shown */
  const perUnit = () => {
    const wide = layout!.panels.reduce((u, p) => u + (p.right - p.left), 0) || 1;
    return (along[1] - along[0]) / wide;
  };
  /** where along the open stretches a place of the drawing is */
  const alongAt = (x: number): number => {
    let cum = along[0];
    for (const p of layout!.panels) {
      if (x <= p.right) return cum + Math.max(0, Math.min(1, (x - p.left) / (p.right - p.left))) * (p.to - p.from);
      cum += p.to - p.from;
    }
    return along[1];
  };
  const joinedPanel = (h: Hit) => !!model?.joined && h.kind === "panel";
  const zoom = (h: Hit, f: number, x?: number): void => {
    if (joinedPanel(h)) {
      const c = x === undefined ? (along[0] + along[1]) / 2 : alongAt(x);
      setAlong(c - (c - along[0]) * f, c + (along[1] - c) * f);
      return;
    }
    const [a, b] = spanOf(h);
    const mid = x === undefined ? (a + b) / 2 : baseAt(h.box, x);
    put(h, mid - (mid - a) * f, mid + (b - mid) * f);
  };
  const shift = (h: Hit, units: number, from?: Span): void => {
    if (joinedPanel(h)) {
      const [a, b] = from ?? along;
      setAlong(a + units * perUnit(), b + units * perUnit());
      return;
    }
    const [a, b] = from ?? spanOf(h);
    const by = (units / (h.box.right - h.box.left)) * (b - a);
    put(h, a + by, b + by);
  };
  const reads = (h: Hit) => !joinedPanel(h);

  let howTimer = 0;
  stage.addEventListener("wheel", (e) => {
    const { x, y, k } = at(e);
    const h = hit(x, y);
    if (!h) return;
    if (e.ctrlKey || e.metaKey) {
      // Ctrl and the wheel, or a pinch on a trackpad: this part, around the pointer
      e.preventDefault();
      zoom(h, Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.01), x);
      moved(90, reads(h));
    } else if (Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      if (scroll.scrollWidth > scroll.clientWidth) return;
      // sideways: along this part
      e.preventDefault();
      shift(h, e.deltaX * k);
      moved(90, reads(h));
    } else {
      // up and down is the page's: say once in a while how a part is zoomed
      how.hidden = false;
      clearTimeout(howTimer);
      howTimer = window.setTimeout(() => (how.hidden = true), 1800);
    }
  }, { passive: false });

  // the − and + of the part under the pointer, at its top right (and × to close its bases)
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
    $("fig-close").hidden = h.kind !== "piece";
    zoomer.hidden = false;
    zoomer.style.left = `${r.left - s.left + h.box.right * k - zoomer.offsetWidth - 4}px`;
    zoomer.style.top = `${r.top - s.top + h.box.top * k + 4}px`;
  }
  for (const [id, f] of [["fig-out", ZOOM], ["fig-in", 1 / ZOOM]] as const)
    $(id).onclick = () => {
      if (!over) return;
      zoom(over, f);
      moved(0, reads(over));
    };
  $("fig-close").onclick = () => {
    if (over?.kind !== "piece") return;
    dna.splice(over.i, 1);
    noDna = !dna.length;
    place(null);
    hereChips([]);
    void fetchModel();
  };
  const onButtons = (e: Event) => !!(e.target as HTMLElement).closest?.(".fig-zoom");

  /** what a row holds at a place: its value, what it is compared with, and the change */
  const valuesAt = (h: Hit, rel: number, y: number): string => {
    if (!layout || !model || h.kind === "piece") return "";
    const row = layout.rows.find((q) => y >= q.top && y <= q.bottom && (h.kind === "context") === (q.what === "overview"));
    const t = row ? model.tracks.find((x) => x.id === row.track) : undefined;
    if (!row || !t) return row?.what === "sites" ? (model.sites.find((s) => s.id === row.track)?.name ?? "") : "";
    const panel = h.kind === "panel" ? model.panels.findIndex(([a, b]) => rel >= a - 1 && rel <= b + 1) : -1;
    const d: Stretch | null | undefined = h.kind === "context" ? t.over : t.panels?.[Math.max(0, panel)];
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
    const ri = t.compare === ABOVE ? Math.max(0, gi - 1) : groups.findIndex((g) => g.id === t.compare);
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
    drag = { h, x: e.clientX, k, start: [...(joinedPanel(h) ? along : spanOf(h))] as Span, moved: false };
    stage.setPointerCapture(e.pointerId);
    stage.classList.add("grab");
  });
  stage.addEventListener("pointermove", (e) => {
    const { x, y } = at(e);
    if (drag) {
      if (Math.abs(e.clientX - drag.x) > 3) drag.moved = true;
      if (drag.moved) {
        shift(drag.h, -(e.clientX - drag.x) * drag.k, drag.start);
        moved(60, reads(drag.h));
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
    const where = `${rel === 0 ? "the start" : `${rel > 0 ? "+" : "−"}${num(Math.abs(rel))} from the start`} · ${layout.chrom}:${num(layout.tss + layout.strand * rel)}`;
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
    // Shift-click adds another detail. A plain click moves the closest one.
    const candidates = layout.pieces.filter(p => p.panel === d.h.i);
    const distance = (p: Placed) => Math.abs(p.from + p.to - 2 * c);
    const had = e.shiftKey ? -1 : (candidates.sort((a, b) => distance(a) - distance(b))[0]?.index ?? -1);
    const width = had >= 0 ? dna[had][1] - dna[had][0] : Math.max(12, Math.min(80, Math.round((d.h.box.right - d.h.box.left) / 12)));
    const next: Span = [c - Math.floor(width / 2), c - Math.floor(width / 2) + width];
    if (had >= 0) dna[had] = next;
    else dna.push(next);
    hereChips([]);
    void fetchModel();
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
    zoom(h, 0.5, x);
    moved(0, reads(h));
  });

  // ---- what is said around the drawing --------------------------------------------------------
  function words(): void {
    const reset = $("fig-reset");
    reset.textContent = first.named || first.context || first.views.length > 1 ? "As the figure" : "The gene";
    for (const el of Array.from($("mode").children) as HTMLElement[]) el.setAttribute("aria-pressed", String((el.dataset.mode === "open") === open));
    $("show-field").hidden = !!named || (!open && (views.length > 1 || !!first.context));
    $("hint").textContent = open
      ? "Only the stretches around the gene where some group is open, side by side; the bands over the genes show where each lies. Drag to move along them; zoom with − and +, with Ctrl and the wheel, or with a pinch. Click a place and its bases open below."
      : "Each part is zoomed and moved on its own: the stretch above, each view and the bases. Drag a part to move it; zoom it with its − and +, with Ctrl and the wheel, or with a pinch. Click to see bases below or Shift-click to add a second sequence.";
    recents();
  }
  $("fig-reset").onclick = () => {
    gene = first.gene;
    named = first.named;
    noDna = false;
    open = first.open;
    views = first.views.map((v) => [...v] as Span);
    context = first.context ? ([...first.context] as Span) : null;
    dna = first.dna.map((v) => [...v] as Span);
    if (model?.joined && open) along = alongStart();
    void fetchModel();
  };
  for (const el of Array.from($("mode").children) as HTMLElement[])
    el.onclick = () => {
      const to = el.dataset.mode === "open";
      if (to === open) return;
      open = to;
      views = [];
      context = null;
      dna = [];
      hereChips([]);
      void fetchModel();
    };

  // ---- taking what is shown away: as a file, or as a figure a text can show ---------------------
  const save = (blob: Blob, name: string): void => {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    window.setTimeout(() => URL.revokeObjectURL(a.href), 2000);
  };
  $("save-png").onclick = () => {
    if (model) cv.toBlob((blob) => blob && save(blob, `${model!.gene}.png`), "image/png");
  };
  $("save-svg").onclick = async () => {
    if (!model) return;
    // the same drawing through the pen that writes SVG, on white, with its letters inside it
    const made = svgPen(pen.width, pixelsUrl);
    const laid = draw(made.pen, model, saidNow(2, false));
    save(new Blob([made.finish(laid.width, laid.height, await lettersCss())], { type: "image/svg+xml" }), `${model.gene}.svg`);
  };
  /** a stretch (from the gene's start) as the genome's own positions: what a figure is best told */
  const placeOf = ([a, b]: Span): string => {
    const m = model!;
    const [from, to] = m.strand === 1 ? [m.tss + a + 1, m.tss + b] : [m.tss - b + 2, m.tss - a + 1];
    return `${m.chrom}:${Math.round(from)}-${Math.round(to)}`;
  };
  /** What is shown now, as a figure a view's file can keep. */
  const figureNow = (): Record<string, unknown> => {
    const m = model!;
    const said: Record<string, unknown> = {};
    const label = (id: string) => m.tracks.find((t) => t.id === id)?.label ?? id;
    if (m.joined) {
      said.context = placeOf(m.window);
      said.views = shownOf().map(placeOf);
    } else {
      if (m.opens && context) said.context = placeOf(context);
      said.views = views.map(placeOf);
    }
    if (dna.length) said.dna = dna.map(placeOf);
    if (m.overview.length) said.overview = m.overview.map((row) => (row.length > 1 ? row.map(label) : label(row[0])));
    const shown = m.tracks.filter((t) => t.shown);
    if (shown.length < m.tracks.length) said.show = shown.map((t) => t.label);
    // the motifs whose sites are a row (chosen here, or said by the figure it was opened as), then those only on the bases
    const rowed = m.sites.map((x) => x.id);
    if (rowed.length) said.motifs = m.sites.map((x) => x.name);
    const only = m.logos.filter((l) => !rowed.includes(l.id)).map((l) => l.name);
    if (only.length) said.logos = only;
    if (m.effect) said.effect = true;
    if (m.proportional) said.proportional = true;
    return said;
  };
  $("keep-btn").onclick = () => {
    if (!model) return;
    const said = figureNow();
    if (window.self !== window.top) {
      // a host that keeps views (it knows the view's file): it asks for the name and keeps it
      window.parent.postMessage({ source: "patinir", kind: "keep-figure", gene: model.gene, figure: said }, "*");
      return;
    }
    $("kept-text").textContent = ["figures:", "  my-figure:", ...Object.entries(said).map(([k, v]) => `    ${k}: ${JSON.stringify(v)}`)].join("\n");
    $("kept").hidden = false;
  };
  $("kept-copy").onclick = () => void navigator.clipboard?.writeText($("kept-text").textContent ?? "");
  $("kept-close").onclick = () => ($("kept").hidden = true);

  // genes: go to one, and the ones looked at
  finder<Found>($<HTMLInputElement>("gene"), $("gene-menu"), (text) => get<Found[]>("search", { q: text }),
    (g) => `<span><em>${esc(g.name)}</em></span><small>${esc(g.chrom)}${g.tracks.length ? "" : " · no model"}</small>`,
    (g) => go(g.name));
  function recents(): void {
    const box = $("recent");
    box.innerHTML = "";
    for (const name of store.get<string[]>("recent", [])) {
      if (name === gene) continue;
      const b = document.createElement("button");
      b.type = "button";
      b.className = "chip";
      b.innerHTML = `<em>${esc(name)}</em>`;
      b.onclick = () => go(name);
      box.appendChild(b);
    }
  }

  // how each track is drawn: tracks of the same groups (two predictions for the same variants) are set together
  function references(): void {
    const box = $("refs");
    box.innerHTML = "";
    const same = (a: TrackInfo, b: TrackInfo) => !a.axis && !b.axis && a.groups.length === b.groups.length && a.groups.every((g, i) => g.id === b.groups[i].id);
    const led = new Map<string, TrackInfo[]>();
    for (const t of valued) {
      if (t.groups.length < 2 || t.axis) continue;  // one group, or an axis: nothing to choose
      const leader = valued.find((x) => led.has(x.id) && same(x, t));
      if (leader) led.get(leader.id)!.push(t);
      else led.set(t.id, [t]);
    }
    const all = valued.filter((t) => t.groups.length > 1 && !t.axis).length;
    for (const [id, with_] of led) {
      const t = with_[0];
      const tag = led.size > 1 || all > with_.length ? ` · ${esc(t.label)}` : "";
      const field = (label: string, control: HTMLElement) => {
        const f = document.createElement("div");
        f.className = "field";
        f.innerHTML = `<span class="lab">${label}${tag}</span>`;
        f.appendChild(control);
        box.appendChild(f);
      };
      const select = document.createElement("select");
      select.setAttribute("aria-label", `Compare with${tag}`);
      // with three groups or more, each can also be read against the one above it
      const above = t.groups.length > 2 ? [{ id: ABOVE, label: "The row above" }] : [];
      for (const g of [...t.groups, ...above, { id: "mean", label: "The mean of the groups" }]) select.add(new Option(g.label, g.id));
      select.value = refs[id];
      select.onchange = () => {
        for (const x of with_) refs[x.id] = select.value;
        void fetchModel();
      };
      field("Compare with", select);
      if (t.groups.length > 2) {
        // a row a group, or the compared group as a row and a thin band for each other
        const seg = document.createElement("div");
        seg.className = "seg";
        for (const [value, label] of [["rows", "Rows"], ["band", "Bands"]] as const) {
          const b = document.createElement("button");
          b.type = "button";
          b.textContent = label;
          b.setAttribute("aria-pressed", String(draws[id] === value));
          b.onclick = () => {
            for (const x of with_) draws[x.id] = value;
            for (const x of Array.from(seg.children)) x.setAttribute("aria-pressed", String(x === b));
            void fetchModel();
          };
          seg.appendChild(b);
        }
        field("Draw", seg);
      }
      // the change at which the colour is full: wider for changes that go far beyond twofold
      const pick = document.createElement("select");
      pick.setAttribute("aria-label", `Full colour at${tag}`);
      for (const n of [...new Set([2, 4, 8, 16, 32, Number(fulls[id])])].sort((a, b) => a - b)) pick.add(new Option(`${n}×`, String(n)));
      pick.value = fulls[id];
      pick.onchange = () => {
        for (const x of with_) fulls[x.id] = pick.value;
        void fetchModel();
      };
      field("Full colour at", pick);
    }
  }

  // motif sites: the chosen motifs as a row each over the views, and as logos on the bases
  function motifChips(): void {
    const box = $("motifs");
    box.innerHTML = "";
    for (const id of chosen) {
      const m = project.motifs.find((x) => x.id === id);
      if (!m) continue;
      const b = document.createElement("button");
      b.type = "button";
      b.className = "chip small";
      b.title = `${m.id}: take it away`;
      b.innerHTML = `${esc(m.name)}<span class="x" aria-hidden="true">×</span>`;
      b.onclick = () => {
        chosen = chosen.filter((x) => x !== id);
        store.set("motifs", chosen);
        motifChips();
        void fetchModel();
      };
      box.appendChild(b);
    }
  }
  const addMotif = (id: string): void => {
    if (chosen.includes(id)) return;
    chosen = [...chosen, id].slice(-12);
    store.set("motifs", chosen);
    motifChips();
    void fetchModel();
  };
  $("motif-field").hidden = !project.genome.sequence || !project.motifs.length;
  finder<MotifInfo>($<HTMLInputElement>("motif"), $("motif-menu"), (text) => {
    const q = text.toLowerCase();
    return project.motifs.filter((m) => m.name.toLowerCase().includes(q) || m.id.toLowerCase().includes(q))
      .sort((a, b) => Number(b.name.toLowerCase().startsWith(q)) - Number(a.name.toLowerCase().startsWith(q))).slice(0, 20);
  }, (m) => `<span>${esc(m.name)}</span><small>${esc(m.id)}</small>`, (m) => addMotif(m.id));
  /** every motif with a site in the bases shown: to add one from */
  function hereChips(found: { id: string; name: string }[]): void {
    const box = $("here");
    box.innerHTML = "";
    $("here-btn").hidden = !dna.length || !project.motifs.length;
    for (const m of found) {
      const b = document.createElement("button");
      b.type = "button";
      b.className = "chip small";
      b.textContent = m.name;
      b.setAttribute("aria-pressed", String(chosen.includes(m.id)));
      b.onclick = () => addMotif(m.id);
      box.appendChild(b);
    }
  }
  $("here-btn").onclick = async () => {
    const q = model?.pieces[0];
    if (!q) return;
    try {
      const found = await get<Record<string, { name: string; scores: number[] }>>("motifs", { chrom: q.chrom, start: q.start, end: q.end, ids: "*" });
      const best = (m: { scores: number[] }) => Math.max(...m.scores);
      hereChips(Object.entries(found).sort((a, b) => best(b[1]) - best(a[1])).map(([id, m]) => ({ id, name: m.name })));
      if (!Object.keys(found).length) $("here").innerHTML = `<span class="lab">No motif has a site in these bases</span>`;
    } catch (error) {
      $("here").innerHTML = `<span class="lab">${esc(error instanceof Error ? error.message : String(error))}</span>`;
    }
  };

  // ---- the largest changes in the genome ------------------------------------------------------
  let listed = 12;
  async function changes(): Promise<void> {
    const t = valued.find((x) => x.groups.length > 1 && Object.keys(x.chromosomes ?? {}).length);
    const box = $("changes");
    box.hidden = !t;
    if (!t) return;
    const group = $<HTMLSelectElement>("chg-group");
    const ref = $<HTMLSelectElement>("chg-ref");
    if (!group.options.length) {
      for (const g of t.groups) group.add(new Option(g.label, g.id));
      for (const g of [...t.groups, { id: "mean", label: "The mean of the groups" }]) ref.add(new Option(g.label, g.id));
      // along an axis: its high end against its low end
      const now = refs[t.id] ?? t.reference;
      ref.value = t.axis || now === ABOVE ? t.groups[0].id : now;
      group.value = t.axis ? t.groups[t.groups.length - 1].id : (t.groups.find((g) => g.id !== ref.value)?.id ?? t.groups[0].id);
      group.onchange = ref.onchange = () => {
        listed = 12;
        void changes();
      };
      $("chg-more").onclick = () => {
        listed += 24;
        void changes();
      };
    }
    const list = $("chg-list");
    if (group.value === ref.value) {
      list.innerHTML = `<div class="none">A group compared with itself has no changes.</div>`;
      $("chg-more").hidden = true;
      return;
    }
    try {
      const found = await get<Change[]>(`tracks/${encodeURIComponent(t.id)}/changes`, { group: group.value, reference: ref.value, limit: 200 });
      list.innerHTML = "";
      const pal = dark() ? DARK : LIGHT;
      for (const c of found.slice(0, listed)) {
        const b = document.createElement("button");
        b.type = "button";
        const times = c.fold >= 1 ? `${c.fold.toFixed(1)}× more open` : `${(1 / c.fold).toFixed(1)}× less open`;
        const strength = Math.min(1, Math.abs(Math.log2(c.fold)));
        const pole = c.fold < 1 ? pal.lo : pal.hi;
        const colour = `rgb(${pal.well.map((w, i) => Math.round(w + (pole[i] - w) * strength)).join(",")})`;
        b.innerHTML = `<i style="background:${colour}"></i><span class="g">${esc(c.gene || c.chrom)}</span><span class="f">${times}</span><span class="p">${esc(c.chrom)}:${num(c.at)}</span>`;
        b.title = `${c.chrom}:${num(c.start)}–${num(c.end)}`;
        b.onclick = () => {
          if (!c.gene) return;
          const pad = Math.max(2500, (c.end - c.start) * 3);
          // rows read against the one above already show this pair when it is two rows in a row
          const k = t.groups.findIndex((g) => g.id === group.value);
          const shows = refs[t.id] === ABOVE && k > 0 && t.groups[k - 1].id === ref.value;
          if (!t.axis && !shows) {
            refs[t.id] = ref.value;
            references();
          }
          go(c.gene, `${c.chrom}:${Math.max(1, c.start - pad)}-${c.end + pad}`);
          cv.scrollIntoView({ block: "nearest", behavior: "smooth" });
        };
        list.appendChild(b);
      }
      $("chg-more").hidden = found.length <= listed;
    } catch (error) {
      list.innerHTML = `<div class="none">${esc(error instanceof Error ? error.message : String(error))}</div>`;
    }
  }

  if ("ResizeObserver" in window) {
    let wide = scroll.clientWidth;
    new ResizeObserver(() => {
      if (Math.abs(scroll.clientWidth - wide) < 8) return;
      wide = scroll.clientWidth;
      moved(150);
    }).observe(scroll);
  }
  references();
  motifChips();
  hereChips([]);
  words();
  void changes();
  if (gene) void fetchModel();
  else {
    note.hidden = false;
    note.textContent = "Type a gene's name above to open its surroundings.";
  }
}
