// The one drawing of a place: a view or a figure, from what the server gathered (`api/model`,
// model.py), through a small pen. The page draws with it on a canvas; the same code makes the
// picture for a text with a pen that writes SVG. Nothing here knows a browser.
//
// A drawing opens out in steps: the genes over a stretch (with tracks as quiet rows), the views
// side by side fanning out of it, each track's rows in every view, and a piece of a view as its
// bases. Everything along the genome is in bases from the gene's start, in its direction.

export type Span = [number, number];
export type RGB = [number, number, number];
export interface Font { px: number; bold?: boolean; italic?: boolean }
export interface Pen {
  /** how wide a text is */
  width(text: string, font: Font): number;
  rect(x: number, y: number, w: number, h: number, fill: string): void;
  line(points: [number, number][], stroke: string, width: number): void;
  polygon(points: [number, number][], fill: string): void;
  /** the upper half of an ellipse around (cx, cy) */
  bow(cx: number, cy: number, rx: number, ry: number, stroke: string, width: number): void;
  dot(cx: number, cy: number, r: number, fill: string): void;
  /** a text whose baseline starts at (x, y) */
  text(x: number, y: number, text: string, font: Font, fill: string): void;
  /** a shape given in a box of 1 x 1 (SVG path data), drawn into the box (x, y, w, h) */
  shape(d: string, x: number, y: number, w: number, h: number, fill: string): void;
  /** pixels (RGBA, w x h of them) drawn into the box (x, y, dw, dh); smooth: blended when stretched */
  raster(rgba: Uint8ClampedArray, w: number, h: number, x: number, y: number, dw: number, dh: number, smooth?: boolean): void;
  /** draw only inside a box */
  clip(x: number, y: number, w: number, h: number, body: () => void): void;
}
export interface Palette { ink: RGB; ink2: RGB; ink3: RGB; paper: RGB; well: RGB; rule: RGB; lo: RGB; hi: RGB }
export const LIGHT: Palette = {
  ink: [24, 28, 33], ink2: [77, 86, 96], ink3: [138, 146, 155], paper: [255, 255, 255], well: [243, 244, 246],
  rule: [217, 221, 226], lo: [47, 111, 181], hi: [194, 65, 45],
};
export const DARK: Palette = {
  ink: [232, 236, 240], ink2: [176, 184, 193], ink3: [128, 137, 147], paper: [22, 25, 29], well: [33, 37, 43],
  rule: [58, 64, 72], lo: [86, 150, 222], hi: [226, 104, 82],
};

export interface Group { id: string; label: string; note?: string; cells?: number; position?: number }
/** what a track holds over a stretch (read a little beyond it): positions and positions x groups */
export interface Stretch {
  from: number; to: number; n: number; gap: number; at: Float32Array; open: Float32Array;
  m: number; changeAt: Float32Array | null; change: Float32Array | null;
  groups: number; top: Float32Array; mean: Float32Array; meanChange: Float32Array | null;
}
export interface Box {
  a: number; b: number; a1: number; b1: number; label: string; shade: number;
  /** a link: which way the change it stands for goes (-1 less, 1 more, 0 not said) */
  way?: number;
}
export interface Track {
  id: string; label: string; shown: boolean; kind: "values" | "boxes"; draw: string;
  groups?: Group[]; axis?: { label: string; low: string; high: string } | null; unit?: string;
  compare?: string; full?: number; high?: number; panels?: Stretch[]; over?: Stretch | null; items?: Box[];
}
export interface Gene {
  name: string; a: number; b: number; forward: boolean; opened: boolean; exons: Span[];
  /** where its other transcripts start */
  starts?: number[];
  /** the part of its exons that is read into protein (none: not a coding gene) */
  cds?: Span[];
  /** a transcript the view itself draws (one of the genome's, or an mRNA of its own): drawn
   *  before the genes around it, and a line of its own where they would lie over each other */
  said?: boolean;
  /** an mRNA of the view's own (from reads, a GTF of its own): named as given, not as a gene */
  own?: boolean;
}
export interface Piece {
  panel: number; from: number; to: number; letters: string; chrom: string; start: number; end: number;
  /** how much each base counts (a table of values per base): a row a track */
  values: { title: string; strongest: number; largest: number; tracks: { label: string; values: number[] }[] } | null;
}
export interface Model {
  gene: string; chrom: string; tss: number; strand: number; genome: string; window: Span; context: Span;
  opens: boolean; panels: Span[]; overview: string[][]; tracks: Track[]; genes: Gene[];
  marks: { a: number; b: number; label: string }[]; pieces: Piece[];
  changed: { name: string; at: Record<string, string>[] }[];
  on_pieces: { label: string; found: [number, number, string][][] }[];
  logos: { id: string; name: string; sites: [number, number][][]; chances: number[][] }[];
  effect: boolean; sequence: boolean;
  /** the views are the gene's open stretches, laid end to end */
  joined: boolean; proportional: boolean;
  /** the chosen motifs' sites over each view: [from, to, how strong (0 to 1)] */
  sites: { id: string; name: string; panels: [number, number, number][][] }[];
  /** where the bases that count are, over each view (0 to 1 a column) */
  counts: ({ from: number; to: number; title: string; values: number[] } | null)[];
  /** where a track's model put the gene's start, when not where the genome's genes put it */
  starts?: { at: number; label: string }[];
  /** the named regions (an enhancer, a promoter): drawn with their names in every drawing */
  regions?: { name: string; label: string; a: number; b: number }[];
}
export interface Placed { left: number; right: number; from: number; to: number; top: number; bottom: number }
export interface Layout {
  width: number; height: number; gene: string; chrom: string; tss: number; strand: number;
  panels: Placed[]; context: Placed | null; pieces: (Placed & { panel: number; index: number })[];
  rows: { track: string; group?: string; what?: string; top: number; bottom: number }[];
}
export interface How {
  width: number;
  /** pixels of the tracks a unit of the drawing (2 on a sharp screen and in a picture) */
  dens?: number;
  palette?: Palette;
  /** the stretches drawn now, when they are not (or no longer) the ones the model was read for */
  panels?: Span[];
  context?: Span;
  /** stretches laid end to end: the most a base may take (the scale stays put when they are few) */
  most?: number;
}

// ---- reading what the server sends ------------------------------------------------------------

const B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
const UN64 = new Uint8Array(128);
for (let i = 0; i < 64; i++) UN64[B64.charCodeAt(i)] = i;
function floats(text: string | null | undefined): Float32Array {
  if (!text) return new Float32Array(0);
  const pad = text.endsWith("==") ? 2 : text.endsWith("=") ? 1 : 0;
  const bytes = new Uint8Array((text.length / 4) * 3 - pad);
  for (let i = 0, o = 0; i < text.length; i += 4) {
    const n = (UN64[text.charCodeAt(i)] << 18) | (UN64[text.charCodeAt(i + 1)] << 12) | (UN64[text.charCodeAt(i + 2)] << 6) | UN64[text.charCodeAt(i + 3)];
    if (o < bytes.length) bytes[o++] = n >> 16;
    if (o < bytes.length) bytes[o++] = (n >> 8) & 255;
    if (o < bytes.length) bytes[o++] = n & 255;
  }
  return new Float32Array(bytes.buffer, 0, bytes.length >> 2);
}
/* eslint-disable @typescript-eslint/no-explicit-any */
function stretch(raw: any, groups: number): Stretch {
  const at = floats(raw.at);
  const open = floats(raw.open);
  const change = raw.change ? floats(raw.change) : null;
  const n = at.length;
  const top = new Float32Array(n);
  const mean = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    let most = 0;
    let sum = 0;
    for (let g = 0; g < groups; g++) {
      const v = open[i * groups + g];
      if (v > most) most = v;
      sum += v;
    }
    top[i] = most;
    mean[i] = sum / groups;
  }
  let meanChange: Float32Array | null = null;
  if (change) {
    const m = change.length / groups;
    meanChange = new Float32Array(m);
    for (let j = 0; j < m; j++) {
      let sum = 0;
      for (let g = 0; g < groups; g++) sum += change[j * groups + g];
      meanChange[j] = sum / groups;
    }
  }
  return { from: raw.from, to: raw.to, n, gap: raw.gap, at, open, m: change ? change.length / groups : 0,
    changeAt: raw.change_at ? floats(raw.change_at) : null, change, groups, top, mean, meanChange };
}
/** What `api/model` answered, with its numbers as arrays. */
export function read(raw: any): Model {
  const tracks: Track[] = raw.tracks.map((t: any) => t.kind !== "values" ? t : {
    ...t, panels: t.panels.map((p: any) => stretch(p, t.groups.length)), over: t.over ? stretch(t.over, t.groups.length) : null,
  });
  return { ...raw, tracks };
}
/* eslint-enable @typescript-eslint/no-explicit-any */

// ---- a track's columns ------------------------------------------------------------------------

interface Cols { has: Uint8Array; v: Float32Array; r: Float32Array; cv: Float32Array; cr: Float32Array }
/** Per column of a stretch (a..b in `cols` columns): a row's value and its reference's at the most
 *  open position, and both at the position where they differ most. `val`, `ref`: a position's value;
 *  `cval`, `cref`: the same on the positions kept for the change. Closer in than the points lie, the
 *  values are joined between two neighbours (never across a hole). */
function columns(d: Stretch, a: number, b: number, cols: number, val: (i: number) => number, ref: ((i: number) => number) | null,
  cval: ((j: number) => number) | null = null, cref: ((j: number) => number) | null = null, rank: Float32Array | null = null): Cols {
  const has = new Uint8Array(cols);
  const v = new Float32Array(cols);
  const r = new Float32Array(cols);
  const best = new Float32Array(cols).fill(-1);
  const k = cols / (b - a);
  const order = rank ?? d.top;
  for (let i = 0; i < d.n; i++) {
    const c = Math.floor((d.at[i] - a) * k);
    if (c < 0 || c >= cols || order[i] < best[c]) continue;
    best[c] = order[i];
    has[c] = 1;
    v[c] = val(i);
    r[c] = ref ? ref(i) : v[c];
  }
  const cv = v.slice();
  const cr = r.slice();
  if (cval && cref && d.changeAt && d.m) {
    const far = new Float32Array(cols).fill(-1);
    for (let j = 0; j < d.m; j++) {
      const c = Math.floor((d.changeAt[j] - a) * k);
      if (c < 0 || c >= cols) continue;
      const x = cval(j);
      const y = cref(j);
      const apart = Math.abs(x - y);
      if (apart < far[c]) continue;
      far[c] = apart;
      cv[c] = x;
      cr[c] = y;
    }
  } else if (ref) {
    const far = new Float32Array(cols).fill(-1);
    for (let i = 0; i < d.n; i++) {
      const c = Math.floor((d.at[i] - a) * k);
      if (c < 0 || c >= cols) continue;
      const x = val(i);
      const y = ref(i);
      const apart = Math.abs(x - y);
      if (apart < far[c]) continue;
      far[c] = apart;
      cv[c] = x;
      cr[c] = y;
    }
  }
  const reach = 2 * d.gap * k + 1;  // a level keeps one point a bin, anywhere in it: two lie up to two bins apart
  if (d.gap && reach > 1) {
    let last = -1;
    for (let c = 0; c < cols; c++) {
      if (!has[c]) continue;
      if (last >= 0 && c - last > 1 && c - last <= reach) {
        for (let x = last + 1; x < c; x++) {
          const w = (x - last) / (c - last);
          for (const arr of [v, r, cv, cr]) arr[x] = arr[last] * (1 - w) + arr[c] * w;
          has[x] = 1;
        }
      }
      last = c;
    }
  }
  return { has, v, r, cv, cr };
}

const LOG2 = Math.log(2);
const fold = (x: number, y: number, full: number) => Math.max(-1, Math.min(1, Math.log((x + 0.03) / (y + 0.03)) / LOG2 / (Math.log(full) / LOG2)));

/** A row as pixels: the compared shape pale, the change from it filled, the group's own line thin. */
function rowPixels(c: Cols, quiet: Float32Array, cols: number, th: number, most: number, isRef: boolean, full: number, pal: Palette, S: number): Uint8ClampedArray {
  const px = new Uint8ClampedArray(cols * th * 4);
  const [wr, wg, wb] = pal.well;
  for (let i = 0; i < px.length; i += 4) {
    px[i] = wr; px[i + 1] = wg; px[i + 2] = wb; px[i + 3] = 255;
  }
  const top = (value: number) => th - 1 - (Math.min(value, most) / most) * (th - 4 * S);
  const shade = isRef ? 0.14 : 0.07;
  const alpha = isRef ? 0.45 : 0.3;
  for (let x = 0; x < cols; x++) {
    if (!c.has[x]) continue;
    const yq = top(quiet[x]);
    for (let y = Math.max(0, Math.ceil(yq)); y < th; y++) {
      const o = (y * cols + x) * 4;
      px[o] = wr * (1 - shade) + pal.ink[0] * shade;
      px[o + 1] = wg * (1 - shade) + pal.ink[1] * shade;
      px[o + 2] = wb * (1 - shade) + pal.ink[2] * shade;
    }
    if (!isRef) {
      const ya = top(c.cv[x]);
      const yb = top(c.cr[x]);
      const lo = Math.min(ya, yb);
      const hi = Math.max(ya, yb);
      if (hi - lo >= 0.3 * S) {
        const t = fold(c.cv[x], c.cr[x], full);
        const strength = Math.abs(t) < 0.05 ? 0 : 0.55 + 0.45 * Math.abs(t);
        const pole = t < 0 ? pal.lo : pal.hi;
        for (let y = Math.max(0, Math.ceil(lo)); y <= Math.min(th - 1, Math.floor(hi)); y++) {
          const o = (y * cols + x) * 4;
          px[o] = wr + (pole[0] - wr) * strength;
          px[o + 1] = wg + (pole[1] - wg) * strength;
          px[o + 2] = wb + (pole[2] - wb) * strength;
        }
      }
    }
    const yl = top(c.v[x]);
    for (let y = Math.max(0, Math.ceil(yl - 0.5 * S)); y <= Math.min(th - 1, Math.floor(yl + 0.5 * S)); y++) {
      const o = (y * cols + x) * 4;
      px[o] = px[o] * (1 - alpha) + pal.ink[0] * alpha;
      px[o + 1] = px[o + 1] * (1 - alpha) + pal.ink[1] * alpha;
      px[o + 2] = px[o + 2] * (1 - alpha) + pal.ink[2] * alpha;
    }
  }
  return px;
}

// the four letters as shapes in a box of 1 x 1: a logo is the same wherever it is drawn
const LETTER: Record<string, string> = {
  A: "M0,1 L0.39,0 L0.61,0 L1,1 L0.78,1 L0.705,0.77 L0.295,0.77 L0.22,1 Z M0.355,0.59 L0.645,0.59 L0.5,0.17 Z",
  C: "M0.94,0.26 A0.5,0.5 0 1,0 0.94,0.74 L0.76,0.65 A0.3,0.31 0 1,1 0.76,0.35 Z",
  G: "M0.94,0.26 A0.5,0.5 0 1,0 0.94,0.74 L0.94,0.47 L0.52,0.47 L0.52,0.63 L0.76,0.63 L0.76,0.66 A0.3,0.31 0 1,1 0.76,0.35 Z",
  T: "M0,0 L1,0 L1,0.17 L0.61,0.17 L0.61,1 L0.39,1 L0.39,0.17 L0,0.17 Z",
};
const BASE: Record<string, RGB> = { A: [52, 152, 90], C: [47, 111, 181], G: [222, 150, 40], T: [200, 62, 62] };

const css = (c: RGB, alpha = 1) => (alpha >= 1 ? `rgb(${c[0]},${c[1]},${c[2]})` : `rgba(${c[0]},${c[1]},${c[2]},${alpha})`);
const dist = (rel: number): string => {
  if (Math.abs(rel) < 0.5) return "TSS";
  const kb = Math.abs(rel) / 1000;
  const n = (v: number) => String(Number(v.toPrecision(6)));
  return `${rel > 0 ? "+" : "−"}${kb >= 1000 ? `${n(kb / 1000)} Mb` : `${n(kb)} kb`}`;
};

const PANEL_GAP = 14;
const DNA_GAP = 8;

// Give each detail enough room to read its ruler and a short motif. The
// viewport scrolls, and an export uses the same full width as the canvas.
export function drawingWidth(m: Model, width: number): number {
  if (m.joined) return width;
  const n = m.panels.length;
  const extras = m.pieces.length - new Set(m.pieces.map(q => q.panel)).size;
  const fixed = 151 + (n - 1) * PANEL_GAP;
  const ordinary = Math.max(width, fixed + n * 112 + extras * (112 + DNA_GAP));
  if (!m.proportional || !n) return ordinary;
  // Make even the shortest span legible when feasible. Bound the total
  // canvas for extreme ratios, keeping one scale rather than inflating short peaks.
  const bp = m.panels.map(([a, b]) => b - a);
  const counts = bp.map(() => 0);
  for (const q of m.pieces) counts[q.panel]++;
  const pxPerBase = Math.max(...bp.map((size, i) => (96 + Math.max(0, counts[i] - 1) * (96 + DNA_GAP)) / size));
  return Math.max(ordinary, Math.min(15000, fixed + Math.ceil(pxPerBase * bp.reduce((s, v) => s + v, 0))));
}

/** Draw a place. Answers where its parts are (in the drawing's own units), for whoever points at it. */
export function draw(pen: Pen, m: Model, how: How): Layout {
  const pal = how.palette ?? LIGHT;
  const S = Math.max(1, Math.round(how.dens ?? 2));
  const W = drawingWidth(m, how.width);
  const G = W < 480 ? 96 : W < 620 ? 124 : 150;
  const total = W - G - 1;
  const between = PANEL_GAP;
  const spans = how.panels ?? m.panels;
  const [ca, cb] = how.context ?? m.context;

  /** a view: its stretch, where it is drawn, and which of the model's stretches holds it */
  interface P { a: number; b: number; x0: number; cols: number; of: number }
  const holds = (a: number, b: number): number => {
    let best = 0;
    let most = -Infinity;
    m.panels.forEach(([pa, pb], i) => {
      const shared = Math.min(b, pb) - Math.max(a, pa);
      if (shared > most) {
        most = shared;
        best = i;
      }
    });
    return best;
  };
  let P: P[];
  if (m.joined || m.proportional) {
    // open stretches end to end: each as wide as it is long, a narrow gap between two
    const gap = m.joined ? 5 : between;
    const sum = spans.reduce((u, [a, b]) => u + (b - a), 0) || 1;
    const k = Math.min((total - gap * (spans.length - 1)) / sum, how.most ?? Infinity);
    let x = G;
    P = spans.map(([a, b], i) => {
      const x0 = Math.round(x);
      x += (b - a) * k;
      const cols = Math.max(1, Math.round(x) - x0);
      const p = { a, b, x0, cols, of: m.joined ? holds(a, b) : i };
      x += gap;
      return p;
    });
  } else {
    // Split only the sequence row within a panel. Give panels with several
    // sequences extra space if equal columns would make the details illegible.
    const counts = spans.map(() => 0);
    for (const q of m.pieces) counts[q.panel]++;
    const available = total - (spans.length - 1) * between;
    const minimum = counts.map(n => Math.max(1, n) * (112 + DNA_GAP) - DNA_GAP);
    const spare = available - minimum.reduce((a, b) => a + b, 0);
    const equal = Math.max(...minimum) * spans.length <= available;
    let x = G;
    P = spans.map(([a, b], i) => {
      const cols = Math.floor(equal ? available / spans.length : minimum[i] + spare / spans.length);
      const p = { a, b, x0: x, cols, of: i };
      x += cols + between;
      return p;
    });
  }
  const C: P = { a: ca, b: cb, x0: G, cols: total, of: 0 };
  const xp = (p: P, rel: number) => p.x0 + ((rel - p.a) / (p.b - p.a)) * p.cols;
  const INK = css(pal.ink);
  const INK2 = css(pal.ink2);
  const INK3 = css(pal.ink3);
  const WELL = css(pal.well);
  const RULE = css(pal.rule);
  const f_name: Font = { px: 19, bold: true, italic: true };
  const f_small: Font = { px: 10.5 };
  const f_label: Font = { px: 12 };
  const f_num: Font = { px: 10 };
  const f_words: Font = { px: 9.5 };
  const f_over: Font = { px: 10.5, bold: true };
  const f_row: Font = { px: 10.5 };
  /** a text whose top is at y */
  const T = (x: number, y: number, text: string, font: Font, fill: string) => pen.text(x, y + font.px * 0.93, text, font, fill);
  // heights: a row, the band of an axis, a thin band, a row of the overview; a fan to the views, one to the bases
  const TH = 44;
  const BAND = 28;
  const SH = 9;
  const OH = 34;
  const FAN = 24;
  const PFAN = 20;
  const tracks = m.tracks.filter((t) => t.kind === "values" && t.shown);
  const several = tracks.length > 1;
  const byId = new Map(m.tracks.map((t) => [t.id, t]));

  /** A track's boxes over a panel and how high their row is: each box in the first of four lanes with
   *  room for it and its words; as arcs a bow from each stretch's start to its end; as points a pin. */
  type Put = { x0: number; x1: number; lane: number; label: string; shade: number; onLeft: boolean; tw: number; way?: number };
  /** how far a link's level is above the one under it: its line and its words on it */
  const LINK = 16;
  const placeBoxes = (t: Track, p: P): { placed: Put[]; h: number } => {
    const placed: Put[] = [];
    const edge = p.x0 + p.cols;
    const items = t.items ?? [];
    if (t.draw === "arcs" || t.draw === "points") {
      for (const it of items) {
        const tw = it.label ? pen.width(it.label, f_words) : 0;
        if (t.draw === "arcs" && it.b1 >= p.a && it.a1 <= p.b) placed.push({ x0: xp(p, it.a1), x1: xp(p, it.b1), lane: 0, label: it.label, shade: it.shade, onLeft: false, tw, way: it.way });
        else if (t.draw === "points" && (it.a1 + it.b1) / 2 >= p.a && (it.a1 + it.b1) / 2 <= p.b) {
          const x = xp(p, (it.a1 + it.b1) / 2);
          placed.push({ x0: x, x1: x, lane: 0, label: it.label, shade: it.shade, onLeft: tw > 0 && x + 6 + tw > edge, tw });
        }
      }
      if (t.draw !== "arcs") return { placed, h: 34 };
      // links: each a line on a level of its own, so no two lie over each other. The shortest
      // first, each on the lowest level free along its length: one inside another lies under it,
      // and its ends never cross the other's line.
      const levels: [number, number][][] = [];
      for (const q of [...placed].sort((u, w) => u.x1 - u.x0 - (w.x1 - w.x0))) {
        let level = levels.findIndex((taken) => taken.every(([a, b]) => q.x1 + 6 < a || q.x0 - 6 > b));
        if (level < 0) level = levels.length;
        (levels[level] ??= []).push([q.x0, q.x1]);
        q.lane = level;
      }
      return { placed, h: Math.max(1, Math.min(8, levels.length)) * LINK + 10 };
    }
    const ends: number[] = [];
    for (const it of items) {
      if (it.b < p.a || it.a > p.b) continue;
      const x0 = xp(p, Math.max(p.a, it.a));
      const x1 = Math.max(xp(p, Math.min(p.b, it.b)), x0 + 2);
      let words = it.label;
      let tw = words ? pen.width(words, f_words) : 0;
      // its words on its right when the panel has room there, else on its left; in a panel too
      // narrow for them on either side they are cut short, never drawn past its edge
      let onLeft = tw > 0 && x1 + 4 + tw > edge;
      let room = (onLeft ? x0 - p.x0 : edge - x1) - 4;
      if (tw > room && tw) {
        onLeft = x0 - p.x0 > edge - x1;
        room = (onLeft ? x0 - p.x0 : edge - x1) - 4;
        while (words.length > 1 && pen.width(`${words}…`, f_words) > room) words = words.slice(0, -1).trimEnd();
        words = words.length > 1 ? `${words}…` : "";
        tw = words ? pen.width(words, f_words) : 0;
      }
      const left = x0 - (onLeft ? tw + 4 : 0);
      const right = x1 + (tw && !onLeft ? tw + 4 : 0);
      let lane = ends.findIndex((e) => e + 4 <= left);
      if (lane < 0) lane = ends.length < 4 ? ends.length : ends.indexOf(Math.min(...ends));
      ends[lane] = right;
      placed.push({ x0, x1, lane, label: words, shade: it.shade, onLeft, tw });
    }
    return { placed, h: Math.max(1, ends.length) * 13 + 2 };
  };

  // ---- where everything goes ----------------------------------------------------------------
  let height = 64;
  // genes over the context (the view itself without one), in lanes, each with room for its name
  const f_gene: Font = { px: 10.5, italic: true };
  const f_geneBold: Font = { px: 10.5, bold: true, italic: true };
  // an mRNA the view says itself is no gene: its name is written upright
  const f_said: Font = { px: 10.5 };
  const f_saidBold: Font = { px: 10.5, bold: true };
  const fontOf = (g: Gene): Font => (g.own ? (g.opened ? f_saidBold : f_said) : g.opened ? f_geneBold : f_gene);
  const cx = (rel: number) => xp(C, rel);
  type Laid = { left: number; right: number; q0: number; q1: number; tx: number; text: string; g: Gene };
  const lanes: Laid[][] = [];
  // the transcripts the view names come first and each gets a lane of its own if it must: they
  // are what the drawing is about, the genes around them fill the lanes that are left
  const saidGenes = m.genes.filter((g) => g.said).length;
  const order = (g: Gene) => Number(g.opened) * 2 + Number(!!g.said);
  const first = [...m.genes].sort((u, w) => order(w) - order(u) || (u.said ? 0 : w.b - w.a - (u.b - u.a)));
  for (const g of first.slice(0, 60)) {
    const q0 = Math.max(G, cx(g.a));
    const q1 = Math.min(W - 1, cx(g.b));
    if (q1 < G || q0 > W - 1) continue;
    let text = g.forward ? `${g.name} →` : `← ${g.name}`;
    const tw = pen.width(text, fontOf(g));
    let tx = q0 - tw - 5 > G ? q0 - tw - 5 : q1 + 5;
    if (tx + tw > W) {
      tx = q0;
      text = "";
    }
    const left = Math.min(tx, q0) - 6;
    const right = Math.max(q1, tx + tw) + 6;
    const lane = lanes.find((l) => l.every((o) => right < o.left || left > o.right));
    if (lane) lane.push({ left, right, q0, q1, tx, text, g });
    else if (lanes.length < Math.max(3, Math.min(6, saidGenes + 1))) lanes.push([{ left, right, q0, q1, tx, text, g }]);
  }
  const geneY = height;
  height += Math.max(1, lanes.length) * 17 + 10;
  // the named regions: over the stretch above each is said with its name and what it is; in the
  // views it has its name
  const regs = m.regions ?? [];
  const regionTrack = (whole: boolean): Track => ({
    id: "regions", label: "Regions", shown: true, kind: "boxes", draw: "boxes",
    items: [...regs].sort((u, w) => u.a - w.a).map((r) => ({ a: r.a, b: r.b, a1: r.a, b1: r.b, shade: 1, label: whole && r.label ? `${r.name} · ${r.label}` : r.name })),
  });
  let regionsOver: { y: number; h: number; placed: Put[] } | null = null;
  if (m.opens && regs.length) {
    const { placed, h } = placeBoxes(regionTrack(true), C);
    regionsOver = { y: height, h, placed };
    height += h + 6;
  }

  // the overview: tracks over the context, a quiet row each
  type Over = { t: Track; y: number; h: number; boxes?: Put[]; more: Track[] };
  const over: Over[] = [];
  if (m.opens)
    for (const ids of m.overview) {
      const found = ids.map((id) => byId.get(id)).filter((t): t is Track => !!t);
      const t = found[0];
      if (!t) continue;
      if (t.kind === "boxes") {
        const { placed, h } = placeBoxes(t, C);
        over.push({ t, y: height, h, boxes: placed, more: [] });
        height += h + 6;
      } else if (t.over) {
        const more = found.slice(1, 3).filter((x) => x.kind === "values" && x.over);
        over.push({ t, y: height, h: more.length ? 58 : OH, more });
        height += (more.length ? 58 : OH) + 6;
      }
    }
  const fanY = height;
  // a view that shows named regions has them over it: a bar where each lies with its name on it
  // (and what it is, where there is room): the same name in every figure
  const headed = m.opens && !m.joined && P.some((p) => regs.some((r) => r.b >= p.a && r.a <= p.b));
  // the genes again, cut to each view, on the view's own ruler: close in, where a gene starts,
  // which exon each is and where it starts and stops being read into protein, named among the
  // ruler's distances (a name takes the place of a distance it would run into). A name goes
  // under the line when another name is in the way over it.
  // A transcript the view names, other than the one standing for the gene, lies on a line of its
  // own under the ruler's, named in the column of names: so two mRNAs of one gene are read apart.
  const stack = first.filter((g) => g.said && !g.opened).slice(0, 5);
  /** which line under the ruler's a transcript lies on in a view (0: the ruler's own) */
  const stackOf = (g: Gene): number => (g.said && !g.opened ? stack.indexOf(g) + 1 : 0);
  const LINE = 18;
  type Named = { x: number; tx: number; words: string; colour: string; font: Font; side: number };
  const landmarks = (p: P): Named[] => {
    const edge = p.x0 + p.cols;
    const said: [number, number][][] = [[], []];
    const out: Named[] = [];
    const name = (rel: number, words: string, colour: string, font: Font = f_words): void => {
      if (rel < p.a || rel > p.b) return;
      const x = xp(p, rel);
      const tw = pen.width(words, font);
      const tx = Math.min(edge - tw, Math.max(p.x0, x - tw / 2));
      const side = said.findIndex((taken) => !taken.some(([u, w]) => tx < w + 5 && tx + tw > u - 5));
      if (side < 0) return;
      said[side].push([tx, tx + tw]);
      out.push({ x, tx, words, colour, font, side });
    };
    for (const g of [...m.genes].sort((u, w) => Number(w.opened) - Number(u.opened))) {
      if (g.b < p.a || g.a > p.b || stackOf(g)) continue;  // a line of its own: named there
      const colour = g.opened ? INK : INK2;
      const whose = g.opened ? "" : `${g.name} `;
      name(g.forward ? g.a : g.b, `${whose}TSS`, colour, { px: 9.5, bold: true });
      if (g.cds?.length) {
        const from = Math.min(...g.cds.map((c) => c[0]));
        const to = Math.max(...g.cds.map((c) => c[1]));
        // where it starts and stops being read into protein, as people say them
        name(g.forward ? from : to, `${whose}AUG`, colour);
        name(g.forward ? to : from, `${whose}stop`, colour);
      }
      // which exon each is, over the part of it this view shows
      const exons = [...g.exons].sort((u, w) => (g.forward ? u[0] - w[0] : w[0] - u[0]));
      exons.forEach(([e0, e1], k) => {
        if (e1 < p.a || e0 > p.b) return;
        name((Math.max(p.a, e0) + Math.min(p.b, e1)) / 2, `${whose}exon ${k + 1}`, INK3);
      });
    }
    return out;
  };
  const cut = m.opens && !m.joined && P.some((p) => m.genes.some((g) => g.b >= p.a && g.a <= p.b));
  const cutNames = cut ? P.map(landmarks) : [];
  const under = cutNames.some((names) => names.some((q) => q.side === 1));
  // how many lines of transcripts any view holds under its ruler
  const deepest = cut
    ? Math.max(0, ...P.map((p) => Math.max(0, ...m.genes.filter((g) => g.b >= p.a && g.a <= p.b).map(stackOf))))
    : 0;
  // the fans from the context down to the views, and the views' own rulers (their line at vy)
  const vy = fanY + FAN + (headed ? 20 : 0) + (cut ? 22 : 20);
  const cutBottom = vy + deepest * LINE + (under ? 22 : 8);
  if (m.opens) height = cut ? cutBottom : vy + 6;

  type Plan = { t: Track; y: number; first: number; strips: number[]; sh: number; stacked: boolean };
  const plan: Plan[] = [];
  const f_track: Font = { px: 10.5, bold: true };
  /** what a track's colours say (legend): its words, left to right */
  const legendWords = (t: Track): [string, string, string, string] => {
    const groups = t.groups!;
    const full = t.axis ? 2 : t.full!;
    const name = t.compare === "mean" ? "the mean" : t.compare === "above" ? "the row above" : (groups.find((g) => g.id === t.compare) ?? groups[0]).label;
    return [t.axis ? `more open towards ${t.axis.low}` : `less than ${name}`, full === 2 ? "½×" : full === 4 ? "¼×" : full === 8 ? "⅛×" : `1/${full}×`,
      `${full}×`, t.axis ? `towards ${t.axis.high}` : "more"];
  };
  const legendWidth = (t: Track): number => {
    if (!t.axis && t.groups!.length < 2) return 0;
    const [left, less, more, right] = legendWords(t);
    return pen.width(left, f_small) + pen.width(less, f_num) + pen.width(more, f_num) + pen.width(right, f_small) + 70 + 24;
  };
  for (const t of tracks) {
    const groups = t.groups!;
    const n = groups.length;
    // a track's name and what its colours say share a line, unless the drawing is too narrow for both
    const stacked = several && pen.width(t.label, f_track) + legendWidth(t) + 14 > W;
    if (several) height += stacked ? 30 : 16;
    const item: Plan = { t, y: height, first: 0, strips: [], sh: SH, stacked };
    if (t.draw === "axis") height += TH + 5 + BAND + 8;
    else if (t.draw === "band") {
      item.first = Math.max(0, groups.findIndex((g) => g.id === t.compare));
      item.strips = groups.map((_g, i) => i).filter((i) => i !== item.first || t.compare === "mean");
      item.sh = n > 40 ? 5 : SH;
      height += TH + 5 + item.strips.length * (item.sh + (n > 40 ? 0 : 1)) + 8;
    } else height += n * (TH + 5);
    plan.push(item);
  }
  let regionsIn: { y: number; h: number; placed: Put[][] } | null = null;
  if (!headed && regs.length && P.some((p) => regs.some((r) => r.b >= p.a && r.a <= p.b))) {
    const per = P.map((p) => placeBoxes(regionTrack(false), p));
    regionsIn = { y: height, h: Math.max(...per.map((x) => x.h)), placed: per.map((x) => x.placed) };
    height += regionsIn.h + 6;
  }
  const boxPlan = m.tracks.filter((t) => t.kind === "boxes" && t.shown).map((t) => {
    const per = P.map((p) => placeBoxes(t, p));
    const h = Math.max(...per.map((x) => x.h));
    const item = { t, y: height, h, placed: per.map((x) => x.placed) };
    height += h + 6;
    return item;
  });
  // the chosen motifs' sites, a row a motif; where the bases that count are
  const sitePlan = m.sites.map((row) => {
    const item = { row, y: height };
    height += 13 + 4;
    return item;
  });
  const countsY = m.counts.length ? height : -1;
  if (m.counts.length) height += 12 + 5;
  /** the drawn view that shows a piece of bases (none when its view moved off it) */
  const viewOf = (q: Piece) => P.findIndex((p) => p.of === q.panel && q.from >= p.a - 0.5 && q.to <= p.b + 0.5);
  const pieces = m.pieces.filter((q) => viewOf(q) >= 0);
  const pieceP = pieces.map((q) => {
    const parent = P[viewOf(q)];
    const siblings = pieces.filter(other => other.panel === q.panel);
    const gap = Math.min(DNA_GAP, parent.cols / (2 * siblings.length));
    const slot = (parent.cols - gap * (siblings.length - 1)) / siblings.length;
    const start = parent.x0 + siblings.indexOf(q) * (slot + gap);
    // Keep short motifs near their genomic site in broad proportional panels.
    const cols = m.proportional ? Math.min(slot, (q.to - q.from) * 13) : slot;
    const centre = xp(parent, (q.from + q.to) / 2);
    return { parent, cols, x0: Math.max(start, Math.min(start + slot - cols, centre - cols / 2)) };
  });
  const pieceY = height;
  const perBase = pieces.find((q) => q.values)?.values ?? null;
  const IH = 30;
  if (pieces.length)
    height += PFAN + 20 + 22 + m.on_pieces.length * 17 + m.changed.length * 19 + 6 + m.logos.length * 26
      + (perBase ? 18 + perBase.tracks.length * IH : 0);
  height += 8;

  const rows: Layout["rows"] = [];
  const overRows: Layout["rows"] = [];

  // ---- the drawing ---------------------------------------------------------------------------
  pen.rect(0, 0, W, height, css(pal.paper));
  T(0, 1, m.gene, f_name, INK);
  const [lo, hi] = m.strand === 1 ? [m.tss + ca, m.tss + cb] : [m.tss - cb, m.tss - ca];
  T(0, 25, `${m.chrom}:${Math.trunc(lo).toLocaleString("en-US")}–${Math.trunc(hi).toLocaleString("en-US")} · ${m.genome} · in the direction of ${m.gene}`, f_small, INK3);

  /** what a track's colours say, at the right end of a line: compared with what, and the change at which the colour is full */
  const legend = (t: Track, y: number): void => {
    const groups = t.groups!;
    const full = t.axis ? 2 : t.full!;
    if (!t.axis && groups.length < 2) return;
    const [left, less, , right] = legendWords(t);
    let x = W - pen.width(right, f_small);
    T(x, y, right, f_small, INK2);
    x -= 6 + pen.width(`${full}×`, f_num);
    T(x, y, `${full}×`, f_num, INK3);
    x -= 6 + 70;
    const ramp = new Uint8ClampedArray(70 * 4);
    for (let i = 0; i < 70; i++) {
      const u = -1 + (2 * i) / 69;
      const pole = u < 0 ? pal.lo : pal.hi;
      for (let c = 0; c < 3; c++) ramp[i * 4 + c] = pal.well[c] + (pole[c] - pal.well[c]) * Math.abs(u);
      ramp[i * 4 + 3] = 255;
    }
    pen.raster(ramp, 70, 1, x, y + 3, 70, 7, true);
    x -= 6 + pen.width(less, f_num);
    T(x, y, less, f_num, INK3);
    x -= 6 + pen.width(left, f_small);
    T(x, y, left, f_small, INK2);
  };
  if (plan.length && !several) legend(plan[0].t, 6);

  /** a line over a panel with ticks, each with how far it is from the gene's start */
  const ruler = (y: number, p: P, taken: [number, number][] = [], up = 17): void => {
    const x0 = p.x0;
    const x1 = p.x0 + p.cols;
    pen.line([[x0, y], [x1, y]], RULE, 1);
    const span = p.b - p.a;
    const ticks = Math.max(2, Math.min(7, Math.floor(p.cols / 95)));
    const unit = 10 ** Math.floor(Math.log10(span / 4));
    const step = unit * ([1, 2, 5, 10, 20, 50, 100].find((k) => span / (k * unit) <= ticks) ?? 100);
    for (let tick = Math.ceil(p.a / step) * step; tick <= p.b; tick += step) {
      const x = xp(p, tick);
      const label = dist(tick);
      const lw = pen.width(label, f_num);
      const tx = Math.min(x1 - lw, Math.max(x0, x - lw / 2));
      // a name of the gene there says more than how far it is
      if (taken.some(([u, w]) => tx < w + 8 && tx + lw > u - 8)) continue;
      pen.line([[x, y - 4], [x, y]], INK3, 1);
      T(tx, y - up, label, f_num, label === "TSS" ? INK : INK3);
    }
  };
  /** a stretch opening out: from x0..x1 at y0 to x2..x3 at y1 */
  const fan = (x0: number, x1: number, y0: number, x2: number, x3: number, y1: number, alpha = 0.07): void => {
    const left: [number, number][] = [];
    const right: [number, number][] = [];
    for (let i = 0; i < 24; i++) {
      const t = i / 23;
      const e = t * t * (3 - 2 * t);
      left.push([x0 + (x2 - x0) * e, y0 + (y1 - y0) * t]);
      right.push([x1 + (x3 - x1) * e, y0 + (y1 - y0) * t]);
    }
    pen.polygon([...left, ...right.reverse()], css(pal.ink, alpha));
  };
  const ry = 60;
  ruler(ry, C);
  T(0, ry - 17, "from the start", f_small, INK3);

  // genes: the transcript as a line, its exons as boxes, its name beside it
  let named = false;  // a lane whose first name did not fit beside it says it in the names' column
  lanes.forEach((lane, li) => {
    const y = geneY + li * 17 + 8;
    const first = lane[0];
    if (first && !first.text && (first.g.said || first.g.opened)) {
      let text = first.g.name;
      while (text.length > 4 && pen.width(text, fontOf(first.g)) > G - 10) text = `${text.slice(0, -2).trimEnd()}…`;
      T(0, y - 7, text, fontOf(first.g), first.g.opened ? INK : INK2);
      named = named || li === 0;
    }
    for (const { q0, q1, tx, text, g } of lane) {
      const colour = g.opened ? INK : INK3;
      pen.line([[q0, y], [q1, y]], colour, 1);
      // an exon is a low box where it is not read into protein (UTR, or a gene that makes none)
      // and a tall one where it is coding
      const box = (r0: number, r1: number, tall: number): void => {
        const x0 = cx(r0);
        const x1 = cx(r1);
        if (x1 >= G && x0 <= W) pen.rect(Math.max(G, x0), y - tall / 2, Math.max(1, Math.min(W - 1, x1) - Math.max(G, x0)), tall, colour);
      };
      for (const [e0, e1] of g.exons) box(e0, e1, g.cds ? 4 : 8);
      for (const [c0, c1] of g.cds ?? []) box(c0, c1, 10);
      if (text) T(tx, y - 7, text, fontOf(g), g.opened ? INK : INK2);
      // its other starts: a short tick above its line for each of its other transcripts
      for (const s of g.starts ?? []) {
        const x = cx(s);
        if (x >= G && x <= W - 1) pen.line([[x, y - 7], [x, y - 2]], g.opened ? INK2 : INK3, 1);
      }
      // where a model of a track took the gene to start: a tick below the line, once a place
      if (g.opened) {
        const seen: number[] = [];
        for (const s of m.starts ?? []) {
          const x = cx(s.at);
          if (x < G || x > W - 1 || seen.some((o) => Math.abs(o - x) < 2)) continue;
          seen.push(x);
          pen.line([[x, y + 2], [x, y + 8]], css([120, 60, 150]), 1.5);
        }
      }
    }
  });
  if (lanes.length && !named) T(0, geneY + 1, "Genes", f_small, INK3);

  /** the value at about half a row's height, at its right end */
  const scaleMark = (y: number, most: number, th = TH): void => {
    const half = most * 0.5;
    const mag = half > 0 ? 10 ** Math.floor(Math.log10(half)) : 1;
    const nice = half > 0 ? ([5, 2, 1].find((k) => k * mag <= half) ?? 1) * mag : 0;
    const label = String(Number(nice.toPrecision(6)));
    T(W - 1 - pen.width(label, f_num) - 3, y + th - (nice / most) * (th - 4) - 12, label, f_num, INK3);
  };
  const row = (y: number, p: P, c: Cols, quiet: Float32Array, most: number, isRef: boolean, full: number, th = TH): void => {
    const w = p.cols * S;
    pen.raster(rowPixels(c, quiet, w, th * S, most, isRef, full, pal, S), w, th * S, p.x0, y, p.cols, th);
  };
  /** lines of words in the names' column, wrapped; answers where the next would go */
  const labels = (y: number, lines: [string, Font, string][], limit: number, indent = 0): number => {
    for (const [text, font, colour] of lines) {
      let line = "";
      for (const word of [...text.split(" "), null]) {
        if (word !== null && pen.width(`${line} ${word}`.trim(), font) <= G - 12 - indent) {
          line = `${line} ${word}`.trim();
          continue;
        }
        if (line && y <= limit) {
          T(indent, y, line, font, colour);
          y += Math.trunc(font.px * 1.25);
        }
        line = word ?? "";
      }
    }
    return y;
  };
  const boxesRow = (y: number, h: number, per: [P, Put[]][], kind: string): void => {
    for (const [p, placed] of per) {
      pen.rect(p.x0, y, p.cols, h, WELL);
      if (kind === "arcs" || kind === "points") {
        const base = y + h - 3;
        pen.clip(p.x0, y, p.cols, h, () => {
          for (const q of placed) {
            const ink = css(pal.ink, 0.4 + 0.5 * q.shade);
            if (kind === "arcs") {
              if (q.lane >= 8) continue;
              // a link: up from one place, along its level, down to the other, the corners rounded;
              // as thick as the change it stands for is large, blue for less and red for more
              const level = base - 9 - q.lane * LINK;
              const r = Math.max(0, Math.min(5, (q.x1 - q.x0) / 2, base - level));
              const colour = q.way ? css(q.way < 0 ? pal.lo : pal.hi, 0.6 + 0.4 * q.shade) : ink;
              const thick = 1 + 2.2 * q.shade;
              const path: [number, number][] = [[q.x0, base]];
              for (let i = 0; i <= 5; i++) {
                const u = (Math.PI / 2) * (i / 5);
                path.push([q.x0 + r - r * Math.cos(u), level + r - r * Math.sin(u)]);
              }
              for (let i = 0; i <= 5; i++) {
                const u = (Math.PI / 2) * (i / 5);
                path.push([q.x1 - r + r * Math.sin(u), level + r - r * Math.cos(u)]);
              }
              path.push([q.x1, base]);
              pen.line(path, colour, thick);
              for (const foot of [q.x0, q.x1]) pen.dot(foot, base, 2.2, colour);
              // its words on the line, over the part of it that is in view
              const from = Math.max(p.x0, q.x0 + r);
              const to = Math.min(p.x0 + p.cols, q.x1 - r);
              let words = q.label;
              while (words.length > 1 && pen.width(words, f_words) > to - from - 6) words = `${words.slice(0, -2).trimEnd()}…`;
              if (words.length > 1 && to - from > 24) {
                const tw = pen.width(words, f_words);
                T((from + to) / 2 - tw / 2, level - 12.5 - thick / 2, words, f_words, INK2);
              }
            } else {
              const top = base - (0.35 + 0.65 * q.shade) * (h - 12);
              pen.line([[q.x0, base], [q.x0, top]], ink, 1.2);
              pen.dot(q.x0, top, 3, ink);
              if (q.label) T(q.onLeft ? q.x0 - 6 - q.tw : q.x0 + 6, top - 6, q.label, f_words, INK2);
            }
          }
          pen.line([[p.x0, base], [p.x0 + p.cols, base]], css(pal.ink, 0.16), 1);
        });
        continue;
      }
      for (const q of placed) {
        const top = y + 2 + q.lane * 13;
        pen.rect(q.x0, top, q.x1 - q.x0, 10, css(pal.ink, 0.35 + 0.5 * q.shade));
        if (q.label) T(q.onLeft ? q.x0 - 4 - q.tw : q.x1 + 4, top - 1, q.label, f_words, INK2);
      }
    }
  };
  /** the top of a track's rows: its largest value in what is shown (a closed place is not drawn as noise) */
  const mostOf = (datas: Stretch[], panels: P[], high: number, val?: (d: Stretch, i: number) => number): number => {
    let most = 0;
    datas.forEach((d, k) => {
      const p = panels[k];
      for (let i = 0; i < d.n; i++) {
        if (d.at[i] < p.a || d.at[i] > p.b) continue;
        const v = val ? val(d, i) : d.top[i];
        if (v > most) most = v;
      }
    });
    return Math.max(most, high / 20) || 1;
  };
  /** which of a track's groups its rows are compared with, as a position's value */
  const shownAs = (t: Track, d: Stretch): { val: (i: number) => number; name: string } => {
    const groups = t.groups!;
    const at = groups.findIndex((g) => g.id === t.compare);
    if (t.axis || t.compare === "mean" || (at < 0 && t.compare !== "above")) return { val: (i) => d.mean[i], name: t.axis ? t.axis.label : "mean" };
    const gi = Math.max(0, at);
    return { val: (i) => d.open[i * d.groups + gi], name: groups[gi].label };
  };

  if (regionsOver) {
    boxesRow(regionsOver.y, regionsOver.h, [[C, regionsOver.placed]], "boxes");
    labels(regionsOver.y, [["Regions", f_over, INK2]], regionsOver.y + regionsOver.h - 13);
    overRows.push({ track: "regions", what: "overview", top: regionsOver.y, bottom: regionsOver.y + regionsOver.h });
  }
  // the overview's rows: what each track is compared with, over the whole context
  for (const item of over) {
    const { t, y, h } = item;
    if (item.boxes) {
      boxesRow(y, h, [[C, item.boxes]], t.draw);
      labels(y, [[t.label, f_over, INK2]], y + h - 13);
      overRows.push({ track: t.id, what: "overview", top: y, bottom: y + h });
      continue;
    }
    const d = t.over!;
    const own = shownAs(t, d);
    const rank = new Float32Array(d.n);
    for (let i = 0; i < d.n; i++) rank[i] = own.val(i);
    const most = mostOf([d], [C], t.high ?? 0, (_d, i) => rank[i]);
    const c = columns(d, C.a, C.b, C.cols * S, own.val, null, null, null, rank);
    row(y, C, c, c.v, most, true, 2, h);
    overRows.push({ track: t.id, what: "overview", top: y, bottom: y + h });
    if (!item.more.length) {
      scaleMark(y, most, h);
      labels(y + 2, [[t.label, f_over, INK2], [own.name, f_small, INK3]], y + h - 10);
      continue;
    }
    // the others over it as lines, each to its own top: where they agree, not how much they hold
    const keys: [string, string][] = [[t.label, INK3]];
    const tints: RGB[] = [[120, 60, 150], [20, 120, 110]];
    item.more.forEach((other, k) => {
      const d2 = other.over!;
      const o2 = shownAs(other, d2);
      const rank2 = new Float32Array(d2.n);
      for (let i = 0; i < d2.n; i++) rank2[i] = o2.val(i);
      const most2 = mostOf([d2], [C], other.high ?? 0, (_d, i) => rank2[i]);
      const c2 = columns(d2, C.a, C.b, C.cols, o2.val, null, null, null, rank2);
      let run: [number, number][] = [];
      for (let i = 0; i <= C.cols; i++) {
        if (i < C.cols && c2.has[i]) {
          run.push([C.x0 + i, y + (h - 1) - (Math.min(c2.v[i], most2) / most2) * (h - 4)]);
          continue;
        }
        if (run.length > 1) pen.line(run, css(tints[k], 0.9), 1.2);
        run = [];
      }
      keys.push([other.label, css(tints[k])]);
    });
    // each one's name in the words' own ink, its mark beside it in the colour it is drawn in
    let ky = y + 1;
    const f_key: Font = { px: 9.5 };
    keys.forEach(([words, colour], i) => {
      if (ky > y + h - 10) return;
      pen.rect(0, ky + 4, 7, i === 0 ? 4 : 2, colour);
      ky = labels(ky, [[words, f_key, INK2]], y + h - 10, 11);
    });
    labels(ky, [["each to its own top", f_key, INK3]], y + h - 10);
  }

  let contextBox: Placed | null = null;
  if (m.opens) {
    // where each view lies in its surroundings, opening out into its tracks below
    if (headed)
      for (const p of P) {
        const hy = fanY + FAN + 2;
        const f_head: Font = { px: 11, bold: true };
        let told = p.x0;  // where the words before these end
        for (const r of [...regs].sort((u, w) => u.a - w.a)) {
          if (r.b < p.a || r.a > p.b) continue;
          // where it lies, and its name on that (with what it is, as far as there is room)
          const x0 = xp(p, Math.max(p.a, r.a));
          const x1 = Math.max(xp(p, Math.min(p.b, r.b)), x0 + 2);
          pen.rect(x0, hy + 14, x1 - x0, 3, css(pal.ink, 0.7));
          const nw = pen.width(r.name, f_head);
          let what = r.label;
          const room = p.x0 + p.cols - told;
          while (what.length > 1 && nw + 6 + pen.width(what, f_small) > Math.min(room, Math.max(x1 - x0, 260))) what = `${what.slice(0, -2).trimEnd()}…`;
          if (what.length <= 1) what = "";
          const wide = nw + (what ? 6 + pen.width(what, f_small) : 0);
          const tx = Math.max(told, Math.min(p.x0 + p.cols - wide, (x0 + x1) / 2 - wide / 2));
          if (tx + nw > p.x0 + p.cols) continue;
          T(tx, hy, r.name, f_head, INK);
          if (what) T(tx + nw + 6, hy + 0.5, what, f_small, INK2);
          told = tx + wide + 10;
        }
      }
    for (const p of P) {
      const xa = Math.max(G, Math.min(W - 1, cx(p.a)));
      const xb = Math.max(Math.min(W - 1, Math.max(G, cx(p.b))), xa + 2);
      pen.rect(xa, ry, xb - xa, fanY - ry, css(pal.ink, 0.07));
      fan(xa, xb, fanY, p.x0, p.x0 + p.cols, fanY + FAN);
      if (!m.joined) {
        const names = cutNames[P.indexOf(p)] ?? [];
        ruler(vy, p, names.filter((q) => q.side === 0).map((q) => [q.tx, q.tx + pen.width(q.words, q.font)]), cut ? 21 : 17);
      }
      else {
        // end to end there is no room for a ruler each: where its middle lies, when it has room for that
        pen.line([[p.x0, vy], [p.x0 + p.cols, vy]], RULE, 1);
        const label = dist(Math.round((p.a + p.b) / 2 / 100) * 100);
        const lw = pen.width(label, f_num);
        if (lw + 6 <= p.cols) T(p.x0 + (p.cols - lw) / 2, vy - 15, label, f_num, INK3);
      }
    }
    contextBox = { left: G, right: G + total, from: ca, to: cb, top: 0, bottom: fanY };
  }
  if (cut) {
    const yl = vy;  // the gene's line is the ruler's; a named transcript lies under it
    const deep = yl + deepest * LINE;
    const cutY = vy - 20;
    P.forEach((p, k) => {
      pen.clip(p.x0, cutY - 2, p.cols, cutBottom - cutY + 2, () => {
        for (const g of [...m.genes].sort((u, w) => Number(w.opened) - Number(u.opened))) {
          if (g.b < p.a || g.a > p.b) continue;
          const y = yl + stackOf(g) * LINE;
          const colour = g.opened ? INK : INK3;
          pen.line([[xp(p, Math.max(p.a, g.a)), y], [xp(p, Math.min(p.b, g.b)), y]], colour, 1);
          const box = (r0: number, r1: number, tall: number): void => {
            if (r1 < p.a || r0 > p.b) return;
            const x0 = xp(p, Math.max(p.a, r0));
            pen.rect(x0, y - tall / 2, Math.max(1, xp(p, Math.min(p.b, r1)) - x0), tall, colour);
          };
          for (const [e0, e1] of g.exons) box(e0, e1, g.cds ? 5 : 9);
          for (const [c0, c1] of g.cds ?? []) box(c0, c1, 11);
          // its start, with the way it is read
          const tss = g.forward ? g.a : g.b;
          const way = g.forward ? 1 : -1;
          if (tss >= p.a && tss <= p.b) {
            const x = xp(p, tss);
            pen.line([[x, y - 9], [x + 8 * way, y - 9]], colour, 1);
            pen.polygon([[x + 12 * way, y - 9], [x + 7 * way, y - 12], [x + 7 * way, y - 6]], colour);
          }
        }
      });
      for (const q of cutNames[k]) {
        if (q.side === 0) {
          T(q.tx, cutY - 1, q.words, q.font, q.colour);
          pen.line([[q.x, yl - 9], [q.x, yl - 6]], q.colour, 1);
        } else {
          T(q.tx, deep + 10, q.words, q.font, q.colour);
          pen.line([[q.x, deep + 6], [q.x, deep + 10]], q.colour, 1);
        }
      }
    });
    // which line under the ruler is which mRNA, in the column of names
    const primary = first.find((g) => g.said && g.opened);
    for (const g of primary ? [primary, ...stack] : stack) {
      if (!P.some((p) => g.b >= p.a && g.a <= p.b)) continue;
      let text = g.name;
      while (text.length > 4 && pen.width(text, f_small) > G - 10) text = `${text.slice(0, -2).trimEnd()}…`;
      T(0, yl + stackOf(g) * LINE - 7, text, f_small, g.opened ? INK : INK2);
    }
    rows.push({ track: "genes", what: "genes", top: cutY - 2, bottom: cutBottom });
  }

  for (const item of plan) {
    const { t } = item;
    let y = item.y;
    const groups = t.groups!;
    const n = groups.length;
    const datas = P.map((p) => t.panels![p.of]);
    const full = t.full!;
    const most = mostOf(datas, P, t.high ?? 0);
    const colourRef = Math.max(most, (t.high ?? 0) / 3);
    if (several) {
      T(0, y - (item.stacked ? 29 : 15), t.label, f_track, INK2);
      legend(t, y - 16);
    }
    /** the group a row is compared with, as a position's value (on the positions kept for the landscape and for the change) */
    const reference = (d: Stretch, gi: number): { ref: (i: number) => number; cref: ((j: number) => number) | null } => {
      if (t.compare === "mean") return { ref: (i) => d.mean[i], cref: d.meanChange ? (j) => d.meanChange![j] : null };
      const at = t.compare === "above" ? Math.max(0, gi - 1) : Math.max(0, groups.findIndex((g) => g.id === t.compare));
      return { ref: (i) => d.open[i * n + at], cref: d.change ? (j) => d.change![j * n + at] : null };
    };
    const of = (d: Stretch, gi: number) => (i: number) => d.open[i * n + gi];
    const cof = (d: Stretch, gi: number) => (d.change ? (j: number) => d.change![j * n + gi] : null);
    const strip = (yy: number, gi: number, sh: number): void => {
      P.forEach((p, k) => {
        const d = datas[k];
        const w = p.cols * S;
        const r = reference(d, gi);
        const c = columns(d, p.a, p.b, w, of(d, gi), r.ref, cof(d, gi), r.cref);
        const px = new Uint8ClampedArray(w * 4);
        for (let x = 0; x < w; x++) {
          const dd = fold(c.cv[x], c.cr[x], full);
          const strength = Math.abs(dd) * Math.min(1, Math.max(c.cv[x], c.cr[x]) / (0.12 * colourRef)) * c.has[x];
          const pole = dd < 0 ? pal.lo : pal.hi;
          for (let q = 0; q < 3; q++) px[x * 4 + q] = pal.well[q] + (pole[q] - pal.well[q]) * strength;
          px[x * 4 + 3] = 255;
        }
        pen.raster(px, w, 1, p.x0, yy, p.cols, sh);
      });
    };

    if (t.draw === "axis") {
      rows.push({ track: t.id, what: "trend", top: y, bottom: y + TH });
      rows.push({ track: t.id, what: "band", top: y + TH + 5, bottom: y + TH + 5 + BAND });
      const by = y + TH + 5;
      const where = groups.map((g, i) => g.position ?? i);
      P.forEach((p, k) => {
        const d = datas[k];
        const w = p.cols * S;
        const c = columns(d, p.a, p.b, w, of(d, n - 1), of(d, 0), cof(d, n - 1), cof(d, 0));
        const quiet = columns(d, p.a, p.b, w, (i) => d.mean[i], null).v;
        row(y, p, c, quiet, most, false, full);
        const per = groups.map((_g, gi) => columns(d, p.a, p.b, w, of(d, gi), (i) => d.mean[i]));
        const mean = per[0].r;
        const bh = BAND * S;
        const px = new Uint8ClampedArray(w * bh * 4);
        for (let yy = 0; yy < bh; yy++) {
          const pos = where[0] + ((where[n - 1] - where[0]) * yy) / (bh - 1);
          let lower = 0;
          while (lower < n - 2 && where[lower + 1] <= pos) lower++;
          const wgt = (pos - where[lower]) / Math.max(where[lower + 1] - where[lower], 1e-9);
          for (let x = 0; x < w; x++) {
            const value = per[lower].v[x] * (1 - wgt) + per[lower + 1].v[x] * wgt;
            const dd = fold(value, mean[x], 2);
            const strength = Math.abs(dd) * Math.min(1, Math.max(value, mean[x]) / (0.12 * colourRef)) * per[0].has[x];
            const pole = dd < 0 ? pal.lo : pal.hi;
            const o = (yy * w + x) * 4;
            for (let q = 0; q < 3; q++) px[o + q] = pal.well[q] + (pole[q] - pal.well[q]) * strength;
            px[o + 3] = 255;
          }
        }
        pen.raster(px, w, bh, p.x0, by, p.cols, BAND);
      });
      scaleMark(y, most);
      labels(y + 3, [[t.axis!.label, f_label, INK], [`from ${t.axis!.low} to ${t.axis!.high}`, f_small, INK3]], y + TH);
      T(0, by, t.axis!.low, f_small, INK2);
      T(0, by + BAND - 13, t.axis!.high, f_small, INK2);
      continue;
    }
    if (t.draw === "band") {
      const g0 = item.first;
      rows.push({ track: t.id, group: groups[g0].id, top: y, bottom: y + TH });
      P.forEach((p, k) => {
        const d = datas[k];
        const c = columns(d, p.a, p.b, p.cols * S, of(d, g0), null, cof(d, g0), null);
        row(y, p, { ...c, cv: c.v, cr: c.v, r: c.v }, c.v, most, true, full);
      });
      scaleMark(y, most);
      labels(y + 3, [[groups[g0].label, f_label, INK], [groups[g0].note ?? "", f_small, INK3]], y + TH);
      let yy = y + TH + 5;
      for (const gi of item.strips) {
        strip(yy, gi, item.sh);
        rows.push({ track: t.id, group: groups[gi].id, top: yy, bottom: yy + item.sh });
        if (item.sh >= 8) {
          let text = groups[gi].label;
          while (text.length > 4 && pen.width(text, f_words) > G - 8) text = `${text.slice(0, -2).trimEnd()}…`;
          T(0, yy - 1, text, f_words, INK2);
        }
        yy += item.sh + (n > 40 ? 0 : 1);
      }
      continue;
    }
    groups.forEach((g, gi) => {
      rows.push({ track: t.id, group: g.id, top: y, bottom: y + TH });
      const isRef = t.compare === "above" ? gi === 0 : g.id === t.compare;
      P.forEach((p, k) => {
        const d = datas[k];
        const r = reference(d, gi);
        const c = columns(d, p.a, p.b, p.cols * S, of(d, gi), r.ref, cof(d, gi), r.cref);
        row(y, p, c, isRef ? c.v : c.r, most, isRef, full);
        if (m.effect && !isRef) {
          // how much this row holds in this view against what it is compared with
          let mine = 0;
          let theirs = 0;
          for (let i = 0; i < d.n; i++) {
            if (d.at[i] < p.a || d.at[i] > p.b) continue;
            mine += d.open[i * n + gi];
            theirs += r.ref(i);
          }
          if (theirs > 0) {
            const change = 100 * (mine / theirs - 1);
            // to the percent; nearly all gone is not all gone: −99.6 %, never a rounded −100 %
            const digits = Math.abs(change) >= 99.5 && Math.abs(change) < 100 ? 1 : 0;
            const said = `${change >= 0.5 ? "+" : change <= -0.5 ? "−" : ""}${Math.abs(change).toFixed(digits)} %`;
            const f_said: Font = { px: 10.5, bold: true };
            T(p.x0 + p.cols - pen.width(said, f_said) - (k === P.length - 1 ? 22 : 5), y + 3, said, f_said, INK2);
          }
        }
      });
      scaleMark(y, most);
      const against = t.compare === "mean" ? "the mean" : t.compare === "above" ? groups[Math.max(0, gi - 1)].label : (groups.find((x) => x.id === t.compare)?.label ?? "");
      const count = g.note || (g.cells != null ? `${g.cells.toLocaleString("en-US")} cells` : "");
      labels(y + 3, [[g.label, f_label, INK], [count, f_small, INK3], [isRef || t.compare !== "above" ? "" : `vs ${against}`, f_small, INK3]], y + TH - 8);
      y += TH + 5;
    });
  }

  if (regionsIn) {
    boxesRow(regionsIn.y, regionsIn.h, P.map((p, k) => [p, regionsIn!.placed[k]]), "boxes");
    labels(regionsIn.y, [["Regions", f_label, INK]], regionsIn.y + regionsIn.h - 13);
    rows.push({ track: "regions", what: "regions", top: regionsIn.y, bottom: regionsIn.y + regionsIn.h });
  }
  for (const item of boxPlan) {
    boxesRow(item.y, item.h, P.map((p, k) => [p, item.placed[k]]), item.t.draw);
    labels(item.y, [[item.t.label, f_label, INK]], item.y + item.h - 13);
    rows.push({ track: item.t.id, what: item.t.draw, top: item.y, bottom: item.y + item.h });
  }

  for (const { row: sites, y } of sitePlan) {
    for (const p of P) {
      pen.rect(p.x0, y, p.cols, 13, WELL);
      pen.clip(p.x0, y, p.cols, 13, () => {
        for (const [a, b, strong] of sites.panels[p.of] ?? []) {
          if (b < p.a || a > p.b) continue;
          const x0 = xp(p, a);
          pen.rect(x0, y + 2, Math.max(1.5, xp(p, b) - x0), 9, css(pal.ink, 0.3 + 0.6 * strong));
        }
      });
    }
    labels(y, [[sites.name, f_row, INK2]], y + 2);
    rows.push({ track: sites.id, what: "sites", top: y, bottom: y + 13 });
  }
  if (countsY >= 0) {
    // where the bases that count are: darker where a base counts for more
    for (const p of P) {
      const found = m.counts[p.of];
      pen.rect(p.x0, countsY, p.cols, 12, WELL);
      if (!found) continue;
      const n = found.values.length;
      pen.clip(p.x0, countsY, p.cols, 12, () => {
        for (let i = 0; i < n; i++) {
          if (found.values[i] < 0.08) continue;
          const a = found.from + ((found.to - found.from) * i) / n;
          const b = found.from + ((found.to - found.from) * (i + 1)) / n;
          if (b < p.a || a > p.b) continue;
          pen.rect(xp(p, a), countsY + 1, Math.max(1, xp(p, b) - xp(p, a)), 10, css(pal.ink, Math.min(1, found.values[i] / 0.7)));
        }
      });
    }
    labels(countsY - 1, [["Bases that count", f_row, INK2]], countsY + 2);
    rows.push({ track: "", what: "counts", top: countsY, bottom: countsY + 12 });
  }

  // marked stretches: a light band over every track, its words above the first
  if (m.marks.length && rows.length) {
    const top = Math.min(...rows.map((r) => r.top));
    const bottom = Math.max(...rows.map((r) => r.bottom));
    const f_mark: Font = { px: 10, bold: true };
    for (const p of P)
      for (const mk of m.marks) {
        if (mk.b < p.a || mk.a > p.b) continue;
        const x0 = xp(p, Math.max(p.a, mk.a));
        const x1 = Math.max(xp(p, Math.min(p.b, mk.b)), x0 + 2);
        pen.rect(x0, top, x1 - x0, bottom - top, "rgba(214,150,20,0.18)");
        pen.line([[x0, top], [x0, bottom]], "rgba(170,110,0,0.6)", 1);
        pen.line([[x1, top], [x1, bottom]], "rgba(170,110,0,0.6)", 1);
        if (mk.label) {
          const tw = pen.width(mk.label, f_mark);
          const tx = Math.min(p.x0 + p.cols - tw, Math.max(p.x0, (x0 + x1) / 2 - tw / 2));
          pen.rect(tx - 2, top - 13, tw + 4, 12, css(pal.paper, 0.85));
          T(tx, top - 13, mk.label, f_mark, "rgb(130,84,0)");
        }
      }
  }

  const pieceBoxes: Layout["pieces"] = [];
  if (pieces.length && rows.length) {
    const top = Math.min(...rows.map((r) => r.top));
    const ySeq = pieceY + PFAN + 18;
    const wide = pieces.map((q, k) => pieceP[k].cols / (q.to - q.from));
    pieces.forEach((q, k) => {
      const p = pieceP[k];
      const n = q.to - q.from;
      const cw = wide[k];
      const xa = xp(p.parent, q.from);
      const xb = Math.max(xp(p.parent, q.to), xa + 2);
      pen.rect(xa, top, xb - xa, pieceY - top, css(pal.ink, 0.06));
      fan(xa, xb, pieceY, p.x0, p.x0 + p.cols, pieceY + PFAN);
      const ticks = Math.max(2, Math.min(9, Math.floor(p.cols / 75)));
      const every = [10, 20, 50, 100, 200].find((k2) => n / k2 <= ticks) ?? 200;
      let last = -Infinity;
      for (let r = Math.ceil(q.from / every) * every; r < q.to; r += every) {
        const x = p.x0 + (r - q.from + 0.5) * cw;
        pen.line([[x, ySeq - 4], [x, ySeq]], INK3, 1);
        const label = r === 0 ? "TSS" : `${r > 0 ? "+" : "−"}${Math.abs(r).toLocaleString("en-US")}`;  // to the base: these are bases
        const lw = pen.width(label, f_num);
        const tx = Math.min(p.x0 + p.cols - lw, Math.max(p.x0, x - lw / 2));
        if (tx >= last + 4 && lw <= p.cols) {
          T(tx, ySeq - 17, label, f_num, INK3);
          last = tx + lw;
        }
      }
      pieceBoxes.push({ panel: viewOf(q), index: m.pieces.indexOf(q), left: p.x0, right: p.x0 + p.cols, from: q.from, to: q.to, top: pieceY, bottom: height });
    });
    const cell = (k: number, i: number, yy: number, letter: string, strong: boolean): void => {
      const cw = wide[k];
      const x0 = pieceP[k].x0;
      const colour = BASE[letter] ?? pal.ink3;
      pen.rect(x0 + i * cw, yy, Math.max(0.5, cw - 1), 18, css(colour, strong ? 0.41 : 0.165));
      if (cw >= 3.8) {
        const font: Font = { px: Math.min(13, cw * 1.25), bold: true };
        const lw = pen.width(letter, font);
        pen.text(x0 + i * cw + (cw - 1 - lw) / 2, yy + 9 + font.px * 0.36, letter, font, strong ? INK : css(colour));
      }
    };
    let y = ySeq;
    pieces.forEach((q, k) => [...q.letters].forEach((letter, i) => cell(k, i, y, letter, false)));
    T(0, y + 2, "Sequence", f_row, INK2);
    y += 22;
    // motifs as logos under the bases they match: a letter as tall as it is certain there
    const LH = 22;
    const name = (text: string) => (pen.width(text, f_row) < G - 8 ? text : `${text.slice(0, 18)}…`);
    for (const logo of m.logos) {
      T(0, y + LH / 2 - 7, name(logo.name), f_row, INK2);
      const width = logo.chances.length;
      pieces.forEach((q, k) => {
        const p = pieceP[k];
        for (const [start, on] of logo.sites[m.pieces.indexOf(q)] ?? []) {
          for (let j = 0; j < width; j++) {
            const raw = on === 1 ? logo.chances[j] : [...logo.chances[width - 1 - j]].reverse();
            const chance = raw.map((c) => Math.max(1e-6, Math.min(1, c)));
            const sum = chance.reduce((u, w) => u + w, 0);
            let certain = 2;
            for (let c = 0; c < 4; c++) {
              chance[c] /= sum;
              certain += (chance[c] * Math.log(chance[c])) / LOG2;  // bits: 2 when one base only
            }
            let yy = y + LH;
            for (const c of [0, 1, 2, 3].sort((u, w) => chance[u] - chance[w])) {
              const tall = ((chance[c] * certain) / 2) * LH;
              if (tall < 0.5) continue;
              pen.shape(LETTER["ACGT"[c]], p.x0 + (start + j) * wide[k], yy - tall, Math.max(0.5, wide[k] - 0.5), tall, css(BASE["ACGT"[c]]));
              yy -= tall;
            }
          }
        }
      });
      y += LH + 4;
    }
    for (const found of m.on_pieces) {
      T(0, y, name(found.label), f_row, INK2);
      pieces.forEach((q, k) => {
        const p = pieceP[k];
        const right = p.x0 + p.cols;
        let told = p.x0;  // where the words before these end: words under neighbours never touch
        for (const [i0, i1, words] of found.found[m.pieces.indexOf(q)] ?? []) {
          const x0 = p.x0 + i0 * wide[k];
          const x1 = p.x0 + (i1 + 1) * wide[k] - 1;
          pen.rect(x0, y + 2, x1 - x0, 3, css(pal.ink, 0.78));
          if (!words) continue;
          const lw = pen.width(words, f_num);
          const tx = Math.max(told, Math.min(right - lw, (x0 + x1) / 2 - lw / 2));
          if (tx + lw > right) continue;  // no room left beside its neighbours' words: the bar alone
          T(tx, y + 5, words, f_num, INK2);
          told = tx + lw + 5;
        }
      });
      y += 17;
    }
    for (const change of m.changed) {
      let text = change.name;
      while (text.length > 4 && pen.width(text, f_row) > G - 8) text = `${text.slice(0, -2).trimEnd()}…`;
      T(0, y + 2, text, f_row, INK2);
      pieces.forEach((q, k) => {
        for (const [i, letter] of Object.entries(change.at[m.pieces.indexOf(q)] ?? {})) cell(k, Number(i), y, letter, true);
      });
      y += 19;
    }
    if (perBase) {
      // how much each base counts: its letter as tall as that, upside down under the line when it
      // counts against; the tallest letter of what is shown fills the row, unless it counts for little
      let tallest = perBase.strongest * 0.12;
      for (const q of pieces) for (const t of q.values?.tracks ?? []) for (const v of t.values) tallest = Math.max(tallest, Math.abs(v));
      T(G + 2, y + 2, `${perBase.title} · tallest letter here: ${Math.round((tallest / perBase.largest) * 100)}% of the strongest base`, f_row, INK3);
      y += 18;
      perBase.tracks.forEach((track, ti) => {
        const mid = y + (IH - 2) * 0.62;
        T(0, y + 6, name(track.label), f_row, INK2);
        pieces.forEach((q, k) => {
          const p = pieceP[k];
          pen.rect(p.x0, y, p.cols, IH - 2, WELL);
          pen.line([[p.x0, mid], [p.x0 + p.cols, mid]], css(pal.ink3, 0.45), 1);
          const values = q.values?.tracks[ti]?.values ?? [];
          for (let i = 0; i < values.length; i++) {
            const tall = (values[i] / tallest) * (IH - 2) * 0.58;
            if (Math.abs(tall) < 0.7) continue;
            const letter = q.letters[i];
            // against: under the line, the letter upside down (a negative height turns it over)
            pen.shape(LETTER[letter] ?? LETTER.A, p.x0 + i * wide[k], tall > 0 ? mid - tall : mid - tall, Math.max(0.5, wide[k] - 0.5), tall > 0 ? tall : tall, css(BASE[letter] ?? pal.ink3));
          }
        });
        y += IH;
      });
    }
  }

  const tracksTop = m.opens ? fanY : 0;
  return {
    width: W, height, gene: m.gene, chrom: m.chrom, tss: m.tss, strand: m.strand,
    panels: P.map((p) => ({ left: p.x0, right: p.x0 + p.cols, from: p.a, to: p.b, top: tracksTop, bottom: pieceY })),
    context: contextBox, pieces: pieceBoxes, rows: [...rows, ...overRows],
  };
}
