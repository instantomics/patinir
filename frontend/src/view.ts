/**
 * The drawing: a stretch of a chromosome as a stack of tracks on one canvas, on one x axis.
 *
 * Positions are counted from the gene the viewer was opened on, in that gene's direction
 * (`rel`): before the gene is negative whichever strand it is on, and the axis runs on along
 * the whole chromosome.
 *
 * What matters in a row is the **change**: where a group is more or less open than the group it
 * is compared with. The filled difference carries the colour and the weight; the landscape
 * itself is a pale shape and a hairline.
 */
import type { TrackInfo } from "./api";

/** What was read of a track for a stretch: positions on the axis and a value a group at each. */
export interface Field {
  /** 0: the model's own values; else the width in bp of the bins it was read at */
  level: number;
  r0: number;
  r1: number;
  step: number;
  at: Float64Array;
  values: Float32Array[];
  /** per position: the most open group, and the groups' mean as ChromatinHD takes it (of the logs) */
  mx: Float32Array;
  mean: Float32Array;
}
export interface TrackState {
  info: TrackInfo;
  /** the stretch in view, at the zoom it was read for */
  field: Field | null;
  /** the opened gene's own window, the model's values */
  own: Field | null;
  /** per group, where on the axis its sequence differs from the genome's (a variant's edits) */
  marks?: Record<string, number[]>;
}
export interface Gene {
  name: string;
  start: number;
  end: number;
  exons: [number, number][];
  cds: [number, number][];
  forward: boolean;
  focus: boolean;
}
export interface Sites {
  id: string;
  name: string;
  width: number;
  at: number[];
  score: number[];
  lo: number;
  hi: number;
}
export interface Scene {
  /** the whole chromosome on the axis, and the opened gene's window */
  extent: [number, number];
  window: [number, number];
  tracks: TrackState[];
  genes: Gene[];
  genesNote: string;
  motifs: Sites[];
  motifsNote: string;
  /** per track, the group the others are compared with, or "mean" */
  ref: Record<string, string>;
  /** per track: a row a group, or the compared group as a row and a thin colour band for each other */
  draw: Record<string, "rows" | "band">;
  /** per track: the change, as a ratio, at which the colour is full (2: twice or half) */
  full: Record<string, number>;
  /** marked stretches of the axis, each with a few words */
  marks?: { a: number; b: number; label: string }[];
  /** tracks of boxes: stretches of the axis with a few words each (peaks, elements) */
  boxes?: { id: string; label: string; draw?: string | null; items: { a: number; b: number; label: string; shade: number }[] }[];
  mode: "whole" | "open";
  v0: number;
  v1: number;
  /** in the stretches view: what is in view, counted along the open stretches laid end to end */
  u0: number;
  u1: number;
  hover: number | null;
  windows: [number, number][];
  /** the middle of the piece whose DNA is shown under the tracks, and how many bases that is */
  piece: number | null;
  pieceBases: number;
  /** where the bases that count are, over a stretch of the axis: 0 to 255 a bin */
  importance: { r0: number; r1: number; values: Uint8Array } | null;
}
export interface Seg {
  a: number;
  b: number;
  x0: number;
  x1: number;
  /** where its left end lies on the axis that is zoomed and moved (the stretches end to end) */
  u: number;
}
export interface Layout {
  segs: Seg[];
  /** the thin bands: which group of which track lies between which heights */
  strips: { track: string; gi: number; y0: number; y1: number }[];
  /** the tracks of boxes: where each box is drawn */
  boxes: { id: string; label: string; y0: number; y1: number; placed: { x0: number; x1: number; y: number; label: string }[] }[];
  W: number;
  tx0: number;
  tx1: number;
  ramp: string[];
  /** where the motifs' button goes, above their rows */
  cfgY: number;
  cfgX: number;
  cfgIcon: boolean;
}

export const X = (s: Seg, p: number) => s.x0 + ((p - s.a) / (s.b - s.a)) * (s.x1 - s.x0);
export const P = (s: Seg, x: number) => s.a + ((x - s.x0) / (s.x1 - s.x0)) * (s.b - s.a);

const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
const MONO = 'ui-monospace, "SF Mono", "Cascadia Mono", Menlo, Consolas, monospace';
const F = (weight: number, px: number, italic = false) => `${italic ? "italic " : ""}${weight} ${px}px ${SANS}`;
const FM = (px: number) => `400 ${px}px ${MONO}`;
const GENE_ROWS = 4;

/** Compared with "above": each group with the one drawn above it, so a row shows what changed
 *  since the row before (a knock-out from the control, then its rescue from the knock-out). */
export const ABOVE = "above";
/** A row that is compared with nothing: the group the others are compared with, or the top row. */
export function isReference(info: TrackInfo, ref: string | undefined, gi: number): boolean {
  return ref === ABOVE ? gi === 0 : info.groups[gi]?.id === ref;
}
/** What the group of row ``gi`` is compared with at each position. */
export function refValues(f: Field, info: TrackInfo, ref: string | undefined, row = 0): Float32Array {
  if (ref === "mean") return f.mean;
  if (ref === ABOVE) return f.values[Math.max(0, row - 1)];
  const gi = info.groups.findIndex((g) => g.id === ref);
  return f.values[gi < 0 ? 0 : gi];
}
/** The position of a field nearest to a place, if one is near enough to stand for it. */
export function nearest(f: Field, rel: number, reach: number): number {
  let lo = 0;
  let hi = f.at.length - 1;
  if (hi < 0) return -1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (f.at[mid] < rel) lo = mid + 1;
    else hi = mid;
  }
  const best = lo > 0 && Math.abs(f.at[lo - 1] - rel) < Math.abs(f.at[lo] - rel) ? lo - 1 : lo;
  return Math.abs(f.at[best] - rel) <= reach ? best : -1;
}
/** How many times more (or less) open: 0 to 64, 32 is the same, full colour at 2-fold. */
export function rampIndex(v: number, r: number, full = 2): number {
  const t = Math.log2((v + 0.03) / (r + 0.03)) / Math.log2(full);
  return Math.round((Math.max(-1, Math.min(1, t)) + 1) * 32);
}

/** The stretches of the opened gene's window where some group of some track is open. */
export function openWindows(scene: Scene): [number, number][] {
  const [e0, e1] = scene.window;
  const pad = 400;
  const join = 1000;
  const runs: [number, number][] = [[-1000, 1000]];
  for (const t of scene.tracks) {
    const f = t.own;
    if (!f || !f.at.length) continue;
    let top = 0;
    for (let i = 0; i < f.mx.length; i++) if (f.mx[i] > top) top = f.mx[i];
    const cut = Math.max(0.6, 0.2 * top);
    let s = -1;
    for (let i = 0; i < f.at.length; i++) {
      const on = f.mx[i] >= cut;
      if (on && s < 0) s = i;
      if (s >= 0 && (!on || i === f.at.length - 1)) {
        runs.push([f.at[s] - pad, f.at[on ? i : i - 1] + pad]);
        s = -1;
      }
    }
  }
  runs.sort((a, b) => a[0] - b[0]);
  const out: [number, number][] = [];
  for (const r of runs) {
    const a = Math.max(e0, r[0]);
    const b = Math.min(e1, r[1]);
    if (b <= a) continue;
    const last = out[out.length - 1];
    if (last && a - last[1] < join) last[1] = Math.max(last[1], b);
    else out.push([a, b]);
  }
  return out;
}

/** A distance from the gene's start, as a ruler says it: +12.5 kb, −3 Mb. */
export function dist(p: number, step: number): string {
  if (Math.abs(p) < 0.5) return "TSS";
  const sign = p < 0 ? "−" : "+";
  if (step >= 100_000) {
    const v = Math.abs(p) / 1e6;
    return `${sign}${v.toFixed(step >= 1e6 ? 0 : 1)} Mb`;
  }
  let digits = step >= 1000 ? 0 : step >= 100 ? 1 : step >= 10 ? 2 : 3;
  const v = Math.abs(p) / 1000;
  if (step >= 1000 && v !== Math.round(v)) digits = 1;
  return `${sign}${v.toFixed(digits)} kb`;
}
function niceStep(raw: number): number {
  let unit = 10;
  for (;;) {
    for (const m of [1, 2, 5]) if (m * unit >= raw) return m * unit;
    unit *= 10;
  }
}
function niceValue(v: number): number {
  const p = Math.pow(10, Math.floor(Math.log10(v)));
  const m = v / p;
  return (m >= 5 ? 5 : m >= 2 ? 2 : 1) * p;
}
function rgb(hex: string): number[] {
  const h = hex.replace("#", "");
  return [0, 2, 4].map((i) => parseInt(h.substring(i, i + 2), 16));
}
const mix = (a: number[], b: number[], t: number) =>
  `rgb(${[0, 1, 2].map((i) => Math.round(a[i] + (b[i] - a[i]) * t)).join(",")})`;

function segments(scene: Scene, x0: number, x1: number): Seg[] {
  if (scene.mode === "whole") return [{ a: scene.v0, b: scene.v1, x0, x1, u: scene.v0 }];
  // the part in view of the open stretches laid end to end
  const gap = 5;
  const pieces: { a: number; b: number; u: number }[] = [];
  let cum = 0;
  for (const r of scene.windows) {
    const a = Math.max(scene.u0, cum);
    const b = Math.min(scene.u1, cum + r[1] - r[0]);
    if (b > a) pieces.push({ a: r[0] + a - cum, b: r[0] + b - cum, u: a });
    cum += r[1] - r[0];
  }
  const k = (x1 - x0 - gap * (pieces.length - 1)) / Math.max(1, scene.u1 - scene.u0);
  let x = x0;
  return pieces.map((p) => {
    const s = { a: p.a, b: p.b, x0: x, x1: x + (p.b - p.a) * k, u: p.u };
    x = s.x1 + gap;
    return s;
  });
}

function wrap(ctx: CanvasRenderingContext2D, text: string, width: number, font: string): string[] {
  ctx.font = font;
  const lines: string[] = [];
  let line = "";
  for (const word of text.split(" ")) {
    const t = line ? `${line} ${word}` : word;
    if (line && ctx.measureText(t).width > width) {
      lines.push(line);
      line = word;
    } else line = t;
  }
  if (line) lines.push(line);
  return lines;
}

/** Per column of a segment: the landscape (at the column's most open position) and the change
 *  (at the position where this group differs most from the one it is compared with). */
function columns(f: Field, s: Seg, cols: number, val: Float32Array, ref: Float32Array) {
  const out = {
    has: new Uint8Array(cols), v: new Float32Array(cols), r: new Float32Array(cols),
    cv: new Float32Array(cols), cr: new Float32Array(cols),
  };
  const bp = (s.b - s.a) / cols;
  const n = f.at.length;
  let i = 0;
  while (i < n && f.at[i] < s.a) i++;
  for (let k = 0; k < cols; k++) {
    const pb = s.a + (k + 1) * bp;
    let open = -1;
    let change = -1;
    let most = -1;
    for (; i < n && f.at[i] < pb; i++) {
      if (open < 0 || f.mx[i] > f.mx[open]) open = i;
      const d = Math.abs(val[i] - ref[i]);
      if (d > most) {
        most = d;
        change = i;
      }
    }
    if (open >= 0) {
      out.has[k] = 1;
      out.v[k] = val[open];
      out.r[k] = ref[open];
      out.cv[k] = val[change];
      out.cr[k] = ref[change];
    } else if (f.level === 0 && i > 0 && i < n && f.at[i] - f.at[i - 1] <= 1.5 * f.step) {
      // closer than the model's own step: between two of its values
      const t = (pb - bp / 2 - f.at[i - 1]) / (f.at[i] - f.at[i - 1]);
      out.has[k] = 1;
      out.v[k] = out.cv[k] = val[i - 1] * (1 - t) + val[i] * t;
      out.r[k] = out.cr[k] = ref[i - 1] * (1 - t) + ref[i] * t;
    }
  }
  return out;
}

export function draw(cv: HTMLCanvasElement, stage: HTMLElement, scene: Scene): Layout | null {
  const ctx = cv.getContext("2d");
  const W = stage.clientWidth;
  if (!ctx || !W) return null;
  const css = getComputedStyle(document.documentElement);
  const v = (name: string) => css.getPropertyValue(name).trim();
  const C = {
    ink: v("--ink"), ink2: v("--ink-2"), ink3: v("--ink-3"), rule: v("--rule"), well: v("--well"),
    panel: v("--panel"), lo: v("--lo"), hi: v("--hi"),
    base: { A: v("--a"), C: v("--c"), G: v("--g"), T: v("--t") } as Record<string, string>,
  };
  const lo = rgb(C.lo);
  const well = rgb(C.well);
  const hi = rgb(C.hi);
  const ramp: string[] = [];
  for (let i = 0; i <= 64; i++) {
    const t = i / 32 - 1;
    ramp.push(Math.abs(t) < 0.05 ? C.well : mix(well, t < 0 ? lo : hi, 0.55 + 0.45 * Math.abs(t)));
  }

  const narrow = W < 560;
  // bands are named in the margin, one line each: wider when there is room for it
  const banded = scene.tracks.some((t) => scene.draw[t.info.id] === "band" && !t.info.axis && t.info.groups.length > 2);
  const G = narrow ? 0 : banded && W >= 700 && !scene.tracks.some((t) => scene.draw[t.info.id] === "band" && t.info.groups.length > 40) ? 200 : 124;
  const tx0 = G;
  const tx1 = W - 1;
  const open = scene.mode === "open";
  const top: Seg = open
    ? { a: scene.window[0], b: scene.window[1], x0: tx0, x1: tx1, u: 0 }
    : { a: scene.v0, b: scene.v1, x0: tx0, x1: tx1, u: scene.v0 };
  const segs = segments(scene, tx0, tx1);
  const TH = narrow ? 62 : 72;
  const MH = 17;
  const several = scene.tracks.length > 1;
  const showGenes = scene.genes.length > 0 || !!scene.genesNote;

  // where everything goes, top to bottom
  let y = 26;
  const ruler = { y: 0, h: 26 };
  const genes = { y, h: scene.genes.length ? GENE_ROWS * 18 + 8 : showGenes ? 24 : 0 };
  y += genes.h;
  const rib = { y, h: open ? 34 : 0 };
  y += open ? 34 : 8;
  // gi -1: the trend of a track whose groups are steps along an axis
  const rows: { t: TrackState; gi: number; y: number; isRef: boolean }[] = [];
  const strips: { t: TrackState; gi: number; y: number }[] = [];
  // a band is tall enough to be named in the margin; from forty groups on they are thinner, so
  // all of them are seen together, and named under the pointer
  const most_ = Math.max(0, ...scene.tracks.map((t) => (scene.draw[t.info.id] === "band" ? t.info.groups.length : 0)));
  const SH = most_ > 40 ? 5 : 12;
  const SG = most_ > 40 ? 0 : 1;
  const bands: { t: TrackState; y: number }[] = [];
  const BAND = 40;
  const titles: { t: TrackState; y: number }[] = [];
  for (const t of scene.tracks) {
    if (several) {
      titles.push({ t, y });
      y += 18;
    }
    if (t.info.axis) {
      rows.push({ t, gi: -1, y, isRef: false });
      y += TH + 6;
      bands.push({ t, y });
      y += BAND + 8;
    } else if (scene.draw[t.info.id] === "band" && t.info.groups.length > 2) {
      // the compared group as a row, each other group as a thin band of its change under it
      const refId = scene.ref[t.info.id];
      const first = Math.max(0, t.info.groups.findIndex((g) => g.id === refId));
      rows.push({ t, gi: first, y, isRef: true });
      y += TH + 5;
      t.info.groups.forEach((_g, gi) => {
        if (gi === first && refId !== "mean") return;
        strips.push({ t, gi, y });
        y += SH + SG;
      });
      y += 8;
    } else t.info.groups.forEach((_g, gi) => {
      rows.push({ t, gi, y, isRef: isReference(t.info, scene.ref[t.info.id], gi) });
      y += TH + 8;
    });
    y += 2;
  }
  // tracks of boxes: each box in the first of four lanes with room for it and its words (on
  // its right; on its left where the stretch ends)
  const BH = 13;
  const boxRows = (scene.boxes ?? []).map((bx) => {
    const placed: { x0: number; x1: number; lane: number; label: string; shade: number; tw: number; onLeft: boolean }[] = [];
    const ends: number[] = [];
    // as arcs (a bow from a stretch's start to its end) or points (a pin at its middle): one row
    const kind = bx.draw === "arcs" || bx.draw === "points" ? bx.draw : "boxes";
    if (kind !== "boxes") {
      const row = { bx, y, lanes: 2, h: 34, kind, placed };
      y += 34 + 6;
      return row;
    }
    ctx.font = F(400, 10);
    for (const s of segs) {
      const here = bx.items.filter((it) => it.b >= s.a && it.a <= s.b).sort((p, q) => X(s, p.a) - X(s, q.a));
      for (const it of here) {
        const x0 = X(s, Math.max(s.a, it.a));
        const x1 = Math.max(X(s, Math.min(s.b, it.b)), x0 + 2);
        const tw = it.label ? ctx.measureText(it.label).width : 0;
        const onLeft = tw > 0 && x1 + 4 + tw > s.x1;
        const left = x0 - (onLeft ? tw + 4 : 0);
        const right = x1 + (tw && !onLeft ? tw + 4 : 0);
        let lane = ends.findIndex((e) => e + 4 <= left);
        if (lane < 0) lane = ends.length < 4 ? ends.length : ends.indexOf(Math.min(...ends));
        ends[lane] = right;
        placed.push({ x0, x1, lane, label: it.label, shade: it.shade, tw, onLeft });
      }
    }
    const lanes = Math.max(1, ends.length);
    const row = { bx, y, lanes, h: lanes * BH + 2, kind, placed };
    y += lanes * BH + 8;
    return row;
  });
  // the motifs' button: beside their first row; a line of its own only without one
  const cfgRow = !scene.motifs.length || narrow;
  const cfgY = cfgRow ? y : y - 5;
  if (cfgRow) y += 24;
  const motifRows = scene.motifs.map((m, i) => ({ m, y: y + i * MH, h: MH - 4 }));
  y += scene.motifs.length * MH;
  const impY = scene.importance ? y : -1;
  if (scene.importance) y += MH;
  const segax = { y: y + 2 };
  if (open) y += 20;
  // a chosen piece opens out into its DNA below, as the stretches open out of the genes
  const fun = scene.piece != null ? { y: y + 2, h: 38 } : null;
  if (fun) y += 40;
  const height = fun ? y : y + 4;

  const dpr = window.devicePixelRatio || 1;
  const cw = Math.round(W * dpr);
  const ch = Math.round(height * dpr);
  if (cv.width !== cw || cv.height !== ch) {
    cv.width = cw;
    cv.height = ch;
    cv.style.height = `${height}px`;
  }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, height);
  ctx.textBaseline = "alphabetic";
  const inv = 1 / dpr;

  const clip = (x0: number, y0: number, w: number, h: number, fn: () => void) => {
    ctx.save();
    ctx.beginPath();
    ctx.rect(x0, y0, w, h);
    ctx.clip();
    fn();
    ctx.restore();
  };
  const halo = (text: string, x: number, yy: number, font: string, color: string) => {
    ctx.font = font;
    const w = ctx.measureText(text).width;
    ctx.globalAlpha = 0.86;
    ctx.fillStyle = C.well;
    ctx.fillRect(x - 3, yy - 11, w + 6, 15);
    ctx.globalAlpha = 1;
    ctx.fillStyle = color;
    ctx.fillText(text, x, yy);
  };

  // the ruler: distance to the gene's start
  const step = niceStep((top.b - top.a) / Math.max(2, (tx1 - tx0) / 96));
  ctx.font = FM(10.5);
  ctx.lineWidth = 1;
  ctx.strokeStyle = C.rule;
  ctx.beginPath();
  ctx.moveTo(tx0, ruler.h - 0.5);
  ctx.lineTo(tx1, ruler.h - 0.5);
  ctx.stroke();
  for (let p = Math.ceil(top.a / step) * step; p <= top.b + 1e-6; p += step) {
    const x = X(top, p);
    const lab = dist(p, step);
    const lw = ctx.measureText(lab).width;
    ctx.strokeStyle = C.ink3;
    ctx.beginPath();
    ctx.moveTo(Math.round(x) + 0.5, ruler.h - 5);
    ctx.lineTo(Math.round(x) + 0.5, ruler.h);
    ctx.stroke();
    ctx.fillStyle = Math.abs(p) < 0.5 ? C.ink : C.ink3;
    ctx.fillText(lab, Math.max(tx0, Math.min(tx1 - lw, x - lw / 2)), ruler.h - 9);
  }
  if (!narrow) {
    ctx.font = F(400, 11);
    ctx.fillStyle = C.ink3;
    ctx.fillText("from the start", 0, ruler.h - 9);
    if (showGenes) ctx.fillText("Genes", 0, genes.y + 17);
  }

  // in the stretches view: the stretches as bands over the genes, joined to their tracks below
  if (open) {
    ctx.fillStyle = C.ink;
    // every stretch, faintly: also the ones scrolled out of view, so where one is shows on top
    ctx.globalAlpha = 0.045;
    for (const r of scene.windows) {
      const xa = X(top, r[0]);
      ctx.fillRect(xa, ruler.h, Math.max(X(top, r[1]) - xa, 1), rib.y - ruler.h);
    }
    ctx.globalAlpha = 0.07;
    for (const s of segs) {
      const xa = X(top, s.a);
      const xb = Math.max(X(top, s.b), xa + 1);
      const y0 = rib.y;
      const y1 = rib.y + rib.h;
      const ym = (y0 + y1) / 2;
      ctx.fillRect(xa, ruler.h, xb - xa, y0 - ruler.h);
      ctx.beginPath();
      ctx.moveTo(xa, y0);
      ctx.bezierCurveTo(xa, ym, s.x0, ym, s.x0, y1);
      ctx.lineTo(s.x1, y1);
      ctx.bezierCurveTo(s.x1, ym, xb, ym, xb, y0);
      ctx.closePath();
      ctx.fill();
    }
    ctx.globalAlpha = 1;
  }

  // genes: each one's canonical transcript, exons as boxes, the coding part taller; a name
  // where there is room for it (the opened gene first, then the longest)
  if (showGenes)
    clip(tx0, genes.y, tx1 - tx0, genes.h, () => {
      if (!scene.genes.length) {
        ctx.font = F(400, 11);
        ctx.fillStyle = C.ink3;
        ctx.fillText(scene.genesNote, tx0 + 4, genes.y + 17);
        return;
      }
      ctx.font = F(500, 11, true);
      const taken: [number, number][][] = Array.from({ length: GENE_ROWS }, () => []);
      const free = (r: number, a: number, b: number) => taken[r].every((e) => b < e[0] || a > e[1]);
      const ordered = scene.genes
        .filter((t) => X(top, t.end) >= tx0 && X(top, t.start) <= tx1)
        .sort((a, b) => Number(b.focus) - Number(a.focus) || b.end - b.start - (a.end - a.start));
      for (const t of ordered) {
        const a = Math.max(X(top, t.start), tx0);
        const b = Math.min(X(top, t.end), tx1);
        const text = t.forward ? `${t.name} →` : `← ${t.name}`;
        ctx.font = F(t.focus ? 600 : 500, 11, true);
        const tw = ctx.measureText(text).width + 8;
        // with its name before it, else after it, else without
        let row = -1;
        let side = 0;
        for (let r = 0; r < GENE_ROWS && row < 0; r++) {
          if (a - tw >= tx0 && free(r, a - tw, b + 4)) [row, side] = [r, -1];
          else if (b + tw <= tx1 && free(r, a - 2, b + tw)) [row, side] = [r, 1];
        }
        for (let r = 0; r < GENE_ROWS && row < 0; r++) if (free(r, a - 2, b + 2)) row = r;
        if (row < 0) continue;
        taken[row].push(side < 0 ? [a - tw, b + 4] : side > 0 ? [a - 2, b + tw] : [a - 2, b + 2]);
        const yy = genes.y + 6 + row * 18 + 8;
        const col = t.focus ? C.ink : C.ink3;
        ctx.strokeStyle = col;
        ctx.fillStyle = col;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(a, Math.round(yy) + 0.5);
        ctx.lineTo(Math.max(b, a + 1), Math.round(yy) + 0.5);
        ctx.stroke();
        for (const e of t.exons) {
          const ea = X(top, e[0]);
          const eb = X(top, e[1]);
          if (eb >= tx0 && ea <= tx1) ctx.fillRect(ea, yy - 2.5, Math.max(1, eb - ea), 6);
        }
        for (const e of t.cds) {
          const ea = X(top, e[0]);
          const eb = X(top, e[1]);
          if (eb >= tx0 && ea <= tx1) ctx.fillRect(ea, yy - 5, Math.max(1, eb - ea), 11);
        }
        ctx.fillStyle = t.focus ? C.ink : C.ink2;
        if (side < 0) ctx.fillText(text, a - tw + 2, yy + 4);
        else if (side > 0) ctx.fillText(text, b + 6, yy + 4);
      }
    });

  // accessibility: a row a group
  for (const { t, y: ty } of titles) {
    ctx.font = F(600, 11);
    ctx.fillStyle = C.ink2;
    ctx.fillText(t.info.label, narrow ? tx0 : 0, ty + 12);
  }
  // one scale a track: its highest value in view
  const scale = new Map<string, number>();
  for (const t of scene.tracks) {
    const f = open ? t.own : (t.field ?? t.own);
    let most = 0;
    if (f)
      for (const s of segs)
        for (let i = 0; i < f.at.length; i++) if (f.at[i] >= s.a && f.at[i] <= s.b && f.mx[i] > most) most = f.mx[i];
    // a stretch where nothing is open is drawn low: the scale stops zooming in at a twentieth of
    // what an open place of this track reaches
    scale.set(t.info.id, Math.max(most, (t.info.high ?? 0) / 20) || 1);
  }
  for (const row of rows) {
    const { t, gi, isRef } = row;
    const trend = gi < 0;
    const g = t.info.groups[trend ? 0 : gi];
    const f = open ? t.own : (t.field ?? t.own);
    const base = row.y + TH;
    const ymax = scale.get(t.info.id)! * 1.08;
    const gv = niceValue(ymax * 0.5);
    const Y = (value: number) => base - (Math.min(value, ymax) / ymax) * (TH - 4);
    const refId = scene.ref[t.info.id];
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, row.y, s.x1 - s.x0, TH);
      if (!f) continue;
      const cols = Math.max(1, Math.round((s.x1 - s.x0) * dpr));
      // a trend: from the axis' low end to its high end, on the mean as the quiet shape
      const c = trend
        ? columns(f, s, cols, f.values[f.values.length - 1], f.values[0])
        : columns(f, s, cols, f.values[gi], refValues(f, t.info, refId, gi));
      const quiet = trend ? columns(f, s, cols, f.mean, f.mean) : c;
      clip(s.x0, row.y, s.x1 - s.x0, TH, () => {
        // the landscape, quiet: what the compared group has, pale; this group's own, a thin line
        ctx.fillStyle = C.ink;
        ctx.globalAlpha = isRef ? 0.14 : 0.07;
        for (let k = 0; k < cols; k++) {
          if (!c.has[k]) continue;
          const yr = Y(quiet.r[k]);
          ctx.fillRect(s.x0 + k * inv, yr, inv * 1.5, base - yr);
        }
        ctx.globalAlpha = 1;
        if (!isRef) {
          // the change, loud: from the compared group's height to this group's
          let last = -1;
          for (let k = 0; k < cols; k++) {
            if (!c.has[k]) continue;
            const a = Y(c.cv[k]);
            const b = Y(c.cr[k]);
            if (Math.abs(a - b) < 0.3) continue;
            const idx = rampIndex(c.cv[k], c.cr[k], scene.full[t.info.id] ?? 2);
            if (idx !== last) {
              ctx.fillStyle = ramp[idx];
              last = idx;
            }
            ctx.fillRect(s.x0 + k * inv, Math.min(a, b), inv * 1.5, Math.abs(a - b));
          }
        }
        ctx.strokeStyle = C.ink;
        ctx.globalAlpha = isRef ? 0.45 : 0.3;
        ctx.lineWidth = 0.5;
        ctx.lineJoin = "round";
        ctx.beginPath();
        let pen = false;
        for (let k = 0; k < cols; k++) {
          if (!c.has[k]) {
            pen = false;
            continue;
          }
          if (pen) ctx.lineTo(s.x0 + k * inv, Y(quiet.v[k]));
          else ctx.moveTo(s.x0 + k * inv, Y(quiet.v[k]));
          pen = true;
        }
        ctx.stroke();
        // one quiet height mark, and the gene's start
        ctx.strokeStyle = C.ink3;
        ctx.globalAlpha = 0.28;
        ctx.setLineDash([2, 3]);
        ctx.beginPath();
        ctx.moveTo(s.x0, Math.round(Y(gv)) + 0.5);
        ctx.lineTo(s.x1, Math.round(Y(gv)) + 0.5);
        ctx.stroke();
        if (s.a <= 0 && s.b >= 0) {
          const xt = Math.round(X(s, 0)) + 0.5;
          ctx.globalAlpha = 0.6;
          ctx.beginPath();
          ctx.moveTo(xt, row.y);
          ctx.lineTo(xt, base);
          ctx.stroke();
        }
        ctx.setLineDash([]);
        ctx.globalAlpha = 1;
      });
    }
    ctx.font = FM(10);
    ctx.fillStyle = C.ink3;
    const gl = String(gv);
    ctx.fillText(gl, tx1 - ctx.measureText(gl).width - 3, Y(gv) - 3);
    if (trend && t.info.axis) {
      const axis = t.info.axis;
      if (narrow) halo(`${axis.label}: ${axis.low} to ${axis.high}`, tx0 + 6, row.y + 14, F(500, 11), C.ink);
      else {
        let ly = row.y + 16;
        ctx.fillStyle = C.ink;
        for (const line of wrap(ctx, axis.label, G - 14, F(500, 12.5))) {
          ctx.font = F(500, 12.5);
          ctx.fillText(line, 0, ly);
          ly += 15;
        }
        ctx.fillStyle = C.ink3;
        for (const line of wrap(ctx, `from ${axis.low} to ${axis.high}`, G - 14, F(400, 11))) {
          ctx.font = F(400, 11);
          ctx.fillText(line, 0, ly);
          ly += 13;
        }
      }
      continue;
    }
    const count = g.note ?? (g.cells == null ? "" : `${g.cells.toLocaleString("en-GB")} cells`);
    // where this group's sequence differs: a tick at the top of its row
    const edits = t.marks?.[g.id];
    if (edits?.length) {
      ctx.fillStyle = C.ink;
      for (const s of segs) for (const p of edits) if (p >= s.a && p <= s.b) ctx.fillRect(X(s, p) - 0.75, row.y, 1.5, 6);
    }
    const against = refId === "mean" ? "the mean"
      : refId === ABOVE ? (t.info.groups[gi - 1]?.label ?? "")
      : (t.info.groups.find((x) => x.id === refId)?.label ?? "");
    if (narrow) halo(isRef ? g.label : `${g.label} vs ${against}`, tx0 + 6, row.y + 14, F(500, 11), C.ink);
    else {
      // its name, then what is said of it, then what it is compared with: as far as the row
      // has room, so a long name never runs into the next row's
      let ly = row.y + 16;
      const last = row.y + TH + 3;
      ctx.fillStyle = C.ink;
      for (const line of wrap(ctx, g.label, G - 14, F(500, 12.5))) {
        if (ly > last) break;
        ctx.font = F(500, 12.5);
        ctx.fillText(line, 0, ly);
        ly += 15;
      }
      ctx.fillStyle = C.ink3;
      for (const line of [count, isRef ? "" : `vs ${against}`].filter(Boolean)) {
        for (const part of wrap(ctx, line, G - 14, F(400, 11))) {
          if (ly > last) break;
          ctx.font = F(400, 11);
          ctx.fillText(part, 0, ly);
          ly += 13;
        }
      }
    }
    // read against the row above: an arrow from that row to this one, as ChromatinHD draws it
    const from = refId === ABOVE && gi > 0 ? rows.find((r) => r.t === t && r.gi === gi - 1) : undefined;
    if (from) {
      const x = tx0 - (narrow ? -11 : 4);
      const y0 = from.y + TH / 2;
      const y1 = row.y + TH / 2;
      const cx = x - 11; // the curve leans left; its head follows the way it arrives
      const cy = (y0 + y1) / 2;
      const way = Math.atan2(y1 - cy, x - cx);
      const [dx, dy] = [Math.cos(way), Math.sin(way)];
      ctx.save();
      ctx.strokeStyle = ctx.fillStyle = C.ink3;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(x, y0);
      ctx.quadraticCurveTo(cx, cy, x - dx * 4, y1 - dy * 4);
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(x, y1);
      ctx.lineTo(x - dx * 7 + dy * 2.8, y1 - dy * 7 - dx * 2.8);
      ctx.lineTo(x - dx * 7 - dy * 2.8, y1 - dy * 7 + dx * 2.8);
      ctx.closePath();
      ctx.fill();
      ctx.restore();
    }
  }

  // thin bands: a group a band, coloured where it differs from the one it is compared with (red
  // more, blue less, as the rows), stronger where the place is open; its edits as ticks
  for (const st of strips) {
    const { t, gi } = st;
    const g = t.info.groups[gi];
    const f = open ? t.own : (t.field ?? t.own);
    // colour needs an open place: against what an open place of this track reaches, not only
    // the highest in view (else a closed stretch is coloured by its noise)
    const most = Math.max(scale.get(t.info.id)!, (t.info.high ?? 0) / 3);
    const hpx = Math.max(2, Math.round(SH * dpr));
    const fullLog = Math.log2(scene.full[t.info.id] ?? 2);
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, st.y, s.x1 - s.x0, SH);
      if (!f) continue;
      const cols = Math.max(1, Math.round((s.x1 - s.x0) * dpr));
      const c = columns(f, s, cols, f.values[gi], refValues(f, t.info, scene.ref[t.info.id], gi));
      const img = ctx.createImageData(cols, hpx);
      for (let k = 0; k < cols; k++) {
        let strength = 0;
        let pole = hi;
        if (c.has[k]) {
          const d = Math.max(-1, Math.min(1, Math.log2((c.cv[k] + 0.03) / (c.cr[k] + 0.03)) / fullLog));
          strength = Math.abs(d) * Math.min(1, Math.max(c.cv[k], c.cr[k]) / (0.12 * most));
          pole = d < 0 ? lo : hi;
        }
        const r = well[0] + (pole[0] - well[0]) * strength;
        const gr = well[1] + (pole[1] - well[1]) * strength;
        const b = well[2] + (pole[2] - well[2]) * strength;
        for (let row = 0; row < hpx; row++) {
          const o = (row * cols + k) * 4;
          img.data[o] = r;
          img.data[o + 1] = gr;
          img.data[o + 2] = b;
          img.data[o + 3] = 255;
        }
      }
      ctx.putImageData(img, Math.round(s.x0 * dpr), Math.round(st.y * dpr));
      const edits = t.marks?.[g.id];
      if (edits?.length) {
        ctx.fillStyle = C.ink;
        for (const p of edits) if (p >= s.a && p <= s.b) ctx.fillRect(X(s, p) - 0.75, st.y, 1.5, 4);
      }
    }
    if (!narrow && SH >= 10) {
      ctx.font = F(400, 10.5);
      ctx.fillStyle = C.ink2;
      let text = g.label;
      while (text.length > 4 && ctx.measureText(text).width > G - 8) text = `${text.slice(0, -2).trimEnd()}…`;
      ctx.fillText(text, 0, st.y + SH - 2.5);
    }
  }

  // along an axis without steps: a band under the trend, from the axis' low end (top) to its high
  // end (bottom), coloured by how much more or less open a place is there than the mean along
  // the axis; the model's values are joined between the positions it was read at, and closed
  // places stay pale
  for (const band of bands) {
    const f = open ? band.t.own : (band.t.field ?? band.t.own);
    const groups = band.t.info.groups;
    const most = Math.max(scale.get(band.t.info.id)!, (band.t.info.high ?? 0) / 3);
    const n = groups.length;
    const at = groups.map((g, gi) => g.position ?? gi);
    const hpx = Math.max(2, Math.round(BAND * dpr));
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, band.y, s.x1 - s.x0, BAND);
      if (!f || n < 2) continue;
      const cols = Math.max(1, Math.round((s.x1 - s.x0) * dpr));
      const per = groups.map((_, gi) => columns(f, s, cols, f.values[gi], f.mean));
      const img = ctx.createImageData(cols, hpx);
      for (let k = 0; k < cols; k++) {
        const has = per[0].has[k];
        const m = per[0].r[k];
        for (let row = 0; row < hpx; row++) {
          const o = (row * cols + k) * 4;
          let strength = 0;
          let pole = hi;
          if (has) {
            const p = at[0] + ((at[n - 1] - at[0]) * row) / (hpx - 1);
            let a = 0;
            while (a < n - 2 && at[a + 1] < p) a++;
            const w = (p - at[a]) / (at[a + 1] - at[a] || 1);
            const value = per[a].v[k] * (1 - w) + per[a + 1].v[k] * w;
            const t = Math.max(-1, Math.min(1, Math.log2((value + 0.03) / (m + 0.03))));
            strength = Math.abs(t) * Math.min(1, Math.max(value, m) / (0.12 * most));
            pole = t < 0 ? lo : hi;
          }
          img.data[o] = well[0] + (pole[0] - well[0]) * strength;
          img.data[o + 1] = well[1] + (pole[1] - well[1]) * strength;
          img.data[o + 2] = well[2] + (pole[2] - well[2]) * strength;
          img.data[o + 3] = 255;
        }
      }
      ctx.putImageData(img, Math.round(s.x0 * dpr), Math.round(band.y * dpr));
    }
    if (!narrow && band.t.info.axis) {
      ctx.font = F(400, 10.5);
      ctx.fillStyle = C.ink2;
      ctx.fillText(band.t.info.axis.low, 0, band.y + 10);
      ctx.fillText(band.t.info.axis.high, 0, band.y + BAND - 2);
    }
  }

  // marked stretches: a light band over every track, its words above the first
  if (scene.marks?.length && (rows.length || strips.length)) {
    const tops = [...rows.map((r) => r.y), ...strips.map((r) => r.y), ...bands.map((r) => r.y)];
    const ends = [...rows.map((r) => r.y + TH), ...strips.map((r) => r.y + SH), ...bands.map((r) => r.y + BAND)];
    const y0 = Math.min(...tops);
    const y1 = Math.max(...ends);
    for (const m of scene.marks) {
      for (const s of segs) {
        if (m.b < s.a || m.a > s.b) continue;
        const x0 = X(s, Math.max(s.a, m.a));
        const x1 = Math.max(X(s, Math.min(s.b, m.b)), x0 + 2);
        ctx.fillStyle = "rgba(214, 150, 20, 0.18)";
        ctx.fillRect(x0, y0, x1 - x0, y1 - y0);
        ctx.strokeStyle = "rgba(170, 110, 0, 0.6)";
        ctx.lineWidth = 1;
        ctx.strokeRect(Math.round(x0) + 0.5, y0 + 0.5, Math.max(1, Math.round(x1 - x0)), y1 - y0 - 1);
        if (m.label) halo(m.label, Math.max(s.x0, Math.min(s.x1 - ctx.measureText(m.label).width, (x0 + x1) / 2 - ctx.measureText(m.label).width / 2)), y0 - 3, F(600, 10.5), C.ink);
      }
    }
  }

  // tracks of boxes: a darker box for a higher score, its words beside it where there is room
  for (const row of boxRows) {
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, row.y, s.x1 - s.x0, row.h);
    }
    if (row.kind !== "boxes") {
      const base = row.y + row.h - 3;
      ctx.font = F(400, 10);
      for (const s of segs)
        clip(s.x0, row.y, s.x1 - s.x0, row.h, () => {
          ctx.strokeStyle = C.ink;
          for (const it of row.bx.items) {
            if (it.b < s.a || it.a > s.b) continue;
            const xa = X(s, it.a);
            const xb = X(s, it.b);
            const mid = (xa + xb) / 2;
            const tw = it.label ? ctx.measureText(it.label).width : 0;
            ctx.globalAlpha = 0.4 + 0.5 * it.shade;
            ctx.fillStyle = C.ink;
            if (row.kind === "arcs") {
              const rise = Math.min(row.h - 16, Math.max(7, (xb - xa) * 0.3));
              ctx.lineWidth = 1.4;
              ctx.beginPath();
              ctx.ellipse(mid, base, Math.max(1, (xb - xa) / 2), rise, 0, Math.PI, 2 * Math.PI);
              ctx.stroke();
              for (const foot of [xa, xb]) {
                ctx.beginPath();
                ctx.arc(foot, base, 2, 0, 2 * Math.PI);
                ctx.fill();
              }
              ctx.globalAlpha = 1;
              ctx.fillStyle = C.ink2;
              if (tw && mid >= s.x0 && mid <= s.x1) ctx.fillText(it.label, Math.min(s.x1 - tw, Math.max(s.x0, mid - tw / 2)), base - rise - 4);
            } else if (mid >= s.x0 && mid <= s.x1) {
              const top = base - (0.35 + 0.65 * it.shade) * (row.h - 12);
              ctx.lineWidth = 1.2;
              ctx.beginPath();
              ctx.moveTo(mid, base);
              ctx.lineTo(mid, top);
              ctx.stroke();
              ctx.beginPath();
              ctx.arc(mid, top, 3, 0, 2 * Math.PI);
              ctx.fill();
              ctx.globalAlpha = 1;
              ctx.fillStyle = C.ink2;
              if (tw) ctx.fillText(it.label, mid + 6 + tw > s.x1 ? mid - 6 - tw : mid + 6, top + 3);
            }
          }
          ctx.globalAlpha = 1;
        });
    }
    ctx.fillStyle = C.ink;
    for (const p of row.placed) {
      ctx.globalAlpha = 0.35 + 0.5 * p.shade;
      ctx.fillRect(p.x0, row.y + 2 + p.lane * BH, p.x1 - p.x0, BH - 3);
    }
    ctx.globalAlpha = 1;
    ctx.font = F(400, 10);
    ctx.fillStyle = C.ink2;
    for (const p of row.placed) if (p.label) ctx.fillText(p.label, p.onLeft ? p.x0 - 4 - p.tw : p.x1 + 4, row.y + p.lane * BH + BH - 2);
    if (narrow) halo(row.bx.label, tx0 + 6, row.y + 11, F(500, 11), C.ink);
    else {
      ctx.font = F(500, 12.5);
      ctx.fillStyle = C.ink;
      // its name, on as many lines as the track has lanes
      wrap(ctx, row.bx.label, G - 14, F(500, 12.5)).slice(0, row.lanes).forEach((line, i) => ctx.fillText(line, 0, row.y + 12 + i * BH));
    }
  }

  // motif sites: a row a motif, a stronger match darker
  for (const { m, y: my, h } of motifRows) {
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, my, s.x1 - s.x0, h);
      clip(s.x0, my, s.x1 - s.x0, h, () => {
        const k = (s.x1 - s.x0) / (s.b - s.a);
        ctx.fillStyle = C.ink;
        for (let i = 0; i < m.at.length; i++) {
          const q = m.at[i];
          if (q + m.width < s.a) continue;
          if (q > s.b) break;
          const strength = m.hi > m.lo ? (m.score[i] - m.lo) / (m.hi - m.lo) : 1;
          ctx.globalAlpha = 0.4 + 0.6 * strength;
          ctx.fillRect(X(s, q), my + 1, Math.max(1.4, m.width * k), h - 2);
        }
        ctx.globalAlpha = 1;
      });
    }
    if (narrow) halo(m.name, tx0 + 6, my + h - 2, FM(10), C.ink2);
    else {
      ctx.font = FM(11);
      ctx.fillStyle = C.ink2;
      ctx.fillText(m.name.length > 15 ? `${m.name.slice(0, 14)}…` : m.name, 0, my + h - 2);
    }
  }
  if (scene.motifsNote && !scene.motifs.length) {
    ctx.font = F(400, 11);
    ctx.fillStyle = C.ink3;
    ctx.fillText(scene.motifsNote, Math.max(tx0 + 4, 96), cfgY + 15);
  }

  // where the bases that count are: a row to click from
  if (scene.importance && impY >= 0) {
    const imp = scene.importance;
    const n = imp.values.length;
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, impY, s.x1 - s.x0, MH - 4);
      const cols = Math.max(1, Math.round((s.x1 - s.x0) * dpr));
      ctx.fillStyle = C.ink;
      for (let k = 0; k < cols; k++) {
        const a = Math.floor(((s.a + ((s.b - s.a) * k) / cols - imp.r0) / (imp.r1 - imp.r0)) * n);
        const b = Math.floor(((s.a + ((s.b - s.a) * (k + 1)) / cols - imp.r0) / (imp.r1 - imp.r0)) * n);
        let most = 0;
        for (let i = Math.max(0, a); i <= Math.min(n - 1, b); i++) if (imp.values[i] > most) most = imp.values[i];
        if (most < 20) continue;
        ctx.globalAlpha = Math.min(1, most / 180);
        ctx.fillRect(s.x0 + k * inv, impY + 1, inv * 1.5, MH - 6);
      }
      ctx.globalAlpha = 1;
    }
    if (narrow) halo("Importance", tx0 + 6, impY + MH - 6, FM(10), C.ink2);
    else {
      ctx.font = FM(11);
      ctx.fillStyle = C.ink2;
      ctx.fillText("Importance", 0, impY + MH - 6);
    }
  }

  // under the stretches: where each one lies
  if (open) {
    ctx.font = FM(10);
    ctx.fillStyle = C.ink3;
    for (const s of segs) {
      const text = dist((s.a + s.b) / 2, 100);
      const tw = ctx.measureText(text).width;
      if (s.x1 - s.x0 > tw + 8) ctx.fillText(text, (s.x0 + s.x1) / 2 - tw / 2, segax.y + 12);
    }
  }

  // the piece whose DNA is shown under the tracks
  if (scene.piece != null && rows.length) {
    const half = scene.pieceBases / 2;
    const y0 = rows[0].y;
    const h = (fun ? fun.y : height - 4) - y0;
    let fa = Infinity;
    let fb = -Infinity;
    ctx.fillStyle = C.ink;
    ctx.globalAlpha = 0.1;
    for (const s of segs) {
      const pa = Math.max(s.a, scene.piece - half);
      const pb = Math.min(s.b, scene.piece + half);
      if (pb <= pa) continue;
      const xa = X(s, pa);
      const xb = Math.max(X(s, pb), xa + 3);
      fa = Math.min(fa, xa);
      fb = Math.max(fb, xb);
      ctx.fillRect(xa, y0, xb - xa, h);
    }
    if (fun && fb > fa) {
      const f0 = fun.y;
      const f1 = fun.y + fun.h;
      const fm = (f0 + f1) / 2;
      ctx.beginPath();
      ctx.moveTo(fa, f0);
      ctx.bezierCurveTo(fa, fm, tx0, fm, tx0, f1);
      ctx.lineTo(tx1, f1);
      ctx.bezierCurveTo(tx1, fm, fb, fm, fb, f0);
      ctx.closePath();
      ctx.fill();
    }
    ctx.globalAlpha = 1;
  }
  // where the pointer is
  if (scene.hover != null) {
    const hx = Math.round(scene.hover) + 0.5;
    ctx.strokeStyle = C.ink;
    ctx.globalAlpha = 0.55;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(hx, open ? rib.y + rib.h : ruler.h);
    ctx.lineTo(hx, open ? segax.y : height - 4);
    ctx.stroke();
    ctx.globalAlpha = 1;
  }
  const boxesAt = boxRows.map((r) => ({
    id: r.bx.id, label: r.bx.label, y0: r.y, y1: r.y + r.h,
    placed: r.placed.map((p) => ({ x0: p.x0, x1: p.x1, y: r.y + 2 + p.lane * BH, label: p.label })),
  }));
  return { segs, boxes: boxesAt, strips: strips.map((st) => ({ track: st.t.info.id, gi: st.gi, y0: st.y, y1: st.y + SH + SG })), W, tx0, tx1, ramp, cfgY, cfgX: cfgRow ? 0 : G - 32, cfgIcon: !cfgRow };
}
