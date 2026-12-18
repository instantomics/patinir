/**
 * The drawing: a locus as a stack of tracks on one canvas, all on one x axis.
 *
 * Positions are counted from the locus's gene start, in the gene's direction (`rel`): what
 * lies before the gene is negative whichever strand it is on. A track's own window may be
 * placed a little differently (its model chose another start for the gene), so each loaded
 * track says where its values lie on that axis (`off`, `dir`).
 */
import type { Region, TrackInfo } from "./api";

export interface Loaded {
  info: TrackInfo;
  region: Region;
  /** rel of value i = off + dir * (window[0] + i * step) */
  off: number;
  dir: number;
  values: Float32Array[];
  /** per position, the most open group; and the groups' mean as ChromatinHD takes it (of the logs) */
  mx: Float32Array;
  mean: Float32Array;
  top: number;
}
export interface Gene {
  name: string;
  start: number;
  end: number;
  exons: [number, number][];
  cds: [number, number][];
  forward: boolean;
  focus: boolean;
  row: number;
  /** where its name goes when all of the window shows: before it (-1) or, with no room there, after it */
  side: number;
}
export interface Sites {
  id: string;
  name: string;
  width: number;
  /** left edges on the axis, ascending, with their scores */
  at: number[];
  score: number[];
  lo: number;
  hi: number;
}
export interface Scene {
  extent: [number, number];
  tracks: Loaded[];
  genes: Gene[];
  rowsKey: number;
  rowsN: number;
  motifs: Sites[];
  /** per track, the group the others are coloured against, or "mean" */
  ref: Record<string, string>;
  mode: "whole" | "open";
  v0: number;
  v1: number;
  hover: number | null;
  windows: [number, number][];
  /** bases left to right from `rel0`, as the gene's strand reads */
  bases: { rel0: number; text: string } | null;
}
export interface Seg {
  a: number;
  b: number;
  x0: number;
  x1: number;
}
export interface Layout {
  segs: Seg[];
  W: number;
  tx0: number;
  tx1: number;
  ramp: string[];
}

export const X = (s: Seg, p: number) => s.x0 + ((p - s.a) / (s.b - s.a)) * (s.x1 - s.x0);
export const P = (s: Seg, x: number) => s.a + ((x - s.x0) / (s.x1 - s.x0)) * (s.b - s.a);

const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
const MONO = 'ui-monospace, "SF Mono", "Cascadia Mono", Menlo, Consolas, monospace';
const F = (weight: number, px: number, italic = false) => `${italic ? "italic " : ""}${weight} ${px}px ${SANS}`;
const FM = (px: number) => `400 ${px}px ${MONO}`;
const LOG4 = Math.log(4);

/** Where a position lies among a track's values (a fraction between two of them). */
export function index(t: Loaded, rel: number): number {
  return ((rel - t.off) / t.dir - t.info.window[0]) / t.info.step;
}
export function at(t: Loaded, values: Float32Array, rel: number): number {
  const c = index(t, rel);
  if (c < 0 || c > values.length - 1) return 0;
  const i0 = Math.floor(c);
  const i1 = Math.min(values.length - 1, i0 + 1);
  const f = c - i0;
  return values[i0] * (1 - f) + values[i1] * f;
}
export function refArray(t: Loaded, ref: string | undefined): Float32Array {
  if (ref === "mean") return t.mean;
  const gi = t.info.groups.findIndex((g) => g.id === ref);
  return t.values[gi < 0 ? 0 : gi];
}

/** The stretches where some group of some track is open, with a margin, near ones joined. */
export function openWindows(scene: Scene): [number, number][] {
  const [e0, e1] = scene.extent;
  const pad = 400;
  const join = 1000;
  const runs: [number, number][] = [[-1000, 1000]];
  for (const t of scene.tracks) {
    const cut = Math.max(0.6, 0.2 * t.top);
    const n = t.mx.length;
    const where = (i: number) => t.off + t.dir * (t.info.window[0] + i * t.info.step);
    let s = -1;
    for (let i = 0; i < n; i++) {
      const on = t.mx[i] >= cut;
      if (on && s < 0) s = i;
      if (s >= 0 && (!on || i === n - 1)) {
        const a = where(s);
        const b = where(on ? i : i - 1);
        runs.push([Math.min(a, b) - pad, Math.max(a, b) + pad]);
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

export function kb(p: number, step: number): string {
  if (Math.abs(p) < 0.5) return "TSS";
  let digits = step >= 1000 ? 0 : step >= 100 ? 1 : step >= 10 ? 2 : 3;
  const v = Math.abs(p) / 1000;
  if (step >= 1000 && v !== Math.round(v)) digits = 1;
  return `${p < 0 ? "−" : "+"}${v.toFixed(digits)} kb`;
}
function niceStep(raw: number): number {
  for (const s of [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000]) if (s >= raw) return s;
  return 50000;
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
export function rampIndex(v: number, r: number): number {
  const t = Math.log(Math.max(v, 1e-4) / Math.max(r, 1e-4)) / LOG4;
  return Math.round((Math.max(-1, Math.min(1, t)) + 1) * 32);
}

function segments(scene: Scene, x0: number, x1: number): Seg[] {
  if (scene.mode === "whole") return [{ a: scene.v0, b: scene.v1, x0, x1 }];
  const gap = 5;
  let total = 0;
  for (const r of scene.windows) total += r[1] - r[0];
  const k = (x1 - x0 - gap * (scene.windows.length - 1)) / Math.max(1, total);
  let x = x0;
  return scene.windows.map((r) => {
    const s = { a: r[0], b: r[1], x0: x, x1: x + (r[1] - r[0]) * k };
    x = s.x1 + gap;
    return s;
  });
}

function geneRows(ctx: CanvasRenderingContext2D, scene: Scene, width: number): number {
  const key = Math.round(width);
  if (scene.rowsKey === key) return scene.rowsN;
  ctx.font = F(500, 11, true);
  const s = { a: scene.extent[0], b: scene.extent[1], x0: 0, x1: width };
  const rows: [number, number][][] = [];
  const ordered = scene.genes.slice().sort((a, b) => Number(b.focus) - Number(a.focus) || a.start - b.start);
  for (const t of ordered) {
    const lw = ctx.measureText(t.name).width + 24;
    const x0 = Math.max(0, X(s, t.start));
    const x1 = Math.min(width, X(s, t.end));
    t.side = x0 - lw >= 0 ? -1 : 1;
    const a = t.side < 0 ? x0 - lw : x0 - 2;
    const b = t.side < 0 ? x1 + 8 : x1 + lw;
    let r = 0;
    for (; ; r++) {
      if (!rows[r]) {
        rows[r] = [];
        break;
      }
      if (rows[r].every((e) => b < e[0] || a > e[1])) break;
    }
    rows[r].push([a, b]);
    t.row = r;
  }
  scene.rowsKey = key;
  scene.rowsN = Math.max(1, rows.length);
  return scene.rowsN;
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

export function draw(cv: HTMLCanvasElement, stage: HTMLElement, scene: Scene): Layout | null {
  const ctx = cv.getContext("2d");
  const W = stage.clientWidth;
  if (!ctx || !W) return null;
  const css = getComputedStyle(document.documentElement);
  const v = (name: string) => css.getPropertyValue(name).trim();
  const C = {
    ink: v("--ink"), ink2: v("--ink-2"), ink3: v("--ink-3"), rule: v("--rule"), well: v("--well"),
    panel: v("--panel"), lo: v("--lo"), mid: v("--mid"), hi: v("--hi"),
    base: { A: v("--a"), C: v("--c"), G: v("--g"), T: v("--t") } as Record<string, string>,
  };
  const lo = rgb(C.lo);
  const mid = rgb(C.mid);
  const hi = rgb(C.hi);
  const ramp: string[] = [];
  for (let i = 0; i <= 64; i++) {
    const t = i / 32 - 1;
    ramp.push(t < 0 ? mix(mid, lo, Math.pow(-t, 0.8)) : mix(mid, hi, Math.pow(t, 0.8)));
  }

  const narrow = W < 560;
  const G = narrow ? 0 : 124;
  const tx0 = G;
  const tx1 = W - 1;
  const open = scene.mode === "open";
  const top: Seg = open
    ? { a: scene.extent[0], b: scene.extent[1], x0: tx0, x1: tx1 }
    : { a: scene.v0, b: scene.v1, x0: tx0, x1: tx1 };
  const segs = segments(scene, tx0, tx1);
  const perBase = (tx1 - tx0) / (scene.v1 - scene.v0);
  const showBases = !open && !!scene.bases && perBase >= 2;
  const nrows = scene.genes.length ? geneRows(ctx, scene, tx1 - tx0) : 0;
  const TH = narrow ? 66 : 78;
  const MH = 17;
  const several = scene.tracks.length > 1;

  // where everything goes, top to bottom
  let y = 26;
  const ruler = { y: 0, h: 26 };
  const genes = { y, h: nrows ? nrows * 19 + 8 : 0 };
  y += genes.h;
  const seq = { y: y + 2, h: showBases ? 15 : 0 };
  if (showBases) y += 19;
  const rib = { y, h: open ? 34 : 0 };
  y += open ? 34 : 8;
  const rows: { t: Loaded; gi: number; y: number; h: number }[] = [];
  const titles: { t: Loaded; y: number }[] = [];
  for (const t of scene.tracks) {
    if (several) {
      titles.push({ t, y });
      y += 18;
    }
    t.info.groups.forEach((_, gi) => {
      rows.push({ t, gi, y, h: TH });
      y += TH + 6;
    });
    y += 4;
  }
  const motifRows = scene.motifs.map((m, i) => ({ m, y: y + i * MH, h: MH - 4 }));
  y += scene.motifs.length * MH;
  const segax = { y: y + 2 };
  if (open) y += 20;
  const height = y + 4;
  const tracksTop = rows.length ? rows[0].y - (several ? 18 : 0) : motifRows.length ? motifRows[0].y : height;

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
    const lab = kb(p, step);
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
    if (nrows) ctx.fillText("Genes", 0, genes.y + 17);
    if (showBases) ctx.fillText("Sequence", 0, seq.y + 11);
  }

  // in the stretches view: the stretches as bands over the genes, joined to their tracks below
  if (open) {
    ctx.fillStyle = C.ink;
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

  // genes: each one's canonical transcript, exons as boxes, the coding part taller
  if (nrows)
    clip(tx0, genes.y, tx1 - tx0, genes.h, () => {
      for (const t of scene.genes) {
        const x0 = X(top, t.start);
        const x1 = X(top, t.end);
        if (x1 < tx0 || x0 > tx1) continue;
        const yy = genes.y + 6 + t.row * 19 + 8;
        const col = t.focus ? C.ink : C.ink3;
        const a = Math.max(x0, tx0);
        const b = Math.min(x1, tx1);
        ctx.strokeStyle = col;
        ctx.fillStyle = col;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(a, Math.round(yy) + 0.5);
        ctx.lineTo(b, Math.round(yy) + 0.5);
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
        const text = t.forward ? `${t.name} →` : `← ${t.name}`;
        ctx.font = F(t.focus ? 600 : 500, 11, true);
        const tw = ctx.measureText(text).width;
        ctx.fillStyle = t.focus ? C.ink : C.ink2;
        const before = a - tw - 6 >= tx0;
        const after = b + 6 + tw <= tx1;
        if (before && (t.side < 0 || !after)) ctx.fillText(text, a - tw - 6, yy + 4);
        else if (after) ctx.fillText(text, b + 6, yy + 4);
        else {
          ctx.globalAlpha = 0.86;
          ctx.fillStyle = C.panel;
          ctx.fillRect(a + 3, yy - 8, tw + 6, 15);
          ctx.globalAlpha = 1;
          ctx.fillStyle = t.focus ? C.ink : C.ink2;
          ctx.fillText(text, a + 6, yy + 4);
        }
      }
    });

  // the bases themselves, close up
  if (showBases && scene.bases) {
    const bases = scene.bases;
    clip(tx0, seq.y, tx1 - tx0, seq.h, () => {
      const first = Math.max(0, Math.floor(scene.v0 - bases.rel0));
      const last = Math.min(bases.text.length - 1, Math.ceil(scene.v1 - bases.rel0));
      ctx.font = `600 ${Math.min(12, perBase * 1.25)}px ${MONO}`;
      ctx.textAlign = "center";
      for (let k = first; k <= last; k++) {
        const letter = bases.text[k];
        const x = X(top, bases.rel0 + k);
        ctx.fillStyle = C.base[letter] ?? C.ink3;
        ctx.globalAlpha = perBase >= 8 ? 0.28 : 0.85;
        ctx.fillRect(x, seq.y, Math.max(1, perBase - (perBase >= 4 ? 1 : 0)), seq.h);
        ctx.globalAlpha = 1;
        if (perBase >= 8) ctx.fillText(letter, x + perBase / 2, seq.y + 11.5);
      }
      ctx.textAlign = "left";
    });
  }

  // accessibility: a row a group
  for (const { t, y: ty } of titles) {
    ctx.font = F(600, 11);
    ctx.fillStyle = C.ink2;
    ctx.fillText(t.info.label, narrow ? tx0 : 0, ty + 12);
  }
  for (const row of rows) {
    const { t, gi } = row;
    const g = t.info.groups[gi];
    const val = t.values[gi];
    const ref = refArray(t, scene.ref[t.info.id]);
    const isRef = g.id === scene.ref[t.info.id];
    const base = row.y + row.h;
    const ymax = t.top * 1.08;
    const gv = niceValue(t.top * 0.55);
    const Y = (value: number) => base - (Math.min(value, ymax) / ymax) * (row.h - 4);
    const n = val.length;
    for (const s of segs) {
      ctx.fillStyle = C.well;
      ctx.fillRect(s.x0, row.y, s.x1 - s.x0, row.h);
      clip(s.x0, row.y, s.x1 - s.x0, row.h, () => {
        const cols = Math.max(1, Math.round((s.x1 - s.x0) * dpr));
        const bp = (s.b - s.a) / cols;
        const yv = new Float32Array(cols);
        const yr = new Float32Array(cols);
        const ci = new Uint8Array(cols);
        for (let k = 0; k < cols; k++) {
          const pa = s.a + k * bp;
          let ia = index(t, pa);
          let ib = index(t, pa + bp);
          if (ia > ib) [ia, ib] = [ib, ia];
          let value = 0;
          let r = 0;
          if (ib >= 0 && ia <= n - 1) {
            if (ib - ia >= 1) {
              // several values under one pixel: the most open one
              const i0 = Math.max(0, Math.ceil(ia));
              const i1 = Math.min(n - 1, Math.floor(ib));
              let best = i0;
              for (let i = i0 + 1; i <= i1; i++) if (t.mx[i] > t.mx[best]) best = i;
              value = val[best];
              r = ref[best];
            } else {
              value = at(t, val, pa + bp / 2);
              r = at(t, ref, pa + bp / 2);
            }
          }
          yv[k] = Y(value);
          yr[k] = Y(r);
          ci[k] = rampIndex(value, r);
        }
        // what both have, pale; what differs, coloured by how many times more or less open
        ctx.fillStyle = C.ink;
        ctx.globalAlpha = 0.07;
        for (let k = 0; k < cols; k++) {
          const low = Math.max(yv[k], yr[k]);
          ctx.fillRect(s.x0 + k * inv, low, inv * 1.5, base - low);
        }
        ctx.globalAlpha = 1;
        if (!isRef) {
          // the grey line first, so that a narrow difference keeps its colour
          ctx.strokeStyle = C.ink3;
          ctx.globalAlpha = 0.75;
          ctx.lineWidth = 0.75;
          ctx.beginPath();
          for (let k = 0; k < cols; k++) {
            if (k) ctx.lineTo(s.x0 + k * inv, yr[k]);
            else ctx.moveTo(s.x0, yr[0]);
          }
          ctx.stroke();
          ctx.globalAlpha = 1;
          let last = -1;
          for (let k = 0; k < cols; k++) {
            const h = Math.abs(yv[k] - yr[k]);
            if (h < 0.25) continue;
            if (ci[k] !== last) {
              ctx.fillStyle = ramp[ci[k]];
              last = ci[k];
            }
            ctx.fillRect(s.x0 + k * inv, Math.min(yv[k], yr[k]), inv * 1.5, h);
          }
        }
        ctx.strokeStyle = C.ink;
        ctx.lineWidth = 1;
        ctx.lineJoin = "round";
        ctx.beginPath();
        for (let k = 0; k < cols; k++) {
          if (k) ctx.lineTo(s.x0 + k * inv, yv[k]);
          else ctx.moveTo(s.x0, yv[0]);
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
    const count = g.cells == null ? "" : `${g.cells.toLocaleString("en-GB")} cells`;
    if (narrow) halo(count ? `${g.label} · ${count}` : g.label, tx0 + 6, row.y + 14, F(500, 11), C.ink);
    else {
      let ly = row.y + 16;
      ctx.fillStyle = C.ink;
      for (const line of wrap(ctx, g.label, G - 14, F(500, 12.5))) {
        ctx.font = F(500, 12.5);
        ctx.fillText(line, 0, ly);
        ly += 15;
      }
      ctx.fillStyle = C.ink3;
      const sub = [count, isRef ? "the grey line" : ""].filter(Boolean).join(" · ");
      for (const line of wrap(ctx, sub, G - 14, F(400, 11))) {
        ctx.font = F(400, 11);
        ctx.fillText(line, 0, ly);
        ly += 13;
      }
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

  // under the stretches: where each one lies
  if (open) {
    ctx.font = FM(10);
    ctx.fillStyle = C.ink3;
    for (const s of segs) {
      const text = kb((s.a + s.b) / 2, 100);
      const tw = ctx.measureText(text).width;
      if (s.x1 - s.x0 > tw + 8) ctx.fillText(text, (s.x0 + s.x1) / 2 - tw / 2, segax.y + 12);
    }
  }

  // where the pointer is
  if (scene.hover != null) {
    const hx = Math.round(scene.hover) + 0.5;
    ctx.strokeStyle = C.ink;
    ctx.globalAlpha = 0.55;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(hx, open ? tracksTop : ruler.h);
    ctx.lineTo(hx, open ? segax.y : height - 4);
    ctx.stroke();
    ctx.globalAlpha = 1;
  }
  return { segs, W, tx0, tx1, ramp };
}
