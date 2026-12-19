/**
 * The viewer's page: what is shown (a gene's surroundings on its chromosome, which group the
 * others are compared with, which motifs), kept in the address after `#` so that a place can be
 * linked to, and the controls around the drawing (view.ts).
 *
 * The landscape is read by place and by zoom: whenever the view moves, the stretch in view is
 * asked for at the zoom that fits the drawing, from one gene's surroundings to the chromosome.
 */
import { figure } from "./figure";
import "./style.css";
import {
  floats, get, ints,
  type AlongOut, type Change, type Found, type Locus, type MotifInfo, type ProjectInfo, type SitesOut,
  type TrackInfo, type Transcript,
} from "./api";
import {
  ABOVE, P, dist, draw, isReference, nearest, openWindows, rampIndex, refValues,
  type Field, type Gene, type Layout, type Scene, type Sites,
} from "./view";

const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;
const cv = $<HTMLCanvasElement>("cv");
const stage = $("stage");
const tip = $("tip");
const note = $("note");
const MINSPAN = 500;
/** The open stretches are drawn at one scale, however many there are: this many bases a pixel. */
const OPEN_SCALE = 10;
/** Stretches the page was asked to show side by side (`stretches=a,b;c,d`, as a picture's several
 *  views): they take the place of the open stretches until another way to show is chosen. */
let picked: [number, number][] | null = null;
let pickedGene = "";
const GENES_BELOW = 3_000_000;
const MOTIFS_BELOW = 400_000;
const SHOWN_BIOTYPES = new Set(["protein_coding", "lncRNA"]);
const esc = (s: string) => s.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
const num = (v: number) => Math.round(v).toLocaleString("en-GB");
const length = (bp: number) =>
  bp >= 1e6 ? `${(bp / 1e6).toFixed(bp >= 2e7 ? 0 : 1)} Mb` : bp >= 1000 ? `${(bp / 1000).toFixed(bp >= 20000 ? 0 : 1)} kb` : `${Math.round(bp)} bp`;

let project: ProjectInfo;
let locus: Locus | null = null;
let layout: Layout | null = null;
let chosen: string[] = []; // the motifs shown, by id
let opening = 0;
const asked = new WeakMap<Field, number>(); // the width of the view a field was read for
const scene: Scene = {
  extent: [-100000, 100000], window: [-100000, 100000], tracks: [], genes: [], genesNote: "", motifs: [],
  motifsNote: "", ref: {}, draw: {}, full: {}, mode: "whole", v0: -100000, v1: 100000, u0: 0, u1: 200000, hover: null, windows: [], piece: null, pieceBases: 100, importance: null,
};

// ---- the address: what is shown, after the # ------------------------------------------
function wanted(): URLSearchParams {
  const out = new URLSearchParams(location.search);
  for (const [k, v] of new URLSearchParams(location.hash.replace(/^#/, ""))) out.set(k, v);
  return out;
}
function remember(): void {
  if (!locus) return;
  const p = new URLSearchParams();
  p.set("gene", locus.gene.name);
  if (scene.v0 !== scene.window[0] || scene.v1 !== scene.window[1]) p.set("view", `${Math.round(scene.v0)},${Math.round(scene.v1)}`);
  if (picked) p.set("stretches", picked.map((r) => `${Math.round(r[0])},${Math.round(r[1])}`).join(";"));
  else if (scene.mode === "open") p.set("mode", "open");
  const refs = project.tracks.filter((t) => scene.ref[t.id] && scene.ref[t.id] !== t.reference).map((t) => `${t.id}:${scene.ref[t.id]}`);
  if (refs.length) p.set("ref", refs.join(";"));
  const drawn = project.tracks.filter((t) => scene.draw[t.id] && scene.draw[t.id] !== drawOf(t)).map((t) => `${t.id}:${scene.draw[t.id]}`);
  if (drawn.length) p.set("draw", drawn.join(";"));
  const scaled = project.tracks.filter((t) => scene.full[t.id] && scene.full[t.id] !== (t.full_at ?? 2)).map((t) => `${t.id}:${scene.full[t.id]}`);
  if (scaled.length) p.set("scale", scaled.join(";"));
  if (chosen.length) p.set("motifs", chosen.join(","));
  try {
    history.replaceState(null, "", `#${p.toString().replace(/%2C/g, ",").replace(/%3A/g, ":").replace(/%3B/g, ";")}`);
  } catch {
    /* a frame may refuse */
  }
}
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
      /* private window */
    }
  },
};

// ---- places: the genome's positions and the drawing's axis -----------------------------
const genomic = (rel: number) => (locus ? locus.tss + locus.strand * rel : 0);
const onAxis = (g: number) => (locus ? (g - locus.tss) * locus.strand : 0);
function toAxis(a: number, b: number): [number, number] {
  return locus!.strand === 1 ? [a - locus!.tss, b - locus!.tss] : [locus!.tss - b, locus!.tss - a];
}
/** The genome's stretch `[start, end)` of a stretch of the axis. */
function stretch(r0: number, r1: number): [number, number] {
  const a = genomic(r0);
  const b = genomic(r1);
  return [Math.max(0, Math.floor(Math.min(a, b))), Math.ceil(Math.max(a, b)) + 1];
}

// ---- reading the landscape --------------------------------------------------------------
function toField(out: AlongOut, info: TrackInfo, r0: number, r1: number): Field {
  const G = out.groups;
  // the positions of both kinds (most open, most changed) as one ascending list on the axis
  const points = new Map<number, Float32Array>();
  for (const [where, values] of [[out.open_at, out.open], [out.change_at, out.change]] as const) {
    if (!where || !values) continue;
    const at = ints(where);
    const all = floats(values);
    for (let i = 0; i < at.length; i++) points.set(onAxis(at[i]), all.subarray(i * G, (i + 1) * G));
  }
  const order = [...points.keys()].sort((a, b) => a - b);
  const n = order.length;
  const values = Array.from({ length: G }, () => new Float32Array(n));
  const mx = new Float32Array(n);
  const mean = new Float32Array(n);
  order.forEach((p, i) => {
    const row = points.get(p)!;
    let logs = 0;
    for (let g = 0; g < G; g++) {
      values[g][i] = row[g];
      if (row[g] > mx[i]) mx[i] = row[g];
      logs += Math.log(Math.max(row[g], 1e-4));
    }
    mean[i] = Math.exp(logs / G);
  });
  return { level: out.level, r0, r1, step: info.step, at: Float64Array.from(order), values, mx, mean };
}
async function read(info: TrackInfo, r0: number, r1: number, bins: number): Promise<Field> {
  const [start, end] = stretch(r0, r1);
  const out = await get<AlongOut>(`tracks/${encodeURIComponent(info.id)}/along`, { chrom: locus!.chrom, start, end, bins });
  return toField(out, info, r0, r1);
}
let fieldTimer = 0;
/** Ask for the stretch in view (and half a view on either side) when what is held does not
 *  cover it, or was read for another zoom. */
function fields(): void {
  if (!locus || scene.mode !== "whole") return;
  const width = scene.v1 - scene.v0;
  const stale = scene.tracks.some((t) => {
    const f = t.field;
    if (!f || f.r0 > scene.v0 || f.r1 < scene.v1) return true;
    const was = asked.get(f) ?? width;
    return f.level === 0 ? false : width < was / 1.7 || width > was * 1.7;
  });
  if (!stale) return;
  window.clearTimeout(fieldTimer);
  const here = locus;
  fieldTimer = window.setTimeout(() => {
    const r0 = Math.max(scene.extent[0], scene.v0 - width / 2);
    const r1 = Math.min(scene.extent[1], scene.v1 + width / 2);
    const columns = Math.round((layout ? layout.tx1 - layout.tx0 : 1000) * (window.devicePixelRatio || 1));
    const bins = Math.round((columns * (r1 - r0)) / width);
    for (const t of scene.tracks)
      read(t.info, r0, r1, bins).then((f) => {
        if (locus !== here) return;
        asked.set(f, width);
        t.field = f;
        request();
      }, () => undefined);
  }, 70);
}

// ---- genes, motifs and bases of the stretch in view --------------------------------------
function sitesOf(id: string, out: SitesOut): Sites {
  const pairs = out.starts.map((g, i) => [toAxis(g, g + out.width)[0], out.scores[i]] as [number, number]);
  pairs.sort((a, b) => a[0] - b[0]);
  const scores = pairs.map((p) => p[1]);
  return {
    id, name: out.name, width: out.width, at: pairs.map((p) => p[0]), score: scores,
    lo: Math.min(...scores, Infinity), hi: Math.max(...scores, -Infinity),
  };
}
let held = { genes: [0, 0] as [number, number], motifs: [0, 0] as [number, number], ids: "", imp: [0, 0] as [number, number] };
let aroundTimer = 0;
function around(): void {
  if (!locus) return;
  const [a, b] = scene.mode === "open" ? scene.window : [scene.v0, scene.v1];
  const width = b - a;
  const here = locus;
  const wantGenes = project.genome.genes && width <= GENES_BELOW;
  scene.genesNote = project.genome.genes && !wantGenes ? `Genes show below ${length(GENES_BELOW)}` : "";
  if (!wantGenes) {
    scene.genes = [];
    held.genes = [0, 0];
  }
  const wantMotifs = project.genome.sequence && chosen.length > 0 && width <= MOTIFS_BELOW;
  scene.motifsNote = chosen.length && !wantMotifs && project.genome.sequence ? `Motif sites show below ${length(MOTIFS_BELOW)}` : "";
  if (!wantMotifs) {
    scene.motifs = [];
    held.motifs = [0, 0];
  }
  const needGenes = wantGenes && (held.genes[0] > a || held.genes[1] < b);
  const needMotifs = wantMotifs && (held.motifs[0] > a || held.motifs[1] < b || held.ids !== chosen.join(","));
  // values per base (an importance): where they are, for the stretch in view
  const [va, vb] = stretch(a, b);
  const wantImp = (project.per_base ?? []).some((p) => p.chrom === here.chrom && p.end > va && p.start < vb);
  if (!wantImp) scene.importance = null;
  const needImp = wantImp && (held.imp[0] > a || held.imp[1] < b || !scene.importance || width < (scene.importance.r1 - scene.importance.r0) / 4);
  if (!needGenes && !needMotifs && !needImp) return;
  window.clearTimeout(aroundTimer);
  aroundTimer = window.setTimeout(() => {
    const r0 = Math.max(scene.extent[0], a - width / 2);
    const r1 = Math.min(scene.extent[1], b + width / 2);
    const [g0, g1] = stretch(r0, r1);
    if (needGenes)
      get<Transcript[]>("genes", { chrom: here.chrom, start: g0, end: g1 }).then((all) => {
        if (locus !== here) return;
        held.genes = [r0, r1];
        scene.genes = all.filter((t) => SHOWN_BIOTYPES.has(t.biotype) || t.gene_id === here.gene.id).map((t): Gene => {
          const [start, end] = toAxis(t.start, t.end);
          const flip = (xs: [number, number][]) => xs.map(([p, q]) => toAxis(p, q)).sort((p, q) => p[0] - q[0]);
          return { name: t.name, start, end, exons: flip(t.exons), cds: flip(t.cds), forward: t.strand === here.strand, focus: t.gene_id === here.gene.id };
        });
        request();
      }, () => undefined);
    if (needImp) {
      const columns = Math.round((layout ? layout.tx1 - layout.tx0 : 1000) * (window.devicePixelRatio || 1) * 2);
      get<{ bins: number; values: string }>("bases/overview", { chrom: here.chrom, start: g0, end: g1, bins: columns }).then((o) => {
        if (locus !== here) return;
        held.imp = [r0, r1];
        const bin = atob(o.values);
        const values = new Uint8Array(bin.length);
        for (let i = 0; i < bin.length; i++) values[i] = bin.charCodeAt(here.strand === 1 ? i : bin.length - 1 - i);
        scene.importance = o.bins ? { r0, r1, values } : null;
        request();
      }, () => undefined);
    }
    if (needMotifs) {
      const ids = chosen.join(",");
      get<Record<string, SitesOut>>("motifs", { chrom: here.chrom, start: g0, end: g1, ids }).then((found) => {
        if (locus !== here) return;
        held.motifs = [r0, r1];
        held.ids = ids;
        scene.motifs = chosen.filter((id) => found[id]).map((id) => sitesOf(id, found[id]));
        request();
      }, () => undefined);
    }
  }, 90);
}
// ---- the DNA of a piece, in a panel of its own under the tracks ---------------------------
const PAIR: Record<string, string> = { A: "T", C: "G", G: "C", T: "A", N: "N" };
let piece: {
  gene: string; r0: number; text: string; sites: { id: string; name: string; width: number; at: number[] }[];
  imp: { title: string; strongest: number; largest: number; tracks: { label: string; values: Float32Array }[] } | null;
} | null = null;
let everyMotif = false; // in the DNA: every motif with a site there, or only those shown in the tracks
let pieceTimer = 0;
let wanted_ = ""; // the stretch last asked for
function pieceBases(): number {
  const W = stage.clientWidth;
  return Math.max(30, Math.floor((W - (W < 560 ? 0 : 124)) / 9));
}
/** Show the bases of the chosen piece, as the gene's strand reads, and every motif with a site on them. */
function dna(): void {
  const box = $("dna");
  if (scene.piece == null || !locus || !project.genome.sequence) {
    box.hidden = true;
    return;
  }
  box.hidden = false;
  const n = scene.pieceBases;
  const r0 = Math.round(scene.piece - n / 2);
  // more than is shown is read at once (two pieces on either side), so that the sequence can be
  // moved along without waiting; read again when what is shown comes near its end
  const held_ = piece && piece.gene === locus.gene.id ? piece : null;
  const room = held_ ? Math.min(r0 - held_.r0, held_.r0 + held_.text.length - (r0 + n)) : -1;
  if (room < n / 2 && wanted_ !== `${locus.gene.id}:${Math.round(r0 / n)}`) {
    wanted_ = `${locus.gene.id}:${Math.round(r0 / n)}`;
    const c0 = r0 - 2 * n;
    const m = 5 * n;
    window.clearTimeout(pieceTimer);
    const here = locus;
    pieceTimer = window.setTimeout(() => {
      const g0 = Math.max(0, here.strand === 1 ? here.tss + c0 : here.tss - c0 - m);
      Promise.all([
        get<{ start: number; sequence: string }>("sequence", { chrom: here.chrom, start: g0, end: g0 + m }),
        get<Record<string, SitesOut>>("motifs", { chrom: here.chrom, start: g0, end: g0 + m, ids: "*" }),
        get<{ title: string; strongest: number; largest: number; tracks: { label: string; values: string }[] }>("bases", { chrom: here.chrom, start: g0, end: g0 + m }),
      ]).then(([s, found, per]) => {
        if (locus !== here) return;
        const text = here.strand === 1 ? s.sequence : s.sequence.split("").reverse().map((c) => PAIR[c] ?? "N").join("");
        const sites = Object.entries(found).map(([id, m]) => ({ id, name: m.name, width: m.width, at: m.starts.map((g) => toAxis(g, g + m.width)[0]) }))
          .sort((a, b) => Math.min(...a.at) - Math.min(...b.at));
        // a value a base, in the order the bases are shown
        const imp = per.tracks.length
          ? { title: per.title, strongest: per.strongest, largest: per.largest, tracks: per.tracks.map((t) => {
              const values = floats(t.values);
              return { label: t.label, values: here.strand === 1 ? values : values.reverse() };
            }) }
          : null;
        piece = { gene: here.gene.id, r0: c0, text, sites, imp };
        paint();
      }, () => undefined);
    }, 60);
  }
  paint();
}
function paint(): void {
  const c = $<HTMLCanvasElement>("dna-cv");
  const x = c.getContext("2d");
  if (!x || !locus || scene.piece == null) return;
  const W = stage.clientWidth;
  const narrow = W < 560;
  const G = narrow ? 0 : 124;
  const n = scene.pieceBases;
  const r0 = Math.round(scene.piece - n / 2);
  const cw = (W - G) / n;
  const ready = piece && piece.gene === locus.gene.id && piece.r0 <= r0 && piece.r0 + piece.text.length >= r0 + n ? piece : null;
  const o = ready ? r0 - ready.r0 : 0; // where the shown bases start in what was read
  const [g0, g1] = stretch(r0, r0 + n - 1);
  $("dna-title").textContent = `DNA at ${dist(r0 + n / 2, 10)} from the start · ${locus.chrom}:${num(g0)}–${num(g1 - 1)} · ${n} bases, as the strand of ${locus.gene.name} reads · drag it to move along`;
  const all = ready ? ready.sites.filter((m) => m.at.some((q) => q + m.width > r0 && q < r0 + n)) : [];
  const rows = everyMotif ? all : all.filter((m) => chosen.includes(m.id));
  const others = all.length - rows.length;
  const more = $("dna-all");
  more.hidden = !ready || (!everyMotif && !others);
  more.textContent = everyMotif ? "Only the motifs shown above" : `${others} other motif${others === 1 ? "" : "s"} with a site here`;
  const RH = 18;
  const top = 22;
  const imp = ready?.imp ?? null;
  const IH = 38;
  // the bases some variant of the sequence changes here, as they read on this strand: per shown
  // base, what it becomes and in which sequences
  const COMP: Record<string, string> = { A: "T", C: "G", G: "C", T: "A" };
  const changed = new Map<number, Map<string, Set<string>>>();
  const variantIds = new Set<string>();
  for (const t of scene.tracks)
    for (const vr of t.info.source?.variants ?? []) {
      if (vr.chrom && vr.chrom !== locus.chrom) continue;
      variantIds.add(vr.id);
      const label = t.info.groups.find((g) => g.id === vr.id)?.label ?? vr.id;
      for (const [pos, , alt] of vr.edits) {
        const i = onAxis(pos) - r0;
        if (i < 0 || i >= n) continue;
        const letter = locus.strand === 1 ? alt : (COMP[alt] ?? alt);
        if (!changed.has(i)) changed.set(i, new Map());
        const at = changed.get(i)!;
        if (!at.has(letter)) at.set(letter, new Set());
        at.get(letter)!.add(label);
      }
    }
  const changedRows = Math.max(0, ...[...changed.values()].map((m) => m.size));
  const CH = changedRows ? changedRows * 20 + 16 : 0;
  const H = top + 26 + CH + (imp ? 18 + imp.tracks.length * IH : 0) + Math.max(1, rows.length) * RH + 4;
  const dpr = window.devicePixelRatio || 1;
  c.width = Math.round(W * dpr);
  c.height = Math.round(H * dpr);
  c.style.height = `${H}px`;
  x.setTransform(dpr, 0, 0, dpr, 0, 0);
  x.clearRect(0, 0, W, H);
  const css = getComputedStyle(document.documentElement);
  const v = (name: string) => css.getPropertyValue(name).trim();
  const BASE: Record<string, string> = { A: v("--a"), C: v("--c"), G: v("--g"), T: v("--t") };
  const mono = 'ui-monospace, "SF Mono", "Cascadia Mono", Menlo, Consolas, monospace';
  const sans = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
  // the funnel of the tracks runs on into the bases
  x.fillStyle = v("--ink");
  x.globalAlpha = 0.1;
  x.fillRect(G, 0, W - G, top + 20);
  x.globalAlpha = 1;
  x.font = `400 10px ${mono}`;
  x.fillStyle = v("--ink-2");
  for (let r = Math.ceil(r0 / 10) * 10; r < r0 + n; r += 10) {
    const tx = G + (r - r0 + 0.5) * cw;
    x.fillRect(Math.round(tx), top - 6, 1, 4);
    if (r % 20 === 0) {
      const t = dist(r, 10);
      const tw = x.measureText(t).width;
      x.fillText(t, Math.min(W - tw, Math.max(G, tx - tw / 2)), top - 10);
    }
  }
  if (!narrow) {
    x.font = `400 11px ${sans}`;
    x.fillText("Sequence", 0, top + 13);
  }
  if (!ready) {
    x.font = `400 11px ${sans}`;
    x.fillText("Reading…", G + 2, top + 13);
    return;
  }
  x.textAlign = "center";
  x.font = `600 ${Math.min(13, cw * 1.3)}px ${mono}`;
  for (let i = 0; i < n; i++) {
    const letter = ready.text[o + i];
    const bx = G + i * cw;
    x.fillStyle = v("--panel");
    x.fillRect(bx, top, cw - 1, 18);
    x.fillStyle = BASE[letter] ?? v("--ink-3");
    x.globalAlpha = 0.16;
    x.fillRect(bx, top, cw - 1, 18);
    x.globalAlpha = 1;
    x.fillText(letter, bx + cw / 2 - 0.5, top + 13.5);
  }
  x.textAlign = "left";
  let y = top + 26;
  if (changedRows) {
    const names = new Set<string>();
    x.textAlign = "center";
    x.font = `600 ${Math.min(13, cw * 1.3)}px ${mono}`;
    for (const [i, letters] of changed) {
      let k = 0;
      for (const [letter, who] of letters) {
        for (const name of who) names.add(name);
        const bx = G + i * cw;
        x.fillStyle = BASE[letter] ?? v("--ink-3");
        x.globalAlpha = 0.38;
        x.fillRect(bx, y + k * 20, cw - 1, 18);
        x.globalAlpha = 1;
        x.fillStyle = v("--ink");
        x.fillText(letter, bx + cw / 2 - 0.5, y + k * 20 + 13.5);
        k++;
      }
    }
    x.textAlign = "left";
    x.font = `400 11px ${sans}`;
    x.fillStyle = v("--ink-2");
    if (!narrow) x.fillText("Changed to", 0, y + 13);
    const list = [...names];
    const shown = list.slice(0, 3).join(", ") + (list.length > 3 ? ` and ${list.length - 3} more` : "");
    x.fillStyle = v("--ink-3");
    x.fillText(`in ${list.length} of ${variantIds.size} sequences: ${shown}`, G + 2, y + changedRows * 20 + 10);
    y += CH;
  }
  if (imp) {
    // how much each base counts: its letter as tall as that, upside down under the line when it
    // counts against; the tallest letter of the piece fills the row, unless the piece counts for little
    let tallest = imp.strongest * 0.12;
    for (const t of imp.tracks) for (let i = 0; i < n; i++) tallest = Math.max(tallest, Math.abs(t.values[o + i] ?? 0));
    x.font = `400 11px ${sans}`;
    x.fillStyle = v("--ink-3");
    x.fillText(`${imp.title} · tallest letter here: ${Math.round((tallest / imp.largest) * 100)}% of the strongest base`, G + 2, y + 11);
    y += 18;
    for (const t of imp.tracks) {
      const mid = y + (IH - 2) * 0.62;
      x.fillStyle = v("--well");
      x.fillRect(G, y, W - G, IH - 2);
      x.fillStyle = v("--ink-3");
      x.globalAlpha = 0.45;
      x.fillRect(G, Math.round(mid), W - G, 1);
      x.globalAlpha = 1;
      x.textAlign = "center";
      x.font = `700 14px ${mono}`;
      for (let i = 0; i < n; i++) {
        const height = ((t.values[o + i] ?? 0) / tallest) * (IH - 2) * 0.58;
        if (Math.abs(height) < 0.7) continue;
        const letter = ready!.text[o + i];
        x.save();
        x.translate(G + i * cw + cw / 2 - 0.5, mid);
        x.scale(Math.min(1, cw / 9), height / 10);
        x.fillStyle = BASE[letter] ?? v("--ink-3");
        x.fillText(letter, 0, 0);
        x.restore();
      }
      x.textAlign = "left";
      if (!narrow) {
        x.font = `400 10.5px ${sans}`;
        x.fillStyle = v("--ink-2");
        const words_ = t.label.split(" ");
        let line = "";
        let ly = y + 13;
        for (const word of words_) {
          if (line && x.measureText(`${line} ${word}`).width > G - 12) {
            x.fillText(line, 0, ly);
            ly += 12;
            line = word;
          } else line = line ? `${line} ${word}` : word;
        }
        if (line) x.fillText(line, 0, ly);
      }
      y += IH;
    }
  }
  if (!rows.length) {
    x.font = `400 11px ${sans}`;
    x.fillStyle = v("--ink-3");
    x.fillText(all.length ? "None of the motifs shown above has a site here" : `None of the ${project.motifs.length} motifs has a site here`, G + 2, y + 12);
  }
  for (const row of rows) {
    x.fillStyle = v("--well");
    x.fillRect(G, y, W - G, RH - 4);
    x.fillStyle = v("--ink");
    x.globalAlpha = 0.7;
    for (const q of row.at) {
      const a = G + Math.max(0, q - r0) * cw;
      const b = G + Math.min(n, q + row.width - r0) * cw;
      if (b > a) x.fillRect(a, y + 1, b - a - 1, RH - 6);
    }
    x.globalAlpha = 1;
    x.font = `400 11px ${mono}`;
    x.fillStyle = v("--ink-2");
    x.fillText(row.name.length > 15 ? `${row.name.slice(0, 14)}…` : row.name, narrow ? 4 : 0, y + RH - 7);
    y += RH;
  }
}

// ---- opening a gene's surroundings ------------------------------------------------------
async function open(gene: string, view?: [number, number], spot?: [number, number]): Promise<void> {
  const mine = ++opening;
  tip.hidden = true;
  scene.hover = null;
  try {
    const found = await get<Locus>("locus", { gene });
    if (mine !== opening) return;
    locus = found;
    const here = found;
    scene.window = found.window;
    // the axis runs along the whole chromosome, as far as some track reaches
    const reach = Math.max(0, ...project.tracks.map((t) => t.chromosomes?.[found.chrom] ?? 0));
    const ends = reach ? [onAxis(0), onAxis(reach)] : found.window;
    scene.extent = [Math.min(ends[0], ends[1], found.window[0]), Math.max(ends[0], ends[1], found.window[1])];
    scene.tracks = project.tracks.filter((t) => t.groups?.length && (t.chromosomes?.[found.chrom] || found.tracks.some((r) => r.track === t.id)))
      .map((info) => ({ info, field: null, own: null, marks: marksOf(info, found.chrom) }));
    // tracks of boxes: this chromosome's, counted from this gene's start
    scene.boxes = [];
    for (const t of project.tracks.filter((x) => x.kind === "boxes"))
      get<{ start: number; end: number; label: string; score: number | null }[]>(`tracks/${encodeURIComponent(t.id)}/boxes`, { chrom: found.chrom }).then((all) => {
        if (locus !== here) return;
        const scores = all.map((b) => b.score).filter((v): v is number => v != null);
        const lo = Math.min(...scores);
        const hi = Math.max(...scores);
        const items = all.map((b) => {
          const [a, c] = toAxis(b.start, b.end);
          return { a, b: c, label: b.label, shade: b.score == null || !(hi > lo) ? 1 : (b.score - lo) / (hi - lo) };
        }).sort((p, q) => p.a - q.a);
        const order = project.tracks.map((x) => x.id);
        scene.boxes = [...(scene.boxes ?? []).filter((b) => b.id !== t.id), { id: t.id, label: t.label, draw: t.draw, items }]
          .sort((p, q) => order.indexOf(p.id) - order.indexOf(q.id));
        request();
      }, () => undefined);
    // the stretches marked on this chromosome, counted from this gene's start
    scene.marks = (project.annotations ?? [])
      .filter((m) => m.chrom.replace(/^chr/, "") === found.chrom.replace(/^chr/, ""))
      .map((m) => {
        const [x, y] = [onAxis(m.start), onAxis(m.end)].sort((p, q) => p - q);
        return { a: x, b: y, label: m.label ?? "" };
      });
    scene.genes = [];
    scene.motifs = [];
    scene.piece = null;
    piece = null;
    wanted_ = "";
    if (picked && pickedGene && pickedGene !== found.gene.name) picked = null;
    if (picked) {
      pickedGene = found.gene.name;
      picked = picked.map(([a, b]) => [Math.max(found.window[0], a), Math.min(found.window[1], b)] as [number, number]).filter(([a, b]) => b - a >= 20);
      if (!picked.length) picked = null;
    }
    scene.windows = picked ?? [found.window];
    [scene.u0, scene.u1] = picked ? [0, total()] : openStart();
    held = { genes: [0, 0], motifs: [0, 0], ids: "", imp: [0, 0] };
    scene.importance = null;
    const at = spot ? ([onAxis(spot[0]), onAxis(spot[1])].sort((a, b) => a - b) as [number, number]) : view;
    [scene.v0, scene.v1] = at ?? found.window;
    note.hidden = scene.tracks.length > 0;
    if (!scene.tracks.length) note.textContent = `No track reaches the chromosome of ${found.gene.name}: its genes and motif sites are shown without one.`;
    const recent = store.get<string[]>("recent", []).filter((g) => g !== found.gene.name);
    store.set("recent", [found.gene.name, ...recent].slice(0, 8));
    words();
    recents();
    request();
    // the gene's own window, the model's values: what the stretches view and the first look show
    for (const t of scene.tracks)
      read(t.info, found.window[0], found.window[1], Math.min(40000, Math.max(4000, Math.ceil((found.window[1] - found.window[0]) / (t.info.step || 50)) + 1))).then((f) => {
        if (locus !== here) return;
        t.own = f;
        if (!picked) {
          scene.windows = openWindows(scene);
          [scene.u0, scene.u1] = openStart();
        }
        words();
        request();
      }, () => undefined);
  } catch (error) {
    if (mine !== opening) return;
    note.hidden = false;
    note.textContent = error instanceof Error ? error.message : String(error);
  }
}

// ---- drawing and the words around it ----------------------------------------------------
let raf = 0;
function request(): void {
  if (raf) return;
  raf = requestAnimationFrame(() => {
    raf = 0;
    if (!locus) return;
    fields();
    around();
    scene.pieceBases = pieceBases();
    layout = draw(cv, stage, scene);
    if (layout) {
      const button = $("motif-btn");
      button.style.top = `${layout.cfgY}px`;
      button.style.left = `${layout.cfgX}px`;
      button.classList.toggle("icon", layout.cfgIcon);
    }
    dna();
  });
}
/** How a track is drawn unless someone chose: as its file says, else bands when its groups are many. */
function drawOf(t: TrackInfo): "rows" | "band" {
  if (t.axis || (t.groups?.length ?? 0) < 3) return "rows";
  if (t.draw === "band" || t.draw === "rows") return t.draw;
  if (t.source?.draw === "band" || t.source?.draw === "rows") return t.source.draw;
  return t.groups.length > 8 ? "band" : "rows";
}
/** Where on the axis each group's sequence differs from the genome's. */
function marksOf(t: TrackInfo, chrom: string): Record<string, number[]> {
  const out: Record<string, number[]> = {};
  for (const v of t.source?.variants ?? [])
    if (!v.chrom || v.chrom === chrom) out[v.id] = v.edits.map((e) => onAxis(e[0])).sort((a, b) => a - b);
  return out;
}
function refLabel(trackId: string): string {
  const t = project.tracks.find((x) => x.id === trackId);
  const ref = scene.ref[trackId];
  if (ref === "mean") return "the mean of the groups";
  if (ref === ABOVE) return "the row above";
  return t?.groups.find((g) => g.id === ref)?.label ?? "";
}
function words(): void {
  if (!locus) return;
  const framed = document.documentElement.dataset.framed === "true";
  // in a host's frame the host names the project: the gene alone
  $("headline").innerHTML = `<em>${esc(locus.gene.name)}</em>${framed ? "" : ` <span>· ${esc(project.title)}</span>`}`;
  const [a, b] = scene.mode === "open" ? scene.window : [scene.v0, scene.v1];
  const [g0, g1] = stretch(a, b);
  $("coords").textContent = `${locus.chrom}:${num(g0)}–${num(g1 - 1)} · ${project.genome.name} · drawn in the direction of ${locus.gene.name} (${locus.strand === 1 ? "forward" : "reverse"} strand)`;
  for (const t of project.tracks) {
    const field = document.getElementById(`ref-${t.id}`)?.parentElement;
    if (field) field.hidden = !scene.tracks.some((x) => x.info.id === t.id);
  }
  const first = scene.tracks[0];
  const axis = first?.info.axis;
  $("legend-less").textContent = axis ? `more open towards ${axis.low}` : first ? `less open than ${refLabel(first.info.id)}` : "less open";
  $("legend-more").textContent = axis ? `towards ${axis.high}` : "more open";
  const full = (first && !axis && scene.full[first.info.id]) || 2;
  $("legend-lo").textContent = `${({ 2: "½", 4: "¼", 8: "⅛" } as Record<number, string>)[full] ?? `1/${full}`}×`;
  $("legend-hi").textContent = `${full}×`;
  const [w0, w1] = view();
  const width = w1 - w0;
  const step = width >= 2e6 ? 100000 : width >= 20000 ? 1000 : width >= 2000 ? 100 : 10;
  if (scene.mode === "whole") {
    $("readout").textContent = `${dist(scene.v0, step)} to ${dist(scene.v1, step)} · ${length(width)}`;
    $("hint").textContent = "Drag to move along the chromosome; zoom with − and +, with Ctrl and the wheel, a pinch or a double-click. Click a place and its DNA opens out below, with the motif sites on it.";
  } else {
    const all = total();
    const kind = picked ? "chosen" : "open";
    $("readout").textContent = width < all - 1
      ? `${scene.windows.length} ${kind} stretches · ${length(width)} of their ${length(all)}`
      : `${scene.windows.length} ${kind} stretches · ${(all / 1000).toFixed(1)} of ${Math.round((scene.window[1] - scene.window[0]) / 1000)} kb`;
    $("hint").textContent = picked ? "The stretches this view was opened on, side by side; the bands over the genes show where each lies. Zoom and move here as on the chromosome; click a place and its DNA opens out below." : "Only the stretches around the gene where some group is open, side by side; the bands over the genes show where each lies. Zoom and move here as on the chromosome; click a place and its DNA opens out below.";
  }
  const open_ = scene.mode === "open";
  $<HTMLButtonElement>("zin").disabled = width <= MINSPAN;
  $<HTMLButtonElement>("zout").disabled = width >= (open_ ? reach() : scene.extent[1] - scene.extent[0]) - 1;
  $<HTMLButtonElement>("zall").disabled = open_ ? width >= reach() - 1 : scene.v0 === scene.window[0] && scene.v1 === scene.window[1];
  $("zall").textContent = open_ ? "All stretches" : "The gene";
  for (const el of Array.from($("mode").children) as HTMLElement[]) el.setAttribute("aria-pressed", String(!picked && el.dataset.mode === scene.mode));
  cv.classList.toggle("pick", scene.mode === "open");
  remember();
}
/** The open stretches laid end to end: how long they are together. */
function total(): number {
  let t = 0;
  for (const r of scene.windows) t += r[1] - r[0];
  return t || 1;
}
/** How much of the stretches fits the tracks at the fixed scale. */
function span(): number {
  const px = layout ? layout.tx1 - layout.tx0 : Math.max(240, cv.clientWidth - 124);
  return Math.max(MINSPAN, px * OPEN_SCALE);
}
/** The most the stretches view shows: all of them, or what fits at the fixed scale when they are fewer. */
function reach(): number {
  if (picked) return total();
  return Math.max(total(), span());
}
/** The stretches as they first show, at the fixed scale: from the left when they all fit (the rest
 *  of the row stays empty), else the part around the gene's start. */
function openStart(): [number, number] {
  const fits = span();
  const all = total();
  if (all <= fits) return [0, fits];
  let cum = 0;
  let start = 0;
  for (const r of scene.windows) {
    if (r[1] >= 0) {
      start = cum + Math.max(0, -r[0]);
      break;
    }
    cum += r[1] - r[0];
    start = cum;
  }
  const a = Math.max(0, Math.min(all - fits, start - fits / 2));
  return [a, a + fits];
}
/** What is in view: positions on the chromosome, or along the open stretches laid end to end. */
function view(): [number, number] {
  return scene.mode === "open" ? [scene.u0, scene.u1] : [scene.v0, scene.v1];
}
/** Where on that axis a place of the drawing is. */
function axisAt(x: number): number {
  const segs = layout!.segs;
  let best = segs[0];
  for (const s of segs) if (x >= s.x0) best = s;
  return best.u + P(best, Math.max(best.x0, Math.min(best.x1, x))) - best.a;
}
function setView(a: number, b: number): void {
  const [e0, e1] = scene.mode === "open" ? [0, reach()] : scene.extent;
  const width = Math.max(MINSPAN, Math.min(e1 - e0, b - a));
  const mid = (a + b) / 2;
  a = mid - width / 2;
  b = mid + width / 2;
  if (a < e0) {
    b += e0 - a;
    a = e0;
  }
  if (b > e1) {
    a -= b - e1;
    b = e1;
  }
  if (scene.mode === "open") [scene.u0, scene.u1] = [a, b];
  else [scene.v0, scene.v1] = [a, b];
  words();
  request();
}
function zoom(factor: number, centre?: number): void {
  const [v0, v1] = view();
  const c = centre ?? (v0 + v1) / 2;
  setView(c - (c - v0) * factor, c + (v1 - c) * factor);
}

// ---- controls ---------------------------------------------------------------------------
function references(): void {
  const box = $("refs");
  box.innerHTML = "";
  // tracks of the same groups (two predictions for the same variants) are set together
  const same = (a: TrackInfo, b: TrackInfo) => !a.axis && !b.axis && a.groups?.length === b.groups?.length && a.groups.every((g, i) => g.id === b.groups[i].id);
  const led = new Map<string, TrackInfo[]>();
  for (const t of project.tracks) {
    if ((t.groups?.length ?? 0) < 2 || t.axis) continue; // one group, or an axis: nothing to choose
    const leader = project.tracks.find((x) => led.has(x.id) && same(x, t));
    if (leader) {
      led.get(leader.id)!.push(t);
      continue;
    }
    led.set(t.id, [t]);
  }
  const all = project.tracks.filter((t) => (t.groups?.length ?? 0) > 1 && !t.axis).length;
  for (const t of project.tracks) {
    if (!led.has(t.id)) continue;
    const with_ = led.get(t.id)!;
    const named = led.size > 1 || (all > with_.length);
    const field = document.createElement("div");
    field.className = "field";
    const id = `ref-${t.id}`;
    field.innerHTML = `<label class="lab" for="${esc(id)}">Compare with${named ? ` · ${esc(t.label)}` : ""}</label>`;
    const select = document.createElement("select");
    select.id = id;
    // with three groups or more, each can also be read against the one above it
    const above = t.groups.length > 2 ? [{ id: ABOVE, label: "The row above" }] : [];
    for (const g of [...t.groups, ...above, { id: "mean", label: "The mean of the groups" }]) {
      const o = document.createElement("option");
      o.value = g.id;
      o.textContent = g.label;
      select.appendChild(o);
    }
    select.value = scene.ref[t.id];
    select.onchange = () => {
      for (const x of with_) scene.ref[x.id] = select.value;
      words();
      request();
    };
    field.appendChild(select);
    box.appendChild(field);
    if (t.groups.length > 2) {
      // a row a group, or the compared group as a row and a thin band for each other
      const how = document.createElement("div");
      how.className = "field";
      how.innerHTML = `<span class="lab">Draw${named ? ` · ${esc(t.label)}` : ""}</span>`;
      const seg = document.createElement("div");
      seg.className = "seg";
      for (const [value, label] of [["rows", "Rows"], ["band", "Bands"]] as const) {
        const b = document.createElement("button");
        b.type = "button";
        b.textContent = label;
        b.setAttribute("aria-pressed", String(scene.draw[t.id] === value));
        b.onclick = () => {
          for (const x of with_) scene.draw[x.id] = value;
          for (const x of Array.from(seg.children)) x.setAttribute("aria-pressed", String(x === b));
          request();
        };
        seg.appendChild(b);
      }
      how.appendChild(seg);
      box.appendChild(how);
    }
    // the change at which the colour is full: wider for changes that go far beyond twofold
    const scale = document.createElement("div");
    scale.className = "field";
    scale.innerHTML = `<label class="lab" for="${esc(id)}-full">Full colour at${named ? ` · ${esc(t.label)}` : ""}</label>`;
    const pick = document.createElement("select");
    pick.id = `${id}-full`;
    for (const n of [...new Set([2, 4, 8, 16, 32, scene.full[t.id]])].sort((a, b) => a - b)) pick.add(new Option(`${n}×`, String(n)));
    pick.value = String(scene.full[t.id]);
    pick.onchange = () => {
      for (const x of with_) scene.full[x.id] = Number(pick.value);
      words();
      request();
    };
    scale.appendChild(pick);
    box.appendChild(scale);
  }
}
function recents(): void {
  const box = $("recent");
  box.innerHTML = "";
  for (const name of store.get<string[]>("recent", [])) {
    if (locus && name === locus.gene.name) continue;
    const b = document.createElement("button");
    b.type = "button";
    b.className = "chip";
    b.innerHTML = `<em>${esc(name)}</em>`;
    b.onclick = () => void open(name);
    box.appendChild(b);
  }
}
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
      remember();
      request();
    };
    box.appendChild(b);
  }
}

/** A box to type in with a list under it: arrows and Enter pick, Escape closes. */
function finder<T>(input: HTMLInputElement, menu: HTMLElement, find: (text: string) => Promise<T[]> | T[], row: (item: T) => string, pick: (item: T) => void): void {
  let items: T[] = [];
  let at = 0;
  let turn = 0;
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
  const choose = (i: number) => {
    const item = items[i];
    if (!item) return;
    menu.hidden = true;
    input.value = "";
    input.blur();
    pick(item);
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

// ---- the largest changes in the genome ----------------------------------------------------
let shown = 12;
async function changes(): Promise<void> {
  const t = project.tracks.find((x) => x.groups?.length > 1 && Object.keys(x.chromosomes ?? {}).length);
  const box = $("changes");
  box.hidden = !t;
  if (!t) return;
  const group = $<HTMLSelectElement>("chg-group");
  const ref = $<HTMLSelectElement>("chg-ref");
  if (!group.options.length) {
    for (const g of t.groups) group.add(new Option(g.label, g.id));
    for (const g of [...t.groups, { id: "mean", label: "The mean of the groups" }]) ref.add(new Option(g.label, g.id));
    // along an axis: its high end against its low end
    const now = scene.ref[t.id] ?? t.reference;
    ref.value = t.axis || now === ABOVE ? t.groups[0].id : now;
    group.value = t.axis ? t.groups[t.groups.length - 1].id : (t.groups.find((g) => g.id !== ref.value)?.id ?? t.groups[0].id);
    group.onchange = ref.onchange = () => {
      shown = 12;
      void changes();
    };
    $("chg-more").onclick = () => {
      shown += 24;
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
    const ramp = layout?.ramp;
    for (const c of found.slice(0, shown)) {
      const b = document.createElement("button");
      b.type = "button";
      const times = c.fold >= 1 ? `${c.fold.toFixed(1)}× more open` : `${(1 / c.fold).toFixed(1)}× less open`;
      const colour = ramp ? ramp[rampIndex(c.fold, 1)] : "transparent";
      b.innerHTML = `<i style="background:${colour}"></i><span class="g">${esc(c.gene || c.chrom)}</span><span class="f">${times}</span><span class="p">${esc(c.chrom)}:${num(c.at)}</span>`;
      b.title = `${c.chrom}:${num(c.start)}–${num(c.end)}`;
      b.onclick = () => {
        const pad = Math.max(2500, (c.end - c.start) * 3);
        // rows read against the one above already show this pair when it is two rows in a row
        const k = t.groups.findIndex((g) => g.id === group.value);
        const shows = scene.ref[t.id] === ABOVE && k > 0 && t.groups[k - 1].id === ref.value;
        if (!t.axis && !shows) {
          scene.ref[t.id] = ref.value;
          const select = document.getElementById(`ref-${t.id}`) as HTMLSelectElement | null;
          if (select) select.value = ref.value;
        }
        scene.mode = "whole";
        if (c.gene) void open(c.gene, undefined, [c.start - pad, c.end + pad]);
        cv.scrollIntoView({ block: "nearest", behavior: "smooth" });
      };
      list.appendChild(b);
    }
    $("chg-more").hidden = found.length <= shown;
  } catch (error) {
    list.innerHTML = `<div class="none">${esc(error instanceof Error ? error.message : String(error))}</div>`;
  }
}

// ---- the pointer --------------------------------------------------------------------------
function locate(x: number) {
  if (!layout) return null;
  for (const s of layout.segs) if (x >= s.x0 && x <= s.x1) return { s, pos: P(s, x) };
  return null;
}
function showTip(x: number, y: number): void {
  const hit = locate(x);
  if (!hit || !locus || !layout) {
    scene.hover = null;
    tip.hidden = true;
    request();
    return;
  }
  scene.hover = x;
  const pos = hit.pos;
  const perPixel = (hit.s.b - hit.s.a) / (hit.s.x1 - hit.s.x0);
  const close = Math.abs(pos) < 25;
  let html = `<div class="pos"><b>${close ? "At the start" : dist(pos, perPixel > 2000 ? 1000 : 10)}</b>${close ? "" : " from the start"}<span>${locus.chrom}:${num(genomic(pos))}</span></div><table>`;
  for (const t of scene.tracks) {
    const f = scene.mode === "open" ? t.own : (t.field ?? t.own);
    if (scene.tracks.length > 1) html += `<tr><th colspan="3">${esc(t.info.label)}</th></tr>`;
    const i = f ? nearest(f, pos, Math.max(f.level || f.step, 3 * perPixel)) : -1;
    if (!f || i < 0) {
      html += `<tr><td colspan="3" class="r" style="text-align:left">nothing modelled here</td></tr>`;
      continue;
    }
    // many groups as bands: the compared group and the band under the pointer, not all of them
    const few = scene.draw[t.info.id] !== "band" || t.info.groups.length <= 8;
    const under = layout.strips.find((st) => st.track === t.info.id && y >= st.y0 && y < st.y1)?.gi;
    t.info.groups.forEach((g, gi) => {
      if (!few && gi !== under && !isReference(t.info, scene.ref[t.info.id], gi)) return;
      // along an axis of many steps: its two ends here, the curve below says the rest
      if (t.info.axis && t.info.groups.length > 4 && gi !== 0 && gi !== t.info.groups.length - 1) return;
      const value = f.values[gi][i];
      const r = refValues(f, t.info, scene.ref[t.info.id], gi)[i];
      let ratio = "";
      if (!isReference(t.info, scene.ref[t.info.id], gi)) {
        if (Math.max(value, r) < 0.15) ratio = "–";
        else {
          const q = (value + 0.03) / (r + 0.03);
          ratio = `<i class="sw" style="background:${layout!.ramp[rampIndex(value, r, scene.full[t.info.id] ?? 2)]}"></i>${q >= 10 ? q.toFixed(0) : q.toFixed(q >= 1 ? 1 : 2)}×`;
        }
      }
      html += `<tr><td>${esc(g.label)}</td><td class="n">${value.toFixed(2)}</td><td class="r">${ratio}</td></tr>`;
      if (!few && gi === under && g.note) html += `<tr><td colspan="3" class="r" style="text-align:left">${esc(g.note)}</td></tr>`;
    });
  }
  html += "</table>";
  for (const t of scene.tracks) {
    // along an axis: the curve at this place, from its low end to its high end
    const f = scene.mode === "open" ? t.own : (t.field ?? t.own);
    const axis = t.info.axis;
    const i = f && axis ? nearest(f, pos, Math.max(f.level || f.step, 3 * perPixel)) : -1;
    if (!f || !axis || i < 0) continue;
    const values = t.info.groups.map((_, gi) => f.values[gi][i]);
    const most = Math.max(0.3, ...values);
    const at = t.info.groups.map((g, gi) => `${(6 + (g.position ?? gi / Math.max(1, values.length - 1)) * 138).toFixed(1)},${(32 - (values[gi] / most) * 26).toFixed(1)}`);
    if (scene.tracks.length > 1) html += `<div class="sites" style="margin-top:6px">${esc(t.info.label)}</div>`;
    html += `<svg width="150" height="48" viewBox="0 0 150 48" style="display:block;margin-top:2px"><polyline points="${at.join(" ")}" fill="none" stroke="currentColor" stroke-width="1.5"/>` +
      at.map((p) => `<circle cx="${p.split(",")[0]}" cy="${p.split(",")[1]}" r="2.4" fill="currentColor"/>`).join("") +
      `<text x="6" y="46" font-size="10" fill="currentColor" opacity=".6">${esc(axis.low)}</text><text x="144" y="46" font-size="10" text-anchor="end" fill="currentColor" opacity=".6">${esc(axis.high)}</text></svg>`;
  }
  const reach = Math.max(8, 3 * perPixel);
  for (const row of layout.boxes) {
    const under = row.placed.filter((p) => y >= p.y - 2 && y <= p.y + 12 && x >= p.x0 - 2 && x <= p.x1 + 2);
    if (under.length) html += `<div class="sites">${esc(row.label)}: ${esc(under.map((p) => p.label || "a stretch").join(", "))}</div>`;
  }
  const near = scene.motifs.filter((m) => m.at.some((q) => q <= pos + reach && q + m.width >= pos - reach)).map((m) => m.name);
  if (near.length) html += `<div class="sites">Sites here: ${esc(near.join(", "))}</div>`;
  tip.innerHTML = html;
  tip.hidden = false;
  const tw = tip.offsetWidth;
  const th = tip.offsetHeight;
  let left = x + 14;
  if (left + tw > layout.W) left = x - tw - 14;
  if (left < 0) left = Math.max(0, Math.min(layout.W - tw, x - tw / 2));
  tip.style.left = `${left}px`;
  tip.style.top = `${Math.max(0, Math.min(cv.clientHeight - th, y + 16))}px`;
  request();
}
const points: Record<number, { x: number; y: number }> = {};
let drag: { x: number; v0: number; v1: number } | null = null;
let pinch: { d: number; v0: number; v1: number; c: number } | null = null;
let moved = false;
const local = (e: PointerEvent | MouseEvent | WheelEvent) => {
  const b = cv.getBoundingClientRect();
  return { x: e.clientX - b.left, y: e.clientY - b.top };
};
cv.addEventListener("pointerdown", (e) => {
  const q = local(e);
  points[e.pointerId] = q;
  moved = false;
  try {
    cv.setPointerCapture(e.pointerId);
  } catch {
    /* fine */
  }
  const ids = Object.keys(points).map(Number);
  const [v0, v1] = view();
  if (ids.length === 2 && layout?.segs.length) {
    const a = points[ids[0]];
    const b = points[ids[1]];
    pinch = { d: Math.abs(a.x - b.x) || 1, v0, v1, c: axisAt((a.x + b.x) / 2) };
    drag = null;
  } else drag = { x: q.x, v0, v1 };
});
cv.addEventListener("pointermove", (e) => {
  const q = local(e);
  if (points[e.pointerId]) points[e.pointerId] = q;
  if (pinch && layout) {
    const ids = Object.keys(points).map(Number);
    if (ids.length < 2) return;
    const f = pinch.d / (Math.abs(points[ids[0]].x - points[ids[1]].x) || 1);
    const c = pinch.c;
    tip.hidden = true;
    scene.hover = null;
    setView(c - (c - pinch.v0) * f, c + (pinch.v1 - c) * f);
    return;
  }
  if (drag && layout) {
    const dx = q.x - drag.x;
    if (Math.abs(dx) > 3) moved = true;
    if (moved) {
      const bp = (dx * (drag.v1 - drag.v0)) / (layout.tx1 - layout.tx0);
      cv.classList.add("grab");
      tip.hidden = true;
      scene.hover = null;
      setView(drag.v0 - bp, drag.v1 - bp);
      return;
    }
  }
  if (e.pointerType !== "touch" || !drag) showTip(q.x, q.y);
});
function up(e: PointerEvent): void {
  const q = points[e.pointerId];
  delete points[e.pointerId];
  cv.classList.remove("grab");
  if (q && !moved && e.type === "pointerup") {
    const hit = locate(q.x);
    if (hit && project.genome.sequence) {
      scene.piece = Math.round(hit.pos);
      request();
    }
  }
  drag = null;
  if (Object.keys(points).length < 2) pinch = null;
}
cv.addEventListener("pointerup", up);
cv.addEventListener("pointercancel", up);
cv.addEventListener("pointerleave", () => {
  scene.hover = null;
  tip.hidden = true;
  request();
});
// The wheel is the page's own (the tracks are tall: the page has to scroll). Along the chromosome
// one zooms with Ctrl and the wheel or a pinch (and − and +), and moves by scrolling sideways.
let howTimer = 0;
cv.addEventListener("wheel", (e) => {
  if (!layout?.segs.length) return;
  const sideways = Math.abs(e.deltaX) > Math.abs(e.deltaY);
  if (!sideways && !e.ctrlKey && !e.metaKey) {
    $("how").hidden = false;
    clearTimeout(howTimer);
    howTimer = window.setTimeout(() => ($("how").hidden = true), 1800);
    return;
  }
  e.preventDefault();
  const q = local(e);
  const s = layout.segs[0];
  const [v0, v1] = view();
  if (sideways) {
    const bp = (e.deltaX * (s.b - s.a)) / (s.x1 - s.x0);
    setView(v0 + bp, v1 + bp);
  } else zoom(Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.01), axisAt(q.x));
  showTip(q.x, q.y);
}, { passive: false });
cv.addEventListener("dblclick", (e) => {
  if (layout?.segs.length) zoom(0.4, axisAt(local(e).x));
});
cv.addEventListener("keydown", (e) => {
  const [v0, v1] = view();
  const width = v1 - v0;
  if (e.key === "ArrowLeft") setView(v0 - width * 0.15, v1 - width * 0.15);
  else if (e.key === "ArrowRight") setView(v0 + width * 0.15, v1 + width * 0.15);
  else if (e.key === "+" || e.key === "=") zoom(0.6);
  else if (e.key === "-" || e.key === "_") zoom(1 / 0.6);
  else if (e.key === "0") home();
  else return;
  e.preventDefault();
});
$("zin").onclick = () => zoom(0.5);
$("zout").onclick = () => zoom(2);
const home = () => (scene.mode === "open" ? setView(0, reach()) : setView(scene.window[0], scene.window[1]));
$("zall").onclick = home;
$("dna-left").onclick = () => {
  if (scene.piece != null) scene.piece -= Math.round(scene.pieceBases / 2);
  request();
};
$("dna-right").onclick = () => {
  if (scene.piece != null) scene.piece += Math.round(scene.pieceBases / 2);
  request();
};
$("dna-all").onclick = () => {
  everyMotif = !everyMotif;
  paint();
};
// the sequence itself moves: drag it, or scroll sideways over it
const dcv = $<HTMLCanvasElement>("dna-cv");
let slid: { x: number; piece: number } | null = null;
const baseWidth = () => (stage.clientWidth - (stage.clientWidth < 560 ? 0 : 124)) / scene.pieceBases;
const slide = (to: number) => {
  scene.piece = Math.max(scene.extent[0], Math.min(scene.extent[1], to));
  request();
};
dcv.addEventListener("pointerdown", (e) => {
  if (scene.piece == null) return;
  slid = { x: e.clientX, piece: scene.piece };
  try {
    dcv.setPointerCapture(e.pointerId);
  } catch {
    /* fine */
  }
  dcv.classList.add("grab");
});
dcv.addEventListener("pointermove", (e) => {
  if (slid) slide(slid.piece - (e.clientX - slid.x) / baseWidth());
});
const slidEnd = () => {
  slid = null;
  dcv.classList.remove("grab");
};
dcv.addEventListener("pointerup", slidEnd);
dcv.addEventListener("pointercancel", slidEnd);
dcv.addEventListener("wheel", (e) => {
  const d = Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : e.shiftKey ? e.deltaY : 0;
  if (!d || scene.piece == null) return;
  e.preventDefault();
  slide(scene.piece + d / baseWidth());
}, { passive: false });
$("dna-close").onclick = () => {
  scene.piece = null;
  request();
};
// the motifs' panel: what is shown, and a box to add one
const shut = () => {
  $("motif-panel").hidden = true;
  $("motif-btn").setAttribute("aria-expanded", "false");
};
$("motif-btn").onclick = () => {
  const panel = $("motif-panel");
  if (!panel.hidden) return shut();
  panel.style.top = `${(layout?.cfgY ?? 0) + 28}px`;
  panel.hidden = false;
  $("motif-btn").setAttribute("aria-expanded", "true");
  $<HTMLInputElement>("motif").focus();
};
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape") shut();
});
document.addEventListener("pointerdown", (e) => {
  if (!(e.target as HTMLElement).closest?.("#motif-panel, #motif-btn")) shut();
});
for (const el of Array.from($("mode").children) as HTMLElement[])
  el.onclick = () => {
    scene.mode = el.dataset.mode as Scene["mode"];
    if (picked) {
      picked = null;
      scene.windows = openWindows(scene);
      [scene.u0, scene.u1] = openStart();
    }
    scene.hover = null;
    tip.hidden = true;
    words();
    request();
  };

// ---- start --------------------------------------------------------------------------------
async function start(): Promise<void> {
  const want = wanted();
  const theme = want.get("theme");
  if (theme === "dark" || theme === "light") document.documentElement.dataset.theme = theme;
  if (window.self !== window.top) document.documentElement.dataset.framed = "true";
  try {
    project = await get<ProjectInfo>("project");
  } catch (error) {
    note.hidden = false;
    note.textContent = error instanceof Error ? error.message : String(error);
    return;
  }
  document.title = `${project.title} · patinir`;
  if (want.get("figure")) {
    // opened as a figure: the picture of the place itself, live (figure.ts); nothing of the rest
    figure(want, project);
    return;
  }
  // steps along an axis are read against their mean
  for (const t of project.tracks) scene.ref[t.id] = t.axis ? "mean" : t.reference;
  for (const t of project.tracks) scene.draw[t.id] = drawOf(t);
  for (const t of project.tracks) scene.full[t.id] = t.full_at && t.full_at > 1 ? t.full_at : 2;
  for (const pair of (want.get("scale") ?? "").split(";")) {
    const [track, n] = pair.split(":");
    if (project.tracks.some((t) => t.id === track) && Number(n) > 1) scene.full[track] = Number(n);
  }
  for (const pair of (want.get("draw") ?? "").split(";")) {
    const [track, how] = pair.split(":");
    if (project.tracks.some((t) => t.id === track) && (how === "rows" || how === "band")) scene.draw[track] = how;
  }
  for (const pair of (want.get("ref") ?? "").split(";")) {
    const [track, group] = pair.split(":");
    if (track && group && project.tracks.some((t) => t.id === track)) scene.ref[track] = group;
  }
  // two groups have no row above the row above: the first is what the other is compared with
  for (const t of project.tracks) if (scene.ref[t.id] === ABOVE && (t.groups?.length ?? 0) < 3) scene.ref[t.id] = t.groups[0].id;
  if (want.get("mode") === "open") scene.mode = "open";
  const byName = (name: string): MotifInfo | undefined =>
    project.motifs.find((m) => m.id === name) ?? project.motifs.find((m) => m.name.toLowerCase() === name.toLowerCase());
  const first = want.get("motifs")?.split(",") ?? store.get<string[] | null>("motifs", null) ?? project.start.motifs ?? [];
  chosen = [...new Set(first.map((name) => byName(name)?.id).filter((id): id is string => !!id))];
  references();
  motifChips();
  $("motif-btn").hidden = !project.genome.sequence || !project.motifs.length;

  finder<Found>(
    $<HTMLInputElement>("gene"), $("gene-menu"),
    (text) => get<Found[]>("search", { q: text }),
    (g) => `<span><em>${esc(g.name)}</em></span><small>${esc(g.chrom)}${g.tracks.length ? "" : " · no model"}</small>`,
    (g) => void open(g.id),
  );
  finder<MotifInfo>(
    $<HTMLInputElement>("motif"), $("motif-menu"),
    (text) => {
      const t = text.toLowerCase();
      const starts = project.motifs.filter((m) => m.name.toLowerCase().startsWith(t));
      const holds = project.motifs.filter((m) => !m.name.toLowerCase().startsWith(t) && (m.name.toLowerCase().includes(t) || m.id.toLowerCase().startsWith(t)));
      return [...starts, ...holds].filter((m) => !chosen.includes(m.id)).slice(0, 30);
    },
    (m) => `<span>${esc(m.name)}</span><small>${esc(m.id)} · ${m.width} bp</small>`,
    (m) => {
      chosen.push(m.id);
      store.set("motifs", chosen);
      motifChips();
      remember();
      request();
    },
  );

  const gene = want.get("gene") ?? project.start.gene ?? store.get<string[]>("recent", [])[0];
  const view = want.get("view")?.split(",").map(Number);
  const asked = (want.get("stretches") ?? "").split(";").map((r) => r.split(",").map(Number))
    .filter((r) => r.length === 2 && r.every(Number.isFinite) && r[1] > r[0]) as [number, number][];
  if (asked.length) {
    picked = asked.sort((p, q) => p[0] - q[0]).slice(0, 6);
    scene.mode = "open";
  }
  if (gene) await open(gene, view && view.length === 2 && view.every(Number.isFinite) ? [view[0], view[1]] : undefined);
  // `dna=a,b`: a piece opened into its bases from the start, as a picture's own (around its middle)
  const bases = (want.get("dna") ?? "").split(";")[0].split(",").map(Number);
  if (gene && bases.length === 2 && bases.every(Number.isFinite) && project.genome.sequence) {
    scene.piece = Math.round((bases[0] + bases[1]) / 2);
    request();
  }
  else {
    note.hidden = false;
    note.textContent = "Type a gene's name above to open its surroundings.";
  }
  if ("ResizeObserver" in window) new ResizeObserver(request).observe(stage);
  else (window as Window).addEventListener("resize", request);
  window.matchMedia?.("(prefers-color-scheme: dark)").addEventListener?.("change", request);
  new MutationObserver(request).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  window.addEventListener("hashchange", () => {
    const now = wanted().get("gene");
    if (now && locus && now !== locus.gene.name) void open(now);
  });
  window.setTimeout(() => void changes(), 400);
}
void start();
