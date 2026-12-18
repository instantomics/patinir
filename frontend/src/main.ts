/**
 * The viewer's page: what is shown (a gene's locus, which group the others are coloured
 * against, which motifs), kept in the address after `#` so that a place can be linked to, and
 * the controls around the drawing (view.ts).
 */
import "./style.css";
import {
  get, rows as toRows,
  type Found, type Locus, type MotifInfo, type ProjectInfo, type Region, type SitesOut, type Transcript,
} from "./api";
import {
  P, at, draw, kb, openWindows, rampIndex, refArray,
  type Gene, type Layout, type Loaded, type Scene, type Sites,
} from "./view";

const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;
const cv = $<HTMLCanvasElement>("cv");
const stage = $("stage");
const tip = $("tip");
const note = $("note");
const MINSPAN = 60;
const SHOWN_BIOTYPES = new Set(["protein_coding", "lncRNA"]);
const esc = (s: string) => s.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
const num = (v: number) => Math.round(v).toLocaleString("en-GB");

let project: ProjectInfo;
let locus: Locus | null = null;
let layout: Layout | null = null;
let chosen: string[] = []; // the motifs shown, by id
let opening = 0;
let sequence: { g0: number; g1: number; text: string } | null = null;
const scene: Scene = {
  extent: [-100000, 100000], tracks: [], genes: [], rowsKey: -1, rowsN: 1, motifs: [], ref: {},
  mode: "whole", v0: -100000, v1: 100000, hover: null, windows: [], bases: null,
};

// ---- the address: what is shown, after the # ------------------------------------------
function asked(): URLSearchParams {
  const out = new URLSearchParams(location.search);
  for (const [k, v] of new URLSearchParams(location.hash.replace(/^#/, ""))) out.set(k, v);
  return out;
}
function remember(): void {
  if (!locus) return;
  const p = new URLSearchParams();
  p.set("gene", locus.gene.name);
  if (scene.v0 > scene.extent[0] || scene.v1 < scene.extent[1]) p.set("view", `${Math.round(scene.v0)},${Math.round(scene.v1)}`);
  if (scene.mode === "open") p.set("mode", "open");
  const refs = project.tracks.filter((t) => scene.ref[t.id] && scene.ref[t.id] !== t.reference).map((t) => `${t.id}:${scene.ref[t.id]}`);
  if (refs.length) p.set("ref", refs.join(";"));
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

// ---- loading a locus ------------------------------------------------------------------
const genomic = (rel: number) => (locus ? locus.tss + locus.strand * rel : 0);

function load(info: ProjectInfo["tracks"][number], region: Region, values: Float32Array[]): Loaded {
  const n = values[0].length;
  const mx = new Float32Array(n);
  const mean = new Float32Array(n);
  let top = 0;
  for (let i = 0; i < n; i++) {
    let logs = 0;
    for (const row of values) {
      if (row[i] > mx[i]) mx[i] = row[i];
      logs += Math.log(Math.max(row[i], 1e-4));
    }
    mean[i] = Math.exp(logs / values.length);
    if (mx[i] > top) top = mx[i];
  }
  return {
    info, region, values, mx, mean, top: top || 1,
    off: (region.tss - locus!.tss) * locus!.strand, dir: locus!.strand * region.strand,
  };
}
function toAxis(a: number, b: number): [number, number] {
  return locus!.strand === 1 ? [a - locus!.tss, b - locus!.tss] : [locus!.tss - b, locus!.tss - a];
}
function sitesOf(id: string, out: SitesOut): Sites {
  const pairs = out.starts.map((g, i) => [toAxis(g, g + out.width)[0], out.scores[i]] as [number, number]);
  pairs.sort((a, b) => a[0] - b[0]);
  const scores = pairs.map((p) => p[1]);
  return {
    id, name: out.name, width: out.width, at: pairs.map((p) => p[0]), score: scores,
    lo: Math.min(...scores, Infinity), hi: Math.max(...scores, -Infinity),
  };
}
function span(): [number, number] {
  const a = genomic(scene.extent[0]);
  const b = genomic(scene.extent[1]);
  return [Math.min(a, b), Math.max(a, b)];
}
async function loadMotifs(ids: string[]): Promise<void> {
  if (!locus || !ids.length || !project.genome.sequence) return;
  const here = locus;
  const [g0, g1] = span();
  const found = await get<Record<string, SitesOut>>("motifs", { chrom: here.chrom, start: g0, end: g1, ids: ids.join(",") });
  if (locus !== here) return;
  for (const id of ids) {
    if (!found[id] || !chosen.includes(id)) continue;
    scene.motifs = scene.motifs.filter((m) => m.id !== id);
    scene.motifs.push(sitesOf(id, found[id]));
  }
  scene.motifs.sort((a, b) => chosen.indexOf(a.id) - chosen.indexOf(b.id));
  request();
}

async function open(gene: string, view?: [number, number]): Promise<void> {
  const mine = ++opening;
  tip.hidden = true;
  scene.hover = null;
  try {
    const found = await get<Locus>("locus", { gene });
    const windows = await Promise.all(
      found.tracks.map((r) => get<{ region: Region; shape: number[]; values: string }>(`tracks/${encodeURIComponent(r.track)}/window`, { gene: r.id })),
    );
    if (mine !== opening) return;
    locus = found;
    scene.extent = found.window;
    scene.tracks = found.tracks.map((r, i) => load(project.tracks.find((t) => t.id === r.track)!, windows[i].region, toRows(windows[i].values, windows[i].shape)));
    scene.genes = [];
    scene.rowsKey = -1;
    scene.motifs = [];
    scene.bases = null;
    sequence = null;
    scene.windows = openWindows(scene);
    [scene.v0, scene.v1] = view ?? scene.extent;
    note.hidden = scene.tracks.length > 0;
    if (!scene.tracks.length) note.textContent = `No track here has ${found.gene.name}: its genes and motif sites are shown without one.`;
    const recent = store.get<string[]>("recent", []).filter((g) => g !== found.gene.name);
    store.set("recent", [found.gene.name, ...recent].slice(0, 8));
    words();
    recents();
    request();
    if (project.genome.genes) {
      const [g0, g1] = span();
      get<Transcript[]>("genes", { chrom: found.chrom, start: g0, end: g1 }).then((all) => {
        if (locus !== found) return;
        scene.genes = all.filter((t) => SHOWN_BIOTYPES.has(t.biotype) || t.gene_id === found.gene.id).map((t): Gene => {
          const [start, end] = toAxis(t.start, t.end);
          const flip = (xs: [number, number][]) => xs.map(([a, b]) => toAxis(a, b)).sort((p, q) => p[0] - q[0]);
          return { name: t.name, start, end, exons: flip(t.exons), cds: flip(t.cds), forward: t.strand === found.strand, focus: t.gene_id === found.gene.id, row: 0, side: -1 };
        });
        scene.rowsKey = -1;
        request();
      }, () => undefined);
    }
    void loadMotifs(chosen);
  } catch (error) {
    if (mine !== opening) return;
    note.hidden = false;
    note.textContent = error instanceof Error ? error.message : String(error);
  }
}

// ---- the bases, close up --------------------------------------------------------------
let basesTimer = 0;
const PAIR: Record<string, string> = { A: "T", C: "G", G: "C", T: "A", N: "N" };
function bases(): void {
  if (!locus || !project.genome.sequence || scene.mode !== "whole" || scene.v1 - scene.v0 > 1500) {
    scene.bases = null;
    return;
  }
  const a = genomic(scene.v0);
  const b = genomic(scene.v1);
  const g0 = Math.floor(Math.min(a, b));
  const g1 = Math.ceil(Math.max(a, b));
  if (sequence && sequence.g0 <= g0 && sequence.g1 >= g1) {
    if (!scene.bases) place();
    return;
  }
  window.clearTimeout(basesTimer);
  const here = locus;
  basesTimer = window.setTimeout(() => {
    get<{ start: number; sequence: string }>("sequence", { chrom: here.chrom, start: Math.max(0, g0 - 1500), end: g1 + 1500 }).then((s) => {
      if (locus !== here) return;
      sequence = { g0: s.start, g1: s.start + s.sequence.length, text: s.sequence };
      place();
      request();
    }, () => undefined);
  }, 120);
}
function place(): void {
  if (!sequence || !locus) return;
  scene.bases = locus.strand === 1
    ? { rel0: sequence.g0 - locus.tss, text: sequence.text }
    : { rel0: locus.tss - sequence.g1, text: sequence.text.split("").reverse().map((c) => PAIR[c] ?? "N").join("") };
}

// ---- drawing and the words around it --------------------------------------------------
let raf = 0;
function request(): void {
  if (raf) return;
  raf = requestAnimationFrame(() => {
    raf = 0;
    bases();
    layout = locus ? draw(cv, stage, scene) : null;
  });
}
function refLabel(trackId: string): string {
  const t = project.tracks.find((x) => x.id === trackId);
  const ref = scene.ref[trackId];
  if (ref === "mean") return "the mean of the groups";
  return t?.groups.find((g) => g.id === ref)?.label ?? "";
}
function words(): void {
  if (!locus) return;
  const [e0, e1] = scene.extent;
  const [g0, g1] = span();
  // in a host's frame the host names the project: the gene alone
  const framed = document.documentElement.dataset.framed === "true";
  $("headline").innerHTML = `<em>${esc(locus.gene.name)}</em>${framed ? "" : ` <span>· ${esc(project.title)}</span>`}`;
  $("coords").textContent = `${locus.chrom}:${num(g0)}–${num(g1)} · ${project.genome.name} · ${locus.strand === 1 ? "forward" : "reverse"} strand, drawn in the gene's direction · start at ${num(locus.tss)}`;
  // a track that has no window here has nothing to colour
  for (const t of project.tracks) {
    const field = document.getElementById(`ref-${t.id}`)?.parentElement;
    if (field) field.hidden = !scene.tracks.some((x) => x.info.id === t.id);
  }
  const first = scene.tracks[0];
  $("legend-less").textContent = first ? `less open than ${refLabel(first.info.id)}` : "less open";
  const width = scene.v1 - scene.v0;
  const step = width >= 20000 ? 1000 : width >= 2000 ? 100 : 10;
  if (scene.mode === "whole") {
    $("readout").textContent = `${kb(scene.v0, step)} to ${kb(scene.v1, step)} · ${width >= 1000 ? `${(width / 1000).toFixed(width >= 20000 ? 0 : 1)} kb` : `${Math.round(width)} bp`}`;
    $("hint").textContent = "Scroll over the tracks to zoom, drag to move, double-click to zoom in. With the keyboard: arrows, + and −.";
  } else {
    let total = 0;
    for (const r of scene.windows) total += r[1] - r[0];
    $("readout").textContent = `${scene.windows.length} open stretches · ${(total / 1000).toFixed(1)} of ${Math.round((e1 - e0) / 1000)} kb`;
    $("hint").textContent = "Only the stretches where some group is open, side by side; the bands over the genes show where each lies. Click a stretch to look at it in the whole window.";
  }
  $<HTMLButtonElement>("zin").disabled = scene.mode !== "whole" || width <= MINSPAN;
  $<HTMLButtonElement>("zout").disabled = $<HTMLButtonElement>("zall").disabled = scene.mode !== "whole" || width >= e1 - e0;
  for (const b of Array.from($("mode").children) as HTMLElement[]) b.setAttribute("aria-pressed", String(b.dataset.mode === scene.mode));
  cv.classList.toggle("pick", scene.mode === "open");
  remember();
}
function setView(a: number, b: number): void {
  const [e0, e1] = scene.extent;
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
  scene.v0 = a;
  scene.v1 = b;
  words();
  request();
}
function zoom(factor: number, around?: number): void {
  if (scene.mode !== "whole") return;
  const c = around ?? (scene.v0 + scene.v1) / 2;
  setView(c - (c - scene.v0) * factor, c + (scene.v1 - c) * factor);
}

// ---- controls -------------------------------------------------------------------------
function references(): void {
  const box = $("refs");
  box.innerHTML = "";
  for (const t of project.tracks) {
    if (!t.groups?.length) continue;
    const field = document.createElement("div");
    field.className = "field";
    const id = `ref-${t.id}`;
    field.innerHTML = `<label class="lab" for="${esc(id)}">Coloured against${project.tracks.length > 1 ? ` · ${esc(t.label)}` : ""}</label>`;
    const select = document.createElement("select");
    select.id = id;
    for (const g of [...t.groups, { id: "mean", label: "The mean of the groups" }]) {
      const o = document.createElement("option");
      o.value = g.id;
      o.textContent = g.label;
      select.appendChild(o);
    }
    select.value = scene.ref[t.id];
    select.onchange = () => {
      scene.ref[t.id] = select.value;
      words();
      request();
    };
    field.appendChild(select);
    box.appendChild(field);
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
      scene.motifs = scene.motifs.filter((x) => x.id !== id);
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
  let asked = 0;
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
    const mine = ++asked;
    if (!text) {
      menu.hidden = true;
      return;
    }
    window.setTimeout(async () => {
      if (mine !== asked) return;
      try {
        const found = await find(text);
        if (mine !== asked) return;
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

// ---- the pointer ----------------------------------------------------------------------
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
  const close = Math.abs(pos) < 25;
  let html = `<div class="pos"><b>${close ? "At the start" : kb(pos, 10)}</b>${close ? "" : " from the start"}<span>${locus.chrom}:${num(genomic(pos))}</span></div><table>`;
  for (const t of scene.tracks) {
    if (scene.tracks.length > 1) html += `<tr><th colspan="3">${esc(t.info.label)}</th></tr>`;
    const r = at(t, refArray(t, scene.ref[t.info.id]), pos);
    t.info.groups.forEach((g, gi) => {
      const value = at(t, t.values[gi], pos);
      let ratio = "grey line";
      if (g.id !== scene.ref[t.info.id]) {
        if (Math.max(value, r) < 0.15) ratio = "–";
        else {
          const q = value / Math.max(r, 1e-4);
          ratio = `<i class="sw" style="background:${layout!.ramp[rampIndex(value, r)]}"></i>${q >= 10 ? q.toFixed(0) : q.toFixed(q >= 1 ? 1 : 2)}×`;
        }
      }
      html += `<tr><td>${esc(g.label)}</td><td class="n">${value.toFixed(2)}</td><td class="r">${ratio}</td></tr>`;
    });
  }
  html += "</table>";
  const reach = Math.max(8, (3 * (hit.s.b - hit.s.a)) / (hit.s.x1 - hit.s.x0));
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
let pinch: { d: number; v0: number; v1: number; mid: number } | null = null;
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
  if (ids.length === 2 && scene.mode === "whole") {
    const a = points[ids[0]];
    const b = points[ids[1]];
    pinch = { d: Math.abs(a.x - b.x) || 1, v0: scene.v0, v1: scene.v1, mid: (a.x + b.x) / 2 };
    drag = null;
  } else if (scene.mode === "whole") drag = { x: q.x, v0: scene.v0, v1: scene.v1 };
});
cv.addEventListener("pointermove", (e) => {
  const q = local(e);
  if (points[e.pointerId]) points[e.pointerId] = q;
  if (pinch && layout) {
    const ids = Object.keys(points).map(Number);
    if (ids.length < 2) return;
    const f = pinch.d / (Math.abs(points[ids[0]].x - points[ids[1]].x) || 1);
    const c = P({ a: pinch.v0, b: pinch.v1, x0: layout.tx0, x1: layout.tx1 }, pinch.mid);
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
  if (scene.mode === "open" && q && !moved && e.type === "pointerup") {
    const hit = locate(q.x);
    if (hit) {
      const pad = Math.max(300, (hit.s.b - hit.s.a) * 0.25);
      scene.mode = "whole";
      scene.hover = null;
      tip.hidden = true;
      setView(hit.s.a - pad, hit.s.b + pad);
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
cv.addEventListener("wheel", (e) => {
  if (scene.mode !== "whole" || !layout) return;
  e.preventDefault();
  const q = local(e);
  const s = layout.segs[0];
  if (Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
    const bp = (e.deltaX * (s.b - s.a)) / (s.x1 - s.x0);
    setView(scene.v0 + bp, scene.v1 + bp);
  } else zoom(Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.004), P(s, Math.max(s.x0, Math.min(s.x1, q.x))));
  showTip(q.x, q.y);
}, { passive: false });
cv.addEventListener("dblclick", (e) => {
  if (scene.mode === "whole" && layout) zoom(0.4, P(layout.segs[0], local(e).x));
});
cv.addEventListener("keydown", (e) => {
  if (scene.mode !== "whole") return;
  const width = scene.v1 - scene.v0;
  if (e.key === "ArrowLeft") setView(scene.v0 - width * 0.15, scene.v1 - width * 0.15);
  else if (e.key === "ArrowRight") setView(scene.v0 + width * 0.15, scene.v1 + width * 0.15);
  else if (e.key === "+" || e.key === "=") zoom(0.6);
  else if (e.key === "-" || e.key === "_") zoom(1 / 0.6);
  else if (e.key === "0") setView(scene.extent[0], scene.extent[1]);
  else return;
  e.preventDefault();
});
$("zin").onclick = () => zoom(0.5);
$("zout").onclick = () => zoom(2);
$("zall").onclick = () => setView(scene.extent[0], scene.extent[1]);
for (const b of Array.from($("mode").children) as HTMLElement[])
  b.onclick = () => {
    scene.mode = b.dataset.mode as Scene["mode"];
    scene.hover = null;
    tip.hidden = true;
    words();
    request();
  };

// ---- start ----------------------------------------------------------------------------
async function start(): Promise<void> {
  const want = asked();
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
  for (const t of project.tracks) scene.ref[t.id] = t.reference;
  for (const pair of (want.get("ref") ?? "").split(";")) {
    const [track, group] = pair.split(":");
    if (track && group && project.tracks.some((t) => t.id === track)) scene.ref[track] = group;
  }
  if (want.get("mode") === "open") scene.mode = "open";
  const byName = (name: string): MotifInfo | undefined =>
    project.motifs.find((m) => m.id === name) ?? project.motifs.find((m) => m.name.toLowerCase() === name.toLowerCase());
  const first = want.get("motifs")?.split(",") ?? store.get<string[] | null>("motifs", null) ?? project.start.motifs ?? [];
  chosen = [...new Set(first.map((name) => byName(name)?.id).filter((id): id is string => !!id))];
  references();
  motifChips();
  $("motif-bar").hidden = !project.genome.sequence || !project.motifs.length;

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
      void loadMotifs([m.id]);
    },
  );

  const gene = want.get("gene") ?? project.start.gene ?? store.get<string[]>("recent", [])[0];
  const view = want.get("view")?.split(",").map(Number);
  if (gene) await open(gene, view && view.length === 2 && view.every(Number.isFinite) ? [view[0], view[1]] : undefined);
  else {
    note.hidden = false;
    note.textContent = "Type a gene's name above to open its locus.";
  }
  if ("ResizeObserver" in window) new ResizeObserver(request).observe(stage);
  else (window as Window).addEventListener("resize", request);
  window.matchMedia?.("(prefers-color-scheme: dark)").addEventListener?.("change", request);
  new MutationObserver(request).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  window.addEventListener("hashchange", () => {
    const now = asked().get("gene");
    if (now && locus && now !== locus.gene.name) void open(now);
  });
}
void start();
