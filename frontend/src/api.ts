/** What the server answers (patinir/server.py). Addresses are beside the page's own. */

export interface Group {
  id: string;
  label: string;
  cells?: number;
  /** a line under its name in place of the cells (a variant's predicted expression) */
  note?: string;
  /** where it lies, when the groups are steps along an axis */
  position?: number;
}
export interface TrackInfo {
  id: string;
  kind: string;
  label: string;
  groups: Group[];
  step: number;
  window: [number, number];
  unit: string;
  windows: number;
  reference: string;
  /** how far its windows reach on each chromosome */
  chromosomes: Record<string, number>;
  /** when the groups are steps along an axis: its name and its two ends */
  axis?: { label: string; low: string; high: string } | null;
  /** what it was made from; a prediction for variants of the sequence says how it is best drawn
   *  and where each group's sequence differs: (position in the genome, base, new base) */
  /** of the kind "boxes": how many stretches it holds (they are asked for by chromosome) */
  count?: number;
  /** as its project says: rows or band, and the change (a ratio) at which the colour is full */
  draw?: string | null;
  full_at?: number | null;
  /** how high an open place of this track is: a row's scale never zooms in beyond a twentieth of it */
  high?: number | null;
  source?: { draw?: string; variants?: { id: string; chrom?: string; edits: [number, string, string][] }[] };
}
export interface AlongOut {
  level: number;
  groups: number;
  open_at: string;
  open: string;
  change_at: string | null;
  change: string | null;
}
export interface Change {
  chrom: string;
  start: number;
  end: number;
  at: number;
  delta: number;
  fold: number;
  gene: string;
}
export interface MotifInfo {
  id: string;
  name: string;
  width: number;
}
export interface ProjectInfo {
  title: string;
  genome: { name: string; genes: boolean; sequence: boolean };
  tracks: TrackInfo[];
  motifs: MotifInfo[];
  start: { gene?: string; motifs?: string[] };
  /** stretches with a value a base (an importance), shown in the DNA a piece opens out into */
  per_base?: { title: string; chrom: string; start: number; end: number; tracks: string[] }[];
  /** stretches of the genome marked on every track, each with a few words */
  annotations?: { chrom: string; start: number; end: number; label?: string }[];
}
export interface Region {
  id: string;
  symbol: string;
  chrom: string;
  start: number;
  end: number;
  tss: number;
  strand: number;
}
export interface Locus {
  gene: { id: string; name: string };
  chrom: string;
  tss: number;
  strand: number;
  window: [number, number];
  tracks: (Region & { track: string })[];
}
export interface Found {
  id: string;
  name: string;
  chrom: string;
  tracks: string[];
}
export interface Transcript {
  id: string;
  gene_id: string;
  name: string;
  biotype: string;
  start: number;
  end: number;
  strand: number;
  exons: [number, number][];
  cds: [number, number][];
}
export interface SitesOut {
  name: string;
  width: number;
  starts: number[];
  strands: number[];
  scores: number[];
}

export async function get<T>(path: string, params: Record<string, string | number> = {}): Promise<T> {
  const query = new URLSearchParams();
  for (const [k, v] of Object.entries(params)) query.set(k, String(v));
  const text = query.toString();
  const answer = await fetch(`api/${path}${text ? `?${text}` : ""}`, { headers: { accept: "application/json" } });
  if (!answer.ok) {
    let detail = `${answer.status}`;
    try {
      detail = (await answer.json()).detail ?? detail;
    } catch {
      /* not JSON */
    }
    throw new Error(String(detail));
  }
  return answer.json();
}

function bytes(b64: string): ArrayBuffer {
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out.buffer;
}
/** Little-endian numbers sent as base64. */
export const floats = (b64: string) => new Float32Array(bytes(b64));
export const ints = (b64: string) => new Int32Array(bytes(b64));
