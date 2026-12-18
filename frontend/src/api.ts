/** What the server answers (patinir/server.py). Addresses are beside the page's own. */

export interface Group {
  id: string;
  label: string;
  cells?: number;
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

/** Little-endian float32 values sent as base64, as rows of `columns`. */
export function rows(b64: string, shape: number[]): Float32Array[] {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  const all = new Float32Array(bytes.buffer);
  const out: Float32Array[] = [];
  for (let r = 0; r < shape[0]; r++) out.push(all.subarray(r * shape[1], (r + 1) * shape[1]));
  return out;
}
