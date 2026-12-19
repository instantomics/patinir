// The pen that writes SVG, and the door the server draws through: the same drawing (draw.ts) as the
// page's, run by Python in a small JavaScript engine to make the picture for a text. Nothing here
// needs a browser: how wide a text is comes from a table of the font's letter widths, and the
// pixels of the tracks are handed back as they are for Python to pack (it compresses well; this
// engine has no compression).
import { DARK, LIGHT, draw, read, type Font, type How, type Pen } from "./draw";

interface Metrics { units: number; widths: Record<string, number>; other: number }
type Table = Record<"regular" | "bold" | "italic" | "bolditalic", Metrics>;

const FAMILY = "Patinir Sans, DejaVu Sans, Verdana, sans-serif";
const esc = (s: string) => s.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
const n = (v: number) => String(Math.round(v * 100) / 100);
const B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
function base64(bytes: Uint8ClampedArray): string {
  const out: string[] = [];
  for (let i = 0; i < bytes.length; i += 3) {
    const a = bytes[i];
    const b = i + 1 < bytes.length ? bytes[i + 1] : 0;
    const c = i + 2 < bytes.length ? bytes[i + 2] : 0;
    out.push(B64[a >> 2], B64[((a & 3) << 4) | (b >> 4)], i + 1 < bytes.length ? B64[((b & 15) << 2) | (c >> 6)] : "=", i + 2 < bytes.length ? B64[c & 63] : "=");
  }
  return out.join("");
}
/** rgba(r,g,b,a) as SVG takes it everywhere: a colour and how see-through it is */
function paint(colour: string, what: "fill" | "stroke"): string {
  const m = /^rgba\((\d+),(\d+),(\d+),([\d.]+)\)$/.exec(colour);
  return m ? `${what}="rgb(${m[1]},${m[2]},${m[3]})" ${what}-opacity="${m[4]}"` : `${what}="${colour}"`;
}

export interface Raster { w: number; h: number; pixels: string }
/** How wide a text is, from a table of the font's letter widths (where there is no browser to ask). */
export function byTable(table: Table): (text: string, font: Font) => number {
  const metrics = (f: Font) => table[f.bold && f.italic ? "bolditalic" : f.bold ? "bold" : f.italic ? "italic" : "regular"];
  return (text, font) => {
    const mt = metrics(font);
    let units = 0;
    for (const ch of text) units += mt.widths[String(ch.codePointAt(0))] ?? mt.other;
    return (units / mt.units) * font.px;
  };
}
/** A pen that writes SVG. `measure`: how wide a text is; `pack`: a picture of pixels as an address
 *  (`data:image/png;…`); without it the pixels are kept in `rasters` for whoever packs them. */
export function svgPen(measure: (text: string, font: Font) => number, pack?: (rgba: Uint8ClampedArray, w: number, h: number) => string):
  { pen: Pen; finish(width: number, height: number, style?: string): string; rasters: Raster[] } {
  const parts: string[] = [];
  const rasters: Raster[] = [];
  let clips = 0;
  const pen: Pen = {
    width: measure,
    rect(x, y, w, h, fill) {
      parts.push(`<rect x="${n(x)}" y="${n(y)}" width="${n(Math.max(0, w))}" height="${n(Math.max(0, h))}" ${paint(fill, "fill")}/>`);
    },
    line(points, stroke, width) {
      if (points.length < 2) return;
      parts.push(`<polyline points="${points.map(([x, y]) => `${n(x)},${n(y)}`).join(" ")}" fill="none" ${paint(stroke, "stroke")} stroke-width="${n(width)}" stroke-linejoin="round"/>`);
    },
    polygon(points, fill) {
      if (points.length < 3) return;
      parts.push(`<polygon points="${points.map(([x, y]) => `${n(x)},${n(y)}`).join(" ")}" ${paint(fill, "fill")}/>`);
    },
    bow(cx, cy, rx, ry, stroke, width) {
      parts.push(`<path d="M${n(cx - rx)},${n(cy)} A${n(rx)},${n(ry)} 0 0,1 ${n(cx + rx)},${n(cy)}" fill="none" ${paint(stroke, "stroke")} stroke-width="${n(width)}"/>`);
    },
    dot(cx, cy, r, fill) {
      parts.push(`<circle cx="${n(cx)}" cy="${n(cy)}" r="${n(r)}" ${paint(fill, "fill")}/>`);
    },
    text(x, y, text, font, fill) {
      if (!text) return;
      parts.push(`<text x="${n(x)}" y="${n(y)}" font-size="${n(font.px)}"${font.bold ? ' font-weight="bold"' : ""}${font.italic ? ' font-style="italic"' : ""} ${paint(fill, "fill")}>${esc(text)}</text>`);
    },
    shape(d, x, y, w, h, fill) {
      parts.push(`<path d="${d}" transform="matrix(${n(w)},0,0,${n(h)},${n(x)},${n(y)})" fill-rule="evenodd" ${paint(fill, "fill")}/>`);
    },
    raster(rgba, w, h, x, y, dw, dh, smooth = false) {
      if (!w || !h) return;
      if (!pack) rasters.push({ w, h, pixels: base64(rgba) });
      const href = pack ? pack(rgba, w, h) : `@@${rasters.length - 1}@@`;
      parts.push(`<image x="${n(x)}" y="${n(y)}" width="${n(dw)}" height="${n(dh)}" preserveAspectRatio="none" image-rendering="${smooth ? "optimizeQuality" : "optimizeSpeed"}" href="${href}"/>`);
    },
    clip(x, y, w, h, body) {
      const id = `c${++clips}`;
      parts.push(`<clipPath id="${id}"><rect x="${n(x)}" y="${n(y)}" width="${n(w)}" height="${n(h)}"/></clipPath><g clip-path="url(#${id})">`);
      body();
      parts.push("</g>");
    },
  };
  return {
    pen, rasters,
    finish: (width, height, style = "") =>
      `<svg xmlns="http://www.w3.org/2000/svg" width="${n(width)}" height="${n(height)}" viewBox="0 0 ${n(width)} ${n(height)}" font-family="${FAMILY}" text-rendering="geometricPrecision">${style ? `<style>${style}</style>` : ""}${parts.join("")}</svg>`,
  };
}

/** What Python calls: the model as `model.py` made it, how wide and how dense, and the font's table. */
export function picture(model: string, how: string, table: string): string {
  const said = JSON.parse(how) as How & { dark?: boolean };
  const made = svgPen(byTable(JSON.parse(table) as Table));
  const layout = draw(made.pen, read(JSON.parse(model)), { ...said, palette: said.dark ? DARK : LIGHT });
  return JSON.stringify({ svg: made.finish(layout.width, layout.height), layout, rasters: made.rasters });
}
