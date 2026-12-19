// The pens the one drawing (draw.ts) draws with: on a canvas, in the page.
import type { Font, Pen } from "./draw";

import regular from "../../src/patinir/fonts/DejaVuSans.ttf?url";
import bold from "../../src/patinir/fonts/DejaVuSans-Bold.ttf?url";
import italic from "../../src/patinir/fonts/DejaVuSans-Oblique.ttf?url";
import boldItalic from "../../src/patinir/fonts/DejaVuSans-BoldOblique.ttf?url";

// the drawing's own letters, the same ones the picture for a text is drawn with
const SANS = '"Patinir Sans", system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
const fontOf = (f: Font) => `${f.italic ? "italic " : ""}${f.bold ? 700 : 400} ${f.px}px ${SANS}`;

/** Have the drawing's letters here before the first drawing (a page that cannot read them draws with its own). */
export async function letters(): Promise<void> {
  const faces = [
    new FontFace("Patinir Sans", `url(${regular})`, { weight: "400", style: "normal" }),
    new FontFace("Patinir Sans", `url(${bold})`, { weight: "700", style: "normal" }),
    new FontFace("Patinir Sans", `url(${italic})`, { weight: "400", style: "italic" }),
    new FontFace("Patinir Sans", `url(${boldItalic})`, { weight: "700", style: "italic" }),
  ];
  try {
    for (const face of await Promise.all(faces.map((f) => f.load()))) document.fonts.add(face);
  } catch {
    /* the page's own letters */
  }
}

/** The drawing's letters as CSS that carries them (for an SVG to keep: it reads no font from elsewhere). */
export async function lettersCss(): Promise<string> {
  const faces: [string, string, string][] = [[regular, "normal", "normal"], [bold, "bold", "normal"], [italic, "normal", "italic"], [boldItalic, "bold", "italic"]];
  const out: string[] = [];
  for (const [url, weight, style] of faces) {
    const bytes = new Uint8Array(await (await fetch(url)).arrayBuffer());
    let binary = "";
    for (let i = 0; i < bytes.length; i += 0x8000) binary += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
    out.push(`@font-face{font-family:"Patinir Sans";font-weight:${weight};font-style:${style};src:url(data:font/ttf;base64,${btoa(binary)}) format("truetype")}`);
  }
  return out.join("");
}
/** Pixels as a PNG's address (`data:image/png;…`), for a picture inside an SVG. */
export function pixelsUrl(rgba: Uint8ClampedArray, w: number, h: number): string {
  const c = document.createElement("canvas");
  c.width = w;
  c.height = h;
  const pixels = new ImageData(w, h);
  pixels.data.set(rgba);
  c.getContext("2d")!.putImageData(pixels, 0, 0);
  return c.toDataURL("image/png");
}

/** A pen on a canvas. The context is already scaled to the screen's pixels: the drawing's own units
 *  are the page's. */
export function canvasPen(ctx: CanvasRenderingContext2D): Pen {
  const scratch = document.createElement("canvas");
  const known = new Map<string, number>();
  return {
    width(text, font) {
      const key = `${fontOf(font)}|${text}`;
      let w = known.get(key);
      if (w === undefined) {
        ctx.font = fontOf(font);
        w = ctx.measureText(text).width;
        known.set(key, w);
      }
      return w;
    },
    rect(x, y, w, h, fill) {
      ctx.fillStyle = fill;
      ctx.fillRect(x, y, w, h);
    },
    line(points, stroke, width) {
      if (points.length < 2) return;
      ctx.beginPath();
      ctx.moveTo(points[0][0], points[0][1]);
      for (let i = 1; i < points.length; i++) ctx.lineTo(points[i][0], points[i][1]);
      ctx.strokeStyle = stroke;
      ctx.lineWidth = width;
      ctx.lineJoin = "round";
      ctx.stroke();
    },
    polygon(points, fill) {
      if (points.length < 3) return;
      ctx.beginPath();
      ctx.moveTo(points[0][0], points[0][1]);
      for (let i = 1; i < points.length; i++) ctx.lineTo(points[i][0], points[i][1]);
      ctx.closePath();
      ctx.fillStyle = fill;
      ctx.fill();
    },
    bow(cx, cy, rx, ry, stroke, width) {
      ctx.beginPath();
      ctx.ellipse(cx, cy, rx, ry, 0, Math.PI, 2 * Math.PI);
      ctx.strokeStyle = stroke;
      ctx.lineWidth = width;
      ctx.stroke();
    },
    dot(cx, cy, r, fill) {
      ctx.beginPath();
      ctx.arc(cx, cy, r, 0, 2 * Math.PI);
      ctx.fillStyle = fill;
      ctx.fill();
    },
    text(x, y, text, font, fill) {
      ctx.font = fontOf(font);
      ctx.textBaseline = "alphabetic";
      ctx.fillStyle = fill;
      ctx.fillText(text, x, y);
    },
    shape(d, x, y, w, h, fill) {
      ctx.save();
      ctx.translate(x, y);
      ctx.scale(w, h);
      ctx.fillStyle = fill;
      ctx.fill(new Path2D(d), "evenodd");
      ctx.restore();
    },
    raster(rgba, w, h, x, y, dw, dh, smooth = false) {
      if (!w || !h) return;
      scratch.width = w;
      scratch.height = h;
      const pixels = new ImageData(w, h);
      pixels.data.set(rgba);
      scratch.getContext("2d")!.putImageData(pixels, 0, 0);
      ctx.imageSmoothingEnabled = smooth;
      ctx.drawImage(scratch, x, y, dw, dh);
    },
    clip(x, y, w, h, body) {
      ctx.save();
      ctx.beginPath();
      ctx.rect(x, y, w, h);
      ctx.clip();
      body();
      ctx.restore();
    },
  };
}
