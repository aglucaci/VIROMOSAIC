/** Colour maps shared with the Python static renderer (same stops). */
export const COLORMAPS: Record<string, string[]> = {
  viridis: ["#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725"],
  cividis: ["#00204c", "#00336f", "#39486b", "#575d6d", "#707173", "#8a8779", "#a69d75", "#c4b56c", "#e4cf5b", "#ffea46"],
  magma: ["#000004", "#180f3d", "#440f76", "#721f81", "#9e2f7f", "#cd4071", "#f1605d", "#fd9668", "#feca8d", "#fcfdbf"],
  rdbu: ["#053061", "#2166ac", "#4393c3", "#92c5de", "#d1e5f0", "#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b", "#67001f"],
};

/** RGB for observation states (missing, below detection, not assayed, filtered). */
export const STATE_RGB: Record<number, [number, number, number]> = {
  1: [224, 224, 224], 2: [246, 232, 195], 3: [255, 255, 255], 4: [199, 199, 199],
};

export function hexToRgb(h: string): [number, number, number] {
  return [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)];
}

const cache = new Map<string, Uint8Array>();
/** 256-entry RGB lookup table. */
export function lut(name: string): Uint8Array {
  const hit = cache.get(name);
  if (hit) return hit;
  const stops = (COLORMAPS[name] ?? COLORMAPS.viridis).map(hexToRgb);
  const out = new Uint8Array(256 * 3);
  for (let i = 0; i < 256; i++) {
    const t = (i / 255) * (stops.length - 1);
    const k = Math.min(Math.floor(t), stops.length - 2);
    const f = t - k;
    for (let c = 0; c < 3; c++) out[i * 3 + c] = Math.round(stops[k][c] * (1 - f) + stops[k + 1][c] * f);
  }
  cache.set(name, out);
  return out;
}

/** Map values to RGBA (non-finite → state colour or missing grey). */
export function colorize(values: ArrayLike<number>, states: ArrayLike<number> | null, cmap: string,
                         vmin: number, vmax: number, out?: Uint8ClampedArray): Uint8ClampedArray {
  const n = values.length;
  const rgba = out ?? new Uint8ClampedArray(n * 4);
  const L = lut(cmap);
  const span = vmax - vmin || 1;
  for (let i = 0; i < n; i++) {
    const s = states ? states[i] : 0;
    const v = values[i];
    let r: number, g: number, b: number;
    if (s !== 0 || !Number.isFinite(v)) {
      [r, g, b] = STATE_RGB[s || 1] ?? STATE_RGB[1];
    } else {
      const k = Math.max(0, Math.min(255, Math.round(((v - vmin) / span) * 255))) * 3;
      r = L[k]; g = L[k + 1]; b = L[k + 2];
    }
    rgba[i * 4] = r; rgba[i * 4 + 1] = g; rgba[i * 4 + 2] = b; rgba[i * 4 + 3] = 255;
  }
  return rgba;
}
