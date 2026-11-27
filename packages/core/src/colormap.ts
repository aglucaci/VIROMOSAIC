/** 64-stop tables sampled from matplotlib (static exports use matplotlib), so colours match. */
export const COLORMAPS: Record<string, string[]> = {
  viridis: ["#440154", "#46075a", "#470d60", "#471365", "#48186a", "#481d6f", "#482374", "#482878", "#472d7b", "#46327e", "#453781", "#443b84", "#424086", "#404588", "#3e4989", "#3d4e8a", "#3a538b", "#38588c", "#365c8d", "#34608d", "#32648e", "#31688e", "#2f6c8e", "#2d708e", "#2c738e", "#2a778e", "#297b8e", "#277f8e", "#26828e", "#24868e", "#238a8d", "#218e8d", "#20928c", "#1f968b", "#1f9a8a", "#1f9e89", "#1fa187", "#21a585", "#23a983", "#26ad81", "#2ab07f", "#2fb47c", "#35b779", "#3bbb75", "#42be71", "#4ac16d", "#52c569", "#5ac864", "#65cb5e", "#6ece58", "#77d153", "#81d34d", "#8bd646", "#95d840", "#a0da39", "#aadc32", "#b5de2b", "#c0df25", "#cae11f", "#d5e21a", "#dfe318", "#eae51a", "#f4e61e", "#fde725"],
  cividis: ["#00224e", "#002554", "#00285b", "#002b62", "#002e6a", "#003070", "#053371", "#123570", "#1a386f", "#213b6e", "#273e6e", "#2d416d", "#32436d", "#36466c", "#3b496c", "#3f4c6c", "#444f6c", "#48526c", "#4c556c", "#50576c", "#545a6d", "#575d6d", "#5b606e", "#5e636f", "#62656f", "#656870", "#696b71", "#6c6e72", "#707173", "#737475", "#777776", "#7a7a78", "#7e7d78", "#828079", "#868379", "#8a8678", "#8e8978", "#928c78", "#958f77", "#999277", "#9d9576", "#a19975", "#a59c74", "#a99f73", "#ada272", "#b1a570", "#b6a96f", "#baac6d", "#bfb06b", "#c3b369", "#c7b767", "#ccba64", "#d0be62", "#d4c15f", "#d9c55c", "#ddc858", "#e1cc55", "#e6d051", "#ead34c", "#efd748", "#f3db42", "#f8df3c", "#fde334", "#fee838"],
  magma: ["#000004", "#020109", "#030312", "#06051a", "#0a0822", "#0e0b2b", "#130d34", "#180f3d", "#1d1147", "#221150", "#29115a", "#2f1163", "#36106b", "#3d0f71", "#440f76", "#4a1079", "#52137c", "#59157e", "#5f187f", "#651a80", "#6b1d81", "#721f81", "#782281", "#7e2482", "#842681", "#8b2981", "#912b81", "#982d80", "#9e2f7f", "#a5317e", "#ab337c", "#b2357b", "#ba3878", "#c03a76", "#c73d73", "#cd4071", "#d3436e", "#d9466b", "#df4a68", "#e44f64", "#e95462", "#ed5a5f", "#f1605d", "#f4675c", "#f66e5c", "#f8765c", "#fa7d5e", "#fb8560", "#fc8e64", "#fd9668", "#fe9d6c", "#fea571", "#feac76", "#feb47b", "#febb81", "#fec287", "#feca8d", "#fed194", "#fed89a", "#fde0a1", "#fde7a9", "#fceeb0", "#fcf6b8", "#fcfdbf"],
  rdbu: ["#053061", "#09386d", "#0e4179", "#124984", "#175290", "#1b5a9c", "#1f63a8", "#246aae", "#2a71b2", "#2f79b5", "#3480b9", "#3a87bd", "#3f8ec0", "#4695c4", "#529dc8", "#5fa5cd", "#6eaed2", "#7bb6d6", "#87beda", "#93c6de", "#9dcbe1", "#a7d0e4", "#b1d5e7", "#bbdaea", "#c5dfec", "#cfe4ef", "#d5e7f1", "#dbeaf2", "#e1edf3", "#e7f0f4", "#edf2f5", "#f3f5f6", "#f8f4f2", "#f9f0eb", "#f9ebe3", "#fae7dc", "#fbe3d4", "#fcdecd", "#fdd9c4", "#fbd0b9", "#fac8af", "#f8bfa4", "#f7b799", "#f6af8e", "#f4a683", "#f09c7b", "#eb9172", "#e6866a", "#e17860", "#dc6e57", "#d7634f", "#d25849", "#cc4c44", "#c6413e", "#c13639", "#bb2a34", "#b61f2e", "#ae172a", "#a21328", "#960f27", "#8a0b25", "#7f0823", "#730421", "#67001f"],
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
