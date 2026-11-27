/** Shared visualization specification (schemas/visualization.schema.json). */
export interface VisualizationSpec {
  schema_version: string;
  view: string;
  title?: string;
  height?: number;
  renderer?: "canvas" | "webgl";
  data?: Record<string, unknown>;
  encoding?: Record<string, unknown>;
  color_scale?: string;
  call?: { function: string; kwargs: Record<string, unknown> };
  provenance?: { label: string; value: unknown }[];
  notes?: string[];
}
export interface FigureDoc { spec: VisualizationSpec; payload: any }

type Encoded = { __nd__: "f32" | "u8" | "i32"; shape: number[]; b64: string };

/** Decode base64 typed arrays produced by viromosaic.pl.figure.encode. */
export function decodePayload<T = any>(o: unknown): T {
  if (ArrayBuffer.isView(o)) return o as T;
  if (Array.isArray(o)) return o.map(decodePayload) as T;
  if (o && typeof o === "object") {
    const e = o as Encoded;
    if (e.__nd__) {
      const bin = atob(e.b64);
      const u8 = new Uint8Array(bin.length);
      for (let i = 0; i < bin.length; i++) u8[i] = bin.charCodeAt(i);
      const arr = e.__nd__ === "f32" ? new Float32Array(u8.buffer) : e.__nd__ === "i32" ? new Int32Array(u8.buffer) : u8;
      (arr as any).shape = e.shape;
      return arr as T;
    }
    const out: Record<string, unknown> = {};
    for (const k of Object.keys(o)) out[k] = decodePayload((o as Record<string, unknown>)[k]);
    return out as T;
  }
  return o as T;
}
