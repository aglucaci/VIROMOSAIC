import { decodeTile, fetchArrow, rows, type TileData } from "./arrow.js";

export interface TileMeta {
  rows: number; cols: number; tile: number; zmax: number; vmin: number; vmax: number; value_label: string;
  modality: string; layer: string; groupby: string | null; groups: { name: string; start: number; end: number }[];
  nnz: number;
}

export interface Manifest {
  version: string; title: string; n_samples: number; n_features: number; default_modality: string | null;
  groupby: string | null;
  modalities: { name: string; shape: [number, number]; feature_type: string; measurement: string; layers: string[] }[];
  tiles: Record<string, TileMeta>;
}

/** Client for a dataset served by `viromosaic serve` (Arrow over HTTP). */
export class MosaicDataset {
  private tileCache = new Map<string, Promise<TileData>>();
  private constructor(readonly base: string, readonly manifest: Manifest) {}

  /** `source` is the server root (e.g. "http://127.0.0.1:8765") or a URL ending in /api/manifest. */
  static async open(source: string): Promise<MosaicDataset> {
    const base = source.replace(/\/api\/manifest\/?$/, "").replace(/\/manifest\.json$/, "").replace(/\/$/, "");
    const res = await fetch(`${base}/api/manifest`);
    if (!res.ok) throw new Error(`cannot open dataset at ${base}: HTTP ${res.status}`);
    return new MosaicDataset(base, (await res.json()) as Manifest);
  }

  async samples() { return rows(await fetchArrow(`${this.base}/api/samples.arrow`)); }
  async features() { return rows(await fetchArrow(`${this.base}/api/features.arrow`)); }

  tileEndpoint(pid = "main"): string { return `${this.base}/api/tiles/${pid}`; }

  tile(pid: string, z: number, x: number, y: number): Promise<TileData> {
    const key = `${pid}/${z}/${x}/${y}`;
    let p = this.tileCache.get(key);
    if (!p) {
      p = fetchArrow(`${this.tileEndpoint(pid)}/${z}/${x}/${y}.arrow`).then(decodeTile);
      this.tileCache.set(key, p);
    }
    return p;
  }

  async axes(pid = "main"): Promise<{ rowIds: string[]; colIds: string[] }> {
    return loadAxes(`${this.tileEndpoint(pid)}/axes.arrow`);
  }
}

export async function loadAxes(url: string): Promise<{ rowIds: string[]; colIds: string[] }> {
  const t = await fetchArrow(url);
  const id = t.getChild("id")!.toArray() as string[];
  const axis = t.getChild("axis")!.toArray() as string[];
  const rowIds: string[] = [], colIds: string[] = [];
  for (let i = 0; i < id.length; i++) (axis[i] === "row" ? rowIds : colIds).push(id[i]);
  return { rowIds, colIds };
}
