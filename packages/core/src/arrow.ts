import { tableFromIPC, type Table } from "apache-arrow";

/** Fetch an Arrow IPC stream and decode it. */
export async function fetchArrow(url: string, init?: RequestInit): Promise<Table> {
  const res = await fetch(url, init);
  if (!res.ok) throw new Error(`${url}: HTTP ${res.status}`);
  return tableFromIPC(new Uint8Array(await res.arrayBuffer()));
}

export interface TileData {
  z: number; x: number; y: number;
  rows: number; cols: number; cell: number; row0: number; col0: number;
  mean: Float32Array; max: Float32Array; prevalence: Float32Array; n: Float32Array; missing: Float32Array;
  state: Uint8Array;
}

/** Decode a VIROMOSAIC heatmap tile (see viromosaic.tiles.TilePyramid.tile_arrow). */
export function decodeTile(table: Table): TileData {
  const meta = table.schema.metadata;
  const num = (k: string) => Number(meta.get(k));
  const col = <T>(name: string) => table.getChild(name)!.toArray() as unknown as T;
  return {
    z: num("z"), x: num("x"), y: num("y"), rows: num("rows"), cols: num("cols"), cell: num("cell"),
    row0: num("row0"), col0: num("col0"),
    mean: col<Float32Array>("mean"), max: col<Float32Array>("max"), prevalence: col<Float32Array>("prevalence"),
    n: col<Float32Array>("n"), missing: col<Float32Array>("missing"), state: col<Uint8Array>("state"),
  };
}

/** Arrow table → array of plain row objects (for small metadata tables). */
export function rows<T = Record<string, unknown>>(table: Table): T[] {
  return table.toArray().map(r => r.toJSON() as T);
}
