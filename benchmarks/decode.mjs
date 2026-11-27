// Decode Python-produced payloads/tiles with the real @viromosaic/core code (Node), for the
// reproducibility benchmark. Usage: node benchmarks/decode.mjs payload.json tile.arrow out.json
import { readFileSync, writeFileSync } from "node:fs";
import { tableFromIPC } from "apache-arrow";
import { decodePayload, decodeTile, lut } from "../packages/core/dist/index.js";

const [payloadPath, tilePath, outPath] = process.argv.slice(2);
const doc = decodePayload(JSON.parse(readFileSync(payloadPath, "utf8")));
const tile = decodeTile(tableFromIPC(readFileSync(tilePath)));
const pick = a => Array.from(a);
writeFileSync(outPath, JSON.stringify({
  payload: Object.fromEntries(Object.entries(doc).map(([k, v]) => [k, ArrayBuffer.isView(v) ? pick(v) : v])),
  tile: { rows: tile.rows, cols: tile.cols, cell: tile.cell, mean: pick(tile.mean), max: pick(tile.max),
          prevalence: pick(tile.prevalence), n: pick(tile.n), missing: pick(tile.missing), state: pick(tile.state) },
  viridis: pick(lut("viridis")),
}));
