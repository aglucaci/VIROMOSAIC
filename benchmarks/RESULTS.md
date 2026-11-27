# Benchmark results

| | |
|---|---|
| viromosaic | 0.4.0.dev0 |
| python | 3.13.12 |
| numpy | 2.4.3 |
| scipy | 1.18.0 |
| pandas | 3.0.5 |
| platform | macOS-26.7.3-arm64-arm-64bit-Mach-O |
| cpu | Apple M1 Pro |
| cpu_count | 10 |
| memory_gb | 17.179869184 |
| date | 2026-11-26T20:29:09+00:00 |

## scaling

Time and per-operation peak memory versus dataset size (sparse paths).

| samples | features | nnz | dense_gb | operation | seconds | peak_mb |
|---|---|---|---|---|---|---|
| 1,000 | 10,000 | 21,666 | 0.08 | normalize (relative) | 0.00142 | 0.583 |
| 1,000 | 10,000 | 21,666 | 0.08 | alpha diversity | 0.00311 | 1.74 |
| 1,000 | 10,000 | 21,666 | 0.08 | prevalence by group | 0.00927 | 6.03 |
| 1,000 | 10,000 | 21,666 | 0.08 | aggregate to family | 0.0101 | 2.63 |
| 1,000 | 10,000 | 21,666 | 0.08 | filter features | 0.000445 | 0.538 |
| 1,000 | 10,000 | 21,666 | 0.08 | Jaccard (≤2,000 samples) | 0.0375 | 41.6 |
| 1,000 | 10,000 | 21,666 | 0.08 | sparse PCA (5 PCs) | 0.00994 | 1.66 |
| 1,000 | 10,000 | 21,666 | 0.08 | accumulation (20 perms) | 0.00889 | 0.685 |
| 1,000 | 10,000 | 21,666 | 0.08 | heatmap, top 200 | 0.063 | 11.8 |
| 1,000 | 10,000 | 21,666 | 0.08 | heatmap, multiscale (all) | 0.148 | 150 |
| 3,000 | 30,000 | 207,752 | 0.72 | normalize (relative) | 0.00416 | 5.25 |
| 3,000 | 30,000 | 207,752 | 0.72 | alpha diversity | 0.0115 | 15.5 |
| 3,000 | 30,000 | 207,752 | 0.72 | prevalence by group | 0.017 | 23.2 |
| 3,000 | 30,000 | 207,752 | 0.72 | aggregate to family | 0.0294 | 9.62 |
| 3,000 | 30,000 | 207,752 | 0.72 | filter features | 0.00219 | 3.46 |
| 3,000 | 30,000 | 207,752 | 0.72 | Jaccard (≤2,000 samples) | 0.157 | 167 |
| 3,000 | 30,000 | 207,752 | 0.72 | sparse PCA (5 PCs) | 0.0369 | 10.2 |
| 3,000 | 30,000 | 207,752 | 0.72 | accumulation (20 perms) | 0.0373 | 4.62 |
| 3,000 | 30,000 | 207,752 | 0.72 | heatmap, top 200 | 0.107 | 35.9 |
| 3,000 | 30,000 | 207,752 | 0.72 | heatmap, multiscale (all) | 0.397 | 458 |
| 10,000 | 100,000 | 2,102,871 | 8 | normalize (relative) | 0.0297 | 53.1 |
| 10,000 | 100,000 | 2,102,871 | 8 | alpha diversity | 0.0669 | 154 |
| 10,000 | 100,000 | 2,102,871 | 8 | prevalence by group | 0.0956 | 128 |
| 10,000 | 100,000 | 2,102,871 | 8 | aggregate to family | 0.0982 | 49.2 |
| 10,000 | 100,000 | 2,102,871 | 8 | filter features | 0.0112 | 29.9 |
| 10,000 | 100,000 | 2,102,871 | 8 | Jaccard (≤2,000 samples) | 0.24 | 175 |
| 10,000 | 100,000 | 2,102,871 | 8 | sparse PCA (5 PCs) | 0.235 | 85.8 |
| 10,000 | 100,000 | 2,102,871 | 8 | accumulation (20 perms) | 0.23 | 40.6 |
| 10,000 | 100,000 | 2,102,871 | 8 | heatmap, top 200 | 0.832 | 216 |
| 10,000 | 100,000 | 2,102,871 | 8 | heatmap, multiscale (all) | 0.977 | 561 |

_raw: `benchmarks/results/scaling.json`_

## loading

Time to load data: generic TSV, .vmz (zip and directory), AnnData (if installed).

| samples | features | nnz | format | file_mb | seconds |
|---|---|---|---|---|---|
| 1,000 | 10,000 | 24,655 | TSV (wide) | 20.2 | 1.57 |
| 1,000 | 10,000 | 24,655 | vmz (zip) | 0.2 | 0.139 |
| 1,000 | 10,000 | 24,655 | vmz (directory) | 0.397 | 0.0111 |
| 1,000 | 10,000 | 24,655 | H5AD (sparse) | 0.776 | 0.0157 |
| 2,000 | 20,000 | 93,397 | TSV (wide) | 80.4 | 11.3 |
| 2,000 | 20,000 | 93,397 | vmz (zip) | 0.555 | 0.016 |
| 2,000 | 20,000 | 93,397 | vmz (directory) | 0.944 | 0.0184 |
| 2,000 | 20,000 | 93,397 | H5AD (sparse) | 1.84 | 0.0211 |

_raw: `benchmarks/results/loading.json`_

## aggregation

Information preservation of multiscale aggregation (design doc §10.2).

Matrices with planted rare, strongly detected features (present in very few samples at high
abundance) are aggregated into blocks of k × k cells. A planted cell is *visible* at a zoom level
if its block's displayed value reaches a fixed fraction of the colour scale. We compare:

* ``decimation``   – show one cell per block (what naive downsampling / image resizing does);
* ``mean``         – block mean (typical heatmap aggregation; rare signals are averaged away);
* ``max``          – VIROMOSAIC block maximum over observed cells;
* ``prevalence``   – VIROMOSAIC detection prevalence (any detection makes the block non-zero).

Also reported: RMSE of the block mean vs the full matrix (the price of aggregation), and the
bias of treating non-observed cells as zero (naive) vs excluding them (VIROMOSAIC).

| block | rare_visible_decimation | rare_visible_mean | rare_visible_max | rare_visible_prevalence | mean_rmse | naive_zero_fill_rel_bias |
|---|---|---|---|---|---|---|
| 1×1 | 1 | 1 | 1 | 1 | 0 | 0 |
| 2×2 | 0.294 | 0.0504 | 1 | 1 | 0.0841 | -0.00143 |
| 4×4 | 0.0672 | 0 | 1 | 1 | 0.0947 | -0.00666 |
| 8×8 | 0.0168 | 0 | 1 | 1 | 0.0971 | -0.0226 |
| 16×16 | 0.0084 | 0 | 1 | 1 | 0.0978 | -0.0456 |
| 32×32 | 0 | 0 | 1 | 1 | 0.0979 | -0.05 |
| 64×64 | 0 | 0 | 1 | 1 | 0.0979 | -0.05 |

_raw: `benchmarks/results/aggregation.json`_

## reproducibility

Agreement between Python and the browser code (design doc §18, "reproducibility").

1. Figure payload transport: arrays encoded by Python (base64 typed arrays) are decoded by the
   actual TypeScript decoder (`@viromosaic/core`, run in Node) and compared with the originals.
2. Tile transport: an Arrow tile from the Python pyramid decoded by the TypeScript decoder.
3. Colour: the browser's 256-entry viridis table vs matplotlib's viridis (static exports).
4. Filters: browser filter results vs `data.query_samples` (measured by the rendering harness,
   merged in when `results/rendering.json` exists).

| check | kind | n | exact | max_abs_diff | max_rel_diff |
|---|---|---|---|---|---|
| heatmap values (float32 transport) | vs sent float32 | 450,000 | 1 | 0 | 0 |
| heatmap values vs float64 source | vs Python float64 | 450,000 | 1 | 0 | 0 |
| observation states (uint8) | exact expected | 450,000 | 1 | 0 | 0 |
| category codes (int32, −1 = NA) | exact expected | 5,000 | 1 | 0 | 0 |
| wide-range values (float32) | vs Python float64 | 5,000 | 0 | 7.61 | 5.92e-08 |
| Arrow tile: mean | exact expected | 16,384 | 1 | 0 | 0 |
| Arrow tile: max | exact expected | 16,384 | 1 | 0 | 0 |
| Arrow tile: prevalence | exact expected | 16,384 | 1 | 0 | 0 |
| Arrow tile: n | exact expected | 16,384 | 1 | 0 | 0 |
| Arrow tile: missing | exact expected | 16,384 | 1 | 0 | 0 |
| Arrow tile: state | exact expected | 16,384 | 1 | 0 | 0 |
| viridis: browser LUT vs matplotlib | colour (0–255) | 256 | 0 | 2.23 | 0.404 |
| browser filters vs data.query_samples | set equality | 200 | 1 | 0 | 0 |

_raw: `benchmarks/results/reproducibility.json`_

## rendering (browser)

Measured with `benchmarks/rendering/` in Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Claude/6.28899.6 Chrome/156.0.8078.100 Safari/537.36.

Idle display frame: 8.4 ms; device-pixel ratio 2. `script_ms` is VIROMOSAIC's own work per zoom step; `frame_ms` also includes the browser's compositor.

| view | renderer | n | first_draw_ms | script_ms_median | script_ms_p95 | frame_ms_median | fps_median |
|---|---|---|---|---|---|---|---|
| embedding | canvas | 1,000 | 12.7 | 0.7 | 2 | 33.3 | 30 |
| embedding | webgl | 1,000 | 1.04e+03 | 0.6 | 1.3 | 32.9 | 30.4 |
| embedding | canvas | 10,000 | 72.6 | 2.3 | 4.1 | 33.3 | 30 |
| embedding | webgl | 10,000 | 1.03e+03 | 0.5 | 1.4 | 32.9 | 30.4 |
| embedding | canvas | 100,000 | 1.06e+03 | 12.6 | 39.7 | 33.3 | 30 |
| embedding | webgl | 100,000 | 1,055 | 0.6 | 1.5 | 33.4 | 29.9 |
| embedding | webgl | 1,000,000 | 1,940 | 0.3 | 1.1 | 33.3 | 30 |
| heatmap | canvas | 200,000 | 60.8 | 0.2 | 0.5 | 33.3 | 30 |
| heatmap | canvas | 2,400,000 | 953 | 0.3 | 0.8 | 33.3 | 30 |
