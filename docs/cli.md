# CLI reference

```text
viromosaic [-h] [--version] {init,import,validate,info,explore,serve,report,export,demo} ...
```

Also available as `python -m viromosaic`. Every command is non-interactive unless it opens
a browser, and exits non-zero on failure, so the CLI works inside Snakemake or Nextflow
rules:

| Exit code | Meaning |
|---|---|
| 0 | success |
| 1 | `validate` found errors; `import --strict` found validation errors |
| 2 | a missing file, unknown key or invalid value (`viromosaic <cmd>: error: ...` on stderr); also argument errors |

Commands that read data take a workspace path (`.vmz` zip or workspace directory).

## `init`

```text
viromosaic init [--force] directory
```

Creates `directory` with template tables (`samples.tsv`, `abundance.tsv`, `taxonomy.tsv`,
`features.tsv`) and a `README.md` describing the next steps. Existing files are skipped
unless `--force`.

## `import`

```text
viromosaic import --abundance ABUNDANCE [--samples SAMPLES] [--participants PARTICIPANTS]
                  [--features FEATURES] [--taxonomy TAXONOMY] [--genomes GENOMES]
                  [--annotations ANNOTATIONS] [--phylogeny PHYLOGENY]
                  [--modality MODALITY] [--measurement MEASUREMENT]
                  [--orientation {auto,samples_by_features,features_by_samples}]
                  [--add-modality NAME=PATH] [--below-detection-token TOKEN] [--strict]
                  --output OUTPUT
```

Builds a workspace from tables with [`vm.read`](importing/tables.md), validates it, prints
the validation report and writes `--output`.

| Option | Default | Meaning |
|---|---|---|
| `--abundance` | required | abundance matrix (CSV/TSV/Excel/Parquet), either orientation |
| `--samples`, `--participants`, `--features` | – | metadata tables |
| `--taxonomy` | – | rank columns or a `lineage` column |
| `--genomes`, `--annotations`, `--phylogeny` | – | FASTA, GFF3, Newick/Nexus |
| `--modality` | `viral` | name of the abundance modality |
| `--measurement` | `read_count` | measurement type of the abundance modality |
| `--orientation` | `auto` | matrix orientation ([detection rules](importing/tables.md#orientation-detection)) |
| `--add-modality NAME=PATH` | – | additional **viral** modality (feature type `viral_population`), e.g. `viral_rna=rna_counts.tsv`; repeatable |
| `--below-detection-token TOKEN` | – | extra cell token read as `BELOW_DETECTION` in `--abundance`; repeatable. Not applied to `--add-modality` tables |
| `--strict` | off | exit 1 if validation reports errors (the workspace is still written) |
| `--output`, `-o` | required | output workspace (`.vmz` → zip, otherwise directory) |

Non-viral modalities with a `sample_map` (e.g. proteomics) cannot be added from the CLI; use
Python (`data.add_modality(...)`, then `data.write(...)`).

## `validate`

```text
viromosaic validate workspace
```

Prints the dataset summary and the validation report; exits 1 if there are errors.

## `info`

```text
viromosaic info [--provenance] workspace
```

Prints the dataset summary; `--provenance` also prints every provenance step.

## `explore`

```text
viromosaic explore [--groupby GROUPBY] [--modality MODALITY] [--no-browser] [--output OUTPUT] workspace
```

Writes the linked explorer (`vm.explore`) to `--output` (default: a temporary directory),
prints its path and opens it unless `--no-browser`. `--groupby` defaults to a guessed
grouping column; `--modality` to the default modality.

## `serve`

```text
viromosaic serve [--groupby GROUPBY] [--modality MODALITY] [--no-browser] [--host HOST]
                 [--port PORT] [--directory DIRECTORY] [--static] workspace
```

Serves the explorer over HTTP until Ctrl+C. With the `server` extra installed, runs the
FastAPI tile server (`vm.serve`) with the [tiled heatmap and Arrow endpoints](interactive/server.md).
With `--static`, or when FastAPI/pyarrow/uvicorn are missing (a note is printed), writes the
self-contained explorer to `--directory` (default: a temporary directory) and serves that
directory.

| Option | Default | Meaning |
|---|---|---|
| `--host` | `127.0.0.1` | interface; anything other than loopback prints a warning (no authentication) |
| `--port` | `8765` | port |
| `--directory` | temporary | where `index.html` is written (static mode only) |
| `--static` | off | static HTML explorer, no tile API |

## `report`

```text
viromosaic report [--output OUTPUT] [--sections SECTIONS [SECTIONS ...]] [--title TITLE]
                  [--groupby GROUPBY] [--modality MODALITY] workspace
```

Writes an interactive single-file report (`vm.report.create`); `--output` defaults to
`viromosaic_report.html`. Sections: `overview quality_control taxonomy diversity composition
community phylogenetics longitudinal spatial genomics multiomics methods` (default: all;
see [Reports](interactive/explorer.md#reports)).

## `export`

```text
viromosaic export --view VIEW [--format {png,svg,pdf,html,json}] [--output OUTPUT]
                  [--modality MODALITY] [--layer LAYER] [--groupby GROUPBY] [--rank RANK]
                  [--top TOP] [--basis BASIS] [--color COLOR] [--metric METRIC]
                  [--feature FEATURE] [--within WITHIN]
                  [--layout {rectangular,circular,unrooted}] [--midpoint] [--dpi DPI] workspace
```

Exports one view. `--view` is one of `heatmap, embedding, composition, diversity,
prevalence, rank_abundance, associations, rarefaction, accumulation, upset, beta_matrix,
phylogeny, geo_map, alignment, genome, trajectories, detection_timeline`. The output file
defaults to `<view>.<format>` (format default `svg`); the file **extension** of `--output`
determines the format actually written.

Which options apply to which view:

| Option | Used by | Notes |
|---|---|---|
| `--modality` | heatmap, composition, diversity, prevalence, rank_abundance, rarefaction, accumulation, upset | default modality otherwise |
| `--groupby` | heatmap, composition, diversity, rank_abundance, accumulation, upset (required), beta_matrix, phylogeny, trajectories, detection_timeline | also the colour of embedding/rarefaction when `--color` is absent |
| `--layer` | heatmap | e.g. `relative_abundance` |
| `--rank` | heatmap (rows aggregated to taxa), composition (default `family`) | |
| `--top` | heatmap | number of top features |
| `--basis` | embedding | default `pcoa` (computed if missing) |
| `--color` | embedding, rarefaction, geo_map (as the mapped value) | for geo_map the value must already exist, e.g. `richness` only after alpha diversity was computed and saved |
| `--metric` | diversity | default `shannon` (alpha diversity is computed if missing) |
| `--feature` | genome (required), trajectories (required) | feature id |
| `--within` | trajectories, detection_timeline | e.g. `site` when participants have several samples per visit |
| `--layout`, `--midpoint` | phylogeny | layout; midpoint rooting |
| `--dpi` | static formats | default 300 |

## `demo`

```text
viromosaic demo [--output OUTPUT] [--seed SEED]
```

Writes `vm.datasets.synthetic(seed=SEED)` to `--output` (default `demo.vmz`) and prints its
summary. The workspace is labelled synthetic. It does not include the synthetic genomics
layer, so `export --view genome` / `alignment` need data from Python
(`vm.datasets.add_synthetic_genomics`).

## Example: a Snakemake-style sequence

```bash
viromosaic demo -o demo.vmz --seed 1
viromosaic info demo.vmz
viromosaic validate demo.vmz
viromosaic export demo.vmz --view upset --groupby site --format png --dpi 110 -o upset.png
viromosaic export demo.vmz --view trajectories --feature vOTU_00002 --within site --groupby cohort -o traj.svg
viromosaic export demo.vmz --view phylogeny --layout circular --midpoint --groupby site -o tree.pdf
viromosaic report demo.vmz --sections overview diversity community methods -o report.html
viromosaic explore demo.vmz --no-browser -o explorer.html
```
