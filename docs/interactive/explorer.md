# Explorer UI

Pages built from a dataset — `vm.explore`, `vm.Dashboard`, `vm.report.create` and the
notebook widget — share one renderer and one interaction model. Every view on a page
subscribes to a single **selection bus**: selecting samples or features in any view
highlights them in every other view.

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
page = vm.explore(data, groupby="site", output="explorer.html", open_browser=False)
print(page, f"{page.stat().st_size / 1e6:.1f} MB")
```

`vm.explore(data, *, views=None, groupby=None, modality=None, output=None,
open_browser=True, serve=False, host="127.0.0.1", port=8765, title=None)`:

- Default views: an embedding (it computes Bray–Curtis + PCoA if no embedding exists and the
  dataset is small enough, else a sparse PCA), Shannon diversity, composition at family
  level, prevalence, UpSet (when the group column has ≤ 8 values), a heatmap of the top
  200 features, and the first stored association result.
- `groupby` defaults to the first of `site`, `sampling_site`, `environment`, `body_site`,
  `cohort`, `group`, `condition`, `habitat` with 2–24 values, else a text column with 2–12
  values.
- `views=[...]` takes your own `vm.pl` figures instead.
- Without `output`, the page goes to a temporary directory. With `serve=True` the directory is
  also served over HTTP (loopback by default; see [Privacy & security](../concepts/privacy.md)).

## The top bar

| Control | What it does |
|---|---|
| **Selected: n samples · m features** | live count (plus the filter size when a filter is active) |
| **Search** (Enter) | selects samples and features whose id contains the text, plus samples/features whose hover value equals it (e.g. a site name or a family). Shift+Enter adds to the selection |
| **Filter** | opens the filter builder (below) |
| **Undo / Redo** | selection history (up to 100 steps); also Ctrl/⌘+Z and Shift+Ctrl/⌘+Z |
| **Clear** | empties the selection; also Esc |
| **Save** | stores the current selection *and* filter as a named bookmark (type a name, Enter) |
| **Saved (n)…** | re-applies a bookmark (restores its filter, then its selection); **Delete** removes it |
| **Copy Python** | copies code that reproduces the current filter and selection |
| **Export** | downloads `viromosaic_selections.json` (current selection + bookmarks) for `data.load_selection` |

Keyboard shortcuts act only while focus is inside the viewer and not in a text field.

## Selecting in views

- **Click** a point, bar, cell, row label, tree node or map/anatomy region to select what it
  represents; **Shift+click** toggles it in the current selection.
- **Box** (default) and **lasso** selection in scatter-type views (embedding, prevalence,
  associations, DNA vs RNA): drag; hold Shift to add. A third mode pans; the mouse wheel
  zooms and double-click resets.
- **Legend** entries of categorical colours are clickable and select that category.
- **Heatmaps**: click a column to select its samples, a row (or row label) to select its
  features; aggregated rows/blocks select all their members. The **block statistic** switch
  (mean / max / prevalence) appears when rows are aggregated.
- **UpSet**: click an intersection bar to select its features.
- **Phylogeny**: click an internal node to select its clade.

## Filter builder

**Filter → + Add condition…** lists sample (and participant) metadata columns: categorical
columns with 2–60 values get checkboxes with counts; numeric columns get min/max fields.
Conditions combine with AND. The panel shows "*n* of *N* samples", the equivalent Python
call and a **Copy Python** button:

```text
subset = data.query_samples("site in ['gut', 'oral'] and sequencing_depth >= 2000000")
```

Missing values in a filtered column are excluded (the panel says how many). Views whose data
were computed in Python over *all* samples (e.g. an ordination or a prevalence table) cannot
be re-filtered in the browser; they show a **not filtered** badge while a filter is active.

```python
subset = data.query_samples("site in ['gut', 'oral'] and sequencing_depth >= 2000000")
print(subset.n_samples)
```

## Per-view tools

Every panel has **Methods** (inputs, normalisation, filters, missing-data counts, notes and
the Python call that reproduces the view) and **PNG** (downloads the canvas). The anatomy
view has no PNG button; use `fig.save(".png")` for a static export.

## Bookmarks and Python

Bookmarks saved in the browser live in that browser's `localStorage`, keyed to the
dataset's sample ids. They come back to Python via **Export**:

```python
import json
json.dump([{"name": "current", "samples": ["P001_gut_V1", "P002_gut_V1"], "features": []}],
          open("viromosaic_selections.json", "w"))
sel = data.load_selection("viromosaic_selections.json")[0]
print(sel.name, len(sel.samples))
```

Selections already in `data.selections` (saved with `data.save_selection`, loaded, or from a
workspace) are preloaded into every page built from the dataset. See
[Provenance & reproducibility](../concepts/provenance.md#selections-and-bookmarks).

## Reports

`vm.report.create(data, *, sections=SECTIONS, output="viromosaic_report.html", title=None,
groupby=None, modality=None, rank=None, author=None)` writes a single-file report with the
same linked figures, numbered captions and a Methods section. Sections (included when the
data support them):

| Section | Content |
|---|---|
| `overview` | counts of samples, participants, features, modalities; per-modality table of non-observed cells |
| `quality_control` | depth vs. richness, rarefaction (count data), validation warnings |
| `taxonomy` | classified fraction per rank; prevalence view |
| `diversity` | Shannon and richness by group; accumulation curves |
| `composition` | composition at `rank` (default family), heatmap of the top 150 features, UpSet (≤ 8 groups) |
| `community` | PCoA with a PERMANOVA in the caption; beta-diversity matrix (≤ 1,500 samples) |
| `phylogenetics` | annotated tree (if a phylogeny is attached) |
| `longitudinal` | trajectories of the most prevalent feature and a detection timeline (needs `participant_id` and `timepoint`; with several samples per visit, only when `groupby` can serve as `within`) |
| `spatial` | map (needs `latitude`/`longitude`) |
| `genomics` | alignment views (if alignments or selection results are attached) |
| `multiomics` | DNA vs. RNA comparison for a second viral modality; association volcano plots |
| `methods` | every provenance step, input files with checksums, software versions |

!!! note "Reports compute what they show"
    `vm.report.create` adds results to the dataset you pass in when they are missing:
    alpha diversity, Bray–Curtis distances and PCoA, and, in `multiomics`, a Spearman
    association between the viral modality and the first non-viral modality with ≤ 500
    features (`min_pairs = max(10, n_samples // 10)`). These steps appear in the provenance
    log and in the report's Methods section. Run your own analyses first if you want
    different parameters.

```python
out = vm.report.create(data, output="report.html", sections=["overview", "diversity", "methods"],
                       title="Synthetic virome", author="Docs example")
print(out)
```

Reports embed their data; for more than ~5,000 samples prefer the served explorer.
