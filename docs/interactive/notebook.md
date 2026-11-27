# Notebook widget

`vm.widgets.Explorer` is the linked explorer as a Jupyter widget (built on
[anywidget](https://anywidget.dev)), with the selection, the sample filter and saved
selections synchronised **both ways** between the browser and Python. Install with
`pip install "viromosaic[notebook]"`.

!!! warning "Tested against a simulated widget model only"
    The two-way synchronisation is tested against a simulated widget model. It has not yet
    been verified inside a real JupyterLab, Notebook 7 or VS Code frontend.

## Usage

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=12, n_features=150, seed=8)
viewer = vm.widgets.Explorer(data, views=["embedding", "heatmap", "taxonomy", "upset"], groupby="site")
viewer                                   # in a notebook cell: displays the widget
```

`views` takes `vm.pl` figures or names: `embedding` (alias `pcoa`), `heatmap`,
`composition` (alias `taxonomy`), `diversity`, `prevalence`, `rank_abundance`,
`rarefaction`, `accumulation`, `upset` (alias `shared`; needs a group column),
`beta_matrix` (alias `betadiv`), `associations`. With `views=None` you get the same
default views as `vm.explore`. Named views compute what they need (e.g. PCoA for
`embedding`) when it is missing.

## Selection, both ways

```python
gut_v1 = list(data.obs_table().query("site == 'gut' and timepoint == 1").index)
viewer.select(samples=gut_v1)            # push a selection from Python; every view updates
print(len(viewer.selection.samples))     # read the current browser selection
sub = viewer.subset()                    # filter + selection applied (whichever are non-empty)
print(sub.n_samples)
viewer.save_selection("gut_baseline", description="gut, visit 1")
print(list(data.selections))
viewer.clear()
```

| Member | Description |
|---|---|
| `selection` | snapshot `Selection("current", samples, features, query=<active filter>)` |
| `select(samples=None, features=None)` | replace the selection from Python |
| `clear()` | empty the selection |
| `set_filter(state)` | set the filter UI, e.g. `[{"column": "site", "values": ["gut"]}, {"column": "age", "min": 18}]` |
| `filtered` | the dataset with the browser's filter applied (`data.query_samples(filter_query)`) |
| `subset()` | `filtered`, then restricted to the selected samples/features |
| `save_selection(name, description="")` | save to `data.selections` and to the widget's Saved list |
| `sync_saved()` | copy bookmarks saved in the browser (Save button) into `data.selections` |

Synchronised traits: `selected_samples`, `selected_features`, `filter_query`,
`filter_state`, `saved_selections` (and `doc`, the page content).

The pandas query in `filter_query` is produced by the **browser** from the filter UI. After
`set_filter(...)` from Python, `filtered` reflects the filter only once a frontend has
rendered the widget and sent the query back.

## Notes

- Bookmarks in the widget are not written to `localStorage` (unlike standalone pages); use
  `save_selection` / `sync_saved` and save the workspace to keep them.
- The widget embeds the figure data in the notebook output, like an HTML page
  ([Privacy & security](../concepts/privacy.md)).
- `Figure` and `Dashboard` objects also display inline in Jupyter (as sandboxed iframes),
  without two-way sync.
