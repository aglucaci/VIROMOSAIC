# Provenance & reproducibility

## The provenance log

Every operation that changes a dataset appends an entry to `data.provenance`: the step
name, its parameters, a UTC timestamp, the VIROMOSAIC version and step-specific extras
(input file path and SHA-256 checksum, shape, number of removed features, the orientation
that was used, ...). The log is saved with the workspace (`provenance.json`) and printed
in the Methods section of reports.

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=10, n_features=120, seed=2)
vm.pp.filter_features(data, min_prevalence=0.05)
vm.pp.normalize(data, method="relative_abundance")
print(data.provenance)
print(data.provenance.last("pp.filter_features"))
```

Reading a file records its checksum, so a report states exactly which inputs it was built
from:

```python
import pandas as pd

pd.DataFrame({"sample_id": data.samples.index, "extraction_kit": "K1"}).to_csv("extra.tsv", sep="\t", index=False)
data.add_metadata("extra.tsv")
print(data.provenance.last("add_metadata")["input"])   # {'path': 'extra.tsv', 'checksum': 'sha256:...'}
```

## Methods panels and `fig.python_code()`

Every figure carries, in its spec:

- `call`: the `vm.pl` function and keyword arguments that reproduce it;
- `provenance`: rows such as input modality, layer and how it was derived (e.g.
  "relative_abundance of 'raw'"), display transform, filters, counts of non-observed cells
  and the software version;
- `notes`: interpretation caveats (e.g. "Missing, below-detection and not-assayed cells are
  excluded from the denominator, not counted as absences.").

In HTML output the **Methods** button on each panel shows all three. In Python:

```python
fig = vm.pl.prevalence(data)
print(fig.python_code())
for row in fig.spec["provenance"]:
    print(f"{row['label']}: {row['value']}")
print(fig.spec["notes"])
```

`python_code()` assumes the dataset variable is called `data`; it reproduces the view given
the same dataset state (the same filters and layers), which the provenance log documents.

## Selections and bookmarks

A [`Selection`](../api/data.md#viromosaic.data.mosaic.Selection) is a named set of samples
and/or features, optionally with the sample-filter query that was active when it was saved
(`query`) and the browser filter state (`filter`). Selections live in `data.selections`,
are saved in workspaces (`selections.json`) and are preloaded into every page built from
the dataset.

```python
gut_v1 = data.obs_table().query("site == 'gut' and timepoint == 1").index
data.save_selection("gut_baseline", samples=gut_v1, description="gut, first visit")
sub = data.apply_selection("gut_baseline")
print(sub.n_samples)
```

The explorer's **Export** button downloads `viromosaic_selections.json`: a list whose first
entry is the current selection (`"name": "current"`) followed by the saved bookmarks.
`load_selection` reads that file (or a dict, or a list of dicts):

```python
import json

exported = [{"name": "current", "samples": list(gut_v1[:5]), "features": [],
             "query": "site in ['gut', 'oral']", "filter": [{"column": "site", "values": ["gut", "oral"]}]}]
with open("viromosaic_selections.json", "w") as fh:
    json.dump(exported, fh)

loaded = data.load_selection("viromosaic_selections.json")   # list in, list out
print([s.name for s in loaded])
again = data.apply_selection("current")    # re-applies the query first, then the selection
print(again.n_samples)
```

## `query_samples`: filters as code

The explorer's metadata filter shows the exact equivalent call, for example
`subset = data.query_samples("site in ['gut', 'oral'] and sequencing_depth >= 2000000")`, with a
**Copy Python** button. `query_samples` takes any pandas query over sample + participant
metadata:

```python
subset = data.query_samples("site in ['gut', 'oral'] and sequencing_depth >= 2000000")
print(subset.n_samples, subset.provenance.last("subset")["params"])
```

## What is and is not captured

- Captured: every `MosaicData` method and `vm.pp`/`vm.tl`/`vm.stats`/adapter call,
  with parameters; input checksums for files; the software version per step.
- Not captured: changes you make by editing DataFrames directly (e.g.
  `data.samples["x"] = ...`), and the state of your Python session. Record such steps
  yourself, e.g. `data.provenance.record("manual_curation", {"note": "..."})`.
- Selections saved only in the browser (the **Save** button) are stored in that browser's
  `localStorage` until you export them or, in the notebook widget, sync them
  (`viewer.sync_saved()`).
