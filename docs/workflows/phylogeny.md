# How are viral populations related?

VIROMOSAIC **visualises precomputed trees**; it does not infer them. Build the tree with
your phylogenetics tool of choice (e.g. on a marker gene or proteome), then attach the
Newick or Nexus file. Tips whose names match feature ids are linked to the abundance data.

## Example

The synthetic dataset carries a random tree (`vOTU_tree`) whose deep structure follows the
planted families, with bootstrap-like support values.

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
fig = vm.pl.phylogeny(data, groupby="site", root="midpoint", layout="circular")
fig.save("phylogeny_circular.png", dpi=110)
print([row for row in fig.spec["provenance"] if row["label"] != "Software version"])
```

![Circular phylogeny of synthetic vOTUs with annotation rings](../assets/figures/phylogeny_circular.png)

*Synthetic data and a random tree. Rings (`annotations="auto"`) show prevalence, mean abundance when detected, family and predicted host.*

Options:

- `root=None` (as given), `"midpoint"`, or a list of outgroup tip names;
- `layout="rectangular" | "circular" | "unrooted"` (also switchable in the browser);
- `min_support=70` collapses weaker internal branches into polytomies;
- `prune_to_data=True` keeps only tips present in the dataset;
- `groupby="site"` adds per-group prevalence, used in the clade summary.

In the interactive view, clicking an internal node selects all tips below it as features in
every linked view and shows the clade's size, prevalence by group, predicted hosts and
families.

## Your own tree

```python
data.add_phylogeny("((vOTU_00001:0.1,vOTU_00002:0.2)90:0.05,vOTU_00003:0.3);", name="small")
print(data.validate().warnings)          # tips that are not catalog features are reported
```

`add_phylogeny` accepts a path to a Newick/Nexus file or a Newick string.

## Tree utilities (`vm.phylo`)

```python
tree = data.tree("vOTU_tree")            # vm.phylo.Tree
print(len(tree.tips), "tips")
keep = list(data.modality().var_names[:50])
small = tree.reroot(midpoint=True).prune(keep).ladderize()
print(small.to_newick()[:80], "...")
node = small.mrca(keep[:5])
print(len(small.descendant_tips(node)), "tips under the MRCA of five vOTUs")
```

`Tree` stores nodes array-style (parents before children) and offers `reroot` (on a node,
an outgroup list or the midpoint; patristic distances are preserved), `prune`,
`collapse(min_support)`, `ladderize`, `mrca`, `depths`, `layout(kind)` and `to_newick`.
`vm.phylo.read_tree` / `parse_newick` / `parse_nexus` read files and strings (Nexus
`TRANSLATE` tables are applied; numeric internal labels are read as support).

## Interpretation caveats

- **The tree is precomputed**; its quality is that of the inference you ran. The figure
  notes say so.
- **Prevalence is detected / observed assays**, as everywhere else; a clade's apparent
  habitat preference inherits the depth and detection caveats of
  [Prevalence](prevalence.md).
- Predicted hosts in the annotation rings are whatever your feature metadata says (e.g.
  from a host-prediction tool); they are not validated here.
- Trees render with Canvas 2D, comfortable up to roughly 2 × 10⁴ tips. phyloXML import and a
  WebGL tree for > 10⁵ tips are on the roadmap, not built.
