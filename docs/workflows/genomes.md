# Which viral genes are expressed? Genome tracks

Two levels of evidence, with different resolution:

1. **Population level** — with paired viral DNA and RNA modalities, compare each vOTU's RNA
   signal to its DNA signal in the same samples (`vm.pl.modality_comparison`).
2. **Gene level** — attach genomes, gene annotations (GFF3) and per-sample coverage
   (bedGraph or `samtools depth`), and read coverage along the genes in the genome browser
   (`vm.pl.genome`). If the coverage you attach comes from RNA-seq (metatranscriptomic)
   alignments, the coverage track shows which genes carry transcripts.

VIROMOSAIC does not align reads or call expression; it displays what your pipeline produced.

## Population level: DNA vs RNA

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.pp.normalize(data, modality="viral_dna", method="cpm")
vm.pp.normalize(data, modality="viral_rna", method="cpm")
fig = vm.pl.modality_comparison(data, x="viral_dna", y="viral_rna", x_layer="cpm", y_layer="cpm")
fig.save("dna_vs_rna.png", dpi=110)
print(fig.spec["renderer"], fig.spec["notes"])
```

![Viral DNA vs RNA, one point per sample × vOTU](../assets/figures/dna_vs_rna.png)

*Synthetic data. One point per sample × vOTU observed in both modalities with a positive value in either (detections in one modality only sit on the dotted lines); RNA-genome viruses were given extra RNA signal by construction.*

Only pairs observed in both modalities are plotted (samples whose RNA was not assayed drop
out). A pair detected in one modality but not the other has a zero, which has no position on a
log axis; it is drawn on a dotted *not detected* line one decade below the smallest value, and
the notes give how many pairs sit on each line. Above 60,000 pairs a random subsample is drawn (`max_points`, `random_state`; noted in
the figure), and above 20,000 points the view uses the WebGL renderer in HTML.

## Gene level: the genome browser

`vm.datasets.add_synthetic_genomics` attaches simulated genomes, gene annotations, coverage,
variants, a codon alignment of a capsid gene and FEL-like site results to the most
prevalent vOTUs, so the views can be demonstrated.

```python
vm.datasets.add_synthetic_genomics(data, n_genomes=3, seed=0)
feature = data.uns["synthetic_genomics"]["genomes"][0]
fig = vm.pl.genome(data, feature=feature, selection="FEL_capsid")
fig.save("genome_tracks.png", dpi=110)
print(fig.spec["notes"])
```

![Genome browser tracks for one synthetic vOTU](../assets/figures/genome_tracks.png)

*Simulated genome, genes, coverage, variants and selection. Gene arrows are coloured by function inferred from the annotation's product text.*

Tracks (each omitted when there is no data): genes coloured by a functional class inferred
from the annotation `product` text by keyword (Structural, Replication, Lysis / lysogeny,
Auxiliary, Other function, Unknown for "hypothetical"/"uncharacterised"); GC content and GC
skew in windows; mean coverage per window per sample (linked to the sample selection; restrict
with `samples=`); variants as allele-frequency lollipops; site-level selection from a HyPhy
result. With your own files, attach them with `data.add_genomes("vOTUs.fasta")`,
`data.add_annotations("genes.gff3")`, `data.add_coverage("S1_rna.bedgraph", sample="S1")`
(bedGraph from `bedtools genomecov -bg/-bga`, or `samtools depth` output) and
`data.add_variants("calls.vcf")`.
See [Genomics files](../importing/genomics.md) for the readers and their heuristics.

## Alignment and site-level selection

```python
fig = vm.pl.alignment(data, name="capsid", selection="FEL_capsid")
fig.save("alignment_capsid.png", dpi=110)
```

![Codon alignment of a capsid gene with conservation and site selection](../assets/figures/alignment_capsid.png)

*Simulated alignment and FEL-like site results.*

The alignment view shows per-column conservation, gap fraction and information content, and
(optionally) site-level selection. Sequences whose names match dataset features are linked
to them. At most `max_sequences` (400) rows are drawn; column statistics use all sequences.

## Interpretation caveats

- **An RNA/DNA ratio is not by itself a measure of viral activity** (the figure says so):
  RNA viruses have no DNA signal, and RNA yield depends on extraction and library protocol.
- **Coverage gaps are blank, not zero**, unless the coverage file lists zero runs
  (`bedtools genomecov -bga`, `samtools depth -a`); see
  [coverage heuristics](../importing/genomics.md#coverage).
- **Gene function classes are keyword heuristics** on annotation text, intended for
  colouring, not for annotation.
- **Selection results are imported, not computed.** HyPhy parsing has been checked
  against hand-written fixtures, not yet a corpus of real outputs.
