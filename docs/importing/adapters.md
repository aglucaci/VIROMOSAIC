# Pipeline adapters

Readers for the native outputs of common viral metagenomics tools. Each takes the tool's
file(s) and an optional existing dataset, merges what it reads, records a provenance entry
(input paths, checksums, parameters) and returns the dataset: a new one when `data` is
`None`, otherwise the same object, modified in place.

| Reader | Input | Adds |
|---|---|---|
| `vm.io.read_genomad` | geNomad `<prefix>_virus_summary.tsv` | feature metadata, taxonomy |
| `vm.io.read_checkv` | CheckV `quality_summary.tsv` | genome quality metadata |
| `vm.io.read_vcontact` | vConTACT2 `genome_by_genome_overview.csv`, vConTACT3 `final_assignments.csv` | `cluster_id`, `cluster_status`, `cluster_size` |
| `vm.io.read_coverm` | CoverM `contig` / `genome` table | abundance modality (+ other methods as layers) |
| `vm.io.read_kraken2_report` | Kraken2 reports (also Bracken `.kreport`) | abundance modality + taxonomy |
| `vm.io.read_bracken` | Bracken abundance tables | abundance modality |

They are also registered as plugins (`vm.plugins.get_adapter("coverm")`, ...).

!!! warning "Validated against documented formats, not yet against real outputs"
    The adapters' test fixtures are hand-written from each tool's documented output format.
    vConTACT3 column names in particular are matched heuristically. Please report
    mismatches with real files.

The example below runs on small files in each tool's format (the repository's test
fixtures), placed in `genomad/`, `checkv/`, `vcontact2/`, `kraken/` and `bracken/`.

## A typical assembly-based workflow

```python
import viromosaic as vm

data = vm.io.read_genomad("genomad/assembly_virus_summary.tsv")     # catalog + taxonomy
vm.io.read_checkv("checkv/quality_summary.tsv", data)               # quality
vm.io.read_vcontact("vcontact2/genome_by_genome_overview.csv", data)  # clusters
vm.io.read_coverm("coverm_contig.tsv", data, method="Read Count", min_covered_fraction=0.5)
print(data)
print(data.features[["sequence_length", "is_provirus", "completeness", "checkv_quality", "cluster_id"]])
print(data.modality().state_counts())
```

## geNomad

`read_genomad(virus_summary_tsv, data=None)` produces `sequence_length`, `is_circular`
(topology `DTR` or containing "circular"), `is_provirus` (`coordinates` not NA, or
`|provirus` in the sequence name), `gene_count`, `virus_score`, and when present
`genomad_topology`, `genomad_coordinates`, `genetic_code`, `genomad_fdr`, `n_hallmarks`,
`marker_enrichment`. Taxonomy ranks are parsed from the `taxonomy` lineage (positional,
leading `Viruses` dropped; see [Taxonomy](tables.md#taxonomy)).

## CheckV

`read_checkv(quality_summary_tsv, data=None)` produces `completeness` and `contamination`
(NA stays NaN, it is not 0), `checkv_quality`, `miuvig_quality`, `provirus` (bool),
`proviral_length`, `gene_count`, `viral_genes`, `host_genes`, `completeness_method`,
`kmer_freq`, `checkv_warnings` and `sequence_length` (from `contig_length`). Use
`vm.pp.filter_features(data, min_completeness=50)` to filter on it.

## vConTACT2 / vConTACT3

`read_vcontact(path, data=None, *, genome_col=None, cluster_col=None, keep_references=None)`:

- **vConTACT2**: `cluster_id` = `VC`. Genomes whose `VC Status` is `Singleton`, `Outlier` or
  `Overlap (...)` get `cluster_id` NaN; `Clustered/Singleton` genomes keep their VC.
- **vConTACT3** (`final_assignments.csv`; column names vary between releases): the genome
  column is `genome_col`, else the first of `Genome`, `GenomeName`, `genome_name`,
  `genome_id`, `contig_id`, `Name`, `ID`, else the first column; the cluster column is
  `cluster_col`, else the first of `VC`, `viral_cluster`, `cluster`, `cluster_id`, `vc_id`,
  else a column containing both "genus" and "prediction" (vConTACT3's genus-level
  assignment, used as the VC equivalent), else any column containing "cluster", else
  `genus`. Rows with a true `Reference` column are dropped unless `keep_references=True`.
- When `data` already has features, only rows for those features are kept (reference
  genomes are not added to your catalog) unless `keep_references=True`. `cluster_size`
  counts members in the whole vConTACT output, references included. The detected version
  and the columns used are recorded in provenance; check them for vConTACT3.

## CoverM

`read_coverm(path, data=None, modality="viral", measurement=None, min_covered_fraction=None, *, method=None, feature_type="viral_population")`:

- The first column is `Contig`/`Genome`; then `<sample> <Method>` columns. `method` chooses the
  primary (`raw`) layer (e.g. `"Read Count"`, `"trimmed_mean"`, `"TPM"`); default is Read
  Count if present, else the first method. Every other method present for all samples
  becomes an extra layer (snake_case, e.g. `covered_fraction`, `rpkm`).
- Sample names drop directory parts and suffixes such as `.sorted`, `.bam`, `.fastq.gz`. The
  genome-mode `unmapped` row is dropped (its values are kept in provenance).
- With `min_covered_fraction` (needs a Covered Fraction column), observed positive cells
  below that breadth become `BELOW_DETECTION` (via `vm.pp.detection_threshold`). This is the
  usual guard against spurious detections from reads piling up on a small region.
- Non-numeric/NA cells are `MISSING`.

```python
print(data.modality().layers.keys())
print(data.provenance.last("read_coverm")["n_below_detection"], "cell(s) below the breadth threshold")
```

## Kraken2 and Bracken (read-based)

```python
kr = vm.io.read_kraken2_report("kraken/", rank="S")         # one report per sample
print(kr.modality("kraken2"))
print(kr.features[["taxon_name", "taxon_rank", "family"]])

br = vm.io.read_bracken("bracken/")
print(br.modality("bracken").layers.keys())
```

`read_kraken2_report(paths_or_dir, data=None, rank="S", viral_only=True, modality="kraken2", *, count="clade_reads", feature_type=None)`:

- `paths_or_dir`: a directory, a file, a list of files or a `{sample: path}` dict. The
  sample id is the file name without `.report`/`.kreport`/`.k2report`/`.txt`/... suffixes.
- Taxa at `rank` (a Kraken rank code such as `"S"`, `"G"`, `"F"` or a rank name) become
  features identified by **taxid**; values are clade reads (or `count="taxon_reads"`).
- With `viral_only=True`, only taxa under Viruses (taxid 10239) are kept, registered as
  catalog features with `taxon_name`, `taxon_rank` and taxonomy rebuilt from the report's
  indentation. Otherwise they go to the modality's `var`.
- Reports written with `--report-minimizer-data` (8 columns) are supported.

`read_bracken(paths_or_dir, data=None, modality="bracken", *, feature_type="taxon")`: values
(`raw`) are `new_est_reads`; `fraction_total_reads` is kept as layer `fraction`. Bracken
tables carry no lineage, so no taxonomy is attached (read the Bracken `.kreport` with
`read_kraken2_report` for that). Pass `feature_type="virus"` to register the taxids as
viral catalog features.

**Absent taxa are observed zeros.** In both classifiers' outputs, a taxon missing from one
sample's report while present in others is recorded as an *observed* zero: the classifier
ran on that sample and did not assign reads to it.

## Caveats

- Read-based classifiers assign reads to reference taxa; their "features" (taxids) are not
  comparable to assembly-based vOTUs, so keep them in separate modalities.
- Kraken2 `clade_reads` at a rank include reads assigned to descendants; `taxon_reads` do
  not. Choose deliberately and keep it consistent across samples.
- geNomad/CheckV columns are read by name; renamed or reordered columns in future tool
  versions may need an update to the adapter.
