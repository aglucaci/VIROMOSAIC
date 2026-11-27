# Generic tables

Any pipeline that ends in an abundance table can feed VIROMOSAIC. `vm.read` builds a
dataset from generic files; `MosaicData.add_*` methods attach more later. Accepted formats:
CSV, TSV/TXT/TAB (optionally `.gz`/`.bz2`/`.xz`), Excel (`.xlsx`/`.xls`), Parquet (with
`pyarrow`), or a pandas DataFrame. The separator is chosen by extension (`.csv` → comma,
`.tsv`/`.txt`/`.tab` → tab, otherwise sniffed).

## Example files

The examples below write three small files and read them back. Note the abundance table is
**features × samples** and contains `NA`, `<LOD` and an observed `0`.

```python
from pathlib import Path

Path("viral_abundance.tsv").write_text(
    "vOTU\tS1\tS2\tS3\tS4\n"
    "vOTU_1\t120\t0\t35\tNA\n"
    "vOTU_2\t<LOD\t18\t0\t7\n"
    "vOTU_3\t0\t0\t240\t11\n")
Path("sample_metadata.tsv").write_text(
    "sample_id\tparticipant_id\tsite\tsequencing_depth\n"
    "S1\tP1\tgut\t2100000\nS2\tP1\toral\t1800000\nS3\tP2\tgut\t2500000\nS4\tP2\toral\t900000\n")
Path("viral_taxonomy.tsv").write_text(
    "contig_id\tlineage\n"
    "vOTU_1\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n"
    "vOTU_2\tViruses;Monodnaviria;Sangervirae;Phixviricota;Malgrandaviricetes;Petitvirales;Microviridae\n"
    "vOTU_3\tUnclassified\n")
```

## `vm.read`

```python
import viromosaic as vm

data = vm.read(abundance="viral_abundance.tsv", samples="sample_metadata.tsv",
               taxonomy="viral_taxonomy.tsv")
print(data)
print(data.provenance.last("add_modality")["params"]["orientation_used"])
print(data.validate())
```

Only `abundance` is required. Other arguments: `features=` (feature catalog: length,
completeness, host, ...), `participants=`, `genomes=` (FASTA), `annotations=` (GFF3),
`phylogeny=` (Newick/Nexus), `modality=` (default `"viral"`), `feature_type=`,
`measurement=` (default `"read_count"`), `orientation=`, `na_tokens=`, `sample_key=`,
`feature_key=`. If `abundance` is a `.vmz` (or a directory with a `manifest.json`), the
workspace is loaded instead.

## Orientation detection

With `orientation="auto"` (the default), the matrix orientation is decided by matching its
row and column ids against the sample and feature ids already known (from `samples=` and
`taxonomy=`/`features=` metadata, which `vm.read` loads first):

1. if more row ids match samples (and column ids match features) than the reverse, the
   file is **samples × features**; if the reverse, **features × samples**;
2. if nothing matches (no metadata yet), the side with more ids is assumed to be features,
   and a warning says the orientation was guessed.

The orientation used is recorded in provenance (`orientation_used`). Pass
`orientation="samples_by_features"` or `"features_by_samples"` to skip detection; this is
recommended in pipelines.

## Missing and below-detection tokens

Non-numeric cells are read as observation states, case-insensitively and with whitespace
stripped:

| Token(s) | State |
|---|---|
| empty, `NA`, `N/A`, `NaN`, `null`, `None` | `MISSING` |
| `<LOD`, `<DL`, `BDL`, `below_detection` | `BELOW_DETECTION` |
| `not_assayed`, `notassayed` | `NOT_ASSAYED` |
| `filtered` | `FILTERED` |

Any other non-numeric value raises an error listing examples, so a typo never becomes a
silent zero. Declare extra tokens with `na_tokens={token: state}`:

```python
Path("rna_counts.tsv").write_text(
    "sample_id\tvOTU_1\tvOTU_2\tvOTU_3\n"
    "S1\t15\tND\t0\nS2\t0\t4\tqc_fail\nS3\t9\t0\t31\n")
data.add_modality("viral_rna", "rna_counts.tsv", orientation="samples_by_features",
                  na_tokens={"ND": "BELOW_DETECTION", "qc_fail": "MISSING"})
print(data.modality("viral_rna").state_counts())
```

`S4` has no row in the RNA table, so it is `NOT_ASSAYED` in that modality, not zero.

## Identifier columns

Metadata tables are indexed by the first matching column (case-insensitive), else their
first column, unless you pass `key=` (`sample_key=`/`feature_key=` in `vm.read`):

| Entity | Recognised id columns |
|---|---|
| sample | `sample_id`, `sample`, `samples`, `sampleid`, `#sample_id` |
| participant | `participant_id`, `participant`, `subject_id`, `subject`, `host_id` |
| feature | `feature_id`, `votu`, `votu_id`, `contig_id`, `virus_id`, `seq_name`, `sequence_id`, `genome`, `contig`, `id` |

Duplicate ids raise an error. In matrices, the first column holds the row ids.

## Taxonomy

`taxonomy=` / `data.add_taxonomy()` accepts either rank columns (`realm`, `kingdom`,
`phylum`, `class`, `order`, `family`, `genus`, `species`) or one `lineage` / `taxonomy` /
`classification` / `taxonomic_lineage` column with `;`-separated ranks. For lineages:

- a leading `Viruses` level is dropped;
- the remaining fields are assigned **by position** starting at `realm`, so lineages must
  keep empty fields for missing ranks (as geNomad's do: `...;Caudoviricetes;;`);
- GTDB-style prefixes (`d__`, `f__`, ...) are stripped; `unclassified`, `unknown`, `NA`
  and empty values become missing;
- a `taxonomy_confidence`, `confidence` or `taxonomy_score` column is kept as
  `taxonomy_confidence`.

```python
print(data.features)
print(data.taxonomy_labels("family").to_dict())
```

## More metadata

```python
Path("clinical.tsv").write_text("participant_id\tage\tantibiotics\nP1\t34\tno\nP2\t61\tyes\n")
data.add_metadata("clinical.tsv", entity="participant")
print(data.obs_table()[["participant_id", "site", "age", "antibiotics"]])
```

`add_metadata(table, entity="sample" | "participant" | "feature", key=None)` merges by id
(new values fill in, existing columns are updated where the new table has values). A
`collection_date` sample column is parsed as dates. Participant columns become available to
every sample through `data.obs_table()`, filters and `query_samples`.

## Other generic inputs

| Input | Method | Notes |
|---|---|---|
| FASTA genomes | `add_genomes(path)` | adds `sequence_length` and `gc_content` to the catalog |
| GFF3 annotations | `add_annotations(path)` | keeps `ID`, `Name`, `product`, `gene` attributes; adds `gene_count` |
| Newick / Nexus tree | `add_phylogeny(path_or_string, name=)` | tips matched to feature ids |
| extra measurement layer | `add_modality(name, table, feature_type=, measurement=, sample_map=)` | see [Data model](../concepts/data-model.md#assays-samples-and-replicates) |

From the command line, `viromosaic import` wraps `vm.read` (see [CLI](../cli.md#import)).
