# Genomics files

Readers for variants, coverage, alignments and HyPhy selection results, used by the
[genome browser and alignment views](../workflows/genomes.md). They are pure parsers
(numpy, pandas, standard library) that return tidy tables or small dataclasses. Every
reader accepts plain or gzip/bgzip files, detected from the magic bytes rather than the
extension.

| Reader | Input | Returns | Attach with |
|---|---|---|---|
| `vm.io.read_vcf` | VCF 4.x (LoFreq, iVar/viralrecon, bcftools, VarScan, ...) | `DataFrame` | `data.add_variants(path)` |
| `vm.io.read_bedgraph` | bedGraph (`bedtools genomecov -bg/-bga`, mosdepth, ...) | `DataFrame` | `data.add_coverage(path, sample=)` |
| `vm.io.read_depth` | `samtools depth` (`-a`, `-H` optional) | `DataFrame` | `data.add_coverage(path, kind="depth")` |
| `vm.io.coverage_windows` | output of the two above | `DataFrame` | (used by the genome view) |
| `vm.io.read_alignment` | aligned FASTA, PHYLIP, Stockholm, NEXUS | `Alignment` | `data.add_alignment(path)` |
| `vm.io.read_hyphy` | HyPhy 2.5 JSON (FEL, MEME, SLAC, FUBAR, BUSTED, aBSREL, RELAX) | `HyPhyResult` | `data.add_selection(path, seqid=, offset=)` |

All `add_*` methods record the input checksum in provenance and are saved in workspaces.

## Variants (VCF)

```python
from pathlib import Path
import viromosaic as vm

Path("calls.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw read depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    "vOTU_1\t100\t.\tA\tG,T\t225\tPASS\tDP=80\tGT:AD\t1/2:10,20,10\t0/1:30,5,5\n"
    "vOTU_1\t200\t.\tCTT\tC\t30\tPASS\tDP=40\tGT:AD\t0/1:6,4\t./.:.\n")
v = vm.io.read_vcf("calls.vcf")
print(v[["seqid", "pos", "ref", "alt", "type", "af", "dp"]])
long = vm.io.read_vcf("calls.vcf", per_sample=True)
print(long[["pos", "alt", "sample", "af", "dp"]])
```

One row per ALT allele (`pos` 1-based; `type` is `snv`, `mnv`, `insertion`, `deletion` or
`complex`). With `per_sample=True`: one row per sample and allele; a VCF without sample
columns (e.g. LoFreq) yields a single sample named after the file stem.

**Allele-frequency heuristics** (first match wins):

1. INFO `AF` (LoFreq, bcftools `+fill-tags`). Note: freebayes' INFO `AF` is a
   genotype-based estimate, not a read fraction.
2. FORMAT of the **first** sample: `AF` (Mutect2, Clair3), `VAF` (DeepVariant, medaka),
   `ALT_FREQ` (iVar VCF from viralrecon), `FREQ` (VarScan, `"45.2%"` → 0.452).
3. FORMAT `AD`: with Number=R (ref + alts; bcftools, GATK) → `AD[alt] / sum(AD)`; with one
   value per ALT (VarScan) → `AD / DP`; iVar `ALT_DP / (REF_DP + ALT_DP)`.
4. NaN.

**Depth**: INFO `DP`, else first-sample FORMAT `DP`, else `sum(AD)` (Number=R), else
`REF_DP + ALT_DP` (iVar), else `RD + AD` (VarScan). Records whose ALT is `.` (reference
calls in gVCFs) are skipped; symbolic (`<DEL>`) and `*` alleles are typed `complex`.

!!! note "Uncertainty"
    The site-level table uses the **first** sample's FORMAT fields when INFO has no `AF`.
    For multi-sample VCFs, use `per_sample=True` (which `add_variants` does) to get each
    sample's own frequency.

## Coverage

```python
Path("S1.bedgraph").write_text("track type=bedGraph\n"
                               "vOTU_1\t0\t50\t0\nvOTU_1\t50\t150\t10\nvOTU_1\t150\t250\t20\n")
Path("S2.bedgraph").write_text("vOTU_1\t50\t150\t4\n")          # sparse: zero runs omitted
cov = vm.io.read_bedgraph("S1.bedgraph")
cov2 = vm.io.read_bedgraph("S2.bedgraph")
print(cov.attrs["full_coverage"], cov2.attrs["full_coverage"])
import pandas as pd
both = pd.concat([cov, cov2], ignore_index=True)
both.attrs["full_coverage"] = {**cov.attrs["full_coverage"], **cov2.attrs["full_coverage"]}
print(vm.io.coverage_windows(both, "vOTU_1", length=300, window=100))
```

Readers return `seqid, start` (0-based), `end` (exclusive), `value, sample`. `read_depth`
converts `samtools depth` positions to the same layout and takes sample names from a `-H`
header, else the file stem (`<stem>_1`, `<stem>_2`, ... for several columns).

### The zero-or-unknown rule

A position with no interval can mean depth 0 or "not reported". `coverage_windows` counts
such positions as **0** when the input declares full coverage and as **NaN** (left out of
the mean) otherwise. Full coverage is taken from `full_coverage=`, else from
`cov.attrs["full_coverage"]` (set by the readers), else inferred per sample: files that
contain zero-valued intervals were written with zero runs (`bedtools genomecov -bga`,
`samtools depth -a`), whereas sparse outputs (`-bg`, plain `samtools depth`) never contain
zeros. In the example, `S1` window 3 is 10.0 (positions 250–300 count as 0, because the
file lists a zero run), while `S2` (sparse) averages only its reported positions and its
third window, with nothing reported, is NaN rather than 0. Overlapping intervals: the later one wins.

`data.add_coverage(path, sample=None, kind="auto")` picks bedGraph for
`.bedgraph`/`.bg`/`.bdg` (optionally `.gz`) and `samtools depth` otherwise.

## Alignments

```python
Path("capsid_codon.fasta").write_text(">vOTU_1\nATGGCTAAA---TGA\n>vOTU_2\nATGGCAAAAGGGTGA\n>vOTU_3\nATGGCTAAC---TGA\n")
aln = vm.io.read_alignment("capsid_codon.fasta")
print(aln.names, aln.length, aln.alphabet)
print(aln.column_stats().head(4))
```

Formats: `"fasta"`, `"phylip"` (sequential or interleaved, relaxed or strict 10-character
names), `"stockholm"` (first alignment; `#=GC SS_cons`/`RF` and `#=GF` kept in
`annotations`), `"nexus"` (DATA/CHARACTERS MATRIX; honours `GAP`, `MISSING`, `MATCHCHAR`,
`INTERLEAVE`, `DATATYPE`) or `"auto"` (detected from the first non-blank line). Gaps are
normalised to `-` (`.` and `~` too, except in NEXUS where `GAP` is declared). Sequences of
unequal length raise an error. The alphabet (`dna` or `protein`) is detected.

## HyPhy selection results

```python
data = vm.datasets.synthetic(n_participants=6, n_features=60, seed=6)
data.add_alignment("capsid_codon.fasta")
name = data.add_selection("capsid.FEL.json", seqid="vOTU_00001", offset=2051, alignment="capsid_codon")
r = data.selection[name]
print(name, r["method"])
print(r["sites"][["site", "alpha", "beta", "omega", "pvalue", "selection"]])
```

`read_hyphy(path, threshold=None, method=None)` returns a `HyPhyResult` with `method`,
`sites` (site-level table), `branches` (branch-level table), `tests` (gene-wide results),
`tree` and `input`. `add_selection` stores it with `seqid` and `offset` (1-based genome
position of codon site 1) to place sites on a genome track, and `alignment` to link sites to
a stored alignment.

- **Method detection**: the earliest method name in `analysis.info`; otherwise key
  heuristics (SLAC `MLE.content["0"]["by-site"]`, FUBAR `Prob[alpha<beta]` header, MEME `β+`
  header, FEL `alpha=beta` header, RELAX K in `test results`, aBSREL `Corrected P-value`,
  BUSTED `Evidence Ratios`). Pass `method=` to force it.
- **Columns** are mapped by header name (HTML entities and tags removed, snake_case):

    | Method | alpha | beta | p-value / posterior |
    |---|---|---|---|
    | FEL | `alpha` | `beta` | `p-value` |
    | MEME | `alpha` | `β+` | `p-value` |
    | SLAC | `dS` | `dN` | min(`P [dN/dS > 1]`, `P [dN/dS < 1]`) |
    | FUBAR | `alpha` | `beta` | posterior `Prob[alpha<beta]` |

- `omega = beta / alpha` where `alpha > 0` (else NaN).
- **`selection` labels** use `threshold`: p ≤ 0.1 by default for FEL/MEME/SLAC; posterior
  ≥ 0.9 for FUBAR. FEL: positive/negative by the sign of `beta − alpha` among significant
  sites; MEME: positive only; SLAC: positive if `P [dN/dS > 1]` ≤ threshold, negative if
  `P [dN/dS < 1]` ≤ threshold; FUBAR: positive/negative from the two posteriors. For aBSREL
  the threshold applies to the corrected branch p-value (default: the file's own threshold,
  else 0.05).

!!! warning "Validation status"
    HyPhy JSON layouts differ between versions. FEL, MEME and FUBAR parsing is checked
    against hand-written fixtures; SLAC, BUSTED variants, aBSREL rate classes and RELAX key
    names are partly assumed. Parsing has not yet been validated against a corpus of real
    HyPhy 2.5.x outputs. Check `r["sites"]` against HyPhy's own summary for your files.
