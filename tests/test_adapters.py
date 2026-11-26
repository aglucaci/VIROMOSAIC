"""Pipeline adapters (geNomad, CheckV, vConTACT, CoverM, Kraken2, Bracken) and AnnData/MuData I/O."""
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

import viromosaic as vm
from viromosaic.data.states import ObsState
from viromosaic.io.adapters import (read_bracken, read_checkv, read_coverm, read_genomad, read_kraken2_report,
                                    read_vcontact)
from viromosaic.io import multimodal as mm
from viromosaic.plugins import get_adapter

GENOMAD = (
    "seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\t"
    "marker_enrichment\ttaxonomy\n"
    "k141_1\t45012\tDTR\tNA\t62\t11\t0.9871\tNA\t9\t42.1\t"
    "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n"
    "k141_7|provirus_1203_38110\t36908\tProvirus\t1203-38110\t48\t11\t0.9412\tNA\t5\t21.7\t"
    "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n"
    "k141_9\t5386\tNo terminal repeats\tNA\t7\t11\t0.8123\tNA\t1\t6.2\t"
    "Viruses;Monodnaviria;Sangervirae;Phixviricota;Malgrandaviricetes;Petitvirales;Microviridae\n"
    "k141_12\t3120\tNo terminal repeats\tNA\t4\t11\t0.7001\tNA\t0\t2.0\tUnclassified\n"
)

CHECKV = (
    "contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\t"
    "miuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\n"
    "k141_1\t45012\tNo\tNA\t62\t40\t0\tComplete\tHigh-quality\t100.0\tDTR (high-confidence)\t0.0\t1.0\t\n"
    "k141_7|provirus_1203_38110\t36908\tYes\t35800\t48\t30\t3\tHigh-quality\tHigh-quality\t96.2\t"
    "AAI-based (high-confidence)\t3.0\t1.0\t\n"
    "k141_9\t5386\tNo\tNA\t7\t5\t0\tMedium-quality\tGenome-fragment\t61.5\tAAI-based (medium-confidence)\t0.0\t1.0\t\n"
    "k141_12\t3120\tNo\tNA\t4\t0\t0\tNot-determined\tGenome-fragment\tNA\tNA\t0.0\t1.0\tno viral genes detected\n"
)


@pytest.fixture
def genomad(tmp_path):
    p = tmp_path / "assembly_virus_summary.tsv"
    p.write_text(GENOMAD)
    return p


@pytest.fixture
def checkv(tmp_path):
    p = tmp_path / "quality_summary.tsv"
    p.write_text(CHECKV)
    return p


# ------------------------------------------------------------------ geNomad
def test_genomad_features_and_taxonomy(genomad):
    d = read_genomad(genomad)
    f = d.features
    assert list(f.index) == ["k141_1", "k141_7|provirus_1203_38110", "k141_9", "k141_12"]
    assert f.loc["k141_1", "sequence_length"] == 45012
    assert bool(f.loc["k141_1", "is_circular"]) and not bool(f.loc["k141_9", "is_circular"])
    assert bool(f.loc["k141_7|provirus_1203_38110", "is_provirus"])
    assert not bool(f.loc["k141_1", "is_provirus"])
    assert f.loc["k141_9", "gene_count"] == 7
    assert f.loc["k141_1", "virus_score"] == pytest.approx(0.9871)
    assert f["genomad_fdr"].isna().all()  # NA stays NaN
    assert f.loc["k141_1", "class"] == "Caudoviricetes"
    assert f.loc["k141_1", "realm"] == "Duplodnaviria"
    assert f.loc["k141_9", "family"] == "Microviridae"
    assert pd.isna(f.loc["k141_12", "realm"])  # 'Unclassified' is not a taxon
    e = d.provenance.last("read_genomad")
    assert e["input"]["path"].endswith("virus_summary.tsv") and e["input"]["checksum"].startswith("sha256:")
    assert get_adapter("genomad") is read_genomad


def test_genomad_provirus_from_name_only(tmp_path):
    p = tmp_path / "v.tsv"
    p.write_text("seq_name\tlength\ttopology\tcoordinates\tn_genes\tvirus_score\ttaxonomy\n"
                 "c1|provirus_10_900\t890\tProvirus\tNA\t2\t0.8\tUnclassified\n")
    d = read_genomad(p)
    assert bool(d.features.loc["c1|provirus_10_900", "is_provirus"])


# ------------------------------------------------------------------- CheckV
def test_checkv_merges_and_keeps_na(genomad, checkv):
    d = read_checkv(checkv, read_genomad(genomad))
    f = d.features
    assert len(f) == 4
    assert np.isnan(f.loc["k141_12", "completeness"])  # NA completeness is not 0
    assert f.loc["k141_9", "completeness"] == pytest.approx(61.5)
    assert f.loc["k141_1", "checkv_quality"] == "Complete"
    assert f.loc["k141_9", "miuvig_quality"] == "Genome-fragment"
    assert bool(f.loc["k141_7|provirus_1203_38110", "provirus"]) and not bool(f.loc["k141_1", "provirus"])
    assert f.loc["k141_7|provirus_1203_38110", "host_genes"] == 3
    assert f.loc["k141_7|provirus_1203_38110", "contamination"] == pytest.approx(3.0)
    assert f.loc["k141_1", "class"] == "Caudoviricetes"  # geNomad taxonomy survives
    assert d.provenance.last("read_checkv")["n_completeness_na"] == 1


# ----------------------------------------------------------------- vConTACT
def test_vcontact2_overview(tmp_path, genomad):
    p = tmp_path / "genome_by_genome_overview.csv"
    p.write_text(
        ",Genome,Order,Family,Genus,VC,VC Status,Size,VC Subcluster,Quality,Adjusted P-value,"
        "VC Avg. Density,VC Avg. Distance,VC Kingdoms,VC Phyla,VC Classes,VC Orders,VC Families,VC Genera,Genus Confidence\n"
        "0,k141_1,Unassigned,Unassigned,Unassigned,VC_12_0,Clustered,3,VC_12_0,1.0,0.0,0.6,2.0,1,1,1,1,1,1,1.0\n"
        "1,k141_7|provirus_1203_38110,Unassigned,Unassigned,Unassigned,VC_12_0,Clustered,3,VC_12_0,1.0,0.0,0.6,2.0,1,1,1,1,1,1,1.0\n"
        "2,Escherichia phage T4,Caudovirales,Myoviridae,Tequatrovirus,VC_12_0,Clustered,3,VC_12_0,1.0,0.0,0.6,2.0,1,1,1,1,1,1,1.0\n"
        "3,k141_9,Unassigned,Unassigned,Unassigned,,Singleton,,,,,,,,,,,,,\n"
        "4,k141_12,Unassigned,Unassigned,Unassigned,,Outlier,,,,,,,,,,,,,\n")
    d = read_vcontact(p, read_genomad(genomad))
    f = d.features
    assert len(f) == 4  # reference genome not added to the catalog
    assert f.loc["k141_1", "cluster_id"] == "VC_12_0"
    assert f.loc["k141_1", "cluster_size"] == 3
    assert pd.isna(f.loc["k141_9", "cluster_id"]) and f.loc["k141_9", "cluster_status"] == "Singleton"
    assert pd.isna(f.loc["k141_12", "cluster_id"]) and f.loc["k141_12", "cluster_status"] == "Outlier"
    assert d.provenance.last("read_vcontact")["params"]["version"] == "vcontact2"
    # standalone: references kept
    d2 = read_vcontact(p)
    assert "Escherichia phage T4" in d2.features.index


def test_vcontact2_overlap_status(tmp_path):
    p = tmp_path / "genome_by_genome_overview.csv"
    p.write_text("Genome,VC,VC Status\nA,VC_1_0,Clustered\nB,,Overlap (VC_1_0/VC_2_0)\nC,VC_2_1,Clustered/Singleton\n")
    f = read_vcontact(p).features
    assert pd.isna(f.loc["B", "cluster_id"]) and f.loc["B", "cluster_status"].startswith("Overlap")
    assert f.loc["C", "cluster_id"] == "VC_2_1"


def test_vcontact3_final_assignments(tmp_path):
    p = tmp_path / "final_assignments.csv"
    p.write_text("GenomeName,RefSeqID,Proteins,Reference,Size (Kb),realm (prediction),family (prediction),"
                 "genus (prediction)\n"
                 "k141_1,,62,False,45.0,Duplodnaviria,novel_family_3,novel_genus_7_of_novel_family_3\n"
                 "k141_9,,7,False,5.4,Monodnaviria,Microviridae,novel_genus_7_of_novel_family_3\n"
                 "NC_000866,NC_000866,278,True,168.9,Duplodnaviria,Straboviridae,Tequatrovirus\n"
                 "k141_12,,4,False,3.1,,,\n")
    d = read_vcontact(p)
    f = d.features
    assert "NC_000866" not in f.index  # Reference=True rows dropped
    assert f.loc["k141_1", "cluster_id"] == f.loc["k141_9", "cluster_id"] == "novel_genus_7_of_novel_family_3"
    assert pd.isna(f.loc["k141_12", "cluster_id"]) and f.loc["k141_12", "cluster_status"] == "Unassigned"
    e = d.provenance.last("read_vcontact")["params"]
    assert e["version"] == "vcontact3" and e["genome_col"] == "GenomeName" and e["cluster_col"] == "genus (prediction)"


# ------------------------------------------------------------------- CoverM
COVERM = (
    "Contig\tS1.sorted.bam Mean\tS1.sorted.bam Trimmed Mean\tS1.sorted.bam Covered Fraction\tS1.sorted.bam Read Count\t"
    "S1.sorted.bam RPKM\t"
    "S2.sorted.bam Mean\tS2.sorted.bam Trimmed Mean\tS2.sorted.bam Covered Fraction\tS2.sorted.bam Read Count\t"
    "S2.sorted.bam RPKM\n"
    "k141_1\t12.5\t11.9\t0.98\t3810\t150.2\t0\t0\t0\t0\t0\n"
    "k141_9\t0.4\t0\t0.12\t15\t4.1\t3.1\t2.9\t0.91\t120\t50.5\n"
    "k141_12\t1.2\t1.0\t0.55\t30\t9.0\tNA\tNA\tNA\tNA\tNA\n"
)


@pytest.fixture
def coverm(tmp_path):
    p = tmp_path / "coverm_contig.tsv"
    p.write_text(COVERM)
    return p


def test_coverm_default_read_count(coverm):
    d = read_coverm(coverm)
    m = d.modality("viral")
    assert list(m.obs_names) == ["S1", "S2"]
    assert list(m.var_names) == ["k141_1", "k141_9", "k141_12"]
    assert m.measurement == "read_count"
    dense = m.dense()
    assert dense[0, 0] == 3810 and dense[1, 0] == 0  # observed zero
    assert np.isnan(dense[1, 2])  # NA → missing, not zero
    st = m.state_array()
    assert st[1, 2] == ObsState.MISSING and st[1, 0] == ObsState.OBSERVED
    assert {"mean", "trimmed_mean", "covered_fraction", "rpkm"} <= set(m.layers)
    assert m.layer("covered_fraction")[0, 1] == pytest.approx(0.12)
    assert d.provenance.last("read_coverm")["params"]["method"] == "read count"
    assert set(d.samples.index) == {"S1", "S2"} and set(d.features.index) == {"k141_1", "k141_9", "k141_12"}


def test_coverm_method_and_breadth_threshold(coverm, genomad):
    d = read_coverm(coverm, read_genomad(genomad), method="trimmed_mean", min_covered_fraction=0.5)
    m = d.modality("viral")
    assert m.measurement == "trimmed_mean_coverage"
    st = m.state_array()
    # S1/k141_9: trimmed mean 0 → observed zero (not positive, so not flagged)
    assert st[0, 1] == ObsState.OBSERVED
    # S2/k141_9: 0.91 breadth → kept; S1/k141_12: 0.55 → kept
    assert st[1, 1] == ObsState.OBSERVED and st[0, 2] == ObsState.OBSERVED
    d2 = read_coverm(coverm, min_covered_fraction=0.5, method="Read Count")
    st2 = d2.modality("viral").state_array()
    assert st2[0, 1] == ObsState.BELOW_DETECTION  # 15 reads but only 12% covered
    assert d2.provenance.last("read_coverm")["n_below_detection"] == 1
    assert d2.modality("viral").layer("raw")[0, 1] == 0  # flagged cell stores nothing


def test_coverm_genome_mode_sample_names(tmp_path):
    p = tmp_path / "coverm_genome.tsv"
    p.write_text("Genome\tref.fna/A_R1.fastq.gz Relative Abundance (%)\tref.fna/A_R1.fastq.gz Mean\t"
                 "ref.fna/B_R1.fastq.gz Relative Abundance (%)\tref.fna/B_R1.fastq.gz Mean\n"
                 "unmapped\t80.0\tNA\t70.0\tNA\n"
                 "vOTU_1\t15.0\t3.2\t30.0\t5.5\n"
                 "vOTU_2\t5.0\t1.1\t0\t0\n")
    d = read_coverm(p, modality="dna")
    m = d.modality("dna")
    assert list(m.obs_names) == ["A", "B"]
    assert list(m.var_names) == ["vOTU_1", "vOTU_2"]
    assert m.measurement == "relative_abundance"  # no read count: first method
    assert d.provenance.last("read_coverm")["unmapped"]["relative abundance (%)"]["A"] == "80.0"
    with pytest.raises(ValueError, match="Covered Fraction"):
        read_coverm(p, modality="x", min_covered_fraction=0.1)
    with pytest.raises(ValueError, match="not in CoverM"):
        read_coverm(p, modality="y", method="TPM")


# ------------------------------------------------------------------ Kraken2
def _kreport(lines):
    return "".join("\t".join(str(x) for x in row) + "\n" for row in lines)


KR_S1 = _kreport([
    (90.00, 900, 900, "U", 0, "unclassified"),
    (10.00, 100, 0, "R", 1, "root"),
    (4.00, 40, 0, "R1", 131567, "  cellular organisms"),
    (4.00, 40, 0, "D", 2, "    Bacteria"),
    (4.00, 40, 40, "S", 562, "      Escherichia coli"),
    (6.00, 60, 0, "D", 10239, "  Viruses"),
    (6.00, 60, 0, "D1", 2731341, "    Duplodnaviria"),
    (6.00, 60, 0, "K", 2731360, "      Heunggongvirae"),
    (6.00, 60, 0, "P", 2731618, "        Uroviricota"),
    (6.00, 60, 0, "C", 2731619, "          Caudoviricetes"),
    (4.00, 40, 0, "F", 2946170, "            Straboviridae"),
    (4.00, 40, 0, "G", 10663, "              Tequatrovirus"),
    (4.00, 40, 35, "S", 10665, "                Tequatrovirus T4"),
    (0.50, 5, 5, "S1", 99999, "                  Tequatrovirus T4 strain x"),
    (2.00, 20, 0, "G", 186765, "            Lambdavirus"),
    (2.00, 20, 20, "S", 10710, "              Lambdavirus lambda"),
])
KR_S2 = _kreport([
    (95.00, 950, 950, "U", 0, "unclassified"),
    (5.00, 50, 0, "R", 1, "root"),
    (5.00, 50, 0, "D", 10239, "  Viruses"),
    (5.00, 50, 0, "D1", 2731341, "    Duplodnaviria"),
    (5.00, 50, 0, "K", 2731360, "      Heunggongvirae"),
    (5.00, 50, 0, "P", 2731618, "        Uroviricota"),
    (5.00, 50, 0, "C", 2731619, "          Caudoviricetes"),
    (5.00, 50, 0, "G", 186765, "            Lambdavirus"),
    (5.00, 50, 50, "S", 10710, "              Lambdavirus lambda"),
])


@pytest.fixture
def kraken_dir(tmp_path):
    d = tmp_path / "kraken"
    d.mkdir()
    (d / "S1.kreport").write_text(KR_S1)
    (d / "S2.report.txt").write_text(KR_S2)
    (d / "README.md").write_text("not a report\n")
    return d


def test_kraken2_viral_species(kraken_dir):
    d = read_kraken2_report(kraken_dir)
    m = d.modality("kraken2")
    assert list(m.obs_names) == ["S1", "S2"]
    assert set(m.var_names) == {"10665", "10710"}  # E. coli dropped, S1 subspecies not a feature
    dense = pd.DataFrame(m.dense(), index=m.obs_names, columns=m.var_names)
    assert dense.loc["S1", "10665"] == 40  # clade reads include the strain
    assert dense.loc["S2", "10665"] == 0  # absent from S2's report: observed zero, not missing
    assert m.state_array().sum() == 0
    f = d.features
    assert f.loc["10665", "taxon_name"] == "Tequatrovirus T4"
    assert f.loc["10665", "realm"] == "Duplodnaviria"
    assert f.loc["10665", "family"] == "Straboviridae" and f.loc["10665", "genus"] == "Tequatrovirus"
    assert f.loc["10710", "class"] == "Caudoviricetes" and pd.isna(f.loc["10710", "family"])
    assert set(d.provenance.last("read_kraken2_report")["inputs"]) == {"S1", "S2"}


def test_kraken2_all_taxa_genus_taxon_reads(kraken_dir, tmp_path):
    d = read_kraken2_report([kraken_dir / "S1.kreport", kraken_dir / "S2.report.txt"], rank="genus",
                            viral_only=False, count="taxon_reads")
    m = d.modality("kraken2")
    assert set(m.var_names) == {"10663", "186765"}
    assert not m.is_viral and m.var.loc["10663", "taxon_name"] == "Tequatrovirus"
    assert m.dense().sum() == 0  # genera have no directly assigned reads here
    # minimizer-data reports (8 columns) parse too
    rows = [ln.split("\t") for ln in KR_S2.strip().split("\n")]
    p = tmp_path / "S3.k2report"
    p.write_text("".join("\t".join(r[:3] + ["100", "50"] + r[3:]) + "\n" for r in rows))
    d3 = read_kraken2_report(p)
    assert list(d3.modality("kraken2").var_names) == ["10710"]


def test_kraken2_adds_to_existing_catalog(kraken_dir, genomad):
    d = read_kraken2_report(kraken_dir, read_genomad(genomad))
    assert d.features.loc["k141_1", "class"] == "Caudoviricetes"  # contig taxonomy not erased
    assert d.features.loc["10665", "genus"] == "Tequatrovirus"


# ------------------------------------------------------------------ Bracken
def test_bracken(tmp_path):
    hdr = "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
    d_ = tmp_path / "br"
    d_.mkdir()
    (d_ / "S1.bracken").write_text(hdr + "Tequatrovirus T4\t10665\tS\t35\t5\t40\t0.66667\n"
                                         "Lambdavirus lambda\t10710\tS\t20\t0\t20\t0.33333\n")
    (d_ / "S2_bracken.tsv").write_text(hdr + "Lambdavirus lambda\t10710\tS\t50\t0\t50\t1.00000\n")
    (d_ / "S1.kreport").write_text(KR_S1)  # Bracken directories also hold reports: ignored
    d = read_bracken(d_)
    m = d.modality("bracken")
    assert list(m.obs_names) == ["S1", "S2"]
    dense = pd.DataFrame(m.dense(), index=m.obs_names, columns=m.var_names)
    assert dense.loc["S1", "10665"] == 40 and dense.loc["S2", "10665"] == 0
    assert m.state_array().sum() == 0
    assert m.layer("fraction")[0, 0] == pytest.approx(0.66667)
    assert m.var.loc["10710", "taxon_name"] == "Lambdavirus lambda"
    assert get_adapter("bracken") is read_bracken


def test_full_pipeline_validates(genomad, checkv, coverm, tmp_path):
    d = read_genomad(genomad)
    read_checkv(checkv, d)
    read_coverm(coverm, d)
    d.add_metadata(pd.DataFrame({"site": ["gut", "oral"]}, index=pd.Index(["S1", "S2"], name="sample_id")))
    r = d.validate()
    assert r.ok, r
    steps = [e["step"] for e in d.provenance]
    assert {"read_genomad", "read_checkv", "read_coverm"} <= set(steps)


# ---------------------------------------------------------- AnnData / MuData
def _adata():
    ad = pytest.importorskip("anndata")
    X = sp.csr_matrix(np.array([[5.0, 0, np.nan], [0, 3.0, 1.0], [2.0, 0, 0]]))
    obs = pd.DataFrame({"site": pd.Categorical(["gut", "oral", "gut"])}, index=["S1", "S2", "S3"])
    var = pd.DataFrame({"family": ["Microviridae", "Straboviridae", None]}, index=["v1", "v2", "v3"])
    a = ad.AnnData(X=X, obs=obs, var=var)
    a.layers["tpm"] = sp.csr_matrix(np.array([[1e5, 0, 0], [0, 7e5, 3e5], [1e6, 0, 0]]))
    a.obsm["X_umap"] = np.arange(6, dtype=float).reshape(3, 2)
    return a


def test_read_h5ad_sparse_nan(tmp_path):
    a = _adata()
    p = tmp_path / "x.h5ad"
    a.write_h5ad(p)
    d = mm.read_h5ad(p)
    m = d.modality("viral")
    assert sp.issparse(m.layer("raw"))
    assert m.state_array()[0, 2] == ObsState.MISSING
    assert np.isnan(m.dense()[0, 2]) and m.dense()[0, 1] == 0  # implicit zero = observed zero
    assert m.layer("tpm")[1, 1] == 7e5
    assert d.samples.loc["S2", "site"] == "oral"
    assert d.features.loc["v1", "family"] == "Microviridae"
    assert d.embeddings["umap"].shape == (3, 2)
    e = d.provenance.last("from_anndata")
    assert e["n_nan_as_missing"] == 1 and "MISSING" in e["note"]
    # primary layer choice; X kept as layer "X"
    with pytest.warns(UserWarning, match="non-primary layers"):  # X's NaN, now a secondary layer
        d2 = mm.read_h5ad(p, layer="tpm", measurement="tpm")
    m2 = d2.modality("viral")
    assert m2.measurement == "tpm" and "X" in m2.layers and m2.layer("raw")[2, 0] == 1e6


def test_read_h5ad_dense_nonviral(tmp_path):
    ad = pytest.importorskip("anndata")
    a = ad.AnnData(X=np.array([[1.5, np.nan], [0.2, 0.0]]), obs=pd.DataFrame(index=["S1", "S2"]),
                   var=pd.DataFrame({"gene": ["IFNG", "IL6"]}, index=["P1", "P2"]))
    p = tmp_path / "prot.h5ad"
    a.write_h5ad(p)
    d = mm.read_h5ad(p, modality="proteomics", feature_type="protein", measurement="intensity")
    m = d.modality("proteomics")
    assert not m.is_viral and m.var.loc["P2", "gene"] == "IL6"
    assert m.state_array()[0, 1] == ObsState.MISSING and m.state_array()[1, 1] == ObsState.OBSERVED
    assert len(d.features) == 0


def test_read_zarr(tmp_path):
    pytest.importorskip("zarr")
    a = _adata()
    p = tmp_path / "x.zarr"
    a.write_zarr(p)
    d = mm.read_zarr(p)
    assert d.modality("viral").state_array()[0, 2] == ObsState.MISSING
    assert d.provenance.last("from_anndata")["input"]["path"].endswith("x.zarr")


def test_read_h5mu_two_modalities(tmp_path):
    ad = pytest.importorskip("anndata")
    md = pytest.importorskip("mudata")
    vir = _adata()
    prot = ad.AnnData(X=np.array([[1.0, np.nan], [2.0, 3.0]]), obs=pd.DataFrame({"batch": ["b1", "b2"]}, index=["S1", "S2"]),
                      var=pd.DataFrame(index=["IFNG", "IL6"]))
    mdata = md.MuData({"virome": vir, "proteomics": prot})
    mdata.obs["group"] = ["case", "ctrl", "case"]
    mdata.obs["proteomics:batch"] = ["b1", "b2", None]
    p = tmp_path / "x.h5mu"
    mdata.write(p)
    d = mm.read_h5mu(p, measurements={"proteomics": "intensity"})
    assert set(d.modalities) == {"virome", "proteomics"}
    assert d.modality("virome").is_viral and not d.modality("proteomics").is_viral
    assert d.default_modality == "virome"
    assert d.modality("proteomics").measurement == "intensity"
    assert d.modality("proteomics").state_array()[0, 1] == ObsState.MISSING
    assert d.samples.loc["S1", "group"] == "case"
    assert d.samples.loc["S2", "proteomics_batch"] == "b2"  # 'mod:col' → 'mod_col'
    assert d.samples.loc["S3", "virome_site"] == "gut"
    assert set(d.features.index) == {"v1", "v2", "v3"}
    assert list(d.modality("proteomics").obs_names) == ["S1", "S2"]  # S3 not assayed: no row, no zeros


def test_write_h5mu_roundtrip_states(tmp_path, coverm, genomad):
    pytest.importorskip("mudata")
    d = read_coverm(coverm, read_genomad(genomad), min_covered_fraction=0.5)
    d.add_metadata(pd.DataFrame({"site": ["gut", "oral"], "day": [1, 7]}, index=pd.Index(["S1", "S2"])))
    p = tmp_path / "out.h5mu"
    mm.write_h5mu(d, p)
    back = mm.read_h5mu(p)
    a, b = d.modality("viral"), back.modality("viral")
    assert list(b.obs_names) == list(a.obs_names) and list(b.var_names) == list(a.var_names)
    np.testing.assert_array_equal(b.state_array(), a.state_array())  # BELOW_DETECTION survives
    np.testing.assert_array_equal(np.nan_to_num(b.dense(), nan=-1), np.nan_to_num(a.dense(), nan=-1))
    assert b.measurement == "read_count" and b.is_viral
    assert back.samples.loc["S2", "site"] == "oral"
    assert back.features.loc["k141_1", "class"] == "Caudoviricetes"
    assert "covered_fraction" in b.layers


def test_missing_anndata_message(monkeypatch, tmp_path):
    import builtins

    real = builtins.__import__

    def fake(name, *a, **k):
        if name == "anndata" or name.startswith("anndata."):
            raise ImportError("no anndata")
        return real(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", fake)
    import importlib

    monkeypatch.setattr(importlib, "import_module", lambda n, *a: fake(n))
    with pytest.raises(ImportError, match=r"viromosaic\[anndata\]"):
        mm.read_h5ad(tmp_path / "nope.h5ad")
