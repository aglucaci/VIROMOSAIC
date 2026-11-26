from __future__ import annotations

import gzip
import json
import math

import numpy as np
import pandas as pd
import pytest

from viromosaic.io.genomics import (Alignment, HyPhyResult, coverage_windows, read_alignment, read_bedgraph,
                                    read_depth, read_hyphy, read_vcf)


def _w(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return p


# ------------------------------------------------------------------ VCF
LOFREQ = """##fileformat=VCFv4.0
##source=lofreq call
##reference=MN908947.3
##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw Depth">
##INFO=<ID=AF,Number=1,Type=Float,Description="Allele Frequency">
##INFO=<ID=SB,Number=1,Type=Integer,Description="Phred-scaled strand bias at this position">
##INFO=<ID=DP4,Number=4,Type=Integer,Description="Counts for ref-forward bases, ref-reverse, alt-forward and alt-reverse bases">
##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">
##INFO=<ID=HRUN,Number=1,Type=Integer,Description="Homopolymer length to the right of report indel position">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
MN908947.3\t241\t.\tC\tT\t49314\tPASS\tDP=1450;AF=0.995862;SB=0;DP4=0,2,700,744
MN908947.3\t3037\t.\tC\tT\t.\tPASS\tDP=2011;AF=0.031330;SB=3;DP4=1000,940,33,30
MN908947.3\t6513\t.\tGTTC\tG\t2316\tPASS\tDP=980;AF=0.120408;SB=0;DP4=430,431,60,59;INDEL;HRUN=1
MN908947.3\t21765\t.\tT\tTACATG\t812\tsb_fdr\tDP=1200;AF=0.050000;SB=40;DP4=570,570,30,30;INDEL;HRUN=2
MN908947.3\t28881\t.\tGGG\tAAC\t3000\tPASS\tDP=1300;AF=0.4;SB=0;DP4=390,390,260,260
"""

BCFTOOLS = """##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw read depth">
##INFO=<ID=DP4,Number=4,Type=Integer,Description="Number of high-quality ref-forward , ref-reverse, alt-forward and alt-reverse bases">
##INFO=<ID=MQ,Number=1,Type=Integer,Description="Average mapping quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="List of Phred-scaled genotype likelihoods">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Number of high-quality bases">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (high-quality bases)">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\t.\tA\tG,T\t225.4\tPASS\tDP=80;DP4=10,10,30,30;MQ=60\tGT:PL:DP:AD\t1/2:255,0,10,0,20,30:40:10,20,10\t0/1:200,0,50,190,60,255:40:30,5,5
chr1\t200\t.\tC\tA\t30\tLowQual\tMQ=60\tGT:PL:DP:AD\t0/1:30,0,20:.:6,4\t./.:.:.:.
"""

IVAR = """##fileformat=VCFv4.2
##source=iVar
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REF_DP,Number=1,Type=Integer,Description="Depth of reference base">
##FORMAT=<ID=REF_RV,Number=1,Type=Integer,Description="Depth of reference base on reverse reads">
##FORMAT=<ID=REF_QUAL,Number=1,Type=Integer,Description="Mean quality of reference base">
##FORMAT=<ID=ALT_DP,Number=1,Type=Integer,Description="Depth of alternate base">
##FORMAT=<ID=ALT_RV,Number=1,Type=Integer,Description="Depth of alternate base on reverse reads">
##FORMAT=<ID=ALT_QUAL,Number=1,Type=Integer,Description="Mean quality of alternate base">
##FORMAT=<ID=ALT_FREQ,Number=1,Type=Float,Description="Frequency of alternate base">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA
MN908947.3\t23403\t.\tA\tG\t.\tPASS\t.\tGT:REF_DP:REF_RV:REF_QUAL:ALT_DP:ALT_RV:ALT_QUAL:ALT_FREQ\t1:2:1:35:398:200:36:0.995
"""


def test_vcf_lofreq(tmp_path):
    df = read_vcf(_w(tmp_path, "s1.vcf", LOFREQ))
    assert list(df.columns) == ["seqid", "pos", "ref", "alt", "qual", "filter", "af", "dp", "type", "info"]
    assert df["pos"].dtype == np.int64
    assert df["pos"].tolist() == [241, 3037, 6513, 21765, 28881]
    assert df["type"].tolist() == ["snv", "snv", "deletion", "insertion", "mnv"]
    assert math.isnan(df.loc[1, "qual"]) and df.loc[0, "qual"] == 49314
    assert df.loc[1, "af"] == pytest.approx(0.03133)
    assert df.loc[1, "dp"] == 2011
    assert df.loc[2, "info"]["INDEL"] is True and df.loc[2, "info"]["DP4"] == [430, 431, 60, 59]
    assert df.loc[3, "filter"] == "sb_fdr"


def test_vcf_gz_matches_plain(tmp_path):
    p = tmp_path / "s1.vcf.gz"
    p.write_bytes(gzip.compress(LOFREQ.encode()))
    pd.testing.assert_frame_equal(read_vcf(p).drop(columns="info"),
                                  read_vcf(_w(tmp_path, "s1.vcf", LOFREQ)).drop(columns="info"))
    long = read_vcf(p, per_sample=True)
    assert set(long["sample"]) == {"s1"} and len(long) == 5


def test_vcf_multiallelic_bcftools(tmp_path):
    df = read_vcf(_w(tmp_path, "calls.vcf", BCFTOOLS))
    assert len(df) == 3
    m = df[df["pos"] == 100]
    assert m["alt"].tolist() == ["G", "T"]
    # AF from first sample's AD (Number=R): 20/40 and 10/40; DP from INFO
    assert m["af"].tolist() == pytest.approx([0.5, 0.25])
    assert m["dp"].tolist() == [80, 80]
    low = df[df["pos"] == 200].iloc[0]
    assert low["af"] == pytest.approx(0.4) and low["dp"] == 10   # DP = sum(AD) when DP is '.'

    long = read_vcf(_w(tmp_path, "calls.vcf", BCFTOOLS), per_sample=True)
    assert list(long.columns) == ["seqid", "pos", "ref", "alt", "sample", "af", "dp"]
    assert len(long) == 6
    s2 = long[(long["sample"] == "S2") & (long["pos"] == 100)]
    assert s2["af"].tolist() == pytest.approx([0.125, 0.125])
    missing = long[(long["sample"] == "S2") & (long["pos"] == 200)].iloc[0]
    assert math.isnan(missing["af"]) and math.isnan(missing["dp"])


def test_vcf_multiallelic_info_af(tmp_path):
    text = ("##fileformat=VCFv4.2\n"
            '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "v\t10\t.\tAC\tA,ACC,GT\t50\tPASS\tAF=0.1,0.2,0.3;DP=100\n")
    df = read_vcf(_w(tmp_path, "m.vcf", text))
    assert df["af"].tolist() == pytest.approx([0.1, 0.2, 0.3])
    assert df["type"].tolist() == ["deletion", "insertion", "mnv"]
    assert [r["AF"] for r in df["info"]] == pytest.approx([0.1, 0.2, 0.3])


def test_vcf_ivar_format(tmp_path):
    df = read_vcf(_w(tmp_path, "ivar.vcf", IVAR))
    assert df.loc[0, "af"] == pytest.approx(0.995)
    assert df.loc[0, "dp"] == 400 and math.isnan(df.loc[0, "qual"])


# ------------------------------------------------------------------ coverage
def test_bedgraph_bga_and_windows(tmp_path):
    text = ("track type=bedGraph name=cov\n"
            "chrV\t0\t50\t0\n"
            "chrV\t50\t150\t10\n"
            "chrV\t150\t250\t20\n")
    cov = read_bedgraph(_w(tmp_path, "s1.bedgraph", text))
    assert list(cov.columns) == ["seqid", "start", "end", "value", "sample"]
    assert cov["sample"].unique().tolist() == ["s1"]
    assert cov.attrs["full_coverage"] == {"s1": True}
    w = coverage_windows(cov, "chrV", 300, window=100)
    assert w["mean_depth"].tolist() == pytest.approx([5.0, 15.0, 10.0])  # 250..300 counted as 0
    assert w["covered_fraction"].tolist() == pytest.approx([1.0, 1.0, 0.5])


def test_bedgraph_sparse_windows(tmp_path):
    cov = read_bedgraph(_w(tmp_path, "x.bg", "chrV 50 150 10\nchrV 150 250 20\n"), sample="A")
    assert cov.attrs["full_coverage"] == {"A": False}
    w = coverage_windows(cov, "chrV", 350, window=100)
    assert w["mean_depth"].tolist()[:3] == pytest.approx([10.0, 15.0, 20.0])
    assert math.isnan(w["mean_depth"].iloc[3])
    assert w["end"].tolist() == [100, 200, 300, 350]
    # explicit override: unreported positions are zero
    w0 = coverage_windows(cov, "chrV", 350, window=100, full_coverage=True)
    assert w0["mean_depth"].tolist() == pytest.approx([5.0, 15.0, 10.0, 0.0])


def test_samtools_depth_multi_sample(tmp_path):
    text = "#CHROM\tPOS\tS1.bam\tS2.bam\n" + "".join(f"v\t{p}\t{p}\t{0 if p > 3 else 2}\n" for p in range(1, 7))
    cov = read_depth(_w(tmp_path, "d.depth", text))
    assert set(cov["sample"]) == {"S1.bam", "S2.bam"}
    s1 = cov[cov["sample"] == "S1.bam"]
    assert s1["start"].tolist() == list(range(6)) and s1["end"].tolist() == list(range(1, 7))
    w = coverage_windows(cov, "v", 6, window=3)
    got = w.set_index(["sample", "window"])["mean_depth"]
    assert got[("S1.bam", 0)] == pytest.approx(2.0) and got[("S1.bam", 1)] == pytest.approx(5.0)
    assert got[("S2.bam", 0)] == pytest.approx(2.0) and got[("S2.bam", 1)] == pytest.approx(0.0)

    nohdr = read_depth(_w(tmp_path, "single.txt", "v\t6\t7\nv\t7\t9\n"))
    assert nohdr["sample"].unique().tolist() == ["single"]
    w = coverage_windows(nohdr, "v", 10, window=5)
    assert math.isnan(w["mean_depth"].iloc[0]) and w["mean_depth"].iloc[1] == pytest.approx(8.0)


# ------------------------------------------------------------------ alignments
def test_fasta_alignment_and_stats(tmp_path):
    text = ">s1 first\nACGT-\nA\n>s2\nACGTTA\n>s3\nAC-TTN\n>s4\nTCGT.A\n"
    aln = read_alignment(_w(tmp_path, "a.fasta", text))
    assert aln.names == ["s1", "s2", "s3", "s4"] and aln.length == 6 and aln.alphabet == "dna"
    assert aln.annotations["descriptions"] == {"s1": "first"}
    arr = aln.to_array()
    assert arr.dtype == np.uint8 and arr.shape == (4, 6) and arr[0, 0] == ord("A")
    st = aln.column_stats()
    assert list(st.columns) == ["position", "consensus", "consensus_freq", "gap_fraction", "entropy",
                                "n_nongap", "n_distinct"]
    c1 = st.iloc[0]
    assert c1["consensus"] == "A" and c1["consensus_freq"] == pytest.approx(0.75)
    assert c1["entropy"] == pytest.approx(-(0.75 * np.log2(0.75) + 0.25 * np.log2(0.25)))
    assert st.iloc[2]["gap_fraction"] == pytest.approx(0.25) and st.iloc[2]["n_nongap"] == 3
    assert st.iloc[4]["gap_fraction"] == pytest.approx(0.5) and st.iloc[4]["entropy"] == 0
    assert st.iloc[5]["n_distinct"] == 1  # N is not a residue
    sub = aln.subset(["s3", "s1"])
    assert sub.names == ["s3", "s1"] and sub.seqs[1] == "ACGT-A"
    with pytest.raises(KeyError):
        aln.subset(["nope"])


def test_protein_detection(tmp_path):
    aln = read_alignment(_w(tmp_path, "p.fa", ">a\nMKVLAAGIW\n>b\nMKILSAG-W\n"))
    assert aln.alphabet == "protein"
    assert aln.column_stats()["n_nongap"].tolist()[7] == 1


def test_unequal_lengths_error(tmp_path):
    with pytest.raises(ValueError, match="equal length"):
        read_alignment(_w(tmp_path, "bad.fa", ">a\nACGT\n>b\nACG\n"))
    with pytest.raises(ValueError):
        Alignment(["a", "b"], ["AC", "A"])


def test_phylip_sequential_relaxed(tmp_path):
    text = "3 12\nseq_one_long ACGTACGTAC\nGT\nseq2 ACGTACGT\nACGA\nx ACGTAC GTACGG\n"
    aln = read_alignment(_w(tmp_path, "a.phy", text))
    assert aln.names == ["seq_one_long", "seq2", "x"]
    assert aln.seqs == ["ACGTACGTACGT", "ACGTACGTACGA", "ACGTACGTACGG"]


def test_phylip_interleaved(tmp_path):
    text = ("4 20\n"
            "Turkey    AAGCTNGGGC ATTTCAGGGT\n"
            "Salmo_gairAAGCCTTGGC AGTGCAGGGT\n"
            "H. Sapiens ACCGGTTGGC CGTTCAGGGT\n"
            "Chimp     AAACCCTTGC CGTTACGCTT\n")
    aln = read_alignment(_w(tmp_path, "s.phy", text))  # strict 10-char names fall-back
    assert aln.names[1] == "Salmo_gair" and aln.length == 20

    text2 = ("3 15\n"
             "alpha  ACGTA\n"
             "beta   ACGTT\n"
             "gamma  ACCTA\n"
             "\n"
             "CCCCC\n"
             "GGGGG\n"
             "TTTTT\n"
             "\n"
             "AAAAA\n"
             "CCCCC\n"
             "GGGGG\n")
    aln = read_alignment(_w(tmp_path, "i.phy", text2), format="phylip")
    assert aln.names == ["alpha", "beta", "gamma"]
    assert aln.seqs == ["ACGTACCCCCAAAAA", "ACGTTGGGGGCCCCC", "ACCTATTTTTGGGGG"]


def test_stockholm_with_ss_cons(tmp_path):
    text = ("# STOCKHOLM 1.0\n"
            "#=GF ID   tRNA\n"
            "#=GS seq1 AC P00001\n"
            "seq1/1-10       GCGGA.UUUAGC\n"
            "seq2            GCGGAUUUUAGC\n"
            "#=GR seq1 SS    <<<<....>>>>\n"
            "#=GC SS_cons    <<<<....>>>>\n"
            "#=GC RF         xxxx....xxxx\n"
            "#=GC seq_cons   GCGGAUUUUAGC\n"
            "\n"
            "seq1/1-10       UC\n"
            "seq2            UC\n"
            "#=GC SS_cons    ..\n"
            "#=GC RF         xx\n"
            "//\n")
    aln = read_alignment(_w(tmp_path, "r.sto", text))
    assert aln.names == ["seq1/1-10", "seq2"]
    assert aln.seqs[0] == "GCGGA-UUUAGCUC" and aln.alphabet == "dna"
    assert aln.annotations["SS_cons"] == "<<<<....>>>>.."
    assert aln.annotations["RF"] == "xxxx....xxxxxx"
    assert "seq_cons" not in aln.annotations and aln.annotations["GF"]["ID"] == "tRNA"


def test_nexus_non_interleaved(tmp_path):
    text = """#NEXUS
[comment]
BEGIN TAXA;
  DIMENSIONS NTAX=3;
  TAXLABELS 'Homo sapiens' Pan Gorilla;
END;
BEGIN DATA;
  DIMENSIONS NTAX=3 NCHAR=12;
  FORMAT DATATYPE=DNA MISSING=? GAP=- MATCHCHAR=. INTERLEAVE=no;
  MATRIX
    'Homo sapiens'  ACGTACGT
                    ACGT
    Pan             ACGTAC..ACG-
    Gorilla         ACGTACTTAC?T
  ;
END;
"""
    aln = read_alignment(_w(tmp_path, "a.nex", text))
    assert aln.names == ["Homo sapiens", "Pan", "Gorilla"]
    assert aln.seqs == ["ACGTACGTACGT", "ACGTACGTACG-", "ACGTACTTAC?T"]
    assert aln.alphabet == "dna"


def test_nexus_interleaved_protein(tmp_path):
    text = """#NEXUS
begin characters;
  dimensions nchar=10;
  format datatype=protein interleave;
  matrix
  a MKVLA
  b MKILS
  a AGIWE
  b AG-WE
  ;
end;
"""
    aln = read_alignment(_w(tmp_path, "p.nexus", text))
    assert aln.seqs == ["MKVLAAGIWE", "MKILSAG-WE"] and aln.alphabet == "protein"


def test_alignment_unknown_format(tmp_path):
    with pytest.raises(ValueError):
        read_alignment(_w(tmp_path, "x.txt", "hello world\n"))


# ------------------------------------------------------------------ HyPhy
TREE = "((s1:0.01,s2:0.02)Node1:0.005,s3:0.03,s4:0.04)"


def _input(n_sites=4):
    return {"file name": "/data/gene.fasta", "number of sequences": 4, "number of sites": n_sites,
            "partition count": 1, "trees": {"0": TREE}}


def _branch_lengths(extra=None):
    nodes = {}
    for k, n in enumerate(["s1", "s2", "Node1", "s3", "s4"]):
        d = {"Global MG94xREV": 0.01 * (k + 1), "Nucleotide GTR": 0.009 * (k + 1), "original name": n}
        d.update((extra or {}).get(n, {}))
        nodes[n] = d
    return {"0": nodes, "attributes": {"Global MG94xREV": {"attribute type": "branch length",
                                                             "display order": 1}}}


def _dump(tmp_path, name, obj):
    p = tmp_path / name
    p.write_text(json.dumps(obj))
    return p


def test_hyphy_fel(tmp_path):
    js = {
        "analysis": {"info": "FEL (Fixed Effects Likelihood) estimates site-wise synonymous (&alpha;) and "
                             "non-synonymous (&beta;) rates, and uses a likelihood ratio test to determine "
                             "if beta != alpha at a site.", "version": "2.1"},
        "input": _input(),
        "fits": {"Global MG94xREV": {"Log Likelihood": -1234.5}},
        "MLE": {"headers": [["alpha", "Synonymous substitution rate at a site"],
                            ["beta", "Non-synonymous substitution rate at a site"],
                            ["alpha=beta", "The rate estimate under the neutral model"],
                            ["LRT", "Likelihood ration test statistic for beta = alpha, versus beta != alpha"],
                            ["p-value", "Asymptotic p-value for evidence of selection, i.e. beta != alpha"],
                            ["Total branch length", "The total length of branches contributing to inference"]],
                "content": {"0": [[1.2, 0.1, 0.5, 6.1, 0.013, 0.4],
                                  [0.5, 3.0, 1.1, 5.2, 0.022, 0.4],
                                  [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
                                  [1.0, 1.5, 1.2, 0.3, 0.58, 0.4]]}},
        "data partitions": {"0": {"name": "default", "coverage": [[0, 1, 2, 3]]}},
        "branch attributes": _branch_lengths(),
        "tested": {"0": {"s1": "test", "s2": "test", "Node1": "test", "s3": "test", "s4": "test"}},
    }
    res = read_hyphy(_dump(tmp_path, "gene.FEL.json", js))
    assert isinstance(res, HyPhyResult) and res.method == "FEL"
    s = res.sites
    assert s.columns[:8].tolist() == ["site", "partition", "alpha", "beta", "omega", "pvalue", "posterior",
                                      "selection"]
    assert s["site"].tolist() == [1, 2, 3, 4]
    assert s["selection"].tolist() == ["negative", "positive", "neutral", "neutral"]
    assert s.loc[1, "omega"] == pytest.approx(6.0) and math.isnan(s.loc[2, "omega"])
    assert {"alpha_eq_beta", "lrt", "total_branch_length"} <= set(s.columns)
    assert res.tree == TREE and res.input["n_sequences"] == 4 and res.input["file_name"].endswith("gene.fasta")
    assert set(res.branches["branch"]) == {"s1", "s2", "Node1", "s3", "s4"}
    strict = read_hyphy(_dump(tmp_path, "gene.FEL.json", js), threshold=0.015)
    assert strict.sites["selection"].tolist() == ["negative", "neutral", "neutral", "neutral"]


def test_hyphy_meme(tmp_path):
    js = {
        "analysis": {"info": "MEME (Mixed Effects Model of Evolution) estimates a site-wise synonymous "
                             "(&alpha;) and a two-category mixture of non-synonymous (&beta;-, with "
                             "proportion p-, and &beta;+ with proportion [1-p-]) rates", "version": "3.0"},
        "input": _input(3),
        "MLE": {"headers": [["&alpha;", "Synonymous substitution rate at a site"],
                            ["&beta;<sup>-</sup>", "Non-synonymous substitution rate at a site for the "
                                                   "negative/neutral evolution component"],
                            ["p<sup>-</sup>", "Mixture distribution weight allocated to &beta;<sup>-</sup>"],
                            ["&beta;<sup>+</sup>", "Non-synonymous substitution rate at a site for the "
                                                   "positive/neutral evolution component"],
                            ["p<sup>+</sup>", "Mixture distribution weight allocated to &beta;<sup>+</sup>"],
                            ["LRT", "Likelihood ratio test statistic for episodic diversification"],
                            ["p-value", "Asymptotic p-value for episodic diversification"],
                            ["# branches under selection", "The (very approximate and rough) estimate"],
                            ["Total branch length", "The total length of branches"],
                            ["MEME LogL", "Site Log-likelihood under the MEME model"],
                            ["FEL LogL", "Site Log-likelihood under the FEL model"],
                            ["Variation p", "Asymptotic p-value for whether or not there is evidence"]],
                "content": {"0": [[0.8, 0.2, 0.9, 25.0, 0.1, 7.4, 0.03, 1, 0.5, -10.1, -13.8, 0.2],
                                  [1.0, 0.5, 1.0, 0.0, 0.0, 0.0, 0.67, 0, 0.5, -8.0, -8.0, 1.0],
                                  [0.0, 0.0, 1.0, 2.0, 0.0, 0.1, 0.9, 0, 0.5, -5.0, -5.0, 1.0]]}},
        "data partitions": {"0": {"name": "default", "coverage": [[0, 1, 2]]}},
        "branch attributes": _branch_lengths(),
    }
    res = read_hyphy(_dump(tmp_path, "gene.MEME.json", js))
    assert res.method == "MEME"
    s = res.sites
    assert s["beta"].tolist() == [25.0, 0.0, 2.0]          # beta = beta+ for MEME
    assert {"beta_minus", "p_minus", "beta_plus", "p_plus", "n_branches_under_selection", "meme_logl",
            "variation_p"} <= set(s.columns)
    assert s["selection"].tolist() == ["positive", "neutral", "neutral"]
    assert s.loc[0, "omega"] == pytest.approx(25.0 / 0.8)


def test_hyphy_fubar(tmp_path):
    js = {
        "analysis": {"info": "FUBAR (Fast Unconstrained Bayesian AppRoximation) uses a Bayesian approach "
                             "to infer nonsynoymous (dN) and synonymous (dS) substitution rates",
                     "version": "2.2"},
        "input": _input(3),
        "MLE": {"headers": [["alpha", "Mean posterior synonymous substitution rate at a site"],
                            ["beta", "Mean posterior non-synonymous substitution rate at a site"],
                            ["beta-alpha", "Mean posterior beta-alpha"],
                            ["Prob[alpha>beta]", "Posterior probability of negative selection at a site"],
                            ["Prob[alpha<beta]", "Posterior probability of positive selection at a site"],
                            ["BayesFactor[alpha<beta]", "Empiricial Bayes Factor for positive selection"],
                            ["PSRF", "Potential scale reduction factor"],
                            ["Neff", "Estimated effective sample size"]],
                "content": {"0": [[0.5, 3.0, 2.5, 0.01, 0.97, 45.0, 1.0, 120.0],
                                  [2.0, 0.1, -1.9, 0.95, 0.02, 0.03, 1.0, 110.0],
                                  [1.0, 1.0, 0.0, 0.4, 0.5, 1.2, 1.0, 100.0]]}},
        "grid": [[0.1, 0.1, 0.01]],
    }
    res = read_hyphy(_dump(tmp_path, "gene.FUBAR.json", js))
    assert res.method == "FUBAR"
    s = res.sites
    assert s["posterior"].tolist() == pytest.approx([0.97, 0.02, 0.5])
    assert s["selection"].tolist() == ["positive", "negative", "neutral"]
    assert {"beta_alpha", "prob_alpha_gt_beta", "bayes_factor_alpha_lt_beta", "psrf", "neff"} <= set(s.columns)
    assert s["site"].tolist() == [1, 2, 3] and res.branches is None


def test_hyphy_slac(tmp_path):
    heads = [["ES", ""], ["EN", ""], ["S", ""], ["N", ""], ["P[S]", ""], ["dS", ""], ["dN", ""], ["dN-dS", ""],
             ["P [dN/dS > 1]", ""], ["P [dN/dS < 1]", ""], ["Total branch length", ""]]
    rows = [[1, 2, 0, 4, 0.3, 0.0, 2.0, 2.0, 0.04, 1.0, 0.3],
            [1, 2, 3, 0, 0.3, 3.0, 0.0, -3.0, 1.0, 0.01, 0.3]]
    js = {"analysis": {"info": "SLAC (Single Likelihood Ancestor Counting) uses a maximum likelihood "
                               "ancestral state reconstruction"},
          "input": _input(2),
          "MLE": {"headers": heads, "content": {"0": {"by-site": {"AVERAGED": rows, "RESOLVED": rows},
                                                      "by-branch": []}}}}
    res = read_hyphy(_dump(tmp_path, "slac.json", js))
    assert res.method == "SLAC"
    assert res.sites["selection"].tolist() == ["positive", "negative"]
    assert res.sites["pvalue"].tolist() == pytest.approx([0.04, 0.01])
    assert "dn_minus_ds" in res.sites.columns


def test_hyphy_busted(tmp_path):
    js = {
        "analysis": {"info": "BUSTED (branch-site unrestricted statistical test of episodic diversification) "
                             "uses a random effects branch-site model fitted jointly to all or a subset of "
                             "tree branches", "version": "4.0"},
        "input": _input(3),
        "fits": {
            "Unconstrained model": {"Log Likelihood": -2000.1, "estimated parameters": 30,
                                    "Rate Distributions": {
                                        "Test": {"0": {"omega": 0.05, "proportion": 0.8},
                                                 "1": {"omega": 1.0, "proportion": 0.18},
                                                 "2": {"omega": 12.5, "proportion": 0.02}}}},
            "Constrained model": {"Log Likelihood": -2005.3,
                                  "Rate Distributions": {
                                      "Test": {"0": {"omega": 0.04, "proportion": 0.7},
                                               "1": {"omega": 1.0, "proportion": 0.3},
                                               "2": {"omega": 1.0, "proportion": 0.0}}}},
        },
        "test results": {"LRT": 10.4, "p-value": 0.0028},
        "branch attributes": _branch_lengths({"s1": {"unconstrained": 0.02, "constrained": 0.019}}),
        "tested": {"0": {"s1": "test", "s2": "test", "Node1": "background", "s3": "test", "s4": "test"}},
        "Evidence Ratios": {"constrained": {"0": [[0.9, 15.2, 1.0]]},
                            "optimized null": {"0": [[0.8, 12.0, 1.1]]}},
    }
    res = read_hyphy(_dump(tmp_path, "busted.json", js))
    assert res.method == "BUSTED"
    assert res.tests["pvalue"] == pytest.approx(0.0028) and res.tests["lrt"] == pytest.approx(10.4)
    assert res.tests["rate_distributions"]["Unconstrained model"]["Test"][2] == (12.5, 0.02)
    assert res.tests["log_likelihood"]["Constrained model"] == pytest.approx(-2005.3)
    b = res.branches.set_index("branch")
    assert b.loc["Node1", "group"] == "background" and b.loc["s1", "unconstrained"] == pytest.approx(0.02)
    assert res.sites["er_constrained"].tolist() == pytest.approx([0.9, 15.2, 1.0])


def test_hyphy_absrel(tmp_path):
    def node(p_corr, p_unc, classes, lrt):
        return {"Baseline MG94xREV": 0.02, "Baseline MG94xREV omega ratio": 0.3, "Corrected P-value": p_corr,
                "Full adaptive model": 0.021, "LRT": lrt, "Nucleotide GTR": 0.018,
                "Rate Distributions": classes, "Rate classes": len(classes), "Uncorrected P-value": p_unc}
    js = {
        "analysis": {"info": "aBSREL (Adaptive branch-site random effects likelihood) uses an adaptive "
                             "random effects branch-site model framework to test whether each branch has "
                             "evolved under positive selection", "version": "2.3"},
        "input": _input(3),
        "test results": {"P-value threshold": 0.05, "positive test results": 1, "tested": 3},
        "branch attributes": {"0": {
            "s1": node(0.003, 0.001, [[0.1, 0.9], [40.0, 0.1]], 13.0),
            "s2": node(1.0, 0.5, [[0.4, 1.0]], 0.0),
            "Node1": node(0.3, 0.1, [[0.2, 0.95], [3.0, 0.05]], 2.1),
        }},
        "fits": {"Full adaptive model": {"Log Likelihood": -1500.0}},
    }
    res = read_hyphy(_dump(tmp_path, "absrel.json", js))
    assert res.method == "aBSREL"
    b = res.branches.set_index("branch")
    assert b.loc["s1", "selected"] and not b.loc["Node1", "selected"]
    assert b.loc["s1", "omega_classes"] == [(0.1, 0.9), (40.0, 0.1)] and b.loc["s1", "omega_max"] == 40.0
    assert {"pvalue_corrected", "pvalue_uncorrected", "baseline_omega", "rate_classes", "lrt"} <= set(b.columns)
    assert res.tests["positive_test_results"] == 1 and res.sites is None


def test_hyphy_relax_and_key_detection(tmp_path):
    js = {
        "input": _input(3),
        "test results": {"LRT": 4.2, "p-value": 0.04, "relaxation or intensification parameter": 0.45},
        "fits": {"RELAX alternative": {"Log Likelihood": -900.0, "Rate Distributions": {
            "Test": {"0": {"omega": 0.5, "proportion": 0.9}, "1": {"omega": 1.5, "proportion": 0.1}},
            "Reference": {"0": {"omega": 0.2, "proportion": 0.9}, "1": {"omega": 2.5, "proportion": 0.1}}}}},
        "branch attributes": _branch_lengths({"s1": {"k (general descriptive)": 0.4}}),
        "tested": {"0": {"s1": "Test", "s2": "Test", "Node1": "Reference", "s3": "Reference", "s4": "Reference"}},
    }
    res = read_hyphy(_dump(tmp_path, "relax.json", js))  # no analysis.info: detected from keys
    assert res.method == "RELAX" and res.tests["k"] == pytest.approx(0.45)
    assert res.branches.set_index("branch").loc["s1", "k"] == pytest.approx(0.4)
    assert res.tests["rate_distributions"]["RELAX alternative"]["Reference"][1] == (2.5, 0.1)


def test_hyphy_gz_and_unknown(tmp_path):
    p = tmp_path / "x.json.gz"
    p.write_bytes(gzip.compress(json.dumps({"foo": 1}).encode()))
    with pytest.raises(ValueError, match="Cannot detect"):
        read_hyphy(p)
