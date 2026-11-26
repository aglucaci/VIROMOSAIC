"""v0.4: phylogenetics, longitudinal, spatial, genome and alignment views."""
import itertools
import json
import re

import numpy as np
import pandas as pd
import pytest

import viromosaic as vm
from viromosaic.datasets import BODY_SITES_SVG
from viromosaic.phylo import parse_newick, parse_nexus, read_tree

NWK = "((A:1,B:2)95:0.5,('C d':3,[&x=1]D:4)80:1,E:7);"


@pytest.fixture(scope="module")
def gdata():
    d = vm.datasets.synthetic(n_participants=14, visits=3, n_features=180, seed=4)
    vm.datasets.add_synthetic_genomics(d, n_genomes=2, n_aligned=20, seed=4)
    vm.pp.normalize(d, method="relative_abundance")
    vm.tl.alpha_diversity(d)
    return d


# ---------------------------------------------------------------- trees
def _tipdist(tr, a, b):
    dep = tr.depths()
    return dep[tr.find(a)] + dep[tr.find(b)] - 2 * dep[tr.mrca([a, b])]


def test_newick_parse_roundtrip_and_support():
    t = parse_newick(NWK)
    assert t.tips == ["A", "B", "C d", "D", "E"]
    assert t.support[t.mrca(["A", "B"])] == 95 and t.comment[t.find("D")] == "[&x=1]"
    again = parse_newick(t.to_newick())
    assert again.tips == t.tips
    np.testing.assert_allclose(sorted(again.depths()), sorted(t.depths()))


@pytest.mark.parametrize("how", ["midpoint", "outgroup"])
def test_reroot_preserves_patristic_distances(how):
    t = parse_newick(NWK)
    r = t.reroot(midpoint=True) if how == "midpoint" else t.reroot(outgroup=["A", "B"])
    for a, b in itertools.combinations(t.tips, 2):
        assert _tipdist(r, a, b) == pytest.approx(_tipdist(t, a, b))
    if how == "outgroup":
        assert set(r.descendant_tips(r.children()[r.root][0])) in ({"A", "B"}, {"C d", "D", "E"})


def test_midpoint_balances_longest_path():
    r = parse_newick(NWK).reroot(midpoint=True)
    dep = r.depths()
    tips = r.is_tip()
    left, right = r.children()[r.root]
    dl = max(dep[r.find(n)] for n in r.descendant_tips(left))
    dr = max(dep[r.find(n)] for n in r.descendant_tips(right))
    assert dl == pytest.approx(dr)
    assert tips.sum() == 5


def test_prune_collapse_ladderize_nexus():
    t = parse_newick(NWK)
    p = t.prune(["A", "D", "E"])
    assert sorted(p.tips) == ["A", "D", "E"] and _tipdist(p, "A", "D") == pytest.approx(_tipdist(t, "A", "D"))
    c = t.collapse(90)
    assert len(c.children()[c.root]) == 4
    nx = "#NEXUS\nbegin trees;\n translate 1 Alpha, 2 'Beta x';\n tree one = [&R] ((1:1,2:1):1,3:2);\nend;"
    tr = parse_nexus(nx)["one"]
    assert tr.tips == ["Alpha", "Beta x", "3"]
    with pytest.raises(ValueError):
        parse_newick("((A,B);")


def test_layouts_cover_all_nodes():
    t = parse_newick(NWK)
    for k in ("rectangular", "circular", "unrooted"):
        L = t.layout(k)
        assert len(L["x"]) == t.n_nodes and np.isfinite(L["x"]).all() and np.isfinite(L["y"]).all()
    rect = t.layout("rectangular")
    assert rect["y"][t.is_tip()].tolist() == [0, 1, 2, 3, 4]


def test_phylogeny_figure_links_tips(gdata):
    fig = vm.pl.phylogeny(gdata, groupby="site", root="midpoint")
    p = fig.payload
    assert p["n_tips"] == gdata.n_features
    assert int(np.asarray(p["in_data"]).sum()) == gdata.n_features
    assert np.asarray(p["group_prev"]).shape == (len(p["parent"]), 3)
    assert {"prevalence", "family"} <= {t["name"] for t in p["tracks"]}
    tr = read_tree(gdata.phylogenies["vOTU_tree"])
    assert sorted(p["ids"]) == sorted(tr.tips)
    pr = vm.pl.phylogeny(gdata, prune_to_data=True, min_support=70, layout="circular")
    assert "Pruned" in pr.spec["notes"][0]


# ---------------------------------------------------------- longitudinal
def test_trajectories_explicit_missing_visits(gdata):
    with pytest.raises(ValueError, match="within"):
        vm.pl.trajectories(gdata, feature="vOTU_00002")
    fig = vm.pl.trajectories(gdata, feature="vOTU_00002", within="site", groupby="site")
    p = fig.payload
    obs = gdata.obs_table()
    expected = obs.groupby(["participant_id", "site"]).size()
    n_missing = int((len(p["visits"]) - expected).sum())
    states = np.concatenate([s["state"] for s in p["series"]])
    assert int((states == 255).sum()) == n_missing
    assert all(np.isnan(s["y"][s["state"] != 0]).all() for s in p["series"])


def test_trajectories_not_assayed_in_rna(gdata):
    p = vm.pl.trajectories(gdata, feature="vOTU_00002", modality="viral_rna", within="site").payload
    states = np.concatenate([s["state"] for s in p["series"]])
    assert (states == 3).any()   # last-visit skin RNA was never assayed


def test_detection_timeline_states(gdata):
    fig = vm.pl.detection_timeline(gdata, top=5, within="site")
    M = np.asarray(fig.payload["values"])
    assert set(np.unique(M)) <= set(range(6))
    assert (M == 5).sum() > 0 and (M == 0).sum() > 0
    cs = fig.payload["cell_samples"]
    assert all((M[i, k] == 5) == (cs[i][k] is None) for i in range(M.shape[0]) for k in range(M.shape[1]))


# --------------------------------------------------------------- spatial
def test_geo_map_aggregates_locations(gdata):
    fig = vm.pl.geo_map(gdata, value="detection:vOTU_00002")
    p = fig.payload
    assert int(np.asarray(p["n"]).sum()) == gdata.n_samples
    v = np.asarray(p["color"]["values"], float)
    assert np.nanmin(v) >= 0 and np.nanmax(v) <= 1
    geo = {"type": "FeatureCollection", "features": [{"type": "Feature", "geometry": {
        "type": "Polygon", "coordinates": [[[-80, 30], [-70, 30], [-70, 45], [-80, 30]]]}}]}
    assert len(vm.pl.geo_map(gdata, boundaries=geo).payload["paths"]) == 1


def test_anatomy_regions_and_sanitising(gdata):
    evil = BODY_SITES_SVG.replace("<title>", "<script>alert(1)</script><title>").replace('id="gut"', 'id="gut" onclick="x()"')
    fig = vm.pl.anatomy(gdata, svg=evil, value="richness")
    p = fig.payload
    assert "<script" not in p["svg"] and "onclick" not in p["svg"]
    assert {r["region"]: r["found"] for r in p["regions"]} == {"gut": True, "oral": True, "skin": True}
    assert sum(r["n"] for r in p["regions"]) == gdata.n_samples
    fig2 = vm.pl.anatomy(gdata, svg=BODY_SITES_SVG.replace('id="skin"', 'id="dermis"'), region_ids={"skin": "dermis"})
    assert all(r["found"] for r in fig2.payload["regions"])


# ------------------------------------------------------ genome + alignment
def test_genome_tracks(gdata):
    g = gdata.uns["synthetic_genomics"]["genomes"][0]
    p = vm.pl.genome(gdata, feature=g).payload
    assert p["length"] == len(gdata.genomes[g])
    assert {"Structural", "Unknown"} <= {c["name"] for c in p["classes"]}
    cap = next(x for x in p["genes"] if x["product"] == "major capsid protein")
    assert cap["category"] == "Structural"
    sel = p["selection"]
    off = gdata.selection["FEL_capsid"]["offset"]
    assert sel["pos"][0] == off and sel["pos"][1] == off + 3
    cov = gdata.coverage[gdata.coverage.seqid == g]
    s0 = p["coverage"]["samples"][0]
    first = cov[(cov["sample"] == s0) & (cov.end <= p["coverage"]["window"])]
    if len(first):
        w = (first.end - first.start)
        assert p["coverage"]["values"][0, 0] == pytest.approx((first.value * w).sum() / w.sum(), rel=1e-5)


def test_gene_classifier():
    from viromosaic.pl.genomics import classify_product

    assert classify_product("Portal protein")[0] == "Structural"
    assert classify_product("DNA polymerase I")[0] == "Replication"
    assert classify_product("hypothetical protein")[0] == "Unknown"
    assert classify_product(None)[0] == "Unknown"
    assert classify_product("endolysin")[0] == "Lysis / lysogeny"


def test_alignment_view_and_selection_mapping(gdata):
    p = vm.pl.alignment(gdata).payload
    aln = gdata.alignments["capsid"]
    assert np.asarray(p["seqs"]).size == len(aln.names) * aln.length
    assert p["selection"]["frame"] == 3 and len(p["consensus"]) == aln.length
    assert 0 <= float(np.max(p["info"])) <= 2.0


def test_genomics_attach_and_workspace_roundtrip(gdata, tmp_path):
    d = gdata.copy()
    fa = tmp_path / "aln.fasta"
    fa.write_text(">x\nACGT-A\n>y\nACGTTA\n")
    d.add_alignment(fa)
    vcf = tmp_path / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                   "vOTU_00001\t10\t.\tA\tG\t50\tPASS\tDP=20;AF=0.3\tGT:DP\t0/1:20\n")
    d.add_variants(vcf)
    bg = tmp_path / "S1.bedgraph"
    bg.write_text("vOTU_00001\t0\t100\t5\nvOTU_00001\t100\t200\t0\n")
    d.add_coverage(bg)
    assert "aln" in d.alignments and (d.variants.seqid == "vOTU_00001").any() and (d.coverage["sample"] == "S1").any()
    d.write(tmp_path / "w.vmz")
    r = vm.read(tmp_path / "w.vmz")
    assert r.alignments["aln"].seqs == ["ACGT-A", "ACGTTA"]
    assert len(r.variants) == len(d.variants) and len(r.coverage) == len(d.coverage)
    pd.testing.assert_frame_equal(r.selection["FEL_capsid"]["sites"], d.selection["FEL_capsid"]["sites"], check_dtype=False)
    assert r.selection["FEL_capsid"]["offset"] == d.selection["FEL_capsid"]["offset"]


# ------------------------------------------------------- exports + report
@pytest.mark.parametrize("name,kw", [
    ("phylogeny", {"groupby": "site"}), ("trajectories", {"feature": "vOTU_00002", "within": "site", "groupby": "site"}),
    ("detection_timeline", {"top": 6, "within": "site"}), ("geo_map", {"value": "shannon"}),
    ("anatomy", {"svg": BODY_SITES_SVG, "value": "richness"}), ("alignment", {}),
])
def test_v04_views_export(gdata, tmp_path, name, kw):
    fig = getattr(vm.pl, name)(gdata, **kw)
    for ext in ("png", "svg", "html"):
        assert fig.save(tmp_path / f"x.{ext}").stat().st_size > 500


def test_genome_export(gdata, tmp_path):
    g = gdata.uns["synthetic_genomics"]["genomes"][0]
    assert vm.pl.genome(gdata, feature=g).save(tmp_path / "g.pdf").stat().st_size > 1000


def test_report_includes_new_sections(gdata, tmp_path):
    out = vm.report.create(gdata, output=tmp_path / "r.html", groupby="site")
    text = out.read_text()
    for h in ("Evolutionary relationships", "Longitudinal dynamics", "Spatial distribution", "Genomes, alignments"):
        assert h in text
    doc = json.loads(re.search(r'id="vm-data">(.*?)</script>', text, re.S).group(1).replace("<\\/", "</"))
    views = {f["spec"]["view"] for f in doc["figures"]}
    assert {"tree", "trajectories", "geomap", "msa"} <= views
