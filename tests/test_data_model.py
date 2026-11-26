import numpy as np
import pandas as pd
import pytest

import viromosaic as vm
from viromosaic.data.states import ObsState


def test_read_preserves_observation_states(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"],
                taxonomy=small_tables["taxonomy"])
    mod = d.modality()
    assert mod.shape == (4, 4)
    st = pd.DataFrame(mod.state_array(), index=mod.obs_names, columns=mod.var_names)
    assert st.loc["S001", "VirusD"] == ObsState.MISSING
    assert st.loc["S004", "VirusB"] == ObsState.BELOW_DETECTION
    assert st.loc["S002", "VirusA"] == ObsState.OBSERVED  # an observed zero
    v, s = mod.to_samples(d.samples.index)
    # S005 has metadata but no assay -> NOT_ASSAYED, not zero
    i = list(d.samples.index).index("S005")
    assert (s[i] == ObsState.NOT_ASSAYED).all() and np.isnan(v[i]).all()
    counts = mod.state_counts()
    assert counts["missing"] == 1 and counts["below_detection"] == 1 and counts["observed_zero"] == 6


def test_orientation_autodetect(small_tables, tmp_path):
    df = pd.read_csv(small_tables["abundance"], sep="\t", index_col=0, dtype=str, keep_default_na=False).T
    p = tmp_path / "t.tsv"
    df.index.name = "feature_id"
    df.to_csv(p, sep="\t")
    d = vm.read(abundance=p, samples=small_tables["samples"])
    assert list(d.modality().obs_names) == ["S001", "S002", "S003", "S004"]


def test_unknown_token_rejected(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("sample_id\tV1\nS1\tabc\n")
    with pytest.raises(ValueError, match="abc"):
        vm.read(abundance=p)


def test_taxonomy_lineage_and_unclassified_labels(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"],
                taxonomy=small_tables["taxonomy"])
    lab = d.taxonomy_labels("family")
    assert lab["VirusB"] == "Microviridae"
    assert lab["VirusA"] == "Unclassified Caudoviricetes"
    assert lab["VirusD"] == "Unclassified"
    agg = d.aggregate("family")
    assert agg.loc["S001", "Unclassified Caudoviricetes"] == 120
    assert np.isnan(agg.loc["S005"]).all()


def test_validate_flags_problems(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"])
    rep = d.validate()
    assert rep.ok
    assert any("NOT_ASSAYED" in m for m in rep.info)
    d.samples.loc["S001", "latitude"] = 200
    assert not d.validate().ok


def test_external_modality_with_sample_map(data):
    assert "proteomics" in data.modalities
    s = data.get_sample_values("proteomics:PROT000")
    assert s.index.equals(data.samples.index) and s.notna().mean() > 0.9


def test_subset_and_query(data):
    sub = data.query_samples("site == 'gut' and cohort == 'A'")
    assert set(sub.samples["site"]) == {"gut"}
    assert all(sid in sub.samples.index for sid in sub.modality().sample_ids)
    f = list(data.modality().var_names[:10])
    sub2 = data.subset(features=f)
    assert list(sub2.modality().var_names) == f
    assert sub.provenance.last("subset")["params"]["query"]


def test_selection_roundtrip(data, tmp_path):
    sel = data.save_selection("core", samples=data.samples.index[:3], features=["vOTU_00001"])
    assert data.selections["core"].samples == sel.samples
    p = tmp_path / "sel.json"
    import json

    p.write_text(json.dumps({"name": "browser", "samples": ["x"], "features": []}))
    assert data.load_selection(p).samples == ["x"]


def test_workspace_roundtrip_dir_and_zip(data, tmp_path):
    vm.pp.normalize(data, method="relative_abundance")
    vm.tl.beta_diversity(data)
    vm.tl.pcoa(data)
    data.add_phylogeny("((vOTU_00001:0.1,vOTU_00002:0.2):0.05,vOTU_00003:0.3);")
    data.save_selection("s", samples=data.samples.index[:2])
    for target in (tmp_path / "ws.vmz", tmp_path / "ws_dir"):
        data.write(target)
        d2 = vm.read_workspace(target)
        for name, m in data.modalities.items():
            m2 = d2.modalities[name]
            assert (m2.state_array() == m.state_array()).all()
            assert set(m2.layers) == set(m.layers)
            np.testing.assert_allclose(m2.layer("raw").toarray(), m.layer("raw").toarray())
            assert m2.sample_map.equals(m.sample_map)
        assert d2.default_modality == data.default_modality
        np.testing.assert_allclose(d2.embeddings["pcoa"].to_numpy(), data.embeddings["pcoa"].to_numpy())
        assert d2.phylogenies == data.phylogenies
        assert "s" in d2.selections
        assert len(d2.provenance) >= len(data.provenance) - 1


def test_manifest_matches_schema(data, tmp_path):
    jsonschema = pytest.importorskip("jsonschema")
    import json
    from pathlib import Path

    data.write(tmp_path / "w")
    schema = json.loads((Path(__file__).parents[1] / "schemas" / "workspace.schema.json").read_text())
    jsonschema.validate(json.loads((tmp_path / "w" / "manifest.json").read_text()), schema)
