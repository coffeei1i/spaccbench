"""Small regression cases for the historical panel, D2 and pathway handoff."""

from __future__ import annotations

import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spaccbench import evaluate, load_scenario
from spaccbench.core.d4_pathway import compute_pathway_activity, load_gmt
from spaccbench.resources import resolve_data_file
from tools.build_scenario import (
    _annotate_panel,
    _read_activity,
    main,
    select_top25,
    spatial_coordinates,
)


def _section():
    n = 100
    # Group B has the largest raw ligand mean. Group A has higher log CPM.
    matrix = np.repeat([[5, 5, 0], [10, 1, 989]], n // 2, axis=0).astype(float)
    labels = np.repeat(["A group", "B"], n // 2)
    obs = pd.DataFrame(
        {
            "subclass": labels,
            "annotation": labels,
            "x": np.arange(n),
            "y": np.zeros(n),
            "imagerow": np.arange(n) * 2,
            "imagecol": np.ones(n),
        },
        index=[f"{i:03d}" for i in range(n)],
    )
    data = ad.AnnData(
        X=sparse.csr_matrix(matrix),
        obs=obs,
        var=pd.DataFrame(index=["L", "R", "other"]),
    )
    data.obsm["spatial"] = np.c_[np.arange(n), np.ones(n) * 8]
    return data


DB = pd.DataFrame({"ligand": ["L"], "receptor": ["R"], "n_sources": [2]})


@pytest.mark.parametrize("scenario", ["THA", "ctx", "E9.5_E2S2.MOSTA", "mouse_5XFAD_241"])
def test_stored_x_log_cpm_and_alternative_receiver(scenario):
    data = _section()
    panel, ref = select_top25(data, DB, scenario=scenario)
    assert panel.loc[0, "sender_celltype"] == "A_group"
    assert panel.loc[0, "receiver_celltype"] == "B"
    assert ref.index.equals(data.obs_names)
    # Put conflicting values in both alternate sources.
    alt = data.copy()
    alt.X = alt.X[::-1].copy()
    alt = alt[:, ["R", "other", "L"]].copy()
    data.raw = alt
    data.layers["counts"] = data.X[::-1].copy()
    same, same_ref = select_top25(data, DB, scenario=scenario)
    pd.testing.assert_frame_equal(same, panel)
    pd.testing.assert_frame_equal(same_ref, ref)
    # Reverse only X. Equidistant neighbours can break mirror symmetry at k=5.
    control = _section()
    control.X = control.X[::-1].copy()
    _, expected = select_top25(control, DB, scenario=scenario)
    assert not np.allclose(expected["l-r"], ref["l-r"])
    for source in ("raw", "layer:counts"):
        other, other_ref = select_top25(data, DB, scenario=scenario, expression_source=source)
        assert other.loc[0, "sender_celltype"] == "B"
        pd.testing.assert_frame_equal(other_ref, expected)


def test_section_coordinate_sources_and_rescale_override():
    data = _section()
    np.testing.assert_array_equal(spatial_coordinates(data, "ctx"), data.obs[["x", "y"]])
    np.testing.assert_array_equal(spatial_coordinates(data, "e9.5"), data.obsm["spatial"])
    del data.obsm["spatial"]
    np.testing.assert_array_equal(
        spatial_coordinates(data, "5xfad"),
        data.obs[["imagerow", "imagecol"]],
    )
    data.obsm["spatial"] = data.obs[["x", "y"]].to_numpy()
    data.X = sparse.csr_matrix(np.c_[np.arange(100), np.ones(100), np.ones(100)])
    a, ref_a = select_top25(data, DB, scenario="E9.5")
    b, ref_b = select_top25(data, DB, scenario="E9.5", rescale_panel_ligand=False)
    assert a.score.iloc[0] > b.score.iloc[0]
    pd.testing.assert_frame_equal(ref_a, ref_b)


def test_filter_boundaries_and_same_type_fallback():
    labels = pd.Series(["2"] * 49 + ["1"] * 100 + ["3"] * 100 + ["4"] * 100)
    # Too few cells, exactly 5% positive with mean 0.1, too rare, too weak.
    values = np.r_[
        np.ones(49) * 10,
        np.ones(5) * 2,
        np.zeros(95),
        np.ones(4) * 10,
        np.zeros(96),
        np.ones(100) * 0.09,
    ]
    panel = _annotate_panel(DB, labels, lambda _: values)
    assert panel.loc[0, "sender_celltype"] == panel.loc[0, "receiver_celltype"] == "C1"


def test_no_backfill_after_ranking():
    data = _section()
    data.X = np.c_[np.ones(100), np.ones(100), np.r_[10, np.zeros(99)]]
    db = pd.DataFrame(
        {"ligand": ["other", "L", "R"], "receptor": ["R", "R", "L"], "n_sources": [1000, 3, 1]}
    )
    top, ref = select_top25(data, db, scenario="tha", top_n=2, k=0)
    assert top.lr.tolist() == list(ref.columns) == ["l-r"]
    with pytest.raises(ValueError, match="No pair passed"):
        select_top25(data, db, scenario="tha", top_n=1, k=0)


def test_reject_missing_source_and_annotation():
    data = _section()
    with pytest.raises(ValueError, match="expression source"):
        select_top25(data, DB, scenario="tha", expression_source="layer:missing")
    with pytest.raises(ValueError, match="annotation"):
        select_top25(data, DB, scenario="tha", cell_type_col="missing")
    data.X.data[0] = -1
    with pytest.raises(ValueError, match="nonnegative"):
        select_top25(data, DB, scenario="tha")


def test_pathway_identifiers_and_order(tmp_path):
    path = tmp_path / "activity.csv"
    path.write_text("cell,P1\n002,4\n001,3\n")
    frame = _read_activity(path, ["001", "002"])
    assert frame.P1.to_dict() == {"001": 3.0, "002": 4.0}
    with pytest.raises(ValueError, match="identifiers"):
        _read_activity(path, ["001", "003"])
    path.write_text("cell,P1\n001,3\n001,4\n")
    with pytest.raises(ValueError, match="identifiers"):
        _read_activity(path, ["001", "002"])
    path.write_text("cell,P1,P1\n001,3,4\n")
    with pytest.raises(ValueError, match="names"):
        _read_activity(path, ["001"])


@pytest.mark.parametrize("state", ["counts", "log1p"])
def test_gsva_input_state_is_explicit(monkeypatch, state):
    data = _section()
    data.X = np.ones(data.shape) * (1 if state == "counts" else 51)
    data.layers["log1p"] = data.X.copy()
    calls = []

    def fake_gsva(mat, use_raw, **kwargs):
        assert not use_raw
        mat.obsm["gsva_estimate"] = pd.DataFrame({"path": np.arange(100)}, index=mat.obs_names)

    pp = SimpleNamespace(
        normalize_total=lambda _, target_sum: calls.append(target_sum),
        log1p=lambda _: calls.append("log1p"),
    )
    monkeypatch.setitem(sys.modules, "scanpy", SimpleNamespace(pp=pp))
    monkeypatch.setitem(sys.modules, "decoupler", SimpleNamespace(run_gsva=fake_gsva))
    net = pd.DataFrame({"source": ["path"], "target": ["L"]})
    result = compute_pathway_activity(data, net, input_state=state)
    assert calls == ([1e4, "log1p"] if state == "counts" else [])
    assert result.columns.tolist() == ["path"]
    assert "gsva_estimate" not in data.obsm


def test_mouse_gmt_matches_expression_case(tmp_path, monkeypatch):
    monkeypatch.delenv("SPACCBENCH_DATA_DIR", raising=False)
    kegg = load_gmt(resolve_data_file("kegg_mouse.gmt"))
    assert {"Spp1", "Cd44"}.issubset(set(kegg.target))
    assert not kegg.duplicated().any()
    custom = tmp_path / "genes.gmt"
    custom.write_text("P\tname\tCD44,1\tCd44\tSPP1\n")
    assert load_gmt(custom, species="mouse").target.tolist() == ["Cd44", "Spp1"]
    assert load_gmt(custom, species="human").target.tolist() == ["CD44", "SPP1"]
    assert load_gmt(custom).target.tolist() == ["CD44", "Cd44", "SPP1"]


def test_partial_bundle_and_stale_pathway_guard(tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    data = _section()
    data.write_h5ad(tmp_path / "source.h5ad")
    DB.to_csv(tmp_path / "lr.csv", index=False)
    args = [
        "build_scenario",
        "--scenario",
        "THA",
        "--adata",
        str(tmp_path / "source.h5ad"),
        "--lr-db",
        str(tmp_path / "lr.csv"),
        "--output-dir",
        str(tmp_path),
    ]
    monkeypatch.setattr(sys, "argv", [*args, "--skip-pw-act"])
    monkeypatch.setenv("SPACCBENCH_DATA_DIR", str(tmp_path))
    main()
    scn = load_scenario("tha", with_pathways=False)
    assert scn.pw_act.empty and scn.top25_lr == ["l-r"]
    scn.gt_signal.to_parquet(tmp_path / "liana_tha_scores.parquet")
    assert evaluate("LIANA", "tha", dimensions=["d1"])["d1"]["fraction"] == 1
    with pytest.raises(ValueError, match="D4 needs"):
        evaluate("LIANA", scn)
    activity = pd.DataFrame({"path": np.arange(100.0)}, index=data.obs_names)
    activity.iloc[::-1].to_csv(tmp_path / "pw.csv")
    monkeypatch.setattr(sys, "argv", [*args, "--pw-activity", str(tmp_path / "pw.csv")])
    main()
    pd.testing.assert_frame_equal(load_scenario("tha").pw_act, activity, check_names=False)
    monkeypatch.setattr(sys, "argv", [*args, "--skip-pw-act"])
    with pytest.raises(ValueError, match="stale"):
        main()
