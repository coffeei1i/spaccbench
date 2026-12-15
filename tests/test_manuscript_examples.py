"""Check the two Figure 2 summaries and the revised scoring conventions."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from spaccbench.core import build_knn_weights, composite_table, d2_fidelity, d3_spatial, morans_i
from tools.build_scenario import select_top25


@pytest.mark.parametrize("section, spider", [("THA", 0.640217), ("CTX", 0.670074)])
def test_figure2_composites(section, spider):
    path = Path(__file__).resolve().parents[1] / "examples" / "results"
    expected = pd.read_csv(path / f"{section}_method_scores.csv").set_index("display")
    columns = ["d1_fraction", "d2_pearson_r", "d3_morans_i", "d4_mean_auc"]
    raw = expected[[f"d{i}_raw" for i in range(1, 5)]].copy()
    raw.columns = columns
    result = composite_table(raw)
    for i, col in enumerate(columns, 1):
        np.testing.assert_allclose(result[f"s_{col}"], expected[f"d{i}_rank_score"], atol=1e-12)
    np.testing.assert_allclose(result.composite_geo, expected.composite_geo, atol=1e-12)
    assert result.composite_geo.nlargest(3).index.tolist() == ["LARIS", "stCase", "SPIDER"]
    assert result.loc["SPIDER", "composite_geo"] == pytest.approx(spider, abs=1e-6)


def test_panel_and_reference_have_separate_smoothers():
    coords = np.array([[0, 0], [1, 0], [3, 0]], dtype=float)
    counts = np.array([[0, 2], [4, 2], [2, 1]], dtype=float)
    data = SimpleNamespace(
        X=counts, var_names=["L", "R"], obs_names=["a", "b", "c"], n_obs=3,
        obsm={"spatial": coords}, obs=pd.DataFrame({"cell_type": ["A", "A", "B"]}),
    )
    db = pd.DataFrame({"ligand": ["L"], "receptor": ["R"], "n_sources": [2]})
    panel, ref = select_top25(data, db, k=2, skip_type_filter=True)
    # All three locations share one uniform mean. The two expressing rows
    # have the same ligand fraction, so the scaled ligand is [0, 1, 1].
    assert panel.score.iloc[0] == pytest.approx(4 / 3)
    dist = np.abs(coords[:, 0, None] - coords[:, 0])
    sigma = dist.sum(axis=1, keepdims=True) / 2
    weights = np.exp(-0.5 * (dist / sigma) ** 2)
    avg = weights @ np.array([0.0, 1.0, 0.5]) / weights.sum(axis=1)
    np.testing.assert_allclose(ref["l-r"], avg / max(avg) * [1.0, 1.0, 0.5])
    extra, other = select_top25(data, db, k=2, rescale_panel_ligand=True, skip_type_filter=True)
    assert extra.score.iloc[0] == pytest.approx(2.0)
    pd.testing.assert_frame_equal(ref, other)


def test_symmetric_graph_and_moran_normalisation():
    coords = np.array([[0, 0], [1, 0], [4, 0]], dtype=float)
    w = build_knn_weights(coords, k=1)
    np.testing.assert_array_equal(w.toarray(), [[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    x = np.array([1., 0., 1.])
    assert morans_i(x, w) == pytest.approx(-1.0)
    scores = pd.DataFrame({"l-r": x, "a-b": np.ones(3)})
    assert d2_fidelity(scores, scores, scores.columns)["n_lr"] == 1
    assert d3_spatial(scores, coords, scores.columns, W=w)["n_lr"] == 1
