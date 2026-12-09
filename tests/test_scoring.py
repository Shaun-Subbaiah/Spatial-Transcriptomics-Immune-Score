import numpy as np
import pytest
from anndata import AnnData

from spatial_immune_score.preprocessing import normalize_data
from spatial_immune_score.plotting import summarize_results
from spatial_immune_score.scoring import calculate_immune_signature_scores
from spatial_immune_score.spatial import (
    calculate_neighbor_scores,
    calculate_spot_scores,
    find_neighbors,
)


@pytest.fixture
def small_adata():
    return AnnData(
        X=np.array(
            [
                [2.0, 0.0, 4.0],
                [0.0, 2.0, 2.0],
                [4.0, 4.0, 0.0],
            ]
        ),
        var={"gene_symbols": ["A", "B", "C"]},
        obs={"spot": ["spot_1", "spot_2", "spot_3"]},
    )


def test_signature_scores_track_coverage_and_leave_input_unchanged(small_adata):
    # Missing markers lower coverage, while detection uses the markers we do have.
    small_adata.var_names = ["A", "B", "C"]
    result = calculate_immune_signature_scores(
        small_adata,
        {"Example": ["A", "B", "Missing"]},
        standardize=True,
    )

    np.testing.assert_allclose(result.obs["Example_score"], [1.0, 1.0, 4.0])
    np.testing.assert_allclose(
        result.obs["Example_detection_fraction"], [0.5, 0.5, 1.0]
    )
    coverage = result.uns["immune_signature_scores"]["signatures"]["Example"]["coverage"]
    assert coverage == pytest.approx(2 / 3)
    assert "Example_score" not in small_adata.obs


def test_signature_with_too_few_markers_gets_no_score(small_adata):
    # Keep detection info, but don't pretend a mostly missing signature is a real score.
    small_adata.var_names = ["A", "B", "C"]
    result = calculate_immune_signature_scores(
        small_adata,
        {"Example": ["A", "Missing_1", "Missing_2"]},
    )

    assert result.obs["Example_score"].isna().all()
    np.testing.assert_allclose(
        result.obs["Example_detection_fraction"], [1.0, 0.0, 1.0]
    )


def test_find_neighbors_uses_radius_and_excludes_each_spot(small_adata):
    # A radius of one links the close pair and leaves the distant spot alone.
    small_adata.obsm["spatial"] = np.array([[0.0, 0.0], [1.0, 0.0], [4.0, 0.0]])
    small_adata.obs_names = ["A", "B", "C"]

    neighbors = find_neighbors(small_adata, radius=1.0)

    assert neighbors == {"A": ["B"], "B": ["A"], "C": []}


def test_neighbor_scores_and_combined_scores_use_neighbor_average():
    # Spots without neighbors keep their own score; nearby spots get the weighted blend.
    adata = AnnData(X=np.zeros((3, 1)), obs={"immune_score": [2.0, 4.0, 10.0]})
    adata.obs_names = ["A", "B", "C"]
    neighbors = {"A": ["B"], "B": ["A", "C"], "C": []}

    neighbor_scores = calculate_neighbor_scores(adata, neighbors, "immune_score")
    np.testing.assert_allclose(neighbor_scores.loc[["A", "B"]], [4.0, 6.0])
    assert np.isnan(neighbor_scores.loc["C"])

    adata.obs["neighbor_score"] = neighbor_scores
    result = calculate_spot_scores(adata, "immune_score", neighbor_weight=0.5)

    np.testing.assert_allclose(result.obs["combined_immune_score"], [3.0, 5.0, 10.0])
    assert "combined_immune_score" not in adata.obs


def test_normalize_data_preserves_counts_and_returns_a_copy():
    # The normalized matrix changes, while the original counts stay available.
    counts = np.array([[1.0, 3.0], [2.0, 2.0]])
    adata = AnnData(X=counts.copy())

    result = normalize_data(adata, target_sum=10.0)

    np.testing.assert_allclose(result.layers["counts"], counts)
    np.testing.assert_allclose(result.X, np.log1p([[2.5, 7.5], [5.0, 5.0]]))
    np.testing.assert_allclose(adata.X, counts)


def test_summary_handles_signatures_with_no_finite_scores():
    # An all-missing signature should still produce a summary instead of a plot error.
    adata = AnnData(
        X=np.zeros((2, 1)),
        obs={
            "Example_score": [np.nan, np.nan],
            "Example_combined_score": [np.nan, np.nan],
        },
    )

    statistics = summarize_results(adata, ["Example"], show=False, save=False)

    assert statistics.loc["count", "Example_score"] == 0
    assert statistics.loc["count", "Example_combined_score"] == 0
