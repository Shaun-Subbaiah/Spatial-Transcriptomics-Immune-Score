import numpy as np
import pytest
from anndata import AnnData

from spatial_immune_score.scoring import calculate_immune_signature_scores
from spatial_immune_score.spatial import calculate_neighbor_scores


def test_distance_and_marker_confidence_weights_combine():
    adata = AnnData(X=np.zeros((3, 1)))
    adata.obs_names = ["A", "B", "C"]
    adata.obs["score"] = [0.0, 10.0, 0.0]
    adata.obs["confidence"] = [1.0, 0.2, 1.0]
    result, _, _, _ = calculate_neighbor_scores(
        adata, {"A": ["B", "C"]}, "score", return_diagnostics=True,
        marker_confidence_key="confidence",
        neighbor_distances={"A": {"B": 0.5, "C": 0.5}}, radius=1.0,
    )
    # Equal distances cancel; the remaining relative weights are 0.2 and 1.
    assert result.loc["A"] == pytest.approx(10.0 / 6.0)
    assert np.isnan(result.loc["B"])


def test_boundary_fallback_preserves_strict_exclusion():
    adata = AnnData(X=np.zeros((5, 1)))
    adata.obs_names = list("ABCDE")
    adata.obs["score"] = [0.0, 1.0, 1.0, 1.0, 100.0]
    result, _, _, decisions = calculate_neighbor_scores(
        adata, {"A": ["B", "C", "D", "E"]}, "score", return_diagnostics=True,
        outlier_mode="strict",
        neighbor_distances={"A": {"B": 1.0, "C": 1.0, "D": 1.0, "E": 1.0}},
        radius=1.0,
    )
    assert decisions["A"]["E"]["action"] == "exclude"
    assert result.loc["A"] == 1.0


def test_strict_mode_excludes_a_single_extreme_marker():
    adata = AnnData(
        X=np.array([[0.0, 0.0, 0.0, 10.0], [1.0, 1.0, 1.0, 1.0]]),
        var={"gene_symbols": ["A", "B", "C", "D"]},
    )
    adata.var_names = ["A", "B", "C", "D"]

    lenient = calculate_immune_signature_scores(
        adata, {"Example": ["A", "B", "C", "D"]}, outlier_mode="lenient"
    )
    strict = calculate_immune_signature_scores(
        adata, {"Example": ["A", "B", "C", "D"]}, outlier_mode="strict"
    )

    assert lenient.obs.loc[adata.obs_names[0], "Example_score"] == 2.5
    assert strict.obs.loc[adata.obs_names[0], "Example_score"] == 0.0
    assert strict.uns["immune_signature_scores"]["marker_outliers"]["Example"]


def test_lenient_spatial_mode_downweights_an_isolated_extreme():
    adata = AnnData(X=np.zeros((7, 1)), obs={"score": [1, 1, 1, 1, 100, 1, 1]})
    adata.obs_names = list("ABCDEFG")
    neighbors = {
        "A": ["B", "C", "D", "E"],
        "B": ["A"],
        "C": ["A"],
        "D": ["A"],
        "E": ["A", "F", "G"],
        "F": ["E"],
        "G": ["E"],
    }

    neighbor_scores, flags, counts, decisions = calculate_neighbor_scores(
        adata, neighbors, "score", return_diagnostics=True, outlier_mode="lenient"
    )

    assert flags.loc["E"]
    assert counts.loc["A"] == 1
    assert decisions["A"]["E"]["support"] == "isolated"
    assert decisions["A"]["E"]["action"] == "downweight"
    assert neighbor_scores.loc["A"] < 25.75


def test_strict_mode_excludes_candidate_with_too_few_supporting_neighbors():
    adata = AnnData(X=np.zeros((5, 1)), obs={"score": [1, 1, 1, 100, 1]})
    adata.obs_names = list("ABCDE")
    neighbors = {
        "A": ["B", "C", "D", "E"],
        "B": ["A"],
        "C": ["A"],
        "D": ["A", "E"],
        "E": ["A", "D"],
    }

    neighbor_scores, flags, _, decisions = calculate_neighbor_scores(
        adata, neighbors, "score", return_diagnostics=True, outlier_mode="strict"
    )

    assert flags.loc["D"]
    assert decisions["A"]["D"]["support"] == "insufficient_neighbors"
    assert decisions["A"]["D"]["action"] == "exclude"
    assert neighbor_scores.loc["A"] == 1.0


def test_lenient_mode_keeps_candidate_when_support_is_insufficient():
    adata = AnnData(X=np.zeros((5, 1)), obs={"score": [1, 1, 1, 100, 1]})
    adata.obs_names = list("ABCDE")
    neighbors = {
        "A": ["B", "C", "D", "E"],
        "B": ["A"],
        "C": ["A"],
        "D": ["A", "E"],
        "E": ["A", "D"],
    }

    _, _, _, decisions = calculate_neighbor_scores(
        adata, neighbors, "score", return_diagnostics=True, outlier_mode="lenient"
    )

    assert decisions["A"]["D"]["support"] == "insufficient_neighbors"
    assert decisions["A"]["D"]["action"] == "keep_uncertain"


def test_outlier_aware_neighbor_score_uses_distance_weights():
    adata = AnnData(X=np.zeros((3, 1)), obs={"score": [0.0, 10.0, 0.0]})
    adata.obs_names = ["A", "B", "C"]
    neighbors = {"A": ["B", "C"], "B": ["A"], "C": ["A"]}
    distances = {
        "A": {"B": 0.5, "C": 0.9},
        "B": {"A": 0.5},
        "C": {"A": 0.9},
    }

    neighbor_scores, _, _, _ = calculate_neighbor_scores(
        adata,
        neighbors,
        "score", return_diagnostics=True,
        neighbor_distances=distances,
        radius=1.0,
    )

    close_weight = (1.0 - 0.5 ** 3) ** 3
    distant_weight = (1.0 - 0.9 ** 3) ** 3
    expected = (10.0 * close_weight) / (close_weight + distant_weight)
    assert neighbor_scores.loc["A"] == pytest.approx(expected)


@pytest.mark.parametrize("mode", ["strict", "lenient"])
def test_pipeline_matches_manual_public_calls(monkeypatch, mode):
    import importlib
    from spatial_immune_score.spatial import find_neighbors, calculate_spot_scores

    pipeline = importlib.import_module("spatial_immune_score.pipeline")
    adata = AnnData(X=np.array([
        [1., 1., 1., 1.], [2., 2., 2., 2.], [0., 0., 0., 10.],
        [1., 1., 1., 1.], [1., 1., 1., 1.],
    ]))
    adata.var_names = list("ABCD")
    adata.obsm["spatial"] = np.array([[0., 0.], [0.2, 0.], [0.5, 0.],
                                       [0.8, 0.], [1., 0.]])
    markers = {"Example": list("ABCD")}
    # Replace only data loading: both paths receive the same normalized input.
    monkeypatch.setattr(pipeline, "run_analysis", lambda **kwargs: adata.copy())
    monkeypatch.setattr(pipeline, "create_immune_dictionary", lambda: markers)
    automatic = pipeline.run_pipeline("test", radius=1.0, outlier_mode=mode)

    manual = calculate_immune_signature_scores(adata, markers, outlier_mode=mode)
    neighbors, distances = find_neighbors(manual, 1.0, return_distances=True)
    scores, flags, counts, diagnostics = calculate_neighbor_scores(
        manual, neighbors, "Example_score", neighbor_distances=distances,
        radius=1.0, outlier_mode=mode,
        marker_confidence_key="Example_marker_confidence", return_diagnostics=True,
    )
    manual.obs["Example_neighbor_score"] = scores
    manual = calculate_spot_scores(
        manual, "Example_score", neighbor_score_key="Example_neighbor_score",
        output_key="Example_combined_score",
    )
    for column in ["Example_score", "Example_neighbor_score", "Example_combined_score"]:
        np.testing.assert_allclose(automatic.obs[column], manual.obs[column], equal_nan=True)
    assert automatic.uns["outlier_diagnostics"]["signatures"]["Example"]["decisions_by_spot"] == diagnostics
