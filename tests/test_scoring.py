import unittest

import numpy as np
from anndata import AnnData

from spatial_immune_score.scoring import calculate_immune_signature_scores
from spatial_immune_score.spatial import calculate_neighbor_scores, calculate_spot_scores


class TestImmuneSignatureScores(unittest.TestCase):
    def setUp(self):
        self.adata = AnnData(
            X=np.array([
                [2.0, 0.0, 4.0],
                [0.0, 2.0, 2.0],
                [4.0, 4.0, 0.0],
            ]),
            var={"gene_symbols": ["A", "B", "C"]},
            obs={"spot": ["spot_1", "spot_2", "spot_3"]},
        )
        self.adata.var_names = ["A", "B", "C"]

    def test_score_coverage_detection_and_standardization(self):
        result = calculate_immune_signature_scores(
            self.adata,
            {"Example": ["A", "B", "Missing"]},
            standardize=True,
        )

        np.testing.assert_allclose(result.obs["Example_score"], [1.0, 1.0, 4.0])
        np.testing.assert_allclose(
            result.obs["Example_detection_fraction"], [0.5, 0.5, 1.0]
        )
        np.testing.assert_allclose(
            result.obs["Example_standardized_score"],
            [-1 / np.sqrt(2), -1 / np.sqrt(2), np.sqrt(2)],
        )
        metadata = result.uns["immune_signature_scores"]["signatures"]["Example"]
        self.assertAlmostEqual(metadata["coverage"], 2 / 3)
        self.assertEqual(metadata["present_markers"], ["A", "B"])
        self.assertEqual(metadata["missing_markers"], ["Missing"])
        self.assertNotIn("Example_standardized_score", self.adata.obs)

    def test_low_coverage_keeps_detection_but_does_not_report_score(self):
        result = calculate_immune_signature_scores(
            self.adata,
            {"Example": ["A", "Missing_1", "Missing_2"]},
        )

        self.assertTrue(result.obs["Example_score"].isna().all())
        np.testing.assert_allclose(
            result.obs["Example_detection_fraction"], [1.0, 0.0, 1.0]
        )
        self.assertEqual(
            result.uns["immune_signature_scores"]["signatures"]["Example"]["status"],
            "insufficient_marker_coverage",
        )


class TestNeighborScoreMath(unittest.TestCase):
    def test_one_pass_neighbor_average_and_blend(self):
        adata = AnnData(
            X=np.zeros((3, 1)),
            obs={"immune_score": [2.0, 4.0, 10.0]},
        )
        adata.obs_names = ["A", "B", "C"]
        neighbors = {"A": ["B"], "B": ["A", "C"], "C": []}

        neighbor_scores = calculate_neighbor_scores(adata, neighbors, "immune_score")
        np.testing.assert_allclose(neighbor_scores.loc[["A", "B"]], [4.0, 6.0])
        self.assertTrue(np.isnan(neighbor_scores.loc["C"]))

        adata.obs["neighbor_score"] = neighbor_scores
        result = calculate_spot_scores(
            adata,
            immune_score_key="immune_score",
            neighbor_weight=0.5,
        )
        np.testing.assert_allclose(result.obs["combined_immune_score"], [3.0, 5.0, 10.0])


if __name__ == "__main__":
    unittest.main()
