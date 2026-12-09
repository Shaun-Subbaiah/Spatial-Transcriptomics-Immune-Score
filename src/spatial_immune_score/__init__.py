"""Spatial transcriptomics immune signature analysis package."""

from .data import DEFAULT_DATA_DIR, load_data
from .plotting import (
    compare_spatial_scores,
    plot_immune_heatmap,
    plot_immune_scores,
    plot_marker_genes,
    summarize_results,
)
from .pipeline import run_pipeline
from .preprocessing import (
    calculate_qc_metrics,
    filter_data,
    normalize_data,
    plot_histograms,
    preprocess_data,
    run_analysis,
)
from .scoring import calculate_immune_signature_scores, create_immune_dictionary
from .spatial import calculate_neighbor_scores, calculate_spot_scores, find_neighbors

__all__ = [
    "DEFAULT_DATA_DIR", "load_data",
    "calculate_qc_metrics", "filter_data", "normalize_data",
    "plot_histograms", "preprocess_data", "run_analysis",
    "calculate_immune_signature_scores", "create_immune_dictionary",
    "calculate_neighbor_scores", "calculate_spot_scores", "find_neighbors",
    "compare_spatial_scores", "plot_immune_heatmap", "plot_immune_scores",
    "plot_marker_genes", "run_pipeline", "summarize_results",
]
