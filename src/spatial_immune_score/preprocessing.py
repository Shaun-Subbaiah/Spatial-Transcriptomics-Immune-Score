import matplotlib.pyplot as plt
import scanpy as sc
from .data import load_data


def calculate_qc_metrics(adata):
    """Add mitochondrial labels and QC measurements to a copy of the data.

    Inputs:
    adata : anndata.AnnData

    Outputs:
    anndata.AnnData

    Written by: Yufei
    """
    # Keep the input intact while we add per-spot quality measurements.
    result = adata.copy()
    # Mark mitochondrial genes so Scanpy can report their share of each spot's counts.
    result.var["mt"] = result.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(result, qc_vars=["mt"], percent_top=None, inplace=True)
    return result


def plot_histograms(adata, bins=40, show=True):
    """Plot histograms for total counts and detected genes per spot.

    Inputs:
    adata : anndata.AnnData
    bins : int
    show : bool

    Outputs:
    matplotlib.figure.Figure

    Written by: Yufei
    """
    # Both measurements come from the QC step, so check for them before plotting.
    required = ("total_counts", "n_genes_by_counts")
    missing = [column for column in required if column not in adata.obs]
    if missing:
        raise KeyError(f"QC metrics are missing from adata.obs: {missing}")
    if bins <= 0:
        raise ValueError("bins must be a positive integer")

    # Put count depth and detected genes side by side to spot unusual spots.
    figure, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].hist(adata.obs["total_counts"].dropna(), bins=bins)
    axes[0].set(xlabel="Total Counts", ylabel="Number of Spots", title="Total Counts per Spot")
    axes[1].hist(adata.obs["n_genes_by_counts"].dropna(), bins=bins)
    axes[1].set(xlabel="Number of Genes", ylabel="Number of Spots", title="Detected Genes per Spot")
    figure.tight_layout()
    # Let callers save or inspect the figure without opening a window.
    if show:
        plt.show()
    return figure


def filter_data(adata, min_counts=5000, max_counts=35000, min_cells=10):
    """
    Filter low-quality spatial spots and genes using thresholds you rpovide.
    
    Inputs:
    adata : anndata.AnnData
    min_counts : int | None
    max_counts : int | None
    min_cells : int | None

    Outputs:
    anndata.AnnData

    Written by: Vilasini
    """

    # Validate filtering thresholds
    for name, value in {
        "min_counts": min_counts,
        "max_counts": max_counts,
        "min_cells": min_cells
    }.items():
        if value is not None and value < 0:
            raise ValueError(f"{name} cannot be negative")

    if (min_counts is not None and max_counts is not None and min_counts >= max_counts):
        raise ValueError("min_counts must be smaller than max_counts")

    if min_cells is not None and min_cells < 1:
        raise ValueError("min_cells must be at least 1")

    # Work on a copy to preserve the original dataset
    filtered_data = adata.copy()

    # Calculate QC metrics only when needed
    required_metrics = {
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt"
    }

    if not required_metrics.issubset(filtered_data.obs.columns):
        filtered_data.var["mt"] = (filtered_data.var_names.str.startswith("MT-"))

        sc.pp.calculate_qc_metrics(filtered_data, qc_vars=["mt"], percent_top=None, inplace=True)

    # Filter spatial spots
    if min_counts is not None:
        sc.pp.filter_cells(filtered_data, min_counts=min_counts)

    if max_counts is not None:
        sc.pp.filter_cells(filtered_data, max_counts=max_counts)

    # Filter genes
    if min_cells is not None:
        sc.pp.filter_genes(filtered_data, min_cells=min_cells)

    return filtered_data


def normalize_data(adata, target_sum=1e4):
    """
    Normalize and log-transform a copy while keeping the original counts.

    Inputs:
    adata : anndata.AnnData
    target_sum : float | None

    Outputs:
    anndata.AnnData

    Written by: Vilasini
    """
    # Reject an unusable target before changing the expression matrix.
    if target_sum is not None and target_sum <= 0:
        raise ValueError("target_sum must be positive or None")
    result = adata.copy()
    # Save raw counts, then scale each spot and log-transform for scoring.
    result.layers["counts"] = result.X.copy()
    sc.pp.normalize_total(result, target_sum=target_sum)
    sc.pp.log1p(result)
    return result


def run_analysis(
    source,
    min_counts=5000,
    max_counts=35000,
    min_cells=10,
    target_sum=1e4,
    show_plots=True,
):
    """Load, check, filter, and normalize the data in one go.

    Inputs:
    source : str | pathlib.Path
    min_counts : int | None
    max_counts : int | None
    min_cells : int | None
    target_sum : float | None
    show_plots : bool

    Outputs:
    anndata.AnnData

    Written by: Yufei
    """
    # Load the sample and measure its quality before removing any spots or genes.
    adata = calculate_qc_metrics(load_data(source))
    if show_plots:
        plot_histograms(adata)
    # Apply the QC thresholds, with optional plots on either side of filtering.
    filtered = filter_data(adata, min_counts, max_counts, min_cells)
    if show_plots:
        plot_histograms(filtered)
    # Return normalized expression with the original counts kept in a layer.
    normalized = normalize_data(filtered, target_sum=target_sum)
    return normalized


def preprocess_data():
    """Run preprocessing on the bundled example, including QC plots.
    
    Written by: Yufei
    """
    return run_analysis("test", show_plots=True)
