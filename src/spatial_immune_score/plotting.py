import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

def plot_marker_genes(adata, genes=("CD3D", "MS4A1", "CD68"),
                      show=True, save=True):
    """
    This function creates spatial plots to show the expression of immune marker genes across the tissue.

    Args:
        adata: The data set with the normalized gene expression and spatial coordinates.
        genes: A list of marker genes we want to visualize.
        show: Whether to display the plots. Defaults to True.
        save: Whether to save the plots. Defaults to True.
    Returns:
        The axes containing the spatial gene expression plots if show is False.
    note: Aditi's function; used AI to generate code
    """
    genes = list(genes)

    # check that marker genes are provided
    if not genes:
        raise ValueError("At least one marker gene must be provided")

    # check that the marker genes exist in the data set
    missing = [gene for gene in genes if gene not in adata.var_names]
    if missing:
        raise KeyError(f"Marker genes not found in adata.var_names: {missing}")

    # get the x and y coordinates for each spot
    x = adata.obsm["spatial"][:, 0]
    y = adata.obsm["spatial"][:, 1]

    # create a subplot for each gene
    fig, axs = plt.subplots(1, len(genes),
                            figsize=(5 * len(genes), 5),
                            squeeze=False)

    # loop through each gene
    for i in range(len(genes)):
        gene = genes[i]

        # get expression values for the selected gene
        expression = adata[:, gene].X

        # convert sparse matrix to array if needed
        if hasattr(expression, "toarray"):
            expression = expression.toarray()

        expression = expression.flatten()

        # plot each spot and color it based on gene expression
        scatter = axs[0, i].scatter(x, y, c=expression, cmap="viridis")

        # add title and label axes
        axs[0, i].set_title(gene)
        axs[0, i].set_xlabel("X Coordinate")
        axs[0, i].set_ylabel("Y Coordinate")

        # flip the y-axis to match tissue orientation
        axs[0, i].invert_yaxis()

        # keep the x and y axes at the same scale
        axs[0, i].set_aspect("equal")

        # add a colorbar to show expression levels
        fig.colorbar(scatter, ax=axs[0, i])

    # adjust spacing between plots
    fig.tight_layout()

    # save the plots
    if save:
        output_dir = Path("results")
        output_dir.mkdir(exist_ok=True)
        fig.savefig(output_dir / "marker_genes.png",
                    dpi=300, bbox_inches="tight")

    # display all plots
    if show:
        plt.show()
        return None

    return list(axs[0])

def plot_immune_scores(adata, cell_types, show=True, save=True):
    """
    This function creates spatial plots of the immune scores for different immune cell types across the tissue.

    Args:
        adata: The data set with the immune scores and spatial coordinates.
        cell_types: A list of immune cell scores to visualize.
        show: Whether to display the plots. Defaults to True.
        save: Whether to save the plots. Defaults to True.
    Returns:
        A spatial plot of immune scores for each cell type.
    note: Aditi's function; used AI to generate code
    """
    # get the x and y coordinates for each spot
    x = adata.obsm["spatial"][:, 0]
    y = adata.obsm["spatial"][:, 1]

    # create a subplot for each immune cell type
    fig, axs = plt.subplots(1, len(cell_types),
                            figsize=(5 * len(cell_types), 5),
                            squeeze=False)

    # loop through each immune cell type
    for i in range(len(cell_types)):
        cell_type = cell_types[i]

        # get immune scores for each spot
        scores = adata.obs[cell_type + "_score"]

        # plot each spot and color it based on immune score
        scatter = axs[0, i].scatter(x, y, c=scores, cmap="viridis")

        # add title and label axes
        axs[0, i].set_title(cell_type)
        axs[0, i].set_xlabel("X Coordinate")
        axs[0, i].set_ylabel("Y Coordinate")

        # flip the y-axis to match tissue orientation
        axs[0, i].invert_yaxis()

        # keep the x and y axes at the same scale
        axs[0, i].set_aspect("equal")

        # add a colorbar to show immune scores
        fig.colorbar(scatter, ax=axs[0, i])

    # adjust spacing between plots
    fig.tight_layout()

    # save the plots
    if save:
        output_dir = Path("results")
        output_dir.mkdir(exist_ok=True)
        fig.savefig(output_dir / "immune_scores.png",
                    dpi=300, bbox_inches="tight")

    # display all plots
    if show:
        plt.show()
    else:
        plt.close(fig)

def compare_spatial_scores(adata, cell_types, show=True, save=True):
    """
    This function compares the original immune scores and the immune scores that take into account neighboring spots.

    Args:
        adata: The data set with the immune scores and spatial coordinates.
        cell_types: A list of immune cell types to visualize.
        show: Whether to display the plots. Defaults to True.
        save: Whether to save the plots. Defaults to True.
    Returns:
            Spatial plots comparing the original and combined immune scores for each cell type.
    note: Aditi's function; written by Aditi, but used previous plot_immune_scores() as basis
    """
    # get the x and y coordinates for each spot
    x = adata.obsm["spatial"][:, 0]
    y = adata.obsm["spatial"][:, 1]

    # create two subplots for each immune cell type
    fig, axs = plt.subplots(2, len(cell_types),
                            figsize=(5 * len(cell_types), 10),
                            squeeze=False)

    # loop through each immune cell type
    for i in range(len(cell_types)):
        cell_type = cell_types[i]

        # get the original and combined immune scores
        raw_key = cell_type + "_raw_score"
        original_key = raw_key if raw_key in adata.obs else cell_type + "_score"
        original = adata.obs[original_key]
        combined = adata.obs[cell_type + "_combined_score"]

        # get the minimum score for each type of immune score
        original_min = original.min()
        combined_min = combined.min()
        
        # get the overall minimum score
        min_score = min(original_min, combined_min)
        
        # get the maximum score for each type of immune score
        original_max = original.max()
        combined_max = combined.max()
        
        # get the overall maximum score
        max_score = max(original_max, combined_max)

        # plot the original immune scores
        scatter1 = axs[0, i].scatter(x, y, c=original,
                                    cmap="viridis",
                                    vmin=min_score,
                                    vmax=max_score)

        # plot the combined immune scores
        scatter2 = axs[1, i].scatter(x, y, c=combined,
                                    cmap="viridis",
                                    vmin=min_score,
                                    vmax=max_score)

        # add titles to both plots
        axs[0, i].set_title(cell_type + " Original Score")
        axs[1, i].set_title(cell_type + " Combined Score")

        # label axes for the original score plot
        axs[0, i].set_xlabel("X Coordinate")
        axs[0, i].set_ylabel("Y Coordinate")
        axs[0, i].invert_yaxis()
        axs[0, i].set_aspect("equal")

        # label axes for the combined score plot
        axs[1, i].set_xlabel("X Coordinate")
        axs[1, i].set_ylabel("Y Coordinate")
        axs[1, i].invert_yaxis()
        axs[1, i].set_aspect("equal")

        # add colorbars to show immune scores
        fig.colorbar(scatter1, ax=axs[0, i])
        fig.colorbar(scatter2, ax=axs[1, i])
    # adjust spacing between plots
    fig.tight_layout()

    # save the plots
    if save:
        output_dir = Path("results")
        output_dir.mkdir(exist_ok=True)
        fig.savefig(output_dir / "spatial_score_comparison.png",
                    dpi=300, bbox_inches="tight")

    # display all plots
    if show:
        plt.show()
    else:
        plt.close(fig)

def summarize_results(adata, cell_types, show=True, save=True):
    """
    This function calculates summary statistics and visualizes the distribution of the original and combined immune scores for each immune cell type.

    Args:
        adata: The data set with the original and combined immune scores.
        cell_types: A list of immune cell scores to visualize.
        show: Whether to display the plots. Defaults to True.
        save: Whether to save the plots and summary statistics. Defaults to True.
    Returns:
        The summary statistics for each immune cell type, and displays histograms and boxplots showing the distribution of the original and combined immune scores for each cell type.
    note: Aditi's function; written by Aditi
    """
    # create list of immune score col names
    cols = []

    # loop through each immune cell type
    for cell_type in cell_types:

        # get original and combined immune scores
        raw_key = cell_type + "_raw_score"
        original_col = raw_key if raw_key in adata.obs else cell_type + "_score"
        combined_col = cell_type + "_combined_score"

        cols.append(original_col)
        cols.append(combined_col)

    # get the immune score
    scores = adata.obs[cols]

    # calculate summary statistics
    # Use the same finite observations in statistics and plots.
    scores = scores.where(np.isfinite(scores))
    statistics = scores.describe()

    # create two histograms for each immune cell type
    fig, axs = plt.subplots(2, len(cell_types),
                            figsize=(5 * len(cell_types), 10),
                            squeeze=False)

    # loop through each immune cell tyope
    for i in range(len(cell_types)):
        cell_type = cell_types[i]

        # get original and combined immune scores
        raw_key = cell_type + "_raw_score"
        original_key = raw_key if raw_key in adata.obs else cell_type + "_score"
        original = adata.obs[original_key]
        combined = adata.obs[cell_type + "_combined_score"]

        # Ignore missing and non-finite values when choosing a shared range.
        original_values = original.to_numpy(dtype=float)
        combined_values = combined.to_numpy(dtype=float)
        original_values = original_values[np.isfinite(original_values)]
        combined_values = combined_values[np.isfinite(combined_values)]
        finite_values = np.concatenate((original_values, combined_values))

        if finite_values.size == 0:
            for ax in (axs[0, i], axs[1, i]):
                ax.text(0.5, 0.5, "No finite scores", ha="center", va="center")
                ax.set_yticks([])
        else:
            min_score = finite_values.min()
            max_score = finite_values.max()
            if min_score == max_score:
                min_score -= 0.5
                max_score += 0.5

            # Use the same score range for both histograms.
            axs[0, i].hist(original_values, bins=30, range=(min_score, max_score))
            axs[1, i].hist(combined_values, bins=30, range=(min_score, max_score))

        # add title and label axes for original scores
        axs[0, i].set_title(cell_type + " Original Score")
        axs[0, i].set_xlabel("Immune Score")
        axs[0, i].set_ylabel("Number of Spots")

        # add title and label axes for combined scores
        axs[1, i].set_title(cell_type + " Combined Score")
        axs[1, i].set_xlabel("Immune Score")
        axs[1, i].set_ylabel("Number of Spots")

    # adjust spacing between histograms
    fig.tight_layout()

    # save the histograms
    if save:
        output_dir = Path("results")
        output_dir.mkdir(exist_ok=True)
        fig.savefig(output_dir / "score_histograms.png",
                    dpi=300, bbox_inches="tight")

    # display the histograms
    if show:
        plt.show()
    else:
        plt.close(fig)

    # Plot only columns with finite values; seaborn cannot draw an all-missing boxplot.
    finite_scores = scores.where(np.isfinite(scores)).dropna(axis=1, how="all")
    fig2, ax = plt.subplots(figsize=(5 * len(cell_types), 5))
    if finite_scores.shape[1] > 0:
        sns.boxplot(data=finite_scores, ax=ax)
    else:
        ax.text(0.5, 0.5, "No finite scores", ha="center", va="center")
        ax.set_xticks([])

    # add title and label axes
    ax.set_title("Distribution of Original and Combined Immune Scores")
    ax.set_xlabel("Immune Score Type")
    ax.set_ylabel("Immune Score")

    # rotate labels so they do not overlap
    ax.tick_params(axis="x", labelrotation=45)
    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")

    # adjust spacing between plots
    fig2.tight_layout()

    # save the boxplot and summary statistics
    if save:
        fig2.savefig(output_dir / "score_boxplots.png",
                     dpi=300, bbox_inches="tight")

        statistics.to_csv(output_dir / "summary_statistics.csv")

    # display the boxplot
    if show:
        plt.show()
    else:
        plt.close(fig2)

    return statistics

def plot_immune_heatmap(adata, cell_types, show=True, save=True):
    """
    This function creates heatmaps comparing the original and
    combined immune scores across spatial spots.

    Args:
        adata: The data set with the original and combined immune scores.
        cell_types: A list of immune cell types to visualize.
        show: Whether to display the plots. Defaults to True.
        save: Whether to save the plots. Defaults to True.
    Returns:
        Heatmaps comparing the original and combinded immune scores for each spatial spot.

    note: Aditi's function; used AI to generate code
    """

    # create lists of immune score column names
    original_cols = []
    combined_cols = []

    # loop through each immune cell type
    for cell_type in cell_types:
        raw_key = cell_type + "_raw_score"
        original_key = raw_key if raw_key in adata.obs else cell_type + "_score"
        original_cols.append(original_key)
        combined_cols.append(cell_type + "_combined_score")

    # get the original and combined immune scores
    original = adata.obs[original_cols]
    combined = adata.obs[combined_cols]

    # get the overall minimum and maximum scores
    min_score = min(original.min().min(), combined.min().min())
    max_score = max(original.max().max(), combined.max().max())

    # create two subplots
    fig, axs = plt.subplots(1, 2, figsize=(16, 10))

    # create heatmap of original immune scores
    sns.heatmap(original,
                ax=axs[0],
                cmap="viridis",
                vmin=min_score,
                vmax=max_score,
                xticklabels=cell_types,
                yticklabels=False,
                cbar_kws={"label": "Immune Score"})

    # create heatmap of combined immune scores
    sns.heatmap(combined,
                ax=axs[1],
                cmap="viridis",
                vmin=min_score,
                vmax=max_score,
                xticklabels=cell_types,
                yticklabels=False,
                cbar_kws={"label": "Immune Score"})

    # add titles and label axes
    axs[0].set_title("Original Immune Scores")
    axs[1].set_title("Combined Immune Scores")

    for ax in axs:
        ax.set_xlabel("Immune Cell Types")
        ax.set_ylabel("Spatial Spots")
        ax.tick_params(axis="x", labelrotation=45)

    # adjust spacing between plots
    fig.tight_layout()

    # save the heatmaps
    if save:
        output_dir = Path("results")
        output_dir.mkdir(exist_ok=True)
        fig.savefig(output_dir / "immune_heatmaps.png",
                    dpi=300, bbox_inches="tight")

    # display the heatmaps
    if show:
        plt.show()
    else:
        plt.close(fig)
