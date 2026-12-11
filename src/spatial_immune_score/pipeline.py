from .preprocessing import run_analysis
from .scoring import (
    create_immune_dictionary,
    calculate_immune_signature_scores,
)
from .spatial import (
    find_neighbors,
    calculate_neighbor_scores,
    calculate_spot_scores,
)


def run_pipeline(
    source,
    radius,
    min_counts=5000,
    max_counts=35000,
    min_cells=10,
    target_sum=1e4,
    neighbor_weight=0.5,
    standardize=False,
    min_marker_coverage=0.5,
):
    """
    Written By Vilasini Gopal
    note: I wrote most of run_pipeline() myself. AI was used to suggest improvements to its structure and code clarity
    Run the complete spatial immune scoring pipeline.

    Inputs:
        source: Visium directory path, or "test" for bundled sample data.
        radius: Maximum spatial distance for neighboring spots.
        min_counts: Minimum counts required per spot.
        max_counts: Maximum counts allowed per spot.
        min_cells: Minimum number of spots expressing a gene.
        target_sum: Target total counts for normalization.
        neighbor_weight: Weight assigned to the neighbor score.
        standardize: Whether to calculate standardized signature scores.
        min_marker_coverage: Minimum marker coverage required for scoring.

    Returns:
        AnnData object containing signature, neighbor, and combined scores.
    """

    # 1. Load and preprocess the Visium data.
    adata = run_analysis(
        source=source,
        min_counts=min_counts,
        max_counts=max_counts,
        min_cells=min_cells,
        target_sum=target_sum,
        show_plots=False,
    )

    # 2. Create the immune marker dictionary.
    immune_dictionary = create_immune_dictionary()

    # 3. Calculate the original immune signature scores.
    adata = calculate_immune_signature_scores(
        adata,
        immune_dictionary,
        standardize=standardize,
        min_marker_coverage=min_marker_coverage,
    )

    # 4. Calculate spatial neighbors for each spot.
    neighbors = find_neighbors(
        adata,
        radius=radius,
        include_self=False,
    )

    # Save the neighbor mapping in the AnnData object.
    adata.uns["spatial_neighbors"] = neighbors

    # 5. Calculate neighbor and combined scores for each signature.
    for cell_type in immune_dictionary:

        immune_score_key = f"{cell_type}_score"
        neighbor_score_key = f"{cell_type}_neighbor_score"
        combined_score_key = f"{cell_type}_combined_score"

        # Average the original scores of neighboring spots.
        neighbor_scores = calculate_neighbor_scores(
            adata,
            neighbors,
            immune_score_key=immune_score_key,
        )

        adata.obs[neighbor_score_key] = neighbor_scores

        # Combine each spot's score with its neighbor score.
        adata = calculate_spot_scores(
            adata,
            immune_score_key=immune_score_key,
            neighbor_score_key=neighbor_score_key,
            neighbor_weight=neighbor_weight,
            output_key=combined_score_key,
        )

    # 6. Return the finalized AnnData object.
    return adata