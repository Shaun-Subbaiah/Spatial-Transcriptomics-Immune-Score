import numpy as np
import scanpy as sc


def create_immune_dictionary():
    """
    Written by Vilasini Gopal

    Creates a dictionary containing marker genes for different immune cell types.

    Returns:
        Dictionary where keys are immune cell types and values 
        are lists of their associated marker genes.
    
    This gives us a reference list of genes that can help identify 
    different immune cell populations in the lymph node tissue
    """

    immune_dictionary = {
        "T_cells": ["CD3D", "CD3E", "CD3G", "CD4", "CD8A", "CD8B"],
        "B_cells": ["MS4A1", "CD79A", "CD79B", "CD19"],
        "Macrophages": ["CD68", "CD163", "LYZ", "CSF1R"],
        "Dendritic_cells": ["FCER1A", "CD1C", "CLEC10A"],
        "NK_cells": ["NKG7", "GNLY", "KLRD1", "PRF1"],
        "Neutrophils": ["FCGR3B", "CSF3R", "S100A8", "S100A9"],
        "Plasma_cells": ["SDC1", "MZB1", "JCHAIN", "XBP1"]
    }

    # checks that every immune cell type has marker genes
    for cell_type, genes in immune_dictionary.items():
        if not genes:
            raise ValueError(f"{cell_type} has no marker genes.")

    # checks for duplicate genes within each cell type
    for cell_type, genes in immune_dictionary.items():
        if len(genes) != len(set(genes)):
            raise ValueError(f"Duplicate marker genes found in {cell_type}.")

    # checks that all gene names are valid strings
    for cell_type, genes in immune_dictionary.items():
        if not all(isinstance(gene, str) and gene.strip() for gene in genes):
            raise TypeError(f"Invalid gene name found in {cell_type}.")
        
    return immune_dictionary


def _standardize_scores(scores):
    """
    Written by Vilasini Gopal

    Standardize finite scores while preserving missing values.
    """
    standardized = np.full(scores.shape, np.nan, dtype=float)
    valid = np.isfinite(scores)

    if valid.any():
        mean = scores[valid].mean()
        standard_deviation = scores[valid].std()
        if standard_deviation == 0:
            standardized[valid] = 0.0
        else:
            standardized[valid] = (scores[valid] - mean) / standard_deviation

    return standardized


def calculate_immune_signature_scores(
    normalized_data,
    immune_dictionary,
    standardize=False,
    min_marker_coverage=0.5,
):
    """
    Written by Vilasini Gopal
    
    Calculate marker signature scores and detection fractions for each spot.

    Parameters:
        normalized_data: Normalized AnnData object.
        immune_dictionary: Dictionary containing marker genes grouped by immune cell type.
        standardize: Add standardized score columns when True.
        min_marker_coverage: Minimum fraction of requested markers required for a score.

    Returns:
        AnnData object with signature scores and detection fractions in .obs.
        Marker coverage and the markers used are stored in .uns.
    """

    if not isinstance(normalized_data, sc.AnnData):
        raise TypeError("Input must be an AnnData object.")
    if not isinstance(min_marker_coverage, (int, float)) or not np.isfinite(min_marker_coverage):
        raise ValueError("min_marker_coverage must be a number between 0 and 1")
    if not 0 <= min_marker_coverage <= 1:
        raise ValueError("min_marker_coverage must be between 0 and 1")
    if not isinstance(standardize, bool):
        raise TypeError("standardize must be True or False")

    scored_data = normalized_data.copy()
    signature_metadata = {}

    for cell_type, genes in immune_dictionary.items():
        if not genes:
            raise ValueError(f"{cell_type} has no marker genes.")

        # Keep only marker genes present in the dataset.
        present_genes = [gene for gene in genes if gene in scored_data.var_names]
        missing_genes = [gene for gene in genes if gene not in scored_data.var_names]
        coverage = len(present_genes) / len(genes)
        has_sufficient_coverage = bool(present_genes) and coverage >= min_marker_coverage

        score_column = f"{cell_type}_score"
        detection_column = f"{cell_type}_detection_fraction"
        scores = np.full(scored_data.n_obs, np.nan, dtype=float)
        detection_fraction = np.full(scored_data.n_obs, np.nan, dtype=float)

        if present_genes:
            # Convert sparse expression to a regular array for simple row calculations.
            expression = scored_data[:, present_genes].X
            if hasattr(expression, "toarray"):
                expression = expression.toarray()
            expression = np.asarray(expression, dtype=float)

            # Detection is calculated for every available marker, per spot.
            detection_fraction = (expression > 0).mean(axis=1)

            # Only report a score when enough requested markers are available.
            if has_sufficient_coverage:
                scores = expression.mean(axis=1)

        scored_data.obs[score_column] = scores
        scored_data.obs[detection_column] = detection_fraction

        if standardize:
            scored_data.obs[f"{cell_type}_standardized_score"] = _standardize_scores(scores)

        signature_metadata[cell_type] = {
            "requested_markers": list(genes),
            "present_markers": present_genes,
            "missing_markers": missing_genes,
            "coverage": float(coverage),
            "minimum_coverage": float(min_marker_coverage),
            "status": "scored" if has_sufficient_coverage else "insufficient_marker_coverage",
        }

    scored_data.uns["immune_signature_scores"] = {
        "standardized": standardize,
        "standardization": "per-signature z-score across spots" if standardize else None,
        "signatures": signature_metadata,
    }

    return scored_data
