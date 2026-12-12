import numpy as np
import scanpy as sc


def create_immune_dictionary():
    """
    Creates a dictionary containing marker genes for different immune cell types.

    Returns:
        Dictionary where keys are immune cell types and values 
        are lists of their associated marker genes.
    
    This gives us a reference list of genes that can help identify 
    different immune cell populations in the lymph node tissue

    Written by: Vilasini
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
    Standardize finite scores while preserving missing values.

    Written by: Yufei
    """
    # Leave missing scores missing, and use only finite spots for the z-score.
    standardized = np.full(scores.shape, np.nan, dtype=float)
    valid = np.isfinite(scores)

    if valid.any():
        mean = scores[valid].mean()
        standard_deviation = scores[valid].std()
        # Identical scores have no spread, so give those spots a zero z-score.
        if standard_deviation == 0:
            standardized[valid] = 0.0
        else:
            standardized[valid] = (scores[valid] - mean) / standard_deviation

    return standardized


def _score_marker_outliers(expression, threshold=3.5):
    """
    Flag at most one extreme marker value per spot, conservatively.
    
    Written by: Shaun
    """
    # Build a spot-by-marker mask; a True entry marks a value to exclude in strict mode.
    outlier_mask = np.zeros(expression.shape, dtype=bool)

    for spot_index, marker_values in enumerate(expression):
        finite_mask = np.isfinite(marker_values)
        values = marker_values[finite_mask]
        # A small marker panel does not provide enough evidence for this check.
        if len(values) < 4:
            continue

        # Compare each marker with this spot's median using a robust spread estimate.
        center = np.median(values)
        deviations = np.abs(values - center)
        scale = 1.4826 * np.median(deviations)
        # Try the interquartile range when the median deviation has no spread.
        if scale == 0:
            first_quartile, third_quartile = np.percentile(values, [25, 75])
            scale = (third_quartile - first_quartile) / 1.349
        if scale <= 0:
            # If most markers are identical, MAD and IQR can both be zero.
            # Only call an outlier when one deviation clearly dominates the rest.
            ordered_deviations = np.sort(deviations)
            largest = ordered_deviations[-1]
            second_largest = ordered_deviations[-2]
            if largest > 0 and largest > threshold * second_largest:
                candidate_index = int(np.argmax(deviations))
                original_index = np.flatnonzero(finite_mask)[candidate_index]
                outlier_mask[spot_index, original_index] = True
            continue

        # Flag only the most extreme marker, if it clears the threshold.
        robust_scores = deviations / scale
        candidate_index = int(np.argmax(robust_scores))
        if robust_scores[candidate_index] > threshold:
            original_index = np.flatnonzero(finite_mask)[candidate_index]
            outlier_mask[spot_index, original_index] = True

    return outlier_mask


def _marker_confidence(expression):
    """
    Score how sensitive each spot's marker mean is to one marker.
    
    Written by: Shaun
    """
    # First get each spot's mean from its finite marker values.
    confidence = np.zeros(expression.shape[0], dtype=float)
    row_means = np.full(expression.shape[0], np.nan, dtype=float)
    for spot_index, marker_values in enumerate(expression):
        values = marker_values[np.isfinite(marker_values)]
        if len(values):
            row_means[spot_index] = float(np.mean(values))

    valid_scores = row_means[np.isfinite(row_means)]
    if len(valid_scores) == 0:
        return confidence
    # Use the spread across spots to put marker sensitivity on a common scale.
    center = np.median(valid_scores)
    scale = 1.4826 * np.median(np.abs(valid_scores - center))
    if scale <= 0:
        scale = float(np.std(valid_scores))
    if scale <= 0:
        scale = 1.0

    # See how much each spot's mean can move when one marker is left out.
    for spot_index, marker_values in enumerate(expression):
        values = marker_values[np.isfinite(marker_values)]
        if len(values) == 0:
            continue
        full_score = float(np.mean(values))
        if len(values) == 1:
            sensitivity = abs(full_score)
        else:
            leave_one_out = (values.sum() - values) / (len(values) - 1)
            sensitivity = float(np.max(np.abs(leave_one_out - full_score)))
        # A more sensitive mean gets lower confidence during neighbor averaging.
        confidence[spot_index] = 1.0 / (1.0 + sensitivity / scale)

    return confidence


def calculate_immune_signature_scores(
    normalized_data,
    immune_dictionary,
    standardize=False,
    min_marker_coverage=0.5,
    outlier_mode="lenient",
):
    """
    Calculate marker signature scores and detection fractions for each spot.

    Parameters:
        normalized_data: Normalized AnnData object.
        immune_dictionary: Dictionary containing marker genes grouped by immune cell type.
        standardize: Add standardized score columns when True.
        min_marker_coverage: Minimum fraction of requested markers required for a score.
        outlier_mode: "strict" excludes flagged marker values; "lenient" keeps them
            and records marker confidence for neighborhood scoring.

    Returns:
        AnnData object with signature scores and detection fractions in .obs.
        Marker coverage and the markers used are stored in .uns.

    Written by: Vilasini
    """

    if not isinstance(normalized_data, sc.AnnData):
        raise TypeError("Input must be an AnnData object.")
    if not isinstance(min_marker_coverage, (int, float)) or not np.isfinite(min_marker_coverage):
        raise ValueError("min_marker_coverage must be a number between 0 and 1")
    if not 0 <= min_marker_coverage <= 1:
        raise ValueError("min_marker_coverage must be between 0 and 1")
    if not isinstance(standardize, bool):
        raise TypeError("standardize must be True or False")
    if outlier_mode not in {"strict", "lenient"}:
        raise ValueError("outlier_mode must be 'strict' or 'lenient'")

    # Work on a copy and collect a summary for each requested immune signature.
    scored_data = normalized_data.copy()
    signature_metadata = {}
    marker_outlier_metadata = {}

    for cell_type, genes in immune_dictionary.items():
        if not genes:
            raise ValueError(f"{cell_type} has no marker genes.")

        # Apply the same checks to custom signatures as to the built-in ones.
        if isinstance(genes, str) or any(not isinstance(gene, str) or not gene.strip() for gene in genes):
            raise TypeError("Each signature must contain a list of nonempty gene names")
        if len(genes) != len(set(genes)):
            raise ValueError(f"Duplicate marker genes found in {cell_type}.")

        # Keep only marker genes present in the dataset.
        present_genes = [gene for gene in genes if gene in scored_data.var_names]
        missing_genes = [gene for gene in genes if gene not in scored_data.var_names]
        coverage = len(present_genes) / len(genes)
        has_sufficient_coverage = bool(present_genes) and coverage >= min_marker_coverage

        # Start with missing scores; the coverage check below decides which can be filled.
        score_column = f"{cell_type}_score"
        detection_column = f"{cell_type}_detection_fraction"
        confidence_column = f"{cell_type}_marker_confidence"
        scores = np.full(scored_data.n_obs, np.nan, dtype=float)
        raw_scores = scores.copy()
        detection_fraction = np.full(scored_data.n_obs, np.nan, dtype=float)
        marker_outlier_mask = np.zeros(
            (scored_data.n_obs, len(present_genes)), dtype=bool
        )
        marker_confidence = np.zeros(scored_data.n_obs, dtype=float)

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
                # Keep the original mean alongside the selected outlier treatment.
                raw_scores = expression.mean(axis=1)
                marker_outlier_mask = _score_marker_outliers(expression)
                if outlier_mode == "strict":
                    scoring_expression = expression.copy()
                    scoring_expression[marker_outlier_mask] = np.nan
                    valid_counts = np.isfinite(scoring_expression).sum(axis=1)
                    valid_sums = np.nansum(scoring_expression, axis=1)
                    has_markers = valid_counts > 0
                    scores[has_markers] = (
                        valid_sums[has_markers] / valid_counts[has_markers]
                    )
                else:
                    scores = expression.mean(axis=1)
                marker_confidence = _marker_confidence(expression)

        # Preserve the unfiltered mean even when strict mode removes a marker.
        scored_data.obs[f"{cell_type}_raw_score"] = raw_scores
        scored_data.obs[score_column] = scores
        scored_data.obs[detection_column] = detection_fraction
        scored_data.obs[confidence_column] = marker_confidence

        if standardize:
            scored_data.obs[f"{cell_type}_standardized_score"] = _standardize_scores(scores)

        # Record what went into the score and which markers were flagged by spot.
        signature_metadata[cell_type] = {
            "requested_markers": list(genes),
            "present_markers": present_genes,
            "missing_markers": missing_genes,
            "coverage": float(coverage),
            "minimum_coverage": float(min_marker_coverage),
            "status": "scored" if has_sufficient_coverage else "insufficient_marker_coverage",
            "marker_outlier_count": int(marker_outlier_mask.sum()),
            "outlier_mode": outlier_mode,
        }
        marker_outlier_metadata[cell_type] = {
            str(scored_data.obs_names[spot_index]): [
                present_genes[marker_index]
                for marker_index in np.flatnonzero(marker_outlier_mask[spot_index])
            ]
            for spot_index in range(scored_data.n_obs)
            if marker_outlier_mask[spot_index].any()
        }

    # Store the per-signature details with the scored data for later inspection.
    scored_data.uns["immune_signature_scores"] = {
        "standardized": standardize,
        "standardization": "per-signature z-score across spots" if standardize else None,
        "signatures": signature_metadata,
        "marker_outliers": marker_outlier_metadata,
    }

    return scored_data
