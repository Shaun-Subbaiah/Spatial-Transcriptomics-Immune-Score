from numbers import Real
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def find_neighbors(
    adata,
    radius,
    spatial_key="spatial",
    include_self=False,
    return_distances=False,
):
    """
    Find the spots within a set distance of each spot.

    Inputs:
    adata : anndata.AnnData
    radius : int | float
    spatial_key : str
    include_self : bool

    Outputs:
    dict[str, list[str]]

    Written by: Shaun
    """
    # Check the radius, spot names, and coordinates before building the search tree.
    if not isinstance(radius, Real) or not np.isfinite(radius) or radius < 0:
        raise ValueError("radius must be a finite, non-negative number")
    if not isinstance(return_distances, bool):
        raise TypeError("return_distances must be True or False")
    if spatial_key not in adata.obsm:
        raise KeyError(f"Coordinates not found in adata.obsm[{spatial_key!r}]")
    if not adata.obs_names.is_unique:
        raise ValueError("adata.obs_names must be unique to identify spots")

    coordinates = np.asarray(adata.obsm[spatial_key], dtype=float)
    if (
        coordinates.ndim != 2
        or coordinates.shape[0] != adata.n_obs
        or coordinates.shape[1] < 2
    ):
        raise ValueError("Spatial coordinates must have shape (n_spots, >=2)")
    if not np.isfinite(coordinates).all():
        raise ValueError("Spatial coordinates must contain only finite values")
    if adata.n_obs == 0:
        if return_distances:
            return {}, {}
        return {}

    # The tree finds all spots in the radius without comparing every pair by hand.
    tree = cKDTree(coordinates)
    neighbor_indices_by_spot = tree.query_ball_point(coordinates, r=float(radius))
    spot_names = adata.obs_names
    neighbors = {}
    neighbor_distances = {}

    for spot_index, candidate_indices in enumerate(neighbor_indices_by_spot):
        # Save each distance so we can list neighbors from nearest to farthest.
        selected_neighbors = []
        for candidate_index in candidate_indices:
            if not include_self and candidate_index == spot_index:
                continue

            difference = coordinates[spot_index] - coordinates[candidate_index]
            distance = np.linalg.norm(difference)
            selected_neighbors.append((float(distance), candidate_index))

        # Sort by distance, then keep names and distances in matching maps.
        selected_neighbors.sort()

        neighbor_names = []
        spot_distances = {}
        for distance, candidate_index in selected_neighbors:
            neighbor_name = spot_names[candidate_index]
            neighbor_names.append(neighbor_name)
            spot_distances[neighbor_name] = distance

        neighbors[spot_names[spot_index]] = neighbor_names
        neighbor_distances[spot_names[spot_index]] = spot_distances

    if return_distances:
        return neighbors, neighbor_distances
    return neighbors


def _tricube_distance_weight(distance, radius):
    """
    Give closer neighbors more weight, tapering smoothly to zero at radius.
    
    Written by: Shaun
    """
    # Spots on or beyond the boundary contribute no distance weight.
    if radius <= 0 or distance >= radius:
        return 0.0
    # Scale the distance to the radius before applying the smooth taper.
    relative_distance = distance / radius
    return (1.0 - relative_distance ** 3) ** 3


def calculate_neighbor_scores(
    adata,
    neighbors,
    immune_score_key,
    neighbor_distances=None,
    radius=None,
    outlier_mode="lenient",
    marker_confidence_key=None,
    return_diagnostics=False,
):
    """
    Calculate neighbor scores using outlier, confidence, and distance weights.

    Inputs:
    adata : anndata.AnnData
    neighbors : dict[str, list[str]]
    immune_score_key : str
    neighbor_distances : dict[str, dict[str, float]] | None
        Distances returned by ``find_neighbors(return_distances=True)``.
    radius : int | float | None
        Radius used to build the neighbor map; required with distances.

    Outputs:
    pandas.Series, or (scores, flags, counts, diagnostics) when
    return_diagnostics=True. The input AnnData is not modified.

    outlier_mode controls strict exclusion or lenient downweighting.
    marker_confidence_key optionally names a confidence column for lenient mode.

    Written by: Shaun
    """
    # Validate the score column and the neighbor map before using either one.
    if immune_score_key not in adata.obs:
        raise KeyError(f"Immune score column {immune_score_key!r} not found in adata.obs")
    scores = pd.to_numeric(adata.obs[immune_score_key], errors="coerce")
    if not adata.obs_names.is_unique:
        raise ValueError("adata.obs_names must be unique to identify spots")
    if not isinstance(neighbors, dict):
        raise TypeError("neighbors must be the mapping returned by find_neighbors")
    if (neighbor_distances is None) != (radius is None):
        raise ValueError("neighbor_distances and radius must be provided together")
    if neighbor_distances is not None:
        if not isinstance(radius, Real) or not np.isfinite(radius) or radius < 0:
            raise ValueError("radius must be finite and non-negative when using distance weights")

    unknown_spots = set(neighbors).difference(adata.obs_names)
    if unknown_spots:
        raise ValueError(
            f"Neighbor mapping contains unknown spot names: {list(unknown_spots)[:5]}"
        )

    # Validate all names before the helper inspects neighbors of candidates.
    for names in neighbors.values():
        if set(names).difference(adata.obs_names):
            raise ValueError("Neighbor mapping contains unknown neighbor names")
    if marker_confidence_key is not None and marker_confidence_key not in adata.obs:
        raise KeyError(f"Marker confidence column {marker_confidence_key!r} not found")

    # Judge each neighbor against the local scores and record any outlier decisions.
    flags, counts, diagnostics = _identify_score_outliers(
        adata, neighbors, immune_score_key, outlier_mode=outlier_mode
    )
    confidence = None
    if marker_confidence_key is not None:
        confidence = pd.to_numeric(
            adata.obs[marker_confidence_key], errors="coerce"
        ).fillna(0.0).clip(0.0, 1.0)

    # Average each spot's usable neighbors; spots without one stay missing.
    neighbor_scores = pd.Series(np.nan, index=adata.obs_names, name="neighbor_score")
    for spot_name in adata.obs_names:
        values = []
        weights = []
        quality_weights = []
        for neighbor_name in neighbors.get(spot_name, []):
            value = float(scores.loc[neighbor_name])
            if not np.isfinite(value):
                continue
            decision = diagnostics[str(spot_name)].get(str(neighbor_name))
            # Outlier decisions and marker confidence adjust the quality weight.
            quality = 1.0
            if decision is not None:
                quality = decision["outlier_weight"]
            if confidence is not None and outlier_mode == "lenient":
                quality *= float(confidence.loc[neighbor_name])
            # Nearby spots get more weight when distances were supplied.
            distance_weight = 1.0
            if neighbor_distances is not None:
                distance = float(neighbor_distances[spot_name][neighbor_name])
                if not np.isfinite(distance) or distance < 0 or distance > radius:
                    raise ValueError("Neighbor distances must be finite and within the radius")
                distance_weight = _tricube_distance_weight(distance, radius)
            weight = quality * distance_weight
            if decision is not None:
                decision["quality_weight"] = quality
                decision["distance_weight"] = distance_weight
                decision["weight"] = weight
            values.append(value)
            weights.append(weight)
            quality_weights.append(quality)

        # Boundary-only neighborhoods retain quality weighting. Exclusions stay zero.
        if sum(weights) == 0:
            weights = quality_weights
        if sum(weights) > 0:
            neighbor_scores.loc[spot_name] = float(np.average(values, weights=weights))

    if return_diagnostics:
        return neighbor_scores, flags, counts, diagnostics
    return neighbor_scores


def _identify_score_outliers(
    adata,
    neighbors,
    immune_score_key,
    outlier_mode="lenient",
    threshold=3.5,
    min_local_neighbors=4,
    min_support_neighbors=3,
):
    """Identify outliers and return flags, counts, and weight adjustments.

    Candidate scores are compared with the median and MAD of the target spot's
    neighborhood. A candidate is spatially supported when its own neighbors
    have a similar median score. This uses the existing neighbor mapping, so
    no second KD tree is needed.

    Written by: Shaun
    """
    if outlier_mode not in {"strict", "lenient"}:
        raise ValueError("outlier_mode must be 'strict' or 'lenient'")
    if immune_score_key not in adata.obs:
        raise KeyError(f"Immune score column {immune_score_key!r} not found in adata.obs")
    # Set up per-spot flags, counts, and notes about each candidate neighbor.
    scores = pd.to_numeric(adata.obs[immune_score_key], errors="coerce").astype(float)
    outlier_count = pd.Series(0, index=adata.obs_names, dtype=int)
    outlier_flag = pd.Series(False, index=adata.obs_names, dtype=bool)
    diagnostics = {}

    for spot_name in adata.obs_names:
        neighbor_names = neighbors.get(spot_name, [])
        usable_names = [
            name for name in neighbor_names if np.isfinite(scores.loc[name])
        ]
        values = np.asarray([scores.loc[name] for name in usable_names], dtype=float)
        center = float(np.median(values)) if len(values) else np.nan
        # Measure spread around the neighborhood median, with IQR as a fallback.
        local_scale = 0.0
        if len(values):
            local_scale = 1.4826 * float(np.median(np.abs(values - center)))
            if local_scale <= 0:
                first_quartile, third_quartile = np.percentile(values, [25, 75])
                local_scale = (third_quartile - first_quartile) / 1.349
        spot_diagnostics = {}

        for neighbor_name, value in zip(usable_names, values):
            is_candidate = False
            if len(values) >= min_local_neighbors:
                if local_scale > 0:
                    is_candidate = abs(value - center) / local_scale > threshold
                else:
                    # If most values are identical, MAD and IQR can both be
                    # zero. Flag only a single deviation that dominates the rest.
                    deviations = np.sort(np.abs(values - center))
                    largest = deviations[-1]
                    second_largest = deviations[-2]
                    is_candidate = (
                        largest > 0
                        and largest > threshold * second_largest
                        and np.isclose(abs(value - center), largest)
                    )

            action = "keep"
            support_status = "not_applicable"
            quality_weight = 1.0

            # Check the candidate's own neighborhood before deciding its weight.
            if is_candidate:
                outlier_flag.loc[neighbor_name] = True
                peers = [
                    name for name in neighbors.get(neighbor_name, [])
                    if name != neighbor_name and np.isfinite(scores.loc[name])
                ]
                if len(peers) < min_support_neighbors:
                    support_status = "insufficient_neighbors"
                    if outlier_mode == "strict":
                        action = "exclude"
                    else:
                        action = "keep_uncertain"
                else:
                    peer_values = np.asarray([scores.loc[name] for name in peers], dtype=float)
                    peer_center = float(np.median(peer_values))
                    peer_scale = 1.4826 * float(
                        np.median(np.abs(peer_values - peer_center))
                    )
                    if peer_scale <= 0:
                        if np.isclose(value, peer_center):
                            support_status = "supported"
                        else:
                            support_status = "isolated"
                            action = "downweight" if outlier_mode == "lenient" else "exclude"
                            if outlier_mode == "lenient":
                                quality_weight = 0.25
                    elif abs(value - peer_center) / peer_scale <= threshold:
                        support_status = "supported"
                    else:
                        support_status = "isolated"
                        action = "downweight" if outlier_mode == "lenient" else "exclude"
                        if outlier_mode == "lenient":
                            quality_weight = 0.25

            # Save the decision for the averaging step and count flagged neighbors.
            if action == "exclude":
                quality_weight = 0.0
            if is_candidate:
                outlier_count.loc[spot_name] += 1
                spot_diagnostics[str(neighbor_name)] = {
                    "score": float(value),
                    "support": support_status,
                    "action": action,
                    "outlier_weight": float(quality_weight),
                }

        diagnostics[str(spot_name)] = spot_diagnostics

    return outlier_flag, outlier_count, diagnostics


def calculate_spot_scores(
    adata,
    immune_score_key,
    neighbor_score_key="neighbor_score",
    neighbor_weight=0.5,
    output_key="combined_immune_score",
):
    """Mix each spot's score with the average score of its neighbors.

    Inputs:
    adata : anndata.AnnData
    immune_score_key : str
    neighbor_score_key : str
    neighbor_weight : int | float
    output_key : str

    Outputs:
    anndata.AnnData

    Written by: Shaun
    """
    if immune_score_key not in adata.obs:
        raise KeyError(f"Immune score column {immune_score_key!r} not found in adata.obs")
    if neighbor_score_key not in adata.obs:
        raise KeyError(f"Neighbor score column {neighbor_score_key!r} not found in adata.obs")
    if not isinstance(neighbor_weight, Real) or not np.isfinite(neighbor_weight):
        raise ValueError("neighbor_weight must be a finite number between 0 and 1")
    if not 0 <= neighbor_weight <= 1:
        raise ValueError("neighbor_weight must be between 0 and 1 inclusive")
    if not isinstance(output_key, str) or not output_key:
        raise ValueError("output_key must be a non-empty string")

    # Convert both score columns to numbers before blending them spot by spot.
    own_scores = pd.to_numeric(adata.obs[immune_score_key], errors="coerce").astype(float)
    neighbor_scores = pd.to_numeric(
        adata.obs[neighbor_score_key], errors="coerce"
    ).astype(float)
    combined_scores = own_scores.copy()
    own_weight = 1.0 - float(neighbor_weight)

    for spot_name in adata.obs_names:
        own_score = own_scores.loc[spot_name]
        neighbor_score = neighbor_scores.loc[spot_name]

        # If there is no usable neighborhood average, preserve the own score.
        if neighbor_weight == 0:
            continue
        # At full neighbor weight, use the neighbor score only when it is finite.
        if neighbor_weight == 1:
            if np.isfinite(neighbor_score):
                combined_scores.loc[spot_name] = neighbor_score
            continue
        if np.isfinite(neighbor_score):
            combined_scores.loc[spot_name] = (
                own_weight * own_score
                + float(neighbor_weight) * neighbor_score
            )

    # Add the combined column to a copy so the caller's data stays intact.
    result = adata.copy()
    result.obs[output_key] = combined_scores
    return result
