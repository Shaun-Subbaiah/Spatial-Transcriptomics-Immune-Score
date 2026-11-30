from numbers import Real
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def find_neighbors(adata, radius, spatial_key="spatial", include_self=False):
    """Find the spots within a set distance of each spot.

    Inputs:
    adata : anndata.AnnData
    radius : int | float
    spatial_key : str
    include_self : bool

    Outputs:
    dict[str, list[str]]
    """
    if not isinstance(radius, Real) or not np.isfinite(radius) or radius < 0:
        raise ValueError("radius must be a finite, non-negative number")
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
        return {}

    tree = cKDTree(coordinates)
    neighbor_indices_by_spot = tree.query_ball_point(coordinates, r=float(radius))
    spot_names = adata.obs_names
    neighbors = {}

    for spot_index, candidate_indices in enumerate(neighbor_indices_by_spot):
        # Save each distance so we can list neighbors from nearest to farthest.
        selected_neighbors = []
        for candidate_index in candidate_indices:
            if not include_self and candidate_index == spot_index:
                continue

            difference = coordinates[spot_index] - coordinates[candidate_index]
            distance = np.linalg.norm(difference)
            selected_neighbors.append((float(distance), candidate_index))

        selected_neighbors.sort()

        neighbor_names = []
        for distance, candidate_index in selected_neighbors:
            neighbor_names.append(spot_names[candidate_index])

        neighbors[spot_names[spot_index]] = neighbor_names

    return neighbors


def calculate_neighbor_scores(adata, neighbors, immune_score_key):
    """Average the immune scores of each spot's neighbors.

    Inputs:
    adata : anndata.AnnData
    neighbors : dict[str, list[str]]
    immune_score_key : str

    Outputs:
    pandas.Series
    """
    if immune_score_key not in adata.obs:
        raise KeyError(f"Immune score column {immune_score_key!r} not found in adata.obs")
    scores = pd.to_numeric(adata.obs[immune_score_key], errors="coerce")
    if not adata.obs_names.is_unique:
        raise ValueError("adata.obs_names must be unique to identify spots")
    if not isinstance(neighbors, dict):
        raise TypeError("neighbors must be the mapping returned by find_neighbors")

    unknown_spots = set(neighbors).difference(adata.obs_names)
    if unknown_spots:
        raise ValueError(
            f"Neighbor mapping contains unknown spot names: {list(unknown_spots)[:5]}"
        )

    neighbor_scores = pd.Series(
        np.nan,
        index=adata.obs_names,
        dtype=float,
        name="neighbor_score",
    )

    for spot_name in adata.obs_names:
        neighbor_names = neighbors.get(spot_name, [])
        unknown_neighbors = set(neighbor_names).difference(adata.obs_names)
        if unknown_neighbors:
            raise ValueError(
                f"Neighbors for {spot_name!r} contain unknown spots: "
                f"{list(unknown_neighbors)[:5]}"
            )

        score_total = 0.0
        score_count = 0
        for neighbor_name in neighbor_names:
            score = float(scores.loc[neighbor_name])
            if np.isfinite(score):
                score_total += score
                score_count += 1

        if score_count > 0:
            neighbor_scores.loc[spot_name] = score_total / score_count

    return neighbor_scores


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
        if np.isfinite(neighbor_score):
            combined_scores.loc[spot_name] = (
                own_weight * own_score
                + float(neighbor_weight) * neighbor_score
            )

    result = adata.copy()
    result.obs[output_key] = combined_scores
    return result
