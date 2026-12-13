# Spatial Transcriptomics Immune Signature Analysis

A Python package for scoring immune marker gene expression in 10x Genomics Visium data and examining how those scores vary across neighboring tissue spots. It returns an AnnData object with per-spot signature, neighbor, and combined scores. These are expression-based signatures, not estimates of immune cell counts or cell identity.

## Installation

Python 3.12 or newer is required. From a checkout of this repository, install the package and its dependencies with:

```bash
python -m pip install -e .
```

## Quick start

The repository includes a human lymph node Visium sample. Run the complete workflow and inspect one signature:

```python
from spatial_immune_score import run_pipeline, compare_spatial_scores

adata = run_pipeline(source="test", radius=200)

print(adata.obs[[
    "T_cells_score",
    "T_cells_neighbor_score",
    "T_cells_combined_score",
]].head())

compare_spatial_scores(adata, ["T_cells"], show=False, save=True)
```

The plot is saved in `results/spatial_score_comparison.png`. The radius of 200 is an example for running the bundled dataset, not a validated setting for other tissues. Choose a radius using the scale of your coordinates and the neighborhoods you intend to study.

## Datasets and input data

Two publicly available human spatial transcriptomics datasets from 10x Genomics were used to evaluate the package:

- **Human Lymph Node:** The primary dataset used to develop and evaluate the signature scoring and spatial analysis methods. It is included in this repository and can be selected with `source="test"` when working from the checkout.
- **Human Invasive Ductal Carcinoma:** An independent example used to examine immune signature patterns in a tumor microenvironment. See [Example results](#results) for its analysis and figures.

Both datasets were generated using the 10x Genomics Visium Spatial Gene Expression platform. To analyze another sample, pass the path to its Visium directory as `source`. The directory must contain `filtered_feature_bc_matrix.h5` and a `spatial` directory with the associated spatial files:

```text
sample_directory/
├── filtered_feature_bc_matrix.h5
└── spatial/
    └── ... Visium spatial files ...
```

## Using the package

The usual sequence is to load and preprocess the data, score marker signatures, find nearby spots, calculate neighbor scores, and combine each spot's own and neighbor scores. `run_pipeline()` performs those steps with the built-in marker dictionary. All functions below are also importable directly from `spatial_immune_score` for a step-by-step workflow.

### Complete pipeline

`run_pipeline(source, radius, min_counts=5000, max_counts=35000, min_cells=10, target_sum=1e4, neighbor_weight=0.5, standardize=False, min_marker_coverage=0.5, outlier_mode="lenient")` returns an AnnData object with signature, neighbor, and combined scores for the seven built-in immune signatures. `source` is a Visium folder or `"test"`; `radius` is measured in the units of `adata.obsm["spatial"]`. The filtering and normalization parameters control preprocessing. `neighbor_weight` sets the contribution of the neighborhood score from 0 to 1. `outlier_mode` controls how flagged marker values and spatial score outliers are handled.

The pipeline uses the built-in signatures. To use your own marker dictionary, call `run_analysis()` and `calculate_immune_signature_scores()` directly, then use the spatial functions below for each signature.

### Loading and preprocessing

| Function | What it does and returns |
| --- | --- |
| `load_data(source)` | Loads `"test"` or a Visium directory into AnnData and makes gene names unique. |
| `calculate_qc_metrics(adata)` | Returns a copy with mitochondrial gene labels and per-spot QC measurements. |
| `plot_histograms(adata, bins=40, show=True)` | Plots total counts and detected genes per spot from QC measurements; returns a Matplotlib figure. |
| `filter_data(adata, min_counts=5000, max_counts=35000, min_cells=10)` | Returns a copy filtered by spot count thresholds and the minimum number of spots expressing each gene. Set a threshold to `None` to skip that filter. |
| `normalize_data(adata, target_sum=1e4)` | Returns a copy with counts scaled per spot and log1p-transformed. Original counts are preserved in `adata.layers["counts"]`. |
| `run_analysis(source, min_counts=5000, max_counts=35000, min_cells=10, target_sum=1e4, show_plots=True)` | Runs loading, QC, filtering, and normalization; optionally shows QC histograms before and after filtering. Returns AnnData. |
| `preprocess_data()` | Runs `run_analysis("test", show_plots=True)` with default thresholds on the bundled sample. Returns AnnData. |

### Immune signature scoring

`create_immune_dictionary()` returns the built-in marker sets for T cells, B cells, macrophages, dendritic cells, NK cells, neutrophils, and plasma cells. You can also pass a dictionary of your own nonempty marker lists to the scoring function.

`calculate_immune_signature_scores(normalized_data, immune_dictionary, standardize=False, min_marker_coverage=0.5, outlier_mode="lenient")` returns a copy of AnnData with one score per signature and spot. It uses the available markers for each signature and leaves scores as `NaN` when too few requested markers are present. For example, with the default 0.5 coverage threshold, a six-marker signature needs at least three markers in the dataset.

The function also records each spot's marker detection fraction, its unfiltered mean, and a marker-confidence value. In `"strict"` mode, a flagged extreme marker is excluded from that spot's score; in `"lenient"` mode, it remains in the score. Set `standardize=True` to add a separate z-score column for each signature. The [output guide](#reading-the-output) names the resulting columns and metadata.

### Spatial analysis

| Function | What it does and returns |
| --- | --- |
| `find_neighbors(adata, radius, spatial_key="spatial", include_self=False, return_distances=False)` | Finds spots within the radius, nearest first. Returns a mapping from spot name to neighbor names; with `return_distances=True`, also returns a matching distance mapping. |
| `calculate_neighbor_scores(adata, neighbors, immune_score_key, neighbor_distances=None, radius=None, outlier_mode="lenient", marker_confidence_key=None, return_diagnostics=False)` | Returns a pandas Series of neighbor scores. It ignores missing scores and applies outlier decisions; optional marker confidence and distances adjust the weights. Supply distances and radius together. With `return_diagnostics=True`, it also returns outlier flags, flagged-neighbor counts, and per-spot decisions. |
| `calculate_spot_scores(adata, immune_score_key, neighbor_score_key="neighbor_score", neighbor_weight=0.5, output_key="combined_immune_score")` | Returns a copy of AnnData with the weighted combination in `output_key`. If a spot has no usable neighbor score, its own score is retained. |

The pipeline stores the neighbor and combined results for each signature automatically. When calling these functions yourself, add the neighbor-score Series to `adata.obs` before calling `calculate_spot_scores()`.

### Visualization and summary statistics

These functions use score columns in `adata.obs` and spatial coordinates in `adata.obsm["spatial"]`. They accept `show` and `save` arguments, both `True` by default; saved outputs go to `results/`.

| Function | What it produces |
| --- | --- |
| `plot_marker_genes(adata, genes=("CD3D", "MS4A1", "CD68"), show=True, save=True)` | Spatial expression plots for the selected genes. Returns the plot axes when `show=False`. |
| `plot_immune_scores(adata, cell_types, show=True, save=True)` | A spatial plot of each selected signature score. |
| `compare_spatial_scores(adata, cell_types, show=True, save=True)` | Side-by-side spatial plots of original and combined scores for each selected signature. |
| `summarize_results(adata, cell_types, show=True, save=True)` | Histograms, a boxplot, and a returned table of summary statistics. Saves the statistics as CSV when `save=True`. |
| `plot_immune_heatmap(adata, cell_types, show=True, save=True)` | Heatmaps of original and combined scores across spots and signatures. |

`cell_types` is a list of signature names such as `["T_cells", "B_cells"]`, not the names of their score columns. The comparison and summary functions use `<cell_type>_raw_score` as the original score when it is available, otherwise `<cell_type>_score`.

## Reading the output

`run_pipeline()` returns AnnData. For each signature, such as `T_cells`, these columns are in `adata.obs`:

| Column | Meaning |
| --- | --- |
| `<cell_type>_raw_score` | Mean expression of available markers before any strict marker exclusion. |
| `<cell_type>_score` | Signature score used for spatial scoring; `NaN` when marker coverage is insufficient. |
| `<cell_type>_detection_fraction` | Fraction of available markers detected at the spot. This is reported separately and does not change the signature score. |
| `<cell_type>_marker_confidence` | Confidence based on how much the marker mean changes when one marker is removed. |
| `<cell_type>_standardized_score` | Optional z-score across spots, added only with `standardize=True`. |
| `<cell_type>_neighbor_score` | Weighted score from usable neighboring spots. |
| `<cell_type>_neighbor_outlier` | Whether the spot was flagged as an outlier candidate in a neighborhood. |
| `<cell_type>_neighbor_outlier_count` | Number of flagged neighbors considered around that spot. |
| `<cell_type>_combined_score` | Weighted blend of the spot's score and its neighbor score. |

`adata.uns["immune_signature_scores"]` records requested, present, and missing markers, coverage, and marker outliers. `adata.uns["spatial_neighbors"]` and `adata.uns["spatial_neighbor_distances"]` hold the neighborhood maps. `adata.uns["spatial_neighbor_weighting"]` records the distance-weighting method and radius, and `adata.uns["outlier_diagnostics"]` records spatial outlier decisions.

## Methodology and interpretation

After filtering, each spot's counts are scaled to a target total (10,000 by default) and transformed with `log1p`. A signature score is the mean of the available marker values for that spot. Marker coverage is the fraction of requested markers found in the dataset; scores stay missing when coverage is below `min_marker_coverage`. Detection fraction is the fraction of available markers with expression above zero at the spot and is stored as a separate diagnostic.

The scoring step flags at most one extreme marker per spot when enough markers are available. Strict mode leaves that marker out of the mean; lenient mode keeps it. For neighbor scoring, the pipeline checks whether unusual neighbor scores have spatial support. Strict mode can exclude an unsupported outlier; lenient mode can downweight it. Lenient mode also uses marker confidence, and closer neighbors receive more weight through a tricube distance function. If all distance weights are zero at the radius boundary, the calculation falls back to quality weights.

The combined score uses the chosen `neighbor_weight`:

```text
combined score = (1 - neighbor_weight) × spot score
               + neighbor_weight × neighbor score
```

If no usable neighbor score exists, the spot score is kept. Optional standardized scores are calculated per signature across spots; combined scores use the unstandardized signature scores.

These scores describe expression patterns associated with the chosen markers. They do not by themselves establish immune cell abundance or a spot's cell composition. The default marker sets, QC thresholds, radius, and neighbor weight should be reviewed for each dataset and analysis question.

## Results

### Example Application: Immune Signature Analysis in Human Breast Cancer

To demonstrate the applicability of the package to diseased tissue, we analyzed a human invasive ductal carcinoma spatial transcriptomics dataset. The objective was to investigate the spatial distribution of immune signatures within the tumor microenvironment and evaluate how incorporating neighboring spot information affects these patterns.

#### Dataset Preparation

The breast cancer dataset was downloaded from 10x Genomics (Invasive Ductal Carcinoma Stained With Fluorescent CD3 Antibody).

Two files need to be downloaded:

- Feature/barcode matrix HDF5 (filtered)
- Spatial imaging data

Create a folder called `Human_Breast_Cancer`. Rename the HDF5 file to `filtered_feature_bc_matrix.h5` and extract the spatial imaging data into the same folder.

The `Human_Breast_Cancer` folder should contain the `filtered_feature_bc_matrix.h5` file and the `spatial` folder.

#### Running the Analysis

```python
from spatial_immune_score.pipeline import run_pipeline

adata = run_pipeline(
    source="path/to/Human_Breast_Cancer",
    radius=400,
    min_counts=2000,
    max_counts=35000,
    min_cells=10,
    neighbor_weight=0.5,
    outlier_mode="lenient"
)
```

The filtering thresholds were selected based on the quality control metrics of the dataset. A radius of 400 pixels was selected to capture approximately six neighboring spots.

| Metric | Before Filtering | After Filtering |
| --- | ---: | ---: |
| Spatial spots | 4,727 | 4,592 |
| Genes | 36,601 | 17,822 |

Approximately 97% of the spatial spots were retained after filtering.

The following functions were used to generate the plots and summary statistics:

```python
from spatial_immune_score.plotting import (
    plot_marker_genes,
    compare_spatial_scores,
    summarize_results
)

cell_types = [
    "T_cells",
    "B_cells",
    "Macrophages",
    "Dendritic_cells",
    "NK_cells",
    "Neutrophils",
    "Plasma_cells"
]

plot_marker_genes(adata, show=False)
compare_spatial_scores(adata, cell_types, show=False)
summarize_results(adata, cell_types, show=False)
```

The plots and summary statistics are saved in the `results` folder.

#### Spatial Marker Gene Expression

![Marker gene expression](examples/breast_cancer/marker_genes.png)

CD3D, MS4A1, and CD68 were used to visualize the spatial expression of marker genes associated with T cells, B cells, and macrophages, respectively.

CD3D and MS4A1 expression was concentrated in a few regions, while CD68 expression was more broadly distributed throughout the tissue.

#### Original and Combined Immune Scores

![Spatial immune scores](examples/breast_cancer/spatial_score_comparison.png)

T-cell and B-cell signatures were concentrated in specific regions, while macrophage and plasma-cell signatures were more broadly distributed throughout the tissue.

After incorporating neighboring spots, the spatial patterns became smoother while maintaining the major regions of immune signature enrichment.

The standard deviation decreased for all seven immune signatures after combined scoring.

The summary statistics can be found [here](examples/breast_cancer/summary_statistics.csv).

#### Biological Interpretation

Compared to the lymph node dataset, T-cell and B-cell signatures were less widely distributed in the breast cancer dataset. This may be because lymph nodes are sites of immune cell organization and activation, while breast cancer tissue contains a mixture of cancer cells, immune cells, and other cell types.

These results demonstrate how our package can be used to investigate the spatial distribution of immune signatures in different tissues.

## AI Usage

- Shaun Subbaiah:
AI was used mainly to identify weaknesses in the functions written by Shaun. It provided a list of checks for each function and assisted with cleaning up the structure of the checks after Shaun typed them out. It also provided suggestions on improving functionality of Shaun's functions. Most significantly, the suggestion to use KDtree to find neighbors more efficiently in the find_neighbors() function, was a significant improvement to the generic looping structure. Shaun implemented the KDtree change based on guidance provided by AI. Additionally, AI was used to devise the math behind the algorithms in the outlier detection functions but the code was written by Shaun. All other suggestions were minor and structural.
- Aditi Thambala:
AI was used to help construct the `plot_marker_genes()`,  `plot_immune_scores()`, and `plot_immune_heatmap()` functions. Aditi then used these functions as a foundation to develop the `compare_spatial_scores()` and `summarize_results()` functions, using AI to provide suggestions for how to code a certain part as needed.
- Yufei Ma:
AI was not used to construct the functions written by Yufei. Rather, the functions written refer to the scanpy tutorial while the workflow before data preprocessing is standardized due to the nature of the scanpy package and how it loads the Visium Spatial transcriptomic data into Anndata. However, AI was used in the planning stage of the project where the workflow of the entire project was determined. AI was also used to help structure, organize, and writing part of the readme file.
- Vilasini Gopal:
AI was used to suggest suggest improvements to the structure and code clarity of pipeline.py

## Contributors

- Aditi Thambala
- Shaun Subbaiah
- Vilasini Gopal
- Yufei Ma

## References

- [Initial reference paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10372073/)
- [Human Lymph Node Dataset](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-1-0)
- [Human Breast Cancer Dataset](https://www.10xgenomics.com/datasets/invasive-ductal-carcinoma-stained-with-fluorescent-cd-3-antibody-1-standard-1-2-0)
