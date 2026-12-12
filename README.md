# Spatial Transcriptomics Immune Signature Analysis

A Python based project to identify and analyze immune cell signatures in diseased tissues using spatial transcriptomics data.

## About the Project

The goal of this project is to analyze spatial transcriptomics datasets to identify immune related gene expression patterns and their spatial distribution within tissues.

We aim to develop a method for scoring immune signatures that considers both gene expression and the spatial relationships between neighboring spots.

## Datasets

Two publicly available human spatial transcriptomics datasets from 10x Genomics were used to evaluate the package.

- **Human Lymph Node:** Used as the primary dataset to develop and evaluate the immune signature scoring and spatial analysis methods.
- **Human Invasive Ductal Carcinoma:** Used as an independent dataset to demonstrate the applicability of the package to diseased tissue and investigate immune signature patterns within the tumor microenvironment.

Both datasets were generated using the 10x Genomics Visium Spatial Gene Expression platform.

## Package functions

### Methodology

The following functions were made by Vilasini Gopal in `functions.py` to prepare the spatial transcriptomics data and calculate immune signature scores.

- `filter_data()` 

Performs quality control by calculating gene expression metrics and filtering low-quality spatial spots and genes based on user-defined thresholds. The function validates filtering parameters and works on a copy of the input data to preserve the original dataset.

- `normalize_data()`

Normalizes gene expression counts to a target sum of 10,000 per spatial spot and applies a log transformation. Original expression counts are preserved in the `counts` layer for downstream analysis.

- `create_immune_dictionary()`

Creates a dictionary of marker genes for seven immune cell types: T cells, B cells, macrophages, dendritic cells, NK cells, neutrophils, and plasma cells. The function validates that marker lists are nonempty, contain no duplicates, and include valid gene names.

- `calculate_immune_scores()`

Calculates an immune signature score for each immune cell type at every spatial spot using the normalized expression of its marker genes.
The score combines average marker expression with marker detection consistency:

**Immune Score = Average Marker Expression × Marker Detection Consistency**

This approach accounts for both the expression level of immune marker genes and the proportion of markers detected at each spot. Scores are stored in the `.obs` table of the returned AnnData object.

Overall, The functions are used sequentially to filter the data, normalize gene expression, define immune marker genes, and calculate immune scores. The resulting scores are used for downstream visualization and spatial analysis, including comparisons with scores that incorporate neighboring spots.

### Visualization and Summary Statistics

Five visualization functions were developed in `plotting.py`by Aditi Thambala:

- `plot_marker_genes()`: This function creates spatial plots to show the expression of immune marker genes across the tissue.
- `plot_immune_scores()`: This function creates spatial plots of the immune scores for different immune cell types across the tissue.
- `compare_spatial_scores()`: This function compares the original immune scores and the immune scores that take into account neighboring spots.
- `summarize_results()`:  This function calculates summary statistics and visualizes the distribution of the original and combined immune scores for each immune cell type using histograms and boxplots.
- `plot_immune_heatmap()`: This function creates heatmaps comparing the original and combined immune scores across spatial spots, allowing us to visualize multiple immune cell signatures within each spot.

Together, these functions allow users to visualize the spatial distribution of immune signatures, identify overlapping immune signatures within individual spots, and evaluate how incorporating neighboring spots affects immune scores and their spatial distribution.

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
AI was used mainly to identify weaknesses in the functions written by Shaun. It provided a list of checks for each function and assisted with cleaning up the structure of the checks after Shaun typed them out. It also provided suggestions on improving functionality of Shaun's functions. Most significantly, the suggestion to use KDtree to find neighbors more efficiently in the find_neighbors() function, was a significant improvement to the generic looping structure. Shaun implemented the KDtree change based on guidance provided by AI. All other suggestions were minor and structural.
- Aditi Thambala:
AI was used to help construct the `plot_marker_genes()`,  `plot_immune_scores()`, and `plot_immune_heatmap()` functions. Aditi then used these functions as a foundation to develop the `compare_spatial_scores()` and `summarize_results()` functions, using AI to provide suggestions for how to code a certain part as needed.

## Contributors

- Aditi Thambala
- Shaun Subbaiah
- Vilasini Gopal
- Yufei Ma

## References

- [Initial reference paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10372073/)
- [Human Lymph Node Dataset](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-1-0)
- [Human Breast Cancer Dataset](https://www.10xgenomics.com/datasets/invasive-ductal-carcinoma-stained-with-fluorescent-cd-3-antibody-1-standard-1-2-0)