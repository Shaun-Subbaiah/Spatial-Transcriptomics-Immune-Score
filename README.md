# Spatial Transcriptomics Immune Signature Analysis

A Python based project to identify and analyze immune cell signatures in diseased tissues using spatial transcriptomics data.

## About the Project

The goal of this project is to analyze spatial transcriptomics datasets to identify immune related gene expression patterns and their spatial distribution within tissues.

We aim to develop a method for scoring immune signatures that considers both gene expression and the spatial relationships between neighboring spots.


## Dataset

**Selected dataset:** 

# Package functions

#### Methodology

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

#### Visualization and Summary Statistics

Five visualization functions were developed in `plotting.py`by Aditi Thambala:

- `plot_marker_genes()`: This function creates spatial plots to show the expression of immune marker genes across the tissue.
- `plot_immune_scores()`: This function creates spatial plots of the immune scores for different immune cell types across the tissue.
- `compare_spatial_scores()`: This function compares the original immune scores and the immune scores that take into account neighboring spots.
- `summarize_results()`:  This function calculates summary statistics and visualizes the distribution of the original and combined immune scores for each immune cell type using histograms and boxplots.
- `plot_immune_heatmap()`: This function creates heatmaps comparing the original and combined immune scores across spatial spots, allowing us to visualize multiple immune cell signatures within each spot.

All together, these allow us to visualize the spatial distribution of immune signatures, identify overlapping immune signatures within individual spots, and evaluate how incorportating neighboring spots affect immune scores and their spatial distribution.

## Results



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