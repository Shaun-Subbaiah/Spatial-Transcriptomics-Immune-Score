# Spatial Transcriptomics Immune Signature Analysis

A Python based project that identify, analyze, and calculate scores for immune cell signatures in diseased tissues using Visium spatial transcriptomics data.

## About the Project

The goal of this project is to analyze spatial transcriptomics datasets to identify immune related gene expression patterns and their spatial distribution within tissues.
We aim to develop a method for scoring immune signatures that calculates immune cell signatures considering both gene expression and the spatial relationships between neighboring spots. For each spot, it calculates scores of different immune cell types from marker genes and combines the score with scores of neighboring spots. The scores reflect marker gene expression.


## Dataset

**Selected dataset:** 
"test": the 10x Genomics Visium Human Lymph Node sample, which can be read from a path in the repository

**Your own Visium output files:**
The out put file in a folder, which can be read from a path

# Installation


Packages used: scanpy, squidpy, numpy, pandas, scipy, matplotlib, seaborn

# Package functions

**Loading and Pipeline:**
- `run_pipeline(source, radius, ...)`

Runs preprocessing, signature scoring, neighbor finding, and score combinations for cell types and returns Anndata

The following functions were made by Yufei Ma in `data.py` and `preprocessing.py` to load the data into Anndata using Scanpy, to calculate quality control metrics, and to visualize raw dataset with these metrics to prepare for preprocessing.

- `load_data()`

Loads the sample ("test") or a Visium folder with unique gene names

**Preprocessing:**

- `calculate_qc_metrics(adata)`

Labels mitochondrial genes and adds quality control measurements to a copy of the data

- `plot_histograms(adata, bins=40, show=True)`

Plots total counts and detected genes per spot from QC metrics. Users can choose different proprocessing controls for parameters in filtering and normalization based on the histograms generated from the data provided.

- `run_analysis()`
Executes the preprocessing pipeline by loading the dataset, calculating QC metrics, generating histograms, filtering low quality spots and genes, and normalizing the data. It allows users to customize filtering thresholds.

- `preprocess_data()`
Provides a convenient entry point to run the preprocessing pipeline by calling run_analysis() with default parameters.

The following functions were made by Vilasini Gopal in `preprocessing.py` and `scoring.py` to prepare the spatial transcriptomics data and calculate immune signature scores.

- `filter_data()` 

Performs quality control by calculating gene expression metrics and filtering low-quality spatial spots and genes based on user-defined thresholds. The function validates filtering parameters and works on a copy of the input data to preserve the original dataset.

- `normalize_data()`

Normalizes gene expression counts to a target sum of 10,000 per spatial spot and applies a log transformation. Original expression counts are preserved in the `counts` layer for downstream analysis.

**Immune Scoring:**

- `create_immune_dictionary()`

Creates a dictionary of marker genes for seven immune cell types: T cells, B cells, macrophages, dendritic cells, NK cells, neutrophils, and plasma cells. The function validates that marker lists are nonempty, contain no duplicates, and include valid gene names.

- `calculate_immune_signature_scores()`

Calculates an immune signature score for each immune cell type at every spatial spot using the normalized expression of its marker genes.
The score combines average marker expression with marker detection consistency.

**Immune Score = Average Marker Expression × Marker Detection Consistency**

**Spatial Analysis**
The following functions are to consider the spatial relationship of neighbording cells by including neighbor scores in calculation. The following functions are made by Shaun Subbaiah.

This approach accounts for both the expression level of immune marker genes and the proportion of markers detected at each spot. Scores are stored in the `.obs` table of the returned AnnData object.

Overall, The functions are used sequentially to filter the data, normalize gene expression, define immune marker genes, and calculate immune scores. The resulting scores are used for downstream visualization and spatial analysis, including comparisons with scores that incorporate neighboring spots.

- `find_neighbors(adata, radius, spatial, key="spatial", include_self=False)`
Finds the spots within "radius" of each spot in the order of nearest first, which returns a dictionary of spot name to neighbor names.

- `calculate_neighbor_scores(adata, neighbors, immune_score_key)`
Averages the scores of each spot's neighbors, ignoring missing values and returns a pandas.Series.

- `calculate_spot_scores(adata, immune_score_key, neighbor_score_key="neighbor_score", neighbor_weight=0.5, output_key="combined_immune_score")
Mixes each spot's score with its neighbor score and stores the new scores in Anndata.

**Visualization and Summary Statistics:**

Five visualization functions were developed in `plotting.py`by Aditi Thambala:

- `plot_marker_genes()`: This function creates spatial plots to show the expression of immune marker genes across the tissue.
- `plot_immune_scores()`: This function creates spatial plots of the immune scores for different immune cell types across the tissue.
- `compare_spatial_scores()`: This function compares the original immune scores and the immune scores that take into account neighboring spots.
- `summarize_results()`:  This function calculates summary statistics and visualizes the distribution of the original and combined immune scores for each immune cell type using histograms and boxplots.
- `plot_immune_heatmap()`: This function creates heatmaps comparing the original and combined immune scores across spatial spots, allowing us to visualize multiple immune cell signatures within each spot.

All together, these allow us to visualize the spatial distribution of immune signatures, identify overlapping immune signatures within individual spots, and evaluate how incorportating neighboring spots affect immune scores and their spatial distribution.

## Methodology

Signature score: the average normalized expression of the cell type's marker genes present in the dataset.

Detection fraction: the fraction of those present markers detected at a spot. It is stored separately and does not change the score.

Marker coverage: if fewer than min_marker_coverage of a cell type's markers are present, its score is left missing (NaN).

Combined score:
combined = (1 - neighbor_weight) × spot score + neighbor_weight × average neighbor score

If a spot has no usable neighbor score, its own score is kept.

Standardization: standardize=True adds z-score columns. Combined scores are still calculated from the unstandardized scores.

## Results



## AI Usage

- Shaun Subbaiah:
AI was used mainly to identify weaknesses in the functions written by Shaun. It provided a list of checks for each function and assisted with cleaning up the structure of the checks after Shaun typed them out. It also provided suggestions on improving functionality of Shaun's functions. Most significantly, the suggestion to use KDtree to find neighbors more efficiently in the find_neighbors() function, was a significant improvement to the generic looping structure. Shaun implemented the KDtree change based on guidance provided by AI. All other suggestions were minor and structural.
- Aditi Thambala:
AI was used to help construct the `plot_marker_genes()`,  `plot_immune_scores()`, and `plot_immune_heatmap()` functions. Aditi then used these functions as a foundation to develop the `compare_spatial_scores()` and `summarize_results()` functions, using AI to provide suggestions for how to code a certain part as needed.
- Yufei Ma:
AI was not used to construct the functions written by Yufei. Rather, the functions written refer to the scanpy tutorial while the workflow before data preprocessing is standardized due to the nature of the scanpy package and how it loads the Visium Spatial transcriptomic data into Anndata. However, AI was used in the planning stage of the project where the workflow of the entire project was determined. AI was also used to help structure, organize, and writing part of the readme file.

## Contributors

- Aditi Thambala
- Shaun Subbaiah
- Vilasini Gopal
- Yufei Ma

## References

- [Initial reference paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10372073/)
