# Spatial Transcriptomics Immune Signature Analysis

A Python based project that identify, analyze, and calculate scores for immune cell signatures in diseased tissues using Visium spatial transcriptomics data.

## About the Project

The goal of this project is to analyze spatial transcriptomics datasets to identify immune related gene expression patterns and their spatial distribution within tissues.
We aim to develop a method for scoring immune signatures that calculates immune cell signatures considering both gene expression and the spatial relationships between neighboring spots. For each spot, it calculates scores of different immune cell types from marker genes and combines the score with scores of neighboring spots. The scores reflect marker gene expression.

## Datasets

Two publicly available human spatial transcriptomics datasets from 10x Genomics were used to evaluate the package.

- **Human Lymph Node:** Used as the primary dataset to develop and evaluate the immune signature scoring and spatial analysis methods.
- **Human Invasive Ductal Carcinoma:** Used as an independent dataset to demonstrate the applicability of the package to diseased tissue and investigate immune signature patterns within the tumor microenvironment.

Both datasets were generated using the 10x Genomics Visium Spatial Gene Expression platform.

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

Performs quality control by calculating gene expression metrics and filtering low-quality spatial spots and genes based on user-defined thresholds. The function validates the filtering parameters and works on a copy of the input data to preserve the original dataset.

- `normalize_data()`

Normalizes gene expression counts to a target sum of 10,000 per spatial spot and applies a log transformation. Original expression counts are preserved in the `counts` layer for downstream analysis.

**Immune Scoring:**

- `create_immune_dictionary()`

Creates a dictionary of marker genes for seven immune cell types: T cells, B cells, macrophages, dendritic cells, NK cells, neutrophils, and plasma cells. The function validates that marker lists are nonempty, contain no duplicates, and include valid gene names.

- `calculate_immune_signature_scores(normalized_data, immune_dictionary, standardize=False, min_marker_coverage=0.5)`

This function turns marker gene expression into one score per immune cell type for every spatial spot. Each cell type is described by a list of marker genes, and its score at a spot is the average normalized expression of those markers at that spot. A spot where the markers are strongly expressed gets a high score, and a spot where they are absent gets a score of zero.

The function begins by checking its inputs. The data must be an AnnData object, `min_marker_coverage` must be a number between 0 and 1, and `standardize` must be `True` or `False`. It then works through the dictionary one cell type at a time. For each cell type, it first checks which of the requested markers exist in the dataset. Markers that are not found are recorded and left out of the calculation, since a gene missing from the dataset cannot be measured.

Next, it computes coverage, which is the number of markers present divided by the number requested. If coverage is at least `min_marker_coverage`, the score is calculated. Otherwise the score is left as NaN. For example, with the default threshold of 0.5, a cell type with six markers is scored if at least three are present, and is left unscored if only two are. This keeps a cell type from being scored on too little information.

When a cell type is scored, the score at each spot is the mean of the normalized expression values of its present markers. These values come from `normalize_data()`, which gives each gene the natural log of 1 plus its share of the spot's total counts, scaled to 10,000. Each present marker contributes equally to the average.

The function also calculates a detection fraction for each spot. This is the share of the present markers with expression greater than 0 at that spot. Since normalization keeps zeros as zeros, a marker is detected at a spot exactly when its raw count there is above zero. The detection fraction shows how broadly the signature is present across its markers, which helps you judge whether a high score comes from one marker or many. It is stored for reference and does not change the score.

If `standardize=True`, the function also adds a z-scored version of the score. For each cell type, it subtracts the mean score across all spots and divides by the standard deviation across all spots. If every spot has the same score, the standardized values are set to 0. Missing values stay missing, and the standardized score is only added as an extra column. It does not replace the original score.

For each cell type, the function adds these columns to `adata.obs`: `<cell_type>_score` holds the immune signature score, which is NaN when coverage is too low. `<cell_type>_detection_fraction` holds the fraction of present markers detected at each spot. `<cell_type>_standardized_score` holds the z-scored score and is only added when `standardize=True`.

Coverage details for each cell type, including the requested markers, the present markers, the missing markers, the coverage value, and the status (`scored` or `insufficient_marker_coverage`), are stored in `adata.uns["immune_signature_scores"]`. This lets you check after the run which markers were used and why a cell type was not scored.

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

Together, these functions allow users to visualize the spatial distribution of immune signatures, identify overlapping immune signatures within individual spots, and evaluate how incorporating neighboring spots affects immune scores and their spatial distribution.

## Methodology

Signature score: the average normalized expression of the cell type's marker genes present in the dataset.

Detection fraction: the fraction of those present markers detected at a spot. It is stored separately and does not change the score.

Marker coverage: if fewer than min_marker_coverage of a cell type's markers are present, its score is left missing (NaN).

Combined score:
combined = (1 - neighbor_weight) × spot score + neighbor_weight × average neighbor score

If a spot has no usable neighbor score, its own score is kept.

Standardization: standardize=True adds z-score columns. Combined scores are still calculated from the unstandardized scores.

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
