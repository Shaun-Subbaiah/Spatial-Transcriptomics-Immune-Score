from pathlib import Path
import scanpy as sc

# The bundled sample is kept in the repository's top-level data directory.
DEFAULT_DATA_DIR = Path(__file__).resolve().parents[2] / 'data' / 'V1_Human_Lymph_Node'

# Written together during a meeting
def load_data(source):
    """Load the bundled Visium data or a Visium folder you choose.

    Inputs:
    source : str | pathlib.Path

    Outputs:
    anndata.AnnData

    Written by: Yufei
    """
    # "test" points to our bundled example; other values name a Visium folder.
    if isinstance(source, str) and source.casefold() == "test":
        data_path = DEFAULT_DATA_DIR
    else:
        data_path = Path(source).expanduser().resolve()
    # Check the folder and matrix first so missing input gives a useful error.
    if not data_path.is_dir():
        raise FileNotFoundError(f"Visium data directory does not exist: {data_path}")
    matrix_path = data_path / "filtered_feature_bc_matrix.h5"
    if not matrix_path.is_file():
        raise FileNotFoundError(f"Visium matrix file does not exist: {matrix_path}")

    import squidpy as sq

    # Load the counts and spatial data, then make gene names safe to look up.
    adata = sq.read.visium(data_path)
    adata.var_names_make_unique()
    return adata
