import scanpy as sc
from anndata import AnnData


def run_qc_and_filter(
    adata: AnnData,
    min_genes: int = 1500,
    max_genes: int = 5500,
    max_pct_mt: float = 10.0,
    min_cells: int = 3,
    mt_prefix: str = "MT-",
) -> AnnData:
    if adata.raw is not None:
        adata = adata.raw.to_adata()
    if "feature_name" in adata.var.columns:
        adata.var_names = adata.var["feature_name"].astype(str)
        adata.var_names_make_unique()

    adata = adata.copy()
    adata.layers["counts"] = adata.X.copy()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith(mt_prefix.upper())
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    sc.pp.filter_cells(adata, min_genes=min_genes)
    adata = adata[adata.obs["n_genes_by_counts"] < max_genes, :].copy()
    adata = adata[adata.obs["pct_counts_mt"] < max_pct_mt, :].copy()
    sc.pp.filter_genes(adata, min_cells=min_cells)
    return adata


def run_clustering(
    adata: AnnData,
    n_top_genes: int = 2000,
    n_pcs: int = 20,
    n_neighbors: int = 15,
    resolution: float = 0.4,
) -> AnnData:
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    sc.tl.pca(adata, mask_var="highly_variable")
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=resolution, flavor="igraph", n_iterations=2)
    return adata
