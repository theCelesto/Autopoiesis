import numpy as np
import scanpy as sc
import harmonypy
from anndata import AnnData


def run_harmony(
    adata: AnnData,
    batch_key: str = "Batch",
    n_pcs: int = 20,
    n_neighbors: int = 15,
    resolution: float = 0.4,
    random_state: int = 0,
) -> AnnData:
    ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, batch_key, random_state=random_state)
    z_corr = ho.Z_corr if ho.Z_corr.shape[0] == adata.n_obs else ho.Z_corr.T
    adata.obsm["X_pca_harmony"] = np.asarray(z_corr)

    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=n_neighbors, n_pcs=n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(
        adata,
        resolution=resolution,
        flavor="igraph",
        n_iterations=2,
        key_added="leiden_harmony",
    )
    return adata
