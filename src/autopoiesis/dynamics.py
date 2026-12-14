import numpy as np
import pandas as pd
import scanpy as sc
import decoupler as dc
from anndata import AnnData


def run_dpt_trajectory(
    adata: AnnData,
    root_cluster_col: str = "clusters_merged",
    root_cluster: str = "Oligo1",
    use_rep: str = "X_pca_harmony",
    n_neighbors: int = 15,
    n_pcs: int = 20,
) -> AnnData:
    adata = adata.copy()
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=n_neighbors, n_pcs=n_pcs)
    sc.tl.diffmap(adata)

    root_mask = np.flatnonzero(adata.obs[root_cluster_col] == root_cluster)
    adata.uns["iroot"] = root_mask[np.argmin(adata.obsm["X_diffmap"][root_mask, 1])]
    sc.tl.dpt(adata)
    return adata


def run_tf_activity(
    res_df: pd.DataFrame,
    stat_col: str = "stat",
    organism: str = "mouse",
) -> pd.DataFrame:
    mat = res_df[[stat_col]].dropna().T
    mat.index = ["contrast"]

    if hasattr(dc, "op"):
        net = dc.op.collectri(organism=organism)
        tf_acts, tf_pvals = dc.mt.ulm(data=mat, net=net)
    else:
        net = dc.get_collectri(organism=organism, split_complexes=False)
        tf_acts, tf_pvals = dc.run_ulm(
            mat=mat, net=net, source="source", target="target", weight="weight", verbose=False
        )

    return pd.DataFrame({
        "score": tf_acts.loc["contrast"],
        "pval": tf_pvals.loc["contrast"],
    }).sort_values("score", ascending=False)
