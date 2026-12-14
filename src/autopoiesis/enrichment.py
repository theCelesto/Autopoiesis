import pandas as pd
import gseapy as gp
import liana as li
from anndata import AnnData


def run_ora(
    gene_list: list[str],
    gene_sets: list[str] | None = None,
    organism: str = "mouse",
) -> pd.DataFrame:
    gene_sets = gene_sets or ["GO_Biological_Process_2023", "KEGG_2019_Mouse", "Reactome_2022"]
    enr = gp.enrichr(gene_list=gene_list, gene_sets=gene_sets, organism=organism, outdir=None)
    return enr.results[enr.results["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value")


def run_gsea(
    res_df: pd.DataFrame,
    stat_col: str = "stat",
    gene_sets: list[str] | None = None,
    seed: int = 42,
) -> pd.DataFrame:
    gene_sets = gene_sets or ["KEGG_2019_Mouse", "Reactome_2022"]
    rnk = res_df[[stat_col]].dropna().copy()
    rnk.index = rnk.index.str.upper()
    rnk = rnk[~rnk.index.duplicated(keep="first")].sort_values(stat_col, ascending=False)
    pre_res = gp.prerank(
        rnk=rnk,
        gene_sets=gene_sets,
        min_size=15,
        max_size=500,
        permutation_num=1000,
        outdir=None,
        seed=seed,
        verbose=False,
    )
    return pre_res.res2d.sort_values("FDR q-val")


def run_liana_ccc(
    adata: AnnData,
    groupby: str = "clusters_merged",
    resource_name: str = "mouseconsensus",
    expr_prop: float = 0.1,
) -> pd.DataFrame:
    li.mt.rank_aggregate(
        adata,
        groupby=groupby,
        resource_name=resource_name,
        expr_prop=expr_prop,
        use_raw=False,
        verbose=False,
    )
    return adata.uns["liana_res"].sort_values("magnitude_rank")
