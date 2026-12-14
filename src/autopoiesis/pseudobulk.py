import numpy as np
import pandas as pd
from anndata import AnnData
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def aggregate_pseudobulk(
    adata: AnnData,
    donor_col: str = "donor_id",
    meta_cols: list[str] | None = None,
    min_total_counts: int = 100,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    meta_cols = meta_cols or ["age_group", "sex"]
    donors = adata.obs[donor_col].unique()
    pb_counts = {}
    pb_meta = []

    for d in donors:
        mask = (adata.obs[donor_col] == d).values
        pb_counts[d] = np.asarray(adata.X[mask].sum(axis=0)).ravel().astype(int)
        row = adata.obs.loc[mask, [donor_col, *meta_cols]].iloc[0]
        pb_meta.append(row)

    counts_df = pd.DataFrame(pb_counts, index=adata.var_names).T
    meta_df = pd.DataFrame(pb_meta).set_index(donor_col).loc[counts_df.index]
    counts_df = counts_df.loc[:, counts_df.sum(axis=0) >= min_total_counts]
    return counts_df, meta_df


def run_deseq2(
    counts_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    design: str = "~ sex + age_group",
    contrast: list[str] | None = None,
) -> pd.DataFrame:
    contrast = contrast or ["age_group", "Aged", "Young"]
    dds = DeseqDataSet(counts=counts_df, metadata=meta_df, design=design, quiet=True)
    dds.deseq2()
    stat_res = DeseqStats(dds, contrast=contrast, quiet=True)
    stat_res.summary()
    return stat_res.results_df.dropna(subset=["padj"]).sort_values("padj")
