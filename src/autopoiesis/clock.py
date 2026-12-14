import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from lightgbm import LGBMRegressor
from sklearn.model_selection import GroupKFold


def train_aging_clock(
    adata: AnnData,
    age_col: str = "age_months",
    group_col: str = "donor_id",
    n_top_genes: int = 2000,
    n_splits: int = 5,
    random_state: int = 42,
) -> tuple[np.ndarray, pd.DataFrame, LGBMRegressor, list[str]]:
    adata = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    hvg_genes = adata.var_names[adata.var["highly_variable"]].tolist()

    X = adata[:, hvg_genes].X
    y = adata.obs[age_col].values
    groups = adata.obs[group_col].astype(str).values

    gkf = GroupKFold(n_splits=n_splits)
    oof_preds = np.zeros(len(y))

    params = dict(
        n_estimators=200,
        learning_rate=0.05,
        num_leaves=31,
        colsample_bytree=0.5,
        subsample=0.8,
        n_jobs=-1,
        verbose=-1,
    )

    for fold, (train_idx, val_idx) in enumerate(gkf.split(X, y, groups)):
        model = LGBMRegressor(**params, random_state=random_state + fold)
        model.fit(X[train_idx], y[train_idx])
        oof_preds[val_idx] = model.predict(X[val_idx])

    eval_df = pd.DataFrame({
        "donor_id": groups,
        "true_age": y,
        "pred_age": oof_preds,
    })
    donor_summary = eval_df.groupby("donor_id", as_index=False).agg(
        true_age=("true_age", "first"),
        pred_mean=("pred_age", "mean"),
        pred_std=("pred_age", "std"),
        n_cells=("pred_age", "count"),
    )

    final_model = LGBMRegressor(**params, random_state=random_state)
    final_model.fit(X, y)
    return oof_preds, donor_summary, final_model, hvg_genes
