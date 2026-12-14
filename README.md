# Autopoiesis

Reproducible single-cell RNA-seq analysis pipeline for aged mouse brain tissue.

## Repository Structure

    ├── src/autopoiesis/
    │   ├── preprocessing.py    # QC metrics, filtering, normalization, PCA, UMAP, Leiden
    │   ├── integration.py      # Harmony batch correction
    │   ├── pseudobulk.py       # Donor-level pseudobulk aggregation and PyDESeq2
    │   ├── enrichment.py       # Enrichr ORA, Preranked GSEA, and LIANA CCC
    │   ├── dynamics.py         # Diffusion Pseudotime (DPT) and CollecTRI TF activity
    │   └── clock.py            # Donor-grouped LightGBM transcriptomic aging clock
    ├── notebooks/
    │   ├── 00_pbmc3k_setup_check.ipynb
    │   ├── 01_mouse_brain_qc_umap.ipynb
    │   ├── 02_markers_and_harmony.ipynb
    │   ├── 03_pseudobulk_aging_de.ipynb
    │   ├── 04_pathway_enrichment_gsea.ipynb
    │   ├── 05_cell_cell_communication_liana.ipynb
    │   ├── 06_tf_activity_and_trajectories.ipynb
    │   └── 07_microglia_aging_clock.ipynb
    ├── figures/                # Exported QC, UMAP, DE, GSEA, CCC, DPT, TF, and ML plots
    └── data/                   # Local .h5ad and .csv files (gitignored)

## Pipeline Overview

1. **QC & Clustering (`01_mouse_brain_qc_umap.ipynb`):** Aged mouse brain oligodendrocytes (10x Genomics, 5,906 cells post-QC). Filtering, log-normalization, HVG selection, PCA, UMAP, Leiden clustering, and canonical marker validation (`Mbp`, `Plp1`, `Mog`).
2. **Markers & Batch Integration (`02_markers_and_harmony.ipynb`):** Wilcoxon marker discovery identifying age-related (`ARO`: `Serpina3n`, `C4b`) and interferon-responsive (`IRO`: `Stat1`, `B2m`, `Ifi27l2a`) oligodendrocytes, followed by `Harmony` batch correction (`1stRound` vs `2ndRound`).
3. **Donor-Level Pseudobulk DE (`03_pseudobulk_aging_de.ipynb`):** *Tabula Muris Senis* brain microglia (Smart-seq2, 14 donors, 12,948 cells). Pseudobulk aggregation and `PyDESeq2` (`~ sex + age_group`) identifying 1,044 aging-associated genes (`padj < 0.05`, `|log2FC| > 1`; top markers: `Cxcl13`, `H2-D1`, `H2-Q6`, `Bst2`, `Acod1`, `Ccl5`).
4. **Pathway Enrichment (`04_pathway_enrichment_gsea.ipynb`):** Enrichr ORA and Preranked GSEA (`gseapy`) confirming upregulation of cytokine/interferon signaling, MHC-I/immunoproteasome, and ribosome biogenesis alongside downregulation of `SIRT1` and Notch pathways.
5. **Cell-Cell Communication (`05_cell_cell_communication_liana.ipynb`):** Consensus ligand-receptor inference (`LIANA`, `mouseconsensus`) highlighting `ARO` as the primary signaling hub (`Cd44` ECM remodeling axis) and `IRO`-specific immune signaling (`H2-K1 — Aplp2`, `B2m — Tfrc`).
6. **Trajectories & Regulatory Networks (`06_tf_activity_and_trajectories.ipynb`):** Diffusion Pseudotime (`DPT`) mapping the transition from `Mal+` homeostatic oligodendrocytes toward `Stat1+/B2m+` `IRO` states, and CollecTRI TF inference (`decoupler`) identifying `Ciita`, `Rfxap`, `Nfkb1`/`Rela`, and `Irf1`/`Irf2` as master regulators of microglial aging.
7. **Transcriptomic Aging Clock (`07_microglia_aging_clock.ipynb`):** `LightGBM` regression with donor-level `GroupKFold` validation (`r = 0.97`, `MAE = 2.56` months at donor level) and `SHAP` feature attribution highlighting `Fth1`, `Csf1r`, `Notch2`, and `Gsn`.

## Setup

    uv sync
    uv run jupyter lab
