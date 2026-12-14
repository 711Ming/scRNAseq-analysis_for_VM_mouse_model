# -*- coding: utf-8 -*-
"""
Single-cell RNA sequencing analysis of a mouse model of Sturge-Weber syndrome (SWS).

Workflow
1. Load 10x matrices, filter and normalize counts, cluster cells, and identify markers.
2. Review markers, assign cell types, and extract endothelial cell (EC) subtypes.
3. Analyze EC markers, enrichment, cell cycle, arterial and venous scores, and signaling.
4. Compare tdTomato-positive ECs across conditions and estimate group likelihoods with MELD.
5. Analyze externally generated DESeq2 results when available.
6. Estimate RNA velocity from matched loom data.

Inputs
data/matrix/             One 10x matrix directory per sample
data/loom/               Optional loom files, one per sample
results/deseq2_results/  Optional DESeq2 tables

Outputs
results/                 AnnData objects, summary tables, and figures
"""

from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import anndata as ad
import matplotlib.pyplot as plt
from scipy import sparse

# ==================== 0. Configuration ====================
# Adjust paths to match your data layout. Output names are reused on each run.
ROOT = Path(__file__).resolve().parents[1]
MATRIX_DIR = ROOT / "data" / "matrix"
LOOM_DIR = ROOT / "data" / "loom"
DESEQ2_DIR = ROOT / "results" / "deseq2_results"
OUTPUT_DIR = ROOT / "results"
FIGURE_DIR = OUTPUT_DIR / "figures"

# These are the six 10x matrices loaded in the original notebook.
# The notebook left WT_2 and WT_3 commented out when loading matrices.
SAMPLES = [
    {"sample": "CM12_1", "matrix": "CM12_1", "group": "CM12", "condition": "CM"},
    {"sample": "CM12_2", "matrix": "CM12_2", "group": "CM12", "condition": "CM"},
    {"sample": "CM12_3", "matrix": "CM12_3", "group": "CM12", "condition": "CM"},
    {"sample": "CM28_1", "matrix": "CM28_1", "group": "CM28", "condition": "CM"},
    {"sample": "CM28_2", "matrix": "CM28_2", "group": "CM28", "condition": "CM"},
    {"sample": "WT_1", "matrix": "WT28", "group": "WT", "condition": "WT"},
]

# Map each cluster ID to a cell type after reviewing the markers.
# Use the exact labels in EC_TYPES for EC subtypes. The examples below are placeholders.
CLUSTER_TO_CELLTYPE = {
    # "0": "aEC",
    # "1": "vEC",
    # "2": "cEC",
    # "3": "Astrocyte",
}

EC_TYPES = ["aEC", "vEC", "cEC", "dEC"]

# Quality control, dimensionality reduction, and clustering parameters.
MIN_GENES_PER_CELL = 300
MIN_CELLS_PER_GENE = 50
MAX_GENES_PER_CELL = 4000
MAX_MT_PERCENT = 15
TARGET_SUM = 10000
N_TOP_HVG = 10000
N_NEIGHBORS = 100
N_PCS = 30
LOUVAIN_RESOLUTION = 1.0

# Look for <sample_id>.loom in data/loom/. This list is broader than SAMPLES.
LOOM_SAMPLES = [
    "CM12_1", "CM12_2", "CM12_3", "CM12_4",
    "CM28_1", "CM28_2", "WT_1", "WT_2", "WT_3",
]

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(FIGURE_DIR)
sc.settings.verbosity = 2


# Flatten a single gene's expression values, converting sparse input if necessary.
def to_dense_1d(x):
    if sparse.issparse(x):
        x = x.toarray()
    return np.asarray(x).reshape(-1)


# Keep only genes present in the selected expression matrix.
def available_genes(adata, genes, use_raw=True):
    gene_names = adata.raw.var_names if use_raw and adata.raw is not None else adata.var_names
    return [gene for gene in genes if gene in gene_names]


# Sum raw counts by biological sample to create a gene-by-sample matrix for DESeq2.
# Log-normalized values cannot substitute for raw counts.
def export_pseudobulk(adata, label):
    if "counts" not in adata.layers:
        warnings.warn(f"{label}: missing raw counts layer. Skipping pseudobulk export.")
        return
    if adata.n_obs == 0:
        return

    count_matrix = adata.layers["counts"]
    samples = adata.obs["sample"].astype(str).drop_duplicates().tolist()
    columns = {}
    for sample_id in samples:
        mask = adata.obs["sample"].astype(str).to_numpy() == sample_id
        summed = count_matrix[mask].sum(axis=0)
        if sparse.issparse(summed):
            summed = summed.toarray()
        columns[sample_id] = np.asarray(summed).reshape(-1)

    count_df = pd.DataFrame(columns, index=adata.var_names)
    count_df.index.name = "gene"
    count_df = count_df.round().astype("int64")
    count_df.to_csv(OUTPUT_DIR / f"{label}_pseudobulk_counts.csv")

    meta_cols = [col for col in ["sample", "group", "condition"] if col in adata.obs]
    adata.obs[meta_cols].drop_duplicates().set_index("sample").to_csv(
        OUTPUT_DIR / f"{label}_sample_info.csv"
    )


# Compare cell scores with two-sided Mann-Whitney U tests and Benjamini-Hochberg correction.
# These tests describe cell distributions. Biological inference requires independent samples.
def run_cell_level_pairwise_test(adata, score_col, label):
    from scipy.stats import mannwhitneyu
    from statsmodels.stats.multitest import multipletests

    comparisons = [("WT", "CM12"), ("WT", "CM28"), ("CM12", "CM28")]
    rows = []
    data = adata.obs[["group", score_col]].dropna()
    for group1, group2 in comparisons:
        x = data.loc[data["group"].astype(str) == group1, score_col].astype(float)
        y = data.loc[data["group"].astype(str) == group2, score_col].astype(float)
        if len(x) == 0 or len(y) == 0:
            continue
        stat, pvalue = mannwhitneyu(x, y, alternative="two-sided")
        rows.append({
            "score": score_col,
            "comparison": f"{group1}_vs_{group2}",
            "n_group1_cells": len(x),
            "n_group2_cells": len(y),
            "mean_group1": x.mean(),
            "mean_group2": y.mean(),
            "median_group1": x.median(),
            "median_group2": y.median(),
            "U_statistic": stat,
            "p_value": pvalue,
        })
    if rows:
        result = pd.DataFrame(rows)
        result["p_adj_BH"] = multipletests(result["p_value"], method="fdr_bh")[1]
        result.to_csv(OUTPUT_DIR / f"{label}_cell_level_tests.csv", index=False)


# Test for overrepresentation of GO biological processes and KEGG pathways.
def run_enrichment(gene_list, prefix):
    import gseapy as gp

    gene_list = list(pd.Series(gene_list).dropna().astype(str).unique())
    if not gene_list:
        return
    for gene_set, suffix in [
        ("GO_Biological_Process_2021", "GO_BP"),
        ("KEGG_2016", "KEGG"),
    ]:
        result = gp.enrichr(
            gene_list=gene_list,
            gene_sets=gene_set,
            organism="Mouse",
            cutoff=0.05,
            outdir=None,
        )
        result.res2d.to_csv(OUTPUT_DIR / f"{prefix}_{suffix}_enrichment.csv", index=False)


# ==================== 1. Preprocessing, quality control, and clustering ====================
# Load sample metadata, combine shared genes, and filter cells and genes.
# Preserve counts before normalization and clustering.
# Export QC summaries, UMAPs, candidate marker plots, and cluster marker tables.
def load_and_cluster():
    # 1.1 Append the sample ID to each barcode to distinguish cells across samples.
    sample_objects = []
    for item in SAMPLES:
        matrix_path = MATRIX_DIR / item["matrix"]
        sample = sc.read_10x_mtx(
            str(matrix_path),
            var_names="gene_symbols",
            make_unique=True,
        )
        sample.var_names_make_unique()
        sample.obs["sample"] = item["sample"]
        sample.obs["group"] = item["group"]
        sample.obs["condition"] = item["condition"]
        sample.obs_names = [f"{barcode}{item['sample']}" for barcode in sample.obs_names.astype(str)]
        sample_objects.append(sample)

    # 1.2 Combine samples in one AnnData object using the intersection of their genes.
    adata = ad.concat(sample_objects, join="inner", index_unique=None, merge="same")
    adata.obs_names_make_unique()
    adata.var_names_make_unique()

    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
    # The original notebook filtered on mitochondrial fraction and detected genes.
    # It did not include a Scrublet call. Document any separate doublet filtering.
    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )

    # 1.3 Summarize cells, detected genes, UMIs, and mitochondrial percentages by sample.
    qc = (
        adata.obs.groupby("sample", observed=True)
        .agg(
            n_cells=("sample", "size"),
            median_genes=("n_genes_by_counts", "median"),
            median_UMI=("total_counts", "median"),
            median_mt_percent=("pct_counts_mt", "median"),
        )
        .reset_index()
    )
    qc.to_csv(OUTPUT_DIR / "QC_summary_before_final_filter.csv", index=False)
    sc.pl.violin(
        adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.4,
        multi_panel=True,
        save="_QC.pdf",
    )

    keep = (
        (adata.obs["pct_counts_mt"] < MAX_MT_PERCENT)
        & (adata.obs["n_genes_by_counts"] < MAX_GENES_PER_CELL)
    )
    adata = adata[keep].copy()

    # 1.4 Preserve raw counts for pseudobulk export.
    adata.layers["counts"] = adata.X.copy()
    # 1.5 Normalize each cell to TARGET_SUM (default 10,000) and apply log1p.
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()

    # 1.6 Use highly variable genes for PCA, Harmony integration, and clustering.
    sc.pp.highly_variable_genes(
        adata,
        flavor="cell_ranger",
        n_top_genes=min(N_TOP_HVG, adata.n_vars),
    )
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.tl.pca(adata_hvg, svd_solver="arpack")
    sce.pp.harmony_integrate(adata_hvg, key="sample")

    n_neighbors = min(N_NEIGHBORS, max(2, adata_hvg.n_obs - 1))
    n_pcs = min(N_PCS, adata_hvg.obsm["X_pca_harmony"].shape[1])
    sc.pp.neighbors(
        adata_hvg,
        n_neighbors=n_neighbors,
        n_pcs=n_pcs,
        use_rep="X_pca_harmony",
    )
    sc.tl.umap(adata_hvg)
    sc.tl.louvain(
        adata_hvg,
        resolution=LOUVAIN_RESOLUTION,
        key_added="louvain_1.0",
    )

    adata.obs["louvain_1.0"] = adata_hvg.obs["louvain_1.0"].reindex(
        adata.obs_names
    ).astype("category")
    adata.obsm["X_umap"] = adata_hvg.obsm["X_umap"].copy()
    adata.obsm["X_pca_harmony"] = adata_hvg.obsm["X_pca_harmony"].copy()

    sc.tl.rank_genes_groups(
        adata,
        groupby="louvain_1.0",
        method="wilcoxon",
        tie_correct=True,
        use_raw=True,
    )
    sc.get.rank_genes_groups_df(adata, group=None).to_csv(
        OUTPUT_DIR / "cluster_marker_genes.csv",
        index=False,
    )

    marker_genes = [
        "Pecam1", "Cdh5", "Vwf", "Acta2", "Tagln", "Myh11",
        "Pdgfrb", "Rgs5", "Cspg4", "Des", "Kcnj8", "Abcc9",
        "Col1a1", "Col1a2", "Dcn", "Gfap", "Aqp4", "Pdgfra",
        "Plp1", "Mbp", "Tmem119", "Gpr34", "Ptprc",
    ]
    marker_genes = available_genes(adata, marker_genes)
    if marker_genes:
        sc.pl.umap(
            adata,
            color=marker_genes,
            ncols=4,
            frameon=False,
            save="_candidate_markers.pdf",
        )
        sc.pl.dotplot(
            adata,
            marker_genes,
            groupby="louvain_1.0",
            use_raw=True,
            standard_scale="var",
            save="_cluster_marker_dotplot.pdf",
        )

    adata.write_h5ad(OUTPUT_DIR / "all_cells_clustered.h5ad", compression="gzip")
    return adata


# ==================== 2. Cell type annotation ====================
# Review the marker table and plots before assigning labels to clusters.
# The original notebook did not include a complete cluster-to-cell-type mapping.
def annotate_cells(adata):
    clusters = set(adata.obs["louvain_1.0"].astype(str).unique())
    mapping = {str(key): value for key, value in CLUSTER_TO_CELLTYPE.items()}
    missing = sorted(clusters - set(mapping))
    if missing:
        raise SystemExit(
            "Use results/cluster_marker_genes.csv and the marker plots to fill in CLUSTER_TO_CELLTYPE. "
            f"Unannotated clusters: {missing}. Clustered cells saved to results/all_cells_clustered.h5ad."
        )

    adata.obs["cell_type_large"] = (
        adata.obs["louvain_1.0"].astype(str).map(mapping).astype("category")
    )
    adata.write_h5ad(OUTPUT_DIR / "all_cells_annotated.h5ad", compression="gzip")

    sc.pl.umap(
        adata,
        color=["cell_type_large", "group"],
        wspace=0.35,
        save="_cell_type_large.pdf",
    )

    counts = (
        adata.obs.groupby(["sample", "group", "condition", "cell_type_large"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    counts.to_csv(OUTPUT_DIR / "celltype_counts_by_sample.csv", index=False)
    pd.crosstab(adata.obs["group"], adata.obs["cell_type_large"]).to_csv(
        OUTPUT_DIR / "celltype_counts_by_group.csv"
    )
    return adata


# ==================== 3. tdTomato status ====================
# A positive cell has at least one raw tdTomato count.
# Assign Unknown if the gene or counts layer is missing.
def assign_tdTomato_status(adata):
    if "tdTomato" not in adata.var_names or "counts" not in adata.layers:
        adata.obs["tdTomato_status"] = "Unknown"
        adata.obs["tdTomato_pos"] = False
        return adata

    gene_index = adata.var_names.get_loc("tdTomato")
    counts = adata.layers["counts"][:, gene_index]
    expression = to_dense_1d(counts)
    status = np.where(expression > 0, "Positive", "Negative")
    adata.obs["tdTomato_status"] = pd.Categorical(
        status,
        categories=["Negative", "Positive", "Unknown"],
    )
    adata.obs["tdTomato_pos"] = adata.obs["tdTomato_status"].astype(str).eq("Positive")
    pd.crosstab(adata.obs["sample"], adata.obs["tdTomato_status"]).to_csv(
        OUTPUT_DIR / "tdTomato_by_sample.csv"
    )
    pd.crosstab(adata.obs["cell_type_large"], adata.obs["tdTomato_status"]).to_csv(
        OUTPUT_DIR / "tdTomato_by_celltype.csv"
    )
    sc.pl.umap(adata, color=["tdTomato_status", "cell_type_large"], save="_tdTomato.pdf")
    return adata


# ==================== 4. Exclude fECs and extract endothelial cells ====================
# Save all cells except those labeled fEC, then select the four EC subtypes.
# Count cells by sample and subtype.
def extract_cell_subsets(adata):
    adata = assign_tdTomato_status(adata)
    vascular = adata[~adata.obs["cell_type_large"].astype(str).isin(["fEC"])].copy()
    vascular.write_h5ad(OUTPUT_DIR / "vascular_cells_no_fEC.h5ad", compression="gzip")

    ec = vascular[vascular.obs["cell_type_large"].astype(str).isin(EC_TYPES)].copy()
    if ec.n_obs == 0:
        raise ValueError(f"No endothelial cells found. Check that the labels match {EC_TYPES}.")
    ec.write_h5ad(OUTPUT_DIR / "endothelial_cells.h5ad", compression="gzip")

    ec_counts = (
        ec.obs.groupby(["sample", "group", "condition", "cell_type_large"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    ec_counts.to_csv(OUTPUT_DIR / "EC_subtype_counts_by_sample.csv", index=False)
    return vascular, ec


# ==================== 5. Endothelial cell subtypes ====================
# 5.1 Inspect EC identity, arterial and venous markers, angiogenesis, and signaling.
# 5.2 Compare dECs with the remaining ECs and test upregulated markers for enrichment.
# 5.3 Score S and G2/M gene sets and summarize the fraction of proliferating cells.
# 5.4 Score venous identity in vECs and arterial identity in aECs.
# 5.5 Export pseudobulk counts for each EC subtype for use with DESeq2.
def analyze_endothelial_cells(ec):
    ec_markers = [
        "Pecam1", "Cdh5", "Vwf", "Slco1c1", "Cldn5", "Tjp1", "Mfsd2a",
        "Nr2f2", "Ephb4", "Nrp2", "Ackr1", "Emcn", "Bmp4", "Apln",
        "Efnb2", "Dll4", "Notch1", "Hey1", "Hey2", "Gja5", "Sox17", "Alk1",
        "Vegfa", "Vegfb", "Vegfc", "Kdr", "Flt1", "Angpt1", "Angpt2", "Tek", "Tie1", "Foxo1", "Ptprb",
        "Plcd1", "Plcb1", "Prkca", "Pik3r3", "Pik3ca", "Pik3r1", "Pdk1", "Akt1", "Rptor", "Mtor", "Eif4e", "Eif4ebp1",
        "Egfr", "Grb2", "Sos1", "Kras", "Braf", "Map2k1", "Mapk1", "Mapk3", "Fos", "Jun", "Egr1",
        "Mki67", "Top2a", "Mcm2", "Cdk1", "Birc5",
    ]
    ec_markers = available_genes(ec, ec_markers)
    if ec_markers:
        sc.pl.dotplot(
            ec,
            ec_markers,
            groupby=["cell_type_large", "group"],
            use_raw=True,
            standard_scale="var",
            save="_EC_marker_pathway_dotplot.pdf",
        )
        sc.pl.umap(
            ec,
            color=["Cdh5", "Slco1c1", "cell_type_large"],
            save="_EC_identity.pdf",
        )

    if "dEC" in ec.obs["cell_type_large"].astype(str).unique():
        sc.tl.rank_genes_groups(
            ec,
            groupby="cell_type_large",
            groups=["dEC"],
            reference="rest",
            method="wilcoxon",
            tie_correct=True,
            use_raw=True,
        )
        dec = sc.get.rank_genes_groups_df(ec, group="dEC")
        dec.to_csv(OUTPUT_DIR / "dEC_markers_all.csv", index=False)
        dec_up = dec[
            (dec["pvals_adj"] < 0.05)
            & (dec["logfoldchanges"] > 0.25)
        ].copy()
        dec_up.to_csv(OUTPUT_DIR / "dEC_markers_up.csv", index=False)
        try:
            run_enrichment(dec_up["names"].tolist(), "dEC_up")
        except Exception as exc:
            warnings.warn(f"Enrichment analysis for dEC markers failed: {exc}")

    s_genes = [
        "Mcm5", "Pcna", "Tyms", "Fen1", "Mcm2", "Mcm4", "Rrm1", "Ung",
        "Gins2", "Mcm6", "Cdca7", "Dtl", "Prim1", "Uhrf1", "Hells", "Rfc2",
        "Rpa2", "Nasp", "Rad51ap1", "Gmnn", "Wdr76", "Slbp", "Ccne2", "Ubr7",
        "Pold3", "Msh2", "Atad2", "Rad51", "Rrm2", "Cdc45", "Cdc6", "Exo1",
        "Tipin", "Dscc1", "Blm", "Casp8ap2", "Usp1", "Clspn", "Pola1", "Chaf1b",
        "Brip1", "E2f8",
    ]
    g2m_genes = [
        "Hmgb2", "Cdk1", "Nusap1", "Ube2c", "Birc5", "Tpx2", "Top2a", "Ndc80",
        "Cks2", "Nuf2", "Cks1b", "Mki67", "Tmpo", "Cenpf", "Tacc3", "Smc4",
        "Ccnb2", "Ckap2l", "Ckap2", "Aurkb", "Bub1", "Kif11", "Anln", "Lbr",
        "Cenpe", "Ctcf", "Nek2", "G2e3", "Gas2l3", "Cbx5", "Cenpa",
    ]
    s_genes = available_genes(ec, s_genes, use_raw=False)
    g2m_genes = available_genes(ec, g2m_genes, use_raw=False)
    if s_genes and g2m_genes:
        sc.tl.score_genes(ec, gene_list=s_genes, score_name="S_phase_score", use_raw=False)
        sc.tl.score_genes(ec, gene_list=g2m_genes, score_name="G2M_phase_score", use_raw=False)
        ec.obs["CellCyclePhase"] = [
            "Quiescent" if (s + g2m) < 0.2 else "Proliferating"
            for s, g2m in zip(ec.obs["S_phase_score"], ec.obs["G2M_phase_score"])
        ]
        ec.obs["CellCyclePhase"] = pd.Categorical(
            ec.obs["CellCyclePhase"],
            categories=["Quiescent", "Proliferating"],
        )
        phase_summary = (
            ec.obs.groupby(["group", "cell_type_large", "CellCyclePhase"], observed=True)
            .size()
            .unstack(fill_value=0)
            .reset_index()
        )
        for column in ["Quiescent", "Proliferating"]:
            if column not in phase_summary:
                phase_summary[column] = 0
        denominator = phase_summary["Quiescent"] + phase_summary["Proliferating"]
        phase_summary["Proliferating_ratio"] = np.divide(
            phase_summary["Proliferating"],
            denominator,
            out=np.full(len(phase_summary), np.nan),
            where=denominator.to_numpy() > 0,
        )
        phase_summary.to_csv(OUTPUT_DIR / "EC_proliferation_summary.csv", index=False)
        sc.pl.umap(ec, color=["CellCyclePhase", "group"], save="_EC_cell_cycle.pdf")

    venous_genes = ["Nr2f2", "Ephb4", "Nrp2", "Ackr1", "Emcn", "Bmp4", "Alk3", "Apln"]
    arterial_genes = ["Efnb2", "Dll4", "Notch1", "Hey1", "Hey2", "Gja5", "Sox17", "Alk1"]
    if "vEC" in ec.obs["cell_type_large"].astype(str).unique():
        vec = ec[ec.obs["cell_type_large"].astype(str) == "vEC"].copy()
        genes = available_genes(vec, venous_genes, use_raw=False)
        if genes:
            sc.tl.score_genes(vec, gene_list=genes, score_name="venous_score", ctrl_size=50, use_raw=False)
            ec.obs.loc[vec.obs_names, "venous_score"] = vec.obs["venous_score"].to_numpy()
            run_cell_level_pairwise_test(vec, "venous_score", "vEC_venous_score")
    if "aEC" in ec.obs["cell_type_large"].astype(str).unique():
        aec = ec[ec.obs["cell_type_large"].astype(str) == "aEC"].copy()
        genes = available_genes(aec, arterial_genes, use_raw=False)
        if genes:
            sc.tl.score_genes(aec, gene_list=genes, score_name="arterial_score", ctrl_size=50, use_raw=False)
            ec.obs.loc[aec.obs_names, "arterial_score"] = aec.obs["arterial_score"].to_numpy()
            run_cell_level_pairwise_test(aec, "arterial_score", "aEC_arterial_score")

    score_columns = [col for col in ["venous_score", "arterial_score"] if col in ec.obs]
    if score_columns:
        ec.obs[["sample", "group", "condition", "cell_type_large"] + score_columns].groupby(
            ["sample", "group", "condition", "cell_type_large"], observed=True
        ).mean(numeric_only=True).reset_index().to_csv(
            OUTPUT_DIR / "EC_arterial_venous_scores_by_sample.csv", index=False
        )

    for cell_type in EC_TYPES:
        export_pseudobulk(
            ec[ec.obs["cell_type_large"].astype(str) == cell_type].copy(),
            f"{cell_type}_EC",
        )

    ec.write_h5ad(OUTPUT_DIR / "endothelial_cells_analyzed.h5ad", compression="gzip")
    return ec


# ==================== 6. Signaling and angiogenesis ====================
# Plot PI3K-AKT-mTOR, MAPK, VEGF, and ANGPT-TIE genes by EC subtype and group.
# Summarize mean expression and detection rates for selected angiogenesis genes.
def analyze_pathway_and_angiogenesis(ec):
    pathway_sets = {
        "PI3K_AKT_mTOR": [
            "Plcd1", "Plcb1", "Prkca", "Pik3r3", "Pik3ca", "Pik3r1",
            "Pdk1", "Akt1", "Rptor", "Mtor", "Eif4e", "Eif4ebp1",
            "Vegfa", "Angpt2",
        ],
        "MAPK": [
            "Egfr", "Grb2", "Sos1", "Kras", "Braf", "Map2k1",
            "Mapk1", "Mapk3", "Fos", "Jun", "Egr1",
        ],
        "VEGF": ["Vegfa", "Vegfb", "Vegfc", "Kdr", "Flt1", "Nrp1", "Nrp2"],
        "ANGPT_TIE": ["Angpt1", "Angpt2", "Tek", "Tie1", "Foxo1", "Ptprb"],
    }

    for set_name, genes in pathway_sets.items():
        genes_use = available_genes(ec, genes, use_raw=True)
        if not genes_use:
            continue
        sc.pl.dotplot(
            ec,
            genes_use,
            groupby=["cell_type_large", "group"],
            use_raw=True,
            standard_scale="var",
            save=f"_{set_name}_dotplot.pdf",
        )

    target_genes = ["Angpt1", "Angpt2", "Tek", "Tie1", "Foxo1", "Ptprb"]
    target_genes = available_genes(ec, target_genes, use_raw=False)
    if not target_genes:
        return

    # X contains log-normalized values. Positive values indicate detection.
    expr = ec[:, target_genes].X
    if sparse.issparse(expr):
        expr = expr.toarray()
    expr_df = pd.DataFrame(expr, index=ec.obs_names, columns=target_genes)
    expr_df["sample"] = ec.obs["sample"].astype(str).values
    expr_df["group"] = ec.obs["group"].astype(str).values
    expr_df["cell_type_large"] = ec.obs["cell_type_large"].astype(str).values

    summary_rows = []
    for (cell_type, group), sub in expr_df.groupby(
        ["cell_type_large", "group"], observed=True
    ):
        for gene in target_genes:
            values = sub[gene].astype(float)
            summary_rows.append({
                "cell_type_large": cell_type,
                "group": group,
                "gene": gene,
                "mean_expression": values.mean(),
                "positive_cell_ratio": (values > 0).mean(),
                "n_cells": len(values),
            })
    pd.DataFrame(summary_rows).to_csv(
        OUTPUT_DIR / "EC_angiogenic_gene_expression_summary.csv",
        index=False,
    )

    # Save cell-level values for plotting or aggregation by sample.
    expr_df.to_csv(OUTPUT_DIR / "EC_angiogenic_gene_expression_by_cell.csv")

    # Compare response genes such as Lrg1, Tek, and Vegfc by EC subtype and condition.
    response_genes = [
        "Lrg1", "Tek", "Vegfc", "Klf2", "Fn1",
        "Igfbp3", "Egfl7", "Mgp", "Mmrn2", "Angpt2",
    ]
    response_genes = available_genes(ec, response_genes, use_raw=False)
    ec_sub = ec[
        ec.obs["cell_type_large"].astype(str).isin(["aEC", "vEC"])
    ].copy()
    if response_genes and ec_sub.n_obs > 0:
        ec_sub.obs["celltype_condition"] = (
            ec_sub.obs["cell_type_large"].astype(str)
            + "_"
            + ec_sub.obs["condition"].astype(str)
        )
        sc.pl.violin(
            ec_sub,
            keys=response_genes,
            groupby="celltype_condition",
            rotation=90,
            stripplot=False,
            save="_aEC_vEC_response_genes.pdf",
        )
        response_expr = ec_sub[:, response_genes].X
        if sparse.issparse(response_expr):
            response_expr = response_expr.toarray()
        response_df = pd.DataFrame(
            response_expr,
            index=ec_sub.obs_names,
            columns=response_genes,
        )
        response_df["sample"] = ec_sub.obs["sample"].astype(str).values
        response_df["condition"] = ec_sub.obs["condition"].astype(str).values
        response_df["cell_type_large"] = ec_sub.obs["cell_type_large"].astype(str).values
        response_df.to_csv(
            OUTPUT_DIR / "aEC_vEC_response_gene_expression_by_cell.csv"
        )





# ==================== 7. tdTomato-positive endothelial cells ====================
# Count positive ECs by condition and subtype. Compare CM with WT in positive ECs,
# then compare the responses of the aEC and vEC subsets.
def analyze_tdTomato(ec):
    if "tdTomato_status" not in ec.obs:
        return
    positive = ec[ec.obs["tdTomato_status"].astype(str) == "Positive"].copy()
    if positive.n_obs == 0:
        return

    pd.crosstab(positive.obs["condition"], positive.obs["cell_type_large"]).to_csv(
        OUTPUT_DIR / "tdTomato_positive_EC_by_condition.csv"
    )
    export_pseudobulk(positive, "tdTomato_positive_EC")

    if positive.obs["condition"].astype(str).nunique() >= 2:
        sc.tl.rank_genes_groups(
            positive,
            groupby="condition",
            groups=["CM"],
            reference="WT",
            method="wilcoxon",
            tie_correct=True,
            use_raw=True,
        )
        deg = sc.get.rank_genes_groups_df(positive, group="CM")
        deg.to_csv(OUTPUT_DIR / "tdTomato_positive_EC_CM_vs_WT_DEG.csv", index=False)

        try:
            import gseapy as gp
            ranked = deg[["names", "scores"]].dropna().drop_duplicates("names")
            if len(ranked):
                ranked.columns = ["gene", "score"]
                prerank = gp.prerank(
                    rnk=ranked,
                    gene_sets="GO_Biological_Process_2021",
                    permutation_num=1000,
                    min_size=10,
                    max_size=300,
                    outdir=None,
                )
                prerank.res2d.to_csv(OUTPUT_DIR / "tdTomato_positive_EC_CM_vs_WT_GSEA.csv", index=False)
            sig = deg[deg["pvals_adj"] < 0.05]
            run_enrichment(sig.loc[sig["logfoldchanges"] > 0, "names"], "tdTomato_positive_EC_up")
            run_enrichment(sig.loc[sig["logfoldchanges"] < 0, "names"], "tdTomato_positive_EC_down")
        except Exception as exc:
            warnings.warn(f"Enrichment analysis for tdTomato-positive ECs failed: {exc}")

    subtype_results = {}
    for cell_type in ["aEC", "vEC"]:
        subset = positive[positive.obs["cell_type_large"].astype(str) == cell_type].copy()
        if subset.n_obs == 0 or subset.obs["condition"].astype(str).nunique() < 2:
            continue
        sc.tl.rank_genes_groups(
            subset,
            groupby="condition",
            groups=["CM"],
            reference="WT",
            method="wilcoxon",
            tie_correct=True,
            use_raw=True,
        )
        result = sc.get.rank_genes_groups_df(subset, group="CM")
        result.to_csv(OUTPUT_DIR / f"tdTomato_positive_{cell_type}_CM_vs_WT_DEG.csv", index=False)
        subtype_results[cell_type] = result

    if "aEC" in subtype_results and "vEC" in subtype_results:
        a = subtype_results["aEC"][["names", "logfoldchanges", "pvals_adj"]].rename(
            columns={"logfoldchanges": "logFC_aEC", "pvals_adj": "padj_aEC"}
        )
        v = subtype_results["vEC"][["names", "logfoldchanges", "pvals_adj"]].rename(
            columns={"logfoldchanges": "logFC_vEC", "pvals_adj": "padj_vEC"}
        )
        comparison = a.merge(v, on="names", how="outer")
        comparison["delta_logFC_vEC_minus_aEC"] = comparison["logFC_vEC"] - comparison["logFC_aEC"]
        comparison.sort_values("delta_logFC_vEC_minus_aEC", ascending=False).to_csv(
            OUTPUT_DIR / "tdTomato_positive_aEC_vEC_response_comparison.csv",
            index=False,
        )

        both = positive[positive.obs["cell_type_large"].astype(str).isin(["aEC", "vEC"])].copy()
        def mean_expression(mask):
            x = both[mask].X
            if sparse.issparse(x):
                return np.asarray(x.mean(axis=0)).reshape(-1)
            return np.asarray(x).mean(axis=0)
        masks = {
            "CM_vEC": (both.obs["condition"].astype(str) == "CM") & (both.obs["cell_type_large"].astype(str) == "vEC"),
            "WT_vEC": (both.obs["condition"].astype(str) == "WT") & (both.obs["cell_type_large"].astype(str) == "vEC"),
            "CM_aEC": (both.obs["condition"].astype(str) == "CM") & (both.obs["cell_type_large"].astype(str) == "aEC"),
            "WT_aEC": (both.obs["condition"].astype(str) == "WT") & (both.obs["cell_type_large"].astype(str) == "aEC"),
        }
        if all(mask.sum() > 0 for mask in masks.values()):
            logfc_v = mean_expression(masks["CM_vEC"]) - mean_expression(masks["WT_vEC"])
            logfc_a = mean_expression(masks["CM_aEC"]) - mean_expression(masks["WT_aEC"])
            delta = pd.DataFrame({
                "gene": both.var_names,
                "logFC_vEC_CM_minus_WT": logfc_v,
                "logFC_aEC_CM_minus_WT": logfc_a,
                "delta_vEC_minus_aEC": logfc_v - logfc_a,
            }).sort_values("delta_vEC_minus_aEC", ascending=False)
            delta.to_csv(OUTPUT_DIR / "tdTomato_positive_aEC_vEC_delta_response.csv", index=False)
            try:
                import gseapy as gp
                ranking = delta[["gene", "delta_vEC_minus_aEC"]].dropna()
                prerank = gp.prerank(
                    rnk=ranking,
                    gene_sets="GO_Biological_Process_2021",
                    permutation_num=1000,
                    min_size=10,
                    max_size=300,
                    outdir=None,
                )
                prerank.res2d.to_csv(OUTPUT_DIR / "tdTomato_positive_aEC_vEC_delta_GSEA.csv", index=False)
            except Exception as exc:
                warnings.warn(f"GSEA for the difference in aEC and vEC responses failed: {exc}")




# ==================== 8. MELD group likelihoods ====================
# Exclude dECs and compare CM12 with WT and CM28 with CM12.
# Combine endothelial GO genes, when available, with the specified gene lists.
# Estimate group likelihoods per cell and report means by EC subtype and group.

def run_meld(ec):
    try:
        import meld
        import gseapy as gp
    except ImportError:
        return

    # Genes associated with inflammation, endothelial dysfunction, and angiogenesis.
    inflammation_genes = [
        "Icam1", "Vcam1", "Sele", "Selp", "Ccl2", "Cxcl1", "Cxcl8", "Cxcl10", "Cxcl12", "Il1b",
        "Il6", "Tnf", "Tnfaip3", "Nfkb1", "Rela", "Relb", "Stat1", "Stat3", "Irf1", "Nos2",
        "Ptgs2", "Tlr2", "Tlr4", "Tlr6", "Tlr7", "Traf1", "Traf6", "Birc3", "Casp1", "Casp4",
        "Casp8", "Ccl5", "Ccr1", "Ccr5", "Cxcr4", "Cxcr2", "Cd14", "Cd40", "Cd44", "Cd86",
        "Myd88", "Nlrp3", "Socs3", "Gbp2", "Ifngr1", "Ifngr2",
    ]
    dysfunction_genes = [
        "Nos3", "Edn1", "Vcam1", "Icam1", "Sele", "Thbd", "Ptgs2", "Hmox1", "Cav1", "Klf2",
        "Klf4", "Angpt2", "Tek", "Cdh5", "Vwf", "Fn1", "Cldn5", "Ocln", "F11r", "Aqp1",
        "Nox4", "Acvrl1", "Eng", "Tie1", "Itga5", "Itgb3", "Itgav", "Rhoj", "Rock2", "Mapk14",
        "Pecam1", "Vcl", "Src", "Akt1", "Sirt1", "Dpp4", "Pdgfb", "Ece1", "Smad6", "Tgfbr2",
    ]
    angiogenesis_genes = [
        "Vegfa", "Vegfb", "Vegfc", "Kdr", "Flt1", "Angpt1", "Angpt2", "Tek", "Dll4", "Notch1",
        "Fgf2", "Fgfr1", "Fgfr2", "Fgfr3", "Cd34", "Pecam1", "Cdh5", "Itgb1", "Nrp1", "Nrp2",
        "Hif1a", "Hif3a", "Ptk2", "Robo4", "Efnb2", "Ephb4", "Tie1", "Mmp2", "Mmp9", "Mmp14",
        "Mmp19", "S1pr1", "Cxcr4", "Slit2", "Plxnd1", "Apln", "Apj", "Il8", "Bmp4", "Bmp2",
        "Timp2", "Timp3", "Col4a1", "Col18a1", "Esm1", "Adm", "Tgfb1", "Sox17", "Ets1", "Spred1",
    ]

    try:
        go_library = gp.get_library(name="GO_Biological_Process_2023", organism="Mouse")
        endothelial_genes = set()
        for term, genes in go_library.items():
            if "endothelial" in term.lower():
                endothelial_genes.update(str(g).capitalize() for g in genes)
        combined = endothelial_genes | set(dysfunction_genes + inflammation_genes + angiogenesis_genes)
    except Exception:
        combined = set(dysfunction_genes + inflammation_genes + angiogenesis_genes)

    ec_filter = ec[~ec.obs["cell_type_large"].astype(str).isin(["dEC"])].copy()
    comparisons = [("CM12", "WT", "CM12_vs_WT"), ("CM28", "CM12", "CM28_vs_CM12")]
    for case, control, label in comparisons:
        subset = ec_filter[ec_filter.obs["group"].astype(str).isin([case, control])].copy()
        if subset.n_obs == 0 or subset.obs["group"].astype(str).nunique() < 2:
            continue
        genes = [gene for gene in combined if gene in subset.var_names]
        if len(genes) < 2:
            continue
        density = meld.MELD().fit_transform(subset[:, genes].X, subset.obs["group"].astype(str))
        likelihood = meld.utils.normalize_densities(density)
        case_score = likelihood[case]
        subset.obs[f"{case}_MELD"] = np.asarray(case_score)
        summary = (
            subset.obs.groupby(["cell_type_large", "group"], observed=True)[f"{case}_MELD"]
            .mean().reset_index()
        )
        summary.to_csv(OUTPUT_DIR / f"MELD_{label}_by_celltype.csv", index=False)




# ==================== 9. Enrichment analysis of DESeq2 results ====================
# The notebook exported pseudobulk counts and analyzed DESeq2 output.
# Run DESeq2 separately in R and provide one CSV file per comparison.
# Required fields are gene_name (or gene), log2FoldChange, pvalue, and baseMean.
def analyze_deseq2_results():
    if not DESEQ2_DIR.exists():
        warnings.warn(
            f"DESeq2 results directory not found: {DESEQ2_DIR}. "
            "Run DESeq2 separately on the pseudobulk counts and place its result tables there."
        )
        return

    result_files = sorted(DESEQ2_DIR.glob("*DESeq2*.csv"))
    if not result_files:
        warnings.warn(f"No files matching *DESeq2*.csv in {DESEQ2_DIR}.")
        return

    import gseapy as gp

    for file_path in result_files:
        deg = pd.read_csv(file_path)
        gene_col = "gene_name" if "gene_name" in deg.columns else (
            "gene" if "gene" in deg.columns else None
        )
        required = {"log2FoldChange", "pvalue", "baseMean"}
        if gene_col is None or not required.issubset(deg.columns):
            warnings.warn(f"Skipping {file_path.name} because required columns are missing.")
            continue

        deg = deg.dropna(subset=[gene_col, "log2FoldChange", "pvalue"]).copy()
        deg[gene_col] = deg[gene_col].astype(str)
        sig = deg[(deg["pvalue"] < 0.05) & (deg["baseMean"] >= 5)].copy()
        up = sig.loc[sig["log2FoldChange"] > 0, gene_col].dropna().unique().tolist()
        down = sig.loc[sig["log2FoldChange"] < 0, gene_col].dropna().unique().tolist()

        for gene_list, direction in [(up, "up"), (down, "down")]:
            if not gene_list:
                continue
            for library, library_name in [
                ("GO_Biological_Process_2021", "GO_BP"),
                ("KEGG_2016", "KEGG"),
            ]:
                try:
                    enrichment = gp.enrichr(
                        gene_list=gene_list,
                        gene_sets=library,
                        organism="Mouse",
                        cutoff=0.05,
                        outdir=None,
                    )
                    enrichment.res2d.to_csv(
                        OUTPUT_DIR / f"{file_path.stem}_{direction}_{library_name}_enrichment.csv",
                        index=False,
                    )
                except Exception as exc:
                    warnings.warn(
                        f"{file_path.name}: enrichment for {direction}regulated genes failed in {library_name}: {exc}"
                    )

        # Rank all usable genes by log2 fold change for GSEA, regardless of significance.
        ranked = deg[[gene_col, "log2FoldChange"]].dropna().drop_duplicates(gene_col)
        ranked = ranked.sort_values("log2FoldChange", ascending=False)
        if len(ranked) >= 10:
            ranked.columns = ["gene", "score"]
            try:
                prerank = gp.prerank(
                    rnk=ranked,
                    gene_sets="GO_Biological_Process_2021",
                    permutation_num=1000,
                    min_size=10,
                    max_size=300,
                    seed=42,
                    outdir=None,
                    verbose=False,
                )
                prerank.res2d.to_csv(
                    OUTPUT_DIR / f"{file_path.stem}_GSEA.csv",
                    index=False,
                )
            except Exception as exc:
                warnings.warn(f"GSEA failed for {file_path.name}: {exc}")




# ==================== 10. RNA velocity ====================
# Match loom layers to ECs by cell and gene, then estimate RNA velocity.
# Compute the velocity graph and visualize the flow on the UMAP embedding.
# The original notebook did not call recover_dynamics or latent_time.
def run_velocity(ec):
    try:
        import scvelo as scv
    except ImportError:
        return

    # 10.1 Load available loom files and append sample IDs.
    loom_adatas = []
    for sample_id in LOOM_SAMPLES:
        loom_path = LOOM_DIR / f"{sample_id}.loom"
        if not loom_path.exists():
            continue
        loom = scv.read(str(loom_path), cache=True)
        loom.obs["sample"] = sample_id
        loom.obs_names = [f"{cell}{sample_id}" for cell in loom.obs_names.astype(str)]
        loom.var_names_make_unique()
        loom_adatas.append(loom)
    if not loom_adatas:
        return

    # 10.2 Merge loom data and identify cells and genes shared with the EC object.
    merged_loom = ad.concat(
        loom_adatas,
        join="outer",
        label="loom_batch",
        fill_value=0,
    )
    merged_loom.obs_names = [
        name.split(":")[-1].replace("x", "").replace("X", "")
        for name in merged_loom.obs_names.astype(str)
    ]
    merged_loom.obs_names_make_unique()
    ec.obs_names_make_unique()
    common_cells = ec.obs_names.intersection(merged_loom.obs_names)
    if len(common_cells) == 0:
        warnings.warn("No cells match between the loom and EC data. Skipping RNA velocity.")
        return
    common_genes = ec.var_names.intersection(merged_loom.var_names)
    if len(common_genes) == 0:
        warnings.warn("No genes match between the loom and EC data. Skipping RNA velocity.")
        return

    ec_velocity = ec[common_cells, common_genes].copy()
    loom_aligned = merged_loom[ec_velocity.obs_names, common_genes].copy()
    for layer in ["spliced", "unspliced", "ambiguous"]:
        if layer in loom_aligned.layers:
            ec_velocity.layers[layer] = loom_aligned.layers[layer].copy()

    # 10.3 Filter and normalize matched spliced and unspliced counts, then compute moments.
    scv.pp.filter_and_normalize(ec_velocity)
    scv.pp.moments(ec_velocity)
    # 10.4 Estimate velocities, build the transition graph, and plot UMAP streamlines.
    scv.tl.velocity(ec_velocity)
    scv.tl.velocity_graph(ec_velocity)
    if "X_umap" in ec_velocity.obsm:
        scv.pl.velocity_embedding_stream(
            ec_velocity,
            basis="umap",
            color="cell_type_large",
            save="_RNA_velocity.pdf",
        )
    ec_velocity.write_h5ad(OUTPUT_DIR / "endothelial_velocity.h5ad", compression="gzip")




# ==================== 11. Main workflow ====================
# Cluster and annotate cells, extract ECs, and run downstream analyses.
# If annotations are incomplete, stop after saving the clustered object and markers.
def main():
    adata = load_and_cluster()
    adata = annotate_cells(adata)
    _, ec = extract_cell_subsets(adata)
    ec = analyze_endothelial_cells(ec)
    analyze_pathway_and_angiogenesis(ec)
    analyze_tdTomato(ec)
    run_meld(ec)
    analyze_deseq2_results()
    run_velocity(ec)


if __name__ == "__main__":
    main()
