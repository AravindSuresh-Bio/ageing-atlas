#!/usr/bin/env python3
"""Aggregate Salmon quant.sf outputs, harmonize across studies with pyComBat,
score SenMayo senescence enrichment, and generate validation plots.
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import anndata as ad
import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from combat.pycombat import pycombat
from scipy import stats

# Official MSigDB SAUL_SEN_MAYO human senescence gene set (124 HGNC symbols)
SENMAYO_GENES = [
    "ACVR1B", "ANG", "ANGPT1", "ANGPTL4", "AREG", "AXL", "BEX3", "BMP2", "BMP6",
    "C3", "CCL1", "CCL13", "CCL16", "CCL2", "CCL20", "CCL24", "CCL26", "CCL3",
    "CCL4", "CCL5", "CCL7", "CCL8", "CD55", "CD9", "CSF1", "CSF2", "CSF2RB",
    "CST4", "CTNNB1", "CTSB", "CXCL1", "CXCL10", "CXCL12", "CXCL16", "CXCL2",
    "CXCL3", "CXCL8", "CXCR2", "DKK1", "EDN1", "EGF", "EGFR", "EREG", "ESM1",
    "ETS2", "FAS", "FGF1", "FGF2", "FGF7", "GDF15", "GEM", "GMFG", "HGF",
    "HMGB1", "ICAM1", "ICAM3", "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "IGFBP4",
    "IGFBP5", "IGFBP6", "IGFBP7", "IL10", "IL13", "IL15", "IL18", "IL1A",
    "IL1B", "IL2", "IL32", "IL6", "IL6ST", "IL7", "INHA", "IQGAP2", "ITGA2",
    "ITPKA", "JUN", "KITLG", "LCP1", "MIF", "MMP1", "MMP10", "MMP12", "MMP13",
    "MMP14", "MMP2", "MMP3", "MMP9", "NAP1L4", "NRG1", "PAPPA", "PECAM1",
    "PGF", "PIGF", "PLAT", "PLAU", "PLAUR", "PTBP1", "PTGER2", "PTGES",
    "RPS6KA5", "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4", "SERPINE1",
    "SERPINE2", "SPP1", "SPX", "TIMP2", "TNF", "TNFRSF10C", "TNFRSF11B",
    "TNFRSF1A", "TNFRSF1B", "TUBGCP2", "VEGFA", "VEGFC", "VGF", "WNT16",
    "WNT2",
]

CANONICAL_BIOMARKERS = [
    "CDKN2A", "CDKN1A", "GDF15", "MMP3", "SERPINE1",
    "IL6", "CCL2", "IGFBP3", "IGFBP7", "LMNB1",
]

FEMALE_SEX_MARKER = "XIST"
MALE_SEX_MARKERS = ["RPS4Y1", "DDX3Y"]


def parse_gtf_tx2gene(gtf_path: Path) -> pd.DataFrame:
    """Parse transcript-to-gene mapping from a GENCODE GTF (plain or .gz)."""
    opener = gzip.open if gtf_path.suffix == ".gz" else open
    tx_re = re.compile(r'transcript_id "([^"]+)"')
    gid_re = re.compile(r'gene_id "([^"]+)"')
    gname_re = re.compile(r'gene_name "([^"]+)"')
    gtype_re = re.compile(r'gene_type "([^"]+)"')

    rows: list[tuple[str, str, str, str]] = []
    seen: set[str] = set()
    with opener(gtf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != "transcript":
                continue
            attrs = fields[8]
            tx_m = tx_re.search(attrs)
            gid_m = gid_re.search(attrs)
            if not tx_m or not gid_m:
                continue
            tx_id = tx_m.group(1)
            if tx_id in seen:
                continue
            seen.add(tx_id)
            gene_id = gid_m.group(1)
            gname_m = gname_re.search(attrs)
            gtype_m = gtype_re.search(attrs)
            rows.append(
                (
                    tx_id,
                    gene_id,
                    gname_m.group(1) if gname_m else gene_id,
                    gtype_m.group(1) if gtype_m else "unknown",
                )
            )
    return pd.DataFrame(rows, columns=["transcript_id", "gene_id", "gene_symbol", "gene_type"])


def parse_gencode_quant_headers(quant_path: Path) -> pd.DataFrame:
    """Fallback tx2gene parser from GENCODE pipe-delimited Salmon Name column."""
    qdf = pd.read_csv(quant_path, sep="\t", usecols=["Name"])
    rows: list[tuple[str, str, str, str]] = []
    for full_name in qdf["Name"].astype(str):
        parts = full_name.split("|")
        tx_id = parts[0]
        gene_id = parts[1] if len(parts) > 1 else tx_id
        gene_symbol = parts[5] if len(parts) > 5 else gene_id
        gene_type = parts[7] if len(parts) > 7 else "unknown"
        rows.append((full_name, gene_id, gene_symbol, gene_type))
    return pd.DataFrame(rows, columns=["transcript_id", "gene_id", "gene_symbol", "gene_type"])


def aggregate_salmon_quants(
    samples_df: pd.DataFrame,
    salmon_dir: Path,
    gtf_path: Path | None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Aggregate transcript-level quant.sf files to gene-level counts and TPMs."""
    available_runs: list[str] = []
    quant_paths: dict[str, Path] = {}
    for run_id in samples_df["run_accession"]:
        qpath = salmon_dir / run_id / "quant.sf"
        if qpath.exists():
            available_runs.append(run_id)
            quant_paths[run_id] = qpath

    if not available_runs:
        raise FileNotFoundError(f"No quant.sf files found under {salmon_dir}")

    meta = samples_df[samples_df["run_accession"].isin(available_runs)].copy()
    meta = meta.set_index("run_accession").loc[available_runs]

    first_q = pd.read_csv(quant_paths[available_runs[0]], sep="\t", usecols=["Name"])
    sample_tx_names = first_q["Name"].astype(str)
    has_pipe = sample_tx_names.str.contains(r"\|", regex=True).all()

    if gtf_path is not None and gtf_path.exists():
        tx2gene = parse_gtf_tx2gene(gtf_path)
        if has_pipe:
            # Map GENCODE pipe-delimited Name (ENST...|ENSG...|...) by its leading ENST ID
            tx2gene_lookup = tx2gene.set_index("transcript_id")
            base_tx = sample_tx_names.str.split("|").str[0]
            tx_map = pd.DataFrame({"Name": sample_tx_names, "transcript_id": base_tx}).merge(
                tx2gene_lookup.reset_index(), on="transcript_id", how="left"
            )
            tx_map["gene_id"] = tx_map["gene_id"].fillna(sample_tx_names.str.split("|").str[1])
            tx_map["gene_symbol"] = tx_map["gene_symbol"].fillna(sample_tx_names.str.split("|").str[5])
            tx_map["gene_type"] = tx_map["gene_type"].fillna("unknown")
        else:
            tx_map = pd.DataFrame({"Name": sample_tx_names, "transcript_id": sample_tx_names}).merge(
                tx2gene, on="transcript_id", how="left"
            )
            tx_map["gene_id"] = tx_map["gene_id"].fillna(tx_map["Name"])
            tx_map["gene_symbol"] = tx_map["gene_symbol"].fillna(tx_map["gene_id"])
            tx_map["gene_type"] = tx_map["gene_type"].fillna("unknown")
    elif has_pipe:
        tx_map = parse_gencode_quant_headers(quant_paths[available_runs[0]]).rename(
            columns={"transcript_id": "Name"}
        )
    else:
        raise FileNotFoundError("A GENCODE GTF file is required when quant.sf uses bare transcript IDs.")

    tx_to_gid = tx_map.set_index("Name")["gene_id"]
    gene_annot = (
        tx_map[["gene_id", "gene_symbol", "gene_type"]]
        .drop_duplicates(subset=["gene_id"])
        .set_index("gene_id")
    )

    counts_cols: dict[str, pd.Series] = {}
    tpm_cols: dict[str, pd.Series] = {}
    for run_id in available_runs:
        qdf = pd.read_csv(quant_paths[run_id], sep="\t", usecols=["Name", "TPM", "NumReads"])
        qdf["gene_id"] = qdf["Name"].map(tx_to_gid)
        grouped = qdf.groupby("gene_id", sort=False)[["NumReads", "TPM"]].sum()
        counts_cols[run_id] = grouped["NumReads"]
        tpm_cols[run_id] = grouped["TPM"]

    gene_counts = pd.DataFrame(counts_cols).fillna(0.0)
    gene_tpm = pd.DataFrame(tpm_cols).fillna(0.0)
    gene_annot = gene_annot.reindex(gene_counts.index)
    return gene_counts, gene_tpm, gene_annot, meta


def build_covariate_matrix(meta: pd.DataFrame) -> pd.DataFrame | None:
    """Construct full-rank biological covariate matrix preserving age, sex, and tissue."""
    cov_parts: list[pd.DataFrame] = []

    age = pd.to_numeric(meta["age_years"], errors="coerce")
    if age.notna().all() and age.std() > 0:
        cov_parts.append(pd.DataFrame({"age_z": (age - age.mean()) / age.std()}, index=meta.index))

    for col in ("sex", "tissue"):
        if col in meta.columns and meta[col].nunique() > 1:
            dummies = pd.get_dummies(meta[col].astype(str), prefix=col, drop_first=True, dtype=float)
            cov_parts.append(dummies)

    if not cov_parts:
        return None
    mod = pd.concat(cov_parts, axis=1)

    # Drop any linearly dependent columns relative to the batch indicator + intercept
    keep_cols: list[str] = []
    batch_dummies = pd.get_dummies(meta["study_accession"].astype(str), drop_first=False, dtype=float)
    base_rank = np.linalg.matrix_rank(batch_dummies.values)
    current = batch_dummies.values
    for col in mod.columns:
        candidate = np.column_stack([current, mod[col].values])
        if np.linalg.matrix_rank(candidate) > base_rank:
            keep_cols.append(col)
            current = candidate
            base_rank += 1
    return mod[keep_cols] if keep_cols else None


def run_batch_correction(
    gene_tpm: pd.DataFrame,
    meta: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Log-transform TPMs, filter low-expression genes, and apply pyComBat across studies."""
    min_samples = max(2, int(0.10 * gene_tpm.shape[1]))
    expressed = (gene_tpm >= 1.0).sum(axis=1) >= min_samples
    log_tpm = np.log2(gene_tpm.loc[expressed] + 1.0)

    # Filter genes with zero variance in any study batch to guarantee pyComBat stability
    batches = meta["study_accession"].astype(str)
    valid_var = pd.Series(True, index=log_tpm.index)
    for study, idx in batches.groupby(batches).groups.items():
        if len(idx) >= 2:
            valid_var &= log_tpm[list(idx)].var(axis=1) > 1e-8
    log_tpm = log_tpm.loc[valid_var]

    if batches.nunique() < 2:
        return log_tpm, log_tpm.copy()

    # Keep only batches with >= 2 samples for empirical Bayes estimation
    batch_sizes = batches.value_counts()
    keep_studies = batch_sizes[batch_sizes >= 2].index
    keep_samples = batches.isin(keep_studies)
    if keep_samples.sum() < log_tpm.shape[1]:
        log_tpm = log_tpm.loc[:, keep_samples]
        meta = meta.loc[keep_samples]
        batches = meta["study_accession"].astype(str)

    mod = build_covariate_matrix(meta)
    batch_list = batches.tolist()
    corrected = pycombat(log_tpm, batch_list, mod=mod.values if mod is not None else None)
    return log_tpm, corrected


def collapse_to_gene_symbols(expr: pd.DataFrame, gene_annot: pd.DataFrame) -> pd.DataFrame:
    """Map Ensembl gene IDs to HGNC symbols, retaining highest-mean isoform per symbol."""
    df = expr.copy()
    df["gene_symbol"] = gene_annot.reindex(df.index)["gene_symbol"].fillna(df.index)
    df["_mean_expr"] = df.drop(columns=["gene_symbol"]).mean(axis=1)
    df = df.sort_values("_mean_expr", ascending=False).drop_duplicates(subset=["gene_symbol"])
    return df.drop(columns=["_mean_expr"]).set_index("gene_symbol")


def infer_and_validate_sex(
    gene_tpm: pd.DataFrame,
    gene_annot: pd.DataFrame,
    meta: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Infer and cross-validate donor sex from XIST vs RPS4Y1/DDX3Y log2(TPM+1)."""
    symbol_log_tpm = collapse_to_gene_symbols(np.log2(gene_tpm + 1.0), gene_annot)

    xist = (
        symbol_log_tpm.loc[FEMALE_SEX_MARKER, meta.index].astype(float)
        if FEMALE_SEX_MARKER in symbol_log_tpm.index
        else pd.Series(0.0, index=meta.index)
    )
    y_present = [g for g in MALE_SEX_MARKERS if g in symbol_log_tpm.index]
    y_score = (
        symbol_log_tpm.loc[y_present, meta.index].astype(float).mean(axis=0)
        if y_present
        else pd.Series(0.0, index=meta.index)
    )
    sex_ratio = xist - y_score

    reported = meta["sex"].astype(str).str.lower()
    known_f = sex_ratio[reported == "female"]
    known_m = sex_ratio[reported == "male"]
    if len(known_f) >= 5 and len(known_m) >= 5:
        threshold = 0.5 * float(known_f.median() + known_m.median())
    else:
        threshold = 0.0

    inferred: list[str] = []
    for idx in meta.index:
        xv = float(xist.loc[idx])
        yv = float(y_score.loc[idx])
        rv = float(sex_ratio.loc[idx])
        if (xv < 0.5 and yv < 0.5) or abs(rv - threshold) < 0.5:
            inferred.append("unknown")
        elif rv > threshold:
            inferred.append("female")
        else:
            inferred.append("male")

    qc_df = pd.DataFrame(
        {
            "run_accession": meta.index,
            "study_accession": meta["study_accession"].values,
            "tissue": meta["tissue"].values,
            "reported_sex": reported.values,
            "inferred_sex": inferred,
            "xist_log2tpm": xist.values,
            "y_chr_mean_log2tpm": y_score.values,
            "xist_minus_y_log2": sex_ratio.values,
        }
    )

    concordance: list[str] = []
    resolved_sex: list[str] = []
    for rep, inf in zip(qc_df["reported_sex"], qc_df["inferred_sex"]):
        if rep == "unknown":
            resolved_sex.append(inf)
            concordance.append("imputed" if inf != "unknown" else "ambiguous")
        elif inf == "unknown":
            resolved_sex.append(rep)
            concordance.append("ambiguous")
        elif rep == inf:
            resolved_sex.append(rep)
            concordance.append("match")
        else:
            resolved_sex.append(rep)
            concordance.append("mismatch")

    qc_df["resolved_sex"] = resolved_sex
    qc_df["sex_concordance"] = concordance

    updated_meta = meta.copy()
    updated_meta["reported_sex"] = reported
    updated_meta["inferred_sex"] = qc_df.set_index("run_accession").loc[meta.index, "inferred_sex"]
    updated_meta["sex"] = qc_df.set_index("run_accession").loc[meta.index, "resolved_sex"]
    updated_meta["sex_concordance"] = qc_df.set_index("run_accession").loc[meta.index, "sex_concordance"]

    known_mask = qc_df["reported_sex"].isin(["female", "male"]) & qc_df["inferred_sex"].isin(["female", "male"])
    if known_mask.any():
        acc = float((qc_df.loc[known_mask, "sex_concordance"] == "match").mean() * 100.0)
        n_imp = int((qc_df["sex_concordance"] == "imputed").sum())
        print(
            f"Sex inference QC: {acc:.1f}% concordance on {int(known_mask.sum())} labeled samples; "
            f"imputed {n_imp} previously unknown sample(s)."
        )
    return updated_meta, qc_df


def plot_sex_inference(qc_df: pd.DataFrame, out_path: Path) -> None:
    """Plot XIST vs Y-chromosome (RPS4Y1/DDX3Y) expression colored by resolved sex."""
    sns.set_theme(style="whitegrid", context="notebook")
    fig, ax = plt.subplots(figsize=(7.5, 6), dpi=300)
    sns.scatterplot(
        data=qc_df,
        x="y_chr_mean_log2tpm",
        y="xist_log2tpm",
        hue="resolved_sex",
        style="sex_concordance",
        s=48,
        alpha=0.85,
        ax=ax,
    )
    ax.set_title("Transcriptomic Sex Inference & Verification (XIST vs RPS4Y1/DDX3Y)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Mean Y-Chromosome Marker log2(TPM+1) [RPS4Y1, DDX3Y]")
    ax.set_ylabel("XIST log2(TPM+1)")
    ax.legend(title="Sex / QC", fontsize=8, loc="best")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def compute_senmayo_scores(
    symbol_expr: pd.DataFrame,
    meta: pd.DataFrame,
) -> pd.DataFrame:
    """Compute single-sample SenMayo enrichment scores via gseapy.ssgsea."""
    ss = gp.ssgsea(
        data=symbol_expr,
        gene_sets={"SAUL_SEN_MAYO": SENMAYO_GENES},
        outdir=None,
        min_size=15,
        max_size=500,
        sample_norm_method="rank",
        no_plot=True,
        verbose=False,
    )
    res = ss.res2d.copy()
    res["Name"] = res["Name"].astype(str)
    score_df = res.set_index("Name")[["ES", "NES"]].rename(
        columns={"ES": "senmayo_es", "NES": "senmayo_nes"}
    )
    out = meta.join(score_df, how="left").reset_index()
    return out


def compute_pca_coords(expr: pd.DataFrame, meta: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    """Compute PCA embedding and variance ratio using scanpy."""
    adata = ad.AnnData(X=expr.T.values, obs=meta.copy())
    adata.var_names = expr.index.astype(str)
    sc.pp.scale(adata, max_value=10)
    n_comps = min(10, adata.n_obs - 1, adata.n_vars - 1)
    sc.tl.pca(adata, n_comps=n_comps, svd_solver="arpack")
    coords = pd.DataFrame(
        adata.obsm["X_pca"][:, :2],
        index=meta.index,
        columns=["PC1", "PC2"],
    ).join(meta)
    var_ratio = adata.uns["pca"]["variance_ratio"][:2] * 100.0
    return coords, var_ratio


def plot_pca_comparison(
    pre_expr: pd.DataFrame,
    post_expr: pd.DataFrame,
    meta: pd.DataFrame,
    out_path: Path,
) -> None:
    """Plot before/after pyComBat PCA colored by study cohort and tissue."""
    pre_df, pre_var = compute_pca_coords(pre_expr, meta)
    post_df, post_var = compute_pca_coords(post_expr, meta)

    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), dpi=300)

    panels = [
        (axes[0, 0], pre_df, pre_var, "study_accession", "Before pyComBat (by Study)"),
        (axes[0, 1], post_df, post_var, "study_accession", "After pyComBat (by Study)"),
        (axes[1, 0], pre_df, pre_var, "tissue", "Before pyComBat (by Tissue)"),
        (axes[1, 1], post_df, post_var, "tissue", "After pyComBat (by Tissue)"),
    ]
    for ax, df, var, hue_col, title in panels:
        sns.scatterplot(
            data=df,
            x="PC1",
            y="PC2",
            hue=hue_col,
            s=42,
            alpha=0.85,
            edgecolor="white",
            linewidth=0.4,
            ax=ax,
        )
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel(f"PC1 ({var[0]:.1f}% var)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}% var)")
        ax.legend(title=hue_col, fontsize=8, title_fontsize=9, frameon=True, loc="best")

    fig.suptitle("Multi-Tissue Ageing Atlas: PCA Before vs After pyComBat", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_senmayo_vs_age(senmayo_df: pd.DataFrame, out_path: Path) -> None:
    """Plot SenMayo enrichment score vs donor age across tissues."""
    df = senmayo_df.copy()
    df["age_years"] = pd.to_numeric(df["age_years"], errors="coerce")
    df["senmayo_nes"] = pd.to_numeric(df["senmayo_nes"], errors="coerce")
    df = df.dropna(subset=["age_years", "senmayo_nes"])

    rho, p_spear = stats.spearmanr(df["age_years"], df["senmayo_nes"])
    r_val, p_pears = stats.pearsonr(df["age_years"], df["senmayo_nes"])

    sns.set_theme(style="whitegrid", context="notebook")
    fig, ax = plt.subplots(figsize=(8.5, 6), dpi=300)
    sns.scatterplot(
        data=df,
        x="age_years",
        y="senmayo_nes",
        hue="tissue",
        style="tissue",
        s=50,
        alpha=0.85,
        ax=ax,
    )
    sns.regplot(
        data=df,
        x="age_years",
        y="senmayo_nes",
        scatter=False,
        color="#222222",
        line_kws={"linewidth": 1.8, "linestyle": "--"},
        ax=ax,
    )
    ax.set_title(
        f"SenMayo Enrichment vs Donor Age\n"
        f"(Spearman rho = {rho:.3f}, p = {p_spear:.2e}; Pearson r = {r_val:.3f}, p = {p_pears:.2e})",
        fontsize=11,
        fontweight="bold",
    )
    ax.set_xlabel("Donor Age (years)")
    ax.set_ylabel("SenMayo ssGSEA Normalized Enrichment Score (NES)")
    ax.legend(title="Tissue", fontsize=8, loc="best")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def analyze_age_biomarkers(
    symbol_expr: pd.DataFrame,
    senmayo_df: pd.DataFrame,
    corr_tsv_path: Path,
    fig_path: Path,
) -> None:
    """Compute and plot correlations between canonical senescence biomarkers and age."""
    df_meta = senmayo_df.set_index("run_accession")
    ages = pd.to_numeric(df_meta["age_years"], errors="coerce")

    records: list[dict[str, object]] = []
    # Overall SenMayo correlation
    nes = pd.to_numeric(df_meta["senmayo_nes"], errors="coerce")
    valid = ages.notna() & nes.notna()
    if valid.sum() >= 3:
        rho, p_s = stats.spearmanr(ages[valid], nes[valid])
        r_p, p_p = stats.pearsonr(ages[valid], nes[valid])
        records.append(
            {
                "feature": "SenMayo_NES",
                "scope": "All_Tissues",
                "n_samples": int(valid.sum()),
                "spearman_rho": rho,
                "spearman_p": p_s,
                "pearson_r": r_p,
                "pearson_p": p_p,
            }
        )

    available_markers = [g for g in CANONICAL_BIOMARKERS if g in symbol_expr.index]
    for gene in available_markers:
        vals = symbol_expr.loc[gene, df_meta.index].astype(float)
        valid_g = ages.notna() & vals.notna()
        if valid_g.sum() >= 3:
            rho, p_s = stats.spearmanr(ages[valid_g], vals[valid_g])
            r_p, p_p = stats.pearsonr(ages[valid_g], vals[valid_g])
            records.append(
                {
                    "feature": gene,
                    "scope": "All_Tissues",
                    "n_samples": int(valid_g.sum()),
                    "spearman_rho": rho,
                    "spearman_p": p_s,
                    "pearson_r": r_p,
                    "pearson_p": p_p,
                }
            )
        for tissue, grp in df_meta.groupby("tissue"):
            t_ages = pd.to_numeric(grp["age_years"], errors="coerce")
            t_vals = symbol_expr.loc[gene, grp.index].astype(float)
            v_t = t_ages.notna() & t_vals.notna()
            if v_t.sum() >= 5 and t_ages[v_t].nunique() >= 3:
                rho, p_s = stats.spearmanr(t_ages[v_t], t_vals[v_t])
                r_p, p_p = stats.pearsonr(t_ages[v_t], t_vals[v_t])
                records.append(
                    {
                        "feature": gene,
                        "scope": str(tissue),
                        "n_samples": int(v_t.sum()),
                        "spearman_rho": rho,
                        "spearman_p": p_s,
                        "pearson_r": r_p,
                        "pearson_p": p_p,
                    }
                )

    corr_df = pd.DataFrame(records)
    corr_tsv_path.parent.mkdir(parents=True, exist_ok=True)
    corr_df.to_csv(corr_tsv_path, sep="\t", index=False)

    # Plot top 6 available canonical biomarkers vs age
    plot_genes = available_markers[:6]
    if not plot_genes:
        return
    ncols = 3
    nrows = int(np.ceil(len(plot_genes) / ncols))
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(nrows, ncols, figsize=(13.5, 4.2 * nrows), dpi=300)
    axes_flat = np.atleast_1d(axes).ravel()

    for ax, gene in zip(axes_flat, plot_genes):
        plot_df = pd.DataFrame(
            {
                "age_years": ages,
                "expr": symbol_expr.loc[gene, df_meta.index].astype(float),
                "tissue": df_meta["tissue"].astype(str),
            }
        ).dropna()
        rho, p_s = stats.spearmanr(plot_df["age_years"], plot_df["expr"])
        sns.scatterplot(data=plot_df, x="age_years", y="expr", hue="tissue", s=28, alpha=0.8, ax=ax, legend=False)
        sns.regplot(data=plot_df, x="age_years", y="expr", scatter=False, color="#222222", ax=ax)
        ax.set_title(f"{gene} (rho={rho:.2f}, p={p_s:.2e})", fontsize=10, fontweight="bold")
        ax.set_xlabel("Age (years)")
        ax.set_ylabel("Harmonized log2(TPM+1)")

    for ax in axes_flat[len(plot_genes) :]:
        ax.axis("off")

    fig.suptitle("Canonical Ageing & Senescence Biomarker Correlations", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, default=repo_root / "config" / "samples.tsv")
    parser.add_argument("--salmon-dir", type=Path, default=repo_root / "results" / "salmon")
    parser.add_argument(
        "--gtf",
        type=Path,
        default=repo_root / "resources" / "gencode_v47" / "gencode.v47.annotation.gtf.gz",
    )
    parser.add_argument("--outdir", type=Path, default=repo_root / "results")
    args = parser.parse_args(argv)

    samples_df = pd.read_csv(args.samples, sep="\t")
    gtf_path = args.gtf if args.gtf.exists() else None

    print("Aggregating Salmon quant.sf files to gene-level counts and TPMs...")
    gene_counts, gene_tpm, gene_annot, meta = aggregate_salmon_quants(
        samples_df, args.salmon_dir, gtf_path
    )

    harm_dir = args.outdir / "harmonized"
    val_dir = args.outdir / "validation"
    harm_dir.mkdir(parents=True, exist_ok=True)
    val_dir.mkdir(parents=True, exist_ok=True)

    gene_counts.to_parquet(harm_dir / "gene_counts.parquet")
    gene_tpm.to_parquet(harm_dir / "gene_tpm.parquet")
    gene_annot.to_csv(harm_dir / "gene_annotation.tsv", sep="\t")

    print("Inferring and validating sample sex from XIST vs RPS4Y1/DDX3Y expression...")
    meta, sex_qc_df = infer_and_validate_sex(gene_tpm, gene_annot, meta)
    sex_qc_df.to_csv(harm_dir / "sex_inference_qc.tsv", sep="\t", index=False)
    plot_sex_inference(sex_qc_df, val_dir / "sex_inference_scatter.png")

    print("Running pyComBat batch correction across study cohorts...")
    pre_log_tpm, post_log_tpm = run_batch_correction(gene_tpm, meta)
    meta_aligned = meta.loc[post_log_tpm.columns]
    post_log_tpm.to_parquet(harm_dir / "gene_log2tpm_combat.parquet")

    print("Computing single-sample SenMayo senescence enrichment scores...")
    symbol_post = collapse_to_gene_symbols(post_log_tpm, gene_annot)
    senmayo_df = compute_senmayo_scores(symbol_post, meta_aligned)
    senmayo_df.to_csv(harm_dir / "senmayo_scores.tsv", sep="\t", index=False)

    print("Generating PCA and biomarker correlation validation figures...")
    plot_pca_comparison(
        pre_log_tpm.loc[:, post_log_tpm.columns],
        post_log_tpm,
        meta_aligned,
        val_dir / "pca_before_after_pycombat.png",
    )
    plot_senmayo_vs_age(senmayo_df, val_dir / "senmayo_vs_age.png")
    analyze_age_biomarkers(
        symbol_post,
        senmayo_df,
        val_dir / "biomarker_age_correlations.tsv",
        val_dir / "biomarkers_vs_age.png",
    )

    print(f"Done. Harmonized outputs written to {harm_dir} and {val_dir}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
