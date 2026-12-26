#!/usr/bin/env python3
"""
BrightBurrow Labs — Deterministic Reproducibility & Artifact Forensics Pipeline
Recomputes all local-slice statistics, confounding-adjusted regressions, genome-wide
on-target/off-target correlations, patient-tumor biopsy comparisons, clinical unbound
exposure ratios, 5 public-database artifact forensics benchmarks, and 4 publication
figures directly from pinned raw data slices and the upstream screen ledger in data/.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RES = ROOT / "results"
FIG = ROOT / "figures"
RES.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def ols_hc3_single(y: np.ndarray, X: np.ndarray, small_cluster_df: int = None):
    """Exact OLS with HC3 heteroskedasticity-robust SE for coefficient index 1."""
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    yk = y[ok]
    Xk = X[ok]
    n, p = Xk.shape
    XtX_inv = np.linalg.pinv(Xk.T @ Xk)
    H_diag = np.einsum("ij,jk,ik->i", Xk, XtX_inv, Xk)
    denom = np.clip(1.0 - H_diag, 1e-6, None) ** 2
    b = XtX_inv @ (Xk.T @ yk)
    e = yk - Xk @ b
    A1 = (XtX_inv @ Xk.T)[1, :]
    var1 = float(np.sum(((A1 ** 2) / denom) * (e ** 2)))
    se1 = float(np.sqrt(max(var1, 1e-18)))
    t1 = float(b[1] / se1)
    p_asymp = float(2.0 * stats.t.sf(abs(t1), df=n - p))
    p_small = float(2.0 * stats.t.sf(abs(t1), df=small_cluster_df)) if small_cluster_df is not None else None
    return float(b[1]), se1, t1, p_asymp, p_small, int(n)


def compute_part2_alcl():
    """Reproduce all Gate 1, Gate 2, and Gate 3 analyses for Teriflunomide/Leflunomide in ALK+ ALCL."""
    meta = pd.read_csv(DATA / "depmap24q4_clean_1126_meta.csv.gz", index_col=0)
    cr = pd.read_csv(DATA / "depmap24q4_crispr_panel.csv.gz", index_col=0)
    ols_all = pd.read_csv(DATA / "depmap24q4_alcl_all16071_ols.csv.gz")
    expr = pd.read_csv(DATA / "depmap24q4_expr_pyrimidine.csv.gz", index_col=0)
    gdsc = pd.read_csv(DATA / "gdsc2_leflunomide_and_controls.csv.gz")
    gw_corr = pd.read_csv(DATA / "gdsc2_leflunomide_genomewide_crispr_corr.csv.gz")
    gdsc_rank = pd.read_csv(DATA / "gdsc2_alcl_all_drugs_ranked.csv")
    p20 = pd.read_csv(DATA / "prism20q2_dhodh_secondary.csv.gz")
    g14879 = pd.read_csv(DATA / "geo_GSE14879_alcl_biopsies.csv")
    g19069 = pd.read_csv(DATA / "geo_GSE19069_alcl_biopsies.csv")
    anda = pd.read_csv(DATA / "openfda_drugsfda_anda_audit.csv").set_index("drug")
    chembl = json.loads((DATA / "artifact5_chembl35_binding_slice.json").read_text())

    # 1. Exact Gate 1 confounding-adjusted OLS HC3 & BH-FDR on ALK+ ALCL
    alcl_mask = meta["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)
    heme_mask = meta["OncotreeLineage"].isin(["Lymphoid", "Myeloid"])
    n_heme_other = int((heme_mask & (~alcl_mask)).sum())

    growth_z = (meta["growth_rate"].fillna(meta["growth_rate"].median()) - meta["growth_rate"].median()) / (meta["growth_rate"].std() + 1e-9)
    eff_z = (meta["efficacy"].fillna(meta["efficacy"].median()) - meta["efficacy"].median()) / (meta["efficacy"].std() + 1e-9)
    gp = meta["GrowthPattern"].fillna("Adherent")
    is_susp = (gp == "Suspension").astype(float).to_numpy()
    is_mixed = gp.isin(["Mixed", "Spheroid", "Dome", "Unknown"]).astype(float).to_numpy()
    is_sf = (meta["SerumFreeMedia"].fillna(False).astype(str).str.lower() == "true").astype(float).to_numpy()
    media = meta["OnboardedMedia"].fillna("")
    is_dmem = media.str.contains("DMEM", case=False).astype(float).to_numpy()
    is_rpmi = media.str.contains("RPMI", case=False).astype(float).to_numpy()

    X_g1 = np.column_stack([
        np.ones(len(meta)), alcl_mask.astype(float).to_numpy(),
        growth_z.to_numpy(), eff_z.to_numpy(), is_susp, is_mixed, is_sf, is_dmem, is_rpmi,
    ])
    X_g1_with_heme = np.column_stack([X_g1, heme_mask.astype(float).to_numpy()])

    # Recompute exact BH-FDR across all finite non-pan-essential genes (16,071 of 16,178 rows)
    valid_p = np.isfinite(ols_all["p_adj"])
    q_all = np.full(len(ols_all), np.nan)
    q_all[valid_p] = multipletests(ols_all.loc[valid_p, "p_adj"], method="fdr_bh")[1]
    ols_all["q_adj"] = q_all
    q_lookup = dict(zip(ols_all["gene"], ols_all["q_adj"]))
    p_lookup = dict(zip(ols_all["gene"], ols_all["p_adj"]))

    panel_genes = ["UMPS", "DHODH", "CAD", "STAT3", "PTPN2", "PTPN1", "BATF3", "JUNB", "TIMM8A", "NDUFA2", "JAK3"]
    g1_genes = {}
    max_p_diff = 0.0
    for g in panel_genes:
        b, se, t, p, p_df6, n_obs = ols_hc3_single(cr[g].to_numpy(dtype=np.float64), X_g1, small_cluster_df=int(alcl_mask.sum()) - 1)
        bh, seh, th, ph, ph_df6, _ = ols_hc3_single(cr[g].to_numpy(dtype=np.float64), X_g1_with_heme, small_cluster_df=int(alcl_mask.sum()) - 1)
        if g in p_lookup and np.isfinite(p_lookup[g]):
            diff = abs(p - float(p_lookup[g]))
            max_p_diff = max(max_p_diff, diff)
            assert diff < 1e-10, f"Precomputed Gate 1 p_adj mismatch for {g}: {p} vs {p_lookup[g]}"
        va = cr.loc[alcl_mask, g].dropna()
        vo = cr.loc[~alcl_mask, g].dropna()
        vh = cr.loc[heme_mask & (~alcl_mask), g].dropna()
        g1_genes[g] = {
            "n_alcl": int(len(va)),
            "mean_alcl": float(va.mean()),
            "median_alcl": float(va.median()),
            "mean_other": float(vo.mean()),
            "mean_heme_other": float(vh.mean()),
            "frac_alcl_lt_m05": float((va < -0.50).mean()),
            "beta_adj": b,
            "se_hc3": se,
            "t_hc3": t,
            "p_adj": p,
            "p_adj_df6": p_df6,
            "q_adj": float(q_lookup.get(g, np.nan)),
            "beta_adj_with_heme": bh,
            "p_adj_with_heme": ph,
            "p_adj_with_heme_df6": ph_df6,
            "mwu_p_all_twosided": float(stats.mannwhitneyu(va, vo, alternative="two-sided").pvalue),
            "mwu_p_heme_twosided": float(stats.mannwhitneyu(va, vh, alternative="two-sided").pvalue),
        }

    alcl_depmap_lines = [
        {"model_id": str(mid), "cell_line": str(r["CellLineName"]), "age": None if pd.isna(r["Age"]) else float(r["Age"]),
         "umps_chronos": float(cr.loc[mid, "UMPS"]), "dhodh_chronos": float(cr.loc[mid, "DHODH"]), "jak3_chronos": float(cr.loc[mid, "JAK3"])}
        for mid, r in meta.loc[alcl_mask].sort_values("Age").iterrows()
    ]

    # 2. Gate 2: GDSC2 Leflunomide selectivity (deduplicated to unique SANGER_MODEL_ID lines),
    # missingness-aware & complete-case OLS HC3, and genome-wide correlations
    gdsc = gdsc.drop_duplicates(subset=["DRUG_NAME", "SANGER_MODEL_ID"]).copy()
    lef = gdsc[gdsc["DRUG_NAME"] == "Leflunomide"].copy()
    lef["IC50_uM"] = np.exp(lef["LN_IC50"])
    lef["is_alcl"] = lef["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)
    lef["is_heme"] = lef["OncotreeLineage"].isin(["Lymphoid", "Myeloid"])
    lef["is_lymph"] = lef["OncotreeLineage"] == "Lymphoid"

    alcl_g = lef[lef["is_alcl"]]
    other_g = lef[~lef["is_alcl"]]
    heme_g = lef[lef["is_heme"] & (~lef["is_alcl"])]
    lymph_g = lef[lef["is_lymph"] & (~lef["is_alcl"])]

    max_conc_uM = float(lef["MAX_CONC"].median())
    pct_extrap = float(100.0 * (lef["IC50_uM"] > lef["MAX_CONC"]).mean())
    alcl_within_max = int((alcl_g["IC50_uM"] <= alcl_g["MAX_CONC"]).sum())

    # Full-cohort OLS with explicit missingness indicators (no silent NaN->Adherent coercion)
    is_susp_g = (lef["GrowthPattern"] == "Suspension").astype(float)
    is_mixed_g = lef["GrowthPattern"].isin(["Mixed", "Spheroid", "Dome", "Unknown"]).astype(float)
    gp_miss_g = lef["GrowthPattern"].isna().astype(float)
    gr_miss_g = lef["growth_rate"].isna().astype(float)
    gz_g = (lef["growth_rate"].fillna(lef["growth_rate"].median()) - lef["growth_rate"].median()) / (lef["growth_rate"].std() + 1e-9)
    X_g2_full = np.column_stack([
        np.ones(len(lef)), lef["is_alcl"].astype(float), lef["is_heme"].astype(float),
        is_susp_g, is_mixed_g, gp_miss_g, gz_g, gr_miss_g,
    ])
    b_g2, se_g2, t_g2, p_g2, p_g2_df3, n_g2 = ols_hc3_single(
        lef["LN_IC50"].to_numpy(dtype=np.float64), X_g2_full, small_cluster_df=int(len(alcl_g)) - 1
    )

    # Complete-case sensitivity OLS strictly on GDSC2 lines with observed growth_rate AND GrowthPattern
    cc = lef[lef["growth_rate"].notna() & lef["GrowthPattern"].notna()].copy()
    gz_cc = (cc["growth_rate"] - cc["growth_rate"].median()) / (cc["growth_rate"].std() + 1e-9)
    X_g2_cc = np.column_stack([
        np.ones(len(cc)), cc["is_alcl"].astype(float), cc["is_heme"].astype(float),
        (cc["GrowthPattern"] == "Suspension").astype(float),
        cc["GrowthPattern"].isin(["Mixed", "Spheroid", "Dome", "Unknown"]).astype(float),
        gz_cc,
    ])
    b_cc, se_cc, t_cc, p_cc, p_cc_df3, n_cc = ols_hc3_single(
        cc["LN_IC50"].to_numpy(dtype=np.float64), X_g2_cc, small_cluster_df=int(cc["is_alcl"].sum()) - 1
    )

    # Non-extrapolated AUC sensitivity check (eliminating LN_IC50 extrapolation above MAX_CONC = 100 uM)
    b_auc, se_auc, t_auc, p_auc, p_auc_df3, n_auc = ols_hc3_single(
        lef["AUC"].to_numpy(dtype=np.float64), X_g2_full, small_cluster_df=int(len(alcl_g)) - 1
    )
    b_auc_cc, se_auc_cc, t_auc_cc, p_auc_cc, p_auc_cc_df3, n_auc_cc = ols_hc3_single(
        cc["AUC"].to_numpy(dtype=np.float64), X_g2_cc, small_cluster_df=int(cc["is_alcl"].sum()) - 1
    )

    # Lineage ranking in GDSC2 Leflunomide (subtypes with n >= 4)
    lin_rank = (
        lef.groupby("OncotreeSubtype", as_index=False)
        .agg(n=("IC50_uM", "count"), med_ic50_uM=("IC50_uM", "median"), med_Z=("Z_SCORE", "median"), med_AUC=("AUC", "median"))
    )
    lin_rank = lin_rank[lin_rank["n"] >= 4].sort_values("med_Z").reset_index(drop=True)
    alcl_lin_rank = int(lin_rank[lin_rank["OncotreeSubtype"].str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)].index[0]) + 1

    # Convergent GDSC2 control/comparator drugs recomputed directly from raw line-level gdsc (2-sided MWU)
    gdsc_ctrl_recomputed = {}
    for dn in ["Crizotinib", "Temozolomide", "5-Fluorouracil", "Leflunomide"]:
        sub = gdsc[gdsc["DRUG_NAME"] == dn].copy()
        sub["IC50_uM"] = np.exp(sub["LN_IC50"])
        is_a = sub["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)
        sa, so = sub[is_a], sub[~is_a]
        rk_row = gdsc_rank[gdsc_rank["drug"] == dn]
        gdsc_ctrl_recomputed[dn] = {
            "rank_by_med_Z_of_269": int(rk_row.index[0]) + 1 if len(rk_row) else None,
            "n_alcl": int(len(sa)),
            "n_other": int(len(so)),
            "alcl_med_ic50_uM": float(sa["IC50_uM"].median()),
            "other_med_ic50_uM": float(so["IC50_uM"].median()),
            "alcl_med_Z": float(sa["Z_SCORE"].median()),
            "mwu_p_all_twosided": float(stats.mannwhitneyu(sa["LN_IC50"], so["LN_IC50"], alternative="two-sided").pvalue),
        }

    # Top 12 GDSC2 drugs in ALK+ ALCL ranked by median Z-score (from gdsc2_alcl_all_drugs_ranked.csv)
    gdsc_top_drugs = [
        {
            "rank": int(i + 1),
            "drug": str(r["drug"]),
            "n_alcl": int(r["n_alcl"]),
            "n_other": int(r["n_other"]),
            "alcl_med_Z": float(r["alcl_med_Z"]),
        }
        for i, r in gdsc_rank.head(12).iterrows()
    ]

    # On-target & off-target CRISPR-drug correlations on exact n = 558 clean lines & n = 69 hematologic lines
    lef_cr = lef.dropna(subset=["ModelID"]).drop_duplicates("ModelID")
    lef_cr = lef_cr[lef_cr["ModelID"].isin(cr.index)].set_index("ModelID")
    heme_cr = lef_cr[lef_cr["is_heme"]]
    auc_crispr_corr = {}
    for g in ["DHODH", "UMPS"]:
        va_auc = pd.DataFrame({"y": lef_cr["AUC"], "x": cr.loc[lef_cr.index, g]}).dropna()
        vh_auc = pd.DataFrame({"y": heme_cr["AUC"], "x": cr.loc[heme_cr.index, g]}).dropna()
        ra_u, pa_u = stats.pearsonr(va_auc["y"], va_auc["x"])
        rh_u, ph_u = stats.pearsonr(vh_auc["y"], vh_auc["x"])
        auc_crispr_corr[g] = {
            "n_all": int(len(va_auc)), "r_all": float(ra_u), "p_all": float(pa_u),
            "n_heme": int(len(vh_auc)), "r_heme": float(rh_u), "p_heme": float(ph_u),
        }
    corr_genes = ["DHODH", "UMPS", "CAD", "JAK3", "AHR", "LCK", "PDGFRB", "TYK2", "PIM1", "PIM2", "PIM3", "ALK", "STAT3"]
    corr_stats = {}
    for g in corr_genes:
        v_all = pd.DataFrame({"y": lef_cr["LN_IC50"], "x": cr.loc[lef_cr.index, g]}).dropna()
        r_a, p_a = stats.pearsonr(v_all["y"], v_all["x"])
        v_h = pd.DataFrame({"y": heme_cr["LN_IC50"], "x": cr.loc[heme_cr.index, g]}).dropna()
        r_h, p_h = stats.pearsonr(v_h["y"], v_h["x"])
        gw_row = gw_corr[gw_corr["gene"] == g]
        assert len(gw_row) == 1, f"Missing {g} in genomewide corr table"
        assert int(gw_row["n_clean"].iloc[0]) == len(v_all), f"n_clean mismatch for {g}"
        assert abs(float(gw_row["r_clean"].iloc[0]) - float(r_a)) < 1e-10, f"r_clean mismatch for {g}"
        corr_stats[g] = {
            "n_all": int(len(v_all)),
            "r_all": float(r_a),
            "p_all": float(p_a),
            "genomewide_rank_of_17916": int(gw_row["rank_clean"].iloc[0]),
            "n_heme": int(len(v_h)),
            "r_heme": float(r_h),
            "p_heme": float(p_h),
        }

    top15_gw = [
        {"rank": int(r["rank_clean"]), "gene": str(r["gene"]), "n_clean": int(r["n_clean"]),
         "r_clean": float(r["r_clean"]), "p_clean": float(r["p_clean"])}
        for _, r in gw_corr.head(15).iterrows()
    ]

    # PRISM 20Q2 Secondary Brequinar in ALK+ ALCL (including lower_limit & DEL ic50=null!)
    alcl_mids = set(meta[alcl_mask].index)
    p20_brq = p20[(p20["name"] == "brequinar") & (p20["depmap_id"].isin(alcl_mids))]
    brequinar_alcl = [
        {
            "model_id": str(r["depmap_id"]),
            "cell_line": str(r["ccle_name"].split("_")[0]),
            "ic50_uM": None if pd.isna(r["ic50"]) else float(r["ic50"]),
            "ec50_uM": float(r["ec50"]),
            "auc": float(r["auc"]),
            "r2": float(r["r2"]),
            "lower_limit": None if pd.isna(r["lower_limit"]) else float(r["lower_limit"]),
            "upper_limit": None if pd.isna(r["upper_limit"]) else float(r["upper_limit"]),
        }
        for _, r in p20_brq.sort_values("ec50").iterrows()
    ]

    # DepMap RNA-seq UPP1 expression in ALK+ ALCL (two-sided MWU)
    e_alcl = expr[expr["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)]
    e_lymph = expr[(expr["OncotreeLineage"] == "Lymphoid") & (~expr.index.isin(e_alcl.index))]
    e_other = expr[~expr.index.isin(e_alcl.index)]
    upp1_alcl_med = float(e_alcl["UPP1"].median())
    upp1_lymph_med = float(e_lymph["UPP1"].median())
    upp1_fold_vs_lymph = float((2 ** upp1_alcl_med - 1) / max(2 ** upp1_lymph_med - 1, 1e-6))
    upp1_p_lymph = float(stats.mannwhitneyu(e_alcl["UPP1"], e_lymph["UPP1"], alternative="two-sided").pvalue)
    upp1_p_all = float(stats.mannwhitneyu(e_alcl["UPP1"], e_other["UPP1"], alternative="two-sided").pvalue)

    # 3. ChEMBL 35 DHODH direct binding summary (Teriflunomide) — strictly distinguishing IC50 vs Ki vs All-B
    dhodh_teri = [
        a for a in chembl
        if "DHODH" in a["genes"] and str(a["drug_name"]).upper() == "TERIFLUNOMIDE"
        and a["assay_type"] == "B" and a["standard_value_nM"]
    ]
    dhodh_ki_recs = sorted([a for a in dhodh_teri if a["standard_type"] == "Ki"], key=lambda x: x["standard_value_nM"])
    dhodh_ic50_nm = [float(a["standard_value_nM"]) for a in dhodh_teri if a["standard_type"] == "IC50"]
    dhodh_all_nm = [float(a["standard_value_nM"]) for a in dhodh_teri]
    dhodh_docs = len(set(a["doc_id"] for a in dhodh_teri))

    # 4. Gate 3: Two independent human patient ALK+ ALCL biopsy cohorts (GSE14879 & GSE19069, all two-sided MWU)
    m14_alcl = g14879["title"].str.startswith("ALK+ ALCL")
    m14_alkn = g14879["title"].str.startswith("ALK- ALCL")
    m14_calcl = g14879["title"].str.startswith("cALCL")
    m14_norm = g14879["title"].str.startswith(("CD4", "CD8", "Treg", "CD30_T"))
    gse14879_res = {
        "n_alk_pos": int(m14_alcl.sum()), "n_alk_neg": int(m14_alkn.sum()),
        "n_calcl": int(m14_calcl.sum()), "n_normal_t": int(m14_norm.sum()),
        "genes": {},
    }
    for col in [c for c in g14879.columns if "_" in c and c not in ("gsm", "title")]:
        g = col.split("_")[0]
        va, vn, van, vc = (
            g14879.loc[m14_alcl, col].dropna(),
            g14879.loc[m14_norm, col].dropna(),
            g14879.loc[m14_alkn, col].dropna(),
            g14879.loc[m14_calcl, col].dropna(),
        )
        gse14879_res["genes"][g] = {
            "probe": "_".join(col.split("_")[1:]),
            "min_alk_pos": float(va.min()), "q25_alk_pos": float(va.quantile(0.25)),
            "med_alk_pos": float(va.median()), "q75_alk_pos": float(va.quantile(0.75)), "max_alk_pos": float(va.max()),
            "med_alk_neg": float(van.median()), "med_calcl": float(vc.median()), "med_normal_t": float(vn.median()),
            "p_vs_normal_t_twosided": float(stats.mannwhitneyu(va, vn, alternative="two-sided").pvalue),
            "p_vs_alk_neg_twosided": float(stats.mannwhitneyu(va, van, alternative="two-sided").pvalue),
            "p_vs_calcl_twosided": float(stats.mannwhitneyu(va, vc, alternative="two-sided").pvalue),
        }

    non_rep = ~g19069["title"].str.lower().str.contains("replicate")
    m19_alcl = non_rep & g19069["title"].str.lower().str.contains("alk-pos")
    m19_alkn = non_rep & g19069["title"].str.lower().str.contains("alk-neg")
    m19_ptcl = non_rep & g19069["title"].str.lower().str.contains("peripheral t-cell")
    m19_aitl = non_rep & g19069["title"].str.lower().str.contains("angioimmunoblastic")
    gse19069_res = {
        "n_alk_pos": int(m19_alcl.sum()), "n_alk_neg": int(m19_alkn.sum()),
        "n_ptcl_nos": int(m19_ptcl.sum()), "n_aitl": int(m19_aitl.sum()),
        "has_normal_t_controls": False,
        "genes": {},
    }
    for col in [c for c in g19069.columns if "_" in c and c not in ("gsm", "title")]:
        g = col.split("_")[0]
        va, van, vp = (
            g19069.loc[m19_alcl, col].dropna(),
            g19069.loc[m19_alkn, col].dropna(),
            g19069.loc[m19_ptcl, col].dropna(),
        )
        gse19069_res["genes"][g] = {
            "probe": "_".join(col.split("_")[1:]),
            "min_alk_pos": float(va.min()), "q25_alk_pos": float(va.quantile(0.25)),
            "med_alk_pos": float(va.median()), "q75_alk_pos": float(va.quantile(0.75)), "max_alk_pos": float(va.max()),
            "med_alk_neg": float(van.median()), "med_ptcl_nos": float(vp.median()),
            "p_vs_alk_neg_twosided": float(stats.mannwhitneyu(va, van, alternative="two-sided").pvalue),
            "p_vs_ptcl_nos_twosided": float(stats.mannwhitneyu(va, vp, alternative="two-sided").pvalue),
        }

    # 5. Clinical Unbound Exposure Ratios (MW teriflunomide = 270.21 g/mol; PMID:38309248 measured steady-state free serum 31.1-389.7 ug/L)
    mw_teri = 270.21
    free_lo_nM = round(31.1 / mw_teri * 1000.0, 1)
    free_hi_nM = round(389.7 / mw_teri * 1000.0, 1)
    tot_lo_uM = round(14.7 / mw_teri * 1000.0, 1)
    tot_hi_uM = round(144.2 / mw_teri * 1000.0, 1)
    ki_best_nM = float(dhodh_ki_recs[0]["standard_value_nM"])
    ki_best_doc = str(dhodh_ki_recs[0]["doc_id"])
    ic50_med_nM = float(np.median(dhodh_ic50_nm))
    ic50_iqr_nM = [round(float(np.percentile(dhodh_ic50_nm, 25)), 1), round(float(np.percentile(dhodh_ic50_nm, 75)), 1)]
    all_b_med_nM = float(np.median(dhodh_all_nm))
    all_b_iqr_nM = [round(float(np.percentile(dhodh_all_nm, 25)), 1), round(float(np.percentile(dhodh_all_nm, 75)), 1)]

    pk_ratios = {
        "mw_g_mol": mw_teri,
        "measured_total_ss_mg_L": [14.7, 144.2],
        "measured_total_ss_uM": [tot_lo_uM, tot_hi_uM],
        "measured_free_ss_ug_L": [31.1, 389.7],
        "measured_free_ss_nM": [free_lo_nM, free_hi_nM],
        "chembl_dhodh_best_ki_nM": ki_best_nM,
        "chembl_dhodh_best_ki_doc_id": ki_best_doc,
        "chembl_dhodh_ic50_n": len(dhodh_ic50_nm),
        "chembl_dhodh_ic50_median_nM": ic50_med_nM,
        "chembl_dhodh_ic50_iqr_nM": ic50_iqr_nM,
        "chembl_dhodh_all_b_n": len(dhodh_all_nm),
        "chembl_dhodh_all_b_median_nM": all_b_med_nM,
        "chembl_dhodh_all_b_iqr_nM": all_b_iqr_nM,
        "chembl_dhodh_n_docs": dhodh_docs,
        "ratio_cssu_over_ki": [round(free_lo_nM / ki_best_nM, 2), round(free_hi_nM / ki_best_nM, 2)],
        "ratio_cssu_over_med_ic50": [round(free_lo_nM / ic50_med_nM, 2), round(free_hi_nM / ic50_med_nM, 2)],
        "ratio_cssu_over_all_b_median": [round(free_lo_nM / all_b_med_nM, 2), round(free_hi_nM / all_b_med_nM, 2)],
        "teriflunomide_active_andas": int(anda.loc["teriflunomide", "andas_active_rx"]),
        "leflunomide_active_andas": int(anda.loc["leflunomide", "andas_active_rx"]),
    }

    alcl_lines_gdsc = [
        {
            "cell_line": str(r["CELL_LINE_NAME"]),
            "depmap_model_id": str(r["ModelID"]),
            "depmap_name": str(r["CellLineName"]),
            "age": float(r["Age"]),
            "ic50_uM": float(r["IC50_uM"]),
            "max_conc_uM": float(r["MAX_CONC"]),
            "z_score": float(r["Z_SCORE"]),
            "auc": float(r["AUC"]),
        }
        for _, r in alcl_g.sort_values("IC50_uM").iterrows()
    ]

    return {
        "gate1_alcl_n_clean_lines": int(alcl_mask.sum()),
        "gate1_total_clean_lines": int(len(meta)),
        "gate1_n_heme_other": n_heme_other,
        "gate1_non_pan_essential_genes_tested": int(valid_p.sum()),
        "gate1_ols_table_rows": int(len(ols_all)),
        "gate1_ols_verification_max_abs_diff": float(max_p_diff),
        "gate1_alcl_lines": alcl_depmap_lines,
        "gate1_genes": g1_genes,
        "gate2_gdsc2_leflunomide": {
            "n_total": int(len(lef)), "n_alcl": int(len(alcl_g)), "n_other": int(len(other_g)),
            "n_heme_other": int(len(heme_g)), "n_lymph_other": int(len(lymph_g)),
            "max_conc_uM": max_conc_uM,
            "pct_all_lines_extrapolated_gt_max_conc": round(pct_extrap, 1),
            "alcl_n_within_max_conc": alcl_within_max,
            "alcl_lineage_rank_of_all_subtypes": alcl_lin_rank,
            "n_subtypes_ranked": int(len(lin_rank)),
            "alcl_med_ic50_uM": float(alcl_g["IC50_uM"].median()),
            "other_med_ic50_uM": float(other_g["IC50_uM"].median()),
            "heme_other_med_ic50_uM": float(heme_g["IC50_uM"].median()),
            "lymph_other_med_ic50_uM": float(lymph_g["IC50_uM"].median()),
            "alcl_med_Z": float(alcl_g["Z_SCORE"].median()),
            "mwu_p_all_twosided": float(stats.mannwhitneyu(alcl_g["LN_IC50"], other_g["LN_IC50"], alternative="two-sided").pvalue),
            "mwu_p_heme_twosided": float(stats.mannwhitneyu(alcl_g["LN_IC50"], heme_g["LN_IC50"], alternative="two-sided").pvalue),
            "mwu_p_lymph_twosided": float(stats.mannwhitneyu(alcl_g["LN_IC50"], lymph_g["LN_IC50"], alternative="two-sided").pvalue),
            "ols_hc3_full_missingness_adjusted": {
                "n": n_g2, "beta": b_g2, "fold": float(np.exp(b_g2)),
                "se": se_g2, "t": t_g2, "p_asymp": p_g2, "p_small_cluster_df3": p_g2_df3,
            },
            "ols_hc3_complete_case_sensitivity": {
                "n": n_cc, "beta": b_cc, "fold": float(np.exp(b_cc)),
                "se": se_cc, "t": t_cc, "p_asymp": p_cc, "p_small_cluster_df3": p_cc_df3,
            },
            "non_extrapolated_auc_sensitivity": {
                "alcl_med_auc": float(alcl_g["AUC"].median()),
                "other_med_auc": float(other_g["AUC"].median()),
                "heme_other_med_auc": float(heme_g["AUC"].median()),
                "lymph_other_med_auc": float(lymph_g["AUC"].median()),
                "mwu_p_all_twosided": float(stats.mannwhitneyu(alcl_g["AUC"], other_g["AUC"], alternative="two-sided").pvalue),
                "mwu_p_heme_twosided": float(stats.mannwhitneyu(alcl_g["AUC"], heme_g["AUC"], alternative="two-sided").pvalue),
                "mwu_p_lymph_twosided": float(stats.mannwhitneyu(alcl_g["AUC"], lymph_g["AUC"], alternative="two-sided").pvalue),
                "ols_hc3_full": {"n": n_auc, "beta": b_auc, "se": se_auc, "t": t_auc, "p_asymp": p_auc, "p_small_cluster_df3": p_auc_df3},
                "ols_hc3_complete_case": {"n": n_auc_cc, "beta": b_auc_cc, "se": se_auc_cc, "t": t_auc_cc, "p_asymp": p_auc_cc, "p_small_cluster_df3": p_auc_cc_df3},
                "crispr_auc_correlations": auc_crispr_corr,
            },
            "alcl_lines": alcl_lines_gdsc,
            "leflunomide_rank_among_all_gdsc2_drugs_in_alcl": int(gdsc_rank[gdsc_rank["drug"] == "Leflunomide"].index[0]) + 1,
            "gdsc2_total_drugs_tested_in_alcl": int(len(gdsc_rank)),
            "gdsc2_comparator_drugs_recomputed": gdsc_ctrl_recomputed,
            "gdsc2_top12_alcl_drugs_by_med_Z": gdsc_top_drugs,
        },
        "gate2_crispr_drug_correlations": corr_stats,
        "gate2_top15_genomewide_correlates": top15_gw,
        "gate2_prism20q2_brequinar_alcl": brequinar_alcl,
        "mechanistic_upp1_expr": {
            "n_alcl": int(len(e_alcl)), "n_lymph_other": int(len(e_lymph)),
            "alcl_med_log2tpm": upp1_alcl_med, "lymph_other_med_log2tpm": upp1_lymph_med,
            "fold_change_vs_lymphoid": round(upp1_fold_vs_lymph, 1),
            "mwu_p_vs_lymphoid_twosided": upp1_p_lymph, "mwu_p_vs_all_twosided": upp1_p_all,
        },
        "gate3_human_biopsies_GSE14879": gse14879_res,
        "gate3_human_biopsies_GSE19069": gse19069_res,
        "gate3_clinical_pk_and_anda": pk_ratios,
    }, (meta, cr, lef, lin_rank, expr, g14879, g19069)


def compute_part1_artifacts():
    """Reproduce quantitative metrics for all 5 Part I public-database artifact failure modes."""
    ledger = json.loads((DATA / "upstream_screen_funnel_ledger.json").read_text())

    # Artifact 1: MIPE 4.0 vs 5.0 Lumacaftor drift in DIPG
    lum = pd.read_csv(DATA / "artifact1_dipg_mipe4_vs_mipe5_lumacaftor.csv")
    mipe4_aids = {1347061, 1347062, 1347063, 1347066}
    mipe5_aids = {1347060, 1347064, 1347065, 1347067, 1347068}
    lum_m4 = lum[lum["aid"].isin(mipe4_aids)]
    lum_m5 = lum[lum["aid"].isin(mipe5_aids)]
    art1 = {
        "mipe4_active_n": int((lum_m4["outcome"] == "Active").sum()),
        "mipe4_cytotoxic_n": int((lum_m4["curve_class"] == "Cytotoxic").sum()),
        "mipe4_total_n": int(len(lum_m4)),
        "mipe4_ac50_uM": sorted(float(x) for x in pd.to_numeric(lum_m4["ac50_uM"], errors="coerce").dropna()),
        "mipe5_active_n": int((lum_m5["outcome"] == "Active").sum()),
        "mipe5_cytotoxic_n": int((lum_m5["curve_class"] == "Cytotoxic").sum()),
        "mipe5_total_n": int(len(lum_m5)),
    }

    # Artifact 2: NCATS single-row & baseline-row corruption in DIPG25 & TC-32
    raw_dm = pd.read_csv(DATA / "artifact23_drugcomb_v15_candidate_dose_matrices.csv.gz")
    raw_dm["block_id"] = raw_dm["block_id"].astype(int)

    def mat_pivot(bid):
        sub = raw_dm[raw_dm["block_id"] == bid]
        piv = sub.pivot_table(index="conc_r", columns="conc_c", values="inhibition", aggfunc="mean").sort_index()
        return piv.reindex(sorted(piv.columns), axis=1)

    def nearest(piv, r_val, c_val):
        ri = piv.index[int(np.argmin(np.abs(piv.index.to_numpy(dtype=float) - r_val)))]
        ci = piv.columns[int(np.argmin(np.abs(piv.columns.to_numpy(dtype=float) - c_val)))]
        return float(piv.loc[ri, ci])

    p_ev_mbz = mat_pivot(451652)
    p_len_mbz = mat_pivot(465345)
    p_mef_prz = mat_pivot(462765)
    art2 = {
        "corrupted_ncats_block_ids": [451652, 465345, 462765],
        "dipg25_everolimus_mebendazole_block451652_corrupted_baseline_pct": nearest(p_ev_mbz, 0.15625, 0.0),
        "dipg25_everolimus_mebendazole_block451652_spike_pct": nearest(p_ev_mbz, 0.15625, 0.0390625),
        "dipg25_everolimus_mebendazole_adjacent_row_0078_pct": nearest(p_ev_mbz, 0.078125, 0.0390625),
        "dipg25_everolimus_mebendazole_adjacent_row_0312_pct": nearest(p_ev_mbz, 0.3125, 0.0390625),
        "dipg25_lenalidomide_mebendazole_block465345_0uM_row_min_pct": float(p_len_mbz.loc[0.0].min()),
        "dipg25_lenalidomide_mebendazole_block465345_00_well_pct": nearest(p_len_mbz, 0.0, 0.0),
        "ewing_mefloquine_prazosin_block462765_corrupted_baseline_pct": nearest(p_mef_prz, 0.8, 0.0),
    }

    # Artifact 3: NCI-ALMANAC shared control-plate batch offset (two-sided MWU) + PPTC2019 pediatric T-ALL PDX expression
    sr_act = pd.read_csv(DATA / "artifact3_almanac_SR_actd_batch.csv")
    depressed = sr_act[sr_act["ri_actd"].round(3) == 12.543]
    normal_b = sr_act[sr_act["ri_actd"].round(3) != 12.543]
    let_mtx = pd.read_csv(DATA / "artifact3_almanac_letrozole_mtx_nci60.csv")
    pptc = pd.read_csv(DATA / "cbioportal_pptc2019_ped_tall_expr.csv", index_col=0)
    p_len_actd = mat_pivot(359539)
    p_let_mtx = mat_pivot(240133)
    art3 = {
        "sr_actd_total_partners": int(len(sr_act)),
        "sr_actd_depressed_batch_n": int(len(depressed)),
        "sr_actd_depressed_batch_ri": 12.543,
        "sr_actd_depressed_batch_med_zip": float(depressed["zip"].median()),
        "sr_actd_other_batches_med_ri": float(normal_b["ri_actd"].median()),
        "sr_actd_other_batches_med_zip": float(normal_b["zip"].median()),
        "sr_actd_batch_mwu_p_twosided": float(stats.mannwhitneyu(depressed["zip"], normal_b["zip"], alternative="two-sided").pvalue),
        "sr_lenalidomide_actd_10nM_inh_across_100x_len": [float(p_len_actd.loc[c, 0.01]) for c in [0.3, 3.0, 30.0]],
        "letrozole_mtx_nci60_n_lines": int(len(let_mtx)),
        "letrozole_mtx_nci60_pct_zip_gt_5": float(100.0 * (let_mtx["zip"] > 5.0).mean()),
        "letrozole_mtx_nci60_med_zip": float(let_mtx["zip"].median()),
        "letrozole_mtx_ccrfcem_10nM_inh_across_100x_let": [float(p_let_mtx.loc[c, 0.01]) for c in [0.004, 0.04, 0.4]],
        "pptc2019_ped_tall_pdx_n": int(len(pptc)),
        "pptc2019_ped_tall_cyp19a1_med_fpkm": float(pptc["CYP19A1"].median()),
        "pptc2019_ped_tall_cyp19a1_max_fpkm": float(pptc["CYP19A1"].max()),
    }

    # Artifact 4: P-gp/ABCB1 efflux-reversal inflation & unbound Cmax,u failure
    tall_pgp = pd.read_csv(DATA / "artifact4_almanac_tall_pgp_audit.csv")
    alcl_pgp = pd.read_csv(DATA / "artifact4_almanac_alcl_pgp_audit.csv")
    p_atra_molt = mat_pivot(260209)
    p_cel_ccrf = mat_pivot(310676)
    art4 = {
        "tall_selective_total": int(len(tall_pgp)),
        "tall_pgp_artifact_n": int(tall_pgp["pgp_artifact"].sum()),
        "tall_pgp_artifact_pct": float(100.0 * tall_pgp["pgp_artifact"].mean()),
        "alcl_selective_total": int(len(alcl_pgp)),
        "alcl_pgp_artifact_n": int(alcl_pgp["pgp_artifact"].sum()),
        "alcl_pgp_artifact_pct": float(100.0 * alcl_pgp["pgp_artifact"].mean()),
        "atra_actd_molt4_clin_dose_40nM_10nM_inh_pct": float(p_atra_molt.loc[0.01, 0.04]),
        "atra_actd_molt4_supra_dose_4uM_10nM_inh_pct": float(p_atra_molt.loc[0.01, 4.0]),
        "atra_supra_over_clin_dose_fold": round(4.0 / 0.04, 1),
        "celecoxib_dauno_ccrfcem_clin_dose_100nM_inh_pct": float(p_cel_ccrf.loc[0.02, 0.1]),
        "celecoxib_dauno_ccrfcem_supra_dose_10uM_inh_pct": float(p_cel_ccrf.loc[0.02, 10.0]),
        "celecoxib_supra_over_clin_dose_fold": round(10.0 / 0.1, 1),
        "pptc2019_ped_tall_ptgs2_med_fpkm": float(pptc["PTGS2"].median()),
        "pptc2019_ped_tall_ptgs2_max_fpkm": float(pptc["PTGS2"].max()),
    }

    # Artifact 5: ChEMBL 35 curation bugs (NAPRT 1e6x mM->nM unit bug & MDM2 D/L-enantiomer apomorphine PAINS)
    chembl = json.loads((DATA / "artifact5_chembl35_binding_slice.json").read_text())
    naprt_hits = [a for a in chembl if "NAPRT" in a["genes"] and a["doc_id"] == "CHEMBL4417637"]
    mdm2_apo = [a for a in chembl if "MDM2" in a["genes"] and "APOMORPHINE" in str(a["drug_name"]).upper()]
    art5 = {
        "flagged_chembl_bug_doc_ids": ["CHEMBL4417637", "CHEMBL4017461"],
        "naprt_chembl4417637_entries": [
            {"drug": a["drug_name"], "chembl_listed_ki_nM": a["standard_value_nM"], "doc_id": a["doc_id"]}
            for a in sorted(naprt_hits, key=lambda x: x["standard_value_nM"])
        ],
        "mdm2_apomorphine_chembl4017461_entries": [
            {"drug": a["drug_name"], "ic50_nM": a["standard_value_nM"], "assay_desc": a["assay_desc"]}
            for a in sorted(mdm2_apo, key=lambda x: x["standard_value_nM"])
        ],
    }

    return {
        "upstream_screen_funnel_ledger": ledger,
        "artifact1_mipe4_vs_mipe5_drift": art1,
        "artifact2_ncats_baseline_outliers": art2,
        "artifact3_almanac_batch_control_offset": art3,
        "artifact4_pgp_efflux_and_cmaxu": art4,
        "artifact5_chembl35_unit_and_pains": art5,
    }, (lum, p_ev_mbz, sr_act, let_mtx, tall_pgp, alcl_pgp)


def make_figures(res_p2, data_p2, res_p1, data_p1):
    """Generate 4 publication-grade 300-DPI figures directly from computed data and pinned ledger."""
    meta, cr, lef, lin_rank, expr, g14879, g19069 = data_p2
    lum, p_ev_mbz, sr_act, let_mtx, tall_pgp, alcl_pgp = data_p1
    ledger = res_p1["upstream_screen_funnel_ledger"]

    # --- FIGURE 1: Multi-Database 4-Gate Attrition Funnel (loaded from upstream_screen_funnel_ledger.json + local counts) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5))
    screens = ledger["screens"]
    stages = [s["label"] for s in screens]
    raw_hits = [s["pre_qc_hits"] for s in screens]
    after_g2 = [s["after_gate2_offpatent_nonpt"] for s in screens]
    after_g34 = [s["pass_all_4_gates"] for s in screens]
    x = np.arange(len(stages))
    w = 0.25
    ax1.bar(x - w, raw_hits, w, label="Pre-QC Screen / Binding Hits", color="#94a3b8")
    ax1.bar(x, after_g2, w, label="Off-Patent + Non-P-gp / Non-PT", color="#3b82f6")
    ax1.bar(x + w, after_g34, w, label="Pass Raw QC + Cmax,u + Gate 4", color="#10b981")
    for i, (r1, r2, r3) in enumerate(zip(raw_hits, after_g2, after_g34)):
        ax1.text(i - w, r1 + 3, str(r1), ha="center", va="bottom", fontsize=8)
        ax1.text(i, r2 + 3, str(r2), ha="center", va="bottom", fontsize=8)
        ax1.text(i + w, r3 + 3, str(r3), ha="center", va="bottom", fontsize=9, fontweight="bold", color="#047857" if r3 else "#dc2626")
    ax1.set_xticks(x)
    ax1.set_xticklabels(stages, fontsize=8.0)
    ax1.set_ylabel("Candidate Count (Upstream Audit Ledger)")
    ax1.set_title("A. 4-Gate Clinical-Translation Attrition Across Screens")
    ax1.legend(frameon=False, fontsize=8)
    ax1.set_ylim(0, 255)

    # Panel B: Failure mode breakdown combining local slice counts & upstream ledger counts
    rfm = ledger["rejected_failure_mode_counts"]
    pgp_total = (
        res_p1["artifact4_pgp_efflux_and_cmaxu"]["tall_pgp_artifact_n"]
        + res_p1["artifact4_pgp_efflux_and_cmaxu"]["alcl_pgp_artifact_n"]
    )
    batch_total = (
        res_p1["artifact3_almanac_batch_control_offset"]["sr_actd_depressed_batch_n"]
        + len(res_p1["artifact2_ncats_baseline_outliers"]["corrupted_ncats_block_ids"])
    )
    chembl_bug_n = len(res_p1["artifact5_chembl35_unit_and_pains"]["flagged_chembl_bug_doc_ids"])
    modes = [
        "P-gp / ABCB1\nEfflux Reversal (local)",
        "On-Patent\n(0 US ANDAs, ledger)",
        "Batch / Control-Plate\n& Row Outliers (local)",
        "Unreachable\n>2x Cmax,u (ledger)",
        "Prior Clinical /\nPreclinical Art (ledger)",
        "ChEMBL Unit /\nPAINS Bug (local)",
    ]
    counts = [
        pgp_total,
        rfm["on_patent_0_andas_in_combo_and_chembl"],
        batch_total,
        rfm["unreachable_gt_2x_cmaxu"],
        rfm["prior_clinical_or_preclinical_art"],
        chembl_bug_n,
    ]
    colors = ["#ef4444", "#f97316", "#eab308", "#8b5cf6", "#0ea5e9", "#ec4899"]
    y_pos = np.arange(len(modes))
    ax2.barh(y_pos, counts, color=colors, height=0.6)
    for i, c in enumerate(counts):
        ax2.text(c + 2, i, str(c), va="center", fontsize=8.5, fontweight="bold")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(modes, fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlabel("Rejected Candidate Entries Flagged")
    ax2.set_title("B. Dominant Failure Modes Caught by Automated Forensics")
    ax2.set_xlim(0, 148)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_repurposing_funnel.png", dpi=300)
    plt.close(fig)

    # --- FIGURE 2: Part II Convergence for Teriflunomide/Leflunomide in ALK+ ALCL ---
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4))
    alcl_mask = meta["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)
    heme_mask = meta["OncotreeLineage"].isin(["Lymphoid", "Myeloid"]) & (~alcl_mask)
    solid_mask = ~meta["OncotreeLineage"].isin(["Lymphoid", "Myeloid"])

    # 2A: DepMap 24Q4 CRISPR UMPS (passes Gate 1) & DHODH (upstream target, fails adjusted Gate 1 OLS)
    ax = axes[0, 0]
    groups_data = [
        cr.loc[alcl_mask, "UMPS"].dropna(), cr.loc[heme_mask, "UMPS"].dropna(), cr.loc[solid_mask, "UMPS"].dropna(),
        cr.loc[alcl_mask, "DHODH"].dropna(), cr.loc[heme_mask, "DHODH"].dropna(), cr.loc[solid_mask, "DHODH"].dropna(),
    ]
    pos = [1, 2, 3, 4.5, 5.5, 6.5]
    cols_b = ["#059669", "#60a5fa", "#cbd5e1", "#059669", "#60a5fa", "#cbd5e1"]
    bp = ax.boxplot(groups_data, positions=pos, widths=0.55, patch_artist=True, showfliers=False)
    for patch, col in zip(bp["boxes"], cols_b):
        patch.set_facecolor(col); patch.set_alpha(0.85)
    for p_i, d_i in [(1, groups_data[0]), (4.5, groups_data[3])]:
        ax.scatter(np.full(len(d_i), p_i) + np.linspace(-0.12, 0.12, len(d_i)), d_i, color="#064e3b", s=24, zorder=5)
    ax.axhline(-0.5, ls="--", color="#dc2626", lw=0.9, alpha=0.7)
    ax.set_xticks(pos)
    ax.set_xticklabels(["ALK+\nALCL\n(n=7)", "Other\nHeme", "Solid\nTumors", "ALK+\nALCL\n(n=7)", "Other\nHeme", "Solid\nTumors"], fontsize=7.8)
    ax.set_ylabel("DepMap 24Q4 CRISPR Gene Effect (Chronos)")
    u_q = res_p2["gate1_genes"]["UMPS"]["q_adj"]
    d_q = res_p2["gate1_genes"]["DHODH"]["q_adj"]
    ax.set_title(f"A. Gate 1: UMPS (q={u_q:.3f}) vs Upstream DHODH (q={d_q:.2f}, ns)")
    ax.text(2.0, 0.25, "UMPS (Gate 1 PASS)", ha="center", fontweight="bold", fontsize=8.5, color="#065f46")
    ax.text(5.5, 0.25, "DHODH (OLS ns)", ha="center", fontweight="bold", fontsize=8.5, color="#475569")

    # 2B: Top 10 most sensitive cancer lineages to Leflunomide in GDSC2 (showing 100 uM MAX_CONC & 162 uM pan-cancer med)
    ax = axes[0, 1]
    top10 = lin_rank.head(10).copy()
    clean_lbl = {
        "Anaplastic Large-Cell Lymphoma ALK Positive": "ALK+ ALCL (Pediatric)",
        "Chronic Myeloid Leukemia, BCR-ABL1+": "CML (BCR-ABL1+)",
        "T-Lymphoblastic Leukemia/Lymphoma": "T-ALL",
        "Diffuse Large B-Cell Lymphoma, NOS": "DLBCL (NOS)",
        "B-Lymphoblastic Leukemia/Lymphoma": "B-ALL",
        "Adult T-Cell Leukemia/Lymphoma": "Adult T-Cell Leukemia",
    }
    labels_b = [clean_lbl.get(s, s[:26]) for s in top10["OncotreeSubtype"]]
    bar_c = ["#059669" if "ALK+" in lb else "#64748b" for lb in labels_b]
    y_p = np.arange(len(top10))
    ax.barh(y_p, top10["med_ic50_uM"], color=bar_c, height=0.62)
    for i, (ic, zv, nn) in enumerate(zip(top10["med_ic50_uM"], top10["med_Z"], top10["n"])):
        ax.text(ic + 2.0, i, f"{ic:.1f} uM (Z={zv:+.2f}, n={nn})", va="center", fontsize=7.2, fontweight="bold" if i == 0 else "normal")
    ax.set_yticks(y_p)
    ax.set_yticklabels(labels_b, fontsize=7.6)
    ax.invert_yaxis()
    g2_d = res_p2["gate2_gdsc2_leflunomide"]
    ax.axvline(g2_d["max_conc_uM"], ls="--", color="#2563eb", lw=1.0, label=f"Screen max ({g2_d['max_conc_uM']:.0f} uM)")
    ax.axvline(g2_d["other_med_ic50_uM"], ls=":", color="#dc2626", lw=1.2, label=f"Pan-cancer med ({g2_d['other_med_ic50_uM']:.0f} uM, extrap.)")
    ax.set_xlabel("GDSC2 Leflunomide Median Nominal IC50 (uM)")
    ax.set_title(f"B. Gate 2: ALK+ ALCL Ranks #1 of {g2_d['n_subtypes_ranked']} Subtypes (n={g2_d['n_total']})")
    ax.set_xlim(0, 195)
    ax.legend(frameon=False, fontsize=7.4, loc="upper right")

    # 2C: Genome-wide on-target CRISPR-drug correlation (DHODH vs Leflunomide LN_IC50, exact n=558)
    ax = axes[1, 0]
    lef_cr = lef.dropna(subset=["ModelID"]).drop_duplicates("ModelID")
    lef_cr = lef_cr[lef_cr["ModelID"].isin(cr.index)].set_index("ModelID")
    is_a_c = lef_cr["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)
    is_h_c = lef_cr["OncotreeLineage"].isin(["Lymphoid", "Myeloid"]) & (~is_a_c)
    is_s_c = ~lef_cr["OncotreeLineage"].isin(["Lymphoid", "Myeloid"])
    ax.scatter(cr.loc[lef_cr.index[is_s_c], "DHODH"], lef_cr.loc[is_s_c, "LN_IC50"], s=10, color="#cbd5e1", alpha=0.65, label="Solid tumors")
    ax.scatter(cr.loc[lef_cr.index[is_h_c], "DHODH"], lef_cr.loc[is_h_c, "LN_IC50"], s=18, color="#3b82f6", alpha=0.8, label="Other Heme/Lymphoid")
    ax.scatter(cr.loc[lef_cr.index[is_a_c], "DHODH"], lef_cr.loc[is_a_c, "LN_IC50"], s=65, color="#059669", edgecolor="black", lw=0.8, zorder=6, label="ALK+ ALCL (pediatric)")
    r_dh = res_p2["gate2_crispr_drug_correlations"]["DHODH"]
    ax.set_xlabel("DepMap 24Q4 DHODH CRISPR Gene Effect")
    ax.set_ylabel("GDSC2 Leflunomide ln(IC50 uM)")
    ax.set_title(f"C. On-Target Evidence: DHODH #{r_dh['genomewide_rank_of_17916']}/17,916 (n={r_dh['n_all']}, r={r_dh['r_all']:+.3f})")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")

    # 2D: Hypothesized salvage-vulnerability marker UPP1 in ALK+ ALCL
    ax = axes[1, 1]
    e_alcl = expr[expr["OncotreeSubtype"].fillna("").str.contains("Anaplastic Large-Cell Lymphoma ALK Positive", case=False)]["UPP1"].dropna()
    e_lym = expr[(expr["OncotreeLineage"] == "Lymphoid") & (~expr.index.isin(e_alcl.index))]["UPP1"].dropna()
    e_sol = expr[~expr["OncotreeLineage"].isin(["Lymphoid", "Myeloid"])]["UPP1"].dropna()
    bp2 = ax.boxplot([e_alcl, e_lym, e_sol], positions=[1, 2, 3], widths=0.5, patch_artist=True, showfliers=False)
    for patch, col in zip(bp2["boxes"], ["#059669", "#60a5fa", "#cbd5e1"]):
        patch.set_facecolor(col); patch.set_alpha(0.85)
    ax.scatter(np.full(len(e_alcl), 1) + np.linspace(-0.1, 0.1, len(e_alcl)), e_alcl, color="#064e3b", s=28, zorder=5)
    ax.set_xticks([1, 2, 3])
    ax.set_xticklabels([f"ALK+ ALCL\n(n={len(e_alcl)})", f"Other Lymphoid\n(n={len(e_lym)})", f"Solid Tumors\n(n={len(e_sol)})"], fontsize=8.5)
    ax.set_ylabel("UPP1 RNA-seq Expression log2(TPM+1)")
    uf = res_p2["mechanistic_upp1_expr"]["fold_change_vs_lymphoid"]
    up = res_p2["mechanistic_upp1_expr"]["mwu_p_vs_lymphoid_twosided"]
    ax.set_title(f"D. Hypothesized Marker: UPP1 {uf:.0f}x vs Lymphoid (p={up:.1e})")
    fig.tight_layout(pad=1.3)
    fig.savefig(FIG / "fig2_alcl_dhodh_convergence.png", dpi=300)
    plt.close(fig)

    # --- FIGURE 3: Gate 3 Human Biopsies (GSE14879 & GSE19069) + Unbound Human PK vs ChEMBL DHODH Binding ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.6, 4.6))
    genes_p = ["DHODH", "UMPS", "CAD", "CTPS1", "UPP1"]
    x_p = np.arange(len(genes_p))
    w = 0.26

    # 3A: GSE14879 microdissected ALK+ ALCL vs ALK- ALCL vs resting normal human T-cells
    g14 = res_p2["gate3_human_biopsies_GSE14879"]["genes"]
    vals_ap = [g14[g]["med_alk_pos"] for g in genes_p]
    vals_an = [g14[g]["med_alk_neg"] for g in genes_p]
    vals_nt = [g14[g]["med_normal_t"] for g in genes_p]
    ax1.bar(x_p - w, vals_ap, w, label="ALK+ ALCL (n=5)", color="#059669")
    ax1.bar(x_p, vals_an, w, label="ALK- ALCL (n=4)", color="#3b82f6")
    ax1.bar(x_p + w, vals_nt, w, label="Normal Human T (n=31)", color="#cbd5e1")
    for i, g in enumerate(genes_p):
        pv = g14[g]["p_vs_normal_t_twosided"]
        stars = "***" if pv < 1e-3 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else "ns"))
        ax1.text(i - w, vals_ap[i] + 0.15, stars, ha="center", fontsize=8.0, fontweight="bold", color="#065f46")
    ax1.set_xticks(x_p)
    ax1.set_xticklabels(genes_p, fontsize=8.5)
    ax1.set_ylabel("Microdissected Log2 Intensity (GSE14879)")
    ax1.set_title("A. GSE14879: Tumor vs Normal Human T")
    ax1.set_ylim(0, 11.2)
    ax1.legend(frameon=False, fontsize=7.5, loc="upper left")

    # 3B: GSE19069 multicenter bulk biopsies (ALK+ ALCL n=20 vs ALK- ALCL n=9 vs PTCL-NOS n=44; no normal T controls)
    g19 = res_p2["gate3_human_biopsies_GSE19069"]["genes"]
    v19_ap = [g19[g]["med_alk_pos"] for g in genes_p]
    v19_an = [g19[g]["med_alk_neg"] for g in genes_p]
    v19_pt = [g19[g]["med_ptcl_nos"] for g in genes_p]
    ax2.bar(x_p - w, v19_ap, w, label="ALK+ ALCL (n=20)", color="#059669")
    ax2.bar(x_p, v19_an, w, label="ALK- ALCL (n=9)", color="#3b82f6")
    ax2.bar(x_p + w, v19_pt, w, label="PTCL-NOS (n=44)", color="#94a3b8")
    for i, g in enumerate(genes_p):
        pv_pt = g19[g]["p_vs_ptcl_nos_twosided"]
        lbl_s = "lower*" if (pv_pt < 0.05 and v19_ap[i] < v19_pt[i]) else "ns"
        col_s = "#b45309" if lbl_s != "ns" else "#64748b"
        ax2.text(i, max(v19_ap[i], v19_an[i], v19_pt[i]) + 0.18, lbl_s, ha="center", fontsize=7.5, fontweight="bold", color=col_s)
    ax2.set_xticks(x_p)
    ax2.set_xticklabels(genes_p, fontsize=8.5)
    ax2.set_ylabel("Bulk Tumor Log2 Intensity (GSE19069)")
    ax2.set_title("B. GSE19069: Bulk Lymphoma (No Normal T)")
    ax2.set_ylim(0, 13.4)
    ax2.legend(frameon=False, fontsize=7.3, loc="upper left")

    # 3C: Pure Unbound Human Teriflunomide Exposure vs Direct ChEMBL Human DHODH Binding (no fabricated bars!)
    pk = res_p2["gate3_clinical_pk_and_anda"]
    ax3.axvspan(pk["measured_free_ss_nM"][0], pk["measured_free_ss_nM"][1], color="#d1fae5", alpha=0.70, label="Human Free Css,u (14 mg/d)")
    # Rows: Best Ki, IC50 median+IQR, All-B median+IQR, Human Free Css,u range
    y_rows = [0, 1, 2, 3]
    y_labels = [
        f"ChEMBL Best Human Ki\n({pk['chembl_dhodh_best_ki_doc_id']})",
        f"ChEMBL Human IC50\n(med & IQR, n={pk['chembl_dhodh_ic50_n']})",
        f"ChEMBL All-B Assays\n(med & IQR, n={pk['chembl_dhodh_all_b_n']})",
        "Human Free Serum Css,u\n(n=89, PMID:38309248)",
    ]
    # Row 0: Best Ki
    ax3.scatter([pk["chembl_dhodh_best_ki_nM"]], [0], s=85, color="#1d4ed8", edgecolor="black", zorder=5)
    ax3.text(pk["chembl_dhodh_best_ki_nM"] * 1.22, 0, f"{pk['chembl_dhodh_best_ki_nM']:.0f} nM", va="center", fontsize=8.0, fontweight="bold")
    # Row 1: IC50 IQR + median
    ax3.plot(pk["chembl_dhodh_ic50_iqr_nM"], [1, 1], color="#2563eb", lw=4.5, solid_capstyle="round", zorder=4)
    ax3.scatter([pk["chembl_dhodh_ic50_median_nM"]], [1], s=75, color="#1e40af", edgecolor="white", zorder=5)
    ax3.text(pk["chembl_dhodh_ic50_iqr_nM"][1] * 1.18, 1, f"{pk['chembl_dhodh_ic50_median_nM']:.0f} nM\n(IQR {pk['chembl_dhodh_ic50_iqr_nM'][0]:.0f}-{pk['chembl_dhodh_ic50_iqr_nM'][1]:.0f})", va="center", fontsize=7.4, fontweight="bold")
    # Row 2: All-B IQR + median
    ax3.plot(pk["chembl_dhodh_all_b_iqr_nM"], [2, 2], color="#0284c7", lw=4.5, solid_capstyle="round", zorder=4)
    ax3.scatter([pk["chembl_dhodh_all_b_median_nM"]], [2], s=75, color="#0369a1", edgecolor="white", zorder=5)
    ax3.text(pk["chembl_dhodh_all_b_iqr_nM"][1] * 1.18, 2, f"{pk['chembl_dhodh_all_b_median_nM']:.0f} nM\n(IQR {pk['chembl_dhodh_all_b_iqr_nM'][0]:.0f}-{pk['chembl_dhodh_all_b_iqr_nM'][1]:.0f})", va="center", fontsize=7.4, fontweight="bold")
    # Row 3: Human Free Css,u range
    ax3.plot(pk["measured_free_ss_nM"], [3, 3], color="#059669", lw=5.5, solid_capstyle="round", zorder=4)
    ax3.scatter(pk["measured_free_ss_nM"], [3, 3], s=40, color="#065f46", zorder=5)
    ax3.text(pk["measured_free_ss_nM"][1] * 1.15, 3, f"{pk['measured_free_ss_nM'][0]:.0f}-\n{pk['measured_free_ss_nM'][1]:.0f} nM", va="center", fontsize=7.5, fontweight="bold", color="#065f46")

    ax3.set_xscale("log")
    ax3.set_xlim(15, 9000)
    ax3.set_yticks(y_rows)
    ax3.set_yticklabels(y_labels, fontsize=7.6)
    ax3.invert_yaxis()
    ax3.set_xlabel("Unbound Teriflunomide Conc. (nM, log scale)")
    ax3.set_title("C. Unbound Human Css,u vs Human DHODH")
    fig.tight_layout(pad=1.2)
    fig.savefig(FIG / "fig3_patient_biopsies_and_pk.png", dpi=300)
    plt.close(fig)

    # --- FIGURE 4: Part I Public-Screen Artifact Forensics Showcase ---
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2))
    # 4A: NCATS DIPG25 Everolimus + Mebendazole (block 451652) single-row outlier heatmap
    ax = axes[0, 0]
    im = ax.imshow(p_ev_mbz.values, cmap="RdBu_r", vmin=-45, vmax=80, aspect="auto")
    ax.set_xticks(range(len(p_ev_mbz.columns)))
    ax.set_xticklabels([f"{c:.2g}" for c in p_ev_mbz.columns], fontsize=6.8, rotation=45)
    ax.set_yticks(range(len(p_ev_mbz.index)))
    ax.set_yticklabels([f"{r:.2g}" for r in p_ev_mbz.index], fontsize=7.2)
    ax.set_xlabel("Mebendazole (uM)")
    ax.set_ylabel("Everolimus (uM)")
    b_out = res_p1["artifact2_ncats_baseline_outliers"]["dipg25_everolimus_mebendazole_block451652_corrupted_baseline_pct"]
    ax.set_title(f"A. Artifact #2: NCATS DIPG25 Block 451652 ({b_out:.1f}% Row Outlier)")
    ax.axhline(2.5, color="black", lw=1.2, ls="--")
    ax.axhline(3.5, color="black", lw=1.2, ls="--")
    plt.colorbar(im, ax=ax, label="% Inhibition", shrink=0.85)

    # 4B: ALMANAC SR + Actinomycin D batch control-plate artifact (ri=12.543 vs normal batches)
    ax = axes[0, 1]
    dep_b = sr_act[sr_act["ri_actd"].round(3) == 12.543]
    oth_b = sr_act[sr_act["ri_actd"].round(3) != 12.543]
    ax.scatter(oth_b["ri_actd"], oth_b["zip"], s=25, color="#64748b", alpha=0.75, label=f"Other batches (n={len(oth_b)}, med ZIP={oth_b['zip'].median():+.1f})")
    ax.scatter(dep_b["ri_actd"], dep_b["zip"], s=32, color="#dc2626", alpha=0.85, label=f"Batch 347xxx-360xxx (n={len(dep_b)}, ri=12.543, med ZIP={dep_b['zip'].median():+.1f})")
    ax.axhline(10, ls="--", color="#94a3b8", lw=0.9)
    ax.set_xlabel("Single-Agent Actinomycin D Reference Inhibition (RI)")
    ax.set_ylabel("Reported Pair ZIP Synergy Score in SR (ALCL)")
    ax.set_title("B. Artifact #3A: ALMANAC Depressed ActD Control Plate")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")

    # 4C: ALMANAC Letrozole + Methotrexate pan-NCI-60 cliff artifact
    ax = axes[1, 0]
    ax.hist(let_mtx["zip"], bins=18, color="#f59e0b", edgecolor="white", alpha=0.9)
    ax.axvline(5.0, color="#dc2626", ls="--", lw=1.2, label="ZIP = +5 threshold")
    ax.axvline(let_mtx["zip"].median(), color="#1e293b", ls="-", lw=1.5, label=f"Median ZIP = {let_mtx['zip'].median():+.1f}")
    pct5 = res_p1["artifact3_almanac_batch_control_offset"]["letrozole_mtx_nci60_pct_zip_gt_5"]
    cyp_med = res_p1["artifact3_almanac_batch_control_offset"]["pptc2019_ped_tall_cyp19a1_med_fpkm"]
    ax.set_xlabel("Letrozole + Methotrexate ZIP Score Across NCI-60")
    ax.set_ylabel("Number of NCI-60 Cell Lines")
    ax.set_title(f"C. Artifact #3B: Pan-NCI-60 MTX Cliff ({pct5:.1f}% > +5, CYP19A1={cyp_med:.2f} FPKM)")
    ax.legend(frameon=False, fontsize=8)

    # 4D: ALMANAC P-gp / ABCB1 efflux-reversal dominance
    ax = axes[1, 1]
    cats = ["Pediatric T-ALL\n(CCRF-CEM + MOLT-4)", "Pediatric ALK+ ALCL\n(SR = SR-786)"]
    pgp_n = [res_p1["artifact4_pgp_efflux_and_cmaxu"]["tall_pgp_artifact_n"], res_p1["artifact4_pgp_efflux_and_cmaxu"]["alcl_pgp_artifact_n"]]
    non_n = [res_p1["artifact4_pgp_efflux_and_cmaxu"]["tall_selective_total"] - pgp_n[0], res_p1["artifact4_pgp_efflux_and_cmaxu"]["alcl_selective_total"] - pgp_n[1]]
    xc = np.arange(len(cats))
    ax.bar(xc, pgp_n, 0.45, color="#ef4444", label="P-gp/ABCB1 Inhibitor + Substrate Chemo")
    ax.bar(xc, non_n, 0.45, bottom=pgp_n, color="#94a3b8", label="Non-P-gp (subsequently failed batch/Cmax,u/ANDA)")
    for i in range(len(cats)):
        tot = pgp_n[i] + non_n[i]
        ax.text(i, pgp_n[i] / 2, f"{pgp_n[i]}/{tot}\n({100 * pgp_n[i] / tot:.0f}%)", ha="center", va="center", color="white", fontweight="bold", fontsize=9)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("Selective ALMANAC Synergy Hits")
    ax.set_title("D. Artifact #4: P-gp Efflux Reversal Dominates ALMANAC")
    ax.legend(frameon=False, fontsize=7.8, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG / "fig4_artifact_forensics.png", dpi=300)
    plt.close(fig)


def main():
    print("Running BrightBurrow Labs deterministic verification pipeline...")
    res_p2, data_p2 = compute_part2_alcl()
    res_p1, data_p1 = compute_part1_artifacts()
    make_figures(res_p2, data_p2, res_p1, data_p1)

    audit = {
        "project": "BrightBurrow Labs — Pediatric Rare-Cancer Repurposing Audit & DHODH/ALK+ ALCL Discovery",
        "part1_artifact_forensics": res_p1,
        "part2_alk_alcl_dhodh": res_p2,
    }
    out_json = RES / "audit_results.json"
    out_json.write_text(json.dumps(audit, indent=2), encoding="utf-8")

    g1_u = res_p2["gate1_genes"]["UMPS"]
    g1_d = res_p2["gate1_genes"]["DHODH"]
    g2 = res_p2["gate2_gdsc2_leflunomide"]
    r_d = res_p2["gate2_crispr_drug_correlations"]["DHODH"]
    r_j = res_p2["gate2_crispr_drug_correlations"]["JAK3"]
    pk = res_p2["gate3_clinical_pk_and_anda"]
    g14_d = res_p2["gate3_human_biopsies_GSE14879"]["genes"]["DHODH"]
    g14_u = res_p2["gate3_human_biopsies_GSE14879"]["genes"]["UPP1"]
    print(f"  [Part II / Gate 1] ALK+ ALCL (n={res_p2['gate1_alcl_n_clean_lines']}/{res_p2['gate1_total_clean_lines']}, {res_p2['gate1_non_pan_essential_genes_tested']} tested genes): UMPS beta_adj={g1_u['beta_adj']:+.3f}, q_adj={g1_u['q_adj']:.4f} (2-sided MWU p_heme={g1_u['mwu_p_heme_twosided']:.4f}); DHODH beta_adj={g1_d['beta_adj']:+.3f}, p_adj={g1_d['p_adj']:.3f}, q_adj={g1_d['q_adj']:.3f} (2-sided MWU p_heme={g1_d['mwu_p_heme_twosided']:.3f})")
    print(f"  [Part II / Gate 2] GDSC2 Leflunomide (n={g2['n_total']}): ALK+ ALCL rank #{g2['alcl_lineage_rank_of_all_subtypes']}/{g2['n_subtypes_ranked']}, med_IC50={g2['alcl_med_ic50_uM']:.2f} uM vs {g2['other_med_ic50_uM']:.2f} uM (2-sided MW p={g2['mwu_p_all_twosided']:.2e}; full OLS p={g2['ols_hc3_full_missingness_adjusted']['p_asymp']:.4f} [df3 p={g2['ols_hc3_full_missingness_adjusted']['p_small_cluster_df3']:.4f}]; complete-case n={g2['ols_hc3_complete_case_sensitivity']['n']} p={g2['ols_hc3_complete_case_sensitivity']['p_asymp']:.4f})")
    print(f"  [Part II / On-Target] GDSC2 Leflunomide vs CRISPR (n={r_d['n_all']}): DHODH #{r_d['genomewide_rank_of_17916']}/17,916 (r={r_d['r_all']:+.3f}, p={r_d['p_all']:.2e}; heme r={r_d['r_heme']:+.3f}, p={r_d['p_heme']:.4f}); JAK3 all r={r_j['r_all']:+.3f} (heme r={r_j['r_heme']:+.3f}, p={r_j['p_heme']:.4f}; ALCL 0/7 dependent)")
    print(f"  [Part II / Gate 3] GSE14879 (n=5 vs 31 normal T): DHODH p={g14_d['p_vs_normal_t_twosided']:.2e}, UPP1 p={g14_u['p_vs_normal_t_twosided']:.2e}; Free Css,u={pk['measured_free_ss_nM'][0]:.0f}-{pk['measured_free_ss_nM'][1]:.0f} nM ({pk['ratio_cssu_over_med_ic50'][0]:.2f}-{pk['ratio_cssu_over_med_ic50'][1]:.2f}x med IC50={pk['chembl_dhodh_ic50_median_nM']:.0f} nM; {pk['ratio_cssu_over_ki'][0]:.2f}-{pk['ratio_cssu_over_ki'][1]:.2f}x best Ki={pk['chembl_dhodh_best_ki_nM']:.0f} nM)")
    print(f"  [Part I / Artifacts] Reproduced all 5 artifact benchmarks & 4 figures -> {out_json}")


if __name__ == "__main__":
    main()
