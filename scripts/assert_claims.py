#!/usr/bin/env python3
"""Strict numerical assertion suite validating headline claims against results/audit_results.json."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
d = json.loads((ROOT / "results" / "audit_results.json").read_text())
p1 = d["part1_artifact_forensics"]
p2 = d["part2_alk_alcl_dhodh"]

checks = [
    # Part II: ALK+ ALCL / DHODH -> UMPS
    ("gate1_alcl_n_clean_lines == 7", p2["gate1_alcl_n_clean_lines"] == 7),
    ("gate1_total_clean_lines == 1126", p2["gate1_total_clean_lines"] == 1126),
    ("gate1_n_heme_other == 123", p2["gate1_n_heme_other"] == 123),
    ("gate1_non_pan_essential_genes_tested == 16071", p2["gate1_non_pan_essential_genes_tested"] == 16071),
    ("gate1_ols_verification_max_abs_diff < 1e-10", p2["gate1_ols_verification_max_abs_diff"] < 1e-10),
    ("UMPS q_adj < 0.05", p2["gate1_genes"]["UMPS"]["q_adj"] < 0.05),
    ("UMPS frac_alcl_lt_m05 == 1.0", p2["gate1_genes"]["UMPS"]["frac_alcl_lt_m05"] == 1.0),
    ("UMPS mwu_p_heme_twosided < 0.05", p2["gate1_genes"]["UMPS"]["mwu_p_heme_twosided"] < 0.05),
    ("DHODH Gate 1 null disclosed (q_adj > 0.50)", p2["gate1_genes"]["DHODH"]["q_adj"] > 0.50),
    ("JAK3 ALCL 0/7 dependent", p2["gate1_genes"]["JAK3"]["frac_alcl_lt_m05"] == 0.0),
    ("GDSC2 Leflunomide ALCL rank == 1", p2["gate2_gdsc2_leflunomide"]["alcl_lineage_rank_of_all_subtypes"] == 1),
    ("GDSC2 Leflunomide ALCL 4/4 within MAX_CONC", p2["gate2_gdsc2_leflunomide"]["alcl_n_within_max_conc"] == 4),
    ("GDSC2 Leflunomide full OLS p_asymp < 0.025", p2["gate2_gdsc2_leflunomide"]["ols_hc3_full_missingness_adjusted"]["p_asymp"] < 0.025),
    ("GDSC2 Leflunomide complete-case OLS p_asymp < 0.025", p2["gate2_gdsc2_leflunomide"]["ols_hc3_complete_case_sensitivity"]["p_asymp"] < 0.025),
    ("GDSC2 Leflunomide 2-sided MWU vs lymph < 0.02", p2["gate2_gdsc2_leflunomide"]["mwu_p_lymph_twosided"] < 0.02),
    ("GDSC2 Leflunomide non-extrapolated AUC 2-sided MWU all < 1e-4 & lymph < 0.03", p2["gate2_gdsc2_leflunomide"]["non_extrapolated_auc_sensitivity"]["mwu_p_all_twosided"] < 1e-4 and p2["gate2_gdsc2_leflunomide"]["non_extrapolated_auc_sensitivity"]["mwu_p_lymph_twosided"] < 0.03),
    ("GDSC2 Leflunomide AUC vs DHODH & UMPS CRISPR p < 1e-7", p2["gate2_gdsc2_leflunomide"]["non_extrapolated_auc_sensitivity"]["crispr_auc_correlations"]["DHODH"]["p_all"] < 1e-7 and p2["gate2_gdsc2_leflunomide"]["non_extrapolated_auc_sensitivity"]["crispr_auc_correlations"]["UMPS"]["p_all"] < 1e-7),
    ("DHODH exact n=558 rank == 7", p2["gate2_crispr_drug_correlations"]["DHODH"]["genomewide_rank_of_17916"] == 7),
    ("UMPS exact n=558 rank == 15", p2["gate2_crispr_drug_correlations"]["UMPS"]["genomewide_rank_of_17916"] == 15),
    ("DHODH p_all < 1e-15", p2["gate2_crispr_drug_correlations"]["DHODH"]["p_all"] < 1e-15),
    ("DHODH p_heme < 0.01", p2["gate2_crispr_drug_correlations"]["DHODH"]["p_heme"] < 0.01),
    ("AHR pan-cancer & heme null", p2["gate2_crispr_drug_correlations"]["AHR"]["p_all"] > 0.50 and p2["gate2_crispr_drug_correlations"]["AHR"]["p_heme"] > 0.50),
    ("LCK pan-cancer & heme null", p2["gate2_crispr_drug_correlations"]["LCK"]["p_all"] > 0.50 and p2["gate2_crispr_drug_correlations"]["LCK"]["p_heme"] > 0.50),
    ("PDGFRB pan-cancer & heme null", p2["gate2_crispr_drug_correlations"]["PDGFRB"]["p_all"] > 0.20 and p2["gate2_crispr_drug_correlations"]["PDGFRB"]["p_heme"] > 0.20),
    ("PRISM Brequinar n=4 ALCL lines with lower_limit", len(p2["gate2_prism20q2_brequinar_alcl"]) == 4 and all(x["lower_limit"] is not None for x in p2["gate2_prism20q2_brequinar_alcl"])),
    ("GSE14879 DHODH 2-sided p < 0.005", p2["gate3_human_biopsies_GSE14879"]["genes"]["DHODH"]["p_vs_normal_t_twosided"] < 0.005),
    ("GSE14879 UMPS 2-sided p < 0.005", p2["gate3_human_biopsies_GSE14879"]["genes"]["UMPS"]["p_vs_normal_t_twosided"] < 0.005),
    ("GSE14879 UPP1 2-sided p < 1e-5", p2["gate3_human_biopsies_GSE14879"]["genes"]["UPP1"]["p_vs_normal_t_twosided"] < 1e-5),
    ("GSE19069 n_alk_pos == 20 & no normal T controls", p2["gate3_human_biopsies_GSE19069"]["n_alk_pos"] == 20 and p2["gate3_human_biopsies_GSE19069"]["has_normal_t_controls"] is False),
    ("Teriflunomide >= 10 active ANDAs", p2["gate3_clinical_pk_and_anda"]["teriflunomide_active_andas"] >= 10),
    ("Leflunomide >= 8 active ANDAs", p2["gate3_clinical_pk_and_anda"]["leflunomide_active_andas"] >= 8),
    ("Unbound Css,u / best Ki >= 3.5x", p2["gate3_clinical_pk_and_anda"]["ratio_cssu_over_ki"][0] >= 3.5),
    ("Unbound Css,u / med IC50 upper >= 4.0x", p2["gate3_clinical_pk_and_anda"]["ratio_cssu_over_med_ic50"][1] >= 4.0),

    # Part I: 5 Public-Database Artifacts
    ("Artifact 1 MIPE 4.0 active=3 cytotoxic=4", p1["artifact1_mipe4_vs_mipe5_drift"]["mipe4_active_n"] == 3 and p1["artifact1_mipe4_vs_mipe5_drift"]["mipe4_cytotoxic_n"] == 4),
    ("Artifact 1 MIPE 5.0 active=0 cytotoxic=0", p1["artifact1_mipe4_vs_mipe5_drift"]["mipe5_active_n"] == 0 and p1["artifact1_mipe4_vs_mipe5_drift"]["mipe5_cytotoxic_n"] == 0),
    ("Artifact 2 DIPG25 block 451652 outlier < -35%", p1["artifact2_ncats_baseline_outliers"]["dipg25_everolimus_mebendazole_block451652_corrupted_baseline_pct"] < -35.0),
    ("Artifact 2 TC-32 block 462765 outlier < -120%", p1["artifact2_ncats_baseline_outliers"]["ewing_mefloquine_prazosin_block462765_corrupted_baseline_pct"] < -120.0),
    ("Artifact 3 SR ActD 2-sided batch MWU p < 1e-6", p1["artifact3_almanac_batch_control_offset"]["sr_actd_batch_mwu_p_twosided"] < 1e-6),
    ("Artifact 3 Letrozole+MTX >60% ZIP>5 & PPTC CYP19A1 < 0.1", p1["artifact3_almanac_batch_control_offset"]["letrozole_mtx_nci60_pct_zip_gt_5"] > 60.0 and p1["artifact3_almanac_batch_control_offset"]["pptc2019_ped_tall_cyp19a1_med_fpkm"] < 0.1),
    ("Artifact 4 T-ALL P-gp == 75% & PPTC PTGS2 == 0", p1["artifact4_pgp_efflux_and_cmaxu"]["tall_pgp_artifact_pct"] == 75.0 and p1["artifact4_pgp_efflux_and_cmaxu"]["pptc2019_ped_tall_ptgs2_med_fpkm"] == 0.0),
    ("Artifact 5 NAPRT >= 4 & MDM2 apomorphine == 2", len(p1["artifact5_chembl35_unit_and_pains"]["naprt_chembl4417637_entries"]) >= 4 and len(p1["artifact5_chembl35_unit_and_pains"]["mdm2_apomorphine_chembl4017461_entries"]) == 2),
]

for fig_name in [
    "fig1_repurposing_funnel.png",
    "fig2_alcl_dhodh_convergence.png",
    "fig3_patient_biopsies_and_pk.png",
    "fig4_artifact_forensics.png",
]:
    p = ROOT / "figures" / fig_name
    checks.append((f"Figure exists & >40KB: {fig_name}", p.exists() and p.stat().st_size > 40_000))

pdf_p = ROOT / "dossier" / "BrightBurrow_ALK_ALCL_DHODH_Brief.pdf"
checks.append(("4-page PDF brief exists & >500KB", pdf_p.exists() and pdf_p.stat().st_size > 500_000))

for label, ok in checks:
    assert ok, f"ASSERTION FAILED: {label}"

print(f"ALL {len(checks)} NUMERICAL & ARTIFACT ASSERTIONS PASSED!")
