# PRIOR_ART.md

- **Generated (UTC):** `2026-12-26T20:52:00Z`
- **Queries Executed:**
  - PubMed primary & hyphen-variant query: `(DHODH OR leflunomide OR teriflunomide OR brequinar OR vidofludimus OR "4SC-101" OR "A77 1726" OR "AG-636" OR "BAY 2402234" OR "PTC299" OR "ASLAN003") AND (SUDHL1 OR "SUDHL-1" OR "SU-DHL-1" OR KARPAS299 OR "KARPAS-299" OR SUPM2 OR "SUP-M2" OR SR786 OR "SR-786" OR "Ki-JK" OR KiJK OR "anaplastic large cell" OR "NPM-ALK" OR "NPM1-ALK" OR ALCL)`
  - PubMed PTCL query: `(DHODH OR leflunomide OR teriflunomide OR "A77 1726" OR "AG-636" OR brequinar) AND ("peripheral T-cell lymphoma" OR PTCL OR "anaplastic large cell" OR "DEL" OR "L82" OR "Ki-JK")`
  - Europe PMC OA full-text queries: `(leflunomide OR teriflunomide OR "A77 1726") AND ("anaplastic large cell" OR "NPM-ALK" OR "SU-DHL-1" OR "SUDHL-1" OR "KARPAS-299" OR "SUP-M2" OR "SR-786")` and `(DHODH OR brequinar OR vidofludimus OR "AG-636") AND ("anaplastic large cell" OR "NPM-ALK" OR "SU-DHL-1" OR "SUDHL-1" OR "KARPAS-299" OR "SUP-M2" OR "SR-786")`
  - ClinicalTrials.gov API v2 queries (exact live counts detailed in Section 1 below), plus Zenodo, OpenAlex, CrossRef, arXiv, and Hexagon.
- **Scope Decision:** `GO (novel off-patent clinical-repurposing hypothesis for FDA-approved generic teriflunomide/leflunomide in pediatric/YA ALK+ ALCL; investigational DHODH lymphoma trials and preclinical studies explicitly cited below)`
  - Across all queried clinical-trial registries and literature databases, **zero** ClinicalTrials.gov trials (`totalCount = 0` for `condition=lymphoma` + `intervention=(leflunomide OR teriflunomide)`) and **zero** preclinical or clinical publications have evaluated FDA-approved generic **teriflunomide** or **leflunomide** in **ALK-positive anaplastic large cell lymphoma (`ALK+ ALCL`)** (or evaluated multi-line pediatric ALK+ ALCL panels, ALK-TKI-resistant models, `UMPS` selective dependency, `UPP1` expression, human ALK+ ALCL biopsy expression, or ALK+ ALCL PDX models).
  - **Closest lymphoma DHODH clinical trials & preclinical prior art (explicitly disclosed below):**
    1. **ClinicalTrials.gov investigational adult lymphoma trials:** `NCT03834584` (`TERMINATED`, sponsor decision) evaluated investigational oral DHODH inhibitor **`AG-636`** in **adult (`≥18 yr`)** advanced lymphoma (WHO 2017 Mature B-cell, Mature T-/NK-cell, and Hodgkin lymphomas), and `NCT06801002` (`RECRUITING`) is evaluating investigational **`JBZ-001` (`HOSU-53`)** in **adult (`≥18 yr`)** solid tumors and **B-cell NHL** (`DLBCL`, `FL`, `MCL` — excluding T-cell lymphoma/ALCL). Neither trial tests pediatric patients or FDA-approved generic teriflunomide/leflunomide.
    2. **Preclinical lymphoma DHODH studies:** McDonald et al. (2020, `PMID:33082276`, Section 2.7) established hematologic/lymphoma pyrimidine-starvation sensitivity with investigational `AG-636`, and Kadir, Othman & Nellore (2020, `PMID:32525770`, Section 2.6) tested investigational `brequinar` and `4SC-101` (`vidofludimus`) in vitro in `Ramos`, single ALCL line `SUDHL-1`, and non-cancerous `RPMI-1788`. Distinct published prior art in T-ALL, B-ALL, and multiple myeloma is also cited verbatim below.

## 1. ClinicalTrials.gov API v2 (Exact Live Counts Verified `2026-12-26T20:51:00Z`)
- Query `condition=lymphoma` AND `intervention=(leflunomide OR teriflunomide)`: **`totalCount = 0`**.
- Query `condition=lymphoma` AND `intervention=(leflunomide OR teriflunomide OR brequinar OR "BAY 2402234" OR ASLAN003 OR PTC299 OR vidofludimus OR "AG-636")`: **`totalCount = 1`** — **`NCT03834584`** (`TERMINATED` due to sponsor decision; *"A Study of AG-636 in the Treatment of Subjects With Advanced Lymphoma"*, adults `≥18 yr`, WHO 2017 Mature B-cell, Mature T-/NK-cell, and Hodgkin lymphomas; investigational `AG-636`, not FDA-approved teriflunomide/leflunomide).
- Query `condition=lymphoma` AND `intervention=DHODH`: **`totalCount = 2`** — **`NCT03834584`** (`TERMINATED`, `AG-636`, adult lymphoma) and **`NCT06801002`** (`RECRUITING`, *"Trial to Evaluate the Safety & Tolerability of JBZ-001 in Pts With Advanced Solid and Hematological Malignancies"*, adults `≥18 yr`, solid tumors and B-cell NHL `DLBCL`/`FL`/`MCL` only; investigational `JBZ-001`).
- Query `condition=(lymphoma OR hematologic)` AND `intervention=(DHODH OR leflunomide OR teriflunomide OR brequinar OR "BAY 2402234" OR ASLAN003 OR PTC299 OR vidofludimus OR "AG-636")`: **`totalCount = 24`** — includes the two investigational adult lymphoma/NHL trials above (`NCT03834584` terminated `AG-636`; `NCT06801002` recruiting `JBZ-001`), myeloid/AML DHODH trials (`NCT03404726` terminated `BAY 2402234`; `NCT07969117` `JBZ-001`), multiple myeloma leflunomide trials (`NCT02509052`, `NCT04370483`, `NCT04508790`, `NCT05014646`), ITP, and CMV/BKV prophylaxis; **`0` trials evaluate teriflunomide or leflunomide in ALCL or any lymphoma, and `0` trials evaluate any DHODH inhibitor in pediatric ALCL**.
- Query `condition=(cancer OR neoplasm OR myeloma OR leukemia OR lymphoma)` AND `intervention=leflunomide`: **`totalCount = 24`** (multiple myeloma, PTEN-altered solid/TNBC `NCT04997993`/`NCT03709446`, pediatric solid tumor IV SU101 `NCT00001573`, GBM `NCT00003293`, CMV prophylaxis `NCT07709013`; **`0` lymphoma antitumor trials**).
- Query `condition=(cancer OR neoplasm OR myeloma OR leukemia OR lymphoma)` AND `intervention=teriflunomide`: **`totalCount = 2`** (MS skin cancer observational `NCT06705608` and TNBC `NCT03709446`; **`0` lymphoma antitumor trials**).

## 2. Closest Competing Published Literature (Verbatim Quotes + UTC Timestamps)

### 2.1 Teriflunomide in T-Cell Acute Lymphoblastic Leukemia (T-ALL — distinct entity, not ALK+ ALCL)
- **Citation:** Yang et al., *Annals of Hematology* | PubMed `PMID:39377943` | DOI `10.1007/s00277-024-05998-0` | Published `2024 Dec` | Checked `2026-12-26T19:54:00Z` | https://pubmed.ncbi.nlm.nih.gov/39377943/
- **Verbatim abstract quote (Abstract, p. 1):**
  > "Here, we investigated the potential anticancer effects of TRF on T-ALL cells, and the results showed that TRF inhibited cell proliferation, caused S-phase cell cycle arrest, and promoted apoptosis of T-ALL (MOLT4 and JURKAT) cell lines. In addition, TRF reduced the infiltration capacity of T-ALL cells in T-ALL xenograft mice while up-regulating the expression of P53 and BTG2."
- **Distinction:** Evaluates T-ALL (`MOLT4`, `JURKAT`) — does not study ALK+ ALCL (*NPM1-ALK*+ peripheral T-cell lymphoma), `UMPS` selective dependency, or `UPP1` overexpression.

### 2.2 DHODH Inhibition in Chemoresistant B-Cell Acute Lymphoblastic Leukemia (B-ALL — distinct entity)
- **Citation:** Liu et al., *Blood* | PubMed `PMID:41576347` | DOI `10.1182/blood.2025029264` | Published `2026 May 14` | Checked `2026-12-26T19:55:10Z` | https://pubmed.ncbi.nlm.nih.gov/41576347/
- **Verbatim abstract quote (Abstract, p. 1):**
  > "In this study, we connect these observations by showing that B-ALL cells with active mTOR signaling, marked by high phosphorylated ribosomal protein S6 (pS6+), are glucose dependent. Isotope tracing confirms that pS6+ cells are highly glycolytic and rely on glucose for de novo nucleotide synthesis."
- **Distinction:** Evaluates B-ALL (`pS6+` B-lineage leukemia) — does not evaluate ALK+ ALCL, teriflunomide/leflunomide in ALCL, or `UPP1`.

### 2.3 Phase 1 Repurposing of Oral Leflunomide in Relapsed/Refractory Multiple Myeloma (`NCT02509052`)
- **Citation:** Rosenzweig et al., *Leukemia & Lymphoma* | PubMed `PMID:32268821` | DOI `10.1080/10428194.2020.1742900` | Published `2020 Jul` | Checked `2026-12-26T19:59:10Z` | https://pubmed.ncbi.nlm.nih.gov/32268821/
- **Verbatim abstract quote (Abstract, p. 1):**
  > "We conducted a phase 1 study (clinicaltrials.gov: NCT02509052) of single agent leflunomide in patients with relapsed/refractory MM (≥3 prior therapies). At dose levels 1 and 2 (20 and 40 mg), no dose-limiting toxicities (DLTs) were observed. At dose level 3 (60 mg), one patient experienced elevated alanine aminotransferase; an additional three patients were enrolled at this dose level without further DLTs."
- **Distinction & Synergy:** Provides direct oncology Phase I human safety and exposure precedent (`20–60 mg/day` oral leflunomide) in plasma-cell myeloma, while leaving ALK+ ALCL untested.

### 2.4 Direct Human Steady-State Free and Total Serum Teriflunomide PK (`n = 89` Patients; Steady-State Subset)
- **Citation:** Kusnirikova et al., *Journal of the Neurological Sciences* | PubMed `PMID:38309248` | DOI `10.1016/j.jns.2024.122910` | Published `2024 Mar 15` | Checked `2026-12-26T20:04:10Z` | https://pubmed.ncbi.nlm.nih.gov/38309248/
- **Verbatim abstract quote (Abstract, Results, p. 1):**
  > "In the steady-state group, total teriflunomide concentrations ranged from 14.7 to 144.2 mg/L, while free concentrations from 31.1 to 389.7 μg/L. ... In the steady-state group, a significant inverse correlation was found between absolute peripheral blood lymphocyte count and both total and free teriflunomide serum concentrations."
- **Role:** Primary human clinical-pharmacology benchmark establishing unbound steady-state exposure (`115.1–1,442.2 nM`) and wide ~10-fold inter-patient variability requiring therapeutic drug monitoring (TDM).

### 2.5 Pediatric Phase I Trial of Intravenous Leflunomide (`SU101`)
- **Citation:** Adamson et al., *Cancer Chemotherapy and Pharmacology* | PubMed `PMID:14999430` | DOI `10.1007/s00280-004-0769-2` | Published `2004 Jun` | Checked `2026-12-26T20:04:10Z` | https://pubmed.ncbi.nlm.nih.gov/14999430/
- **Verbatim abstract quote (Abstract, Results & Conclusions, p. 1):**
  > "Patients between 3 and 21 years of age with CNS malignancy, neuroblastoma, or sarcoma refractory to standard therapy were eligible. ... The maximum tolerated dose of SU101 is 390 mg/m(2) per day for 4 days repeated every 3 weeks."
- **Distinction:** Enrolled pediatric solid tumors (CNS, neuroblastoma, sarcoma) only; did not enroll lymphoma or ALK+ ALCL.

### 2.6 Investigational DHODH Inhibitors (`Brequinar` & `4SC-101`/Vidofludimus) in Burkitt Lymphoma (`Ramos`) and Single ALCL Line (`SUDHL-1`)
- **Citation:** Kadir, Othman & Nellore, *Current Pharmaceutical Biotechnology* | PubMed `PMID:32525770` | DOI `10.2174/1389201021666200611113734` | Published `2020` | Checked `2026-12-26T20:42:00Z` | https://pubmed.ncbi.nlm.nih.gov/32525770/
- **Verbatim abstract quote (Abstract, p. 1):**
  > "Ramos, SUDHL-1 and RPMI-1788 cells are fast-growing cells with equal expression of DHODH enzyme and sensitivity to DHODH inhibitors that showed that the inhibition of DHODH was not cancer-specific. In ATP depletion assay, the non-cancerous RPMI-1788 cells showed only a minor ATP reduction compared to Ramos and SUDHL-1 (cancer) cells."
- **Distinction & Caveat:** Evaluates non-FDA-approved investigational agents (`brequinar` and `4SC-101`/vidofludimus) in vitro in `Ramos`, one ALK+ ALCL line (`SUDHL-1`), and non-cancerous `RPMI-1788` without testing FDA-approved generic `teriflunomide`/`leflunomide`, without identifying `ALK+ ALCL` subtype selectivity across multi-line/biopsy screens, and without physiological-uridine, ALKi-resistant, or in vivo testing. Simultaneously corroborates `SU-DHL-1` ATP depletion upon DHODH blockade while flagging that non-cancerous proliferating lymphoblastoid cells (`RPMI-1788`) also arrest.

### 2.7 Clinical-Stage Investigational DHODH Inhibitor `AG-636` in Hematologic Malignancies and Lymphoma (Preclinical Basis for `NCT03834584`)
- **Citation:** McDonald et al., *Molecular Cancer Therapeutics* | PubMed `PMID:33082276` | DOI `10.1158/1535-7163.MCT-20-0550` | Published `2020 Dec` | Checked `2026-12-26T20:51:00Z` | https://pubmed.ncbi.nlm.nih.gov/33082276/
- **Verbatim abstract quote (Abstract, p. 1):**
  > "We performed a chemical biology screen that revealed a strong enrichment in sensitivity to a novel dihydroorotate dehydrogenase (DHODH) inhibitor, AG-636, in cancer cell lines of hematologic versus solid tumor origin. Differential AG-636 activity translated to the in vivo setting, with complete tumor regression observed in a lymphoma model. Dissection of the relationship between uridine availability and response to AG-636 revealed a divergent ability of lymphoma and solid tumor cell lines to survive and grow in the setting of depleted extracellular uridine and DHODH inhibition."
- **Distinction & Synergy:** Provides foundational preclinical proof-of-concept for pyrimidine starvation in lymphoma with investigational `AG-636` (leading to terminated adult Phase I trial `NCT03834584`), while not evaluating FDA-approved off-patent generic `teriflunomide`/`leflunomide`, pediatric `ALK+ ALCL` `UMPS` selective dependency (`q_adj = 0.0303`), GDSC2 subtype ranking (`#1/55`), or pediatric/LMIC repurposing.

## 3. Zenodo (v1 Publication Date + Concept ID, Checked `2026-12-26T19:58:15Z`)
Zero Zenodo records evaluate DHODH, leflunomide, or teriflunomide in ALCL. Closest returned ALCL records (all unrelated clinical case reports or metagenomics):
- **A Case of an Unusually Aggressive Cutaneous Anaplastic Large T-Cell Lymphoma in a Young Patient** — Concept `800466` | **v1:** `2016-10-19` (`10.19070/2167-9118-1600021`) | Clinical case report only; no DHODH/leflunomide content.
- **Metagenomic analysis to identify novel infectious agents in systemic anaplastic large cell lymphoma** — Concept `4660289` | **v1:** `2021-04-02` (`10.5281/zenodo.4660290`) | Viral metagenomics only; no drug repurposing.
- **Persistent lactic acidosis without shock in ALK-positive anaplastic large cell lymphoma: A case report and literature review** — Concept `17513701` | **v1:** `2025-11-03` (`10.5281/zenodo.17513702`) | Case report only; no DHODH/leflunomide content.

## 4. Hexagon, OpenAlex, Europe PMC, CrossRef, & arXiv (`2026-12-26T20:52:00Z`)
- **Hexagon (`hexagonmath.org`):** Live search `site:hexagonmath.org "DHODH" OR "anaplastic large cell" OR "leflunomide" OR "teriflunomide"` returned `0` results.
- **OpenAlex:** Query `"anaplastic large cell lymphoma DHODH leflunomide teriflunomide"` returned 6 general MS/immunomodulator review articles (`0` ALCL preclinical or clinical evaluations of teriflunomide/leflunomide).
- **Europe PMC (OA full text):** Expanded hyphen-variant queries returned `0` experimental or clinical studies testing `teriflunomide` or `leflunomide` in ALK+ ALCL (unrelated rheumatology/MS case reports and reviews only); DHODH/brequinar/vidofludimus/AG-636 query returned `PMID:32525770` and `PMID:33082276` (cited verbatim in Sections 2.6 and 2.7 above) and unrelated ferroptosis/purine reviews.
- **arXiv / CrossRef:** Zero preprints or papers linking FDA-approved `teriflunomide` or `leflunomide` to ALK+ ALCL treatment.
- **Competing GitHub PRs / Desk:** Not applicable (original translational oncology study; no competing PRs).
