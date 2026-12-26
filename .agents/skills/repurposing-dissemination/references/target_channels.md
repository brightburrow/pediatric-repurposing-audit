# Target Dissemination Channels Reference (`pediatric-repurposing-audit`)

Verify every URL, open cycle, and eligibility rule live right before drafting any submission. **Never submit forms or send emails without explicit user approval.**

---

## 1. Cross-Disease Off-Patent Repurposing Intake Portals

### Every Cure (`https://everycure.org/ideas`)
- **Type:** Open public Drug Repurposing Ideas / Hypothesis Submission Portal (welcomes external computational, clinical, and literature-backed off-patent drug nominations).
- **Review Criteria Alignment:** Unmet need, mechanistic plausibility, human clinical pharmacology (`IC50` vs. unbound `Css,u`), safety/FAERS/label audit, and trial/validation readiness—directly matched to our 4-gate archive.
- **Fit for Current Archive:**
  - **Part II (Primary nomination):** `Teriflunomide` (10 active US ANDAs) / `Leflunomide` (8 active US ANDAs) in relapsed/ALKi-resistant pediatric/YA `ALK+ ALCL` (and LMIC access), proposing the 1-week physiological-uridine Gate 0 validation assay before PDX investment.
  - **Part I (Platform/QC value-add):** Offer our deterministic 5-artifact forensics detectors (NCATS MIPE drift, single-row outliers, NCI-ALMANAC control-plate batch shifts, P-gp efflux inflation, ChEMBL unit/PAINS bugs) as an open-source QC benchmark.

### Cures Within Reach (`https://cureswithinreach.org`)
- **Type:** Nonprofit funding proof-of-concept clinical repurposing trials for off-patent/generic drugs in rare diseases and pediatric cancers.
- **Eligibility Caveat (Verify Live):** Typically funds **academic/clinical investigators at medical institutions** via periodic RFAs rather than accepting standalone computational-only forms. Best engaged **jointly with a pediatric oncology PI partner** (e.g., COG ANHL / EICNHL investigator) *after* Gate 0 wet-lab validation passes.

---

## 2. Current Winning Cohort (`ALK+ ALCL`) — Consortia & Lead PDX Labs

### Pediatric `ALK+ ALCL` Consortia
- **ERIA — European Research Initiative on ALK-Related Malignancies (`https://erialcl.net`):** Dedicated translational research network bridging basic ALK biology, ALK-inhibitor resistance, and preclinical models in pediatric `ALK+ ALCL`.
- **EICNHL — European Inter-Group for Childhood Non-Hodgkin Lymphoma (`https://eicnhl.eu`):** International cooperative clinical trials group running landmark pediatric ALCL protocols (e.g., `ALCL99`, vinblastine risk-adapted regimens).
- **COG ANHL (Children's Oncology Group Non-Hodgkin Lymphoma Committee):** North American pediatric ALCL clinical trial network.

### Lead Academic PDX / ALKi-Resistance Custodians (Cap: 2–3 Labs, Staged Sequentially)
Look up current corresponding-author emails from recent primary publications and verify domain DNS MX records before storing privately in `private_outreach/` (never commit personal emails to public git):
1. **Weill Cornell Medicine (Inghirami lab):** Comprehensive human T-cell lymphoma & `ALK+ ALCL` PDX biorepositories.
2. **Boston Children's Hospital / Harvard Medical School (Chiarle lab):** NPM-ALK lymphomagenesis, ALK TKI resistance mechanisms, and `ALK+ ALCL` preclinical models.
3. **University of Cambridge / ERIA (Turner lab):** Pediatric `ALK+ ALCL` CRISPR screens, ALKi-resistant cell/PDX models, and direct EICNHL translational bridge.

---

## 3. Conditional Channels (ONLY If Future Cohorts in This Repo Yield a 4-Gate Survivor)

Do **not** contact solid-tumor foundations for the current `ALK+ ALCL` candidate. Use these only if future pediatric solid-tumor cohorts in this project pass all 4 gates:
- **Chordoma (`TBXT`):** Chordoma Foundation Drug Screening Program (`https://www.chordomafoundation.org`) — evaluates externally nominated compounds in chordoma cell lines and PDX models.
- **DIPG / DMG (`H3K27M`):** ChadTough Defeat DIPG (`https://chadtough.org`) and PNOC — Pediatric Neuro-Oncology Consortium (`https://pnoc.us`).
- **Ewing / Synovial Sarcoma / RMS:** Sarcoma Foundation of America (`https://www.curesarcoma.org`) and Alex's Lemonade Stand Foundation (`https://www.alexslemonade.org`).
- **ATRT / Malignant Rhabdoid Tumor (`SMARCB1`):** Cure ATRT Now, Alex's Lemonade Stand Foundation, and NCI Pediatric Preclinical In Vivo Testing Program (**NCI PIVOT** — note: verify formal NCI/CTEP nomination pathway rather than cold emailing).

---

## 4. Private Outreach Ledger Schema (`private_outreach/OUTREACH_LOG.json`)

Keep strictly inside gitignored `private_outreach/`:
```json
{
  "project": "pediatric-repurposing-audit",
  "public_github_url": "",
  "zenodo_concept_doi": "",
  "entries": [
    {
      "wave": 1,
      "target_org_or_lab": "",
      "channel": "portal | email",
      "verified_url_or_mx": "",
      "user_approved_utc": "",
      "sent_utc": "",
      "status": "draft | approved | sent | replied | followed_up_once | closed",
      "followup_sent_utc": null,
      "outcome_notes": "",
      "zenodo_v1_1_updated": false
    }
  ]
}
```
