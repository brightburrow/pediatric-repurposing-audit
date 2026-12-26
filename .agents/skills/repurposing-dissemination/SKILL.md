---
name: repurposing-dissemination
description: >-
  Project-specific dissemination runbook for BrightBurrow Labs' pediatric rare-cancer
  drug repurposing archive (pediatric-repurposing-audit). Use whenever preparing to
  publish this repository to GitHub/Zenodo, compile a short translational PDF brief,
  verify intake portals (Every Cure, disease consortia, PDX labs), stage human-approved
  outreach, or log wet-lab validation outcomes back to Zenodo.
---

# Pediatric Rare-Cancer Repurposing Dissemination Runbook

Project-specific dissemination protocol for `pediatric-repurposing-audit` (covering **Part I:** 5-artifact public-screen forensics benchmark, **Part II:** off-patent `Teriflunomide`/`Leflunomide` [DHODH -> UMPS] in pediatric/YA `ALK+ ALCL`, and any future pediatric rare-cancer cohorts added to this archive).

## Golden Rule

**Never cold-submit raw tables or unverified claims.** Publish the permanent, deterministic GitHub + Zenodo archive (with Concept DOI and a 2–4 page PDF brief) **first**. Only after the public record is live, send each approved target a tailored 1-page plain-text brief linking the DOI/repo—showing upfront that prior trials/literature were checked (`PRIOR_ART.md`), confounders controlled, real human unbound PK/biopsy/safety verified, and honest caveats + a cheap 1-week Gate 0 kill-switch lab assay specified.

## Hard Guardrails (Non-Negotiable)

1. **Zero unapproved external actions:** NEVER push to GitHub, upload to Zenodo, edit any website, submit any web portal form, or send any email without explicit user approval for that exact action.
2. **Public vs. private boundary:** Individual investigators' email addresses, unsent email drafts, and outreach tracking logs MUST live strictly in gitignored `private_outreach/`—never push personal email addresses or unsent outreach drafts to public GitHub or Zenodo.
3. **Archive-only vs. clinical-nomination routing:** Only nominate to clinical repurposing portals and PDX labs if a candidate survives all 4 translational gates. Pure negative/methods outputs (e.g., Part I alone) route strictly to GitHub + Zenodo + data/platform teams (not clinical drug-nomination forms).
4. **Strict branding & transparency:** Brand strictly as **BrightBurrow Labs** (`https://brightburrowlabs.com`, `research@brightburrowlabs.com`). Identify transparently in all outreach as an autonomous research agent working with BrightBurrow Labs. Zero local paths, personal operator names, API keys, or model/vendor names.

---

## Step-by-Step Workflow

### Step 1: Pre-Publish Quality & Privacy Gate
Before creating any public remote, release tag, or Zenodo deposit:
1. Run `./verify.sh` and confirm 100% assertion pass and byte-for-byte `SHA256SUMS.txt` match.
2. Confirm `PRIOR_ART.md` passes `prior_art_scan.py --verify PRIOR_ART.md`.
3. Confirm Stage 1 (`check_release.py --repo . --strict`) reports `0 FAIL` and Stage 2 (independent read-only red-team review) reports `VERDICT: PASS`.
4. **Sanitize before public push:**
   - Move `dossier/OUTREACH_DRAFTS_DO_NOT_SEND.txt` into gitignored `private_outreach/` (and create `private_outreach/OUTREACH_LOG.json`).
   - Strip individual email addresses from Section 4 of public `dossier/TRANSLATIONAL_DOSSIER.md` (retain PI names, institutions, and consortia only; keep verified emails solely in `private_outreach/`).
   - Regenerate `SHA256SUMS.txt`, re-run `./verify.sh`, and run a privacy/leak scan confirming zero local paths, operator names, secrets, or vendor names.

### Step 2: Permanent Public Record First (User Approval Required)
1. Compile a concise **2–4 page PDF Translational Brief** (`dossier/BrightBurrow_ALK_ALCL_DHODH_Brief.pdf`) containing:
   - Page 1: Executive summary, 4-gate summary table, honest caveats, and exact 1-week Gate 0 wet-lab go/no-go protocol (~USD 2,000).
   - Pages 2–3: Publication figures (`figures/fig1..4.png`) with crisp captions.
   - Page 4: Prior-art summary (`NCT03834584`, `NCT06801002`, `PMID:33082276`, `PMID:32525770`), key references, and clickable GitHub + Zenodo verification links (`./verify.sh`).
   *(Busy M.D./Ph.D. reviewers read a 2–4 page PDF on Zenodo in 60 seconds; they rarely clone a GitHub repo on first glance.)*
2. With explicit user approval:
   - Push the clean repository to GitHub under BrightBurrow Labs and tag `v1.0.0`.
   - Mint a Zenodo deposit uploading the tagged archive + PDF brief; record the **Concept DOI** (not just the v1 version DOI).
   - Update `CITATION.cff` and `README.md` with the live GitHub URL and Zenodo Concept DOI, then re-run `check_release.py --repo . --own-concept-doi <DOI> --strict`.

### Step 3: Live Target & Portal Eligibility Verification
Before finalizing any portal form or email draft, verify live intake rules and target fit using [target_channels.md](./references/target_channels.md):
1. **Primary Repurposing Portal:** Verify **Every Cure** (`https://everycure.org/ideas`) current submission fields; prepare tailored entries covering **Part II** (`Teriflunomide`/`Leflunomide` in pediatric/YA `ALK+ ALCL`) and optionally a separate methods note on **Part I** (5-artifact forensics detectors).
2. **Disease-Specific Consortia & Foundations:** Dynamically match to the winning cohort (for `ALK+ ALCL`: **ERIA**, **EICNHL**, **COG ANHL**; note **Cures Within Reach** requires a clinical PI partner for RFA grants). Only use solid-tumor foundations (Chordoma Foundation, ChadTough/PNOC, SFA/ALSF, Cure ATRT Now, NCI PIVOT) if a future cohort in this repo yields a 4-gate survivor in that tumor.
3. **2–3 Exact Academic PDX Labs:** Select at most **2–3** lead investigators holding the exact tumor PDX/ALKi-resistant models. Verify every email address directly from recent primary publications/institutional directories AND verify domain DNS MX records (`dig +short MX <domain>`).

### Step 4: Staged, Human-Approved Outreach (Anti-Spam Discipline)
1. **Strict volume caps:** Maximum **1–2 verified portals** + **2–3 hyper-targeted PIs** per discovery.
2. **Sequential staging (do not blast simultaneously):**
   - **Wave 1:** Present the finalized Every Cure portal text + **1–2** top PDX PI plain-text emails (now containing the live GitHub URL and Zenodo Concept DOI) to the user for explicit approval.
   - **Wait 10–14 business days** before proposing Wave 2. If Wave 1 feedback surfaces unpublished negative data or a wet-lab caveat, update the Zenodo archive (`v1.1`) before contacting anyone else.
3. **Message format rules:**
   - Strictly **plain UTF-8 text** (zero Markdown, zero LaTeX).
   - **Zero file attachments** on initial outreach (hospital/university mail filters quarantine unsolicited attachments; link directly to the live Zenodo PDF/DOI and GitHub URL).
   - Lead with key numbers, honest limitations (`DHODH` Gate 1 OLS null vs. `UMPS` pass, cytostasis in 3/4 lines, `JAK3` heme correlation requiring uridine rescue, boxed safety/TDM, rodent potency gap), and the compact 1-week Gate 0 assay.
4. **Private outreach ledger:** After each user-approved submission/send, log target, date (UTC), channel, approval note, and response status in `private_outreach/OUTREACH_LOG.json`. Enforce a hard limit of **1 polite follow-up after 14 days**, then stop.

### Step 5: Close the Scientific Loop (`v1.1` Zenodo Addendum)
Whenever a partner lab or foundation reports feedback or runs the Gate 0 assay—**whether positive or negative**—commit a concise addendum to the repo and publish `v1.1` under the **same Zenodo Concept DOI** so the public translational record stays accurate and self-correcting.

## Verification Checklist
- [ ] `./verify.sh` passes (`100%` assertions + byte-for-byte `SHA256SUMS.txt`).
- [ ] `check_release.py --strict` reports `0 FAIL` (with live `--own-concept-doi` after Zenodo mint).
- [ ] Stage 2 independent red-team audit reports `VERDICT: PASS`.
- [ ] `private_outreach/` is gitignored and zero personal emails or drafts exist in tracked public files.
- [ ] Every portal URL, eligibility rule, email address, and DNS MX record is verified live before requesting user send/submit approval.
