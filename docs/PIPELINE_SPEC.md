# PIPELINE_SPEC.md

PROJECT: Triple-Network Directed Connectivity — HCP rsHRF/PCMCI Pipeline
Pre-registration: Fateh, T. (2026-08-21). *Triple-Network Directed Connectivity and
the Specificity of Cognitive Flexibility*. OSF: osf.io/fz42w.
Repo: github.com/taarif-fateh/triple-network-pcmci-hcp (branch main, MIT license)

## Document history

This file is corrected as of 2026-09-09 after a full audit (checksum re-verification,
pilot log cross-check, candidate-pool recomputation from the raw HCP export). Two
things in the previous version of this file were wrong and are fixed here:

- **Subject-level status was stale.** The previous version said only 7 subjects were
  fully run through all 3 pipeline stages and 30 were "parcellated only, awaiting
  PCMCI." Actual log data (`pilot_log2.csv`, `reached_stage=3` for all 30 rows) shows
  that batch was already fully run and completed with zero failures before this file
  was last edited. See **Section 13**.
- **Dataset description was stale.** This file previously said "Data: HCP S1200."
  Every download in this project has actually come from ConnectomeDB's HCP-YA 2025
  Release — no data was ever mis-sourced, but this file (and the original OSF text,
  since corrected via Update Registration) mis-described it. See **Section 10**.

Section numbers below are fixed and cited by name in shipped code comments
(`average_networks.py` cites Section 6, `run_pcmci.py` and
`audit_lag_aggregation_calibration.py` cite Sections 7 and 9) — don't renumber these
without updating those citations.

---

## 1. Environment

Windows 10, Python 3.13.12, numpy 2.5.0, pandas 3.0.3, nibabel 5.4.2,
PyWavelets 1.8/1.9, tigramite 5.2.10.1, rsHRF 1.7.0 (pip)
Connectome Workbench `wb_command` v2.1.0 (Windows build) for CIFTI parcellation
Atlas: `Schaefer2018_300Parcels_17Networks_order.dlabel.nii` (300 parcels,
CortexLeft+CortexRight)

## 2. Data

**HCP-YA 2025 Release**, ConnectomeDB powered by BALSA, 2025-pipeline preprocessing
(SEBASED bias correction, ICA-FIX, Reclean, Temporal ICA, MSMAll). 3T resting-state,
4 runs per subject (REST1_LR, REST1_RL, REST2_LR, REST2_RL), TR = 0.72s, 1200
frames/run (≈14.4 min/run — not 20; an early back-of-envelope estimate used a
placeholder TR=1.0s). See Section 10 for the full correction history on dataset
identity.

## 3. Core pipeline (per run)

1. `wb_command -cifti-parcellate` → dtseries.nii → ptseries.nii (1200×300)
2. HRF estimation: canonical HRF + temporal + dispersion derivative basis (TD_DD=2,
   3 basis functions), GLM fit with AR(1) correction (AR_lag=1), candidate microtime
   lags 16–33 bins (3.84–7.92s, T=3, dt=0.24, T0=1), knee-point lag selection → beta
   shape (5, 300) = 3 basis coefs + intercept + lag
3. Wiener deconvolution (`rsHRF_iterative_wiener_deconv`) applied per run using the
   estimated HRF. Installed function's docstring cites "MATLAB v2.5 logic by Guorong
   Wu (2025-09)" — noted here for exact reproducibility citation.
4. REST1 (LR+RL) = 2400×300, REST2 (LR+RL) = 2400×300, combined = 4800×300
   deconvolved matrix (no NaN/Inf) — this is the PCMCI input.

## 4. Validation

Independent reconstruction of rsHRF's HRF estimation + Wiener deconvolution, compared
against the installed package's actual output (subject 100307, REST1_LR,
spot-checked across ROIs). Result: exact match — correlation 1.0, RMSE 0.0, MAE 0.0,
max abs diff 0.0 for HRF coefficients, waveforms, lags, event vectors, and Wiener
outputs. Documented in `validate_actual_vs_independent.py` with a saved JSON summary.

## 5. Network mapping

`schaefer300_17network_mapping.csv` groups the 300 parcels into: SN=39, FPCN=48,
DMN=58, Other=155 (atlas-based counts, identical across subjects, since the mapping
applies by parcel name, not position). Per-hemisphere breakdown also recorded.

Network-averaged time series (4800×3: SN/FPCN/DMN) are computed from the 4800×300
deconvolved matrix, independently re-derived from raw data + mapping, confirmed exact
match (max abs diff = 0.0).

## 6. Known Limitations

The frozen mapping CSV was derived from subject 100307 only. `average_networks.py`
does not assume every subject's parcel column order matches that reference —
it re-reads each subject's own parcel names from their own ptseries file and looks
up network membership by **name**, not position. If order is identical across
subjects (expected, same atlas/wb_command call for everyone), output is unchanged
either way; if it's ever not identical, this still produces correct output instead
of silently mis-averaging. Raises `ValueError` if any subject's parcel name isn't
found in the mapping.

## 7. Lag-aggregation rule (2026-08-25, post-registration addendum)

For each directed pair (SN/FPCN/DMN), PCMCI (tau_min=1, tau_max=5, ParCorr) tests 5
lags. Rule: take the coefficient at whichever lag has the smallest MCI-test p-value;
record 0 if not significant. This rule is not stated in the original registration
(which specifies tau_min/tau_max/test but not how to collapse 5 lags into one
coefficient) — logged here as the addendum that fills that gap. See Section 9 for
why the naive threshold under this rule needed correcting.

## 8. Statistical outputs (initial single-subject check, subject 100307)

| Path | coef | lag | p |
|---|---|---|---|
| SN→FPCN | 0.0741 | 2 | 2.97e-07 |
| SN→DMN | −0.2392 | 1 | 3.94e-63 |
| FPCN→SN | 0.2617 | 1 | 1.27e-75 |
| FPCN→DMN | −0.0538 | 1 | 1.97e-04 |
| DMN→SN | −0.0544 | 1 | 1.70e-04 |
| DMN→FPCN | 0.0 (n.s.) | — | 1.19e-02 |

Single-subject numbers only — not a group-level finding, no H1–H6 analysis has
started.

## 9. Statistical fix: Šidák-corrected per-lag threshold (2026-08-27, post-registration addendum)

The Section 7 rule (min p-value across 5 tested lags, compared to a single α=0.01)
inflates false positives: testing 5 lags per pair means the effective test count is
5. A calibration audit (white noise, moderate-AR, and AR+contemporaneous-correlation
nulls; `audit_lag_aggregation_calibration.py`) confirmed the uncorrected rule falsely
"detects" at ~5% instead of the nominal 1%. Applied Šidák correction: per-lag
threshold = 1−(1−0.01)^(1/5) ≈ 0.00201. A power check with a planted SN→FPCN signal
(lag=2, coef≈0.6) showed detection under both thresholds with zero coefficient
distortion — the correction removes the false-positive inflation without costing
power for a moderate/strong true effect. Built into `run_pcmci.py`.

## 10. Dataset identity correction (identified 2026-09, before candidate-list finalization)

Every subject downloaded in this project — including validation subject 100307 —
came from ConnectomeDB powered by BALSA, which as of this project's downloads only
offers "HCP-Young Adult 2025 Release." **No data was ever mis-sourced.** The error
was purely descriptive: the original pre-registration (and earlier versions of this
file) described the dataset as "S1200," copied from how older published papers
describe HCP data, without checking that ConnectomeDB's current distribution is the
2025 Release. Corrected via OSF's official "Update Registration" feature (preserves
the original text under version history, requires a Justification field — not a
silent edit). Also corrected in that same OSF update:

- H2/H3 benchmark: Qu et al. (2025)'s actual DCCS/resting-state number is r≈0.14–0.15
  (p<0.05), not "0.15–0.20" as originally written — verified from their Table 2. They
  used the Schaefer-300 **7**-network atlas; this project uses **17**-network.
- Split-Half A/B (H3, H6d): no longer family-stratified. Restricted-access
  family/zygosity data was requested from HCP and denied (no PI/institutional
  affiliation). Split-half is now plain random, stratified by sex only, disclosed as
  a limitation.
- Age covariate: now categorical (4 bands: 22-25/26-30/31-35/36+), not continuous —
  exact age is restricted-access only.

## 11. Candidate pool & QC_Issue decision (2026-09-09)

From the raw HCP-YA behavioral/completeness export (`HCP_YA_subjects_2026_09_01_10_56_57.csv`,
1206 subjects):

| Filter | N |
|---|---|
| Complete 4-run resting-state (`3T_RS-fMRI_PctCompl == 100.0`) | 1003 |
| Complete DCCS + Flanker + 2-back + PMAT24_A_CR | 1073 |
| **Both — the real candidate pool** | **989** |
| No QC_Issue flag | 850 |
| QC_Issue flagged (codes A–E, alone or combined) | 139 |
| — of which flagged A and/or B (structural/surface) | 60 |
| — of which C/D/E only | 79 |

**Decision:** no subject is excluded from the primary analysis on QC_Issue alone.
HCP's own documentation states FIX-cleaned rfMRI data for codes C/D/E is valid to
use, which is what this pipeline consumes. The 60 subjects flagged A and/or B
(anatomical anomaly / FreeSurfer segmentation-surface issue — relevant to this
pipeline's dependence on accurate surface-based parcellation) are retained in the
primary analysis but re-excluded in a dedicated H6 sensitivity re-run of H3–H5. Full
justification: `docs/qc_issue_decision_addendum.md`, and the corresponding OSF Update
Registration entry on osf.io/fz42w.

Candidate list with per-subject `structural_qc_flag` / `already_processed` /
`needs_download_and_processing` columns: `docs/final_candidate_subjects.csv`,
generated by `pipeline/finalize_candidate_list.py` (post-registration, checksummed —
see Section 12).

Note: subject 104012 is already fully processed through the pipeline but is missing
`WM_Task_2bk_Acc` and will be excluded from H3–H5 under the pre-registered
complete-case rule regardless of QC_Issue status.

## 12. Repo structure

```
pipeline/
  run_rshrf_pipeline.py       (parameterized: SUBJECT_ID, HCP_ROOT args)
  build_network_mapping.py
  average_networks.py
  run_pcmci.py                (Šidák-corrected)
  parcellate_subject.py       (validated wb_command wrapper + shape check)
  trim_subject_raw.py         (deletes raw HCP derivatives after parcellation)
  delete_dtseries_after_parcellation.py
  audit_lag_aggregation_calibration.py
  finalize_candidate_list.py  (NEW — builds docs/final_candidate_subjects.csv)
  run_pilot_batch.py          (runs all 3 stages, logs to CSV)
  inspect_rshrf_outputs.py / reconstruct_independent.py / validate_actual_vs_independent.py
mapping/schaefer300_17network_mapping.csv
docs/PIPELINE_SPEC.md, FROZEN_CHECKSUMS.txt, POST_REGISTRATION_CHECKSUMS.txt,
     qc_issue_decision_addendum.md, final_candidate_subjects.csv
README.md, LICENSE (MIT)
```

Pipeline code was SHA-256 checksummed and frozen 2026-08-19 (validated on subject
100307) before OSF submission — see `docs/FROZEN_CHECKSUMS.txt`. Post-registration
code (network averaging, PCMCI, batch/parcellation wrappers, calibration audit,
candidate-list finalization) is checksummed separately in
`docs/POST_REGISTRATION_CHECKSUMS.txt` to keep frozen vs. post-registration code
auditable. Both files were re-verified byte-for-byte against the actual scripts on
2026-09-09 — all hashes match, no drift.

## 13. Subject-level status (corrected 2026-09-09)

**37 subjects fully run through all 3 stages (rsHRF+Wiener → network averaging →
PCMCI), zero failures**, confirmed from actual log CSV contents (`reached_stage=3`,
`stage1_finite_ok=True`, `nan_count=0`, `inf_count=0` for every row — not console
text):

- 100307 (original validation/freeze subject, run manually)
- Pilot 6 (`subjects_pilot.txt` / `pilot_log.csv`): 100206, 100408, 100610, 101006,
  101107, 101309
- Batch of 30 (`subjects_batch2.txt` / `pilot_log2.csv`): 101915 through 108121
  (full list in that file) — **this batch is complete, not pending.** The previous
  version of this file incorrectly listed these 30 as "parcellated only, awaiting
  rsHRF/PCMCI." That was stale.

Of these 37, **36 fall inside the final 989-subject candidate pool** (104012 is
processed but missing 2-back — see Section 11).

→ Next concrete step: 953 candidate subjects still need downloading + parcellating +
running through the full pipeline. Continue in batches
(`subjects_batchN.txt` + `run_pilot_batch.py`) given local disk constraints — do not
attempt all 953 in one pass.

## 14. Disk management

Given local disk constraints (E: drive), after each subject: raw heavy HCP
derivatives (`fsaverage_LR32k` folder, combined 20-min `rfMRI_REST` folder
~5.5–6GB, per-run files ~900MB–1GB each) are deleted via `trim_subject_raw.py`
before parcellation (~9.6–10GB reclaimed/subject), and the dtseries.nii inputs are
deleted via `delete_dtseries_after_parcellation.py` after confirming ptseries.nii
output is valid (~1.6GB reclaimed/subject). Only ptseries.nii (~1.8MB/run) and
downstream derived outputs are kept long-term (~100MB/subject steady-state).

## 15. Status summary

Research question ✅ · Proposal ✅ · Literature foundation ✅ · HCP access ✅ ·
Dataset identity corrected (2025 Release, not S1200) ✅ · Candidate pool finalized
(989 subjects; QC_Issue decision documented, OSF updated) ✅ · Subject processing:
37 fully run (36 usable), 953 remaining ⏳ · CIFTI/ptseries handling ✅ · 4 REST runs
✅ · rsHRF reproduction ✅ · rsHRF validation ✅ COMPLETE · Wiener deconvolution ✅ ·
Full 4-run preprocessing ✅ · Network assignment ✅ (mapping done, validated) · PCMCI
✅ (pipeline built + Šidák-corrected, run on 37 subjects) · QC across participants ⏳
· Prediction models ⏳ · Replication/sensitivity ⏳ (953 subjects awaiting full
pipeline run; A/B structural sensitivity re-run planned per Section 11) ·
Manuscript ⏳
