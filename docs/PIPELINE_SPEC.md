# PIPELINE_SPEC.md

PROJECT: Triple-Network Directed Connectivity — HCP rsHRF/PCMCI Pipeline
Pre-registration: Fateh, T. (2026-08-21). *Triple-Network Directed Connectivity and
the Specificity of Cognitive Flexibility*. OSF: osf.io/fz42w.
Repo: github.com/taarif-fateh/triple-network-pcmci-hcp (branch main, MIT license)

## Document history

**2026-10-21 — OSF update submitted** (osf.io/fz42w; update dated Oct 21, 2026).
The update added: exclusion criterion (e) for subjects with no Preprocessed package;
the final N (989 → 17 excluded → 972 → motion criteria → 864); the PCMCI choices the
registration left open (lag aggregation, Šidák per-lag threshold, pc_alpha); the FD
formula and per-frame censoring threshold (0.5 mm; 0.25 mm tried first and
disclosed); the H6(e) sample sizes (N = 820); a selection note on the A/B overlap with
the 17 exclusions; and a disclosure that single-subject PCMCI coefficients for
validation subject 100307 were viewed after registration. No hypothesis, outcome or
sample-size target changed. The original registration remains in OSF version history.

**2026-10-20 — motion exclusions applied; final analytic N = 864.** Changes:

- Section 11c now records the result of the registered motion criteria (a)–(c) and the
  final analytic N (864, before outlier handling). 972 was the sample entering this
  check, not the final N.
- The registration did not define the per-frame censoring threshold. I first used
  0.25 mm, which kept only 456 of 972 subjects, far below the registered expected N
  of 800–950. I then used 0.5 mm, the original Power et al. (2012) scrubbing
  threshold, which kept 864. Only these two values were run. Both tables are kept.
  This was disclosed in the OSF update. The choice used only motion files.
- Added `compute_motion_exclusions.py` and `combine_batch_records.py` (Section 12).

**2026-10-17 — subject processing complete.** All 989 candidate subjects are
resolved: 972 fully processed, 17 excluded at download because HCP's 2025 release has
no Preprocessed package for them. Changes in this version:

- Section 11 now records the sample entering analysis (972), the 17 exclusions, and the
  A/B overlap. **972 was not the analytic N:** the registered motion exclusions
  (mean FD > 0.25 mm, > 15% censored frames, missing motion files) were applied
  afterwards (2026-10-20 entry). An earlier version of this entry called 972 "final." That was wrong.
- **Correction:** the exclusion log and chat notes previously labelled these 17
  exclusions as "pre-registered criterion (d)." That was wrong. Criterion (d) is "fMRI
  flagged for acquisition defects by the HCP team." A missing Preprocessed package is
  not an HCP acquisition flag. It is a separate, post-registration exclusion reason
  and was disclosed as one (Section 11b) and added to the OSF registration via Update
  Registration (2026-10-21 entry). The log was relabelled the same day.
- Sections 13 and 14 updated to the final status.

**2026-09-09 — audit.** Corrected after a full audit (checksum re-verification, pilot
log cross-check, candidate-pool recomputation from the raw HCP export). Two things in
the earlier version were wrong:

- **Subject-level status was stale.** It said only 7 subjects were fully run and 30
  were "parcellated only." `pilot_log2.csv` (`reached_stage=3`, 30 rows) showed that
  batch was already complete.
- **Dataset description was stale.** It said "Data: HCP S1200." Every download has
  come from ConnectomeDB's HCP-YA 2025 Release. No data was mis-sourced; the
  description was wrong (Section 10).

Section numbers below are fixed and cited by name in shipped code comments
(`average_networks.py` cites Section 6, `run_pcmci.py` and
`audit_lag_aggregation_calibration.py` cite Sections 7 and 9). Section numbers are kept fixed for that reason.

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
coefficient) — logged here as the addendum that fills that gap. `pc_alpha` (the PC1
condition-selection step) is `None`, i.e. tigramite's automatic selection; the
registration doesn't specify it either. See Section 9 for why the naive threshold
under this rule needed correcting.

## 8. Statistical outputs (initial single-subject check, subject 100307)

| Path | coef | lag | p |
|---|---|---|---|
| SN→FPCN | 0.0741 | 2 | 2.97e-07 |
| SN→DMN | −0.2392 | 1 | 3.94e-63 |
| FPCN→SN | 0.2617 | 1 | 1.27e-75 |
| FPCN→DMN | −0.0538 | 1 | 1.97e-04 |
| DMN→SN | −0.0544 | 1 | 1.70e-04 |
| DMN→FPCN | 0.0 (n.s.) | — | 1.19e-02 |

Single-subject numbers only — not a group-level finding. No H1–H6 analysis has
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

## 11. Candidate pool, QC_Issue decision, and final analytic sample (updated 2026-10-20)

### 11a. Candidate pool and QC_Issue (decided 2026-09-09)

From the raw HCP-YA behavioral/completeness export (`HCP_YA_subjects_2026_09_01_10_56_57.csv`,
1206 subjects):

| Filter | N |
|---|---|
| Complete 4-run resting-state (`3T_RS-fMRI_PctCompl == 100.0`) | 1003 |
| Complete DCCS + Flanker + 2-back + PMAT24_A_CR | 1073 |
| **Both — the candidate pool** | **989** |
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
justification: `docs/qc_issue_decision_addendum.md`.

Subject 104012 was processed early (pilot batch) but is missing `WM_Task_2bk_Acc`, so
it is **not** in the 989-subject pool and is excluded from H3–H5 under the
pre-registered complete-case rule. Its pipeline outputs exist on disk and are not used.

### 11b. Download-time exclusions: no Preprocessed package (post-registration)

While downloading, 17 of the 989 pool subjects had **no Preprocessed-level package**
on BALSA. Their pages list only 3T (and for some, 7T) Unprocessed packages, none
Recommended. Each was confirmed with all package-list filters set to "All" and the
full package count visible (11 of 11, or 26 of 26 where 7T data exist) before being
declared excluded. The minimally preprocessed ICA-FIX CIFTI data this pipeline
consumes cannot be obtained for them. Running HCP's pipeline on raw data myself would
be a different, unvalidated preprocessing, so it was not attempted.

Excluded subjects (discovery date): 103010 (09-14), 127226 (09-15), 130114 (09-15),
143830 (09-16), 169040 (09-17), 185038 (09-18), 189652 (09-19), 204218 (09-20),
329844 (09-25), 385046 (09-28), 401422 (09-30), 469961 (10-01), 723141 (10-12),
908860 (10-13), 943862 (10-14), 969476 (10-14), 971160 (10-14).
Per-subject reasons: `download_exclusions_log.csv` (local, gitignored).

**Why this is not criterion (d).** Criterion (d) in the registration is "fMRI flagged
for acquisition defects by the HCP team." A missing Preprocessed package is not a
documented acquisition flag. It is a data-availability exclusion that didn't exist as
a rule when I registered. It is treated as one, was disclosed as one, and was added to the
registration via OSF's Update Registration (2026-10-21). It was decided during download,
before any outcome data for these subjects were examined, and it depends only on what
BALSA offers, not on any connectivity or behavioral value.

**Not random.** 9 of the 17 are A/B structural-flagged (8 with code B only, 1 with
A+B+C+D+E). That is 9 of 60 flagged subjects (15%) versus 8 of 929 unflagged (0.9%);
Fisher exact p ≈ 1e-7. Most likely HCP's processing failed or was withheld for
subjects with structural-pipeline problems. I did not verify the cause with HCP. It
means the analysed sample under-represents A/B-flagged subjects, and it is reported as a
limitation. It also shrinks the H6 A/B sensitivity set (below).

### 11c. Final analytic sample

| | N |
|---|---|
| Candidate pool | 989 |
| Excluded at download (11b) | 17 |
| Fully processed (entered the motion check) | 972 |
| Failed (c): missing motion files | 0 |
| Failed (a): mean FD > 0.25 mm in a session | 107 |
| Failed (b): > 15% of frames with FD > 0.5 mm in a run | 56 |
| Failed at least one of (a), (b) | 108 |
| **Final analytic N (before outlier handling)** | **864** |
| — of which A/B structural-flagged | 44 |
| H6(e) A/B-sensitivity sample | 820 |
| Pre-registered power target / registered expected N | 881 / 800–950 |

Power at f² = 0.02, u = 6, α = 0.05 is 90.1% at N = 881, 89.5% at N = 864 and
87.6% at N = 820. N = 864 is just under the 881 target, as the registered range
anticipated.

Every one of the 972 has all four behavioral outcomes (pool filter), so the
complete-case rule on outcomes removes no one else.

**Motion exclusions (applied 2026-10-20).** The candidate-pool filter did not check
motion files, so this was a separate step, run by `pipeline/compute_motion_exclusions.py`.
`Movement_Regressors.txt` exists for all 4 runs of all 972 subjects (criterion (c)).
100307's files were missing and were restored from a fresh BALSA package download;
nothing else of 100307 was touched. FD is Power et al. (2012): sum of absolute
frame-to-frame differences of the 3 translations (mm) and the 3 rotations (degrees,
converted to mm on a 50 mm sphere), from columns 1–6 of `Movement_Regressors.txt`; 1,199
FD values per run. Criterion (a) uses the mean FD of each session (REST1 = LR+RL,
REST2 = LR+RL); (b) uses each run separately. The registration did not define the
per-frame censoring threshold. 0.25 mm was run first (456 of 972 passed), then 0.5 mm
(864 passed); only these two were run, and both tables are kept
(`docs/motion_table.csv`, `docs/motion_table_0p5.csv`, local, gitignored). 0.5 mm is
the one used. Sanity checks passed: the file's derivative columns equal the
differences of columns 1–6 (max difference 1.8e-15), and the median per-run maximum
rotation is 0.99, consistent with degrees. Outlier handling and split-half assignment
come after this and apply to the 864.

Final-state files (local; `*.csv` is gitignored, so these are never committed):

| File | SHA-256 (2026-10-17) |
|---|---|
| `final_candidate_subjects.csv` | `2b3fcb1684d43c3d5abe57acb8b7c35f9f6e4fcde3f68eb96112cf823086cd74` |
| `download_exclusions_log.csv` | `a1bece30421e0f32edbaabba9477433bb8d82e4880299ceaa2a6f09ea3fb028b` |

The candidate list holds behavioral scores, so it is kept out of the public repo. A
private copy sits in `docs\` (untracked) and one off the E: drive.
Generated by `pipeline/finalize_candidate_list.py` (post-registration, checksummed,
Section 12) and was updated after each batch.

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
  finalize_candidate_list.py  (builds docs/final_candidate_subjects.csv)
  combine_batch_records.py    (merges pilot_log*.csv; writes docs/final_subject_ids.txt)
  compute_motion_exclusions.py (FD and motion exclusions (a)-(c); needs a threshold argument)
  aggregate_pcmci_outputs.py  (joins PCMCI outputs, motion table, covariates, outcomes -> docs/analysis_table_864.csv)
  add_fc_edges.py             (adds the 3 Fisher-z FC edges -> docs/analysis_table_864_fc.csv)
  run_pilot_batch.py          (runs all 3 stages, logs to CSV)
  inspect_rshrf_outputs.py / reconstruct_independent.py / validate_actual_vs_independent.py
mapping/schaefer300_17network_mapping.csv
docs/PIPELINE_SPEC.md, FROZEN_CHECKSUMS.txt, POST_REGISTRATION_CHECKSUMS.txt,
     qc_issue_decision_addendum.md, final_subject_ids.txt (972 IDs, no scores)
local only (gitignored *.csv): final_candidate_subjects.csv, download_exclusions_log.csv,
     processing_log_all.csv, motion_table.csv, motion_table_0p5.csv, pilot_log*.csv;
     subjects_batch*.txt (untracked)
README.md, LICENSE (MIT)
```

Pipeline code was SHA-256 checksummed and frozen 2026-08-19 (validated on subject
100307) before OSF submission — see `docs/FROZEN_CHECKSUMS.txt`. Post-registration
code (network averaging, PCMCI, batch/parcellation wrappers, calibration audit,
candidate-list finalization) is checksummed separately in
`docs/POST_REGISTRATION_CHECKSUMS.txt` to keep frozen vs. post-registration code
auditable. Both files were last re-verified byte-for-byte against the actual scripts
on 2026-09-09. The check has not been repeated since processing ran for six more
weeks.
Post-registration scripts added 2026-10-20 (SHA-256): `combine_batch_records.py`
`6e15dd387a0b399dfac4f2e1049dec055230e1bff8d1386dc8f1bed8c9c2e1fb`;
`compute_motion_exclusions.py`
`fbe376aee752a1737d14c31f1731bf52e717159c771a124cdd8567f375eba11a`.
Post-registration script added 2026-10-22 (SHA-256): `aggregate_pcmci_outputs.py`
`972952881317715d870ef5fd1653bc5e5374d3e49d55a7a3c281b15dff8650d2`. It was run on the
864 motion-passing subjects and produced `docs/analysis_table_864.csv` (864 rows, 44
A/B-flagged, no missing values). `add_fc_edges.py`
`6eed673d6ee5b525dbc2a897ac66b1fd6d25e5c0883e09489a4eaf612b4f9360` added the 3 Fisher-z
FC edges (`docs/analysis_table_864_fc.csv`; time series shape (4800, 3), column order
SN, FPCN, DMN). Neither script fits a model.
`trim_subject_raw.py` and `delete_dtseries_after_parcellation.py` were only added to
the checksum file on 2026-10-20, after they had been used for all subjects, so no
earlier hash exists for them. The recorded hashes show what the files are now, not
what ran in September. These two scripts only delete raw input files after
parcellation. They do not produce any analysed output.

## 13. Subject-level status (final: 2026-10-17)

**Processing complete.** 972 subjects went through all 3 stages (rsHRF+Wiener →
network averaging → PCMCI) with zero failures. Every batch log was checked row by
row, not from console text: `reached_stage=3`, `stage1_finite_ok=True`,
`nan_count=0`, `inf_count=0`, all three stage-ok flags True, and subject IDs matching
the batch list exactly.

- 100307 (validation/freeze subject, run manually)
- Pilot 6 (`subjects_pilot.txt` / `pilot_log.csv`): 100206, 100408, 100610, 101006,
  101107, 101309
- Batch 2 (30 subjects, `pilot_log2.csv`): 101915 through 108121
- Batches 3–23 (`subjects_batchN.txt` / `pilot_logN.csv`): 50 subjects each, except
  where subjects were skipped and backfilled (11b); batch 23 had 27.

On disk: **973 subjects with PCMCI outputs** = 972 processed pool subjects +
104012 (processed but outside the pool, Section 11a). The count of
`pcmci_path_coefficients.csv` files under `E:\HCP` is the reference figure for
aggregation; a different count would indicate a missing or stale output.

## 14. Disk management

Given local disk constraints (E: drive), after each subject: raw heavy HCP
derivatives (`fsaverage_LR32k` folder, combined 20-min `rfMRI_REST` folder
~5.5–6GB, per-run files ~900MB–1GB each) are deleted via `trim_subject_raw.py`
before parcellation (~9.6–10GB reclaimed/subject), and the dtseries.nii inputs are
deleted via `delete_dtseries_after_parcellation.py` after confirming ptseries.nii
output is valid (~1.6GB reclaimed/subject). Only ptseries.nii (~1.8MB/run) and
downstream derived outputs are kept long-term (~100MB/subject steady-state).
**Consequence:** raw data is gone for all 973. Reprocessing any subject means
re-downloading it from BALSA.
