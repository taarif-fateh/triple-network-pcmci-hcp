# PIPELINE_SPEC.md

PROJECT: Triple-Network Directed Connectivity — HCP rsHRF/PCMCI Pipeline
Pre-registration: Fateh, T. (2026-08-21). *Triple-Network Directed Connectivity and
the Specificity of Cognitive Flexibility*. OSF: osf.io/fz42w.
Repo: github.com/taarif-fateh/triple-network-pcmci-hcp (branch main, MIT license)

## Document history

**2026-12-04 - Figure script and outputs recorded.** `pipeline/make_figures.py` builds Figures 1 and 2 of the manuscript from stored result files (the reliability reports of 15.18, 15.19 and 15.25 and the H3 result files of 15.17 to 15.25); it
reads no subject-level data and computes nothing new. Its values were checked against the figures recorded in this document (Wiener paths 15.28; ranges in 15.25; delta R2 in 15.17 and 15.20 to 15.25) and agree. Hashes are in Section 12. No registered or post hoc analysis was run or changed.

**2026-11-29 (latest) - Wording and disclosure corrections; no analysis run.** (i) The statement that a null result "does not exclude effects below 0.02" is replaced throughout by: the result sets no useful limit on the size of the true EC-DCCS
relation (the 15.16a calibration gives about 50% pass at a true delta R2 of 0.02, and the features were unreliable). (ii) The simulation figures of 15.27 and 15.28 came from scripts that were not kept; they and the arguments that depended on them are
removed. The real-data comparison of 15.28 (arms B and C) does not use them. The analytic nominal reference (1/sqrt(T - p), about 0.02) is stated as such. (iii) The scaling remark in the 15.26 reading, which concerned the whole-connectome analysis where scaling
was not tested, is removed. (iv) Section 15 disclosure 2 and departures 12 to 19 now state that outcome ranges and two subjects' outcome values were seen before the primary analyses, that H1 was not blind, and the other implementation choices that differ from or
add to the registration. (v) "21,025" is replaced by 20,880 directed pairs per lag (104,400 at lags 1 to 5; 21,025 counted one lag including self-pairs). (vi) 15.28 records that the spread condition of J1 passed and the nonzero condition failed. (vii) H1 is not
interpreted as evidence of direction. (viii) The 15.26 reading now lists what the manuscript may and may not claim. The registered results are unchanged.

**2026-11-29 (later) - Section 15.28 run (trial of 10, then all 864).** Result: joining the LR and RL runs before PCMCI inflates the spread of the Wiener EC coefficients about 3.4-fold and produces the very large
coefficients, but keeping the runs separate does not restore session-to-session reliability (label J2; mean r 0.023). Recorded in 15.28 (Result), 15.26 (status row, departures 10 and 11) and the correction under
15.27. The script that ran was hashed after the runs (departure 10). No registered analysis was changed.

**2026-11-29 - Corrections to the 15.27 reading; join diagnostic specified (Section 15.28).** Re-reading the 15.27 results led to these changes: (i) the effective-sample benchmark used in 15.27 is withdrawn
(it does not apply to PCMCI coefficients, which are conditioned on the lags of all variables); it is replaced by the nominal standard error for independent rows, 1/sqrt(T - p), about 0.02 for T = 2,400, stated as an analytic reference and not as a simulation result; (ii) the range of the six path
correlations across the deconvolved arms is corrected to -0.070 to +0.085; (iii) the wording about the H3 test is softened from "uninformative" to "very little ability to detect a stable relation"; (iv) Section 15.28
specifies a post hoc, outcome-blind test of whether joining the LR and RL runs before PCMCI affects the Wiener results. No analysis was run in this entry. The registered results are unchanged.

**2026-11-28 (later) - Section 15.27 run (subset of 150, then all 864).** Result: scaling does not account for the loss of session-to-session reliability of the deconvolved EC features (labels S2 for Wiener and for
Fourier; B1 not met). Recorded in 15.27 (Result), 15.26 (status row, departures 8 and 9) and the corrections under 15.18, 15.19, 15.23 and 15.25. The script that was run was not the version committed
before the run (departure 9). No registered analysis was changed.

**2026-11-28 - Scaling confound identified; diagnostic specified (Section 15.27).** Re-reading the reliability results showed that the no-deconvolution arm of 15.19 and 15.23 z-scores each parcel
within each run, whereas the Wiener (primary) and Fourier arms are not scaled, so those comparisons differ in scaling as well as in deconvolution. The size of the between-subject spread of the Wiener
coefficients was also noted to be many times that of the no-deconvolution coefficients. The readings of 15.18, 15.19, 15.23 and 15.25 were corrected (marked "Correction 2026-11-28" in place), and
Section 15.27 specifies a post hoc, outcome-blind diagnostic (`run_diag27.py`) that separates signal from scaling. No analysis was run or changed in this entry; the registered results are unchanged.

**2026-11-07 — Final status of the registered analyses (Section 15.26).** The hash of `docs/fourier_h3_results.json` was recorded (Section 12), and Section 15.26 was added: one table of every
registered item with its section and result, and the list of departures from the registration. No analysis was run or changed in this entry.

**2026-11-07 — Fourier H3 run (Section 15.25).** `run_fourier_h3.py` was run once on N = 864 with the Fourier FC and EC features (1,000 permutations per null, 10 repeats). The H3 criterion
was not met in either outlier variant (delta R2 = -0.0027 and -0.0022; registered p = 0.966 and 0.963). With this result every registered robustness item has been run; H4 and H5 stay
uninterpreted because the gate of 15.10 stays closed. The primary results are unchanged.

**2026-11-07 — Fourier Stage 2 features built (Section 15.25).** `run_fourier_variant.py` was run once in mode `all` (864 subjects, no outcome read). The REST1-REST2
reliability of the Fourier-deconvolved EC coefficients was about zero on all 864 subjects, as it had been on the 150-subject subset and as it is for the Wiener coefficients of the same
subjects. The feature file was hashed and recorded before the H3 run (Section 12). The H3 run on these features is still to be made. The primary results and the closed gate (15.17) are unchanged.

**2026-11-07 — Fourier Stage 1 run (Section 15.25).** The three stage scripts were hashed after their tests passed and committed (commit a9bb371) before any real-data run.
`run_fourier_variant.py` was run once in mode `subset` (150 subjects, no outcome read). The Fourier-deconvolved EC coefficients had about zero REST1-REST2
reliability, as the Wiener coefficients had; the no-deconvolution coefficients remain the only reliable set. Stage 2 (all 864 subjects, then H3) is still to be run.
The primary results and the closed gate (15.17) are unchanged.

**2026-11-07 — Fourier stage scripts specified (Section 15.25).** After the regularisation constant was frozen and recorded, the scripts for the two stages were
written: `run_fourier_variant.py` (features and the outcome-blind reliability report), `run_fourier_h3.py` (the H3 test) and `test_fourier_variant.py` (Section 12). No real data have
been passed through a Fourier filter.

**2026-11-07 — Fourier regularisation constant fixed (Section 15.25).** `calibrate_fourier.py` was run once on synthetic data and gave rho = 0.1. The calibration
report and `docs/fourier_rho.json` were hashed and recorded before any real-data Fourier script was written. No real data have been passed through a Fourier filter.

**2026-11-07 — Fourier deconvolution comparison specified (Section 15.25).** The last registered robustness item, iterative Wiener (primary)
versus closed-form Fourier deconvolution, was specified before any real data were passed through a Fourier filter: the filter, the rule
that fixes its regularisation constant (synthetic calibration only), HRF normalisation, padding and boundary handling, per-run processing,
numerical validation, and the reporting criteria for an outcome-blind reliability diagnostic and an H3-only sensitivity run. `fourier_deconv.py`,
`calibrate_fourier.py` and `test_fourier.py` were added (Section 12). The primary results and the closed gate are unchanged.

**2026-11-07 — FD-residualised motion variants executed (Section 15.24).** `run_motion_fdres.py` was run once per mode on N = 864. The
whole-connectome CPM association of 15.23 remained after residualisation (r = 0.110, p = 0.007; reading rule (a)). The H3 criterion
was not met in either outlier variant. The primary results and the closed gate (15.17) are unchanged.

**2026-11-06 — FD-residualised motion variant specified (Section 15.24).** The first motion variant of 15.2 (features residualised on
mean FD and its square in training folds) was specified for H3, and extended to the whole-connectome CPM of 15.23 (no-deconvolution
arm) because the motion contribution to that association was left open. `run_motion_fdres.py` and `test_motion_fdres.py` were added
(Section 12). No outcome was related to a residualised feature before this entry.

**2026-11-06 — Whole-connectome CPM replication runs recorded (Section 15.23).** `run_cpm_whole.py` was run once per arm
on N = 864 (deconvolved arm started 2026-11-05 17:14, no-deconvolution arm 2026-11-06 03:48, per `meta.started` in the results files). The
no-deconvolution arm showed an association (r = 0.108, p = 0.008); the deconvolved arm did not (r = 0.030, p = 0.300). Reading
rule (ii) of 15.23 applies. The primary results and the closed gate (15.17) are unchanged.

**2026-10-31 — Whole-connectome features built (Section 15.23).** `make_wholebrain_fc.py` was run once on N = 864. The
reproduction checks (stored network series, table FC, and the H6(a) no-deconvolution FC) passed for every subject in both
arms. The two matrices were hashed before any outcome was related to them.

**2026-10-31 — Whole-connectome CPM replication check specified (Section 15.23).** The registered check against the
Qu et al. (2025) benchmark was specified before any outcome was related to a whole-connectome feature: CPM on all 44,850
parcel edges in two arms (deconvolved series; no-deconvolution series). `make_wholebrain_fc.py`, `run_cpm_whole.py` and
`test_cpm_whole.py` were added (Section 12). The primary results and the closed gate are unchanged.

**2026-10-31 — H6(e), motion-dropped and sex-stratified H3 runs executed (Section 15.22).** `run_h6_variants.py` was run
once per variant (`h6e`, `motion_drop`, `sex_F`, `sex_M`) and wrote one results file each. The H3 criterion was not met in
any variant. The primary H3 result and the closed gate (15.17) are unchanged.

**2026-10-31 — H6(e), motion-adjustment and sex-stratified H3 variants specified (Section 15.22).** Four registered
robustness analyses that use the primary features and the frozen analysis code were specified before any outcome was
related to them: the structural-flag sensitivity sample (N = 820), the outcome adjustment without mean FD, and the
female-only and male-only samples. `run_h6_variants.py` and `test_h6_variants.py` were added (Section 12). The primary
H3 result and the closed gate are unchanged.

**2026-10-31 — H6(b) parcel-level CPM run executed (Section 15.21).** `run_h6b_cpm.py` was run once on N = 864 and wrote
`docs/h6b_cpm_results.json`. The H2-type criterion was not met. With H6(c) (REST1-only, REST2-only) and H6(d) (halves,
15.17), the registered H6 comparisons are complete for the items specified in 15.21. The primary H3 result and the
closed gate are unchanged.

**2026-10-31 — H6(c) H3 run executed (Section 15.21).** `run_h6c_h3.py` was run once on N = 864 and wrote
`docs/h6c_h3_results.json`. The H3 criterion was not met in either session. The primary H3 result and the closed
gate (15.17) are unchanged.

**2026-10-31 — H6(b)/H6(c) features built (Section 15.21).** `make_h6_features.py` was run once on N = 864. Its
reproduction checks (table FC, stored network series) passed for every subject. The session FC file, the parcel FC
matrix and the diagnostic subjects file were hashed before any outcome was related to them.

**2026-10-30 — H6(b), H6(c) and H6(d) specified (Section 15.21).** The remaining registered robustness items were
specified before any outcome was related to a session-level or parcel-level feature: H6(c) as the H3 test on
REST1-only and REST2-only data, H6(b) as the parcel-level FC arm (CPM on 145 parcels), H6(d) as a reading of the
existing split-half results (15.17). `make_h6_features.py`, `run_h6c_h3.py`, `run_h6b_cpm.py` and `test_h6bc.py` were
added (Section 12). The primary H3 result and the closed gate are not changed.

**2026-10-30 — H6(a) H3 run executed (Section 15.20).** `run_h6a_h3.py` was run once on N = 864 with the
no-deconvolution features and wrote `docs/h6a_h3_results.json`. The H3 criterion was not met in
either outlier variant. The primary H3 result and the closed gate (15.17) are unchanged.

**2026-10-29 — H6(a) specified for H3 (Section 15.20).** The no-deconvolution H3 sensitivity analysis
of registered item H6(a) was specified, with its features, procedure, decision rule and reporting rules,
before any outcome was related to a no-deconvolution feature. `make_nodeconv_fc.py`,
`run_h6a_h3.py` and `test_h6a.py` were added (Section 12). The primary H3 result and gate (15.17) are not changed.

**2026-10-29 — no-deconvolution variant run on all 864 subjects and FC-relation check (Section 15.19).**
`run_nodeconv_variant.py` was run on all 864 subjects (mapping check passed for every subject) and
`qc_nodeconv_fc_relation.py` on the 150-subject subset. The lagged coefficients of the
no-deconvolution series were reliable across sessions in all 864 (SN→DMN selected coefficient
r = 0.50) and were strongly related to the zero-lag FC of the same pair (r up to 0.86 for the
SN–DMN sum); the reciprocal asymmetries were weakly related to FC and kept part of their
reliability after FC was removed. No registered analysis was changed and no outcome was read.

**2026-10-29 — no-deconvolution variant run on the 150-subject subset (Section 15.19).**
`run_nodeconv_variant.py` was run on the subset and wrote `docs/nodeconv_subset_report.txt`. The
mapping check passed for all 150 subjects. Without deconvolution the lagged coefficients agreed
across REST1 and REST2 (the SN–DMN coefficients at r about 0.43–0.49), whereas with deconvolution
they did not (15.14b, 15.18); the no-deconvolution and deconvolved coefficients of the same
subjects were unrelated. `qc_nodeconv_fc_relation.py` was added (Section 12). No registered
analysis was changed.

**2026-10-29 — no-deconvolution variant added (Section 15.19).** `run_nodeconv_variant.py` was
added (Section 12). It is the without-deconvolution arm of registered robustness item H6(a),
restricted to the reliability, group-mean and H1 checks of 15.14b and 15.18. It uses stored
parcellated BOLD and needs no raw HCP data. It changes no registered rule.

**2026-10-29 — group means by session reported (Section 15.18).** `qc_group_mean_sessions.py`
was run on the per-subject file of the fixed-lag diagnostic and wrote
`docs/qc_group_mean_report.txt`. The group means of the lagged coefficients agreed in sign
between REST1 and REST2 on the paths and lags that were large in either session. No exclusion,
feature or registered analysis was changed.

**2026-10-29 — H1 run and group-mean follow-up (Section 15.18).** `run_h1.py` was run once on
N = 864 and wrote `docs/h1_results.json`. The SN→DMN, DMN→SN and FPCN→SN coefficients and the hub
quantity were significant after Holm correction; FPCN→DMN (the suppression test), SN→FPCN
and DMN→FPCN were not. `qc_group_mean_sessions.py` was added (Section 12) to check whether the
group means replicate across REST1 and REST2.

**2026-10-28 — fixed-lag reliability diagnostic and H1 script added (Section 15.18).**
`qc_fixed_lag_diagnostic.py`, `run_h1.py` and `test_h1_and_diagnostic.py` were added
(Section 12). The diagnostic is post hoc and exploratory relative to the H2/H3 run and
changes no feature, exclusion or registered analysis. `run_h1.py` implements H1 as fixed
in 15.11.

**2026-10-28 — REST1/REST2 test–retest and HRF/event QC run (Section 15.14b).** Run after
the H2/H3 run and described as post hoc relative to it. The first script
(`qc_testretest.py`) stopped without writing output because the ptseries file of the first
subject (100307) was not on disk. `qc_testretest_network_fallback.py` (Section 12)
reused the stored network-averaged series and produced `docs/qc_testretest_report_v2.txt`.
Test–retest of the EC coefficients was close to zero on every path; the FC edges
reached 0.31–0.40. No exclusion, feature or registered analysis was changed.

**2026-10-27 — confirmatory H2/H3 run executed (Section 15.17).** `run_h2_h3.py` was run once
on N = 864 and both half-samples. The H3 criterion was not met in any variant, the gate is
closed, and H2 is not supported at the registered α. The run was made before the
REST1/REST2 test–retest and HRF-lag comparisons of 15.14 had been run, which departs from
the order stated in 15.14 and 15.16.

**2026-10-25 — pre-analysis decisions recorded (Section 15).** Section 15 records the
implementation choices that the registration and the 2026-10-21 update leave open
(residualisation, motion, ridge and nested CV, seeds and repeats, split-half, outliers,
age band 36+, zero coefficients, R², permutation inference, H1, H4 and H5 mechanics),
each marked as registered or unspecified. It was written before any model was fitted to
an outcome. `make_split.py` was added (Section 12). The section was revised the same
day after a re-read (λ grid, common outlier mask, H3 companion and claim wording, H4/H5 definitions).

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
  make_split.py               (fixed Split-Half A/B assignment, IDs only -> docs/split_halves.txt)
  analysis_core.py            (residualisation, nested ridge CV, outlier rule; library, reads no data)
  test_analysis_core.py       (synthetic-data checks for analysis_core.py; needs scipy)
  qc_outcome_blind.py         (table-based outcome-blind QC, Section 15.14 -> docs/qc_outcome_blind_report.txt)
  permutation_driver.py       (registered and Freedman-Lane permutation tests for H2/H3; library)
  calibrate_permutation.py    (synthetic rejection-rate calibration, Section 15.16 (i)-(iii))
  test_permutation_driver.py  (synthetic checks for permutation_driver.py)
  run_h2_h3.py                (the confirmatory H2/H3 run; checks frozen hashes; writes docs/h2_h3_results.json once)
  qc_testretest_network_fallback.py  (post hoc REST1/REST2 test-retest and HRF/event QC, Section 15.14b -> docs/qc_testretest_report_v2.txt)
  qc_fixed_lag_diagnostic.py  (post hoc fixed-lag REST1/REST2 reliability diagnostic, Section 15.18 -> docs/qc_fixed_lag_report.txt)
  run_h1.py                   (the H1 analysis of Section 15.11; writes docs/h1_results.json once)
  test_h1_and_diagnostic.py   (synthetic-data checks for run_h1.py and qc_fixed_lag_diagnostic.py)
  qc_group_mean_sessions.py   (post hoc group means by session, Section 15.18 -> docs/qc_group_mean_report.txt)
  test_group_mean.py          (synthetic-data checks for qc_group_mean_sessions.py)
  run_nodeconv_variant.py     (post hoc without-deconvolution arm of H6(a): reliability, group means, H1, Section 15.19 -> docs/nodeconv_*_report.txt)
  test_nodeconv.py            (synthetic-data checks for run_nodeconv_variant.py)
  qc_nodeconv_fc_relation.py  (post hoc: no-deconvolution coefficients against zero-lag FC, Section 15.19 -> docs/nodeconv_*_fc_relation.txt)
  test_nodeconv_fc.py         (synthetic-data checks for qc_nodeconv_fc_relation.py)
  make_nodeconv_fc.py         (no-deconvolution FC edges for H6(a), Section 15.20 -> docs/nodeconv_fc_864.csv, local only)
  run_h6a_h3.py               (H6(a): H3 on no-deconvolution features; writes docs/h6a_h3_results.json once)
  test_h6a.py                 (synthetic-data checks for make_nodeconv_fc.py and run_h6a_h3.py)
  make_h6_features.py        (session FC for H6(c) and 145-parcel FC for H6(b), Section 15.21 -> docs/session_fc_864.csv, E:\HCP\h6b\parcel_fc_864.npy; local only)
  run_h6c_h3.py              (H6(c): H3 on REST1-only and REST2-only; writes docs/h6c_h3_results.json once)
  run_h6b_cpm.py             (H6(b): parcel-level CPM FC prediction; writes docs/h6b_cpm_results.json once)
  test_h6bc.py               (synthetic-data checks for the three H6(b)/(c) scripts)
  run_h6_variants.py         (H6(e), motion-dropped, sex-stratified H3 on the primary features; one single-use docs/h6x_<variant>_results.json per variant)
  test_h6_variants.py        (synthetic-data checks for run_h6_variants.py)
  make_wholebrain_fc.py      (300-parcel FC, deconvolved and no-deconvolution arms, Section 15.23 -> E:\HCP\h6b\wholebrain_fc_{deconv,nodeconv}.npy; outside the repository)
  run_cpm_whole.py           (whole-connectome CPM replication check, one arm per call; writes docs/cpm_whole_<arm>_results.json once)
  test_cpm_whole.py          (synthetic-data checks for the two scripts above)
  run_motion_fdres.py        (features residualised on mean FD and FD^2 in training folds: H3 and whole-connectome CPM, Section 15.24; one single-use docs/motion_fdres_<mode>_results.json per mode)
  test_motion_fdres.py       (synthetic-data checks for run_motion_fdres.py)
  fourier_deconv.py          (regularised Fourier inverse filter for the Wiener-versus-Fourier comparison, Section 15.25; library, reads no data)
  calibrate_fourier.py       (synthetic calibration of the regularisation constant; writes docs/fourier_calibration_report.txt and docs/fourier_rho.json once)
  test_fourier.py            (checks of the filter and of the calibration)
  run_fourier_variant.py     (Fourier arm: series, PCMCI, reliability report and per-subject features; modes subset and all; Section 15.25 -> docs/fourier_<mode>_report.txt, _subjects.csv local)
  run_fourier_h3.py          (Fourier arm: H3 on N = 864; writes docs/fourier_h3_results.json once)
  test_fourier_variant.py    (synthetic-data checks for the two scripts above)
  run_diag27.py              (scaling and amplitude diagnostic, 3 signals x 3 scalings, Section 15.27; modes selftest, subset, all -> docs/diag27_<mode>_report.txt, _subjects.csv local, docs/diag27_plots local)
  make_figures.py            (Figures 1 and 2 of the manuscript from the stored reliability reports and H3 result files; reads no subject-level data -> docs/figures/fig1.png, fig2.png, fig1_values.json, fig2_values.json)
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
Split (2026-10-25, SHA-256): `make_split.py`
`0f236de9f0cde1949b56bec1f0882b38d28728691a27d5ea76307c8b92f2b8ae`;
`docs/split_halves.txt`
`25c9ec9c89b578e3cef0d76b9414f72c063372a749c50cf02133a59870db81a3`.
Analysis code (2026-10-26, SHA-256): `analysis_core.py`
`c451932b31dadd9633722e18a928eedc6f78a62b04ad1cb85422bcc9f583fb33`;
`test_analysis_core.py`
`6c4b3d4438cce74e8ccc3a134dcfdf17d4e22964657cc2ef7a315c8416d67a80`;
`qc_outcome_blind.py`
`cbd7cf1ad053d2220f0e7a39f84a022dbe905728a26f3c9b37119772897a3ca7`;
`permutation_driver.py`
`f75d6fce32df51c55ee92a56e4221b31816c9578230b21068e7d2483787bfd9e`;
`calibrate_permutation.py`
`f1ee172194f721df300dce780df5ecae9c684f6358ae3a33a0965879f87e42a0`;
`test_permutation_driver.py`
`a9909067c2f46585cb0b489b2cacbf884014976fa1418215b0aee10a10e3e173`.
Confirmatory H2/H3 script (2026-10-27, SHA-256): `run_h2_h3.py`
`7d33ce8392953b49e222807a8ed80f2901bdc349cb4434abfc9b3c475041e356`.
It was run on real data on 2026-10-27 (Section 15.17).
Its output `docs/h2_h3_results.json` (SHA-256 `800b6be759555c248104d0fd1d7ad5dad484de6c368720af0451a855fadb1dc2`) was hashed on 2026-10-28.
Post hoc QC script (2026-10-28, SHA-256): `qc_testretest_network_fallback.py`
`98e1f774c233ba54a128e79af0cfe18f179748af60c409c9472ae7409bb2e88d`.
An earlier version, `qc_testretest.py`, stopped on a missing ptseries file before writing
any output and is not part of the record.
Post hoc fixed-lag diagnostic and H1 scripts (2026-10-28, SHA-256): `qc_fixed_lag_diagnostic.py`
`92cdf83a4362051b8cde121c17dd056dae9be682ec2c0bc23d87459c3832297d`;
`run_h1.py`
`b81376d5506a6de4ad6442ffa9d49dde77ede279be6accb128e77800201b55e1`;
`test_h1_and_diagnostic.py`
`9d44ce3a97303e44daa68aff7374610889c62959c9e2e7bc8752c918707bf7b6`.
An earlier version of the test file failed on Windows because of command-line quoting in one
test; `run_h1.py` and the diagnostic were unchanged. The diagnostic was run on real data on
2026-10-29 (Section 15.18).
`run_h1.py` was run once on real data on 2026-10-29. Its output `docs/h1_results.json`
(SHA-256 `b5090baa868daa213c489b5e9e96f51dad3dd44ab5766ebb68313529df36d7c2`) was hashed on
2026-10-29. Group-mean follow-up (2026-10-29, SHA-256): `qc_group_mean_sessions.py`
`c2a3ad984fb3c1916b57a1d06a7dc6324c557f38d09e3ea21ba72577c1b9ccd3`;
`test_group_mean.py`
`20078c8262608b97a16320d3fd765438476714de41f99b9fede65f6180d3da26`.
Its output `docs/qc_group_mean_report.txt` (SHA-256 `9d355d7ba430bd9ad2dd94b8073b5ba382df67019cfe293dc4874b3853d65cb9`) was hashed on 2026-10-29.
No-deconvolution variant (2026-10-29, SHA-256): `run_nodeconv_variant.py`
`f55b206c14e17d5e97a8ca7e70dfd09927c95c9345cf1f1ca481f09195e776e1`;
`test_nodeconv.py`
`6f91e7ed6e5037a37fd68e76cfe7e4fe51e8c824783a2cdf7a033a1d114e6289`.
It was run on the 150-subject subset on 2026-10-29. FC-relation follow-up (2026-10-29, SHA-256):
`qc_nodeconv_fc_relation.py`
`4a15fa0570a6c1112a464daec8b77bdf19168c4cdf7f953bffff6bbee3d255e1`;
`test_nodeconv_fc.py`
`30414a6e7194cb5f4048d48141c78cd56a3ee4dfc670768d1bdc776a67cbc046`.
The subset report `docs/nodeconv_subset_report.txt` (SHA-256 `c4c3f0f1356c966277d535a52d6a17df3fcb45407f2b1d49c0732b528bf44058`) was hashed on 2026-10-29. The FC-relation
check was run on the subset and the no-deconvolution variant on all 864 subjects on 2026-10-29.
The reports `docs/nodeconv_subset_fc_relation.txt` (SHA-256 `fdbadc2736a3a4308137c491067b3d2763c8df15939ab54834acf66b9ca02f5b`)
and `docs/nodeconv_all_report.txt` (SHA-256 `c8b61f8fc89a89c97b22194c1c2d7a89b7f9a786ff2b8f1f1b4820f0e2181d29`) were hashed on 2026-10-29.
H6(a) scripts (2026-10-29, SHA-256): `make_nodeconv_fc.py`
`1c4b6e99bd8d6fcad18d884b933d852ea42d43b77f7ecb100c44aa833f13a92d`;
`run_h6a_h3.py`
`88003cf261ccb7de61e071ab2b6ff5b8575a3d42aa4bd9882eca72f651925430`;
`test_h6a.py`
`3843234a30d2175cdd84089c0eb9b38dd07ab809b5aafae78e7ed539d63f5be5`.
H6(a) feature files (2026-10-30, SHA-256; local only, hashed before the run): `docs/nodeconv_fc_864.csv`
`97ecdc80f44365941f9043695fed5945a303216e52806dc129c0941906a615e2`;
`docs/nodeconv_all_report_subjects.csv`
`ecdc10cbd0c6b579791a9bd24fd437bb474852aef0537bcdac31a087a85cc21b`.
`docs/h6a_h3_results.json` (SHA-256, 2026-10-30) `85df75e913097b969d50007a19878f08da3d52da9f3de7567650673487887c53`.
`run_h6a_h3.py` was run once on real data on 2026-10-30 (Section 15.20); it checked the hashes of
`analysis_core.py`, `permutation_driver.py` and both feature files before reading an outcome.
H6(b)/H6(c) scripts (2026-10-30, SHA-256, hashed after the tests passed and before any run): `make_h6_features.py`
`b846f83c6c626c6e030ddec107075d79938da3d20299c2a69b30a4d65ab30c35`;
`run_h6c_h3.py`
`3dc54bbf2db25b58e1a89fb0aab363376ad30f170ecbe012acddff7cd860f190`;
`run_h6b_cpm.py`
`09abb3efd707cf9d39ea5110401adfa31a4b10a0e32782037b556400be07d516`;
`test_h6bc.py`
`9b60b24e1ea396c5a1da7f393bae24a579f1bf4e87b632902922d6b57c9cf507`.
H6(b)/H6(c) feature files (2026-10-31, SHA-256; local only, hashed before the runs; `make_h6_features.py` was run once on
real data and passed its reproduction checks): `docs/session_fc_864.csv`
`115ec698296208be614276f5ed77f5e74ba4cc19381e087d1c232c0cc8e9c295`;
`E:\HCP\h6b\parcel_fc_864.npy` (864 x 10,440, outside the repository)
`93fcf28926a727fada9a0505d9175ca61a103660440215e74f13531cec6b5ad6`;
`docs/qc_fixed_lag_report_subjects.csv` (the session EC source, first written by the 15.18 diagnostic)
`fb10fdb3704deabe315b3e1cb74419444b0c2151d5cbd7c5739f9e849e10ff8f`.
`docs/h6c_h3_results.json` (SHA-256, 2026-10-31) `f54ae038efd4c16a48d47bb42ff8865d6d5754ef6fc7d912325143b51de2a47f`.
`run_h6c_h3.py` was run once on real data on 2026-10-31 (Section 15.21); it checked the hashes of `analysis_core.py`,
`permutation_driver.py` and both feature files before reading an outcome.
`docs/h6b_cpm_results.json` (SHA-256, 2026-10-31) `d7fe2efc83cdc824991cf1ff23ab389fa5a49b6ed8c0c86d1b3d3fc13b889e83`.
`run_h6b_cpm.py` was run once on real data on 2026-10-31 (Section 15.21); it checked the hashes of `analysis_core.py`,
`permutation_driver.py`, the session csv and the parcel matrix before reading an outcome.
H6(e)/motion/sex-stratified scripts (2026-10-31, SHA-256, hashed after the tests passed and before any run): `run_h6_variants.py`
`7e963409f32f128ec1afc127d44550c68d6dab0ab7351318f26a84ba1cba3aa4`;
`test_h6_variants.py`
`8decc9f5f80a2fcc8e872b7c1e5057a3e4947d99789b649403f15a8ee33a9189`.
The analysis table holds 44 subjects with `structural_qc_flag` True and 820 with False; 463 female and 401 male (checked before the runs, flag and sex columns only).
Results files (SHA-256, 2026-10-31; each variant run once): `docs/h6x_h6e_results.json`
`1cb04890b2f24248e4b7889b7c98eb435e5cfd023c40cc72b367076dc9aa282d`;
`docs/h6x_motion_drop_results.json`
`765f5e85f913c1b77aa5fd26cba6c1c2306ce5bbce0b4ef5f84b15f783deb451`;
`docs/h6x_sex_F_results.json`
`927589370f8b7aeaa3343c0fd35326dba380563e0415cc023339dac207ffe099`;
`docs/h6x_sex_M_results.json`
`abe0148043696d766abcb3dc9415b68129aa0f6fcaa43dfb627f1e0deceab64c`.
Whole-connectome CPM scripts (2026-10-31, SHA-256, hashed after the tests passed and before any run): `make_wholebrain_fc.py`
`0ced150e58470446b2db848077939510f8049486e6b2119fb1a33c9a59acbad6`;
`run_cpm_whole.py`
`944aaacd11af1a5b5d1b190493b604d479de3b06e295f547e0f33fa0e22cdd5b`;
`test_cpm_whole.py`
`00deb7a454a7208d5076ef0c13486147a58a42ea9252fb77e16922b207041fdb`.
Whole-connectome feature matrices (2026-10-31, SHA-256; 864 x 44,850, float32, outside the repository, hashed before the runs;
`make_wholebrain_fc.py` was run once on real data and passed its reproduction checks): `E:\HCP\h6b\wholebrain_fc_deconv.npy`
`74ff5a3de7197b9596393889b9fef6af4689ee112b20b4c0b77be3a40834ec5a`;
`E:\HCP\h6b\wholebrain_fc_nodeconv.npy`
`98ee2c5d39120670b54019ce8a64e4eae4a4d9accff0ad5d34d8be03c6d8ec1a`.
Whole-connectome CPM results files (SHA-256, recorded 2026-11-06; each arm run once): `docs/cpm_whole_deconv_results.json`
`4816b4e3d907c82d90308085291378407233f521eea1e8d9cbe8ddc1840c8886`;
`docs/cpm_whole_nodeconv_results.json`
`802d6a283e10e540f17e1171fa3d1c26544e8b55fb44ccf99a5c34a7615d5d04`.
`run_cpm_whole.py` checked the hashes of `analysis_core.py`, `permutation_driver.py`, `run_h6b_cpm.py` and the matrix before reading
an outcome. The scripts and matrices were committed and hashed before the runs (commits of 2026-10-31).
FD-residualised motion scripts (2026-11-06, SHA-256, hashed after the tests passed and before any run): `run_motion_fdres.py`
`7b206f73f75c4779263a9050338aeed653d7b8b9a2e1c8b42f16e896993200d2`;
`test_motion_fdres.py`
`09dfa17bcf2dcc5dfaf528b5e07210ae92435bb2855da6b486a34321438503b4`.
FD-residualised results files (SHA-256, recorded 2026-11-07; each mode run once): `docs/motion_fdres_cpm_nodeconv_results.json`
`518f00d4a3be4b2afa34b588679353e27c536f1eb62f5e2eaf308ec0671d3424`;
`docs/motion_fdres_h3_results.json`
`52f67b44b1d55105b4f2d76ae5bfbc0428bec53413028ed2c6604dac377d1baf`.
`run_motion_fdres.py` checked the hashes of `analysis_core.py`, `permutation_driver.py`, `run_h6b_cpm.py`, `run_h6a_h3.py` and, for the CPM
mode, the matrix before reading an outcome. The scripts were committed and hashed before the runs (commit of 2026-11-07).
Fourier-deconvolution scripts (2026-11-07, SHA-256, hashed after the tests passed and before the calibration was run): `fourier_deconv.py`
`314676f8f135f5f7fa38d02e7beaec1f98162f6ee2a3c1f827a143f0b7d1d473`;
`calibrate_fourier.py`
`a52e08f28bfb0335bdcd69e939068bf0a1567704df49af06424803a3b022fa95`;
`test_fourier.py`
`694d94fc2df0b46c6d15067e9f87f9aafa58d3bf74ddf4692808f8f0439c4d4c`.
Fourier calibration outputs (2026-11-07, SHA-256; synthetic data only; the calibration was run once): `docs/fourier_calibration_report.txt`
`34ab1c22f46b9b113b39407a8048df8ffb599643788f1210686a34cab13ccbdf`;
`docs/fourier_rho.json`
`8ec3f01701d1d524eebcd4b02f88c56ba73737d6759c930abf5a6149820d9071`.
Fourier real-data outputs (2026-11-07, SHA-256; outcome-blind; each mode run once): `docs/fourier_subset_report.txt`
`cc9d44769f5f193d2858eb12fbcba7fc9a52ad771ef87ed4670c9bab1a259477`;
`docs/fourier_all_report.txt`
`bf0423190827800af0fc4f42adf056fd527592434a870da02a003d3807d03b24`;
`docs/fourier_all_report_subjects.csv` (Stage 2 features, local and gitignored)
`d50b515bbffd7ed9021a3d23bfd0c16b0fd33dd85398bcb4a673c3808cdffc9c`;
`docs/fourier_h3_results.json` (H3 on the Fourier features; the run was made once)
`a9b08c5190e0fab564f32c2357d0fb5d02a28f5552915c153b3de6bc86355150`.
Fourier stage scripts (2026-11-07, SHA-256, hashed after the tests passed and before any real-data run; commit a9bb371): `run_fourier_variant.py`
`40ffa72e5746957549099fadafb536853ab0ba0af1a1efbcb9d745333d32b05e`;
`run_fourier_h3.py`
`cc1d998c0cf00e1b6620068fd712c4d1ad49c1c60673617e6d200389489a42fb`;
`test_fourier_variant.py`
`7e7477e41863f5cd97ec0c0ea60c2f2d9042c95e79d2106b44a743ecac547e2b`.
Scaling and amplitude diagnostic (Section 15.27, 2026-11-28, SHA-256): `pipeline/run_diag27.py`, version committed before the runs (commit 089593c, not the version that ran)
`bc2ccdbb917e60f6abadc69f9497c4f4799420fac321902bc693ca534fa2a6c2`;
`pipeline/run_diag27.py`, version that produced the reports (hashed after the runs, committed afterwards; see departure 9 in 15.26)
`2989f9d69fa1d9b49b072e64ff1c3071f523d1d4ef8c0b41c9750275690e0f9b`;
`docs/diag27_subset_report.txt`
`9651615f4d81c6e6d60cb5a4b3b5c3b37feb9c08c1c88cd90091eadf25b11664`;
`docs/diag27_subset_subjects.csv` (local and gitignored)
`6dcb82871dd3e322f2ea17ffd62e05335fd694d9da17e9a69b1a59b7149101dd`;
`docs/diag27_all_report.txt`
`4d6e8d205e120fa36adf0562b7ede6db587783f507a067e1848ddf2e7ec56a97`;
`docs/diag27_all_subjects.csv` (local and gitignored)
`f589a9c088235ee36766fd9c8d98271fa75cd9fa91781cd5338ef3f1cab62ec5`.
Each mode was run once; the plots (`docs/diag27_plots/`, local and gitignored) are not hashed.
Run-join diagnostic (Section 15.28, 2026-11-29, SHA-256): `pipeline/run_diag28.py`, hashed after the trial and the full run, which used this file (departure 10 in 15.26)
`66dd26c316398fdd0fb5cc4a270b01109466205cef9c16e6a1b6fb3859877a96`;
`docs/diag28_trial10_report.txt`
`578e2c84b497f7639848c27011126e385f6cffa0b2156e4d02c45f8503a3927b`;
`docs/diag28_trial10_subjects.csv` (local and gitignored)
`257c68f3d49a37cadb0564b732f1db2c23a67524cadd0db6e31138407aeaf5a8`;
`docs/diag28_all_report.txt`
`479fa828728fe56e57da52130a26b2cdf5833931bd727015415448f590d50d86`;
`docs/diag28_all_subjects.csv` (local and gitignored)
`f3e33d72b2ea8c4fffc00e95a235ff2ff5aea2455ebcfff3665281ceeb0ffd99`.
Each mode was run once.
Manuscript figures (2026-12-04, SHA-256): `pipeline/make_figures.py`, hashed before the run
`ce72c93338acfb5beb3f092f9a42d930b724df532d8ae5c93ce33b699d7a1b1e`;
`docs/figures/fig1.png`
`12cff78f9492008ee8ec6a4dc8497f921542a22f8978e02360bfb1bec60052f8`;
`docs/figures/fig2.png`
`707ad365f30d6c8654ca0fd7088e8fee729123035dd4e816e75513c944108c76`;
`docs/figures/fig1_values.json`
`ecd9b4d7c05a25aa431b00c7af3a55ec35359eaf65fa9f9ec682ce5e29b55f83`;
`docs/figures/fig2_values.json`
`f69d9f10be12152d6131bd40ffb125e2c788d1d1a2ed59fad084d5115a09d92b`.
The script was run once. The PNG hashes depend on the plotting library version (matplotlib 3.11.0 on the run machine).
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

## 15. Analysis decisions (recorded 2026-10-25, before any outcome analysis)

This section records implementation choices that the registration and the 2026-10-21
update leave open. It does not change any hypothesis, the gatekeeping order, the
outcomes, or the analytic sample (N = 864). Each entry says whether the point is
registered or unspecified, and names any deviation. No model had been fitted to an
outcome when this section was written.

**Disclosures about what was viewed before this record.** (1) On 2026-10-22 the
per-path means and SDs of the six EC coefficients (SN→FPCN +0.017, SN→DMN −0.062,
FPCN→SN +0.032, FPCN→DMN +0.013, DMN→SN −0.076, DMN→FPCN −0.004; SDs 0.20–0.24) and
the means of the three FC edges (Fisher z: SN–FPCN +0.233, FPCN–DMN −0.043, SN–DMN
−0.421) were viewed. No outcome was involved, but H1 is therefore not blind at the level
of group means. (2) During tooling checks the marginal ranges of the four outcome
variables and the first rows of the candidate list, including outcome values for two
subjects, were viewed in the working session while the scripts were built. The date of these
views is not recorded, so the record does not establish whether they came before or after the 2026-10-21
update. Outcome values were therefore seen before the primary analyses, for the marginal ranges and for two
subjects; no connectivity–outcome relation of any kind had been viewed. Statements in the manuscript or on
OSF that no outcome values or scores had been seen are not correct and are corrected there.

### 15.1 Covariate residualisation (unspecified: timing within CV)

The covariates are an intercept, three age-band indicators (reference 22–25), sex
(M = 1), `mean_fd_all` and `PMAT24_A_CR`. In every outer training fold, OLS of the
outcome on these covariates is fitted on training rows only, and the training
coefficients are applied to both training and held-out rows. The same procedure is
repeated inside each inner fold during λ tuning. OLS uses the minimum-norm solution
(pseudo-inverse), so an empty indicator column receives a zero coefficient. Predictors
(FC, EC) are not residualised for covariates, as registered. Reason: residualising the
whole sample before CV lets held-out outcomes shape the training targets.

### 15.2 Motion (registered: FD in the adjustment set and as an H6 item; the H6 wording is redundant)

Primary analysis: `mean_fd_all` enters the outcome adjustment only. The registered H6
item "motion as an additional covariate beyond the standard adjustment set" is
implemented, as a post-registration interpretation and a new sensitivity method, by
residualising the nine features on `mean_fd_all` and its square, with coefficients fitted
on training folds only. A second, separately labelled run drops
`mean_fd_all` from the outcome adjustment set. H6(c) runs use `mean_fd_REST1` and
`mean_fd_REST2` for the matching runs. Neither motion variant alters the primary model.

### 15.3 Ridge and nested CV (registered: nested CV, ridge; details unspecified)

Outer 10-fold CV, inner 5-fold CV on the outer training rows. Model 1 (3 FC edges) and
Model 2 (3 FC edges + 6 EC coefficients) share the outer folds and tune λ independently.
The ridge objective is mean squared error plus λ times the squared coefficient norm, with
an unpenalised intercept. Predictors are standardised with training-fold means and SDs
(recomputed inside each inner fold). One fixed λ grid is used for every observed,
permuted and split-half analysis and for both models: 61 log-spaced values from 1e-6 to
1e6. The value with the lowest mean inner MSE is chosen, and ties go to the larger λ.
The grid is never changed after the first outcome run, and no outcome-dependent rule
adjusts it.

Optima at either edge are accepted. With a true correlation near 0.1 the data often
prefer very strong shrinkage; at the upper end the coefficients are near zero and the fit
is effectively intercept-only, though not exactly so. For each model and analysis, the
shares of inner tunings at the lower edge, at the upper edge, and in between are
reported.

### 15.4 Seeds, repeats and permutations (unspecified: repeat count)

Generator: NumPy PCG64 (`default_rng`); subject IDs sorted numerically before any
randomisation. Outer folds for repeat r use `default_rng([20261025, r])`; inner folds for
repeat r and outer fold k use `default_rng([20261026, r, k])`.

| Procedure | Seed |
|---|---:|
| Outer CV partitions | 20261025 |
| Inner CV partitions | 20261026 |
| Split-half A/B assignment | 20261027 |
| Permutation testing | 20261028 |
| Bootstrap procedures | 20261029 |
| Subsampling for the outcome-blind QC (15.14) | 20261030 |
| Synthetic calibration of the Fourier regularisation constant (15.25) | 20261107 |

Two readings of the registration exist: "1,000 shuffles" under H2, H3 and H6(b) as 1,000
label permutations, and H5's "1,000 CV iterations" as 1,000 CV repeats. The first governs
every inferential statistic (it gates); the second is run only for the H5 comparison
below. Observed statistics and each permuted statistic use the same procedure:
10 repeats of 10-fold CV with fresh fold assignment per repeat, results averaged over
repeats, and each permutation reuses the observed run's outer partitions. The one place
the registration names CV iterations, the H5 paired comparison "across the same 1,000 CV
iterations", is run as registered on the observed models (1,000 repeats, no
permutations) and reported next to the subject-level bootstrap (15.12).

### 15.5 Split-half A/B (registered: random 50/50, stratified by sex; seed unspecified)

One fixed split, made by `pipeline/make_split.py` with seed 20261027: within each sex
the IDs are shuffled; females (463) give 232 to A and 231 to B, males (401) give 200 to A
and 201 to B, so each half holds 432. The assignment is stored as an ID-only file
(`docs/split_halves.txt`), hashed and committed. Realised split (2026-10-25): 432 per
half; age bands A/B: 22–25 100/97, 26–30 189/182, 31–35 138/152, 36+ 5/1. Each half runs its own nested CV and
1,000 permutations with no information from the other half. Stratification is by sex
only, so the six 36+ subjects can fall unevenly between halves, including 6/0. Family
structure cannot be respected (restricted data denied).

### 15.6 Outliers (registered: ±3 SD and Cook's D > 4/N, run with and without)

"Excluded" means excluded from fitting only. In the outliers-excluded analysis one common
mask is computed in every training partition, inner and outer, and applied to both models
and every λ, so Model 1 and Model 2 are always fitted on the same participants. The mask
never touches validation or test rows. A row is dropped if the adjusted outcome or any of
the nine features (3 FC edges, 6 EC coefficients) lies beyond ±3 SD of that partition's
mean, or if its OLS Cook's distance exceeds 4/n (n = rows in the partition), where Cook's
distance comes from the regression of the adjusted outcome on the nine features plus an
intercept. This is the λ = 0 case of the ridge deletion-influence statistic implemented in
`ridge_influence` (checked against brute-force row deletion), and it is how the registered
"Cook's distance > 4/N in the fitted models" is implemented here: one λ-independent mask
instead of separate, λ-dependent masks for the two models, which would let the models
differ in training participants. Inner tuning applies the same rule inside each inner
training partition and scores on all inner validation rows, so the tuned procedure is the
one the outer fit uses. Held-out outer rows are never dropped, so the included and
excluded runs score the same subjects. On synthetic data the rule drops about 7–8% of
training rows per fold (maximum 8.9% with zero-inflated EC); the share dropped is
reported in the real runs.

### 15.7 Age band 36+ (registered: four bands)

All four bands are kept, with three fixed indicator columns in every fold and half. The
36+ band has 6 subjects. A fold or half with no 36+ rows gets a zero coefficient for that
indicator (15.1) and the occurrence is logged. No pooling or removal. A labelled
post-registration sensitivity run (not one of the registered H6 comparisons) merges 31–35
and 36+ ("31+").

### 15.8 EC zeros and blank lags (registered)

`ec_*` enters as stored. Zero means "not detected" under the frozen PCMCI rule, not "no
effect". `lag_*` and `p_*` columns are never model inputs. There are no significance
indicators, imputation or transforms (extra features would also change u = 6).

### 15.9 Effect-size statistics (unspecified)

Predictive R² is pooled over the ten held-out folds of one repeat:
1 − Σ(y − ŷ)² / Σ(y − ȳ_train)², with ȳ_train the mean of the corresponding training
fold, and is averaged over repeats. Model 1 and Model 2 use the same denominator.
ΔR² = R²(Model 2) − R²(Model 1). For H2 and H3, the adjusted outcome and the predictions
are divided by the training-fold SD of the adjusted outcome before pooling. The H2 statistic is the Pearson r between the pooled
out-of-fold predictions and the adjusted outcome, averaged over repeats; H2 is tested
one-tailed (positive) at α = 0.05 against the permutation null, since the registration
lists no α for H2. Its permutation null is the DCCS permutation of 15.10.

### 15.10 H3 inference and gate (registered: permutation, ΔR² ≥ 0.02; gate details unspecified)

The registered null permutes the raw DCCS values across subjects (covariates and features
stay in place), reruns the full procedure (residualisation, inner tuning, both models)
1,000 times, and gives p = (1 + #{null ΔR² ≥ observed}) / 1,001, one-tailed. H3 passes a
version if p < 0.05 and observed ΔR² ≥ 0.02.

Interpretation limit. This null removes the DCCS–FC and DCCS–EC relations together. A
significant result shows that the nine features jointly predict beyond that null. It does
not by itself show that EC adds beyond FC. The ΔR² ≥ 0.02 criterion and the companion test
below address that question.

Gate (post-registration operational rule, fixed before any outcome analysis). The
registration reports the outlier-included and outlier-excluded analyses with neither
primary, and does not say what "H3 significant" means when they differ. The gate opens
only if both versions pass on N = 864. If they diverge, H4 and H5 are reported as not
confirmed. This is stricter than the registration states; it is the only rule that does
not select a version. Split halves are reported with effect sizes and uncertainty; ΔR² > 0
in both is read as convergence and does not gate, consistent with the registration's
statement that the halves are "informative, not independently powered".

Companion (does not gate): Freedman–Lane conditional null on raw DCCS. Raw DCCS is
regressed by OLS on the covariates and the 3 FC edges over the full sample. Each null
dataset is Y* = fitted values + permuted residuals. Y* goes through the normal pipeline
(in-fold residualisation, tuning, both models), 1,000 times, with p as above. The
covariate and FC relations stay in the null; EC carries no information given them. The
companion answers "does EC add beyond FC" and is reported as a different question from the
registered test. Its calibration is checked on synthetic data (15.16); if it is not
calibrated, it is dropped before outcomes are analysed and the drop is recorded here.

Claim wording. The registered test and the ΔR² ≥ 0.02 criterion decide whether H3 is met
as registered. The statement that EC adds predictive value beyond FC is made only when
the calibrated companion test is also significant at one-tailed 0.05. If the companion
is dropped or not significant, results are described as prediction improving when EC is
added, and the paper states that the registered null cannot isolate incremental value.

### 15.11 H1 (registered: t-tests or Wilcoxon if non-normal; two-tailed α = 0.01; Holm over 8)

The eight tests are the six one-sample tests of each coefficient against 0, the hub test
and the suppression test, all two-tailed. Hub: out = |SN→FPCN| + |SN→DMN| against
in = |FPCN→SN| + |DMN→SN|, paired t. FPCN→DMN is counted as supported only if the test
is significant and the mean is negative (the registered H0 "≥ 0" is applied as the
significance and sign condition). The t-test is primary; the Wilcoxon signed-rank test
is primary for a quantity only if its |skew| exceeds 1. Both are always reported.
Wilcoxon drops exact zeros (about 10% per path), and the n used is reported. With both
two-tailed, the FPCN→DMN one-sample test and the suppression test use the same coefficient
and give the same p-value. The family keeps the registered eight tests, so Holm runs over
eight with seven distinct p-values.

### 15.12 H5 (registered: DCCS-trained model, no refit, paired, Holm over 2)

Each adjusted outcome is expressed in training-fold SD units. The DCCS-trained Model 1
and Model 2 predictions are scored against z-Flanker and z-2-back without refitting;
ΔR² uses the training-fold mean of the scored outcome as reference. For H5, each
subject's prediction is the mean of that subject's out-of-fold predictions over the 10
repeats. The subject's scored outcome is the mean over the same repeats of that
subject's fold-adjusted, training-SD-scaled outcome, and the subject's reference mean is
the mean over the repeats of the training-fold mean that applied to that subject. With
y_i, ŷ_i and ref_i these three averages, R² = 1 − Σ(y_i − ŷ_i)² / Σ(y_i − ref_i)². The
reported ΔR² values and the bootstrap (which resamples subjects as units, carrying
y_i, both models' ŷ_i and ref_i) use these quantities. The H3 ΔR² is the mean of
per-repeat values (15.9).

Inference is a subject-level paired bootstrap (5,000 resamples) of ΔR²(DCCS) −
ΔR²(other), one-tailed, Holm over 2. It conditions on the already generated predictions
and does not include variation from model training; its p-values are conditional on the
fitted prediction rule. The registered 1,000-iteration paired comparison (15.4) is
reported alongside; its iterations reuse the same subjects and are not independent
observations. Without refitting, ΔR² on Flanker or 2-back mostly reflects their
correlation with DCCS, so this is a weak specificity test; a refit variant would be
exploratory.

### 15.13 H4 (registered: general dominance, bootstrap; mediation)

General dominance (Budescu) is computed over the 6 EC predictors with the 3 FC edges as
an always-included block, by in-sample OLS on the adjusted DCCS. The weight of predictor j
is its average incremental R² over all subsets of the other five EC predictors (averaged
first within subset size, then across sizes), above the FC block. It is an average
incremental contribution, not variance uniquely attributable to one predictor; the
registration's "unique R²" is read this way. The covariate adjustment is refitted inside
each of 5,000 bootstrap resamples. Four one-tailed pairwise comparisons of weights, in the
registered direction: FPCN→DMN > DMN→FPCN, FPCN→DMN > SN→DMN, SN→FPCN > FPCN→SN,
SN→FPCN > SN→DMN.

Mediation: X = ec_SN_FPCN, M = ec_FPCN_DMN, Y = adjusted DCCS, no further covariates,
bias-corrected bootstrap CI (5,000) on the indirect effect a×b. The registration gives no
sign for a×b, so the test is two-tailed. Holm runs over these 5 tests. The mediation
result is a statistical indirect-path estimate and carries no causal claim.

### 15.14 Outcome-blind QC (unspecified)

Before H2/H3: per-path selected-lag distributions; sign consistency across subjects;
whether subjects with |ec| > 0.6 differ in HRF lag, event rate or motion; feature
distributions and extremes; the relation of each feature to `mean_fd_all`; and a
REST1 vs REST2 test–retest of the EC coefficients in 150 randomly drawn subjects (seed
20261030). None of these creates an exclusion or changes a feature. The findings are
written to the spec before H2/H3 run.

### 15.14a Findings of the table-based QC (run 2026-10-26, N = 864)

- EC coefficients are roughly symmetric: per-path means from −0.076 to +0.032, SDs 0.20–0.24,
  skew at most 0.40 in absolute value, 9–12% exact zeros, and 0.2–1.9% of values with
  |ec| > 0.6. Twenty-six of 864 subjects have at least one feature beyond ±3 SD (12 EC
  cells, 17 FC cells), mostly in the FC edges.
- Signs mix across subjects on every path. SN→DMN and DMN→SN are mostly negative (34% and
  30% positive); the other four paths are 49–57% positive. The selected lag is 1 for
  70–75% of non-zero coefficients, and at lag 1 the sign split follows the path-level split.
- Reciprocal paths are correlated across subjects: SN→FPCN with FPCN→SN r = 0.32, SN→DMN with
  DMN→SN r = 0.44, FPCN→DMN with DMN→FPCN r = 0.40. The largest EC–FC correlation is 0.12
  and the largest correlation among the nine features is 0.44.
- Association with `mean_fd_all` (Spearman): FPCN–DMN FC 0.134 (p = 7.5e-5), SN–DMN FC 0.102
  (p = 0.0026), SN→DMN EC 0.068 (p = 0.047), DMN→SN EC 0.082 (p = 0.016); all other features
  |rho| < 0.02 except |ec| terms of at most 0.09. The outcome adjustment removes the linear
  FD association from the outcome; the features keep theirs, which the H6 FD-feature
  residualisation addresses.
- The group means above make the directional pattern of H1 visible. No H1 test has been run.
- At the time of this table-based QC the HRF-lag/event-rate comparison and the
  REST1-vs-REST2 test–retest had not been run. H2/H3 were run on 2026-10-27 before them
  (15.17); the test–retest and HRF/event comparison were run on 2026-10-28 (15.14b).

### 15.14b Test–retest and HRF/event QC (run 2026-10-28; post hoc relative to the H2/H3 run)

`qc_testretest_network_fallback.py` (SHA-256 in Section 12) checked the SHA-256 of
`run_pcmci.py` and `average_networks.py` against `docs/POST_REGISTRATION_CHECKSUMS.txt`, then
processed all 864 subjects. The ptseries file of 100307 was not on disk (the parcel-label
source was found for 863 of 864 subjects), so the stored `network_averaged_SN_FPCN_DMN.npy` (4800 × 3, the
input of the primary PCMCI) was split into REST1 (rows 1–2400) and REST2 (rows 2401–4800)
and passed through the frozen PCMCI call and lag rule. The slice-to-session assignment was
checked against `REST1_deconvolved_2400x300.npy` and `REST2_deconvolved_2400x300.npy`
(minimum column correlation over subjects 1.000). Recomputing the 4800-frame coefficients for
the first three subjects reproduced the analysis table to 6.9e-17. The table was read for
`subject`, `mean_fd_all` and the `ec_`/`lag_` columns only. Output:
`docs/qc_testretest_report_v2.txt` (aggregates) and a per-subject CSV (local only).
A 150-subject subset (seed 20261030) is reported beside all 864.

REST1 vs REST2, N = 864 (sessions of 2,400 frames; the projection is 2r/(1+r)):

| Quantity | Pearson r | ICC(2,1) | Projected r (4,800 frames) | Both non-zero | Sign agreement when both non-zero |
|---|---:|---:|---:|---:|---:|
| SN→FPCN | 0.026 | 0.026 | 0.051 | 95.4% | 49.6% |
| SN→DMN | −0.034 | −0.034 | −0.070 | 94.9% | 49.3% |
| FPCN→SN | −0.070 | −0.070 | −0.150 | 91.6% | 48.2% |
| FPCN→DMN | 0.038 | 0.038 | 0.073 | 92.4% | 52.4% |
| DMN→SN | 0.005 | 0.005 | 0.010 | 94.1% | 49.9% |
| DMN→FPCN | 0.007 | 0.007 | 0.013 | 95.8% | 50.7% |
| FC SN–FPCN | 0.328 | 0.327 | 0.494 | | |
| FC FPCN–DMN | 0.309 | 0.309 | 0.473 | | |
| FC SN–DMN | 0.396 | 0.393 | 0.567 | | |

- Reciprocal asymmetries (ec_AB − ec_BA) had r between −0.011 and 0.020, and sums between
  −0.043 and 0.046. The 150-subject subset gave EC r between −0.109 and 0.088 and FC r
  between 0.178 and 0.471.
- The Pearson correlation between each 4,800-frame coefficient and the mean of its two
  session coefficients was 0.214 (SN→FPCN), 0.369 (SN→DMN), 0.246 (FPCN→SN), 0.315
  (FPCN→DMN), 0.251 (DMN→SN) and 0.263 (DMN→FPCN).
- Thirty-six of 864 subjects had at least one |ec| > 0.6. Against the other subjects they did not
  differ in all-parcel HRF lag (medians 5.18 vs 5.08 s, Mann–Whitney p = 0.25), event
  count (118.7 vs 120.9, p = 0.24) or `mean_fd_all` (0.132 vs 0.146 mm, p = 0.135).
  The all-parcel median HRF lag was 5.08 s (IQR 4.93–5.27).
- Network-level HRF lag and event-rate summaries, and the correlation of each coefficient with
  the lag difference between its two networks, were not produced: the parcel-label source
  was available for 863 of 864 subjects and the script produces these only when it is
  available for all.

Reading: in this sample the session-to-session agreement of the EC coefficients was
indistinguishable from zero on all six paths, with sign agreement at chance, while the FC
edges of the same sessions agreed at 0.31–0.40. The check does not identify a cause. The
candidates not examined here are the min-p lag selection, the absence of lagged structure at
TR 0.72 s after deconvolution, and properties of the deconvolved series. The check was run
after H2/H3 and is not a pre-analysis safeguard. It changed no feature, exclusion or
registered analysis, and the H2/H3 results of 15.17 stand as recorded.

### 15.15 Limitations stated in advance

- Family structure is unavailable, so CV folds and permutations cannot respect kinship;
  siblings split across training and test can make the permutation null too low.
- The registered power figure (89.5% at N = 864) is for an in-sample F-test. A
  cross-validated ΔR² ≥ 0.02 is a stricter criterion, and the achieved power for it is
  lower.
- The `ec_*` values are ParCorr MCI statistics, i.e. partial correlations, not
  regression β coefficients; the registration's "β" is read that way.
- The minimum-p lag rule can combine different lags and signs across subjects.
- The 36+ band has 6 subjects.
- The registered criterion ΔR² ≥ 0.02 is the binding constraint, not the permutation p-value
  (15.16a): with a simulated true mean ΔR² of 0.0285 the permutation test rejects in 99% of
  datasets but the criterion is met in 76%. By the same simulation the criterion is met in
  about 50% of datasets when the true ΔR² is 0.02 and needs a true ΔR² near 0.035 for 90%.
  These figures come from one synthetic design (one planted Gaussian EC predictor) and are
  approximate.

### 15.16 Freeze procedure

Each analysis script is tested on synthetic data (fold integrity, leakage, permutation
behaviour, λ-edge handling, outlier handling, reproducibility), SHA-256 checksummed, and
committed before its first run on outcomes. Specific synthetic checks: (i) no signal
anywhere, so the registered test rejects at about 5%; (ii) FC predicts the outcome and EC
is independent noise; (iii) FC predicts the outcome and EC is a noisy function of FC with
no added information. In (ii) and (iii) the rejection rates of the registered null and
the Freedman–Lane companion are recorded; (iv) the influence statistic against brute-force
deletion and OLS Cook's D; (v) the share of training rows dropped per fold by the outlier
rule, including with zero-inflated EC, which is also reported in the real runs; (vi) loud
failure on constant outcomes, non-finite inputs, mismatched rows and a non-positive R²
denominator. Checks (i) to (iii) are run on the permutation driver, which has its own
script, calibration run and freeze before any outcome is read. Any rerun is logged in this section with
its reason. Choices in this section are not changed after outcome results are seen.

### 15.16a Calibration results (run 2026-10-26/27; outliers-included procedure; synthetic data)

Run with `calibrate_permutation.py` and `permutation_driver.py` (hashes in Section 12):
200 simulated datasets per scenario (N = 864), 199 permutations per test, 2 CV repeats per
statistic, 8 processes. Rates are shares of datasets at one-tailed 0.05 (SE about 0.015
near 0.05).

| Scenario | Mean ΔR² | Registered null p < .05 | Freedman–Lane p < .05 | ΔR² ≥ 0.02 | Registered p < .05 and ΔR² ≥ 0.02 | H2 p < .05 |
|---|---:|---:|---:|---:|---:|---:|
| null (no FC or EC signal) | −0.0001 | 0.055 | 0.040 | 0.000 | 0.000 | 0.045 |
| fc_only (FC predicts, EC noise) | −0.0066 | 0.035 | 0.045 | 0.000 | 0.000 | 1.000 |
| fc_derived (FC predicts, 3 EC = 0.6·FC + noise) | −0.0063 | 0.035 | 0.055 | 0.000 | 0.000 | 1.000 |
| ec_small (EC predicts, effect 0.20) | 0.0285 | 0.990 | 0.990 | 0.760 | 0.760 | 0.030 |
| ec_true (EC predicts, effect 0.25) | 0.0485 | 1.000 | 1.000 | 0.980 | 0.980 | 0.035 |

Where H3 is false (null, fc_only, fc_derived), both tests reject within sampling error of
0.05, so neither inflated false positives in these designs; the Freedman–Lane companion is
retained under 15.10. Adding six uninformative EC features lowers cross-validated R² by
about 0.006 when FC carries signal. In `ec_small` the permutation tests reject in 99% of
datasets but ΔR² ≥ 0.02 holds in 76%, so the effect-size criterion is the binding
condition. With the across-dataset SD of ΔR² of about 0.012 implied by that rate, the
criterion is met in about 50% of datasets at a true ΔR² of 0.02 and in about 90% at a
true ΔR² near 0.035. The registered 89.5% power applies to an in-sample F-test, not to
this criterion. Not calibrated: the outliers-excluded procedure, 10 repeats (the real
runs), dependence structures other than Gaussian noise and the 0.6 FC–EC link. Each
scenario took 4.4–4.8 h on 8 processes (1.2 h for `ec_true`), about 14× slower per CV
repeat than the 0.06 s single-process timing in `test_analysis_core.py`, consistent with
BLAS threads competing across worker processes; `run_h2_h3.py` pins one BLAS thread per
process.

### 15.17 Confirmatory H2/H3 run (executed 2026-10-27)

`run_h2_h3.py` (SHA-256 in Section 12) ran once on N = 864 and on Split-Half A and B
(432 each), each with outliers included and excluded: 1,000 permutations per null
(registered and Freedman–Lane), 10 CV repeats, 8 processes. Before starting, the script
checked `analysis_core.py`, `permutation_driver.py` and `docs/split_halves.txt` against
`docs/POST_REGISTRATION_CHECKSUMS.txt`. Output: `docs/h2_h3_results.json` (aggregates only; SHA-256 `800b6be759555c248104d0fd1d7ad5dad484de6c368720af0451a855fadb1dc2`).
The run was made once and has not been repeated. R² values are pooled out-of-fold with the
training-fold-mean reference, averaged over repeats; p-values are one-tailed,
(1 + #)/1,001.

| Sample | Outliers | R² M1 | R² M2 | ΔR² | H3 registered p | H3 Freedman–Lane p | H2 r | H2 p |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Full (864) | included | 0.0000 | −0.0013 | −0.0013 | 0.828 | 0.456 | 0.024 | 0.091 |
| Full (864) | excluded | −0.0006 | −0.0022 | −0.0016 | 0.899 | 0.534 | 0.020 | 0.080 |
| Half A (432) | included | −0.0027 | −0.0032 | −0.0005 | 0.563 | 0.351 | −0.001 | 0.173 |
| Half A (432) | excluded | −0.0028 | −0.0033 | −0.0005 | 0.574 | 0.368 | −0.002 | 0.190 |
| Half B (432) | included | 0.0009 | −0.0025 | −0.0033 | 0.888 | 0.469 | 0.044 | 0.073 |
| Half B (432) | excluded | 0.0016 | −0.0026 | −0.0043 | 0.940 | 0.551 | 0.052 | 0.047 |

Outcomes under the rules of 15.9–15.10:
- **H3 is not met.** Observed ΔR² was negative in all six analyses and below the registered
  0.02. On the full sample the registered p-values were 0.828 and 0.899 and the
  Freedman–Lane p-values 0.456 and 0.534, so the statement that EC adds predictive value
  beyond FC is not made. ΔR² is negative in both halves, so the convergence reading of
  15.10 is not met either.
- **The gate of 15.10 is closed.** Under the registered gatekeeping H4 and H5 are not
  confirmed and not interpreted.
- **H2 is not supported at the registered α.** The three-edge FC model had a small positive
  full-sample out-of-sample correlation (r = 0.024 and 0.020) that did not reach one-tailed
  p < 0.05 (p = 0.091 and 0.080), with Model 1 R² at about 0. One of the six H2 p-values
  (Half B, outliers excluded, p = 0.047) is below 0.05; it is a half-sample result without
  confirmatory status.
- A true ΔR² of 0.02 would meet the registered criterion in about half of datasets
  (15.16a), and the features were unreliable (15.18, 15.27), so the result sets no useful limit on the size of the true relation between EC and DCCS.
- λ-edge and outlier-drop shares (fraction of outer folds over repeats; `docs/h2_h3_results.json`).
  Lower-edge share was 0 in every analysis. Upper-edge share of the Model 1 (FC) selected λ
  ranged 0.01–0.13 and of the Model 2 (FC + EC) selected λ 0.16–0.52 (full sample 0.09 and
  0.52 with outliers included, 0.06 and 0.45 with them excluded). The mean share of training
  rows dropped by the outlier rule was 0.055–0.072 across the outliers-excluded analyses.

**Departure from the stated sequence.** 15.14 and 15.16 say the REST1/REST2 test–retest and
the HRF-lag comparison are run and written to the spec before H2/H3. The table-based QC
(15.14a) had been recorded; the test–retest and HRF-lag comparison had not been run when
H2/H3 ran. By 15.14 neither can create an exclusion or change a feature, so the analysis
specification was unaffected, but the check did not serve as a pre-analysis safeguard. It
is run afterwards and described as post hoc relative to this run. Any rerun of H2/H3 is
logged in this section with its reason (15.16).

### 15.18 Fixed-lag reliability diagnostic and the H1 analysis (post hoc relative to the H2/H3 run)

**Purpose of the diagnostic.** The test–retest check of 15.14b found the EC coefficients,
as defined by the min-p lag rule of Section 9, unrelated across sessions (r −0.070 to 0.038).
That check does not say whether the lack of agreement belongs to the lag-selection and
thresholding rule or to the PCMCI/ParCorr values themselves. `qc_fixed_lag_diagnostic.py`
(SHA-256 in Section 12) separates the two by removing the rule.

**Method.** Each subject's stored `network_averaged_SN_FPCN_DMN.npy` (4800 × 3) is split into
REST1 (rows 1–2400) and REST2 (rows 2401–4800). The frozen PCMCI call of `run_pcmci.py`
(τ 1–5, ParCorr analytic, `pc_alpha` None) runs once per session. The raw MCI value, a partial
correlation, is kept at every lag 1–5 for all nine ordered pairs, with no thresholding and no
lag selection. For each of the six cross paths and each lag the script reports Pearson r with a
95% interval, Spearman ρ, ICC(2,1), the Spearman–Brown projection 2r/(1+r) to 4,800 frames, and
sign agreement. It also reports the frozen selected coefficient recomputed from the same
sessions, the autoregressive (diagonal) MCI values at lags 1–3 as a positive control, and
the reciprocal asymmetry and sum at lag 1 and under the frozen rule. The 150-subject subset of
15.14b (seed 20261030) is reported beside all 864. A reproduction check compares the recomputed
Pearson r of the frozen selected coefficient with the six values in 15.14b (±0.0006); the
remainder of the report is not interpreted if it fails. The script checks the SHA-256 of
`run_pcmci.py` against `docs/POST_REGISTRATION_CHECKSUMS.txt`, reads only the `subject` column of
`docs/analysis_table_864_fc.csv`, stops if the output files exist, and stops without writing
output if any subject's series is missing, malformed or contains a non-finite value.

**Status of the analysis.** The diagnostic was devised after the H2/H3 results and the
15.14b result were known. It is exploratory. It changes no feature, exclusion, lag rule or
registered analysis, and the H2/H3 results of 15.17 stand as recorded.

**H1.** `run_h1.py` (SHA-256 in Section 12) carries out the eight tests of 15.11 on the
six `ec_*` columns of the analysis table (the only columns read besides `subject`): two-tailed,
Holm over 8, α = 0.01, the t-test primary unless |skew| > 1, the Wilcoxon test always
reported with the n used (exact zeros dropped). The hub test compares |SN→FPCN| + |SN→DMN|
with |FPCN→SN| + |DMN→SN| in a paired design. FPCN→DMN is counted as supported only if its test
is significant and its mean is negative, and the hub only if its test is significant and
out exceeds in. The script stops if the table does not have 864 unique subjects or has a
missing EC value, and it writes `docs/h1_results.json` once. The group means of the EC
coefficients had been viewed before H1 was run (Section 15 disclosure), so H1 is not blind
at that level. The diagnostic is run before H1; its result is not used to change any H1 rule.
Any rerun of either script is logged in this section with its reason (15.16).

**Diagnostic results (run 2026-10-29, N = 864; `docs/qc_fixed_lag_report.txt`).** The
reproduction check against 15.14b passed on all six paths (recomputed r 0.0259, −0.0340,
−0.0699, 0.0381, 0.0050, 0.0067). Across the six cross paths and five lags (30 estimates)
the REST1–REST2 Pearson r of the raw MCI value ranged from −0.063 to 0.079, the ICC(2,1)
differed from r by at most 0.001, and the Spearman–Brown projection to 4,800 frames reached at
most 0.146. One interval excluded zero (DMN→FPCN lag 3, r = 0.079, 95% CI 0.012 to 0.145);
the frozen selected coefficient of FPCN→SN did the same on the negative side (r = −0.070,
as in 15.14b). Sign agreement ranged from 45% to 55%. Reciprocal asymmetries and sums at lag 1
had r between −0.063 and 0.048, and under the frozen rule between −0.043 and 0.046. The
autoregressive (positive-control) values at lag 1 had r = 0.069 (SN), −0.005 (FPCN) and 0.047
(DMN); their sign was the same in every subject (100% agreement at lag 1, about 90% at lag 2).
The 150-subject subset gave cross-path lag r between −0.173 and 0.144 and selected-coefficient
r between −0.109 and 0.088, with intervals about ±0.16 wide.

Reading: with no lag selection and no thresholding, the session-to-session agreement of the
lagged partial correlations was near zero at every lag and on every cross path, so the
disagreement found in 15.14b is not specific to the min-p lag rule. The autoregressive
values, which carry a sign common to all subjects, also agreed across sessions at 0.07 or
less, so the between-subject differences in these MCI values within a 2,400-frame session were
mostly estimation noise on every path examined, not only on the cross paths. The check does not
identify why. It also does not test whether the group mean of a coefficient agrees across
sessions, which is the quantity H1 tests. The diagnostic changes no feature, exclusion,
lag rule or registered analysis.

**H1 results (run 2026-10-29, once, N = 864; `docs/h1_results.json`).** Two-tailed, Holm over 8,
α = 0.01. The t-test was primary for every quantity (|skew| ≤ 0.40); the Wilcoxon test gave the
same significance decisions.

| Test | Mean | SD | d | Raw p | Holm p | Significant |
|---|---:|---:|---:|---:|---:|:--|
| SN→FPCN | 0.017 | 0.241 | 0.07 | 0.0354 | 0.141 | no |
| SN→DMN | −0.062 | 0.218 | −0.28 | 2.3e-16 | 1.6e-15 | yes |
| FPCN→SN | 0.032 | 0.201 | 0.16 | 3.0e-06 | 1.8e-05 | yes |
| FPCN→DMN (suppression) | 0.013 | 0.223 | 0.06 | 0.0829 | 0.249 | no |
| DMN→SN | −0.076 | 0.208 | −0.36 | 3.4e-25 | 2.8e-24 | yes |
| DMN→FPCN | −0.004 | 0.229 | −0.02 | 0.648 | 0.648 | no |
| Hub (out − in, absolute values) | 0.039 | 0.294 | 0.13 | 1.0e-04 | 5.1e-04 | yes |

Mean |out| was 0.3795 and mean |in| 0.3405. The share of subjects with a non-zero coefficient
was 0.88–0.91 on each path. Under the rules of 15.11: the hub is supported (significant, out
exceeds in); the suppression of DMN by FPCN is not supported (the FPCN→DMN mean was positive and
not significant); of the three registered links only SN→DMN is present. Two paths not registered
as links, FPCN→SN and DMN→SN, were significant.

Reading: the significant means are the two SN–DMN coefficients, both negative, and FPCN→SN,
positive. Two same-sign group means do not establish a direction; no test of asymmetry between
the reciprocal paths belongs to H1. The hub quantity is built from absolute values, which
contain estimation noise (the diagnostic above found the coefficients mostly noise within
sessions), so the size of |out| − |in| also depends on how much noise each path carries. The
H1 tests do not need the between-subject agreement that was absent, because they test the
group mean, and whether those means agree across sessions is examined below.

**Group-mean follow-up.** `qc_group_mean_sessions.py` (SHA-256 in Section 12) reads the local
per-subject file `docs/qc_fixed_lag_report_subjects.csv` written by the diagnostic. For each
cross path, for the frozen selected coefficient and for the raw MCI value at lags 1–5, it
reports the group mean and its one-sample test in REST1 and in REST2, and the paired
REST1 − REST2 difference. It reports the same for the reciprocal asymmetry (A→B minus B→A) and
sum of each pair, and for the H1 hub quantity. No result is corrected for multiplicity and none
changes a registered analysis.

**Group-mean results (run 2026-10-29, N = 864; `docs/qc_group_mean_report.txt`).** All
statements are uncorrected and descriptive.
- *Frozen selected coefficient.* SN→DMN was −0.044 (p 0.0065) in REST1 and −0.027 (p 0.092) in
  REST2; DMN→SN −0.057 (p 3.2e-4) and −0.038 (p 0.014); FPCN→SN 0.019 (p 0.16) and 0.032
  (p 0.019). The three means kept their sign across sessions, and the paired REST1 − REST2
  differences had p ≥ 0.40. The other three paths had |mean| ≤ 0.026 with p ≥ 0.12. These session means differ
  in size from the 4,800-frame means of H1.
- *Raw MCI by lag.* Between SN and DMN the lag-1 mean was negative in both directions and both
  sessions (SN→DMN −0.070 and −0.044; DMN→SN −0.058 and −0.043; p ≤ 0.0036) and the lag-2 mean was
  positive (SN→DMN 0.091 and 0.073; DMN→SN 0.079 and 0.073; p ≤ 4e-9). SN→FPCN at lag 2 was −0.091 and −0.068 (p ≤ 3.7e-8).
  DMN→FPCN at lag 2 was 0.049 and 0.041 and FPCN→DMN at lag 2 0.027 and 0.050. Of the 30 path × lag means, one differed between
  sessions at p < 0.01 (FPCN→SN lag 2: −0.019 in REST1, +0.021 in REST2, paired p 0.0054).
- *Asymmetry.* At lag 1 the reciprocal asymmetry of every pair had |mean| ≤ 0.013 (p ≥ 0.42). One
  asymmetry was significant in both sessions: SN–FPCN at lag 2 (SN→FPCN minus FPCN→SN −0.073 and
  −0.089; p 5.3e-6 and 6.6e-8), which arises from the negative SN→FPCN mean at lag 2. No other
  asymmetry reached p < 0.05 in either session (36 asymmetry tests were run per session set).
- *Hub quantity.* With the selected coefficient it was 0.1015 (p 5.6e-5) in REST1 and 0.1067
  (p 2e-5) in REST2, and with the raw MCI value it was positive at all five lags in both sessions
  (0.029 to 0.104).

Reading: the group means that H1 found significant are not a one-session result. They are
group-level features of these series that recur in both sessions, while individual coefficients
do not recur (15.14b and the diagnostic above). The sign of the SN–DMN coefficients reverses
between lag 1 (negative) and lag 2 (positive), so the frozen min-p rule, which takes whichever
lag has the smallest p in each subject, averages opposite-signed lags and gives smaller means
than either lag alone. The SN–DMN coefficients were negative at lag 1 in both directions with
no asymmetry, a symmetric pattern that does not indicate a direction. The hub quantity was
positive at every lag, including lag 1 where the signed asymmetries were about zero, so it
arises from the size of the coefficients, not from a signed difference between directions. The
coefficients that leave SN had larger between-subject SDs (0.241 and 0.218) than those that
enter it (0.201 and 0.208) in 15.14a; whether that dispersion difference accounts for the hub
was not tested. The data do not identify what produces the group-level lag structure.

*Correction 2026-11-28 (to the reading of the diagnostic above).* The sentence that the between-subject differences were "mostly estimation noise" describes the lack of agreement across
sessions; it does not explain the size of the between-subject spread of the deconvolved coefficients, which was later found to be many times that of the no-deconvolution coefficients and many times the
nominal standard error for independent rows (about 0.02; 15.27, correction of 2026-11-29). The autoregressive positive control, which did not recover across sessions (r <= 0.07), should have prompted a check of the series themselves. That
check is specified in 15.27. The results of this section are unchanged.

### 15.19 No-deconvolution variant (post hoc, exploratory; the without-deconvolution arm of H6(a))

**Why.** 15.14b and 15.18 found the individual EC coefficients unreliable across sessions at every
lag, and found group means with a sign that reverses between lag 1 and lag 2 and that recur in
both sessions. The data do not say whether this structure belongs to the neural signal or to the
HRF deconvolution and network averaging that produced the series. H6(a) in the registration
compares analyses with and without deconvolution; `run_nodeconv_variant.py` (SHA-256 in
Section 12) runs the part of that comparison that bears on these findings. It does not rerun
H2–H5, whose gate is closed (15.17).

**Method.** The four stored parcellated BOLD runs of each subject (`bold/REST{1,2}_{LR,RL}_1200x300.npy`,
the input that rsHRF received) are z-scored per parcel within each run, concatenated in the order
REST1_LR, REST1_RL, REST2_LR, REST2_RL (4,800 × 300), and averaged within each network
(unweighted) with the column indices given by the row order of the frozen mapping CSV. For every
subject the same indices applied to the stored deconvolved matrix must reproduce the stored
`network_averaged_SN_FPCN_DMN.npy` (absolute tolerance 1e-8); the run stops before writing
anything if one subject fails. The frozen PCMCI call is run on REST1 (2,400 frames), on REST2
(2,400 frames) and on all 4,800 frames. The script reports (i) the REST1–REST2 reliability at
each lag with the statistics and the positive control of 15.18, (ii) the group means by session
of 15.18, (iii) the H1 tests of 15.11 on the 4,800-frame selected coefficients, and (iv) the
Pearson correlation across subjects between the no-deconvolution and deconvolved values of the
same session and path. It checks the SHA-256 of `run_pcmci.py`, `qc_fixed_lag_diagnostic.py`,
`qc_group_mean_sessions.py` and `run_h1.py`, stops if the output exists, and reads no outcome,
covariate or FC column. The z-scoring and the unweighted mean are the choices of this script; the
registration does not fix them for the no-deconvolution series. The script is run first on the
150-subject subset flagged `in_subset150` in the diagnostic file (seed 20261030) and then, if
that is run, on all 864 subjects. It changes no registered rule and no result recorded in 15.17.

**Subset results (run 2026-10-29, n = 150, `docs/nodeconv_subset_report.txt`).** The mapping row
order reproduced the stored network series for all 150 subjects. All statements are uncorrected
and descriptive.
- *Reliability.* The REST1–REST2 Pearson r of the raw lag-1 value was 0.259 (SN→FPCN), 0.490
  (SN→DMN), 0.322 (FPCN→SN), 0.282 (FPCN→DMN), 0.427 (DMN→SN) and 0.253 (DMN→FPCN); every
  95% interval excluded zero (n = 150, intervals about ±0.15). The frozen selected coefficient had r = 0.477 (SN→DMN)
  and 0.427 (DMN→SN), and between 0.004 and 0.158 on the other four paths. Lag 2 gave 0.345
  (SN→DMN) and 0.255 (DMN→SN). The autoregressive values at lag 1 had r = 0.452 (SN), 0.519
  (FPCN) and 0.518 (DMN). The reliability of the reciprocal asymmetry at lag 1 was 0.210, 0.152 and
  0.222 for SN–FPCN, FPCN–DMN and SN–DMN, and of the sum 0.346, 0.351 and 0.518.
- *Group means.* The selected coefficients were negative on every path in both sessions and
  stable across sessions: SN→DMN −0.188 and −0.185, DMN→SN −0.213 and −0.208, DMN→FPCN −0.135
  and −0.130, SN→FPCN −0.052 and −0.065, FPCN→DMN −0.042 and −0.037, FPCN→SN −0.005 and −0.009
  (REST1, REST2). The lag-1 means were negative on all six paths. The asymmetry of FPCN–DMN
  (FPCN→DMN minus DMN→FPCN) was +0.092 and +0.093, of SN–FPCN −0.048 and −0.057, and of SN–DMN
  +0.025 and +0.023, each with the same sign in both sessions.
- *H1 on the 4,800-frame selected coefficients.* Significant after Holm (α = 0.01): SN→FPCN −0.062,
  SN→DMN −0.183, FPCN→DMN −0.044, DMN→SN −0.208, DMN→FPCN −0.135 and the hub quantity 0.032
  (mean |out| 0.2653, mean |in| 0.2334); FPCN→SN −0.003 was not. By the rules of 15.11 the
  hub, the three registered links and the FPCN→DMN suppression are supported in this series. The
  share of subjects with a non-zero coefficient was 0.88, 1.00, 0.41, 0.74, 1.00 and 1.00 (SN→FPCN,
  SN→DMN, FPCN→SN, FPCN→DMN, DMN→SN, DMN→FPCN).
- *Agreement with the deconvolved series.* Across the same subjects and sessions, the Pearson r
  between the no-deconvolution and deconvolved values of a path and lag ranged from −0.233 to 0.222,
  and was within ±0.1 for most entries.

Reading: in this subset the lagged coefficients of the no-deconvolution series agreed across
sessions, while those of the deconvolved series did not (15.14b, 15.18), and the two sets of
coefficients were unrelated across subjects. The difference between the series therefore lies in
the deconvolution step, the network averaging of the deconvolved parcels, the scaling of the parcel series (the no-deconvolution series are z-scored per parcel and run, the deconvolved series are not),
or a combination, not in the sessions or the subjects. *Correction 2026-11-28:* the scaling difference was not named when this reading was written; the three factors are not separated by this variant (15.27). Agreement across sessions does not show that the coefficients measure
directed influence: the no-deconvolution coefficients were negative on every path at lag 1 and the
reciprocal sums were far more reliable than the asymmetries, a pattern that a shared
zero-lag relationship between the networks would also produce. The H1 pattern in this series is
reported as exploratory; it does not replace the H1 result of 15.18, and the subset is 150 of 864
subjects. `qc_nodeconv_fc_relation.py` (SHA-256 in Section 12) examines how far the coefficients
and their reliability are accounted for by the zero-lag FC of the same pair and session, using the
per-subject file of this run and the same rebuilt series. It stops if two rebuilt subjects do not
reproduce the CSV values.

**FC relation, subset (run 2026-10-29, n = 150, `docs/nodeconv_subset_fc_relation.txt`).** FC (Fisher-z
zero-lag correlation within the session) had REST1–REST2 reliability 0.471 (SN–FPCN), 0.294 (FPCN–DMN)
and 0.588 (SN–DMN). The correlation of the selected coefficient with the same-session FC of its pair
was 0.81 and 0.73 (SN→DMN), 0.75 and 0.71 (DMN→SN), 0.30–0.60 on the SN–FPCN and FPCN–DMN
paths (REST1, REST2); for the SN–DMN sum it was 0.86 and 0.81, for the SN–FPCN sum 0.48 and 0.56 and for
the FPCN–DMN sum 0.56 and 0.59. The asymmetries correlated with FC between −0.22 and 0.42 (selected
and lag 1). After a linear fit on the same-session FC was removed within each session, the
reliability of SN→DMN fell from 0.477 to 0.224, of DMN→SN from 0.427 to 0.245 and of the SN–DMN sum from
0.517 to 0.271. The reliability of the asymmetries changed from 0.233 to 0.181 (SN–DMN selected), from
0.210 to 0.191 (SN–FPCN lag 1) and from 0.152 to 0.186 (FPCN–DMN lag 1).

**All 864 subjects (run 2026-10-29, `docs/nodeconv_all_report.txt`; no outcome read).**
- *Reliability.* The REST1–REST2 r of the frozen selected coefficient was 0.497 (SN→DMN), 0.370 (DMN→SN),
  0.288 (SN→FPCN), 0.269 (DMN→FPCN), 0.141 (FPCN→DMN) and 0.085 (FPCN→SN); the raw lag-1 values gave
  0.326 to 0.506 on all six paths, with every interval excluding zero. The autoregressive values at lag 1
  had r = 0.536 (SN), 0.540 (FPCN) and 0.597 (DMN). The reliability of the lag-1 asymmetry was 0.345
  (SN–FPCN), 0.243 (FPCN–DMN) and 0.179 (SN–DMN), and of the lag-1 sum 0.456, 0.443 and 0.535.
- *Group means* (selected coefficient, REST1 and REST2): SN→FPCN −0.064 and −0.071; SN→DMN −0.195 and
  −0.186; FPCN→SN −0.004 and −0.007; FPCN→DMN −0.037 and −0.035; DMN→SN −0.214 and −0.203; DMN→FPCN −0.129
  and −0.125. The session means shared their sign on every path; the REST1 − REST2 difference was
  −0.0084 for SN→DMN (paired p 4.8e-5) and −0.0115 for DMN→SN (p 1.5e-8). The asymmetries
  (A→B minus B→A) were −0.060 and −0.065 (SN–FPCN), +0.092 and +0.089 (FPCN–DMN), +0.020 and +0.017 (SN–DMN).
  The hub quantity was 0.038 and 0.045 with the selected coefficient and positive at all five lags in both sessions.
- *H1 tests on the 4,800-frame selected coefficients (exploratory; not the H1 result of 15.18).* All
  eight tests were significant after Holm (α = 0.01): SN→FPCN −0.072, SN→DMN −0.188 (Wilcoxon primary,
  skew 1.35), FPCN→SN −0.006 (p 6e-6), FPCN→DMN −0.044 (n = 598 non-zero), DMN→SN −0.207, DMN→FPCN −0.130
  (Wilcoxon primary, skew 1.44), the hub 0.042 (mean |out| 0.2747, |in| 0.2326) and the FPCN→DMN suppression test
  (mean −0.044, supported by the rule of 15.11). The share of subjects with a non-zero coefficient was 0.906, 0.995, 0.419, 0.692,
  1.000 and 0.995 (SN→FPCN, SN→DMN, FPCN→SN, FPCN→DMN, DMN→SN, DMN→FPCN).
- *Agreement with the deconvolved series.* Across the 864 subjects, the correlation between the
  no-deconvolution and deconvolved values of a path, lag and session had an absolute value of 0.085 or less in every entry.

Reading: in all 864 subjects the lagged coefficients of the no-deconvolution series were reliable across sessions and the
deconvolved coefficients of the same subjects were unrelated to them, so the deconvolution step, the averaging of
deconvolved parcels, or the difference in scaling between the two series (see the correction under 15.19, Section 15.27) removed the between-subject differences that the raw series carry. The reliable part of the
SN–DMN coefficients is largely a re-expression of the zero-lag FC of the pair (r 0.7–0.86 with FC); the FC fitted out
here was itself measured with error (reliability 0.59 at 2,400 frames), so the remaining residual reliability is an upper
bound on what lies beyond FC. The asymmetries were weakly related to FC and kept a reliability of 0.15–0.20 after FC was
removed. A stable asymmetry between two regions' BOLD signals can also arise from differences in the latency of their
haemodynamic responses, which the deconvolution is meant to remove; these data do not separate that source from
neural influence. Every path was negative at lag 1 and the reciprocal sums were more reliable than the asymmetries. The H1
pattern in this series, which includes the hub and the FPCN→DMN suppression, is reported as exploratory and does not
replace the H1 result of 15.18 or the H2/H3 results of 15.17.

### 15.20 H6(a): the H3 test without HRF deconvolution (specified 2026-10-29, before any outcome was related to a no-deconvolution feature)

**Basis.** The registration lists H6(a), with versus without HRF deconvolution, as a robustness
comparison for the H3–H5 pattern, and makes H3 the gatekeeper for H4 and H5 (15.10). 15.17 recorded
that H3 was not met and the gate is closed on the primary (deconvolved) features. 15.19 found that the
deconvolved coefficients had no reliable between-subject differences while the no-deconvolution
coefficients did. This section specifies the no-deconvolution H3 test. It is a sensitivity comparison and
cannot change the primary result or the gate.

**Scope.** Only the H3 test is run, on the full sample. H2, H4, H5 and the split halves are not run under
the no-deconvolution condition, and no no-deconvolution estimate is presented as confirmatory for any of them.

**Features.** FC: the three Fisher-z edges (SN–FPCN, FPCN–DMN, SN–DMN) of the no-deconvolution network
series over the 4,800 concatenated frames, made by `make_nodeconv_fc.py` (SHA-256 in Section 12). The
script first requires its FC function to reproduce the `fc_*` columns of the analysis table from the
stored deconvolved series. EC: the six frozen min-p selected coefficients of the 4,800-frame
no-deconvolution series (`ec_*` columns of `docs/nodeconv_all_report_subjects.csv`, written by
`run_nodeconv_variant.py`). The series are built as in 15.19. Both feature files are hashed and the hashes
are recorded in `docs/POST_REGISTRATION_CHECKSUMS.txt` before `run_h6a_h3.py` is run; the script aborts if
either differs. The feature files are local only (`*.csv`). Model 1 uses the three FC edges; Model 2 uses
the three FC edges and the six EC coefficients.

**Procedure.** Sample N = 864; outcome DCCS; covariates, residualisation, nested ridge cross-validation,
λ grid, seeds, 10 CV repeats, 1,000 permutations of the registered null and of the Freedman–Lane
companion, outliers included and excluded: as in 15.3–15.10, using the frozen `analysis_core.py` and
`permutation_driver.py`, whose hashes the script checks. The script reads `subject`, `sex`, `age_band`,
`mean_fd_all`, `pmat24` and `dccs` from the analysis table and no other column. It stops if the output file
exists. The run is made once; any rerun is logged in this section with its reason.

**Decision and reporting rules.** The no-deconvolution H3 passes if, in both the outliers-included and
outliers-excluded runs, the registered one-tailed p-value is below 0.05 and ΔR² is at least 0.02 (the rule
of the primary gate). The Freedman–Lane p-value is reported as the companion; a statement that EC adds
predictive value beyond FC would require it below 0.05 in both runs, as in 15.10.
- If the no-deconvolution H3 is not met, the report states that the predicted improvement did not
  emerge under either processing condition.
- If it is met, the report states that the H3 result depends on the deconvolution choice, and does not
  describe this as confirming or rescuing the primary H3, which remains not met.
- The gate of 15.10 stays closed whatever the result. H4 and H5 stay uninterpreted. Any estimate
  obtained under the no-deconvolution condition is labelled as a sensitivity result.
- The Model 1 R² of this run is reported but is not an H2 test and is not compared with the H2 result of 15.17 as one.

**Limits stated in advance.** 15.19 found the no-deconvolution coefficients strongly related to the FC of
the same pair (r up to 0.86 for the SN–DMN sum), so Model 2 adds features that overlap Model 1; ridge regression
handles the collinearity but the added ΔR² can be small. The calibration of 15.16a applies unchanged: a true ΔR² of 0.02
would meet the criterion in about half of datasets, so a result that does not meet it sets no useful limit on the size of the
true effect. The no-deconvolution features were examined at group level and in reliability and FC analyses before
this section was written (15.19); no outcome column was read in those analyses.

**Result (run 2026-10-30, once, N = 864; `docs/h6a_h3_results.json`).** 1,000 permutations per null,
10 CV repeats. R² values are pooled out-of-fold, averaged over repeats; p-values are one-tailed, (1 + #)/1,001.

| Outliers | R² Model 1 (FC) | R² Model 2 (FC + EC) | ΔR² | H3 registered p | H3 Freedman–Lane p |
|---|---:|---:|---:|---:|---:|
| included | 0.0016 | 0.0001 | −0.0015 | 0.815 | 0.570 |
| excluded | 0.0018 | −0.0005 | −0.0023 | 0.947 | 0.691 |

The H3 criterion (p < 0.05 and ΔR² ≥ 0.02 in both variants) is not met: ΔR² was negative in both and
far below 0.02. The Freedman–Lane p-values were 0.570 and 0.691, so the statement that EC adds
predictive value beyond FC is not made. The predicted improvement did not emerge under either processing
condition (deconvolved, 15.17; no deconvolution, this run). Model 1 R² of the no-deconvolution FC edges was
about 0.002 in both variants; it is reported for completeness and is not an H2 test (15.20). The gate of 15.10 stays
closed and H4 and H5 stay uninterpreted. The calibration of 15.16a applies: a true ΔR² of 0.02 would meet the
criterion in about half of datasets, so the result sets no useful limit on the size of the true effect.

Reading: the no-deconvolution EC coefficients agreed across sessions (15.19) but did not predict DCCS
beyond the three FC edges. Reliability of a feature across sessions was therefore not sufficient for it to add
prediction of this outcome, and 15.19 found the reliable part of the coefficients to overlap the FC edges.


### 15.21 H6(b), H6(c), H6(d) (specified 2026-10-30, before any outcome was related to a session-level or parcel-level feature)

**Basis.** The registration lists, under H6, (b) 3-node network-level time series versus all 145 deconvolved
parcel time series (SN 39, FPCN 48, DMN 58), with 10-fold CV x 1,000 shuffles at parcel level and CPM
thresholding at p < 0.01 applying only there; (c) REST1-only versus REST2-only versus the concatenated 4-run
series; (d) Split-Half A versus Split-Half B. H3 is the gatekeeper (15.10) and its gate is closed on the primary
analysis (15.17). All three items are run and reported as sensitivity checks. None can reopen the gate, change the
primary H3 result, or make H4 or H5 interpretable. No correction for multiplicity is applied across them.

**H6(d).** No new run. `run_h2_h3.py` ran Split-Half A and B, each with outliers included and excluded (15.17). The
H6(d) comparison is the half-sample rows of the 15.17 table, quoted without change in the manuscript.

**H6(c): scope and features.** The H3 test only, on N = 864, separately for REST1 and REST2. Per session: Model 1 =
the three Fisher-z FC edges of that session's 2,400 frames of the stored deconvolved network series (REST1 = rows
1-2400, REST2 = rows 2401-4800), made by `make_h6_features.py`, which first requires its FC function to reproduce
the `fc_*` columns of the analysis table on the full 4,800 frames (atol 1e-9). Model 2 = those edges + the six frozen
min-p selected EC coefficients of that session (`sel_*__s1` / `__s2` of `docs/qc_fixed_lag_report_subjects.csv`,
written by `qc_fixed_lag_diagnostic.py`, 15.18). Outcome DCCS; covariates sex, age_band, pmat24 and the same
session's mean FD (`mean_fd_REST1` or `mean_fd_REST2`, as 15.2 states); nested ridge CV, 1,000 permutations of the
registered null and of the Freedman-Lane companion, 10 CV repeats, outliers included and excluded, all through the
frozen `analysis_core.py` and `permutation_driver.py`. The concatenated 4-run result is the primary analysis and is
not rerun. Both feature files are hashed and recorded in `docs/POST_REGISTRATION_CHECKSUMS.txt` before
`run_h6c_h3.py` is run; the script aborts if either differs. The output file is single-use.
*Decision and reporting.* Per session, the H3 criterion is met if both outlier variants have registered p < 0.05
and delta R2 >= 0.02 (the rule of 15.10). The result is reported as a comparison of the three data conditions. A
session in which the criterion is met is described as "the result depends on the data window"; it is not described
as rescuing the primary H3. If neither session meets it, the statement is that the predicted improvement did not
emerge in either session. 15.18 found session-level EC coefficients to have about zero test-retest reliability, so
a null result is expected, and the reliability finding is cited with it.

**H6(b): scope and procedure.** The parcel-level FC arm only. The registration describes the parcel-level analysis
as CPM with p < 0.01 thresholding inside the training fold, and gives no parcel-level EC procedure. A 145-node
PCMCI (145 x 144 = 20,880 directed pairs per lag, 104,400 directed pair-lag coefficients per subject at lags 1 to 5, 864 subjects) was judged infeasible and was not run; the
parcel-level EC increment (the H3 analogue) is therefore not tested, which limits H6(b) to a comparison with the
H2-type FC result (15.17). Features: the 10,440 Fisher-z edges of the 145 deconvolved parcel series over the 4,800
frames, parcels ordered SN, FPCN, DMN and by mapping order within each network (`make_h6_features.py`, which first
requires the unweighted mean of the 145 selected columns to reproduce the stored network series, atol 1e-8). The
matrix is written outside the repository (`E:\HCP\h6b\parcel_fc_864.npy`) and is not committed or shared. The
CPM implementation (`run_h6b_cpm.py`) is the following choices, fixed here because the registration leaves them
open: edge selection by Pearson correlation with the in-fold covariate-residualised, standardised outcome on
training rows, two-tailed p < 0.01; positive-set and negative-set edge sums as two features; OLS on training rows
with an unpenalised intercept (an empty set gives a zero column; if both are empty the prediction is the training
mean). Statistic: pooled out-of-fold Pearson r (and pooled R2, `analysis_core.pooled_r2`), averaged over 10 CV
repeats with the fold assignment of `analysis_core.make_outer_folds`. Null: the raw outcome permuted across subjects
(`permutation_driver.perm_indices`, 1,000 permutations), the whole procedure rerun on each; p = (1 + #{null >= observed})
/ 1,001, one-tailed on r. Criterion: positive r with p < 0.05 (the H2 criterion applied to the parcel-level model).
Outliers: included only; the registered +-3 SD and Cook's D screens are defined on the few model features and do not
carry over to 10,440 edges, so the outlier-excluded variant is not run at parcel level. The CPM benchmark of Qu
et al. (2025) is the separate whole-connectome check and is not tested here. The session csv and the npy are hashed
and recorded before `run_h6b_cpm.py` is run; the script aborts if either differs. The output file is single-use.
*Reporting.* Compared with the H2 result on the three network edges (15.17). A parcel-level r that is positive and
significant while the network-level r is not is reported as "parcel-level FC carries signal that the three-edge
model does not", with no claim about EC.

**Testing.** `test_h6bc.py` uses synthetic subjects only: feature construction reproduces the table's FC and the
stored network series and stops on a mismatch; the session split uses the right rows; a planted effect in one
session is found in that session only; the CPM selection uses training rows only and recovers planted positive and
negative edges; changed feature files and existing output files stop the runs.

**H6(c) result (run 2026-10-31, once, N = 864; `docs/h6c_h3_results.json`).** 1,000 permutations per null, 10 CV
repeats; R2 values are pooled out-of-fold, averaged over repeats; p-values are one-tailed, (1 + #) / 1,001.

| Session | Outliers | R2 Model 1 (FC) | R2 Model 2 (FC + EC) | delta R2 | H3 registered p | H3 Freedman-Lane p |
|---|---|---:|---:|---:|---:|---:|
| REST1 | included | 0.0001 | -0.0011 | -0.0011 | 0.818 | 0.398 |
| REST1 | excluded | -0.0001 | -0.0022 | -0.0021 | 0.962 | 0.567 |
| REST2 | included | -0.0017 | -0.0008 | 0.0009 | 0.154 | 0.152 |
| REST2 | excluded | -0.0022 | -0.0019 | 0.0002 | 0.320 | 0.269 |

The H3 criterion (p < 0.05 and delta R2 >= 0.02 in both outlier variants) is not met in either session; the largest
delta R2 is 0.0009. The predicted improvement did not emerge in REST1-only, in REST2-only, or in the concatenated
4-run series (15.17); the primary H3 result and the closed gate are unchanged, and H4 and H5 stay uninterpreted.
Model 1 R2 is at or below zero in all four conditions, so delta R2 has almost no room to be positive; the 15.16a
calibration applies and the result sets no useful limit on the size of the true effect. This agrees with 15.18, which found
session-level EC coefficients to have about zero test-retest reliability.

*By-product.* The script's statistic function also returns the out-of-sample Pearson r of Model 1 and its permutation
p, which were printed and stored although H2 was not specified as a test for this run: REST1 r = 0.027 (p = 0.075,
outliers included) and 0.039 (p = 0.034, outliers excluded); REST2 r = -0.021 (p = 0.273) and -0.017 (p = 0.299).
These are reported for completeness. They are not a registered H6(c) test, carry no correction for the number of
conditions examined, and the one value below 0.05 is a small correlation (0.039) with R2 at zero; no claim is based
on it.

**H6(b) result (run 2026-10-31, once, N = 864; `docs/h6b_cpm_results.json`).** Parcel-level CPM on 10,440 edges of the
145 triple-network parcels, outliers included, 1,000 permutations, 10 CV repeats, p < 0.01 edge selection inside each
training fold.

| Model | Pooled out-of-fold r | Permutation p (one-tailed) | Pooled R2 |
|---|---:|---:|---:|
| Parcel-level CPM, 145 parcels (this run) | 0.039 | 0.226 | -0.192 |
| Network-level, 3 edges (H2, 15.17, full sample, outliers included) | 0.024 | 0.091 | 0.000 (Model 1) |

The null distribution of r had mean -0.0003, SD 0.052 and 95th percentile 0.083; the observed r of 0.039 lies inside
it. The H2-type criterion (positive r with p < 0.05) is not met at parcel level. On average 52 edges entered the
positive set and 77 the negative set per training fold, against about 104 expected from the p < 0.01 threshold alone
(1% of 10,440), so the selected edges are not more numerous than chance selection implies. The negative pooled R2
shows that the CPM predictions were less accurate than the training-fold mean, in line with a prediction made of
selected noise edges. Parcel-level FC did not predict DCCS better than the three network-level edges, and neither
reached the registered threshold. The EC increment at parcel level was not run (15.21), so H6(b) does not bear on EC.
The edge counts above are the means over folds and repeats as stored; they are descriptive, not a test.

**Summary of the H6 comparisons run (15.17, 15.20, 15.21).** H3 was not met in the concatenated 4-run series
(deconvolved), the no-deconvolution series, REST1-only, REST2-only, and both split halves, with outliers included and
excluded where run. H2 was not met at the registered alpha at network level on the full sample and at parcel level.
The only nominal p < 0.05 values in the H6 outputs are uncorrected H2-type correlations at or below 0.052 (Half B,
outliers excluded, 15.17; REST1-only, outliers excluded, by-product above), none with a positive R2. The gate of
15.10 stays closed; H4 and H5 stay uninterpreted. Not run: the deconvolution-algorithm comparison (Wiener versus
Fourier), the sex-stratified analyses, the H6(e) structural-flag sensitivity re-run, the motion-covariate variants
and the whole-connectome CPM replication check, all listed in the registration.


### 15.22 H6(e), motion-adjustment variant and sex-stratified H3 (specified 2026-10-31, before any outcome was related to these samples)

**Basis.** The registration lists, under Reliability and Robustness Testing, H6(e) (H3-H5 re-run without subjects carrying
HCP QC_Issue code A and/or B, N = 820), motion (mean FD) as an additional covariate beyond the standard adjustment set,
and sex-stratified sub-analyses (female N about 460, male N about 390). H3 is the gatekeeper (15.10) and its gate is
closed on the primary analysis (15.17); these analyses are sensitivity checks of H3, reported without a gate and without
multiplicity correction. H4 and H5 are not run (15.10). They cannot change the primary result.

**Common procedure.** Primary (deconvolved, 4-run) features: the three `fc_*` and six `ec_*` columns of the analysis table.
Outcome DCCS; the registered covariates unless stated; in-fold residualisation, nested ridge CV, 1,000 permutations of the
registered null and of the Freedman-Lane companion, 10 CV repeats, outliers included and excluded, all through the frozen
`analysis_core.py` and `permutation_driver.py` (hashes checked before reading an outcome). `run_h6_variants.py` runs one variant
per call and writes one single-use file per variant. The decision rule is that of 15.10: both outlier versions with registered
p < 0.05 and delta R2 >= 0.02.

**Variants.** `h6e`: the 864 subjects without `structural_qc_flag`; the script stops unless exactly 44 are flagged, giving N = 820.
`motion_drop`: all 864 with `mean_fd_all` removed from the outcome adjustment set (the second motion run of 15.2), implemented
by passing a zero column to `build_covariates`, whose pseudo-inverse residualisation assigns it a zero coefficient (15.1).
`sex_F`, `sex_M`: one sex each; the constant sex column is handled in the same way, a stratum under 300 subjects stops the
script, and the stratum sizes are stored. Age band 36+ (6 subjects overall) can be empty within a fold or stratum; it receives
a zero coefficient (15.7). The first motion variant of 15.2 (features residualised on `mean_fd_all` and its square within
training folds) changes the model code and is specified separately.

**Reading rules.** A variant meeting the H3 criterion is described as "the result depends on this sample or adjustment choice",
not as rescuing the primary H3. A variant not meeting it is described as agreeing with the primary result. A true delta R2 of
0.02 meets the criterion in about half of datasets at N = 864 (15.16a) and in fewer at the smaller sample sizes here, so a null
result in the sex strata and in the N = 820 sample sets no useful limit on the size of the true effect. The H2-type r and p returned by the script
are stored as a by-product and carry no claim.

**Testing.** `test_h6_variants.py` uses synthetic subjects: sample selection and its count checks, flag parsing, the zero-column
equivalence to dropping the covariate, a planted effect detected, and single-use and hash guards.

**Results (run 2026-10-31, each variant once; `docs/h6x_<variant>_results.json`).** 1,000 permutations per null, 10 CV repeats;
R2 values are pooled out-of-fold, averaged over repeats; p-values are one-tailed, (1 + #) / 1,001.

| Variant | N | Outliers | R2 Model 1 (FC) | R2 Model 2 (FC + EC) | delta R2 | H3 registered p | H3 Freedman-Lane p |
|---|---:|---|---:|---:|---:|---:|---:|
| H6(e), flagged subjects removed | 820 | included | -0.0017 | -0.0015 | 0.0002 | 0.375 | 0.241 |
| H6(e), flagged subjects removed | 820 | excluded | -0.0024 | -0.0026 | -0.0002 | 0.556 | 0.324 |
| Mean FD removed from adjustment | 864 | included | 0.0033 | -0.0013 | -0.0047 | 0.987 | 0.697 |
| Mean FD removed from adjustment | 864 | excluded | 0.0026 | -0.0018 | -0.0044 | 0.989 | 0.669 |
| Female only | 463 | included | -0.0008 | 0.0000 | 0.0008 | 0.282 | 0.292 |
| Female only | 463 | excluded | -0.0012 | -0.0001 | 0.0011 | 0.208 | 0.216 |
| Male only | 401 | included | 0.0061 | 0.0007 | -0.0054 | 0.956 | 0.484 |
| Male only | 401 | excluded | -0.0016 | -0.0043 | -0.0027 | 0.859 | 0.402 |

The H3 criterion (p < 0.05 and delta R2 >= 0.02 in both outlier variants) is not met in any of the four variants; the largest
delta R2 is 0.0011. Each variant agrees with the primary result (15.17). The gate of 15.10 stays closed and H4 and H5 stay
uninterpreted. The 15.16a calibration applies, and with N = 401 to 463 per stratum the power to detect a delta R2 of 0.02 is
lower than at N = 864, so the strata set no useful limit on the size of the true effect.

*By-product.* The H2-type Model 1 correlation and its permutation p, stored by the script although H2 was not a test of these
runs: H6(e) r = 0.004 (p = 0.149) and -0.005 (p = 0.201); mean FD removed r = 0.059 (p = 0.020) and 0.054 (p = 0.026); female
r = -0.096 (p = 0.888) and -0.045 (p = 0.719); male r = 0.079 (p = 0.026) and 0.039 (p = 0.063). These carry no claim and no
multiplicity correction. The primary H2 test was not supported at the registered alpha (r = 0.024, p = 0.091 on the full sample,
15.17). The pattern across 15.17, 15.21 and this section is a Model 1 correlation between about 0.02 and 0.08 in the samples
and conditions where it is positive, with pooled R2 at or below 0.006. When mean FD is removed from the outcome adjustment the
Model 1 r rises from 0.024 to 0.059 on the same 864 subjects; that is consistent with part of the FC-DCCS association in this
sample running through motion, a reading not tested here.

**Update to the list of unrun items at the end of 15.21.** H6(e), the second motion variant (mean FD removed from adjustment)
and the sex-stratified analyses were run in this section. Not run at the time of writing: the first motion variant (features
residualised on mean FD and its square in training folds), the whole-connectome CPM replication check, and the
deconvolution-algorithm comparison (Wiener versus Fourier).


### 15.23 Whole-connectome CPM replication check (specified 2026-10-31, before any outcome was related to a whole-connectome feature)

**Basis.** The registration lists a whole-connectome CPM replication (Qu et al. 2025 method, full parcel-level thresholded edges)
targeting r of about 0.14 to 0.15 for DCCS from resting state (their Table 2), with a different atlas (7-network versus the 17-network
atlas here), as a validity check outside the primary delta R2 chain. It asks whether this pipeline, sample and outcome can recover a
prediction of the size the literature reports. Its result changes no registered test and does not reopen the gate of 15.10.

**Features.** The Fisher-z Pearson correlation of all 300 Schaefer parcels over the 4,800 concatenated frames, upper triangle
(44,850 edges), mapping-file parcel order, built by `make_wholebrain_fc.py` in two arms: `deconv` (the stored deconvolved parcel
series, the pipeline's own series) and `nodeconv` (the stored raw parcellated BOLD, z-scored per run and parcel, runs concatenated;
the series of 15.19 and 15.20, which is closer to the data Qu et al. used). The registration does not say which series the check
uses; the `deconv` arm follows the registered pipeline and the `nodeconv` arm is added so that the result can separate "the
pipeline cannot recover a known association" from "the deconvolution step removes it". The builder first requires the network FC
edges of each arm to reproduce the analysis table (`deconv`) and `docs/nodeconv_fc_864.csv` (`nodeconv`) at atol 1e-9, and the
mapping to reproduce the stored network series at atol 1e-8. Each matrix is stored as float32 outside the repository and is hashed
and recorded in `docs/POST_REGISTRATION_CHECKSUMS.txt` before `run_cpm_whole.py` is run.

**Procedure.** `run_cpm_whole.py` imports the CPM of `run_h6b_cpm.py` unchanged (15.21): in each training fold, edges with two-tailed
p < 0.01 against the in-fold covariate-residualised outcome, positive-set and negative-set edge sums, OLS on training rows, pooled
out-of-fold r, 10-fold CV, 10 CV repeats, and the registered permutation null (1,000 permutations of the raw outcome,
`permutation_driver.perm_indices`), p = (1 + #{null >= observed}) / 1,001, one-tailed on r. Outcome DCCS, N = 864, covariates as
the primary (sex, age band, mean FD, PMAT24). Outliers included only (15.21). One arm per call; each output file is single-use.
**Reporting.** Observed r, permutation p, the null mean, SD and 95th percentile, the difference from 0.145, and an approximate 95%
interval of r (Fisher z with n = 864; it ignores the dependence between CV folds and is therefore narrower than the true interval).
"Association present" means r > 0 with p < 0.05; "benchmark-sized" means the approximate interval contains 0.145.

**Reading rules, fixed before the runs.** (i) Both arms show an association: the pipeline recovers an association of this kind in
this sample, and the primary nulls (15.17, 15.20 to 15.22) are not attributable to an inability to detect FC-based prediction of DCCS.
(ii) The `nodeconv` arm shows an association and the `deconv` arm does not: the deconvolved series (or the averaging of deconvolved
parcels, 15.19) removes between-subject information relevant to DCCS, and the primary null for FC and EC is conditional on that
step. (iii) Neither arm shows an association: the benchmark is not reproduced in this sample with this atlas, outcome adjustment
and CPM implementation, and the primary nulls are interpreted with that limit stated; the CPM details in 15.21 (selection,
summary features, covariate residualisation) differ from any single published implementation, and a difference of that kind is
named in the discussion as one possible reason. (iv) The `deconv` arm shows an association and the `nodeconv` arm does not: reported
as observed, without a mechanism claimed. Memory: each worker holds the matrix (about 155 MB as float32) and training-fold copies;
`run_cpm_whole.py` is run with 4 processes.

**Testing.** `test_cpm_whole.py` uses synthetic subjects: both arms are built from the stored series with the reproduction checks,
a changed H6(a) value or an existing output stops the builder before anything is written, a planted association is recovered
with the interval and difference from 0.145 computed, and changed matrices, repeated arms and unknown arms stop the run.

**Results (each arm run once, N = 864; `docs/cpm_whole_<arm>_results.json`).** 44,850 edges, p < 0.01 edge selection in each training
fold, 10 CV repeats, 1,000 permutations, outliers included, one-tailed permutation p = (1 + #) / 1,001. The approximate interval
ignores the dependence between CV folds.

| Arm | Pooled out-of-fold r | Approx. 95% interval | Permutation p | Null mean / SD / 95th pct of r | Pooled R2 | Mean edges selected (positive / negative) |
|---|---:|---|---:|---|---:|---:|
| `deconv` (deconvolved parcel series) | 0.030 | -0.037 to 0.097 | 0.300 | 0.002 / 0.052 / 0.086 | -0.159 | 182 / 364 |
| `nodeconv` (z-scored raw parcellated BOLD) | 0.108 | 0.042 to 0.174 | 0.008 | 0.002 / 0.047 / 0.078 | -0.029 | 261 / 2,041 |

*Reading under the rules fixed above: case (ii).* The `nodeconv` arm shows an association (r > 0, p = 0.008) and the `deconv` arm does not
(p = 0.300). The `nodeconv` interval (0.042 to 0.174) contains the benchmark of 0.145; the observed r is 0.037 below it. The `deconv`
r of 0.030 lies inside its null distribution. A 1% threshold applied to 44,850 edges selects about 448 edges by chance alone; the
`deconv` arm selected about 546 on average, close to that figure, and the `nodeconv` arm about 2,302, five times more, in line with the
association found. These counts are descriptive and are not a test. Reading (ii) of 15.23 is that the deconvolved series differ from the no-deconvolution series in a way that removes between-subject information relevant to DCCS, so the primary null for FC and EC
(15.17) is conditional on how those series were built. *Correction 2026-11-28:* the two arms differ in the deconvolution and in scaling (the `nodeconv` series are z-scored per parcel and run before the runs are concatenated,
the `deconv` series are not, which changes the weight each run carries in a concatenated correlation). The comparison does not isolate deconvolution. 15.27 shows, for the network-level EC features, that scaling does not account for the difference; it did not test the parcel-level whole-connectome analysis, and a scaled deconvolved arm of that analysis was not run. The pipeline can recover a whole-connectome association of benchmark size in this sample from
the series without deconvolution, which excludes "this sample, outcome and CPM code cannot detect FC prediction of DCCS" as the
explanation of the primary nulls. Limits: two arms were run without a correction for two tests, the nodeconv p of 0.008 would remain
below 0.05 after a Bonferroni factor of 2; pooled R2 is negative in both arms, so the CPM predictions are correlated with the outcome
but not calibrated to its scale; the no-deconvolution features are not residualised for motion (15.2 adjusts the outcome only) and
mean FC is higher in that arm (0.082 against 0.029), so a contribution of motion or global-signal variance to the association is not
excluded here. The H6(a) result (15.20) is not contradicted: the three network-level edges without deconvolution carried almost no
prediction (Model 1 R2 about 0.002) while the 44,850-edge connectome did, so the loss lies in the three-network summary as well as, or
instead of, the deconvolution step. This check does not reopen the gate, change any registered result, or test EC.

**Update to the list of unrun items.** Not run at the time of writing: the first motion variant (features residualised on mean FD
and its square in training folds) and the deconvolution-algorithm comparison (Wiener versus Fourier). Analyses outside the
registration that this result suggests (for example CPM on the 145 triple-network parcels without deconvolution) are exploratory
and, if run, are labelled so and kept apart from the confirmatory results.


### 15.24 FD-residualised features: H3 and the whole-connectome CPM (specified 2026-11-06, before any outcome was related to a residualised feature)

**Basis.** 15.2 records the registered motion item as two runs: features residualised on `mean_fd_all` and its square with coefficients
fitted on training folds only, and a run without `mean_fd_all` in the outcome adjustment (the latter was run in 15.22). This section
specifies the first. Its outcome adjustment is the primary one (sex, age band, `mean_fd_all`, `pmat24`, in-fold). Mean FD correlates
with the FC features (15.14), and the whole-connectome CPM of 15.23 found an association in the no-deconvolution arm whose features are
not motion-adjusted and whose mean FC is higher than the deconvolved arm's; a contribution of motion to that association was left
open there. The same residualisation is therefore applied to that CPM. No result of either analysis reopens the gate of 15.10 or
changes a registered result.

**Procedure.** In every outer fold, each feature column is regressed on [1, `mean_fd_all`, `mean_fd_all`^2] by OLS (pseudo-inverse) on the
outer training rows; the residuals replace the feature in training and test rows, the test rows being transformed with the training
coefficients. Mode `h3`: the nine primary (deconvolved) features, Model 1 on the three FC residuals, Model 2 on all nine, nested ridge CV
with the tuning routines of the frozen `analysis_core.py` (`run_cv_fdres` is a copy of `run_cv` with this step added and reproduces
`run_cv` exactly when the step is switched off; the test file checks this), 1,000 permutations of the registered null and of the
Freedman-Lane companion, 10 CV repeats, outliers included and excluded (the outlier rule acts on the residualised features). Mode
`cpm_nodeconv`: the CPM of `run_h6b_cpm.py` unchanged, on the 44,850 no-deconvolution edges of `wholebrain_fc_nodeconv.npy`, each edge
residualised as above in every training fold, 1,000 permutations of the registered null, 10 repeats, outliers included, the report of
15.23. Choices made here, none of which touches the test rows: (i) the inner-fold lambda tuning sees features residualised on all
outer-training rows and the residualisation is not refitted inside each inner fold, unlike the outcome adjustment (15.1); (ii) the
Freedman-Lane companion regresses the outcome on the unresidualised FC edges; (iii) the outlier screen and Cook's distance use the
residualised features. The script checks the hashes of `analysis_core.py`, `permutation_driver.py`, `run_h6b_cpm.py`, `run_h6a_h3.py`
and, for the CPM mode, the matrix. One mode per call; each output is single-use.

**Reading rules, fixed before the runs.** H3 (reported only, no gate): the criterion of 15.10 (p < 0.05 and delta R2 >= 0.02, both
outlier versions); a null result is described as agreeing with the primary result. CPM: (a) r > 0 with permutation p < 0.05 after
residualisation: the association of 15.23 is not explained by mean FD (linear or quadratic) in this sample; (b) otherwise: the association
depends on variance related to mean FD, which is consistent with a contribution of motion and is reported as observed, with the
change in r from 0.108 stated. Under (a) the observed r is compared with the unresidualised value without a test of the difference.
Limits stated in advance: only between-subject mean FD is modelled, not frame-wise motion, global signal or other physiological
confounds; a surviving association is not a claim of neural origin; the CPM selection, summary features and calibration remain as in
15.21 and 15.23.

**Testing.** `test_motion_fdres.py` uses synthetic subjects: `run_cv_fdres` equals `analysis_core.run_cv` exactly with the step off
(outliers included and excluded) and differs with it on; training residuals are orthogonal to the design and test rows never enter the
fit; a CPM association carried by a quadratic motion path is found without residualisation and removed with it, while a real
association survives; a planted EC effect is detected in `h3` mode; and changed hashes, existing outputs and unknown modes stop the runs.

**Results (each mode run once, N = 864; `docs/motion_fdres_<mode>_results.json`).**

*Whole-connectome CPM, no-deconvolution edges residualised on mean FD and mean FD squared in every training fold* (44,850 edges, p < 0.01
selection, 10 CV repeats, 1,000 permutations, outliers included):

| Condition | Pooled out-of-fold r | Approx. 95% interval | Permutation p | Null mean / SD / 95th pct of r | Pooled R2 | Mean edges selected (positive / negative) |
|---|---:|---|---:|---|---:|---:|
| Unresidualised (15.23) | 0.108 | 0.042 to 0.174 | 0.008 | 0.002 / 0.047 / 0.078 | -0.029 | 261 / 2,041 |
| Residualised on mean FD and FD^2 (this run) | 0.110 | 0.044 to 0.176 | 0.007 | 0.002 / 0.047 / 0.078 | -0.028 | 270 / 2,096 |

Reading rule (a) of this section applies: r > 0 with p < 0.05 after residualisation. The association of 15.23 is not explained by
between-subject mean FD, linear or quadratic, in this sample; r changed by 0.002. The limits fixed above stand: frame-wise motion, global
signal and other physiological variance were not modelled, and an association that survives is not a claim of neural origin. This does not
conflict with the H6 result of 15.22, where removing mean FD from the outcome adjustment raised the three-edge FC correlation: that change
concerns the outcome side, which the primary analysis already adjusts, and the feature side examined here leaves the result unchanged.

*H3 on the primary (deconvolved) features residualised on mean FD and FD^2* (1,000 permutations per null, 10 repeats):

| Outliers | R2 Model 1 (FC) | R2 Model 2 (FC + EC) | delta R2 | H3 registered p | H3 Freedman-Lane p |
|---|---:|---:|---:|---:|---:|
| included | 0.0001 | -0.0013 | -0.0013 | 0.837 | 0.457 |
| excluded | -0.0006 | -0.0022 | -0.0016 | 0.895 | 0.532 |

The H3 criterion is not met; delta R2 matches the primary run of 15.17 (-0.0013 and -0.0016) to the reported precision. The motion variant
agrees with the primary result and the gate of 15.10 stays closed. The three-edge Model 1 correlation was 0.024 (included) and 0.021
(excluded), stored as a by-product with no claim attached.

**Update to the list of unrun items.** Not run at the time of writing: the deconvolution-algorithm comparison (Wiener versus Fourier).
The first motion variant of 15.2 and the whole-connectome check are now run (this section and 15.23). H4 and H5 are not run, as 15.10 requires.


### 15.25 Wiener versus Fourier deconvolution (specified 2026-11-07, before any real data were passed through a Fourier filter)

**Basis and scope.** The registration lists "iterative Wiener deconvolution (primary) vs. closed-form Fourier deconvolution (sensitivity comparison), both
using the same canon2dd HRF estimation". The primary analyses (15.17 and following) used the registered primary method, the installed rsHRF iterative
Wiener routine (`rsHRF_iterative_wiener_deconv`, rsHRF 1.7.0). The Fourier arm is the remaining sensitivity comparison; it does not replace or reopen
any primary result or the gate of 15.10. The scope is an outcome-blind reliability diagnostic followed by an H3-only run. H2, H4, H5, the halves and the
other registered robustness items are not repeated under the Fourier condition, and no Fourier estimate is presented as confirmatory.
15.19 found the no-deconvolution EC coefficients more reliable across sessions (selected SN to DMN coefficient r = 0.497, 864 subjects) while the
Wiener-deconvolved coefficients had about zero reliability, and that the no-deconvolution coefficients track same-session FC; the comparison asks whether
the loss of reliability is specific to the Wiener step or arises elsewhere in the processing.

**No library routine.** rsHRF 1.7.0 (the confirmatory environment, checked by listing its modules in a second environment with the same version) and 1.8.0
contain the iterative Wiener routine and a band-pass filter. They contain no closed-form Fourier deconvolution; `fourier_bf` is an HRF-estimation basis. The
registration gives no regularisation or implementation detail. The filter below is therefore written and specified here, and uses numpy and scipy only. The
version of rsHRF recorded for the confirmatory pipeline (1.7.0, Section 3) is unchanged; the Fourier branch calls no rsHRF routine, and the stored canon2dd
HRFs it reuses were estimated by that version. The synthetic calibration may also call the installed Wiener routine for information (below).

**Filter (`fourier_deconv.py`).** Per parcel and run (N frames, TR = 0.72 s; y the BOLD series, h the effective HRF sampled at the TR): (1) h is divided by
its maximum absolute value, so the gain does not depend on the HRF amplitude; (2) the mean of y is removed (as in the installed Wiener routine); (3) Y and H are
the real FFTs of y and h, zero-padded to 2,048 points, which exceeds N + len(h) - 1, so the model y = h * x is a linear convolution of a zero-padded x with no
circular wrap-around; (4) X(f) = conj(H(f)) Y(f) / (|H(f)|^2 + rho max_f |H(f)|^2); (5) x is the inverse transform truncated to the first N points. No taper,
band limit, detrending or z-scoring is applied. The BOLD after the last acquired frame is taken as zero, so the last frames are recovered less accurately;
this boundary behaviour is accepted and not corrected.

**Regularisation rule.** rho is one constant for all parcels, runs and subjects, relative to the peak power gain of each parcel's HRF. It is fixed by synthetic
calibration (`calibrate_fourier.py`, seed 20261107, no real data) and by nothing else: it is not chosen to maximise test-retest reliability, H1 significance,
H3 prediction or any other real-data statistic, and it is not changed after real data are examined. Synthetic design: double-gamma HRF (SPM form) at the TR over
24 s with a random time scale U(0.8, 1.25), lag of 0 to 2 samples and amplitude U(0.5, 2); latent series either sparse events (probability 0.08 per frame, amplitude
U(0.5, 1.5)) or AR(1) with phi = 0.5; BOLD = (h * x) plus white Gaussian noise with SD equal to 0.5, 1 or 2 times the SD of the noiseless BOLD; N = 1,200; six
scenarios, 200 repeats each. Criterion: the mean over scenarios of the mean Pearson r between the recovered and the true latent series on the grid
rho = 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1 (the larger value wins ties). The installed Wiener routine, called as in the pipeline, is scored on the
first 30 repeats of each scenario for information; it does not enter the choice. The chosen value is stored in `docs/fourier_rho.json`; that file, the calibration
report and the scripts are hashed and recorded in `docs/POST_REGISTRATION_CHECKSUMS.txt` before any real-data Fourier script is written or run. If the
calibration cannot be run or its result is not recorded, the comparison is recorded as not performed and no value of rho is substituted.

**Numerical validation (`test_fourier.py`).** On synthetic data: exact recovery of a zero-mean latent series from its full convolution at a negligible rho
(r > 0.999); invariance to the HRF amplitude, to the mean of the series and to trailing zeros of the HRF; output SD falling as rho rises for white-noise input;
the matrix version equal to the column version; errors on a zero HRF, non-positive rho, non-finite input, too small an FFT length and mismatched shapes; and a
deterministic calibration that recovers the latent series better than the raw BOLD.

**Per-run processing and concatenation (stages below).** Input: the stored parcellated BOLD that the Wiener step received
(`bold/REST{1,2}_{LR,RL}_1200x300.npy`) and the stored effective HRFs of the same run (`hrf/REST*_effective_hrf.npy`, one zero-padded column per parcel).
Each run and parcel is deconvolved separately; the outputs are concatenated in the order REST1_LR, REST1_RL, REST2_LR, REST2_RL (4,800 x 300, as in the Wiener
pipeline), and the network series are the unweighted means of the SN, FPCN and DMN parcels by the frozen mapping file. No scaling is applied between the filter
and the network average, as in the Wiener pipeline. REST1 is rows 1 to 2,400 and REST2 rows 2,401 to 4,800. PCMCI, the lag rule and the Sidak per-lag threshold are
the frozen ones (`run_pcmci.py`); FC edges are Fisher-z of the Pearson correlation over the 4,800 frames.

**Stages.** Stage 1 (outcome-blind): REST1-versus-REST2 reliability of the Fourier-deconvolved EC coefficients on the fixed 150-subject subset (seed 20261030, the
subset of 15.18), with the statistics of 15.18 (Pearson r with 95% CI, ICC(2,1), Spearman-Brown projection, sign agreement; the frozen selected coefficient and the
raw values at lags 1 to 5), compared with the Wiener values of 15.18 and the no-deconvolution values of 15.19. Stage 2: the H3 test of 15.20 with the Fourier FC and
EC features on N = 864, both outlier variants, registered and Freedman-Lane nulls, 1,000 permutations, 10 CV repeats, the rule of 15.10; reported only, no gate.
Stage 2 is run whatever Stage 1 shows, because the comparison is registered. The scripts for the two stages are specified, tested and hashed before use and are
recorded in this section when added.

**Reporting.** If the Stage 2 criterion is not met, the statement is that the predicted improvement did not emerge under the Wiener, no-deconvolution or Fourier
condition. If it is met, the statement is that the H3 result depends on the deconvolution algorithm; it is not described as rescuing the primary H3, which stays
negative. A Fourier reliability close to the Wiener value is described as indicating that the loss of reliability is not specific to the Wiener step; a Fourier
reliability close to the no-deconvolution value as indicating that it is specific to the Wiener step. Either reading is limited by the synthetic design that fixed rho.

**Calibration result (run 2026-11-07, once; `docs/fourier_calibration_report.txt`, `docs/fourier_rho.json`).** The mean latent-recovery r over the six scenarios was
0.069, 0.119, 0.194, 0.287, 0.377, 0.443, 0.472, 0.471 and 0.455 for rho = 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1 and 1. The rule of this section gives
**rho = 0.1**; the optimum is flat (0.3 is within 0.001 of it). The raw BOLD correlated about 0.003 with the latent series, as expected for a convolved signal. The best rho
per scenario ran from 0.03 to 1 (information only). For information, the installed Wiener routine scored 0.407, 0.291, 0.177, 0.616, 0.473 and 0.247 in the six scenarios
(mean 0.369) against 0.441, 0.393, 0.291, 0.672, 0.597 and 0.440 (mean 0.472) for the Fourier filter at rho = 0.1. Wiener was scored on 30 repeats per scenario and Fourier on
200; the synthetic design (linear convolution, white noise, zero-lag latent recovery) matches the Fourier model's assumptions and is not a verdict on either method for real
data. rho = 0.1 is used for every parcel, run and subject in the stages below and is not changed after real data are examined.

**Stage scripts (written after the constant was frozen).** `run_fourier_variant.py` applies the filter of this section to the stored parcellated BOLD and stored effective HRFs of
each subject with rho read from `docs/fourier_rho.json`, builds the 4,800 x 300 series (four runs, no scaling) and the unweighted network means by the frozen mapping, checks
the mapping against the stored deconvolved matrix and network series for every subject (atol 1e-8), and runs the frozen PCMCI call on REST1, REST2 and all 4,800 frames. Mode
`subset` (the 150 subjects of 15.18) writes the Stage 1 report: REST1-versus-REST2 reliability of the Fourier coefficients (`qc_fixed_lag_diagnostic.report_block`), the same block for
the Wiener coefficients of the same subjects from `docs/qc_fixed_lag_report_subjects.csv`, group means by session, and the per-subject Pearson r between the Fourier network series
and the stored Wiener network series over the 4,800 frames (descriptive). Mode `all` (864 subjects) writes the same report and a per-subject file whose `fc_*` and `ec_*` columns are the
Stage 2 features. The script aborts, writing nothing, if a frozen script (`run_pcmci.py`, `qc_fixed_lag_diagnostic.py`, `qc_group_mean_sessions.py`, `run_nodeconv_variant.py`,
`make_h6_features.py`, `fourier_deconv.py`) or `fourier_rho.json` differs from its recorded hash, if an output exists, or on any missing file, shape mismatch or non-finite value. It
reads no outcome, covariate or FC column of the analysis table. `run_fourier_h3.py` is the H3 test of 15.20 on those features (loader of `run_h6a_h3.py`, hash-checked), writing a single-use
results file. The feature CSV is hashed and recorded before the H3 run. The same `*_subjects.csv` files are local and gitignored.

**Stage 1 result (run 2026-11-07, once, mode `subset`, 150 subjects, rho = 0.1; `docs/fourier_subset_report.txt`; no outcome, covariate or FC column read).** The mapping check against
the stored deconvolved series passed for every subject. REST1-versus-REST2 reliability (Pearson r, 95% CI) of the frozen selected coefficient, Fourier against Wiener on the same
subjects: SN to FPCN -0.038 [-0.197, 0.123] against 0.062; SN to DMN 0.117 [-0.044, 0.272] against -0.109; FPCN to SN 0.021 against -0.012; FPCN to DMN 0.034 against 0.072; DMN to SN
0.069 against 0.088; DMN to FPCN 0.076 against 0.002. Every Fourier interval includes zero (mean of the six Fourier values 0.047, of the six Wiener values 0.017). The no-deconvolution
values of 15.19 for the same six paths (864 subjects) were 0.288, 0.497, 0.085, 0.141, 0.370 and 0.269. Of the 30 raw cross-path values at lags 1 to 5 under Fourier, one interval
excluded zero (SN to DMN, lag 1, r = 0.213 [0.055, 0.361]; about 1.5 of 30 are expected by chance at the 5% level, and the frozen selected SN to DMN coefficient was 0.117). The lag-1
SN-DMN asymmetry (r = 0.182 [0.023, 0.333]) was the only other interval excluding zero among the asymmetry and sum measures. The autoregressive positive control did not recover under
Fourier (SN to SN lag 1 r = -0.139, FPCN lag 1 -0.035, DMN lag 1 0.030), and was only weakly reproducible under Wiener (0.199, 0.069, 0.044). The Fourier network series agreed with the stored
Wiener network series over the 4,800 frames (per-subject Pearson r, mean 0.893 SN, 0.863 FPCN, 0.872 DMN; minimum 0.498 FPCN), so the two deconvolutions produce similar series but
neither gives session-stable PCMCI coefficients.
*Reading under the rule of this section.* The Fourier reliability is close to the Wiener value and far from the no-deconvolution value. The statement is that the loss of reliability is
not specific to the Wiener step. With n = 150 each interval has a half-width of about 0.16, which is enough to exclude the no-deconvolution values of 0.3 to 0.5 but not to separate
Fourier from Wiener at the 0.1 level; the comparison between the two is therefore read as "both near zero", not as a ranking. The SN to DMN lag-1 value is a single interval in a set of 30
and is not interpreted. The group means by session printed in the report are descriptive and are not interpreted here. rho was fixed by synthetic calibration and the reading is limited
by that design (above). Stage 2 follows whatever Stage 1 showed.

**Stage 2 features (run 2026-11-07, once, mode `all`, 864 subjects, rho = 0.1; `docs/fourier_all_report.txt`, `docs/fourier_all_report_subjects.csv`; no outcome, covariate or FC column read).** The mapping
check passed for every subject. REST1-versus-REST2 reliability (Pearson r, 95% CI) of the frozen selected coefficient, Fourier against Wiener on the same 864 subjects: SN to FPCN 0.004 [-0.063, 0.071]
against 0.026; SN to DMN 0.019 [-0.048, 0.086] against -0.034; FPCN to SN 0.024 against -0.070 [-0.136, -0.003]; FPCN to DMN -0.013 against 0.038; DMN to SN 0.043 against 0.005; DMN to FPCN -0.015 against
0.007. Every Fourier interval includes zero (mean of the six values 0.010; Wiener -0.005). The no-deconvolution values of 15.19 for the same paths were 0.288, 0.497, 0.085, 0.141, 0.370 and 0.269. Of the 30 raw
cross-path values at lags 1 to 5, two Fourier intervals excluded zero (FPCN to DMN lag 3, r = 0.094 [0.028, 0.160]; DMN to SN lag 5, r = 0.071 [0.005, 0.137]) and one Wiener interval did (DMN to FPCN lag 3,
r = 0.079); about 1.5 are expected by chance. Among the asymmetry and sum measures one Fourier interval excluded zero (SN-FPCN asymmetry, lag 1, r = 0.073 [0.007, 0.139]). The SN to DMN lag-1 value that
reached 0.213 on the 150-subject subset was 0.060 [-0.006, 0.127] on 864 subjects, which is the expected shrinkage of a chance maximum. The autoregressive positive control was near zero (SN lag 1 0.005,
FPCN -0.040, DMN 0.028; Wiener 0.069, -0.005, 0.047). The per-subject agreement between the Fourier and the stored Wiener network series was 0.891 (SN), 0.864 (FPCN) and 0.871 (DMN), minimum 0.411 (DMN).
*Reading.* The Stage 1 reading holds on the full sample: Fourier and Wiener coefficients both have reliability indistinguishable from zero, with a half-width of about 0.07. The Fourier intervals exclude the no-deconvolution
value on five of six paths; the exception is FPCN to SN, where the no-deconvolution value (0.085) lies inside the Fourier interval. The loss of reliability is therefore not specific to the Wiener step. *Correction 2026-11-28:* the contrast with the no-deconvolution values is confounded by scaling (15.27); the Wiener and Fourier arms share the absence of scaling, so their agreement does not separate deconvolution from scaling. The group means by session
printed in the report are descriptive and not interpreted. The H3 run on these features (`run_fourier_h3.py`) follows; it is reported only and gates nothing.

**Stage 2 H3 result (run 2026-11-07, once; `docs/fourier_h3_results.json`; N = 864; 1,000 permutations per null; 10 CV repeats; features hashed before the run).**
| Outliers | R² M1 | R² M2 | delta R² | H3 registered p | H3 Freedman-Lane p | H2-type r | H2-type p |
|---|---:|---:|---:|---:|---:|---:|---:|
| included | 0.0022 | -0.0005 | -0.0027 | 0.966 | 0.574 | 0.047 | 0.031 |
| excluded | 0.0031 | 0.0009 | -0.0022 | 0.963 | 0.536 | 0.058 | 0.020 |
The criterion of 15.10 (p < 0.05 and delta R2 >= 0.02 in both outlier variants) is not met: delta R2 is negative in both, so adding the six EC coefficients to the Fourier FC edges made prediction
slightly worse, as in the primary run (15.17). The statement fixed above applies: the predicted improvement did not emerge under the Wiener, no-deconvolution or Fourier condition. The primary gate of
15.17 stays closed.
*By-product, not a test.* The Model 1 correlation (three Fourier FC edges and covariates against DCCS) was r = 0.047 (permutation p = 0.031) and r = 0.058 (p = 0.020), against r = 0.024 (p = 0.091) and
0.020 (p = 0.080) for the primary FC in 15.17. Model 1 R2 was 0.002 and 0.003, so at most about 0.3% of the variance. H2 was not a test of this run, the H2 result of 15.17 is not replaced by it, and
the same rule as in 15.20 applies: it is reported, not compared with the primary H2 as a test. It is one of several by-product p-values across the sensitivity runs (15.20 to 15.25) and no correction was
applied across them. Its direction is the one the registration predicts for H2, and its size is far below any useful prediction.
**Status of the registered robustness items.** With the Fourier comparison, every registered robustness item (15.18 to 15.25) has been run. The only registered analyses not interpreted are H4 and H5,
because their condition (a significant H3 under 15.10) was not met. Earlier lists of unrun items in 15.21 to 15.24 describe the state at the time they were written.

### 15.26 Final status of the registered analyses and departures (compiled 2026-11-07; no analysis was run for this section)

All figures are quoted from the sections named. Outlier variants are "incl." (outliers included) and "excl." (outliers excluded). Out-of-fold R² and delta R² are pooled over 10 CV repeats; p-values are
one-tailed (1 + #)/1,001 from 1,000 permutations, unless stated.

| Registered item | Section | Result | Status |
|---|---|---|---|
| H1 (group means of the six paths, hub quantity) | 15.18 | Significant after Holm (alpha 0.01): SN to DMN (d = -0.28), DMN to SN (d = -0.36), FPCN to SN (d = 0.16), hub (d = 0.13). Not significant: FPCN to DMN (suppression), SN to FPCN, DMN to FPCN. Of the three registered links only SN to DMN is present. | Run; post hoc relative to the H2/H3 run |
| H2 (network-level FC, three edges) | 15.17 | r = 0.024 (p = 0.091) incl.; r = 0.020 (p = 0.080) excl. | Run; not supported at the registered alpha |
| H3 (EC increment over FC) | 15.17 | delta R2 = -0.0013 (p = 0.828) incl., -0.0016 (p = 0.899) excl.; Freedman-Lane p = 0.456 and 0.534 | Run; criterion not met; gate closed |
| H4, H5 | 15.10, 15.12, 15.13 | Not run | Condition (a significant H3) not met; uninterpreted |
| H6(a) without deconvolution, H3 | 15.20 | delta R2 = -0.0015 (p = 0.815) incl., -0.0023 (p = 0.947) excl. | Run; criterion not met |
| H6(a) without deconvolution, whole-connectome CPM | 15.23 | r = 0.108 (p = 0.008); with deconvolution r = 0.030 (p = 0.300); after FD and FD squared residualisation r = 0.110 (p = 0.007) (15.24) | Run; association without deconvolution only |
| H6(b) parcel-level CPM, 145 parcels | 15.21 | r = 0.039 (p = 0.226) | Run; criterion not met |
| H6(c) REST1-only, REST2-only, H3 | 15.21 | delta R2 between -0.0021 and 0.0009 across sessions and variants; criterion not met | Run |
| H6(d) halves A and B | 15.17, 15.21 | delta R2 between -0.0043 and -0.0005 | Quoted from 15.17; no new run |
| H6(e) structural-flag sample, N = 820 | 15.22 | delta R2 = 0.0002 (p = 0.375) incl., -0.0002 (p = 0.556) excl. | Run; criterion not met |
| Motion: mean FD removed from the adjustment | 15.22 | delta R2 = -0.0047 incl., -0.0044 excl. | Run; criterion not met |
| Motion: features residualised on FD and FD squared | 15.24 | delta R2 = -0.0013 (p = 0.837) incl., -0.0016 (p = 0.895) excl. | Run; criterion not met |
| Sex-stratified H3 | 15.22 | Female (N = 463): 0.0008 and 0.0011; male (N = 401): -0.0054 and -0.0027 | Run; criterion not met |
| Wiener versus Fourier deconvolution, reliability | 15.25 | Fourier selected-coefficient reliability -0.015 to 0.043 on 864 subjects; Wiener -0.070 to 0.038; no deconvolution 0.085 to 0.497 | Run; outcome-blind |
| Wiener versus Fourier deconvolution, H3 | 15.25 | delta R2 = -0.0027 (p = 0.966) incl., -0.0022 (p = 0.963) excl. | Run; criterion not met |
| Scaling and amplitude diagnostic (3 signals x 3 scalings), reliability of EC features | 15.27 | Selected-coefficient reliability, mean of six paths: raw 0.269 to 0.277; Wiener -0.005 to 0.005; Fourier 0.010 to 0.020 | Run; post hoc; labels S2 (Wiener), S2 (Fourier), B1 not met; subset of 150: S2 (Wiener), S3 (Fourier), B1 not met |
| Run-join diagnostic, Wiener network series (A joined as frozen, B mean-removed and joined, C runs kept separate) | 15.28 | Mean selected-coefficient r: A -0.005, B -0.004, C +0.023; lag-1 cross SD 0.412, 0.413, 0.120; share nonzero 0.970, 0.970, 0.903 | Run; post hoc; label J2 |

**Departures from the registration and its update, to be stated in the manuscript.**
1. The H2/H3 run (15.17) was made before the REST1/REST2 test-retest and HRF-lag comparisons of 15.14 had been run, which reverses the order stated in 15.14 and 15.16. The reliability diagnostics
(15.14b, 15.18) and every later analysis are post hoc relative to it. They changed no feature, exclusion or registered analysis.
2. The test-retest QC of 15.14b used the stored network-averaged series because the ptseries file of the first subject was missing (the first script wrote no output).
3. The registration names closed-form Fourier deconvolution without an implementation. The filter, its regularisation constant (rho = 0.1, fixed on synthetic data only) and its HRF normalisation are
specified in 15.25. rsHRF 1.7.0 contains no such routine.
4. The no-deconvolution variant (15.19), the whole-connectome CPM (15.23), the FD-residualised variants (15.24) and the Fourier comparison (15.25) are sensitivity or exploratory analyses of registered
H6 items. None is confirmatory, and none can reopen the gate of 15.10.
5. No correction for multiplicity was applied across the sensitivity analyses (15.20 to 15.25). The by-product H2-type p-values stored by several of these runs (for example 0.020 to 0.031 in 15.22 and 15.25)
are not H2 tests and do not replace the H2 result of 15.17.
6. The EC increment at parcel level was not run (15.21), because PCMCI on 145 parcels (20,880 directed pairs per lag, 104,400 pair-lag coefficients per subject at lags 1 to 5) was judged infeasible.
7. The per-frame censoring threshold of 0.5 mm (0.25 mm tried first and disclosed) and the PCMCI choices left open by the registration are as recorded in the 2026-10-21 update and Sections 7 and 9.
8. The no-deconvolution arms of 15.19 and 15.23 are z-scored per parcel and run whereas the deconvolved arms are not, so those comparisons do not isolate deconvolution (identified 2026-11-28). The diagnostic of 15.27 showed that, for the network-level EC features, scaling does not account for the difference (S2 for both deconvolution methods; the raw series keep their reliability without scaling). The manuscript describes the arms as differing in deconvolution and scaling; the parcel-level whole-connectome comparison of 15.23 was not rerun with a scaled deconvolved arm.
9. The script of 15.27 that produced the reports (`pipeline/run_diag27.py`, SHA-256 2989f9d69fa1d9b49b072e64ff1c3071f523d1d4ef8c0b41c9750275690e0f9b) was not the version hashed and committed before the runs. The committed version (commit 089593c, SHA-256 bc2ccdbb917e60f6abadc69f9497c4f4799420fac321902bc693ca534fa2a6c2) looked for the frozen scripts in the repository root and for the stored arrays in the `combined` folder, which does not match the layout of the repository; the run version corrects those two paths and the repository-root default and is otherwise the same code (the self-test, the series and statistics code and the reproduction checks are unchanged). The run version was hashed after the runs and committed afterwards. Both hashes are in `docs/POST_REGISTRATION_CHECKSUMS.txt`. The reproduction checks of the report (below) pass, which is the evidence that the run version computes what 15.27 specifies.
10. The script of 15.28 (`pipeline/run_diag28.py`, SHA-256 66dd26c316398fdd0fb5cc4a270b01109466205cef9c16e6a1b6fb3859877a96) was hashed and committed after the trial and the full run, not before them as 15.28 (Procedure)
required. The script was the same file in the trial and the full run (the report of each states the same hash) and the hash recorded afterwards equals it. The full run's reproduction check (arm A against the recorded
`wiener|U` values, maximum difference 0.0003) passed.
11. The registered pipeline joins the LR and RL runs of a session before PCMCI. 15.28 shows that this inflates the spread of the Wiener EC coefficients about 3.4-fold and produces the large coefficients (share of lag-1
values above 0.5 in size 0.262 joined, 0.001 with the runs kept separate). This is a limitation of the registered pipeline, not a departure from the registration. It did not restore reliability when removed, so it does
not change the reading of H3 (15.27, 15.28). The Fourier, raw and H1 analyses were not tested for the join.
12. H1 was not blind. The group means of the six EC coefficients and the three FC edges were viewed on 2026-10-22 (Section 15, disclosure 1). In addition, the marginal ranges of the four outcome variables and the outcome
values of two subjects were seen during tooling checks; the date is not recorded and the record does not establish whether it was before or after the 2026-10-21 update (Section 15, disclosure 2). No connectivity-outcome relation was viewed.
13. The registered H0 for the suppression test is FPCN to DMN >= 0, a directional hypothesis. It was implemented two-tailed, counted as supported only if the test is significant and the mean is negative, with Holm over the eight registered tests
(15.11). The one-sample test of the FPCN to DMN coefficient and the suppression test are the same test and give the same p-value.
14. The registration's "1,000 shuffles" under H2, H3 and H6(b) was implemented as 1,000 label permutations, each passed through the full pipeline (10 repeats of 10-fold CV, in-fold residualisation, tuning, both models). H5's "1,000 CV
iterations" was implemented as 1,000 CV repeats on the observed models, with no permutations (15.4).
15. A Freedman-Lane conditional null was added as a companion test of H3 (15.10). It is not in the registration. The statement that EC adds predictive value beyond FC requires it to be significant as well as the registered test.
16. The registration reports the outlier-included and outlier-excluded analyses without saying what "H3 significant" means if they differ. The gate was set, before any outcome analysis, to require that both versions pass (p < 0.05 and
delta R2 >= 0.02 in both on N = 864). This is stricter than the registration states (15.10).
17. The outlier rule uses one common mask per training partition, applied to both models and every lambda, instead of separate Cook's-distance masks for the two models. The mask is computed from the adjusted outcome and the nine features
(15.6).
18. The motion check was a separate step after the candidate pool was fixed, and the registration did not define the per-frame censoring threshold. 0.25 mm was run first (456 of 972 passed) and 0.5 mm second (864 passed); both
tables are kept (Section 11c, departure 7).
19. The registered H6 motion covariate duplicated the primary adjustment, which already contains mean FD. After registration it was interpreted as fold-wise residualisation of all nine features on mean FD and its square (15.2, 15.24).
A separate run removed mean FD from the outcome adjustment (15.2, 15.22).

**Reading for the manuscript.** Across the primary run and 11 sensitivity variants (no deconvolution, REST1, REST2, halves A and B, H6(e), mean FD removed, female, male, FD-residualised, Fourier), adding the six EC coefficients to the three FC edges did not improve out-of-fold prediction of DCCS: delta R2 stayed
between -0.0054 and 0.0011, far below the 0.02 criterion. The calibration of 15.16a applies throughout: a true delta R2 of 0.02 would meet the criterion in about half of datasets, and the deconvolved EC features had near-zero retest reliability (15.18, 15.27), so these results set no useful limit on the size of the true relation between EC and DCCS. The only association with DCCS found in any arm is the whole-connectome CPM without deconvolution (r about 0.11), which is present with FC from series that were not deconvolved
and absent with deconvolved series, and which is FC and not EC.

**What the manuscript may claim.**
- The registered EC increment did not meet its criterion (delta R2 below 0.02, p above 0.05, in both outlier versions); the gate for H4 and H5 stayed closed.
- The deconvolved EC features showed near-zero test-retest reliability in the arms tested (Wiener and Fourier, three scalings each; 15.18, 15.25, 15.27).
- In the Wiener series, joining the LR and RL runs before PCMCI inflated the spread of the coefficients (about 3.4-fold) and separating the runs did not restore reliability (15.28).
- Scaling did not explain the loss of EC reliability (15.27).
- The study cannot say whether directed connectivity relates to DCCS or adds to FC in predicting it: the null sets no useful limit on the size of the true relation.
- H1 is reported with its registered numbers and is not interpreted as evidence of direction (15.28, H1 note).

**What the manuscript may not claim.** That EC has no predictive value; that deconvolution in general destroys behavioural information; that the Fourier filter shares the run-join problem (not tested); that the cause of the
instability of the deconvolved EC features is known; that any directional result of H1 is validated; that no outcome values were seen before the analyses.

### 15.27 Scaling confound and amplitude structure of the deconvolved series (specified 2026-11-28; post hoc, exploratory; no outcome, covariate or FC column read)

**Why.** (1) The no-deconvolution series of 15.19 and 15.23 are z-scored per parcel within each run; the Wiener (primary) and Fourier series are not scaled (15.25: no scaling between the filter and the network
average). The comparisons therefore differ in scaling as well as in deconvolution. A correlation or partial correlation does not depend on the scale of a whole series, so scaling can act only through (a) the
weight each parcel carries in an unscaled network mean, (b) the weight each run carries in a concatenated series (2,400-frame sessions are two runs; the whole-connectome analysis concatenates four), and (c) the
share of variance held by a few high-amplitude frames. (2) A summary of the stored outputs of 15.18 to 15.25 reported that, for single-session cross-network coefficients at lags 1 to 3, the between-subject SD was 0.25-0.44 for
Wiener, 0.07-0.14 for Fourier and 0.03-0.05 without deconvolution; that 25-31% of Wiener lag-1 values on three paths exceeded 0.5 in size and none did without deconvolution; that the Wiener lag-1 autoregressive
value ranged from about 0.29 to 0.97 (5th to 95th percentile) and did not repeat across sessions; and that the Fourier lag-1 autoregressive value was about 0.94 for nearly everyone. These figures were not
produced by a script in this repository and are to be reproduced by section A of the report, not accepted. *Correction 2026-11-29:* the orientation argument first given here (an effective sample of about 150 of 2,400 frames for an autoregressive value of 0.94, a sampling SE of about 0.08, and an implied
effective sample of 5-16 frames for the Wiener spread) is withdrawn. It holds for marginal correlations, not for PCMCI coefficients, which are conditioned on the lags of all variables. The reference used instead is analytic: for a partial correlation on T rows with p conditioning variables
the nominal standard error under independent rows is about 1/sqrt(T - p), which is about 0.02 for T = 2,400 and p of about 14. It is a nominal value, not a simulation result, and it assumes independent rows; whether the autocorrelation of
the series raises the sampling SD of the coefficients, and by how much, was not tested with a script kept in the repository. Simulation figures given in an earlier version of this paragraph and of readings 2 and 4 below are withdrawn.

**Status.** Post hoc and exploratory, devised after the results of 15.17 to 15.25 were known. It changes no feature, exclusion, lag rule or registered analysis. The H3 results stand as recorded. No arm is
chosen by its DCCS result; every arm is reported. Any later outcome analysis on a new arm would be a separate, labelled exploratory analysis, specified and hashed before it is run, and could not revise H3.

**Arms.** Three signals times three scalings, with identical network averaging (unweighted mean by the frozen mapping CSV) and the frozen PCMCI call (tau 1 to 5, ParCorr analytic, `pc_alpha` None, Sidak
per-lag alpha 0.00201, smallest-p lag, zero if not significant), per 2,400-frame session (REST1 = LR + RL, REST2 = LR + RL).
| Signal | Definition |
|---|---|
| `raw` | stored parcellated BOLD (`bold/REST*_1200x300.npy`) with the mean of each parcel and run removed (the Wiener and Fourier routines also remove the mean); no other scaling |
| `wiener` | stored deconvolved parcels (`REST1_deconvolved_2400x300.npy`, `REST2_deconvolved_2400x300.npy`, runs LR then RL); no change |
| `fourier` | the filter of 15.25 on the stored BOLD and stored effective HRFs, rho from `docs/fourier_rho.json` (0.1); no change |

| Scaling | Definition |
|---|---|
| `U` | none |
| `P` | each parcel z-scored within each run before the network average (the scaling of the 15.19 arm) |
| `N` | parcels unscaled; each network series z-scored within each run after the average (equalises the weight of runs, leaves parcel weighting unchanged) |
Arms `wiener|U` and `fourier|U` are the registered and the Fourier pipelines; `raw|P` is the 15.19 arm.

**Reported (per arm, all subjects).** (A) For the six cross paths, REST1-versus-REST2 Pearson r (95% CI, Fisher z) of the frozen selected coefficient and the share of nonzero selections; for lags 1 to 3 the
raw MCI between-subject SD, REST1-REST2 r and the share with |value| > 0.5; the autoregressive MCI at lag 1 (percentiles; REST1-REST2 r); session FC (Fisher z, 2,400 frames) between-subject SD and REST1-REST2 r.
(B) Series diagnostics per network: SD ratio between the largest and smallest run; excess kurtosis of the session series; share of the session variance held by the 1% of frames with the largest squared
deviation; edge ratio (mean square of the first and last 20 frames of a run over the run mean square); lag-1 autocorrelation (mean of the runs of a session); N_eff = 2,400(1 - a^2)/(1 + a^2) and the implied
SE 1/sqrt(N_eff) (descriptive only; not a benchmark for the PCMCI coefficients, see the correction in the Why paragraph). (C) Parcel amplitude heterogeneity of the series that enter the unscaled mean: participation ratio of parcel SD per network, max/median parcel SD, and the per-parcel SD ratio between the
largest and smallest run. (D) The labels below. Percentiles are descriptive; no threshold is set for the diagnostics of (B) and (C). Plots of the unscaled network series (three signals, four runs, run
boundaries marked) and of the run SDs are written for 10 subjects drawn with seed 20261128 (`--plots`).

**Reproduction checks (the report is not interpreted if one fails).** (i) The unscaled network mean of the stored Wiener parcels equals the stored `network_averaged_SN_FPCN_DMN.npy` (atol 1e-8) for every
subject. (ii) The selected-coefficient r of the six cross paths reproduces, to 0.0006, the values already recorded: `wiener|U` (15.18 on 864; 15.25 Stage 1 on the 150-subject subset), `fourier|U` (15.25 Stage 2
on 864; Stage 1 on the subset) and `raw|P` (15.19 on 864). The script re-implements the frozen PCMCI call and the lag rule; it does not import `run_pcmci.py`, whose SHA-256 and that of `fourier_deconv.py` and
`fourier_rho.json` it checks against `docs/POST_REGISTRATION_CHECKSUMS.txt` or `docs/FROZEN_CHECKSUMS.txt`. The script is kept in `pipeline/`, reads the stored arrays under `E:\HCP\<subject>\<subject>_Rest3TRecommended\rsHRF_Schaefer300_TR072\` (folders `bold`, `hrf`, `combined`) and is run from the repository root. A pass of (ii) is the evidence that the re-implementation equals the frozen code.

**Labels, fixed before the run.** M = mean over the six cross paths of the REST1-REST2 r of the frozen selected coefficient. For each of `wiener` and `fourier`: S1 if M of `P` or of `N` is at least 0.15; S2
if M of `U`, `P` and `N` are all below 0.05; S3 otherwise. B1 if `raw|U` has M below 0.05 while `raw|P` has M of at least 0.15. The values 0.05 and 0.15 are set from the recorded values (about 0 for the
unscaled deconvolved arms; 0.275 for `raw|P`) and are descriptive cut points, not tests.

**Reading and reporting rules, fixed before the run.**
- S1: part of the loss of reliability in the unscaled pipeline is attributable to scaling (run or parcel weighting). The registered pipeline and its H3 result are unchanged and are described as having used
features that were not reliable as built. A scaled deconvolved arm would then be needed before any statement about deconvolution itself.
- S2: scaling does not account for the loss. The deconvolved series carry no session-stable PCMCI structure under either algorithm and any of the three scalings; the cause is not identified.
- S3: reported as a partial effect, with the arms and values.
- B1: the reliability of the raw series itself depends on scaling, and the 15.19 comparison is described as confounded in that direction.
- Whatever the label, 15.19 and 15.23 are described in the manuscript as arms that differ in deconvolution and in scaling. The whole-connectome comparison of 15.23 is not rerun in this section; if S1 holds, its
statement that deconvolution removes DCCS-relevant information is withdrawn until a scaled deconvolved arm has been run.
- If the series diagnostics of (B) and (C) show amplitude structure in the Wiener series (large run SD ratios, high kurtosis or top-1% shares, edge effects) compared with `raw` and `fourier`, that is
reported as a property of those series with the percentiles; it is not given a cause beyond what the data show.

**Procedure.** Self-test (`--mode selftest`), then record the SHA-256 of `run_diag27.py` in Section 12 and `docs/POST_REGISTRATION_CHECKSUMS.txt` and commit before any real-data run; run `--mode subset` (150
subjects of 15.18, seed 20261030), then `--mode all` whatever the subset shows, then record the hashes of the report and subject files. Outputs are single use; a run whose reproduction check fails is kept
(moved to `docs/failed_runs`), logged here with its reason, and the corrected script is hashed again before it is rerun.

**Limits.** Reliability is not validity. The arms share the same subjects, so the r values of different arms are not independent, and the intervals ignore the dependence between paths. `raw|U` is defined with
the per-run mean removed, which the task requires but which is itself a choice. N_eff from an AR(1) fit is a descriptive property of the series only. rho = 0.1 was fixed on synthetic data (15.25). A sample of 150 gives intervals of about
+-0.16 and is used for the first run only.

#### 15.27 Result (run 2026-11-28; subset of 150, then all 864; outputs `docs/diag27_subset_report.txt`, `docs/diag27_all_report.txt`)

**Run record.** Script SHA-256 of the run version 2989f9d69fa1d9b49b072e64ff1c3071f523d1d4ef8c0b41c9750275690e0f9b (the committed version before the run was bc2ccdbb917e60f6abadc69f9497c4f4799420fac321902bc693ca534fa2a6c2; see departure 9
in 15.26). The subset run (150 subjects, 1,536 s on 6 workers) and the full run (864 subjects, about 9,700 s) used the same script. The report states that no outcome, covariate or FC column of the analysis table was read.

**Reproduction checks.** Mapping (unscaled network mean of the stored Wiener parcels against the stored network series): maximum absolute difference 0, all subjects. Selected-coefficient r against recorded values, 864
subjects: `wiener|U` against 15.18, maximum difference 0.0000; `fourier|U` against 15.25 Stage 2, 0.0002; `raw|P` against 15.19, 0.0005 (the recorded values have three decimals). Subset: `wiener|U` and `fourier|U`
against 15.25 Stage 1, 0.0004 each. All within the 0.0006 tolerance.

**A. Reliability (N = 864; selected coefficient, REST1 against REST2).**
| Arm | Mean r of six paths | Mean FC r | Lag-1 MCI between-subject SD | Share of lag-1 values with abs > 0.5 | Lag-1 AR MCI p5 / p50 / p95 |
|---|---|---|---|---|---|
| raw U | 0.277 | 0.523 | 0.047 | 0.000 | 0.452 / 0.543 / 0.629 |
| raw P | 0.275 | 0.521 | 0.046 | 0.000 | 0.464 / 0.550 / 0.632 |
| raw N | 0.269 | 0.521 | 0.047 | 0.000 | 0.449 / 0.542 / 0.627 |
| Wiener U | -0.005 | 0.344 | 0.412 | 0.262 | 0.345 / 0.846 / 0.969 |
| Wiener P | 0.005 | 0.424 | 0.426 | 0.285 | 0.448 / 0.873 / 0.970 |
| Wiener N | -0.003 | 0.357 | 0.418 | 0.274 | 0.371 / 0.851 / 0.971 |
| Fourier U | 0.010 | 0.490 | 0.135 | 0.000 | 0.918 / 0.939 / 0.952 |
| Fourier P | 0.011 | 0.472 | 0.157 | 0.000 | 0.916 / 0.941 / 0.953 |
| Fourier N | 0.020 | 0.488 | 0.135 | 0.000 | 0.917 / 0.939 / 0.952 |
For the Wiener arms the REST1-REST2 r of the lag-1 autoregressive value is 0.069, -0.005 and 0.047 (SN, FPCN, DMN) unscaled; for the Fourier arms -0.04 to 0.03; for the raw arms 0.54 to 0.63. In the raw arms 68-75% of the
selected coefficients are nonzero; in the Wiener arms 97%.

**B. Series diagnostics (unscaled arms; subject by network by session; median, with 5th to 95th percentile where stated).**
| Signal | Run SD ratio (max/min) | Excess kurtosis | Variance share of top 1% of frames | Edge ratio | Lag-1 autocorrelation | N_eff of 2,400 (descriptive only) |
|---|---|---|---|---|---|---|
| raw | 1.27 | -0.08 (p95 0.46) | 0.081 (p95 0.102) | 0.92 (0.56-1.51) | 0.844 | 402 |
| Wiener | 1.25 | 1.06 (p95 23.9) | 0.116 (p95 0.285) | 2.46 (0.99-6.24) | 0.932 | 168 |
| Fourier | 1.25 | -0.09 (p95 0.53) | 0.080 (p95 0.104) | 0.52 (0.26-0.96) | 0.962 | 93 |
Parcel amplitude (C): maximum over median parcel SD, 95th percentile: raw 2.69, Wiener 6.28, Fourier 3.01; per-parcel SD ratio between the largest and smallest run, subject median: raw 1.22, Wiener 1.62, Fourier 1.28.

**Labels under the rules fixed before the run (D).** Full sample (N = 864): Wiener S2 (M = -0.005, 0.005, -0.003 for U, P, N); Fourier S2 (M = 0.010, 0.011, 0.020); raw B1 not met (M = 0.277, 0.275, 0.269).
Subset of 150, run first: Wiener S2 (M = 0.017, -0.045, -0.054); Fourier S3 (M = 0.047, 0.051, 0.063; the largest value lies between 0.05 and 0.15); raw B1 not met (M = 0.239, 0.210, 0.216). Both are reported and the rules were
applied as written. The subset is small (intervals of about +-0.16 per path) and its Fourier values are not carried by the full sample (0.010 to 0.020); the full-sample labels are the ones used for the conclusions below.

**Reading (descriptive; each statement is limited to what the report shows).**
1. Scaling does not account for the loss of reliability. Neither parcel scaling nor network scaling restores any reliability of the Wiener or Fourier EC features, and the raw series keep theirs without scaling.
Equalising the scale of the arms therefore does not remove the difference of 15.18 to 15.25 between the no-deconvolution and the deconvolved EC features.
2. The figures summarised in point 2 of the Why paragraph are reproduced for the Wiener arm: between-subject SD of lag-1 coefficients 0.41 (0.05 raw); 26% of lag-1 values above 0.5 in size (none raw); lag-1 autoregressive
value 0.35 to 0.97 (5th to 95th percentile) with REST1-REST2 r near 0. The between-subject SD is about 20 times the nominal standard error for independent rows (about 0.02; correction in the Why paragraph). This is a reference only: whether autocorrelation could raise the sampling SD to this size was
not tested, so the comparison does not by itself show that sampling error is not the cause. The run SD ratio of the Wiener series (1.25) equals that of the raw series (1.27), so unequal run weighting does not account for it either.
3. The Wiener series differ from the raw series in tail and edge behaviour: excess kurtosis with a 95th percentile of 23.9, a top-1% variance share with a 95th percentile of 0.285, and an edge ratio with a median
of 2.46 (raw 0.92). At the median subject the series are not dominated by a few frames (kurtosis 1.06, top-1% share 0.116). These properties are therefore present, strongly in a minority of subject-sessions, and are not
shown to cause the spread of point 2.
4. The Fourier spread (0.135) is about six to seven times the nominal standard error for independent rows (about 0.02), and its REST1-REST2 r is 0.01 to 0.02, so it is not a stable between-subject difference.
Whether it is sampling noise of autocorrelated series or session-specific structure was not tested.
5. Both deconvolved series have higher lag-1 autocorrelation than the BOLD series they were computed from (Wiener 0.93, Fourier 0.96, raw 0.84), (descriptive; no benchmark is drawn from these).
6. FC survives deconvolution: session FC reliability is 0.31 to 0.40 (Wiener U), 0.35 to 0.48 (Wiener P), 0.39 to 0.57 (Fourier U) and 0.43 to 0.59 (raw U). Parcel scaling raises the Wiener FC reliability slightly.

**What follows for the registered result and for the manuscript.**
- The EC features of the registered pipeline had no session-stable between-subject differences (REST1-REST2 r from -0.070 to +0.085 across the six paths of the six deconvolved arms). A test that uses features
of that reliability had very little ability to detect a stable relation between EC and DCCS; the attenuation was not quantified. The raw EC features are not strong either: the mean r of the six paths is 0.277,
from 0.10 to 0.52 across paths.
- The registered H3 result is unchanged and stays as recorded in 15.17.
- The raw (no-deconvolution) EC features have a reliability of about 0.27. That arm is a sensitivity analysis of the registered H6(a) item (15.19); this section makes no statement about its outcome.
- The cause of the instability of the deconvolved EC features is not identified. Scaling and run weighting are excluded as the main cause; both spreads are many times the nominal sampling standard error for independent rows (about 0.02); whether autocorrelation raises the sampling error to that size was not tested.
Candidates not tested here: the join of the LR and RL runs before PCMCI (tested for the Wiener series in 15.28: it inflates the spread and the very large coefficients but does not account for the loss of reliability); the session-specific HRF estimate and regularisation of the Wiener step; the low-pass character of both deconvolved outputs at a TR of 0.72 s with PCMCI lags 1 to 5; edge and tail
behaviour in a minority of subject-sessions. A further diagnostic (for example the relation of the session autoregressive value to the stored HRF parameters, which are not outcomes) would need its own specification and
hashing before it is run.
- 15.19 and 15.23 are described in the manuscript as arms that differ in deconvolution and in scaling. For the network-level EC features scaling is excluded as the cause of the difference; for the parcel-level
whole-connectome comparison (15.23) it is not tested.

### 15.28 Run-join diagnostic for the Wiener network series (specified 2026-11-29; post hoc, exploratory; no outcome, covariate or FC value read)

**Why.** The frozen pipeline passes each 2,400-frame session to PCMCI as one series made of the LR run followed by the RL run (2 x 1,200 frames). With lags 1 to 5, at most 15 of the 2,400 rows mix frames from the two
runs. The Wiener series have an edge ratio with a median of 2.46 (15.27), and the between-subject spread of their lag-1 coefficients (0.41) and the share of coefficients above 0.5 in size (26%) are large, so the join is a candidate contributor.
That is a hypothesis; the mechanism was not traced. The test uses the real stored series only: arm B against arm C differs only in the handling of the join. No simulation is used or relied on. This section tests the Wiener series only.

**Status.** Post hoc and exploratory, devised after the results of 15.27 were known. It changes no feature, exclusion, lag rule or registered analysis, and reads no outcome. The registered H3 and H1 results stand as
recorded.

**Arms** (script `pipeline/run_diag28.py`; input the stored `network_averaged_SN_FPCN_DMN.npy`, 4,800 x 3, columns SN, FPCN, DMN, runs LR, RL, LR, RL; session 1 = rows 0-2399, session 2 = rows 2400-4799):
| Arm | Definition |
|---|---|
| A | as frozen: the two runs of a session joined, lag windows cross the join |
| B | each run mean-removed, then joined |
| C | each run mean-removed and passed to tigramite as separate datasets (`analysis_mode="multiple"`), so no lag window crosses the join |
B against C differs only in the handling of the join. A against B differs only in a step in the run means. The PCMCI call is the frozen one (tau 1 to 5, ParCorr analytic, `pc_alpha` None, Sidak per-lag
alpha 0.00201, smallest-p lag, zero if not significant). The script uses only the `subject` field of `docs/analysis_table_864_fc.csv` and the stored network series.

**Reported (per arm, 864 subjects).** For the six cross paths: REST1-REST2 r of the selected coefficient and the mean of the six; share of nonzero selected cross coefficients; for lags 1 to 5 the cross-path MCI SD,
retest r and share with abs > 0.5; lag-1 autoregressive MCI percentiles (5, 50, 95) and retest r by network. Reference values of arm A are those of `wiener|U` in 15.27 (mean r -0.005; lag-1 SD 0.412; nonzero
share 0.970).

**Reproduction check.** In a full run arm A must reproduce the six recorded retest r of `wiener|U` (0.026, -0.034, -0.070, 0.038, 0.005, 0.007) to 0.0006; otherwise the script stops and writes nothing. A trial
(`--limit`) skips this check, writes files named `trial<N>`, and is used only to check that the script runs.

**Label of the script and reading rules, fixed before any run.** M = mean over the six cross paths of the retest r of the selected coefficient. J1 if M(B) < 0.05 and M(C) >= 0.15; J2 if M(C) < 0.05; J3
otherwise (cut points descriptive, as in 15.27). The label is read together with the spread and the nonzero share:
- J1 counts as support for the join as a major cause only if, in arm C, the lag-1 cross-path SD is less than half that of arm A and the share of nonzero selections is below 0.5 (arm A: 0.970). Otherwise it is
reported as a partial effect with the values.
- J2 with a fall in spread and nonzero share: the join inflated the spread but removing it does not restore reliability; reported as such.
- A and B alike and B and C different: the effect is in the lag windows that cross the join. A and B different: a step in the run means.
- Whatever the result, the registered H3 and H1 stay as recorded. An H3 or H1 analysis on join-corrected series would be post hoc and would need its own specification and hash before any outcome is read.
- The Fourier arm, the raw arm and H1 (whose full-series input contains three joins) are not covered; whether they need the same test is decided after this result and specified separately.

**Procedure.** Hash `pipeline/run_diag28.py` and commit it with this section before any run, including the trial. Trial: `py pipeline\run_diag28.py --root E:\HCP --subjects docs\analysis_table_864_fc.csv --limit 10
--workers 6`. Full run: the same without `--limit`. Hash the report and subject files after the run. Outputs are single use; a full run whose reproduction check fails writes nothing and is logged here.

**Limits.** Wiener network series only (three variables); one tigramite version (5.2.10.1; the script was checked in trial mode on synthetic data before this section was finalised; its full reproduction check had not been run at that time); reliability is not validity; the arms share the same subjects.

#### 15.28 Result (run 2026-11-29; trial of 10 subjects, then all 864; outputs `docs/diag28_trial10_report.txt`, `docs/diag28_all_report.txt`)

**Run record.** Script SHA-256 66dd26c316398fdd0fb5cc4a270b01109466205cef9c16e6a1b6fb3859877a96, the same in the trial and the full run; hashed and committed after the runs (departure 10 in 15.26). The trial (10 subjects,
no reproduction check) only checked that the script ran; its figures are not interpreted. Reproduction check of the full run: arm A against the six recorded `wiener|U` retest r, maximum difference 0.0003, PASS.

**Results (N = 864; cross paths; REST1 against REST2).**
| | A (as frozen) | B (mean-removed, joined) | C (runs separate) |
|---|---|---|---|
| Mean of six retest r, selected coefficient | -0.005 | -0.004 | +0.023 |
| Range of the six path r | -0.070 to +0.038 | -0.048 to +0.032 | -0.062 to +0.076 |
| Share of selected cross coefficients nonzero | 0.970 | 0.970 | 0.903 |
| Lag-1 cross MCI SD / retest r / share abs > 0.5 | 0.412 / -0.006 / 0.262 | 0.413 / -0.007 / 0.262 | 0.120 / +0.055 / 0.001 |
| Lag-2 cross MCI SD / share abs > 0.5 | 0.339 / 0.157 | 0.340 / 0.158 | 0.120 / 0.001 |
| Lag-3 cross MCI SD / share abs > 0.5 | 0.288 / 0.103 | 0.289 / 0.105 | 0.117 / 0.000 |
| Lag-4 and lag-5 cross MCI SD | 0.250, 0.188 | 0.250, 0.190 | 0.111, 0.105 |
| Lag-1 autoregressive MCI p5 / p50 / p95 | 0.345 / 0.846 / 0.969 | 0.348 / 0.847 / 0.969 | 0.994 / 0.996 / 0.997 |
| Retest r of the autoregressive value (SN, FPCN, DMN) | +0.069, -0.005, +0.047 | +0.076, -0.005, +0.044 | +0.042, -0.043, +0.012 |
Label of the script: J2.

**Reading (descriptive).**
1. A and B are alike on every statistic, so a step in the run means is not involved.
2. B and C differ only in the handling of the join. Keeping the runs separate lowers the lag-1 cross SD from 0.413 to 0.120 (71% lower), the share of lag-1 values above 0.5 in size from 0.262 to 0.001, and the SD at
lags 2 to 5 by similar amounts. J1 has two conditions in the reading rules, and they gave different results: the spread condition passed (arm C lag-1 cross SD 0.120, below half of arm A, which is 0.206) and the nonzero condition failed (arm C share of nonzero selections 0.903; J1 requires below 0.5). The label J1 is also not reached, because M(C) is 0.023, below 0.15.
3. Reliability does not return. The mean selected-coefficient r is +0.023 (paths -0.062 to +0.076) and the lag-1 retest r +0.055. The share of nonzero selections falls only to 0.903.
4. The spread that remains with the runs separate (0.12) is about six times the nominal standard error for independent rows (about 0.02, 15.27) and is of the size of the Fourier arm of 15.27 (0.135).
5. With the runs separate, the lag-1 autoregressive MCI is 0.994 to 0.997 in nearly every subject, against a median of 0.85 with the runs joined. Once the join is removed the Wiener network series are very smooth:
the previous frame predicts the next almost exactly given lags 2 to 5. That leaves little residual for the cross-path coefficients to be estimated from. This is a candidate explanation for the remaining spread
and was not tested.

**What follows.**
- The join is a major cause of the large spread and of the coefficients above 0.5 in the registered Wiener EC features. It is not the cause of the loss of reliability: the features have no session-stable
between-subject differences with the join (r -0.005) and without it (r +0.023).
- The registered H3 and H1 results stay as recorded. A join-corrected H3 would use features of the same (very low) reliability; it was not run. Any such analysis would be post hoc and would need its own specification
and hash before an outcome is read.
- The manuscript reports the join as a limitation of the registered pipeline with the figures above (departure 11 in 15.26).
- H1 (15.11, 15.18) is reported with its registered numbers and is not interpreted as evidence of the direction of any influence: its full-series input contains three run joins, the effect of joins on the Wiener coefficients is shown above, and the test was not
extended to H1. A directional claim would need a separately specified, join-corrected analysis; that analysis alone would still not validate direction, because reliability is not validity and no benchmark of direction was established in this study.
- Not tested: the Fourier arm and the raw arm with the runs separate; H1 (full-series input with three joins); the smoothness candidate of point 5. Each would need its own specification.
- The cause of the instability of the deconvolved EC features remains unidentified.
