# triple-network-pcmci-hcp

Pre-registered PCMCI analysis of triple-network (SN/FPCN/DMN) directed
connectivity and cognitive flexibility in the Human Connectome Project
(HCP) young adult sample.

## Status

- 🔒 **Frozen pipeline code** (`run_rshrf_pipeline.py`, `build_network_mapping.py`,
  `reconstruct_independent.py`, `inspect_rshrf_outputs.py`,
  `validate_actual_vs_independent.py`, `mapping/schaefer300_17network_mapping.csv`)
  checksummed in `docs/FROZEN_CHECKSUMS.txt`, frozen 2026-08-19 before OSF submission.
- 🔧 **Post-registration code** (network averaging, PCMCI, batch orchestration,
  calibration audit, candidate-list finalization) checksummed separately in
  `docs/POST_REGISTRATION_CHECKSUMS.txt`, so frozen vs. post-registration code
  stays distinguishable.
- ✅ **Pre-registration submitted and locked**: [osf.io/fz42w](https://osf.io/fz42w)
  (2026-08-21). Corrections since then (dataset identity, benchmark citation,
  split-half design, QC_Issue handling) went through OSF's official Update
  Registration feature — full history in `docs/PIPELINE_SPEC.md`.
- ⏳ **No hypothesis-relevant (outcome-linked) analysis has run.** The connectivity
  pipeline (rsHRF/Wiener deconvolution → network averaging → PCMCI) has been run on
  37 subjects with zero failures, but none of that is yet connected to behavioral
  outcomes (DCCS/Flanker/2-back) — H2–H6 haven't started. See
  `docs/PIPELINE_SPEC.md`, Section 13.
- 📋 **Candidate pool finalized**: 989 subjects meet resting-state + behavioral
  completeness criteria. QC_Issue handling is documented in
  `docs/qc_issue_decision_addendum.md`; see `docs/PIPELINE_SPEC.md`, Section 11.

## Structure

```
pipeline/   Frozen + post-registration analysis scripts (see docs/PIPELINE_SPEC.md)
mapping/    Schaefer-300 (17-Network) -> SN/FPCN/DMN parcel mapping
docs/       Pipeline specification, checksums, and deviation/addendum documents
```

## Data

This repository contains **no HCP imaging or behavioral data**, per HCP Data Use
Terms. `.gitignore` excludes all generated CIFTI/`.npy`/`.mat`/`.csv` outputs except
the parcel mapping table — this includes per-subject candidate-list files
containing behavioral scores, which are regenerated locally via
`pipeline/finalize_candidate_list.py` and never committed.

Scripts expect a local HCP data tree (not included) supplied via command-line
arguments — see individual script docstrings, e.g.:

```
py pipeline\run_rshrf_pipeline.py <SUBJECT_ID> <HCP_ROOT>
```

## Reproducibility

Every file under `pipeline/` and `mapping/` frozen before OSF submission is
checksummed in `docs/FROZEN_CHECKSUMS.txt`. Post-registration scripts are
checksummed separately in `docs/POST_REGISTRATION_CHECKSUMS.txt`. Re-run the
checksum command in `docs/PIPELINE_SPEC.md` to verify no drift has occurred.

## Validation

The rsHRF deconvolution step was independently re-implemented from scratch
(`pipeline/reconstruct_independent.py`, no rsHRF library code imported) and
cross-validated against the installed rsHRF library on HCP subject 100307 — exact
agreement (correlation = 1.0, RMSE = 0.0, 100% exact match on event/lag detection).
Full results: `docs/PIPELINE_SPEC.md`, Section 4.

## Pre-registration

Fateh, T. (2026, August 21). *Triple-Network Directed Connectivity and the
Specificity of Cognitive Flexibility.* Retrieved from
[osf.io/fz42w](https://osf.io/fz42w)

Status: submitted and locked, subsequently amended via OSF Update Registration
(see `docs/PIPELINE_SPEC.md` for the full correction history). No
hypothesis-relevant (outcome-linked) analysis had been conducted prior to
submission — see the registration's Existing Data Disclosure and Knowledge of Data
sections for full detail.

## License

MIT — see `LICENSE`.
