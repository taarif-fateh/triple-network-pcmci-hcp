# triple-network-pcmci-hcp

Pre-registered PCMCI analysis of triple-network (SN/FPCN/DMN) directed
connectivity and cognitive flexibility in the Human Connectome Project
(HCP) young adult sample.

## Status

- 🔒 **Pipeline frozen.** See `docs/PIPELINE_SPEC.md` for the exact frozen
  specification, parameters, and file checksums.
- ⏳ **Pre-registration not yet submitted.** No hypothesis-relevant
  (multi-subject or outcome) analysis has been run. Everything in this
  repo so far is single-subject pipeline validation.

## Structure

```
pipeline/   Frozen analysis scripts (see docs/PIPELINE_SPEC.md for freeze details)
mapping/    Schaefer-300 (17-Network) -> SN/FPCN/DMN parcel mapping
docs/       Pipeline specification and file-integrity checksums
```

## Data

This repository contains **no HCP imaging data**, per HCP Data Use Terms.
Scripts expect a local HCP data tree (not included) supplied via
command-line arguments — see individual script docstrings, e.g.:

```
py pipeline\run_rshrf_pipeline.py <SUBJECT_ID> <HCP_ROOT>
```

## Reproducibility

Every file under `pipeline/` and `mapping/` is checksummed in
`docs/FROZEN_CHECKSUMS.txt` as of the freeze date recorded in
`docs/PIPELINE_SPEC.md`. Re-run the checksum command in that file to
verify no drift has occurred since the freeze.

## Validation

The rsHRF deconvolution step was independently re-implemented from
scratch (`pipeline/reconstruct_independent.py`, no rsHRF library code
imported) and cross-validated against the installed rsHRF library on
HCP subject 100307 — exact agreement (correlation = 1.0, RMSE = 0.0,
100% exact match on event/lag detection). Full results:
`docs/PIPELINE_SPEC.md`, Section 4.

## Pre-registration

Fateh, T. (2026, August 21). *Triple-Network Directed Connectivity and the Specificity of Cognitive Flexibility.* Retrieved from [osf.io/fz42w](https://osf.io/fz42w)

Status: submitted and locked. No hypothesis-relevant (multi-subject or outcome) analysis had been conducted prior to submission — see the registration's Existing Data Disclosure and Knowledge of Data sections for full detail.

## License

MIT — see `LICENSE`.
