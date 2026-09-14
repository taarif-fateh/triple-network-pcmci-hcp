## Addendum: QC_Issue handling for candidate subject selection (2026-09-09)

While finalizing the candidate subject list from the HCP-YA behavioral/completeness
export, I found that 139 of the 989 subjects who otherwise meet my resting-state and
behavioral completeness criteria carry an HCP QC_Issue flag (codes A-E). My original
exclusion criterion (d), "fMRI flagged for acquisition defects by the HCP team," did
not specify whether QC_Issue codes fall under it, or which ones. I'm resolving that
ambiguity now, before downloading any additional imaging data and before touching any
outcome data for these subjects, so this is a clarification, not a post-hoc fit to
results.

Decision: I will not exclude any subject from the primary analysis based on QC_Issue
alone. HCP's own documentation for codes C, D, and E (head-coil instability period /
rfMRI artifact in minimally-preprocessed data) states that the FIX-cleaned data for
these subjects is valid to use; my pipeline consumes exactly that (FIX + MSMAll
cleaned CIFTI dtseries), so these flags do not describe a defect in the data I
actually use.

Codes A and B (anatomical anomaly, FreeSurfer segmentation/surface issue) describe
structural-pipeline problems that could plausibly affect surface-based parcellation
quality, which my pipeline depends on. Rather than exclude on this basis alone, I am
adding a sensitivity analysis to my existing H6 robustness battery: H3-H5 will be
re-run excluding the 60 subjects flagged with QC_Issue code A and/or B, and both
results will be reported side by side, consistent with how I already planned to
handle the outlier-inclusion/exclusion split.

This does not change N=881 as the power target, the primary analysis, or any
hypothesis. It adds one robustness check and documents how an underspecified
exclusion criterion is being applied.
