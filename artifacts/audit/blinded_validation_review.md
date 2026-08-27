# Result-blinded validation review

Status: method-design advice, not an assessment of observed results.

The internal reviewer was given only this design: eight paired donors, raw-count donor-condition pseudobulk, a donor-fixed-effect PyDESeq2 primary model, and a paired log2(CPM + 0.5) t-test secondary model. The reviewer was explicitly instructed not to read the workspace, reference outputs, correlations, overlaps, or DEG counts.

The review recommended:

- use global signed-effect Spearman correlation and explicit sign-disagreement diagnostics;
- report overlap over several rank depths and directions rather than making a single top-100 Jaccard a hard gate;
- run leave-one-donor-out sensitivity to detect one-donor dependence;
- do not require equal p-values or equal DEG counts across different variance models;
- preserve the original preregistered outcome and label later changes exploratory/developmental;
- use within-donor label swaps for a future fully confirmatory calibration, with all details locked before seeing those results.

This review is the methodological basis for `reference_protocol_v2.json`. It does not erase the v1 rejection, and v2 is explicitly a public-data development validation.
