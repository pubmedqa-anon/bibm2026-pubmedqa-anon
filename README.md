# BIBM 2026 Anonymous Companion Repository

This is the anonymous companion repository for a double-blind submission to IEEE BIBM 2026 on biomedical maybe-class calibration in PubMedQA.

**Anonymity statement.** No author names, institutional affiliations, or grant numbers appear in this repository. All commits are signed with the GitHub-issued no-reply alias. This repository is published under the Anonymous View pre-registration on OSF.

## Purpose

This repository serves as a verifiable timestamp anchor for:

1. **Pre-registration of the multiple-comparison correction family partition** (5 families × 100 tests). The partition was fixed in `c25_v2_multiple_comparison_correction.py` BEFORE the BH-FDR + Holm correction was computed, and BEFORE any new CASC tests were added. The commit hash of this repository's first commit serves as cryptographic evidence of "fixed before correction."

2. **Pre-registration of the CASC (Conclusion-Aware Sufficiency Calibrator) experimental design**, including the 5-fold cross-validation split, dual-anchor verifier (NLI model + LLM-as-judge), stop-gate criteria (maybe-F1 ≥ 0.30, MPPR ∈ [0.7×, 2.5×]), and Plan B fallback to Conformal Prediction. See `CASC_PREREG.md` for the full design document.

3. **Canonical artifact manifest** mapping every quantitative claim in the paper to a single source-of-truth file with SHA-256 hash. See `canonical_artifact_manifest.json`.

## Files

| File | Purpose |
|---|---|
| `CASC_PREREG.md` | Full pre-registration document for CASC and family partition |
| `c25_v2_multiple_comparison_correction.py` | The BH-FDR + Holm correction script. Family partition (F1 main_ablation, F2 distractor_null, F3 retrieval_method, F4 conclusion_intervention, F5 scifact_crossdataset) is hard-coded here. |
| `c25_v2_correction_report_v2.json` | Output of the script: 100 tests in 5 families, BH-FDR + Holm decisions per cell. |
| `canonical_artifact_manifest.json` | 52 entries mapping each paper claim to a source-of-truth file with SHA-256 |

## Verifiable timeline

| Event | When | Evidence |
|---|---|---|
| Pre-registration document drafted | 2026-06-04 | `CASC_PREREG.md` content |
| Family partition committed to this repo | 2026-06-04 | Initial commit hash (visible in repo's commit log) |
| OSF Anonymous Pre-Registration uploaded | 2026-06-04 | OSF DOI (linked from the paper's supplementary) |
| CASC raw outputs scheduled | 2026-06-12 | (future commit) |
| Final correction with F6 CASC family | 2026-06-18 | (future commit) |
| Paper submission | 2026-07-05 | BIBM submission system |

## License

No license — this repository is published for double-blind reviewer verification only. Reuse of the contents requires the authors' permission, which can be requested after the review process via the BIBM PC.
