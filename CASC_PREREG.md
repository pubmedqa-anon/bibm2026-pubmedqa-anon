# Pre-Registration Document — BIBM 2026 Submission (Anonymous)

> **Purpose**: This document pre-registers the experimental design, hypothesis, family partition for multiple-comparison correction, and stop-gate criteria for the CASC (Conclusion-Aware Sufficiency Calibrator) experiments. It is timestamped on OSF Anonymous View prior to running CASC code, in response to Round-2 audit Section §3.A "predeclaration of family partition lacks verifiable timestamp evidence."
>
> **Project**: Anonymous BIBM 2026 submission on biomedical maybe-class calibration.
> **Pre-registration date**: 2026-06-04 (to be confirmed by OSF timestamp at upload time)
> **Document version**: 1.0
>
> **Anonymity**: This document is double-blind compliant. No author names, institutional affiliations, or grant numbers appear. The companion repository `[ANON-REPO-URL]` is created under an alias and contains no identifying information.

---

## 1. Background and motivation

PubMedQA is a 1000-instance biomedical QA benchmark with three answer classes: yes / no / maybe. Prior work observes that LLMs systematically over-predict the maybe class when given partial evidence, but the calibration mechanism and a remediation method remain open. Our prior diagnostic experiments (sections labeled here as previously-conducted work) have established:

1. Three LLMs (closed-API 671B-class, Llama-3.1-8B, Qwen2.5-7B) occupy distinct calibration regimes (collapse / over-prediction / instruction-following failure).
2. A length-controlled causal observation: removing conclusion sentences from oracle evidence increases maybe over-prediction (paired bootstrap p<0.001) substantially more than removing equal-length non-conclusion sentences (p=0.14).
3. Two elicitation strategies (a prompt-level sufficiency gate and a behavioural-variance probe with N=10 self-consistency samples at temperature 0.7) both fail to recover instance-level maybe labels at n=153 instances. A power simulation (1000 reps, 4 epsilons, 2000 paired-bootstrap iterations) shows the observed effects (+0.017 logreg, +0.032 entropy) fall below the +0.05 detection floor (power 0% at +0.05, 1.4% at +0.10, 84.6% at +0.15).

**Open question motivating CASC**: Can a calibrated sufficiency verifier reduce maybe over-prediction (MPPR) while preserving or improving maybe-F1, when the verifier and direction prediction are decoupled?

---

## 2. CASC: experimental design (pre-declared)

### 2.1 Pipeline (3 stages)

Given a (question, evidence) pair from PubMedQA:

**Stage A — Forced binary direction**.
Prompt: "If you must answer yes or no (no maybe), which is supported by the evidence? Output only 'yes' or 'no'."
Closed API at temperature 0; deterministic across the access window subject to the closed-API noise floor (≈1.6%).

**Stage B — Sufficiency verification (dual-anchor)**.
- Anchor B1 (NLI model): A pretrained natural-language-inference model evaluates whether the evidence entails the Stage-A direction. Specific model TBD (waiting on HuggingFace verification at experiment kickoff): primary candidate is `microsoft/deberta-v3-large-mnli` (general NLI); biomedical-specific NLI models will be considered if (a) the model card is verifiable and (b) the training data does not overlap with PubMedQA.
- Anchor B2 (LLM-as-judge): A separate LLM call (same closed API) prompted with the evidence and the Stage-A claim, outputting `supported / contradicted / insufficient`.

**Stage C — Calibrated maybe gate**.
A logistic regression (and Platt-scaled / isotonic comparators) over features:
```
[forced_yes_no_confidence, verifier_B1_support_score, verifier_B2_support_label,
 yes_no_margin, conclusion_coverage, retrieval_topk, evidence_length_normalized,
 selfconsistency_entropy_if_available]
```
Outputs P(gold maybe | features). A threshold τ converts probabilities to a final {yes, no, maybe} prediction.

### 2.2 Models tested (both, before correction)

- DeepSeek-V4-Pro closed API (primary)
- Llama-3.1-8B-Instruct local fp16 greedy (open-anchor reproducibility)

### 2.3 Data splits

PubMedQA gold-test (n=1000, 110 gold maybe).
- 5-fold cross-validation on 800 instances (each fold ~22 gold maybe), used for τ calibration and model selection.
- 200 held-out blind test, used ONLY for the final reported numbers; no model parameter or threshold may be re-tuned on these 200 after first inspection.
- Calibrator selection (logreg vs Platt vs isotonic) is based on dev-fold ECE (Expected Calibration Error); the final calibrator is fixed after CV and applied as-is to the blind test.

### 2.4 Stop-gate criteria (pre-declared)

We declare in advance that the CASC experiment will be considered SUCCESSFUL on the 200-instance held-out blind test only if BOTH conditions hold:

- Maybe-F1 ≥ 0.30 (vs prior best baseline of 0.213 on direct classification, 0.143 on two-stage gate).
- MPPR within [0.7×, 2.5×] (closer to 1.0 than the 1.2× single-stage baseline; absolutely NOT ≥ 5× as in BM25-top3 baseline).

If either condition fails, we will report CASC as a negative result and switch to **Plan B (Conformal Prediction with class-conditional coverage)** as the actionable contribution, reusing the c27 self-consistency votes as nonconformity score.

### 2.5 Statistical procedures

- Paired bootstrap (n=10000, seed=42) comparing CASC vs (a) single-stage classification and (b) two-stage sufficiency gate, on accuracy / Macro-F1 / maybe-F1 / MPPR.
- TOST equivalence testing (margin ±0.03) for null contrasts where appropriate.
- Multiple-comparison correction: see Section 3 below.

---

## 3. Pre-declared family partition for multiple-comparison correction

The following 5-family partition for BH-FDR + Holm correction is fixed PRIOR to running any CASC code, and will be reported in Section VII-C(10) of the paper. New CASC tests will be added to a NEW family `F6_casc_method`, NOT injected into existing families.

### 3.1 Existing families (unchanged from c25_v2)

- **F1_main_ablation**: 4 tests
- **F2_distractor_null**: 42 tests
- **F3_retrieval_method**: 18 tests
- **F4_conclusion_intervention**: 21 tests
- **F5_scifact_crossdataset**: 15 tests (6 Llama from c16-c19 + 9 DeepSeek from c30)

Total existing: 100 tests.

### 3.2 New CASC family (pre-declared)

- **F6_casc_method**: estimated 8-12 tests, comprising:
  - CASC vs single-stage on PubMedQA (DeepSeek): Acc, Macro-F1, maybe-F1, MPPR (4 tests)
  - CASC vs two-stage gate on PubMedQA (DeepSeek): same 4 metrics (4 tests)
  - CASC vs single-stage on PubMedQA (Llama): same 4 metrics (4 tests; included only if Llama CASC is run)

The exact number of F6 tests will be FROZEN after the CASC experiment finishes but BEFORE the c25_v3 BH+Holm script is run.

### 3.3 What happens if F6 fails BH+Holm

If F6 has raw-significant cells but they do not survive Holm, we will:
1. Honestly report this in §VII-C(10), as we do for the F3 K=5 retrieval gain.
2. Position CASC as "actionable corroboration with controlled type-I error" rather than "deployable method."
3. Trigger the Plan B (Conformal) fallback ONLY if F6 also fails BH-FDR.

---

## 4. CASC pre-declared exclusion and modification policy

The following will be considered VIOLATIONS of pre-registration and will be flagged explicitly:

- Adding new features to Stage C calibrator after seeing dev-fold metrics.
- Changing the 800/200 split after first computing CASC metrics on it.
- Re-tuning τ after inspecting blind-test results.
- Re-running with different random seeds and reporting only the best.
- Substituting NLI model B1 after seeing dev-fold metrics.

The following are PERMITTED post-hoc and will be labeled as exploratory:
- Reporting additional metrics (e.g., ECE, Brier score) computed after the fact on the same predictions.
- Running CASC on Llama for cross-model robustness if not done in initial run.
- Adding new ablation rows that test individual component contributions (e.g., B1-only, B2-only).

---

## 5. Companion repository

Anonymous companion repository: `[ANON-REPO-URL]` (to be filled in before paper submission; created under alias `bibm2026-pubmedqa-anon`).

The CASC family partition (Section 3 of this document) is committed at:
- Commit: `[COMMIT-HASH]` (to be filled in after `git commit`)
- Date: 2026-06-04
- Branch: `prereg/casc-family-partition`

The `c25_v3_multiple_comparison_correction.py` script (which adds F6 to BH+Holm) will be committed AFTER CASC raw outputs are produced, with the F6 test count frozen by what was actually computed. Any modification of F6 test count after this point requires a counter-commit with a written justification.

---

## 6. OSF submission

This document and the linked anonymous GitHub repository will be uploaded to OSF (https://osf.io) under an "Anonymous View" pre-registration, providing:
- Cryptographic timestamp of this design document.
- Cryptographic timestamp of the companion repository commit.
- Public anonymous-access link for double-blind reviewers.

OSF Anonymous View URL: `[OSF-ANON-VIEW-URL]` (to be filled in after upload).

---

## 7. Timeline anchor

| Event | Date | Verifiable artifact |
|---|---|---|
| This document drafted | 2026-06-04 | Local file `handover/OSF_PREREG_CASC_2026_06_04.md` |
| Companion repo created | 2026-06-04 (planned) | GitHub repo creation timestamp |
| `prereg/casc-family-partition` branch committed | 2026-06-04 (planned) | git commit hash |
| OSF Anonymous View uploaded | 2026-06-04 (planned) | OSF DOI / public link |
| CASC raw outputs produced (W1 end) | 2026-06-12 (planned) | `outputs/c_track/c35_*` SHA-256 |
| c25_v3 BH+Holm with F6 frozen (W2 end) | 2026-06-18 (planned) | `outputs/c_track/c25_v3_*` SHA-256 |
| Paper submission | 2026-07-05 | BIBM submission system timestamp |

The chain of dated events from 2026-06-04 (this document) to 2026-07-05 (submission) provides an unbroken cryptographic trail proving family partition was fixed before correction was computed.

---

**End of pre-registration document.**
