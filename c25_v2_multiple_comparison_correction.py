#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
c25_v2_multiple_comparison_correction.py

P15/P16 audit fix for the BIBM conference revision (2026-06-03).

Why v2
------
Round-2 GPT audit (重大问题 1) flagged that c25 v1's 91-test correction set
EXCLUDED the new DeepSeek-SciFact replication (c30 paired bootstrap p-values
+ c31 TOST equivalence). The fix: re-run BH-FDR + Holm including c30's 9 new
p-values, so the F5_scifact_crossdataset family covers BOTH the original Llama
(degenerate-regime) E3 tests AND the new DeepSeek (non-degenerate) replication.

The c31 TOST equivalence test is conceptually NOT a paired-bootstrap p-value
test — it is an equivalence procedure on 90% CI vs ±0.03 margin. We record its
decision in the report metadata for transparency but do NOT inject it into the
BH/Holm pool (mixing two-sided null tests with TOST equivalence inflates the
denominator unfairly). The TOST result is reported separately as a hard-coded
DECISION block at the family head.

What changes vs v1
------------------
1. New extractor `_x_scifact_deepseek_paired` reads c30 9 p-values.
2. F5_scifact_crossdataset now contains:
   - 6 Llama tests (from c16_c19 group=E3, unchanged)
   - 9 DeepSeek tests (from c30, NEW)
   = 15 tests total.
3. Family description updated; TOST equivalence decision recorded at head of
   F5 family.
4. Output goes to a new directory so v1 stays as the historical record.

All other families are unchanged so existing paper text stays valid.
"""

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT_C = ROOT / "outputs" / "c_track"
OUT_DIR = OUT_C / "c25_v2_multiple_comparison_correction"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _load(rel_path):
    with open(ROOT / rel_path, "r", encoding="utf-8") as f:
        return json.load(f)


def _holm(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    p_sorted = p[order]
    adj_sorted = np.empty(m, dtype=float)
    running_max = 0.0
    for i in range(m):
        val = min((m - i) * p_sorted[i], 1.0)
        running_max = max(running_max, val)
        adj_sorted[i] = running_max
    adj = np.empty(m, dtype=float)
    adj[order] = adj_sorted
    return adj


def _bh(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    p_sorted = p[order]
    adj_sorted = np.empty(m, dtype=float)
    running_min = 1.0
    for i in range(m - 1, -1, -1):
        rank = i + 1
        val = min((m / rank) * p_sorted[i], 1.0)
        running_min = min(running_min, val)
        adj_sorted[i] = running_min
    adj = np.empty(m, dtype=float)
    adj[order] = adj_sorted
    return adj


# -- Existing extractors copied verbatim from c25 v1 --
def _x_main_ablation(j):
    out = []
    tests = j["tests"]
    for key in ("single_vs_twostage_accuracy", "single_vs_twostage_macro_f1"):
        if key in tests:
            t = tests[key]
            out.append({"comparison": "single_vs_twostage",
                        "metric": t["metric"], "p": t["p_value"]})
    for r in tests.get("evidence_ablation", []):
        out.append({"comparison": r["test"], "metric": r["metric"], "p": r["p_value"]})
    return out


def _x_pairs(j):
    out = []
    for c in j["comparisons"]:
        lab = f'{c["label_a"]}_vs_{c["label_b"]}'
        for met, pv in c["p_two_sided"].items():
            out.append({"comparison": lab, "metric": met, "p": pv})
    return out


def _x_distractor_null_deepseek(j):
    return [{"comparison": "oracle_vs_distractor", "metric": met, "p": pv}
            for met, pv in j["paired_bootstrap_p_two_sided"].items()]


def _x_distractor_null_llama(j):
    return [{"comparison": "llama_oracle_vs_distractor", "metric": met, "p": pv}
            for met, pv in j["paired_bootstrap_p_two_sided"].items()]


def _x_c16_c19(j):
    buckets = {}
    for c in j["comparisons"]:
        grp = c.get("group", "UNK")
        lab = f'{c["label_a"]}_vs_{c["label_b"]}'
        for met, pv in c["p_two_sided"].items():
            buckets.setdefault(grp, []).append(
                {"comparison": f"{grp}:{lab}", "metric": met, "p": pv}
            )
    return buckets


# -- NEW v2 extractor: DeepSeek SciFact paired bootstrap --
def _x_scifact_deepseek_paired(j):
    """c30 SciFact-DeepSeek paired bootstrap: 3 comparisons x 3 metrics = 9 p-values."""
    out = []
    for c in j["comparisons"]:
        lab = f'DEEPSEEK_SCIFACT:{c["label_a"]}_vs_{c["label_b"]}'
        for met, pv in c["p_two_sided"].items():
            out.append({"comparison": lab, "metric": met, "p": pv})
    return out


SOURCES = [
    ("F1_main_ablation",
     "outputs/c_track/c10_statistical_tests/c10_paired_bootstrap_report.json",
     _x_main_ablation),
    ("F4_conclusion_intervention",
     "outputs/c_track/c20_deepseek_conclusion_intervention/c20_deepseek_e4_bootstrap.json",
     _x_pairs),
    ("F4_conclusion_intervention",
     "outputs/c_track/c20_deepseek_conclusion_intervention/c20_length_confound_bootstrap.json",
     _x_pairs),
    ("F2_distractor_null",
     "outputs/c_track/c21_deepseek_distractor_sweep/c21_deepseek_e2_bootstrap.json",
     _x_pairs),
    ("F3_retrieval_method",
     "outputs/c_track/c22_conclusion_aware_retrieval/c22_retrieval_bootstrap.json",
     _x_pairs),
    ("F3_retrieval_method",
     "outputs/c_track/c22_conclusion_aware_retrieval/c22_topk5_bootstrap.json",
     _x_pairs),
    ("F2_distractor_null",
     "outputs/c_track/c14_oracle_distractor/oracle_vs_distractor_bootstrap.json",
     _x_distractor_null_deepseek),
    ("F2_distractor_null",
     "outputs/c_track/c15_llama_oracle_distractor/llama_oracle_vs_distractor_bootstrap.json",
     _x_distractor_null_llama),
    # NEW v2 entry: DeepSeek SciFact paired bootstrap (9 p-values)
    ("F5_scifact_crossdataset",
     "outputs/c_track/c24_deepseek_scifact/scifact_paired_bootstrap.json",
     _x_scifact_deepseek_paired),
]

C16_C19_PATH = "outputs/c_track/c16_c19_results/c16_c19_bootstrap.json"
C16_C19_GROUP_TO_FAMILY = {
    "E2": "F2_distractor_null",
    "E3": "F5_scifact_crossdataset",
    "E4": "F4_conclusion_intervention",
}

FAMILY_DESCRIPTIONS = {
    "F1_main_ablation":
        "Main evidence-ablation effects (oracle vs BM25-top3 vs question-only), DeepSeek. Table II.",
    "F2_distractor_null":
        "Noise-robustness NULL claims: distractor sweeps (DeepSeek E2 + Llama E2) and "
        "oracle-vs-distractor (DeepSeek C14, Llama C15).",
    "F3_retrieval_method":
        "Conclusion-aware retrieval method claims: C22 K=3 dose-response + K=5 equal-budget.",
    "F4_conclusion_intervention":
        "Conclusion-sentence causal intervention (E4 DeepSeek remove/restore, length-matched "
        "control, Llama replication). The paper's strongest causal evidence.",
    "F5_scifact_crossdataset":
        "SciFact cross-dataset replication. Now spans BOTH the original Llama (degenerate "
        "regime, c16_c19 group=E3) AND the new DeepSeek (non-degenerate, c30 paired bootstrap). "
        "TOST equivalence (c31, oracle vs oracle+distractor, +-0.03 margin) is a separate "
        "equivalence test reported at the family head, not pooled into BH/Holm.",
}

# c31 TOST decision (read once and stored in report meta)
TOST_PATH = "outputs/c_track/c24_deepseek_scifact/scifact_noise_null_tost.json"


def main():
    families = {}
    for family, rel, extractor in SOURCES:
        j = _load(rel)
        for t in extractor(j):
            t["source"] = rel
            t["family"] = family
            families.setdefault(family, []).append(t)

    jc = _load(C16_C19_PATH)
    for grp, tests in _x_c16_c19(jc).items():
        fam = C16_C19_GROUP_TO_FAMILY.get(grp, f"F_UNROUTED_{grp}")
        for t in tests:
            t["source"] = C16_C19_PATH
            t["family"] = fam
            families.setdefault(fam, []).append(t)

    # TOST equivalence decision (recorded, not pooled)
    tost_j = _load(TOST_PATH)
    tost_block = {
        "experiment": "c31_scifact_noise_null_tost",
        "comparison": "deepseek_scifact: oracle vs oracle_distractor",
        "margin": tost_j["meta"]["equivalence_margin"],
        "ci90_diff_oracle_minus_distractor": tost_j["ci_90_diff_oracle_minus_distractor"],
        "decision": tost_j["tost_equivalence_decision"],
        "note": "TOST is an equivalence procedure (one-sided pair). Its decision is whether "
                "the 90%% CI of (oracle-distractor) lies entirely within +-margin. We record "
                "this here for transparency and do NOT inject TOST into the BH/Holm pool — "
                "mixing two-sided null tests with one-sided equivalence tests is inappropriate.",
    }

    report = {
        "note": "v2: BH-FDR + Holm correction within pre-registered families. F5 now "
                "includes both Llama (degenerate) and DeepSeek (non-degenerate) SciFact "
                "p-values. TOST equivalence (c31) reported separately at family head.",
        "alpha": 0.05,
        "tost_equivalence_supplementary": tost_block,
        "families": {},
    }

    for family, tests in families.items():
        pvals = [t["p"] for t in tests]
        holm = _holm(pvals)
        bh = _bh(pvals)
        rows = []
        for t, ph, pb in zip(tests, holm, bh):
            rows.append({
                "comparison": t["comparison"],
                "metric": t["metric"],
                "p_raw": round(float(t["p"]), 6),
                "p_holm": round(float(ph), 6),
                "p_bh": round(float(pb), 6),
                "raw_sig_005": bool(t["p"] < 0.05),
                "survives_holm_005": bool(ph < 0.05),
                "survives_bh_005": bool(pb < 0.05),
                "source": t["source"],
            })
        rows.sort(key=lambda r: r["p_raw"])
        report["families"][family] = {
            "description": FAMILY_DESCRIPTIONS.get(family, ""),
            "n_tests": len(rows),
            "n_raw_sig": sum(r["raw_sig_005"] for r in rows),
            "n_survives_holm": sum(r["survives_holm_005"] for r in rows),
            "n_survives_bh": sum(r["survives_bh_005"] for r in rows),
            "tests": rows,
        }

    jpath = OUT_DIR / "correction_report_v2.json"
    with open(jpath, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    md = ["# Multiple-Comparison Correction Report (v2)\n",
          f"alpha = {report['alpha']}.  Holm = FWER (strict); BH = Benjamini-Hochberg FDR.\n",
          f"v2 difference: F5_scifact_crossdataset now ALSO includes 9 DeepSeek p-values "
          "from c30 paired bootstrap. TOST (c31) reported separately.\n",
          "\n## TOST equivalence (c31, supplementary, NOT pooled into BH/Holm)\n",
          f"- comparison: {tost_block['comparison']}",
          f"- margin: ±{tost_block['margin']}",
          f"- accuracy 90% CI: {tost_block['ci90_diff_oracle_minus_distractor']['accuracy']}  "
          f"→ equivalent: {tost_block['decision']['accuracy']['equivalent']}",
          f"- macro_f1 90% CI: {tost_block['ci90_diff_oracle_minus_distractor']['macro_f1']}  "
          f"→ equivalent: {tost_block['decision']['macro_f1']['equivalent']}\n"]
    for family, fd in report["families"].items():
        md.append(f"\n## {family}\n_{fd['description']}_\n")
        md.append(f"- tests: {fd['n_tests']}  |  raw sig@.05: {fd['n_raw_sig']}  "
                  f"|  survive Holm: {fd['n_survives_holm']}  |  survive BH: {fd['n_survives_bh']}\n")
        md.append("| comparison | metric | p_raw | p_holm | p_BH | BH<.05 |")
        md.append("|---|---|---:|---:|---:|:--:|")
        for r in fd["tests"]:
            mark = "OK" if r["survives_bh_005"] else "--"
            md.append(f"| {r['comparison']} | {r['metric']} | "
                      f"{r['p_raw']:.4f} | {r['p_holm']:.4f} | {r['p_bh']:.4f} | {mark} |")
        md.append("")
    mpath = OUT_DIR / "correction_report_v2.md"
    with open(mpath, "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print("=" * 70)
    print("MULTIPLE-COMPARISON CORRECTION SUMMARY (v2)")
    print("=" * 70)
    total = 0
    for family, fd in report["families"].items():
        total += fd["n_tests"]
        print(f"\n[{family}]  ({fd['n_tests']} tests)")
        print(f"  raw sig@.05 : {fd['n_raw_sig']}")
        print(f"  survive Holm: {fd['n_survives_holm']}")
        print(f"  survive BH  : {fd['n_survives_bh']}")
        for r in fd["tests"]:
            if r["raw_sig_005"] and not r["survives_bh_005"]:
                print(f"    FLIPS under BH: {r['comparison']} [{r['metric']}] "
                      f"p_raw={r['p_raw']:.4f} -> p_BH={r['p_bh']:.4f}")
    print(f"\nTOTAL tests across families: {total}")
    print(f"\nWrote:\n  {jpath}\n  {mpath}")


if __name__ == "__main__":
    main()
