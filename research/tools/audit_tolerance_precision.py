"""Read-only audit of stored tolerance sets and simulation precision.

Only Python's standard library is needed. No fitting or resampling is performed.
The original source and pilot outputs are never changed.
"""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import statistics
import time

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs/pilot_safeguarded_v01"
OUT = ROOT / "outputs/mechanism_audit_v01"
METHODS = {0.5: "DT_0.5SE_CIC", 1.0: "DT_1SE_CIC", 2.0: "DT_2SE_CIC"}
Z = statistics.NormalDist().inv_cdf(0.975)


def describe(values):
    values = sorted(values)
    if not values:
        return {"n": 0}
    return {"n": len(values), "mean": statistics.mean(values),
            "min": values[0], "median": statistics.median(values), "max": values[-1]}


def audit_group(records):
    result = {"replicates": len(records), "candidate_count": dict(Counter(len(r["structures"]) for r in records)),
              "methods": {}}
    for multiplier, method in METHODS.items():
        rows = [(r, {s["method"]: s for s in r["selections"]}) for r in records]
        sizes = [len(s[method]["eligible"]) for _, s in rows]
        risk_diffs = [s[method]["risk"] - s["CV"]["risk"] for _, s in rows]
        beta_sq_diffs = [s[method]["beta_error"]**2 - s["CV"]["beta_error"]**2 for _, s in rows]
        choices = Counter(s[method]["structure"] for _, s in rows)
        result["methods"][method] = {
            "multiplier": multiplier, "size_distribution": dict(Counter(sizes)),
            "mean_size": statistics.mean(sizes),
            "singletons": sizes.count(1),
            "all_candidates": sum(len(s[method]["eligible"]) == len(r["structures"]) for r, s in rows),
            "changed_from_cv": sum(s[method]["structure"] != s["CV"]["structure"] for _, s in rows),
            "same_as_unrestricted_cic": sum(s[method]["structure"] == s["CIC"]["structure"] for _, s in rows),
            "unrestricted_cic_excluded": sum(s["CIC"]["structure"] not in s[method]["eligible"] for _, s in rows),
            "selection_counts": dict(choices),
            "membership_counts": dict(Counter(c for _, s in rows for c in s[method]["eligible"])),
            "paired_test_risk_difference": {
                "mean": statistics.mean(risk_diffs), "sd": statistics.stdev(risk_diffs),
                "mcse": statistics.stdev(risk_diffs) / math.sqrt(len(risk_diffs)),
            },
            "paired_exposure_squared_error_difference": {
                "mean": statistics.mean(beta_sq_diffs), "sd": statistics.stdev(beta_sq_diffs),
                "mcse": statistics.stdev(beta_sq_diffs) / math.sqrt(len(beta_sq_diffs)),
            },
        }
    ratios, gaps, ses = [], [], []
    zero_se_nonwinner = 0
    chosen_gaps = []
    for r in records:
        selected = {s["method"]: s for s in r["selections"]}
        main = selected[METHODS[1.0]]
        for structure, gap, se in zip(r["structures"], main["gaps"], main["paired_se"]):
            if structure == main["reference"]:
                continue
            gaps.append(gap)
            ses.append(se)
            if se > 0:
                ratios.append(gap/se)
            else:
                zero_se_nonwinner += 1
        chosen_gaps.append(main["gaps"][r["structures"].index(main["structure"])])
    result["nonwinner_gap"] = describe(gaps)
    result["nonwinner_paired_se"] = describe(ses)
    result["nonwinner_gap_over_se"] = describe(ratios)
    result["nonwinner_zero_se_count"] = zero_se_nonwinner
    result["main_selected_cv_gap"] = describe(chosen_gaps)
    return result


def main():
    start = time.perf_counter()
    paths = sorted(SOURCE.glob("*/rep_*.json"))
    source_digest = hashlib.sha256()
    records = []
    for path in paths:
        raw = path.read_bytes()
        source_digest.update(path.relative_to(SOURCE).as_posix().encode())
        source_digest.update(raw)
        records.append(json.loads(raw))
    assert len(records) == 600
    assert len({(r["scenario"]["name"], r["replicate"]) for r in records}) == 600
    nested = 0
    tolerance_rule_rechecks = 0
    reference_sets = Counter()
    for r in records:
        s = {s["method"]: s for s in r["selections"]}
        a, b, c = (set(s[METHODS[k]]["eligible"]) for k in (0.5, 1.0, 2.0))
        assert a <= b <= c
        nested += 1
        for multiplier, method in METHODS.items():
            row = s[method]
            assert row["reference"] == s["CV"]["structure"]
            assert row["reference"] in row["eligible"]
            assert row["structure"] in row["eligible"]
            expected = {structure for structure, gap, se in zip(r["structures"], row["gaps"], row["paired_se"])
                        if gap <= multiplier*se + 1e-12}
            expected.add(row["reference"])
            assert expected == set(row["eligible"])
            assert abs((row["risk"]-s["CV"]["risk"]) - (row["mean_risk"]-s["CV"]["mean_risk"])) < 1e-12
            tolerance_rule_rechecks += 1
        reference_sets[s["CV"]["structure"]] += 1

    scenarios = {}
    for name in sorted({r["scenario"]["name"] for r in records}):
        part = [r for r in records if r["scenario"]["name"] == name]
        assert len(part) == 30
        scenarios[name] = audit_group(part)
        scenarios[name]["design"] = part[0]["scenario"]
        diffs = scenarios[name]["methods"][METHODS[1.0]]["paired_test_risk_difference"]
        scenarios[name]["illustrative_R_for_paired_risk_halfwidth_0p001"] = math.ceil((Z*diffs["sd"]/0.001)**2)

    precision = []
    for reps in (30, 1000, 2000, 5000, 10000):
        se = math.sqrt(0.05*0.95/reps)
        precision.append({"replicates": reps, "probability": 0.05, "mcse": se,
                          "mcse_percentage_points": 100*se,
                          "approximate_95pct_halfwidth_percentage_points": 100*Z*se,
                          "also_applies_to_coverage_probability": 0.95})
    targets = []
    for q in (0.05, 0.5):
        for halfwidth in (0.01, 0.005):
            targets.append({"planning_probability": q, "halfwidth": halfwidth,
                            "approximate_required_replicates": math.ceil(Z**2*q*(1-q)/halfwidth**2)})
    report = {
        "date": "2026-10-26", "source": str(SOURCE.relative_to(ROOT)),
        "source_replicates_sha256": source_digest.hexdigest(),
        "checks": {"replicates": len(records), "sets_nested_0p5_1_2SE": nested,
                   "tolerance_formulas_rechecked": tolerance_rule_rechecks},
        "pooled_descriptive_only": audit_group(records),
        "pooled_cv_selection_counts": dict(reference_sets), "by_scenario": scenarios,
        "interpretation": [
            "Pooled values describe implementation only; heterogeneous scenarios are not repeated samples from a single scientific setting.",
            "Eligibility is gap <= multiplier times an approximate paired SE, not evidence that the candidate meets a practical noninferiority margin.",
            "A larger SE admits more candidates at the same positive gap; noisier estimation therefore can widen this heuristic set.",
            "Overlapping CV training sets and choosing the winner from the same data prevent treating this paired SE as an exact independent-cluster standard error or the set as a confidence set.",
            "Increasing the multiplier nests eligible sets for a fixed candidate universe/reference, but adding candidates may change the reference and all gaps; those expanded-universe sets need not be nested.",
            "Selection frequencies across independent simulated datasets do not measure split instability on the SAME dataset. That requires repeated split plans or outer bootstrap with the entire selector rerun.",
            "One-percent total prediction loss can be large relative to reducible mean-prediction loss: total=1.02, irreducible=1, reducible=.02 gives a .0102 tolerance, 51% of reducible risk.",
            "No independent test-set results were used to tune a tolerance, change the primary method, or fix the simulation budget."
        ],
    }
    # A mixture of scientifically distinct scenarios is not a single estimand.
    for row in report["pooled_descriptive_only"]["methods"].values():
        row.pop("paired_test_risk_difference")
        row.pop("paired_exposure_squared_error_difference")
    planning = {
        "date": "2026-10-26", "normal_quantile": Z,
        "probability_precision": precision, "required_R_for_probability_halfwidth": targets,
        "formulas": {
            "proportion_mcse": "sqrt(q*(1-q)/R)",
            "proportion_planning_R": "ceil(z_0.975^2*q*(1-q)/h^2)",
            "paired_difference_mcse": "sd(D_1,...,D_R)/sqrt(R), D_r=metric(method,r)-metric(reference,r)",
            "paired_difference_planning_R": "ceil((z_0.975*sd(D)/h)^2)",
            "zero_failures_one_sided_95pct_upper": "1-0.05^(1/R), for independent Bernoulli outer replicates"
        },
        "zero_failures_R30_upper": 1-0.05**(1/30),
        "dimensions": {
            "outer_R": "Independent datasets per scenario; controls Monte Carlo error of reported operating characteristics, not within-fit statistical uncertainty.",
            "sample_n": "Independent subjects per simulated dataset; changes the scientific estimation problem and power.",
            "visits_T": "Measurements per subject; changes information and correlation complexity, not independent sample size in general.",
            "CV_K_and_V": "Number of folds and repeated split allocations; controls training size and split-related variability. K*V*n losses are not independent subjects.",
            "bootstrap_B": "Resamples for OOB scoring within each dataset; stabilizes that score conditional on the dataset, not outer Monte Carlo error by itself.",
            "test_n": "Independent test subjects per replicate; controls finite-test integration noise, not amount of training information."
        },
        "notes": [
            "The normal half-width formula is an approximate planning calculation, not a reliable small-R confidence interval; use Wilson/exact intervals for observed proportions where appropriate.",
            "A 30-replicate pilot gives a noisy estimate of paired-difference SD. Scenario-wise illustrative risk half-width calculations are not a selected final R.",
            "A precision-based extension rule should be specified prospectively. Do not stop when a favorable sign or significance threshold is reached.",
            "Failures and OOB draws within a replicate are correlated. Do not use 39000 fits as 39000 independent trials to compute study-level Monte Carlo error.",
            "Coverage, type-I error, rare fit failures, and paired risk differences can require different R. State the priority precision target rather than calling 1000 universally sufficient.",
            "For sd(D) estimation from the pilot, each scenario and outcome metric keeps its own scale; Gaussian risk units and binary Brier-loss units are not pooled."
        ]
    }
    OUT.mkdir(parents=True, exist_ok=True)
    for name, obj in [("tolerance_audit.json", report), ("tolerance_precision.json", planning)]:
        (OUT/name).write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"elapsed_seconds": time.perf_counter()-start, "checks": report["checks"],
                      "pooled": {m: {k: v for k, v in row.items() if k in ("size_distribution", "mean_size", "singletons", "all_candidates", "changed_from_cv", "same_as_unrestricted_cic")}
                                 for m, row in report["pooled_descriptive_only"]["methods"].items()},
                      "precision": precision, "required_R": targets}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
