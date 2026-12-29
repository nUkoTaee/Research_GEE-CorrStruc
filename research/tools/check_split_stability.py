"""Sensitivity to subject-fold assignment, conditional on the same FEV1 sample."""
import json

from compare_structures import NAMES, RESEARCH, SEED, compare, read_fev1
import numpy as np


OUTPUT = RESEARCH/"outputs/structure_comparison_v01"
METRICS = ("subject_mse", "pair_product_loss")
CONTRASTS = (("RI_CT", "EX"), ("RI_CT", "CTAR1"),
             ("RI_CT_nugget", "RI_CT"), ("AR1", "CTAR1"),
             ("CT_nugget", "CTAR1"), ("RI_CT_nugget", "CT_nugget"))


def summarize(results):
    """Reduce scores after pooling held-out subjects within each repetition."""
    for result in results:
        if result["subjects"] != sum(result["held_out_subjects_per_fold"]):
            raise ValueError("incomplete subject coverage")
        if result["subjects_with_pairs"] != sum(result["held_out_subjects_with_pairs_per_fold"]):
            raise ValueError("incomplete pair-contributor coverage")
    models, contrasts = {}, {}
    for name in NAMES:
        rows = [result["models"][name] for result in results]
        fits = [p for row in rows for p in row["training_parameters"]]
        labels = sorted({label for fit in fits for label in fit["boundary"]})
        if len(fits) != sum(result["folds"] for result in results):
            raise ValueError("incomplete fits")
        models[name] = dict(
            training_fits=len(fits),
            any_boundary_proportion=float(np.mean([bool(f["boundary"]) for f in fits])),
            boundary_counts={label: sum(label in f["boundary"] for f in fits) for label in labels},
            **{metric: dict(mean=float(np.mean([row[metric] for row in rows])),
                            by_split=[row[metric] for row in rows]) for metric in METRICS})
    for a, b in CONTRASTS:
        contrast = {}
        for metric in METRICS:
            delta = np.subtract(models[a][metric]["by_split"], models[b][metric]["by_split"])
            # Check that differences of pooled risks agree with paired calculations.
            paired = [r["models"][a]["differences"][b][metric]["mean"] for r in results]
            np.testing.assert_allclose(delta, paired, atol=1e-12, rtol=1e-9)
            contrast[metric] = dict(mean=float(delta.mean()), min=float(delta.min()), max=float(delta.max()),
                                    lower=int((delta < 0).sum()), equal=int((delta == 0).sum()),
                                    higher=int((delta > 0).sum()), by_split=delta.tolist())
        contrasts[f"{a}_minus_{b}"] = contrast
    return dict(seeds=[r["seed"] for r in results], folds=5, repetitions=len(results),
                subjects=results[0]["subjects"], subjects_with_pairs=results[0]["subjects_with_pairs"],
                method=[
                    "Same cohort and estimation procedure as comparison.json, varying only the 5-fold partition.",
                    "CT_nugget is a post hoc restriction motivated by the original six models on these same splits.",
                    "The first seed reproduces the original split and counts once. Lists follow the seed order.",
                    "Each split pools held-out subject means, excluding singletons only for pair loss.",
                    "Lower counts splits where the first model had lower loss than the second.",
                    "Boundary proportions divide flagged training fits by the total number of training fits per model.",
                    "Repeated partitions overlap. Counts describe split sensitivity, not independent samples or tests."],
                models=models, paired_differences=contrasts)


def main():
    if not (RESEARCH.parent/"dat/FEV1.txt").is_file():
        raise SystemExit("Supply the authorized local dat/FEV1.txt to rerun this analysis.")
    data, meta = read_fev1()
    results = []
    # Recompute the first split rather than mixing a stale cached fit into new runs.
    for seed in range(SEED, SEED+20):
        result = compare(data, seed=seed)
        if seed == SEED and (OUTPUT/"comparison.json").is_file():
            original = json.loads((OUTPUT/"comparison.json").read_text(encoding="utf-8"))
            if original["source_sha256"] != meta["source_sha256"] or original["seed"] != seed:
                raise ValueError("Incompatible reference run")
            for name in NAMES:
                for metric in METRICS:
                    np.testing.assert_allclose(result["models"][name][metric],
                                               original["models"][name][metric], atol=1e-9, rtol=1e-7)
        results.append(result)
        print(f"Processed {len(results)}/20 partitions", flush=True)
    summary = summarize(results)
    summary.update(source_sha256=meta["source_sha256"], observations=meta["observations"])
    OUTPUT.mkdir(exist_ok=True, parents=True)
    (OUTPUT/"split_stability.json").write_text(json.dumps(summary, allow_nan=False, indent=2)+"\n", encoding="utf-8")
    for name, row in summary["models"].items():
        print(name, [row[metric]["mean"] for metric in METRICS], row["boundary_counts"])
    for key, row in summary["paired_differences"].items():
        print(key, [{k: v for k, v in row[metric].items() if k != "by_split"} for metric in METRICS])


if __name__ == "__main__":
    main()
