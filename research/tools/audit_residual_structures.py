"""Small descriptive FEV1 audit; does not alter the simulation engine or protocol.

Fits the prespecified mean model under four existing joint-GEE structures and
projects common IND Pearson residual products onto covariance kernels. Kernel
projection is descriptive in-sample fitting, not a predictive model comparison.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
from scipy.optimize import minimize, minimize_scalar

RESEARCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESEARCH))
from gee_engine import Data, fit_gee, criteria, mean_variance, corr_matrix, components, FitError


def read_fev1():
    source = RESEARCH.parent / "dat/FEV1.txt"
    rows = []
    for line in source.read_text().splitlines():
        tokens = line.split()
        if len(tokens) != 6:
            continue
        try:
            rows.append([float(s) for s in tokens])
        except ValueError:
            pass
    raw = np.array(rows)
    ids = np.unique(raw[:, 0])
    sizes = [int(np.sum(raw[:, 0] == i)) for i in ids]
    assert len(ids) == 300 and len(raw) > 1000
    centers = np.array([raw[raw[:, 0] == i][0, [4, 3]] for i in ids]).mean(axis=0)
    x = np.zeros((len(ids), max(sizes), 6))
    y = np.zeros(x.shape[:2]); times = np.zeros_like(y); mask = np.zeros_like(y, dtype=bool)
    gaps = []
    for i, ident in enumerate(ids):
        part = raw[raw[:, 0] == ident]
        part = part[np.argsort(part[:, 2])]
        assert np.all(np.diff(part[:, 2]) > 0)
        assert np.allclose(part[:, 3], part[0, 3]) and np.allclose(part[:, 4], part[0, 4])
        elapsed = part[:, 2] - part[:, 4]
        n = len(part)
        x[i, :n] = np.column_stack([np.ones(n), part[:, 4] - centers[0], elapsed,
                                    elapsed**2, (part[:, 3] - centers[1])/.1,
                                    (part[:, 1] - part[:, 3])/.1])
        y[i, :n] = part[:, 5]; times[i, :n] = elapsed; mask[i, :n] = True
        gaps.extend(np.diff(elapsed))
    data = Data(x, y, times, mask)
    meta = dict(source="dat/FEV1.txt", source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                subjects=len(ids), observations=len(raw), visits_min=min(sizes), visits_max=max(sizes),
                singleton_subjects=sum(n == 1 for n in sizes), time_unit="years",
                adjacent_gap_quantiles=np.quantile(gaps, [0, .25, .5, .75, 1]).tolist(),
                gaps_over_1_5_years=int(np.sum(np.asarray(gaps)>1.5)), adjacent_pairs=len(gaps),
                mean_columns=["intercept", "baseline_age_centered", "elapsed_age", "elapsed_age_squared",
                              "baseline_height_centered_per_0.1m", "height_change_per_0.1m"],
                centers=dict(baseline_age=centers[0], baseline_height=centers[1]))
    return data, meta


def equal_cluster_bins(values, quantities, cluster_ids, edges):
    result = []
    for lower, upper in zip(edges[:-1], edges[1:]):
        use = (values >= lower) & (values < upper)
        subjects = np.unique(cluster_ids[use])
        per_cluster = [quantities[use & (cluster_ids == i)].mean() for i in subjects]
        per_cluster_x = [values[use & (cluster_ids == i)].mean() for i in subjects]
        result.append(dict(lower=float(lower), upper=float(upper), pairs_or_observations=int(use.sum()),
                           subjects=len(subjects), mean=float(np.mean(per_cluster)) if per_cluster else None,
                           mean_x=float(np.mean(per_cluster_x)) if per_cluster_x else None))
    return result


def main():
    started = time.perf_counter()
    data, meta = read_fev1()
    out = RESEARCH / "outputs/mechanism_audit_v01"
    out.mkdir(parents=True, exist_ok=True)
    reference = fit_gee(data, "IND", solver="safeguarded")
    fits, fitted_objects = {}, {}
    for structure in ["IND", "EX", "AR1", "CTAR1"]:
        try:
            fit = reference if structure == "IND" else fit_gee(data, structure, solver="safeguarded")
            fitted_objects[structure] = fit
            fits[structure] = dict(beta=fit.beta.tolist(), robust_se=np.sqrt(np.diag(fit.cov)).tolist(),
                                    alpha=float(fit.alpha), step_residual=fit.score_norm,
                                    solver=fit.solver_method, **criteria(data, fit, reference))
        except (FitError, np.linalg.LinAlgError) as exc:
            fits[structure] = dict(error=str(exc))
    mu, _, _ = mean_variance(data, reference.beta)
    residual = (data.y - mu)*data.mask
    pearson = residual / np.sqrt(reference.scale)
    pairs = data.mask[:, :, None] & data.mask[:, None, :] & np.triu(np.ones((data.y.shape[1],)*2, bool), 1)
    ci, jj, kk = np.nonzero(pairs)
    physical_gap = data.time[ci, kk] - data.time[ci, jj]
    slot_gap = kk - jj
    cross = pearson[ci, jj] * pearson[ci, kk]
    counts = np.bincount(ci, minlength=data.n)
    weights = 1/counts[ci]
    weights /= weights.sum()
    # Pair-product projection gives equal total weight to each pair-contributing subject.
    loss = lambda predicted: float(np.sum(weights*(cross-predicted)**2))
    projections = {"IND": dict(parameters=[], loss=loss(np.zeros_like(cross)), parameters_count=0)}
    ex = float(np.clip(np.sum(weights*cross), -1/(data.y.shape[1]-1)+1e-5, .98))
    projections["EX"] = dict(parameters=[ex], loss=loss(ex), parameters_count=1)
    for name, distances in [("AR1_observed_order", slot_gap), ("CTAR1_years", physical_gap)]:
        objective = lambda a: loss(a**distances)
        opt = minimize_scalar(objective, bounds=(0, .98), method="bounded", options={"xatol": 1e-10})
        alpha = min([0., float(opt.x), .98], key=objective)
        projections[name] = dict(parameters=[alpha], loss=objective(alpha), parameters_count=1)
    candidates = []
    for eta in [.05, .4, .8]:
        for log_rate in [-2., 0., 2.]:
            opt = minimize(lambda v: loss(v[0] + (1-v[0])*np.exp(-np.exp(v[1])*physical_gap)),
                           [eta, log_rate], method="L-BFGS-B", bounds=[(0, .98), (-8, 4)])
            if opt.success and np.isfinite(opt.fun):
                candidates.append(opt)
    assert candidates
    best = min(candidates, key=lambda opt: opt.fun)
    eta, rate = float(best.x[0]), float(np.exp(best.x[1]))
    projections["RI_plus_CTAR1"] = dict(parameters=[eta, rate], loss=float(best.fun), parameters_count=2,
                                        parameter_names=["persistent_fraction", "decay_rate_per_year"],
                                        transient_half_life_years=float(np.log(2)/rate))
    pair_bins = equal_cluster_bins(physical_gap, cross, ci, np.array([0, 1.5, 2.5, 4.5, 6.5, 9, 15]))
    order_bins = equal_cluster_bins(slot_gap, cross, ci, np.arange(.5, 12.5))
    oi, oj = np.nonzero(data.mask)
    mean_bins = equal_cluster_bins(data.time[oi, oj], residual[oi, oj], oi, np.array([0, 2, 4, 6, 8, 10, 15]))
    variance_bins = equal_cluster_bins(data.time[oi, oj], pearson[oi, oj]**2, oi, np.array([0, 2, 4, 6, 8, 10, 15]))
    by_phase = {}
    midpoint = (data.time[ci, jj] + data.time[ci, kk])/2
    for label, use in [("midpoint_under_4_years", midpoint < 4), ("midpoint_at_least_4_years", midpoint >= 4)]:
        by_phase[label] = equal_cluster_bins(physical_gap[use], cross[use], ci[use], np.array([0, 1.5, 2.5, 4.5, 6.5, 9, 15]))
    whitening, influence = {}, {}
    for structure, fit in fitted_objects.items():
        fitted_mu, _, _ = mean_variance(data, fit.beta)
        raw_pearson = (data.y-fitted_mu)*data.mask/np.sqrt(fit.scale)
        r = corr_matrix(data, structure, fit.alpha)
        normalized = np.linalg.solve(np.linalg.cholesky(r), raw_pearson[:, :, None])[:, :, 0]
        whitening[structure] = equal_cluster_bins(physical_gap, normalized[ci, jj]*normalized[ci, kk], ci,
                                                  np.array([0, 1.5, 2.5, 4.5, 6.5, 9, 15]))
        *_, bread, scores = components(data, fit.beta, structure, fit.alpha, fit.scale)
        one_step = scores @ np.linalg.inv(bread).T
        scaled = abs(one_step[:, 5])/np.sqrt(fit.cov[5, 5])
        influence[structure] = dict(max_absolute_one_step_cluster_contribution_in_robust_se=float(scaled.max()),
                                     note="Linearized score contribution, not an exact deletion refit or significance test.")
    # Algebra checks for the proposed kernel, independent of estimated performance.
    rng = np.random.default_rng(20261026)
    minimum_eigenvalue = 1.
    for _ in range(30):
        t = np.r_[0, np.cumsum(rng.uniform(.2, 2, 11))]
        e = rng.uniform(0, .98); r = rng.uniform(.01, 3)
        matrix = e + (1-e)*np.exp(-r*np.abs(t[:, None]-t[None, :]))
        np.testing.assert_allclose(np.diag(matrix), 1)
        minimum_eigenvalue = min(minimum_eigenvalue, float(np.linalg.eigvalsh(matrix).min()))
    assert minimum_eigenvalue > 0
    report = dict(data=meta, joint_gee_fits=fits, common_residual_scale=reference.scale,
                  diagnostic_kernel_projections=projections, actual_time_residual_product_bins=pair_bins,
                  observed_order_residual_product_bins=order_bins, residual_mean_bins=mean_bins,
                  squared_pearson_residual_bins=variance_bins,
                  residual_products_by_followup_phase=by_phase,
                  cholesky_whitened_residual_product_bins=whitening,
                  height_change_cluster_influence=influence,
                  kernel_algebra_checks=dict(random_cases=30, minimum_eigenvalue=minimum_eigenvalue),
                  limitations=["Descriptive same-data residual audit; no outer validation or final selection.",
                               "Projection parameters differ from joint-GEE nuisance estimates.",
                               "Binned quantities are mean Pearson residual products, not ordinary sample correlations.",
                               "Do not center within subject: that would remove persistent between-subject components.",
                               "No common planned visit slots supplied; discrete AR uses observed occasion order here.",
                               "More flexible kernels can reduce in-sample discrepancy without improving inference or prediction."])
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), layout="constrained")
    axes[0].plot([b["mean_x"] for b in mean_bins], [b["mean"] for b in mean_bins], "o-")
    axes[0].axhline(0, color="grey", linestyle="--", linewidth=1)
    axes[0].set(title="A  Check the mean before dependence", xlabel="Years since baseline", ylabel="Mean residual in log FEV1")
    mids = [b["mean_x"] for b in pair_bins]
    axes[1].plot(mids, [b["mean"] for b in pair_bins], "ko", label="Binned residual products")
    grid = np.linspace(float(physical_gap.min()), float(physical_gap.max()), 200)
    axes[1].plot(grid, np.full_like(grid, ex), label="EX projection")
    axes[1].plot(grid, projections["CTAR1_years"]["parameters"][0]**grid, label="CTAR1 projection")
    axes[1].plot(grid, eta+(1-eta)*np.exp(-rate*grid), label="Persistent + transient")
    for x, b in zip(mids, pair_bins):
        axes[1].annotate(f'n={b["subjects"]}', (x, b["mean"]), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=7)
    axes[1].set(title="B  Actual time gaps", xlabel="Gap in years", ylabel="Mean Pearson residual product")
    axes[1].legend(fontsize=7, loc="lower left")
    for structure in ["EX", "AR1", "CTAR1"]:
        bins = whitening.get(structure, [])
        axes[2].plot([b["mean_x"] for b in bins], [b["mean"] for b in bins], "o-", label=structure)
    axes[2].axhline(0, color="grey", linestyle="--", linewidth=1)
    axes[2].set(title="C  Remaining dependence after whitening", xlabel="Gap in years", ylabel="Mean normalized residual product")
    axes[2].legend(fontsize=8)
    fig.suptitle("FEV1 exploratory residual audit | equal subject weighting | no uncertainty bands", fontsize=11)
    fig.savefig(out / "fev1_residual_mechanisms.png", dpi=160)
    plt.close(fig)
    report["seconds"] = time.perf_counter()-started
    (out / "residual_structure_summary.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(dict(data=meta, fits=fits, projections=projections, bins=pair_bins, seconds=report["seconds"]), indent=2))


if __name__ == "__main__":
    main()
