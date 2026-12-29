"""Mechanism audit of the original 19 failed OOB candidate fits.

Reads saved cases/traces and runs only independence/control fits plus small LPs.
Does not change the estimation engine, old pilots, or the formal solver strategy.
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
from scipy.optimize import linprog
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from design import Scenario, generate
from gee_engine import fit_gee, mean_variance, estimate_alpha, components, corr_matrix
from selection import bootstrap_indices
from run_study import clean, source_hash

OUT = ROOT / "outputs/mechanism_audit_v01"


def separation(data):
    if data.family != "binary":
        return None
    x, y = data.x[data.mask], data.y[data.mask]
    signed = (2 * y - 1)[:, None] * x
    # Complete separation is equivalent to feasibility of all signed margins >= 1.
    complete = linprog(np.zeros(x.shape[1]), A_ub=-signed, b_ub=-np.ones(len(y)),
                       bounds=[(None, None)] * x.shape[1], method="highs")
    # Bounded cone search: any positive total margin, with every margin >=0,
    # detects a nonzero weak separator. With no complete separator this is quasi.
    weak = linprog(-signed.sum(axis=0), A_ub=-signed, b_ub=np.zeros(len(y)),
                   bounds=[(-1., 1.)] * x.shape[1], method="highs")
    if complete.status not in (0, 2) or not weak.success:
        raise RuntimeError("Separation LP inconclusive")
    weak_score = float(-weak.fun)
    kind = "complete" if complete.success else "quasi_complete" if weak_score > 1e-7 else "overlap"
    return dict(classification=kind, complete_lp_status=int(complete.status),
                weak_max_total_margin=weak_score,
                scope="ordinary independence logistic design; not a theorem about joint GEE roots")


def data_info(data, indices):
    _, counts = np.unique(indices, return_counts=True)
    info = dict(n_sampled_clusters=data.n, unique_original_clusters=len(counts),
                multiplicity_effective_clusters=float(counts.sum()**2 / np.sum(counts**2)),
                multiplicity_index_definition="(sum w)^2/sum(w^2), a duplicate-weight concentration index; not an established GEE effective sample size; bootstrap pseudo-clusters remain valid resampling units",
                maximum_multiplicity=int(counts.max()), observations=int(data.mask.sum()),
                design_rank=int(np.linalg.matrix_rank(data.x[data.mask])), p=data.x.shape[-1],
                observed_design_condition=float(np.linalg.cond(data.x[data.mask])),
                time_gap_min=float(np.diff(data.time, axis=1).min()),
                separation=separation(data))
    groups = []
    for exposure in [0, 1]:
        members = data.x[:, 0, 1] == exposure
        values = data.y[members][data.mask[members]]
        row = dict(exposure=exposure, sampled_clusters=int(members.sum()), observations=len(values))
        if data.family == "binary":
            row.update(events=int(values.sum()), nonevents=int(len(values)-values.sum()),
                       all_zero_clusters=int(np.sum((data.y.sum(axis=1)==0) & members)),
                       all_one_clusters=int(np.sum((data.y.sum(axis=1)==data.mask.sum(axis=1)) & members)))
        groups.append(row)
    info["exposure_groups"] = groups
    return info


def bernoulli_bounds(mu, matrix, mask):
    a, b = mu[:, :, None], mu[:, None, :]
    sd = np.sqrt(a*(1-a)*b*(1-b))
    pairs = mask[:, :, None] & mask[:, None, :] & np.triu(np.ones(matrix.shape[1:], bool), 1)
    usable = pairs & (sd > 1e-14)
    lo = np.divide(np.maximum(0., a+b-1)-a*b, sd, out=np.zeros_like(sd), where=sd>1e-14)
    hi = np.divide(np.minimum(a,b)-a*b, sd, out=np.zeros_like(sd), where=sd>1e-14)
    amount = np.maximum(lo-matrix, matrix-hi)[usable]
    return dict(pairs_checked=int(usable.sum()), pairs_numerically_degenerate=int((pairs & ~usable).sum()),
                violating_pairs=int(np.sum(amount > 1e-7)),
                maximum_violation=float(max(0., amount.max())) if len(amount) else None,
                interpretation="pairwise Bernoulli feasibility only; working GEE covariance need not be a true joint binary law")


def state(data, structure, beta, stable=False):
    beta = np.asarray(beta)
    mu, variance, _ = mean_variance(data, beta)
    residual = (data.y-mu)*data.mask
    scale = max(float(np.sum(residual**2/variance)/(data.mask.sum()-data.x.shape[-1])), 1e-10) if data.family == "gaussian" else 1.
    z = residual / np.sqrt(variance * scale)
    product = z[:, :, None] * z[:, None, :]
    pair = data.mask[:, :, None] & data.mask[:, None, :]
    upper = pair & np.triu(np.ones(data.y.shape[1:]*2, bool), 1)
    adj = np.arange(data.y.shape[1]-1)
    raw_ex = float(product[upper].mean())
    raw_ar = float(product[:, adj, adj+1][pair[:, adj, adj+1]].mean())
    alpha, boundary = estimate_alpha(data, residual, variance, scale, structure, stable)
    matrix = corr_matrix(data, structure, alpha)
    eigen = np.linalg.eigvalsh(matrix)
    *_, bread, scores = components(data, beta, structure, alpha, scale)
    step = np.linalg.solve(bread, scores.sum(axis=0))
    result = dict(beta=beta.tolist(), alpha=alpha, boundary=boundary,
                  max_abs_beta=float(np.max(abs(beta))), score_step=float(np.max(abs(step))),
                  mean_min=float(mu[data.mask].min()), mean_max=float(mu[data.mask].max()),
                  pearson_max_abs=float(np.max(abs(z[data.mask]))),
                  pearson_second_moment=float(np.mean(z[data.mask]**2)),
                  raw_EX_pair_moment=raw_ex, raw_AR1_adjacent_moment=raw_ar,
                  correlation_eigen_min=float(eigen.min()),
                  correlation_condition_max=float(np.max(eigen[:, -1]/eigen[:, 0])),
                  bread_condition=float(np.linalg.cond(bread)),
                  scale=scale)
    if data.family == "binary":
        result.update(variance_floor_observations=int(np.sum((mu*(1-mu)<1e-9) & data.mask)),
                      wrong_extreme_predictions=int(np.sum((((mu<1e-6)&(data.y==1)) | ((mu>1-1e-6)&(data.y==0))) & data.mask)),
                      bernoulli_pair_bounds=bernoulli_bounds(mu,matrix,data.mask))
    return result


def main():
    started = time.perf_counter()
    fingerprint = source_hash()
    trace_path = ROOT / "outputs/solver_diagnosis_v01/iteration_traces.json"
    traces = json.loads(trace_path.read_text())
    lookup = {(t["scenario"], t["replicate"], t["bootstrap"], t["structure"], t["solver"]):t["trace"] for t in traces}
    identities = sorted({key[:4] for key in lookup})
    assert len(identities) == 19
    results = []
    for scenario, replicate, draw, structure in identities:
        saved = json.loads((ROOT / f"outputs/pilot_v02/{scenario}/rep_{replicate:05}.json").read_text())
        guarded = json.loads((ROOT / f"outputs/pilot_safeguarded_v01/{scenario}/rep_{replicate:05}.json").read_text())
        data = generate(Scenario(**saved["scenario"]), saved["seeds"][0])
        draws = bootstrap_indices(data.n, 20, saved["seeds"][2]+2)
        boot = data.subset(draws[draw])
        ind = fit_gee(boot, "IND", diagnostics=False)
        failed_draws = {e["rep"] for e in saved["errors"] if e["stage"]=="oob" and e["structure"]==structure}
        control_draw = next(b for b in range(20) if b not in failed_draws and len(np.setdiff1d(np.arange(data.n),np.unique(draws[b]))))
        control = data.subset(draws[control_draw])
        control_ind = fit_gee(control,"IND",diagnostics=False)
        control_joint = fit_gee(control,structure,diagnostics=False,solver="legacy")
        row = dict(scenario=scenario, replicate=replicate, bootstrap=draw, structure=structure,
                   still_failed_safeguarded=any(e["stage"]=="oob" and e["rep"]==draw and e["structure"]==structure for e in guarded["errors"]),
                   data=data_info(boot,draws[draw]),
                   independence_fit=state(boot,"IND",ind.beta),
                   independence_state=state(boot,structure,ind.beta),
                   control=dict(bootstrap=control_draw, selection="first successful same-replicate same-structure OOB draw in original pilot; descriptive control, not randomized causal comparison",
                                data=data_info(control,draws[control_draw]),
                                independence_state=state(control,structure,control_ind.beta),
                                joint_solution=state(control,structure,control_joint.beta)),
                   trajectories={})
        for method in ["damped_1.0","damped_0.5","damped_0.25"]:
            trace = lookup[(scenario,replicate,draw,structure,method)]
            extreme = max(trace, key=lambda t:t["max_beta"])
            row["trajectories"][method] = dict(n_logged_iterations=len(trace),
                 end_label="last logged pre-update state, not post-final-update",
                 last=state(boot,structure,trace[-1]["beta"]),
                 extreme_beta=state(boot,structure,extreme["beta"]),
                 first=state(boot,structure,trace[0]["beta"]),
                 logged_boundary_iterations=sum(t["boundary"] for t in trace),
                 last_10_alpha=[t["alpha"] for t in trace[-10:]],
                 last_10_step=[t["score_step"] for t in trace[-10:]])
        if structure == "CTAR1":
            row["stable_CT_at_IND"] = state(boot,structure,ind.beta,stable=True)
        results.append(row)
        print(f"Audited {scenario} rep={replicate} draw={draw} {structure}",flush=True)
    assert source_hash() == fingerprint
    binary = [r for r in results if r["data"]["separation"] is not None]
    def extrema(values):
        return dict(min=min(values),max=max(values))
    summary = dict(cases=len(results),binary_cases=len(binary),still_failed_safeguarded=sum(r["still_failed_safeguarded"] for r in results),
        rank_deficient=sum(r["data"]["design_rank"]<r["data"]["p"] for r in results),
        binary_complete_separation=sum(r["data"]["separation"]["classification"]=="complete" for r in binary),
        binary_quasi_complete_separation=sum(r["data"]["separation"]["classification"]=="quasi_complete" for r in binary),
        unique_clusters=extrema([r["data"]["unique_original_clusters"] for r in results]),
        control_unique_clusters=extrema([r["control"]["data"]["unique_original_clusters"] for r in results]),
        effective_original_clusters=extrema([r["data"]["multiplicity_effective_clusters"] for r in results]),
        multiplicity_index_definition="(sum w)^2/sum(w^2), a duplicate-weight concentration index; not an established GEE effective sample size; bootstrap pseudo-clusters remain valid resampling units",
        binary_ind_probability=extrema([r["independence_state"][k] for r in binary for k in ["mean_min","mean_max"]]),
        binary_ind_pearson_max=extrema([r["independence_state"]["pearson_max_abs"] for r in binary]),
        binary_last_unit_step_pearson_max=extrema([r["trajectories"]["damped_1.0"]["last"]["pearson_max_abs"] for r in binary]),
        binary_last_unit_step_floor_cases=sum(r["trajectories"]["damped_1.0"]["last"]["variance_floor_observations"]>0 for r in binary),
        binary_last_unit_step_positive_upper_boundary=sum(r["trajectories"]["damped_1.0"]["last"]["alpha"]==.98 for r in binary),
        binary_last_unit_step_near_positive_upper_boundary=sum(abs(r["trajectories"]["damped_1.0"]["last"]["alpha"]-.98)<1e-6 for r in binary),
        binary_last_unit_step_negative_EX_boundary=sum(r["structure"]=="EX" and r["trajectories"]["damped_1.0"]["last"]["alpha"]<-.2499 for r in binary),
        binary_last_unit_step_condition=extrema([r["trajectories"]["damped_1.0"]["last"]["bread_condition"] for r in binary]),
        binary_candidate_bread_condition_at_IND_beta=extrema([r["independence_state"]["bread_condition"] for r in binary]),
        binary_IND_bread_condition=extrema([r["independence_fit"]["bread_condition"] for r in binary]),
        binary_control_joint_condition=extrema([r["control"]["joint_solution"]["bread_condition"] for r in binary]),
        binary_control_joint_pearson_max=extrema([r["control"]["joint_solution"]["pearson_max_abs"] for r in binary]),
        binary_candidate_Frechet_violation_cases_at_IND_beta=sum(r["independence_state"]["bernoulli_pair_bounds"]["violating_pairs"]>0 for r in binary),
        binary_last_unit_step_Frechet_violation_cases=sum(r["trajectories"]["damped_1.0"]["last"]["bernoulli_pair_bounds"]["violating_pairs"]>0 for r in binary),
        binary_control_joint_Frechet_violation_cases=sum(r["control"]["joint_solution"]["bernoulli_pair_bounds"]["violating_pairs"]>0 for r in binary),
        source_sha256=fingerprint, trace_file_sha256=hashlib.sha256(trace_path.read_bytes()).hexdigest(),
        elapsed_seconds=time.perf_counter()-started,
        limitations=["19 fit identities are not 19 independent simulated datasets; shared bootstraps and controls repeat.",
          "LP separation tests concern ordinary independence logistic regression, not nonexistence of joint GEE roots.",
          "Old 500-iteration diagnostic traces illustrate feedback but are not internal logs of the safeguarded run.",
          "Control selection is deterministic/descriptive, and does not establish a causal effect of multiplicity.",
          "multiplicity_effective_clusters is only (sum w)^2/sum(w^2), a duplicate-weight concentration index, not an established GEE effective sample size.",
          "Pearson magnitude near 31622.7766 reflects the engine variance floor 1e-9; it is a numerical-protection diagnostic, not an estimate of a true residual scale.",
          "independence_state uses IND beta but the selected candidate's nuisance moment and working covariance; independence_fit uses IND working correlation itself.",
          "Bernoulli pairwise feasibility is diagnostic only: a working covariance need not correspond to a realizable joint binary distribution.",
          "No new pilot or formal simulation and no changes to estimator parameters or solver defaults."])
    OUT.mkdir(parents=True,exist_ok=True)
    for name,value in [("failure_cases.json",results),("failure_summary.json",summary)]:
        (OUT/name).write_text(json.dumps(clean(value),ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(clean(summary),ensure_ascii=False,indent=2),flush=True)


if __name__=="__main__":
    main()
