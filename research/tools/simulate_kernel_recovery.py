"""Small Gaussian mechanism check. Independent of the main study and cohort data."""
from collections import Counter
import json

from compare_structures import (Kernel, NAMES, RESEARCH, fit_kernel, fit_gee, gls,
                                matrix, pair_data, train)
from gee_engine import Data, FitError
import numpy as np


SEED = 571024
REPETITIONS, SUBJECTS = 24, 100
SCHEDULES = {"annual": [0., 1., 2., 3., 4., 5.],
             "close_pairs": [0., .1, 2.45, 2.55, 4.9, 5.]}
TRUTHS = {"CTAR1": Kernel(0., 1., .5), "RI_CT": Kernel(.4, .6, .5),
          "CT_nugget": Kernel(0., .8, .5), "RI_CT_nugget": Kernel(.4, .4, .5)}
BETA = np.array([1., .4, -.3, .25])
ERRORS = (FitError, np.linalg.LinAlgError, ValueError, RuntimeError, FloatingPointError)


def generate(rng, times, truth):
    time = np.tile(times, (SUBJECTS, 1))
    exposure = np.broadcast_to(rng.normal(size=(SUBJECTS, 1)), time.shape)
    x = np.stack([np.ones_like(time), exposure, time/5-.5, rng.normal(size=time.shape)], axis=2)
    r = truth.predict(np.abs(time[:, :, None]-time[:, None, :]))
    ix = np.arange(len(times))
    r[:, ix, ix] = 1.
    errors = (np.linalg.cholesky(r) @ rng.normal(size=(*time.shape, 1)))[:, :, 0]
    return Data(x, x @ BETA+errors, time, np.ones_like(time, dtype=bool)), r


def excess_mse(beta, times):
    # Integrate over independent standard Gaussian cluster and visit covariates
    # for a new subject. Unit noise cancels in the excess above the oracle risk.
    d = beta-BETA
    return float(np.mean((d[0]+d[2]*(np.asarray(times)/5-.5))**2)+d[1]**2+d[3]**2)


def fit_all(data):
    try:
        return train(data)[1], {}
    except ERRORS:
        # Diagnose a failed batch by replaying exactly the same steps separately.
        # No alternate estimator or replacement dataset is used.
        try:
            ind = fit_gee(data, "IND", diagnostics=False)
            i, gap, order, cross = pair_data(data, ind)
        except ERRORS as exc:
            return {}, {name: "reference_"+type(exc).__name__ for name in NAMES}
        fits, failures = {}, {}
        for name in NAMES:
            try:
                kernel = fit_kernel(name, order if name == "AR1" else gap, cross, 1/np.bincount(i)[i])
                r = matrix(data, name, kernel)
                beta, se = gls(data, r)
                fits[name] = (kernel, beta, se, float(np.linalg.eigvalsh(r).min()))
            except ERRORS as exc:
                failures[name] = type(exc).__name__
        return fits, failures


def stats(values):
    n = len(values)
    return dict(n=n, mean=float(np.mean(values)) if n else None,
                mcse=float(np.std(values, ddof=1)/np.sqrt(n)) if n > 1 else None)


def run_cell(seed, times, truth):
    records = {name: {} for name in NAMES}
    failures = {name: Counter() for name in NAMES}
    j, k = np.triu_indices(len(times), 1)
    for rep, stream in enumerate(seed.spawn(REPETITIONS)):
        data, r_true = generate(np.random.default_rng(stream), times, truth)
        fits, failed = fit_all(data)
        for name, reason in failed.items():
            failures[name][reason] += 1
        for name, (kernel, beta, _, eigenvalue) in fits.items():
            error = matrix(data, name, kernel)[:, j, k]-r_true[:, j, k]
            corr = float(np.mean(np.mean(error**2, axis=1)))
            risk = excess_mse(beta, times)
            if not np.all(np.isfinite([corr, risk, eigenvalue])) or eigenvalue <= 0:
                failures[name]["invalid_output"] += 1
                continue
            records[name][rep] = dict(correlation_mse=corr, excess_mse=risk, **kernel.describe(name))
    out = {}
    for name, rows in records.items():
        ref = records["CTAR1"]
        common = sorted(rows.keys() & ref.keys())
        flags = Counter(label for row in rows.values() for label in row["boundary"])
        n = len(rows)
        assert n+sum(failures[name].values()) == REPETITIONS
        out[name] = dict(attempted=REPETITIONS, successful=n, failed=REPETITIONS-n,
                         failures=dict(failures[name]), boundary_counts=dict(flags),
                         boundary_rate=sum(bool(row["boundary"]) for row in rows.values())/n if n else None,
                         persistent=stats([row["persistent"] for row in rows.values()]),
                         independent=stats([row["independent"] for row in rows.values()]))
        for metric in ("correlation_mse", "excess_mse"):
            out[name][metric] = stats([row[metric] for row in rows.values()])
            out[name][metric]["minus_CTAR1"] = stats([rows[i][metric]-ref[i][metric] for i in common])
    return out


def main():
    streams = iter(np.random.SeedSequence(SEED).spawn(len(TRUTHS)*len(SCHEDULES)))
    cells = {}
    for name, truth in TRUTHS.items():
        cells[name] = {}
        for design, times in SCHEDULES.items():
            rows = run_cell(next(streams), times, truth)
            cells[name][design] = rows
            print(name, design, "failures", sum(row["failed"] for row in rows.values()),
                  "corr MSE, excess MSE, boundary rate", flush=True)
            for label, row in rows.items():
                print(label, row["correlation_mse"]["mean"], row["excess_mse"]["mean"], row["boundary_rate"])
    result = dict(seed=SEED, independent_replicates_per_cell=REPETITIONS, subjects_per_replicate=SUBJECTS,
                  schedules_years=SCHEDULES, beta=BETA.tolist(),
                  true_kernels={name: kernel.describe(name) for name, kernel in TRUTHS.items()},
                  method=[
                      "Exploratory Gaussian simulation, separate from the main study. No cohort observations used.",
                      "Independent SeedSequence substreams by truth, schedule, then repetition. Models share each dataset.",
                      "Six visits over five years. Close pairs change both the shortest gap and the distribution of other lags.",
                      "X = (1, cluster exposure, t/5-0.5, visit covariate). Independent standard normal random covariates.",
                      "Unit marginal variance. True off-diagonals a+b*exp(-0.5*gap_years), diagonal 1.",
                      "Common IND Pearson product projection, then fixed-correlation Gaussian GLS as in compare_structures.py.",
                      "Correlation MSE averages squared errors against the true off-diagonal over pairs then subjects at scheduled times.",
                      "Excess MSE is exact new-subject marginal mean error integrated over covariates and visits, excluding unit noise.",
                      "Boundary rates use successful fits. Each loss uses all its own successes. Differences use paired successes only.",
                      "MCSE is the empirical sample SD across independent replicates divided by sqrt(n). Only 24 replicates per cell.",
                      "Independent weights include the uncorrelated diagonal remainder, not necessarily instrument noise.",
                      "Annual AR1 and CTAR1 reduce to the same candidate, providing a numerical check."],
                  cells=cells)
    for rows in cells.values():
        for metric in ("correlation_mse", "excess_mse"):
            delta = rows["annual"]["AR1"][metric]["minus_CTAR1"]
            if delta["n"]:
                np.testing.assert_allclose([delta["mean"], delta["mcse"] or 0.], 0., atol=1e-12)
    out = RESEARCH/"outputs/structure_comparison_v01"
    out.mkdir(exist_ok=True, parents=True)
    (out/"synthetic_recovery.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
