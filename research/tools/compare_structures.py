"""Exploratory, subject-held-out Gaussian GEE comparison on the local FEV1 data.

All correlations use a common independence fit, then stay fixed for GLS.
No result here changes the locked simulation engine or its candidate list.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"
from dataclasses import dataclass
import json

import numpy as np
from scipy.optimize import minimize_scalar

from audit_residual_structures import RESEARCH, read_fev1, equal_cluster_bins
from gee_engine import fit_gee, cluster_losses


SEED = 20261026
NAMES = ("IND", "EX", "AR1", "CTAR1", "RI_CT", "RI_CT_nugget", "CT_nugget")
MIN_RATE, MAX_RATE = -np.log(.98), 32.


@dataclass(frozen=True)
class Kernel:
    # For distinct observations, r(d) = a + b * exp(-rate*d).
    # The remaining variance 1-a-b belongs to independent measurement noise.
    a: float = 0.
    b: float = 0.
    rate: float | None = None

    def predict(self, gap):
        if self.rate is None:
            return np.full_like(gap, self.a, dtype=float)
        return self.a + self.b * np.exp(-self.rate * gap)

    def describe(self, name):
        boundary = []
        nugget = max(0., 1-self.a-self.b)
        if name in ("EX", "RI_CT", "RI_CT_nugget"):
            if self.a <= 1e-7:
                boundary.append("zero_persistent")
            if self.a >= .98-1e-7:
                boundary.append("persistent_cap")
        if name in ("RI_CT_nugget", "CT_nugget") and nugget <= 1e-7:
            boundary.append("zero_nugget")
        if name not in ("IND", "EX"):
            if self.rate is None:
                boundary.append("no_transient_decay_unidentified")
            elif np.isclose(self.rate, MIN_RATE) or np.isclose(self.rate, MAX_RATE):
                boundary.append("rate_bound")
        return dict(persistent=self.a, transient=self.b, independent=nugget,
                    rate=self.rate, rate_unit="per_visit" if name == "AR1" else "per_year",
                    boundary=boundary)


def pair_data(data, ind):
    mask = data.mask
    i, j, k = np.nonzero(mask[:, :, None] & mask[:, None, :] &
                         np.triu(np.ones((mask.shape[1],)*2, bool), 1))
    gap = data.time[i, k]-data.time[i, j]
    if not len(i) or np.any(gap <= 0):
        raise ValueError("Need distinct chronological observations and at least one pair")
    order = np.cumsum(mask, axis=1)
    z = (data.y-data.x @ ind.beta)/np.sqrt(ind.scale)
    return i, gap, order[i, k]-order[i, j], z[i, j]*z[i, k]


def fit_kernel(name, gap, cross, weights):
    """Profile the convex weight problem on each face, then search log rates."""
    if name not in NAMES:
        raise ValueError(name)
    if name == "IND":
        return Kernel()
    w = weights / weights.sum()
    mean = float(w @ cross)
    ex = Kernel(float(np.clip(mean, 0, .98)))
    if name == "EX":
        return ex
    def loss(kernel):
        return float(w @ ((cross-kernel.predict(gap))**2))

    def profile(log_rate):
        rate = float(np.exp(log_rate))
        e = np.exp(-rate*gap)
        if name in ("AR1", "CTAR1"):
            candidate = Kernel(0., 1., rate)
            return loss(candidate), candidate
        if name == "CT_nugget":
            # Post hoc restriction a=0. For every rate, project onto the
            # interval 0<=b<=1. At b=0 the rate is unidentified.
            ee = (w*e) @ e
            b = float(np.clip((w*e) @ cross/ee, 0., 1.)) if ee > 1e-25 else 0.
            candidate = Kernel(0., b, rate) if b > 0 else Kernel()
            return loss(candidate), candidate
        # Face a+b=1. The upper bound on a keeps the matrix nonsingular.
        h = 1-e
        a = float(np.clip((w*h) @ (cross-e) / ((w*h) @ h), 0., .98))
        options = [Kernel(a, 1-a, rate)]
        if name == "RI_CT_nugget":
            # Other faces: b=0, a=0, a=.98, then the unconstrained interior.
            options.append(ex)
            ee = (w*e) @ e
            if ee > 1e-25:
                for a in (0., .98):
                    b = float(np.clip((w*e) @ (cross-a)/ee, 0., 1-a))
                    if b > 0:
                        options.append(Kernel(a, b, rate))
            center = e-w @ e
            denom = (w*center) @ center
            if denom > 1e-25:
                b = float((w*center) @ (cross-mean)/denom)
                a = float(mean-b*(w @ e))
                if 0 <= a <= .98 and 0 < b <= 1-a:
                    options.append(Kernel(a, b, rate))
        candidate = min(options, key=loss)
        return loss(candidate), candidate

    # Infinite-rate limit with strictly positive gaps: EX or IND.
    limit = ex if name.startswith("RI_") else Kernel()
    grid = np.linspace(np.log(MIN_RATE), np.log(MAX_RATE), 65)
    search = [profile(x) for x in grid]
    candidates = [(loss(limit), limit), *search]
    for i in range(1, len(grid)-1):
        if search[i][0] <= search[i-1][0] and search[i][0] < search[i+1][0]:
            opt = minimize_scalar(lambda x: profile(x)[0], bounds=(grid[i-1], grid[i+1]),
                                  method="bounded", options={"xatol": 1e-9})
            if not opt.success:
                raise RuntimeError(opt.message)
            candidates.append(profile(opt.x))
    return min(candidates, key=lambda item: item[0])[1]


def matrix(data, name, kernel):
    t = np.cumsum(data.mask, axis=1) if name == "AR1" else data.time
    result = kernel.predict(np.abs(t[:, :, None]-t[:, None, :]))
    result *= data.mask[:, :, None] & data.mask[:, None, :]
    ix = np.arange(t.shape[1])
    result[:, ix, ix] = 1.
    return result


def gls(data, r):
    """Fixed-correlation Gaussian GEE and uncorrected cluster sandwich."""
    if data.family != "gaussian":
        raise ValueError("Gaussian identity model required")
    x = data.x * data.mask[:, :, None]
    y = data.y * data.mask
    chol = np.linalg.cholesky(r)
    xw = np.linalg.solve(chol, x)
    yw = np.linalg.solve(chol, y[:, :, None])
    xt = xw.transpose(0, 2, 1)
    bread = (xt @ xw).sum(axis=0)
    if np.linalg.cond(bread) > 1e12:
        raise ValueError("Ill-conditioned GLS")
    beta = np.linalg.solve(bread, (xt @ yw).sum(axis=0))[:, 0]
    scores = (xt @ (yw-(xw @ beta)[:, :, None]))[:, :, 0]
    influence = np.linalg.solve(bread, scores.T)
    return beta, np.linalg.norm(influence, axis=1)


def train(data):
    ind = fit_gee(data, "IND", diagnostics=False)
    i, gap, order, cross = pair_data(data, ind)
    w = 1/np.bincount(i)[i]
    fits = {}
    for name in NAMES:
        kernel = fit_kernel(name, order if name == "AR1" else gap, cross, w)
        r = matrix(data, name, kernel)
        beta, se = gls(data, r)
        fits[name] = (kernel, beta, se, float(np.linalg.eigvalsh(r).min()))
    return ind, fits


def compare(data, seed=SEED, folds=5):
    """No subject appears in both sides of any fold. Return aggregates only."""
    held_out = np.array_split(np.random.default_rng(seed).permutation(data.n), folds)
    means = {name: [] for name in NAMES}
    pairs = {name: [] for name in NAMES}
    checks = {name: [] for name in NAMES}
    params = {name: [] for name in NAMES}
    for test in held_out:
        tr = data.subset(np.setdiff1d(np.arange(data.n), test))
        va = data.subset(test)
        # Remove global centering inherited from the reader by applying the
        # training-only center to both subsets. The intercept absorbs this shift.
        for j in (1, 4):
            shift = tr.x[:, 0, j].mean()
            for part in (tr, va):
                part.x[:, :, j] -= shift*part.mask
        ind, fits = train(tr)
        i, gap, order, cross = pair_data(va, ind)
        counts = np.bincount(i)
        use = counts > 0
        for name, (kernel, beta, _, minimum) in fits.items():
            means[name].append(cluster_losses(va, beta))
            delta = cross-kernel.predict(order if name == "AR1" else gap)
            pairs[name].append(np.bincount(i, weights=delta**2)[use]/counts[use])
            checks[name].append((gap, delta, test[i]))
            params[name].append(dict(**kernel.describe(name), min_eigenvalue=minimum))
    _, all_fits = train(data)
    def paired(losses, name, ref):
        diff = [a-b for a, b in zip(losses[name], losses[ref])]
        return dict(mean=float(np.concatenate(diff).mean()),
                    by_fold=[float(d.mean()) for d in diff])
    summary = {}
    for name, (kernel, beta, se, minimum) in all_fits.items():
        gap, delta, subjects = (np.concatenate(xs) for xs in zip(*checks[name]))
        bins = equal_cluster_bins(gap, delta, subjects, np.array([0, 1.5, 2.5, 4.5, 6.5, 9, 15]))
        summary[name] = dict(
            subject_mse=float(np.concatenate(means[name]).mean()),
            pair_product_loss=float(np.concatenate(pairs[name]).mean()),
            differences={ref: dict(subject_mse=paired(means, name, ref),
                                   pair_product_loss=paired(pairs, name, ref))
                         for ref in ("EX", "CTAR1", "RI_CT", "CT_nugget")
                         if name != ref and (ref != "CT_nugget" or name == "RI_CT_nugget")},
            held_out_mean_product_minus_kernel_by_year_gap=bins,
            training_parameters=params[name],
            full_sample=dict(**kernel.describe(name), min_eigenvalue=minimum,
                             height_change_beta_per_10cm=float(beta[5]),
                             height_change_sandwich_se=float(se[5])))
    return dict(seed=seed, folds=folds, subjects=data.n,
                subjects_with_pairs=int((data.mask.sum(axis=1)>1).sum()),
                held_out_subjects_per_fold=[len(fold) for fold in held_out],
                held_out_subjects_with_pairs_per_fold=[len(x) for x in pairs["IND"]],
                models=summary)


def main():
    if not (RESEARCH.parent/"dat/FEV1.txt").is_file():
        raise SystemExit("Supply the authorized local dat/FEV1.txt to rerun this analysis.")
    data, meta = read_fev1()
    result = compare(data)
    result.update(source_sha256=meta["source_sha256"], observations=meta["observations"],
                  columns=meta["mean_columns"],
                  method=[
                      "Single subject-level K-fold split. All candidates evaluated on the same folds.",
                      "Training-only IND Pearson products, one total weight per contributing subject.",
                      "Off-diagonal a+b*exp(-rate*gap), independent fraction 1-a-b. Nonnegative weights, a<=0.98.",
                      "CT_nugget fixes a=0 post hoc after inspecting the initial six-model split sensitivity analysis.",
                      "Rate in [-log(0.98),32] or infinite-rate limit. AR1 uses observed order, all other decay uses years.",
                      "Fixed-correlation Gaussian GLS. Full sample sandwich is uncorrected, with working correlation treated as fixed.",
                      "Subject MSE averages squared errors within subject, then across subjects including singletons.",
                      "Pair loss uses common held-out products with training IND beta and scale, averaged within then across subjects.",
                      "Differences subtract the named reference. Folds share training data. No formal inference or selection.",
                      "Exploratory: candidate design was informed by prior analyses of the same cohort. No independent validation."])
    out = RESEARCH/"outputs/structure_comparison_v01"
    out.mkdir(exist_ok=True, parents=True)
    (out/"comparison.json").write_text(json.dumps(result, allow_nan=False, indent=2)+"\n", encoding="utf-8")
    for name, row in result["models"].items():
        print(name, row["subject_mse"], row["pair_product_loss"], row["full_sample"])


if __name__ == "__main__":
    main()
