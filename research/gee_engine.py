"""Vectorized marginal GEE with explicit covariance/criterion conventions.

Padded visits have zero derivatives and residuals, identity dummy covariance,
and never enter loss, scale or correlation estimation. Bootstrap clusters occupy
separate array rows even when copied from the same original subject.
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize_scalar, least_squares
from scipy.special import expit


class FitError(RuntimeError):
    pass


@dataclass
class Data:
    x: np.ndarray
    y: np.ndarray
    time: np.ndarray
    mask: np.ndarray
    family: str = "gaussian"
    mu_true: np.ndarray | None = None
    var_true: np.ndarray | None = None

    def __post_init__(self):
        if self.x.shape[:2] != self.y.shape or self.mask.shape != self.y.shape:
            raise ValueError("inconsistent array shapes")
        if self.time.shape != self.y.shape or np.any(self.mask.sum(axis=1) < 1):
            raise ValueError("invalid cluster or time array")
        if self.family not in ("gaussian", "binary"):
            raise ValueError("unsupported family")
        if not all(np.isfinite(a).all() for a in (self.x, self.y, self.time)):
            raise ValueError("nonfinite data")

    @property
    def n(self):
        return len(self.y)

    def subset(self, indices):
        # Integer indexing preserves multiplicity, unlike membership filtering.
        return Data(self.x[indices], self.y[indices], self.time[indices],
                    self.mask[indices], self.family,
                    None if self.mu_true is None else self.mu_true[indices],
                    None if self.var_true is None else self.var_true[indices])


def mean_variance(data, beta):
    eta = data.x @ beta
    mu = eta if data.family == "gaussian" else expit(eta)
    variance = np.ones_like(mu) if data.family == "gaussian" else np.maximum(mu*(1-mu), 1e-9)
    derivative = np.ones_like(mu) if data.family == "gaussian" else variance
    return mu, variance, derivative


def corr_matrix(data, structure, alpha):
    n, t = data.y.shape
    if structure == "IND":
        r = np.broadcast_to(np.eye(t), (n, t, t)).copy()
    elif structure == "UN":
        r = np.broadcast_to(alpha, (n, t, t)).copy()
    elif structure == "EX":
        r = np.full((n, t, t), float(alpha))
        r[:, np.arange(t), np.arange(t)] = 1
    else:
        distance = (np.abs(data.time[:, :, None]-data.time[:, None, :])
                    if structure == "CTAR1" else
                    np.broadcast_to(np.abs(np.arange(t)[:, None]-np.arange(t)[None, :]), (n,t,t)))
        r = np.power(float(alpha), distance)
    pair = data.mask[:, :, None]*data.mask[:, None, :]
    r *= pair
    r[:, np.arange(t), np.arange(t)] = 1
    return r


def stable_ct_alpha(data, residual, variance, scale):
    """Same least-squares target, profiled over log(alpha), including alpha=0.

    Removing the constant residual-product squared term avoids cancellation close
    to independence. The grid brackets multiple local minima; it is a numerical
    search, not a mathematical certificate of a global minimum.
    """
    t = data.y.shape[1]
    valid = (data.mask[:,:,None] & data.mask[:,None,:]) & np.triu(np.ones((t,t),bool),1)
    if not valid.any(): return 0., True
    z = residual / np.sqrt(variance*scale)
    cross = (z[:,:,None]*z[:,None,:])[valid]
    distance = np.abs(data.time[:,:,None]-data.time[:,None,:])[valid]
    if np.any(distance <= 0): raise FitError("duplicate observed time")
    def objective(loga):
        r = np.exp(loga*distance)
        return float(np.mean(r*r-2*cross*r))
    grid = np.unique(np.r_[np.linspace(-32.,np.log(.98),33),np.log(np.linspace(.02,.98,17))])
    rs = np.exp(grid[:,None]*distance)
    values = np.mean(rs*rs-2*cross*rs,axis=1)
    candidates = [(0.,0.),(.98,float(values[-1]))]
    for j in range(1,len(grid)-1):
        if values[j] <= values[j-1] and values[j] <= values[j+1]:
            opt = minimize_scalar(objective,bounds=(grid[j-1],grid[j+1]),method="bounded",options={"xatol":1e-11})
            candidates.append((float(np.exp(opt.x)),float(opt.fun)))
    j = int(np.argmin(values))
    candidates.append((float(np.exp(grid[j])),float(values[j])))
    alpha = min(candidates,key=lambda v:v[1])[0]
    return alpha, alpha in (0.,.98)


def estimate_alpha(data, residual, variance, scale, structure, stable_ct=False):
    n, t = data.y.shape
    if structure == "IND":
        return 0., False
    z = residual / np.sqrt(variance * scale)
    product = z[:, :, None]*z[:, None, :]
    pair = data.mask[:, :, None]*data.mask[:, None, :]
    upper = np.triu(np.ones((t, t), dtype=bool), 1)
    valid = pair & upper
    if not valid.any():
        return (np.eye(t) if structure == "UN" else 0.), True
    if structure == "EX":
        raw = float(product[valid].mean())
        low = -1 / max(t-1, 1) + 1e-5
        val = float(np.clip(raw, low, .98))
        return val, val != raw
    if structure == "AR1":
        adj = np.arange(t-1)
        use = pair[:, adj, adj+1]
        raw = float(product[:, adj, adj+1][use].mean()) if use.any() else 0.
        # Nonnegative restriction is prespecified for these positive-dependence DGMs.
        val = float(np.clip(raw, 0., .98))
        return val, val != raw
    if structure == "CTAR1":
        if stable_ct:
            return stable_ct_alpha(data,residual,variance,scale)
        distance = np.abs(data.time[:, :, None]-data.time[:, None, :])[valid]
        cross = product[valid]
        if np.any(distance <= 0):
            raise FitError("duplicate observed time")
        objective = lambda a: np.mean((cross-np.power(a, distance))**2)
        opt = minimize_scalar(objective, bounds=(0., .98), method="bounded", options={"xatol":1e-7})
        candidates = [0., float(opt.x), .98]
        val = min(candidates, key=objective)
        return val, val in (0., .98)
    if structure == "UN":
        counts = pair.sum(axis=0)
        raw = np.divide(product.sum(axis=0), counts, out=np.zeros((t,t)), where=counts > 0)
        np.fill_diagonal(raw, 1)
        eig, vec = np.linalg.eigh(raw)
        adjusted = (vec * np.maximum(eig, 1e-5)) @ vec.T
        sd = np.sqrt(np.diag(adjusted))
        adjusted /= sd[:, None]*sd[None, :]
        return adjusted, bool(eig.min() < 1e-5 or np.any(counts[upper] == 0))
    raise ValueError(structure)


def components(data, beta, structure, alpha, scale):
    mu, variance, derivative = mean_variance(data, beta)
    residual = (data.y-mu)*data.mask
    d = data.x * (derivative*data.mask)[:, :, None]
    r = corr_matrix(data, structure, alpha)
    sd = np.sqrt(variance*scale)
    v = r * sd[:, :, None]*sd[:, None, :]
    vi = np.linalg.inv(v)
    dvi = np.swapaxes(d, 1, 2) @ vi
    bread = np.sum(dvi @ d, axis=0)
    scores = (dvi @ residual[:, :, None])[:, :, 0]
    return mu, residual, d, vi, dvi, bread, scores


@dataclass
class Fit:
    beta: np.ndarray
    alpha: object
    scale: float
    cov: np.ndarray
    cov_md: np.ndarray
    cov_model: np.ndarray
    press: float
    boundary: bool
    iterations: int
    structure: str
    score_norm: float
    solver_method: str = "legacy"


def _fit_iterative(data, structure="IND", maxiter=100, tol=2e-7, diagnostics=True,
                   fixed_alpha=None, start=None, stable_ct=False, damping=1.):
    nobs = int(data.mask.sum())
    p = data.x.shape[-1]
    xobs, yobs = data.x[data.mask], data.y[data.mask]
    if data.n <= p+1 or np.linalg.matrix_rank(xobs) < p:
        raise FitError("insufficient independent clusters or rank-deficient design")
    beta = (np.linalg.lstsq(xobs, yobs, rcond=None)[0] if data.family == "gaussian"
            else np.zeros(p)) if start is None else np.array(start, copy=True)
    old_alpha = np.eye(data.y.shape[1]) if structure == "UN" else 0.
    boundary = False
    for iteration in range(1, maxiter+1):
        mu, variance, _ = mean_variance(data, beta)
        residual = (data.y-mu)*data.mask
        scale = max(float(np.sum(residual**2/variance)/(nobs-p)), 1e-10) if data.family == "gaussian" else 1.
        if fixed_alpha is None:
            alpha, bounded = estimate_alpha(data, residual, variance, scale, structure,stable_ct)
        else:
            alpha, bounded = fixed_alpha, False
        boundary |= bounded
        mu, residual, d, vi, dvi, bread, scores = components(data, beta, structure, alpha, scale)
        if np.linalg.cond(bread) > 1e12:
            raise FitError("ill-conditioned estimating equations")
        step = np.linalg.solve(bread, scores.sum(axis=0))
        # Prevent explosive logistic Fisher-scoring steps without accepting divergence.
        if data.family == "binary" and np.max(np.abs(step)) > 2:
            step *= 2/np.max(np.abs(step))
        change = max(float(np.max(np.abs(step))), float(np.max(np.abs(np.asarray(alpha)-old_alpha))))
        beta += damping*step
        old_alpha = np.copy(alpha)
        if not np.isfinite(beta).all() or np.max(np.abs(beta)) > 1e5:
            raise FitError("divergent fit")
        if change < tol:
            break
    else:
        raise FitError(f"no convergence in {maxiter} iterations")
    # Recompute all quantities at the final beta, including correlation and scale.
    mu, variance, _ = mean_variance(data, beta)
    residual = (data.y-mu)*data.mask
    scale = max(float(np.sum(residual**2/variance)/(nobs-p)), 1e-10) if data.family == "gaussian" else 1.
    if fixed_alpha is None:
        alpha, bounded = estimate_alpha(data, residual, variance, scale, structure,stable_ct)
        boundary |= bounded
    mu, residual, d, vi, dvi, bread, scores = components(data, beta, structure, alpha, scale)
    invbread = np.linalg.inv(bread)
    score_norm = float(np.max(np.abs(invbread @ scores.sum(axis=0))))
    if score_norm > 1e-5:
        raise FitError("final score residual exceeds tolerance")
    if not diagnostics:
        return Fit(beta, alpha, scale, invbread, invbread, invbread, np.nan, boundary, iteration, structure, score_norm)
    cov = invbread @ (scores.T @ scores) @ invbread
    hat = d @ invbread @ dvi
    adjusted = np.linalg.solve(np.eye(data.y.shape[1])[None, :, :]-hat, residual[:, :, None])
    scores_md = (dvi @ adjusted)[:, :, 0]
    cov_md = invbread @ (scores_md.T @ scores_md) @ invbread
    press = float(np.sum(np.swapaxes(adjusted,1,2) @ vi @ adjusted))
    return Fit(beta, alpha, scale, cov, cov_md, invbread, press, boundary, iteration, structure, score_norm)


def fit_gee(data, structure="IND", maxiter=100, tol=2e-7, diagnostics=True,
            fixed_alpha=None, start=None, solver="legacy"):
    """Explicit estimator strategies; never silently replace joint GEE by two-stage.

    legacy preserves pilot_v02. safeguarded profiles the same correlation moments,
    improves CTAR1 minimization, and tries damping/root-finding after failure.
    two_stage fixes correlation estimated at the independence fit for EVERY model.
    """
    if solver not in ("legacy","safeguarded","two_stage"):
        raise ValueError(f"unknown solver: {solver}")
    if solver == "legacy" or fixed_alpha is not None or structure == "IND":
        fit = _fit_iterative(data,structure,maxiter,tol,diagnostics,fixed_alpha,start)
        fit.solver_method = "legacy" if solver=="legacy" else "independence_or_fixed"
        return fit
    if solver == "two_stage":
        ind = _fit_iterative(data,"IND",maxiter,tol,False)
        mu,var,_ = mean_variance(data,ind.beta)
        alpha,bounded = estimate_alpha(data,(data.y-mu)*data.mask,var,ind.scale,structure,True)
        fit = _fit_iterative(data,structure,maxiter,tol,diagnostics,alpha,ind.beta)
        fit.boundary |= bounded
        fit.solver_method = "two_stage_fixed_correlation"
        return fit
    errors = []
    try:
        fit = _fit_iterative(data,structure,maxiter,tol,diagnostics,None,start,True)
        if fit.score_norm > tol: raise FitError("strict final score check")
        fit.solver_method = "joint_stable_ct"
        return fit
    except (FitError,np.linalg.LinAlgError) as exc:
        errors.append(str(exc))
    ind = _fit_iterative(data,"IND",maxiter,tol,False)
    try:
        fit = _fit_iterative(data,structure,300,tol,diagnostics,None,ind.beta,True,.25)
        if fit.score_norm > tol: raise FitError("strict final score check")
        fit.solver_method = "joint_damped_quarter"
        return fit
    except (FitError,np.linalg.LinAlgError) as exc:
        errors.append(str(exc))
    def profiled_step(beta):
        mu,var,_ = mean_variance(data,beta)
        residual = (data.y-mu)*data.mask
        scale = max(float(np.sum(residual**2/var)/(data.mask.sum()-data.x.shape[-1])),1e-10) if data.family=="gaussian" else 1.
        alpha,_ = estimate_alpha(data,residual,var,scale,structure,True)
        *_,bread,scores = components(data,beta,structure,alpha,scale)
        if np.linalg.cond(bread)>1e12: raise FitError("ill-conditioned root equation")
        return np.linalg.solve(bread,scores.sum(axis=0))
    try:
        opt = least_squares(profiled_step,ind.beta,max_nfev=200,diff_step=1e-4,
                            xtol=1e-11,ftol=1e-11,gtol=1e-11)
        # A solver success flag alone is never an acceptance criterion.
        if np.max(abs(profiled_step(opt.x))) > tol:
            raise FitError("nonzero residual at least-squares stationary point")
        fit = _fit_iterative(data,structure,30,tol,diagnostics,None,opt.x,True)
        if fit.score_norm > tol: raise FitError("strict final score check")
        fit.solver_method = "joint_profile_root"
        return fit
    except (FitError,np.linalg.LinAlgError,ValueError) as exc:
        errors.append(str(exc))
    raise FitError("safeguarded joint solver failed: "+" | ".join(errors))


def criteria(data, fit, reference):
    # Common independence-fit reference removes candidate-specific dispersion shifts.
    _, var_i, deriv_i = mean_variance(data, reference.beta)
    d_i = data.x * (deriv_i*data.mask)[:, :, None]
    information = np.sum(np.swapaxes(d_i,1,2) @ (d_i/(var_i*reference.scale)[:, :, None]), axis=0)
    cic = float(np.trace(information @ fit.cov))
    cic_md = float(np.trace(information @ fit.cov_md))
    mu, _, _ = mean_variance(data, fit.beta)
    if data.family == "gaussian":
        neg2q = float(np.sum(((data.y-mu)**2)*data.mask)/reference.scale)
    else:
        mu = np.clip(mu, 1e-12, 1-1e-12)
        neg2q = float(-2*np.sum((data.y*np.log(mu)+(1-data.y)*np.log1p(-mu))*data.mask))
    return {"QIC":neg2q+2*cic, "CIC":cic, "CIC_MD":cic_md, "PRESS":fit.press}


def cluster_losses(data, beta, truth=False):
    mu, _, _ = mean_variance(data, beta)
    target = data.mu_true if truth else data.y
    if target is None:
        raise ValueError("conditional truth unavailable")
    error = (target-mu)**2
    return np.sum(error*data.mask, axis=1)/data.mask.sum(axis=1)


def test_risk(data, beta):
    mean_loss = cluster_losses(data, beta, truth=True)
    noise = np.sum(data.var_true*data.mask, axis=1)/data.mask.sum(axis=1)
    return float(np.mean(mean_loss+noise)), float(np.mean(mean_loss))
