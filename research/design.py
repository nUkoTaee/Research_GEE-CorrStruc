"""Prespecified scenarios and marginal data generators."""
from dataclasses import dataclass, asdict, replace
import numpy as np
from scipy.special import expit, ndtr
from gee_engine import Data


@dataclass(frozen=True)
class Scenario:
    name: str
    family: str = "gaussian"
    truth: str = "EX"
    rho: float = .4
    n: int = 50
    visits: int = 5
    irregular: bool = False
    unbalanced: bool = False
    omitted: str = "none"
    hetero: bool = False
    effect: float = .35


SCENARIOS = [
    Scenario("G01_ind", truth="IND", rho=0),
    Scenario("G02_ex"),
    Scenario("G03_ar1", truth="AR1"),
    Scenario("G04_ex_weak", rho=.1),
    Scenario("G05_ex_strong", rho=.7),
    Scenario("G06_small_null", n=30, effect=0),
    Scenario("G07_large", n=150),
    Scenario("G08_long_ar1", truth="AR1", visits=10),
    Scenario("G09_irregular_ar1", truth="AR1", irregular=True),
    Scenario("G10_irregular_ctar1", truth="CTAR1", irregular=True),
    Scenario("G11_unbalanced_ctar1", truth="CTAR1", irregular=True, unbalanced=True),
    Scenario("G12_outside", truth="NONSTATIONARY", irregular=True),
    Scenario("G13_omit_nonlinear", truth="AR1", omitted="nonlinear"),
    Scenario("G14_omit_time", truth="AR1", omitted="time"),
    Scenario("G15_heteroscedastic", truth="AR1", hetero=True),
    Scenario("G16_large_null", n=100, effect=0),
    Scenario("B01_ind", family="binary", truth="IND", rho=0),
    Scenario("B02_latent_ex", family="binary"),
    Scenario("B03_latent_ar1_null", family="binary", truth="AR1", effect=0),
    Scenario("B04_latent_ctar1", family="binary", truth="CTAR1", irregular=True),
]


def generate(scenario, seed, n=None):
    s = scenario
    rng = np.random.default_rng(seed)
    n, t = n or s.n, s.visits
    times = np.broadcast_to(np.arange(t, dtype=float), (n,t)).copy()
    if s.irregular:
        times[:, 1:] = np.cumsum(rng.uniform(.3, 1.7, (n,t-1)), axis=1)
    trt = np.broadcast_to(rng.binomial(1, .5, (n,1)), (n,t))
    z = .5*rng.normal(size=(n,1)) + np.sqrt(.75)*rng.normal(size=(n,t))
    time_cov = times / max(t-1, 1)
    x = np.stack([np.ones((n,t)), trt, z, time_cov], axis=-1)
    beta = np.array([-.5 if s.family == "binary" else .2, s.effect, .7, -.2])
    eta = x @ beta
    if s.omitted == "nonlinear":
        eta += .6*(z**2-1)
    if s.omitted == "time":
        eta += .8*time_cov**2
    distance = np.abs(times[:, :, None]-times[:, None, :]) if s.truth == "CTAR1" else np.abs(np.arange(t)[:,None]-np.arange(t)[None,:])
    if s.truth == "IND":
        corr = np.broadcast_to(np.eye(t), (n,t,t)).copy()
    elif s.truth == "EX":
        corr = np.broadcast_to((1-s.rho)*np.eye(t)+s.rho*np.ones((t,t)), (n,t,t)).copy()
    elif s.truth == "NONSTATIONARY":
        loading = np.linspace(.15,.85,t)
        base = np.outer(loading,loading)+np.diag(1-loading**2)
        corr = np.broadcast_to(base,(n,t,t)).copy()
    else:
        corr = np.broadcast_to(s.rho**distance,(n,t,t)).copy()
    latent = (np.linalg.cholesky(corr) @ rng.normal(size=(n,t,1)))[:,:,0]
    if s.family == "gaussian":
        mu = eta
        sd = np.exp(.3*z) if s.hetero else np.ones((n,t))
        var = sd**2
        y = mu+sd*latent
    else:
        mu = expit(eta)
        var = mu*(1-mu)
        y = (ndtr(latent) < mu).astype(float)
    mask = np.ones((n,t), dtype=bool)
    if s.unbalanced:
        # Outcome-independent intermittent non-observation; keep at least baseline.
        mask[:, 1:] = rng.random((n,t-1)) > .25
    return Data(x, y, times, mask, s.family, mu, var)


def structures_for(data, include_un=False):
    candidates = ["IND", "EX", "AR1"]
    # Keep planned slots when observations are intermittently missing.
    if not np.allclose(np.diff(data.time, axis=1), 1.):
        candidates.append("CTAR1")
    if include_un:
        candidates.append("UN")
    return candidates


PROFILES = {
    "smoke": dict(replicates=2, folds=3, cv_repeats=1, bootstrap=4, test_n=200),
    "pilot": dict(replicates=30, folds=5, cv_repeats=2, bootstrap=20, test_n=1000),
    "full": dict(replicates=1000, folds=5, cv_repeats=5, bootstrap=100, test_n=5000),
}
