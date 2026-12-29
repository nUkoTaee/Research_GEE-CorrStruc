"""Synthetic checks, independent of the optional cohort file."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_structures import Kernel, fit_kernel, matrix, gls, compare
from gee_engine import Data, fit_gee


def sample():
    rng = np.random.default_rng(142)
    t = np.tile([0., 1., 2.5, 5.], (40, 1))
    mask = np.ones_like(t, dtype=bool)
    mask[::4, 1:] = False
    x = rng.normal(size=(*t.shape, 6))
    x[:, :, 0] = 1.
    y = x @ np.arange(6.) + rng.normal(size=(40, 1)) + rng.normal(size=t.shape)
    return Data(x, y, t, mask)


def test_recovers_positive_measurement_noise_and_nesting():
    gap = np.linspace(.05, 12., 90)
    truth = Kernel(.3, .4, .5)
    cross = truth.predict(gap)
    fitted = fit_kernel("RI_CT_nugget", gap, cross, np.ones_like(gap))
    np.testing.assert_allclose([fitted.a, fitted.b, fitted.rate], [.3, .4, .5], atol=1e-6)
    data = sample()
    corr = matrix(data, "RI_CT_nugget", fitted)
    assert np.linalg.eigvalsh(corr).min() >= .3-1e-6
    np.testing.assert_allclose(corr[0], np.eye(4))
    np.testing.assert_allclose(matrix(data, "RI_CT", Kernel(0., 1., .5)),
                               matrix(data, "CTAR1", Kernel(0., 1., .5)))
    assert matrix(data, "AR1", Kernel(0., 1., .5))[1, 1, 2] > np.exp(-.5*1.5)


def test_ct_nugget_recovery_nesting_and_positive_definiteness():
    gap = np.linspace(.05, 12., 90)
    weights = np.linspace(.01, 1., len(gap))
    truth = Kernel(0., .72, .23)
    fitted = fit_kernel("CT_nugget", gap, truth.predict(gap), weights)
    np.testing.assert_allclose([fitted.a, fitted.b, fitted.rate], [0., .72, .23], atol=1e-6)
    data = sample()
    corr = matrix(data, "CT_nugget", fitted)
    assert np.linalg.eigvalsh(corr).min() >= .28-1e-6
    pure = matrix(data, "CTAR1", Kernel(0., 1., .23))
    np.testing.assert_allclose(corr, .72*pure+.28*np.eye(4), atol=1e-6)
    np.testing.assert_allclose(matrix(data, "CT_nugget", Kernel(0., 1., .23)), pure)
    assert fit_kernel("CT_nugget", gap, -np.ones_like(gap), weights) == Kernel()


def test_fixed_gls_matches_independent_engine_for_exchangeable():
    data = sample()
    beta, se = gls(data, matrix(data, "EX", Kernel(.4)))
    expected = fit_gee(data, "EX", fixed_alpha=.4)
    np.testing.assert_allclose(beta, expected.beta, atol=1e-10)
    np.testing.assert_allclose(se, np.sqrt(np.diag(expected.cov)), atol=1e-10)


def test_singletons_and_held_out_outcomes_do_not_leak_into_training():
    data = sample()
    base = compare(data, seed=42)
    assert sum(base["held_out_subjects_per_fold"]) == 40
    assert sum(base["held_out_subjects_with_pairs_per_fold"]) == 30
    # Changing every response in held-out fold 0 must leave its training fits unchanged.
    data.y[np.random.default_rng(42).permutation(data.n)[:8]] += 3.
    modified = compare(data, seed=42)
    for name, model in base["models"].items():
        assert model["training_parameters"][0] == modified["models"][name]["training_parameters"][0]
    assert modified["models"]["IND"]["subject_mse"] > base["models"]["IND"]["subject_mse"]
