import numpy as np
import pytest
from scipy.special import expit
from gee_engine import Data, fit_gee, criteria, cluster_losses, corr_matrix
from design import Scenario, generate, structures_for
from selection import bootstrap_indices, make_folds, tolerance_select


def test_bootstrap_preserves_multiplicity():
    data = generate(Scenario("test",n=30),123)
    draw = np.array([2,2,5,2,7])
    sample = data.subset(draw)
    assert sample.n == 5
    np.testing.assert_array_equal(sample.y[0],sample.y[1])
    assert len(np.unique(draw)) == 3
    assert bootstrap_indices(30,10,42).shape == (10,30)


def test_shared_folds_no_cluster_leakage():
    folds = make_folds(53,5,3,7)
    assert folds.shape == (3,53)
    for row in folds:
        for k in range(5):
            train, test = set(np.flatnonzero(row != k)), set(np.flatnonzero(row == k))
            assert not train.intersection(test)
            assert train.union(test) == set(range(53))


@pytest.mark.parametrize("family",["gaussian","binary"])
def test_independence_against_statsmodels(family):
    import statsmodels.api as sm
    data = generate(Scenario("test",n=100,family=family),192)
    fit = fit_gee(data)
    groups = np.broadcast_to(np.arange(data.n)[:,None], data.y.shape)[data.mask]
    mod = sm.GEE(data.y[data.mask],data.x[data.mask],groups=groups,
                 family=sm.families.Gaussian() if family == "gaussian" else sm.families.Binomial(),
                 cov_struct=sm.cov_struct.Independence())
    result = mod.fit(cov_type="bias_reduced")
    np.testing.assert_allclose(fit.beta,result.params,atol=2e-6)
    np.testing.assert_allclose(fit.cov,result.cov_robust,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(fit.cov_md,result.cov_robust_bc,rtol=1e-5,atol=1e-8)


@pytest.mark.parametrize("family",["gaussian","binary"])
@pytest.mark.parametrize("structure",["EX","AR1","CTAR1"])
def test_fixed_correlation_against_statsmodels(family,structure):
    import statsmodels.api as sm
    from statsmodels.genmod.cov_struct import CovStruct
    data = generate(Scenario("test",n=70,family=family,irregular=True),71)
    matrices = corr_matrix(data,structure,.4)
    class Known(CovStruct):
        def update(self,params):
            pass
        def covariance_matrix(self,endog_expval,index):
            # statsmodels scales this matrix in place for non-Gaussian families.
            return matrices[index].copy(), True
    ref = sm.GEE(data.y.ravel(),data.x.reshape(-1,4),groups=np.repeat(np.arange(data.n),5),
                 family=sm.families.Gaussian() if family == "gaussian" else sm.families.Binomial(),
                 cov_struct=Known()).fit(cov_type="bias_reduced")
    ours = fit_gee(data,structure,fixed_alpha=.4)
    np.testing.assert_allclose(ours.beta,ref.params,atol=2e-6)
    np.testing.assert_allclose(ours.cov,ref.cov_robust,rtol=2e-5,atol=1e-8)
    np.testing.assert_allclose(ours.cov_md,ref.cov_robust_bc,rtol=2e-5,atol=1e-8)


def test_gaussian_ind_ols_and_press_leave_cluster_out():
    data = generate(Scenario("test",n=20),81)
    fit = fit_gee(data)
    loo = 0.
    for i in range(data.n):
        train = data.subset(np.delete(np.arange(data.n),i))
        ref = fit_gee(train)
        loo += np.sum((data.y[i]-data.x[i]@ref.beta)**2)/fit.scale
    np.testing.assert_allclose(fit.press,loo,rtol=1e-8)
    c = criteria(data,fit,fit)
    assert c["CIC_MD"] >= c["CIC"]


def test_ctar1_time_and_equal_grid_equivalence():
    data = generate(Scenario("test"),1)
    np.testing.assert_allclose(corr_matrix(data,"AR1",.6),corr_matrix(data,"CTAR1",.6))
    assert "CTAR1" not in structures_for(data)
    data.time = data.time*2
    np.testing.assert_allclose(corr_matrix(data,"CTAR1",.6),corr_matrix(data,"AR1",.36))


def test_tolerance_limits_and_pairing():
    losses = np.array([[1.,1.1,4.],[2.,1.9,5.],[3.,3.1,6.],[4.,3.9,7.]])
    winner, info = tolerance_select(losses,[3.,1.,0.],["IND","EX","AR1"])
    assert winner == 1 and info["eligible"] == ["IND","EX"]
    perm = np.array([3,1,0,2])
    assert tolerance_select(losses[perm],[3.,1.,0.],["IND","EX","AR1"])[0] == winner
    missing = losses.copy(); missing[:,1] = np.nan
    assert tolerance_select(missing,[3.,1.,0.],["IND","EX","AR1"])[0] == 0


def test_unbalanced_padding_does_not_add_observations():
    import statsmodels.api as sm
    data = generate(Scenario("test",unbalanced=True,n=80),912)
    groups = np.broadcast_to(np.arange(data.n)[:,None],data.y.shape)[data.mask]
    ref = sm.GEE(data.y[data.mask],data.x[data.mask],groups,
                 family=sm.families.Gaussian()).fit()
    ours = fit_gee(data)
    np.testing.assert_allclose(ours.beta,ref.params,atol=1e-7)
    np.testing.assert_allclose(ours.cov,ref.cov_robust,atol=1e-7)


def test_binary_generator_preserves_marginal_mean():
    data = generate(Scenario("test",family="binary",n=30000),391)
    residual = data.y-data.mu_true
    assert abs(residual.mean()) < .005
    assert np.max(abs(np.mean(residual[:,:,None]*data.x,axis=(0,1)))) < .008


def test_equal_cluster_loss_weighting():
    data = generate(Scenario("test",n=10,unbalanced=True),20)
    beta = np.zeros(4)
    calculated = cluster_losses(data,beta)
    expected = np.array([np.mean(data.y[i,data.mask[i]]**2) for i in range(data.n)])
    np.testing.assert_allclose(calculated,expected)
