import sys,json
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gee_engine import fit_gee,estimate_alpha,mean_variance,stable_ct_alpha,FitError
from design import generate,Scenario
from selection import bootstrap_indices

PILOT=Path(__file__).resolve().parents[1]/"outputs"/"pilot_v02"


def failure_data(scenario,rep,draw):
    r=json.loads((PILOT/scenario/f"rep_{rep:05}.json").read_text())
    data=generate(Scenario(**r["scenario"]),r["seeds"][0])
    idx=bootstrap_indices(data.n,20,r["seeds"][2]+2)[draw]
    return data.subset(idx)


def test_stable_ct_minimizes_original_target_near_zero():
    data=failure_data("G12_outside",24,4)
    fit=fit_gee(data,"IND")
    mu,var,_=mean_variance(data,fit.beta)
    residual=(data.y-mu)*data.mask
    alpha,_=stable_ct_alpha(data,residual,var,fit.scale)
    old,_=estimate_alpha(data,residual,var,fit.scale,"CTAR1")
    z=residual/np.sqrt(var*fit.scale)
    valid=np.broadcast_to(np.triu(np.ones((5,5),bool),1),(data.n,5,5))
    products=(z[:,:,None]*z[:,None,:])[valid]
    dist=np.abs(data.time[:,:,None]-data.time[:,None,:])[valid]
    loss=lambda a:np.mean((products-a**dist)**2)
    assert loss(alpha)<=loss(old)+1e-12
    for a in np.r_[0,np.geomspace(1e-14,.98,300)]:
        assert loss(alpha)<=loss(a)+1e-10


@pytest.mark.parametrize("structure",["EX","AR1","CTAR1"])
def test_two_stage_is_uniform_fixed_nuisance_estimator(structure):
    data=generate(Scenario("test",family="binary",irregular=True,n=80),134)
    ind=fit_gee(data,"IND")
    mu,var,_=mean_variance(data,ind.beta)
    a,_=estimate_alpha(data,(data.y-mu)*data.mask,var,ind.scale,structure,True)
    expected=fit_gee(data,structure,fixed_alpha=a,start=ind.beta)
    actual=fit_gee(data,structure,solver="two_stage")
    np.testing.assert_array_equal(expected.beta,actual.beta)
    np.testing.assert_array_equal(expected.cov,actual.cov)


def test_safeguarded_rescues_gaussian_ct_case_without_relaxing_score():
    data=failure_data("G12_outside",24,4)
    with pytest.raises(FitError):fit_gee(data,"CTAR1",solver="legacy")
    fit=fit_gee(data,"CTAR1",solver="safeguarded")
    assert fit.score_norm<2e-7


def test_false_root_success_is_rejected():
    data=failure_data("B01_ind",10,10)
    with pytest.raises(FitError):fit_gee(data,"AR1",solver="safeguarded")
