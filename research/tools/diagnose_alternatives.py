"""Compare stable correlation profiling and uniform two-stage alternatives."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import sys,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar,least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import gee_engine as engine
from design import Scenario,generate
from selection import bootstrap_indices,FAILURES
from run_study import write_json


def stable_ct(data,residual,variance,scale):
    t=data.y.shape[1]
    valid=(data.mask[:,:,None]&data.mask[:,None,:])&np.triu(np.ones((t,t),bool),1)
    z=residual/np.sqrt(variance*scale)
    cross=(z[:,:,None]*z[:,None,:])[valid]
    distance=np.abs(data.time[:,:,None]-data.time[:,None,:])[valid]
    def loss(loga):
        r=np.exp(loga*distance)
        return np.mean(r*r-2*cross*r)
    # Remove the constant cross^2 term; search logarithmically near independence.
    grid=np.unique(np.r_[np.linspace(-32.,np.log(.98),65),np.log(np.linspace(.02,.98,49))])
    values=np.array([loss(v) for v in grid])
    candidates=[(0.,0.),(.98,values[-1])]
    for j in range(1,len(grid)-1):
        if values[j]<=values[j-1] and values[j]<=values[j+1]:
            opt=minimize_scalar(loss,bounds=(grid[j-1],grid[j+1]),method="bounded",options={"xatol":1e-11})
            candidates.append((float(np.exp(opt.x)),float(opt.fun)))
    j=int(np.argmin(values));candidates.append((float(np.exp(grid[j])),float(values[j])))
    return min(candidates,key=lambda v:v[1])[0]


def profile(data,struct,beta,stable=False):
    mu,var,_=engine.mean_variance(data,beta)
    residual=(data.y-mu)*data.mask
    scale=max(np.sum(residual**2/var)/(data.mask.sum()-data.x.shape[-1]),1e-10) if data.family=="gaussian" else 1.
    alpha=stable_ct(data,residual,var,scale) if stable and struct=="CTAR1" else engine.estimate_alpha(data,residual,var,scale,struct)[0]
    *_,bread,scores=engine.components(data,beta,struct,alpha,scale)
    step=np.linalg.solve(bread,scores.sum(axis=0))
    return step,alpha,scale,bread,scores


def main(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    pilot=Path(__file__).resolve().parents[1]/"outputs"/"pilot_v02"
    manifest=json.loads((pilot/"manifest.json").read_text())
    rows=[]
    for f in sorted(pilot.glob("*/rep_*.json")):
        r=json.loads(f.read_text())
        if not r["errors"]:continue
        data=generate(Scenario(**r["scenario"]),r["seeds"][0])
        samples=bootstrap_indices(data.n,manifest["config"]["bootstrap"],r["seeds"][2]+2)
        for e in r["errors"]:
            boot=data.subset(samples[e["rep"]]);s=e["structure"]
            key=dict(scenario=r["scenario"]["name"],replicate=r["replicate"],bootstrap=e["rep"],structure=s)
            ind=engine.fit_gee(boot,"IND",diagnostics=False)
            for stable in ([False,True] if s=="CTAR1" else [False]):
                for method in ["two_stage","profile_root"]:
                    start=time.perf_counter();row=dict(**key,solver=method,stable_ct=stable)
                    try:
                        _,a,_,_,_=profile(boot,s,ind.beta,stable)
                        if method=="two_stage":
                            fit=engine.fit_gee(boot,s,start=ind.beta,fixed_alpha=a,maxiter=1000)
                            beta=fit.beta;res=fit.score_norm;iterations=fit.iterations
                        else:
                            opt=least_squares(lambda b:profile(boot,s,b,stable)[0],ind.beta,
                                              diff_step=1e-4 if stable else None,
                                              max_nfev=200,xtol=1e-11,ftol=1e-11,gtol=1e-11)
                            beta=opt.x;res=float(np.max(abs(profile(boot,s,beta,stable)[0])));iterations=opt.nfev
                        step,joint_a,_,bread,_=profile(boot,s,beta,stable)
                        row.update(converged=res<1e-7,score_step=res,profile_step=float(np.max(abs(step))),
                                   alpha_initial=a,alpha_at_final=joint_a,beta=beta.tolist(),iterations=iterations,
                                   condition=float(np.linalg.cond(bread)))
                    except FAILURES as exc:row.update(converged=False,error=str(exc))
                    row["seconds"]=time.perf_counter()-start;rows.append(row)
            print(key,flush=True)
    pd.DataFrame(rows).to_csv(out/"alternative_comparison.csv",index=False)
    print(pd.DataFrame(rows).groupby(["solver","stable_ct"]).agg(cases=("converged","size"),success=("converged","sum")).to_string())


if __name__=="__main__":main(sys.argv[1])
