"""Profile the unchanged GEE equations on all original pilot failures."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import sys, json, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gee_engine import mean_variance, estimate_alpha, components, fit_gee
from design import Scenario,generate
from selection import bootstrap_indices
from run_study import write_json


def state(data,structure,beta):
    mu,var,_=mean_variance(data,beta)
    residual=(data.y-mu)*data.mask
    p=data.x.shape[-1]
    scale=max(float(np.sum(residual**2/var)/(data.mask.sum()-p)),1e-10) if data.family=="gaussian" else 1.
    alpha,boundary=estimate_alpha(data,residual,var,scale,structure)
    _,_,_,_,_,bread,scores=components(data,beta,structure,alpha,scale)
    step=np.linalg.solve(bread,scores.sum(axis=0))
    return step,dict(alpha=float(alpha),boundary=boundary,condition=float(np.linalg.cond(bread)),
                     score_step=float(np.max(abs(step))),max_beta=float(np.max(abs(beta))))


def iterate(data,structure,start,damping,maxiter=500):
    beta=start.copy(); history=[]
    for i in range(maxiter):
        step,info=state(data,structure,beta)
        history.append(dict(iteration=i,beta=beta.tolist(),**info))
        if info["score_step"]<1e-8: return beta,history,True
        if data.family=="binary" and np.max(abs(step))>2:
            step*=2/np.max(abs(step))
        beta+=damping*step
    return beta,history,False


def main(out):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    pilot=Path(__file__).resolve().parents[1]/"outputs"/"pilot_v02"
    manifest=json.loads((pilot/"manifest.json").read_text())
    rows=[]; traces=[]
    for file in sorted(pilot.glob("*/rep_*.json")):
        saved=json.loads(file.read_text())
        if not saved["errors"]: continue
        data=generate(Scenario(**saved["scenario"]),saved["seeds"][0])
        samples=bootstrap_indices(data.n,manifest["config"]["bootstrap"],saved["seeds"][2]+2)
        for error in saved["errors"]:
            if error["stage"]!="oob": continue
            boot=data.subset(samples[error["rep"]]); struct=error["structure"]
            key=dict(scenario=saved["scenario"]["name"],replicate=saved["replicate"],bootstrap=error["rep"],structure=struct)
            start=np.zeros(boot.x.shape[-1]) if boot.family=="binary" else np.linalg.lstsq(boot.x[boot.mask],boot.y[boot.mask],rcond=None)[0]
            solutions=[]
            for damping in [1.,.5,.25]:
                began=time.perf_counter()
                beta,hist,ok=iterate(boot,struct,start,damping)
                steps=np.array([h["beta"] for h in hist[-10:]])
                cycle2=float(np.max(abs(steps[2:]-steps[:-2]))) if len(steps)>2 else np.nan
                tail_range=float(np.max(np.ptp(steps,axis=0)))
                row=dict(**key,solver=f"damped_{damping}",converged=ok,iterations=len(hist),seconds=time.perf_counter()-began,
                         cycle2=cycle2,tail_range=tail_range,**state(boot,struct,beta)[1])
                rows.append(row); traces.append(dict(**key,solver=row["solver"],trace=hist))
                if ok: solutions.append(beta)
            ind=fit_gee(boot,"IND",diagnostics=False).beta
            for name,initial in [("root_ind",ind),("root_zero",start)]:
                began=time.perf_counter()
                opt=least_squares(lambda b:state(boot,struct,b)[0],initial,
                                  xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=400)
                step,info=state(boot,struct,opt.x)
                ok=info["score_step"]<1e-7
                # Local derivative of the undamped fixed-point map beta + step(beta).
                h=1e-5
                jac=np.column_stack([(state(boot,struct,opt.x+np.eye(len(ind))[j]*h)[0]-
                                      state(boot,struct,opt.x-np.eye(len(ind))[j]*h)[0])/(2*h) for j in range(len(ind))])
                radius=float(np.max(abs(np.linalg.eigvals(np.eye(len(ind))+jac))))
                gap=max((float(np.max(abs(opt.x-b))) for b in solutions),default=np.nan)
                rows.append(dict(**key,solver=name,converged=ok,iterations=opt.nfev,seconds=time.perf_counter()-began,
                                 fixed_point_radius=radius,solution_gap=gap,**info))
                if ok: solutions.append(opt.x)
            print(key,flush=True)
    pd.DataFrame(rows).to_csv(out/"solver_comparison.csv",index=False)
    write_json(out/"iteration_traces.json",traces)
    print(pd.DataFrame(rows).groupby("solver").agg(cases=("converged","size"),converged=("converged","sum"),
              max_residual=("score_step","max"),max_solution_gap=("solution_gap","max")).to_string())


if __name__=="__main__": main(sys.argv[1])
