"""Checkpointed simulation runner. Execute from the repository root."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name] = "1"
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import time
from datetime import datetime, timezone
import numpy as np
from scipy.stats import norm
from design import SCENARIOS, PROFILES, generate, structures_for
from selection import analyse
from gee_engine import test_risk

HERE = Path(__file__).resolve().parent


def source_hash():
    h = hashlib.sha256()
    for f in sorted(HERE.glob("*.py")):
        h.update(f.name.encode()); h.update(f.read_bytes())
    return h.hexdigest()


def clean(value):
    if isinstance(value,dict):
        return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [clean(v) for v in value]
    if isinstance(value,np.ndarray):
        return clean(value.tolist())
    if isinstance(value,(float,np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value,np.integer):
        return int(value)
    if isinstance(value,np.bool_):
        return bool(value)
    return value


def write_json(path,obj):
    path = Path(path)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(clean(obj),ensure_ascii=False,indent=2),encoding="utf-8")
    tmp.replace(path)


def one_replicate(task):
    scenario,rep,config,include_un,base_seed = task
    started = time.perf_counter()
    code = int(hashlib.sha256(scenario.name.encode()).hexdigest()[:8],16)
    sequence = np.random.SeedSequence([base_seed,code,rep])
    train_seed,test_seed,selection_seed = [int(x) for x in sequence.generate_state(3)]
    data = generate(scenario,train_seed)
    test = generate(scenario,test_seed,n=config["test_n"])
    structures = structures_for(data,include_un)
    analysis = analyse(data,structures,config,selection_seed)
    fixed = []
    for s,fit in analysis["fits"].items():
        risk, mean_risk = test_risk(test,fit.beta)
        se, se_md, se_model = [float(np.sqrt(max(c[1,1],0))) for c in (fit.cov,fit.cov_md,fit.cov_model)]
        b = float(fit.beta[1])
        # These are unadjusted Wald intervals after selection, deliberately audited.
        fixed.append(dict(structure=s,beta=b,beta_error=b-scenario.effect,se=se,se_md=se_md,se_model=se_model,
                          coverage=abs(b-scenario.effect)<=norm.ppf(.975)*se,
                          coverage_md=abs(b-scenario.effect)<=norm.ppf(.975)*se_md,
                          reject=abs(b)>norm.ppf(.975)*se,reject_md=abs(b)>norm.ppf(.975)*se_md,
                          risk=risk,mean_risk=mean_risk,alpha=fit.alpha,boundary=fit.boundary,
                          iterations=fit.iterations,score_norm=fit.score_norm,solver_method=fit.solver_method,**analysis["criteria"][s]))
    oracle = min((row["risk"] for row in fixed),default=np.nan)
    lookup = {r["structure"]:r for r in fixed}
    selections=[]
    for method,selection in analysis["selections"].items():
        s = selection["structure"]
        row = dict(method=method,available=s in lookup,**selection)
        if s in lookup:
            row.update(lookup[s]); row["regret"] = row["risk"]-oracle
        selections.append(row)
    return dict(scenario=asdict(scenario),replicate=rep,seeds=[train_seed,test_seed,selection_seed],
                structures=structures,fixed=fixed,selections=selections,
                errors=analysis["errors"],validation=analysis["validation"],
                seconds=time.perf_counter()-started)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=PROFILES,default="pilot")
    parser.add_argument("--scenarios",default="all",help="comma separated scenario names")
    parser.add_argument("--replicates",type=int)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--include-un",action="store_true")
    parser.add_argument("--out",required=True)
    parser.add_argument("--seed",type=int,default=20260914)
    parser.add_argument("--solver",choices=["legacy","safeguarded","two_stage"],default="legacy")
    args=parser.parse_args()
    config=PROFILES[args.profile].copy()
    config["solver"]=args.solver
    if args.replicates is not None:
        config["replicates"]=args.replicates
    scenarios = SCENARIOS if args.scenarios == "all" else [s for s in SCENARIOS if s.name in args.scenarios.split(",")]
    if not scenarios or (args.scenarios != "all" and len(scenarios) != len(args.scenarios.split(","))):
        raise ValueError("unknown scenario")
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    manifest=dict(profile=args.profile,config=config,scenarios=[asdict(s) for s in scenarios],
                  include_un=args.include_un,seed=args.seed,source_hash=source_hash(),
                  versions={p:importlib.metadata.version(p) for p in ["numpy","scipy","pandas","statsmodels"]},
                  python=platform.python_version())
    manifest_path=out/"manifest.json"
    if manifest_path.exists():
        old=json.loads(manifest_path.read_text(encoding="utf-8"))
        if old != manifest:
            raise RuntimeError("Configuration/source changed: use a NEW output directory to avoid mixing runs")
    else:
        write_json(manifest_path,manifest)
    tasks=[]
    for s in scenarios:
        (out/s.name).mkdir(exist_ok=True)
        for rep in range(config["replicates"]):
            dest=out/s.name/f"rep_{rep:05}.json"
            if not dest.exists():
                tasks.append((s,rep,config,args.include_un,args.seed))
    print(f"{args.profile}: {len(tasks)} remaining replicates; workers={args.workers}",flush=True)
    started=time.perf_counter()
    started_utc=datetime.now(timezone.utc).isoformat()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending={pool.submit(one_replicate,task):task for task in tasks}
        for done,future in enumerate(as_completed(pending),1):
            task=pending[future]
            # Uncaught implementation failures abort; statistical failures are logged by analyse.
            result=future.result()
            write_json(out/task[0].name/f"rep_{task[1]:05}.json",result)
            if done == 1 or done % 10 == 0 or done == len(tasks):
                print(f"{done}/{len(tasks)} saved; elapsed={time.perf_counter()-started:.1f}s; latest={task[0].name}",flush=True)
    from summarize import summarize
    summarize(out)
    write_json(out/"execution.json",dict(started_utc=started_utc,finished_utc=datetime.now(timezone.utc).isoformat(),
               wall_seconds=time.perf_counter()-started,workers=args.workers,replicates_this_invocation=len(tasks)))


if __name__ == "__main__":
    main()
