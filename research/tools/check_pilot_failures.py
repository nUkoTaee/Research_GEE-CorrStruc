"""Diagnostic retries only: never replace original pilot results."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import json
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from design import Scenario, generate
from selection import bootstrap_indices, FAILURES
from gee_engine import fit_gee
from run_study import one_replicate, clean, write_json


def main(out):
    out=Path(out)
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"))
    rows=[]
    for file in sorted(out.glob("*/rep_*.json")):
        r=json.loads(file.read_text(encoding="utf-8"))
        if not r["errors"]: continue
        data=generate(Scenario(**r["scenario"]),r["seeds"][0])
        draws=bootstrap_indices(data.n,manifest["config"]["bootstrap"],r["seeds"][2]+2)
        for e in r["errors"]:
            if e["stage"]!="oob": continue
            idx=draws[e["rep"]]
            boot=data.subset(idx)
            row=dict(scenario=r["scenario"]["name"],replicate=r["replicate"],bootstrap=e["rep"],
                     structure=e["structure"],unique_subjects=len(np.unique(idx)),
                     original_error=e["error"],max_iterations=1000)
            start=time.perf_counter()
            try:
                fit=fit_gee(boot,e["structure"],maxiter=1000,diagnostics=False)
                row.update(retry_converged=True,iterations=fit.iterations,beta_exposure=fit.beta[1],error="")
            except FAILURES as exc:
                row.update(retry_converged=False,iterations=None,beta_exposure=None,error=str(exc))
            row["seconds"]=time.perf_counter()-start
            rows.append(row)
    result=pd.DataFrame(rows)
    result.to_csv(out/"diagnostic_retries.csv",index=False)
    checks=[]
    for name in ("G02_ex","G11_unbalanced_ctar1","B02_latent_ex"):
        old=json.loads((out/name/"rep_00000.json").read_text(encoding="utf-8"))
        task=(Scenario(**old["scenario"]),0,manifest["config"],manifest["include_un"],manifest["seed"])
        new=clean(one_replicate(task))
        old.pop("seconds"); new.pop("seconds")
        checks.append(dict(scenario=name,replicate=0,exact_match_excluding_time=old==new))
    assert all(c["exact_match_excluding_time"] for c in checks)
    write_json(out/"reproducibility_checks.json",checks)
    print(result.to_string(index=False))
    print("Reproducibility:",checks)


if __name__=="__main__":
    main(sys.argv[1])
