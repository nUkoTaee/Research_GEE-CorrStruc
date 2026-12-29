"""Summaries keep statistical failures and paired comparison denominators."""
import json
from pathlib import Path
import numpy as np
import pandas as pd


def markdown_table(frame):
    def fmt(x):
        if pd.isna(x): return "NA"
        if isinstance(x,float): return f"{x:.5g}"
        return str(x)
    return "| "+" | ".join(map(str,frame.columns))+" |\n| "+" | ".join(["---"]*len(frame.columns))+" |\n"+"\n".join("| "+" | ".join(fmt(v) for v in row)+" |" for row in frame.itertuples(index=False,name=None))


def summarize(out):
    out=Path(out)
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"))
    fixed,selected,errors,runinfo=[],[],[],[]
    expected_methods=["QIC","CIC","CIC_MD","PRESS","CV","OOB","DT_0.5SE_CIC","DT_1SE_CIC","DT_2SE_CIC",
                      "DT_1SE_CIC_MD","DT_classic1SE_CIC","DT_rel1pct_CIC","DT_upper1pct_CIC"]
    for file in sorted(out.glob("*/rep_*.json")):
        r=json.loads(file.read_text(encoding="utf-8"))
        keys=dict(scenario=r["scenario"]["name"],replicate=r["replicate"],effect=r["scenario"]["effect"])
        fixed.extend(dict(**keys,**v) for v in r["fixed"])
        found={v["method"]:v for v in r["selections"]}
        for m in expected_methods:
            selected.append(dict(**keys,**found.get(m,dict(method=m,available=False,structure=None))))
        errors.extend(dict(**keys,**e) for e in r["errors"])
        runinfo.append(dict(**keys,seconds=r["seconds"],**r["validation"]))
    f=pd.DataFrame(fixed); s=pd.DataFrame(selected); run=pd.DataFrame(runinfo)
    f.to_csv(out/"fixed_results.csv",index=False)
    s.to_csv(out/"selected_results.csv",index=False)
    pd.DataFrame(errors).to_csv(out/"fit_errors.csv",index=False)
    run.to_csv(out/"run_diagnostics.csv",index=False)
    records=[]
    for (scenario,method), group in s.groupby(["scenario","method"]):
        valid=group[group.available].copy()
        k=len(valid); total=len(group)
        row=dict(scenario=scenario,method=method,attempted=total,successful=k,availability=k/total)
        if k:
            sd=valid.beta.std(ddof=1)
            row.update(bias=valid.beta_error.mean(),empirical_sd=sd,rmse=np.sqrt(np.mean(valid.beta_error**2)),
                       mean_se=valid.se.mean(),mean_se_md=valid.se_md.mean(),mean_se_model=valid.se_model.mean(),
                       se_ratio=valid.se.mean()/sd if sd>0 else np.nan,
                       coverage=valid.coverage.mean(),coverage_md=valid.coverage_md.mean(),
                       rejection=valid.reject.mean(),rejection_md=valid.reject_md.mean(),
                       test_label="type_I_error" if group.effect.iloc[0] == 0 else "power",
                       coverage_mcse=np.sqrt(valid.coverage.mean()*(1-valid.coverage.mean())/k),
                       rejection_mcse=np.sqrt(valid.reject.mean()*(1-valid.reject.mean())/k),
                       risk=valid.risk.mean(),risk_mcse=valid.risk.std(ddof=1)/np.sqrt(k),
                       mean_risk=valid.mean_risk.mean(),regret=valid.regret.mean(),
                       boundary_rate=valid.boundary.mean())
        records.append(row)
    summary=pd.DataFrame(records)
    summary.to_csv(out/"method_summary.csv",index=False)
    # Zero-selection cells are explicit, including unavailable selections.
    freq=[]
    for (scenario,method),group in s.groupby(["scenario","method"]):
        candidates=sorted(f.loc[f.scenario == scenario,"structure"].unique())+["FAILED"]
        chosen=group.structure.fillna("FAILED")
        for candidate in candidates:
            count=int((chosen == candidate).sum()); rate=count/len(group)
            freq.append(dict(scenario=scenario,method=method,structure=candidate,count=count,total=len(group),
                             frequency=rate,mcse=np.sqrt(rate*(1-rate)/len(group))))
    pd.DataFrame(freq).to_csv(out/"selection_frequencies.csv",index=False)
    # Candidate summaries with all completed replicates as availability denominator.
    fixed_records=[]
    for (scenario,structure),g in f.groupby(["scenario","structure"]):
        total=int((run.scenario==scenario).sum())
        fixed_records.append(dict(scenario=scenario,structure=structure,successful=len(g),attempted=total,
                                  availability=len(g)/total,bias=g.beta_error.mean(),rmse=np.sqrt(np.mean(g.beta_error**2)),
                                  empirical_sd=g.beta.std(ddof=1),coverage=g.coverage.mean(),coverage_md=g.coverage_md.mean(),
                                  risk=g.risk.mean(),mean_risk=g.mean_risk.mean(),boundary_rate=g.boundary.mean()))
    pd.DataFrame(fixed_records).to_csv(out/"fixed_summary.csv",index=False)
    paired=[]
    for scenario,group in s.groupby("scenario"):
        ref=group[(group.method=="CV") & group.available].set_index("replicate")
        for method,g in group.groupby("method"):
            g=g[g.available].set_index("replicate")
            common=g.index.intersection(ref.index)
            if len(common)<2: continue
            diff=g.loc[common,"risk"]-ref.loc[common,"risk"]
            se=diff.std(ddof=1)/np.sqrt(len(diff))
            sq_diff=g.loc[common,"beta_error"]**2-ref.loc[common,"beta_error"]**2
            paired.append(dict(scenario=scenario,method=method,n_paired=len(diff),risk_diff=diff.mean(),
                               mcse=se,lower=diff.mean()-1.96*se,upper=diff.mean()+1.96*se,
                               beta_mse_diff=sq_diff.mean(),beta_mse_diff_mcse=sq_diff.std(ddof=1)/np.sqrt(len(diff))))
    p=pd.DataFrame(paired); p.to_csv(out/"paired_vs_cv.csv",index=False)
    stage=manifest["profile"]
    planned=len(manifest["scenarios"])*manifest["config"]["replicates"]
    lines=["# Simulation results",f"\nStage: {stage}. Completed {len(run)} / {planned} replicates.",
           "\nPilot/smoke runs describe implementation behaviour, not confirmatory evidence. Wald coverage is naive after selection. All comparisons are scenario-specific; no pooled winner is declared.",
           f"\nTotal replicate CPU wall durations: {run.seconds.sum():.1f} seconds. Mean per replicate: {run.seconds.mean():.2f} seconds.",
           f"\nLogged fit errors: {len(errors)}. See fit_errors.csv and availability columns.",
           "\n## Primary rule versus CV\n"]
    if len(p):
        lines.append(markdown_table(p[p.method=="DT_1SE_CIC"][["scenario","n_paired","risk_diff","lower","upper","beta_mse_diff"]]))
    lines.extend(["\n## Coverage and prediction by primary methods\n",markdown_table(summary[summary.method.isin(["CV","CIC","DT_1SE_CIC"])][["scenario","method","successful","coverage","coverage_md","risk"]]),
                  "\n## Interpretation limits\n",
                  "The approximate paired-SE rule is not a noninferiority test. Correctly specified binary marginal means are generated with latent Gaussian dependence; observed correlation recovery is not scored. Finite-test oracle regret is relative to successfully fitted candidates and is not a population oracle guarantee."])
    (out/"RESULTS.md").write_text("\n".join(lines),encoding="utf-8")
    print(f"Summarized {len(run)} replicates into {out}",flush=True)


if __name__ == "__main__":
    import sys
    summarize(sys.argv[1])
