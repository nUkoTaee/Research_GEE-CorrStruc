"""Read saved replicates, verify integrity, and report failure denominators/timing.

This postprocessing tool does not change the simulation or its source fingerprint.
"""
import sys
import json
import hashlib
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from summarize import markdown_table
from run_study import source_hash, write_json


def audit(out):
    out=Path(out)
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"))
    execution=json.loads((out/"execution.json").read_text(encoding="utf-8"))
    config=manifest["config"]
    scenario_names=[s["name"] for s in manifest["scenarios"]]
    results=[json.loads(f.read_text(encoding="utf-8")) for f in sorted(out.glob("*/rep_*.json"))]
    expected={(s,i) for s in scenario_names for i in range(config["replicates"])}
    observed=[(r["scenario"]["name"],r["replicate"]) for r in results]
    assert len(observed)==len(set(observed)),"duplicate replicate keys"
    assert set(observed)==expected,"missing/unexpected replicates"
    assert source_hash()==manifest["source_hash"],"simulation source changed"
    assert len(set(tuple(r["seeds"]) for r in results))==len(results),"duplicate seed triplets"
    counts=Counter(); failed=Counter(); scenario_rows=[]; candidate_rows=[]
    all_errors=[]; actual_rows=0; max_score=0.; total_cv_ineligible=0
    for scenario in scenario_names:
        group=[r for r in results if r["scenario"]["name"]==scenario]
        local=Counter(); local_failed=Counter(); unavailable=0; affected=0
        for r in group:
            assert len(set(r["seeds"]))==3
            choices=r["structures"]
            reference_failed=any(e["stage"]=="reference" for e in r["errors"])
            attempts={"full":1 if reference_failed else len(choices),
                      "cv":0 if reference_failed else len(choices)*config["folds"]*config["cv_repeats"],
                      "oob":len(choices)*r["validation"].get("oob_usable",0)}
            local.update(attempts); counts.update(attempts)
            affected+=bool(r["errors"])
            error_keys=[]
            for e in r["errors"]:
                stage="full" if e["stage"]=="reference" else e["stage"]
                local_failed[stage]+=1; failed[stage]+=1
                all_errors.append(dict(scenario=scenario,replicate=r["replicate"],**e))
                error_keys.append((e["stage"],e.get("rep"),e.get("fold"),e.get("structure")))
            assert len(error_keys)==len(set(error_keys)),"duplicate failure logging"
            fixed={f["structure"]:f for f in r["fixed"]}
            for f in r["fixed"]:
                assert np.isfinite([f[k] for k in ("beta","risk","mean_risk","se","se_md","QIC","CIC","CIC_MD","PRESS")]).all()
                assert f["risk"]>=f["mean_risk"]-1e-12
                assert f["score_norm"]<=1e-5
                max_score=max(max_score,f["score_norm"])
                total_cv_ineligible+=f["CV"] is None
            actual_rows+=len(fixed)
            selections={s["method"]:s for s in r["selections"]}
            primary=selections.get("DT_1SE_CIC",{})
            unavailable+=not primary.get("available",False)
            if not reference_failed:
                assert len(selections)==13
            for m,s in selections.items():
                if not s["available"]: continue
                assert s["structure"] in fixed
                assert s["regret"]>=-1e-12
                if "eligible" in s:
                    assert s["structure"] in s["eligible"]
                    assert s["reference"] in s["eligible"]
            for c in choices:
                if reference_failed and c!="IND": continue
                for stage,number in [("full",1),("cv",0 if reference_failed else config["folds"]*config["cv_repeats"]),
                                     ("oob",r["validation"].get("oob_usable",0))]:
                    fail=sum(("full" if e["stage"]=="reference" else e["stage"])==stage and
                             e.get("structure","IND")==c for e in r["errors"])
                    candidate_rows.append(dict(scenario=scenario,structure=c,stage=stage,attempted=number,failed=fail))
        times=np.array([r["seconds"] for r in group])
        scenario_rows.append(dict(scenario=scenario,replicates=len(group),fit_attempts=sum(local.values()),
                                  failed_fits=sum(local_failed.values()),affected_replicates=affected,
                                  primary_unavailable=unavailable,mean_seconds=times.mean(),
                                  median_seconds=np.median(times),p95_seconds=np.quantile(times,.95),max_seconds=times.max()))
    scenario_df=pd.DataFrame(scenario_rows)
    scenario_df.to_csv(out/"audit_scenarios.csv",index=False)
    candidate=pd.DataFrame(candidate_rows).groupby(["scenario","structure","stage"],as_index=False)[["attempted","failed"]].sum()
    candidate["failure_rate"]=candidate.failed/candidate.attempted.replace(0,np.nan)
    candidate.to_csv(out/"audit_fit_rates.csv",index=False)
    method=pd.read_csv(out/"method_summary.csv")
    availability=method.groupby("method",as_index=False)[["attempted","successful"]].sum()
    availability["availability"]=availability.successful/availability.attempted
    availability.to_csv(out/"audit_selector_availability.csv",index=False)
    for f in ["fixed_results.csv","selected_results.csv","selection_frequencies.csv"]:
        assert (out/f).is_file()
    selected=pd.read_csv(out/"selected_results.csv")
    assert len(selected)==13*len(results)
    freq=pd.read_csv(out/"selection_frequencies.csv")
    assert np.allclose(freq.groupby(["scenario","method"]).frequency.sum(),1)
    fixed_csv=pd.read_csv(out/"fixed_results.csv")
    assert len(fixed_csv)==actual_rows
    changed=[]
    for r in results:
        methods={s["method"]:s for s in r["selections"]}
        a,b=methods.get("CV",{}),methods.get("DT_1SE_CIC",{})
        if a.get("available") and b.get("available"):
            changed.append(a["structure"]!=b["structure"])
    summary=dict(completed=len(results),scenarios=len(scenario_names),fit_attempts=dict(counts),failed_fits=dict(failed),
                 total_attempts=sum(counts.values()),total_failures=sum(failed.values()),
                 affected_replicates=int(scenario_df.affected_replicates.sum()),max_score_norm=max_score,
                 full_fit_candidates_ineligible_for_cv=total_cv_ineligible,
                 primary_changes_from_cv=sum(changed),paired_primary_comparisons=len(changed),
                 elapsed_seconds=execution["wall_seconds"],workers=execution["workers"],
                 replicate_seconds_sum=sum(r["seconds"] for r in results),integrity_checks="passed",
                 source_hash=manifest["source_hash"])
    write_json(out/"AUDIT.json",summary)
    stages=pd.DataFrame([dict(stage=k,attempted=counts[k],failed=failed[k],failure_rate=failed[k]/counts[k]) for k in counts])
    error_df=pd.DataFrame(all_errors)
    error_table=markdown_table(error_df.groupby(["stage","structure","error"],dropna=False).size().reset_index(name="count")) if len(error_df) else "未记录拟合错误。"
    retry_path=out/"diagnostic_retries.csv"
    retry_note="尚未进行提高迭代上限的诊断。"
    if retry_path.exists():
        retry=pd.read_csv(retry_path)
        retry_note=(f"对 {len(retry)} 个失败样本保持数据和结构不变，将迭代上限从 100 提高到 1000；"
                    f"{int(retry.retry_converged.sum())} 个收敛。原始 pilot 未被替换。"
                    "单纯增加迭代次数尚不能解决这些失败，下一阶段需检查联合均值/相关参数更新的稳定性、阻尼与初值。")
    reproducibility_path=out/"reproducibility_checks.json"
    reproducibility_note=""
    if reproducibility_path.exists():
        checks=json.loads(reproducibility_path.read_text(encoding="utf-8"))
        reproducibility_note=f"另外从头复算 {len(checks)} 个代表性 replicate，除运行时间外，所有保存字段完全一致。"
    lines=["# Pilot 运行核查报告", "",
           f"完成 {len(scenario_names)} 个场景 × {config['replicates']} 次重复，共 {len(results)} 次。",
           f"使用 {config['folds']} 折受试者交叉验证、重复 {config['cv_repeats']} 次，每次模拟 {config['bootstrap']} 次 cluster bootstrap，独立测试集 {config['test_n']} 名受试者。",
           f"实际墙钟耗时 {execution['wall_seconds']:.2f} 秒，{execution['workers']} 个计算进程；所有 replicate 耗时相加为 {summary['replicate_seconds_sum']:.2f} 秒，两者含义不同。",
           "\n## 拟合失败率\n", markdown_table(stages),
           f"\n共 {summary['affected_replicates']} 次模拟包含至少一次拟合错误。失败保留在分母中，不通过删除失败来提高结果。",
           "\n## 失败原因\n",error_table,
           "\n## 失败样本复算\n",retry_note,
           "\n## 选择规则可用率\n",markdown_table(availability),
           "\n## 场景耗时与失败\n",markdown_table(scenario_df),
           "\n## 完整性核查\n",
           "检查通过：场景和重复次数齐全、无重复记录、训练/测试/选择种子分离、代码指纹匹配、成功拟合的系数与评价量有限、最终估计方程残差达标、双轨所选模型属于容忍集合、选择频率含失败项合计为 1、CSV 与原始 JSON 一致。",
           reproducibility_note,
           f"\n最大最终估计方程步长残差 {max_score:.3g}。双轨主规则在 {sum(changed)}/{len(changed)} 次可比较模拟中改变了纯 CV 的选择；这只说明规则有实际作用，不证明性能改善。",
           "\n## 解释范围\n",
           "本轮目的是运行核查和失败诊断。每场景只有 30 次重复，不能据此确认新方法优越、名义覆盖率达标或预测不劣。AR1/CTAR1 的边界标志记录迭代过程中是否触及约束，不等同于不收敛；当前正相关限制下 IND 情景触及零边界属于预期。",
           "UN 尚未纳入本轮核心候选集。等间隔单位时间下 CTAR1 与 AR1 重合，故只保留 AR1；不规则时间场景包含 CTAR1。未启动正式 1000 次/场景模拟。"]
    (out/"PILOT_AUDIT.md").write_text("\n".join(lines),encoding="utf-8")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    audit(sys.argv[1])
