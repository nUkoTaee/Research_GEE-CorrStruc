"""Compare paired pilot runs and document the solver decision."""
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from summarize import markdown_table
from run_study import write_json


def load_run(name):
    path=ROOT/"outputs"/name
    runs=[json.loads(f.read_text()) for f in sorted(path.glob("*/rep_*.json"))]
    assert len(runs)==600
    assert len({(r["scenario"]["name"],r["replicate"]) for r in runs})==600
    return path,runs


def error_keys(runs):
    return {(r["scenario"]["name"],r["replicate"],e["stage"],e.get("rep"),e.get("fold"),e.get("structure"))
            for r in runs for e in r["errors"]}


def main():
    out=ROOT/"outputs"/"solver_diagnosis_v01"
    base,old=load_run("pilot_v02")
    baseline_manifest=json.loads((base/"manifest.json").read_text())
    old_errors=error_keys(old)
    old_lookup={(r["scenario"]["name"],r["replicate"]):r for r in old}
    old_fixed=pd.read_csv(base/"fixed_results.csv").set_index(["scenario","replicate","structure"])
    old_sel=pd.read_csv(base/"selected_results.csv").set_index(["scenario","replicate","method"])
    overall=[]; changes=[]; differences=[]
    for name in ["pilot_v02","pilot_safeguarded_v01","pilot_two_stage_v01"]:
        path,runs=load_run(name)
        manifest=json.loads((path/"manifest.json").read_text())
        assert manifest["seed"]==baseline_manifest["seed"]
        assert {k:v for k,v in manifest["config"].items() if k!="solver"}=={
            k:v for k,v in baseline_manifest["config"].items() if k!="solver"}
        for r in runs:
            previous=old_lookup[(r["scenario"]["name"],r["replicate"])]
            assert r["seeds"]==previous["seeds"]
            assert r["structures"]==previous["structures"]
        err=error_keys(runs)
        execution=json.loads((path/"execution.json").read_text())
        summary=pd.read_csv(path/"method_summary.csv")
        overall.append(dict(strategy=name,replicates=600,full_failures=sum(e[2] in ["full","reference"] for e in err),
                            cv_failures=sum(e[2]=="cv" for e in err),oob_failures=sum(e[2]=="oob" for e in err),
                            rescued_original_failures=len(old_errors-err),new_failure_cases=len(err-old_errors),
                            all_selectors_available=bool((summary.successful==summary.attempted).all()),
                            min_common_oob_fraction=min(r["validation"]["oob_common"]/r["validation"]["oob_usable"] for r in runs),
                            wall_seconds=execution["wall_seconds"]))
        fixed=pd.read_csv(path/"fixed_results.csv").set_index(["scenario","replicate","structure"])
        common=fixed.index.intersection(old_fixed.index)
        dif=(fixed.loc[common,"beta"]-old_fixed.loc[common,"beta"]).abs()
        for (scenario,replicate,structure),value in dif.items():
            differences.append(dict(strategy=name,scenario=scenario,replicate=replicate,structure=structure,
                                    absolute_exposure_beta_difference=value))
        sel=pd.read_csv(path/"selected_results.csv").set_index(["scenario","replicate","method"])
        for method in sel.index.get_level_values("method").unique():
            part=sel.xs(method,level="method")
            reference=old_sel.xs(method,level="method")
            changes.append(dict(strategy=name,method=method,changed_selections=int((part.structure!=reference.structure).sum()),
                                max_absolute_beta_difference=float((part.beta-reference.beta).abs().max()),
                                max_absolute_risk_difference=float((part.risk-reference.risk).abs().max())))
        if name=="pilot_safeguarded_v01":
            write_json(out/"rescued_original_cases.json",sorted(old_errors-err,key=str))
            write_json(out/"new_joint_failures.json",sorted(err-old_errors,key=str))
    frame=pd.DataFrame(overall);frame.to_csv(out/"pilot_solver_comparison.csv",index=False)
    pd.DataFrame(changes).to_csv(out/"selection_changes_vs_original.csv",index=False)
    pd.DataFrame(differences).to_csv(out/"coefficient_changes_vs_original.csv",index=False)
    strategies=pd.read_csv(out/"solver_comparison.csv")
    diagnostic=strategies.groupby("solver",as_index=False).agg(cases=("converged","size"),converged=("converged","sum"))
    maxes=pd.DataFrame(differences).groupby("strategy",as_index=False).absolute_exposure_beta_difference.max()
    change_frame=pd.DataFrame(changes)
    compact=frame[["strategy","full_failures","cv_failures","oob_failures","min_common_oob_fraction","wall_seconds"]].copy()
    compact.columns=["策略","完整拟合失败","CV 拟合失败","OOB 拟合失败","最低 OOB 共同保留比例","耗时秒"]
    compact["策略"]=compact["策略"].map({"pilot_v02":"原联合 GEE","pilot_safeguarded_v01":"改进联合 GEE","pilot_two_stage_v01":"统一两阶段 GEE"})
    assert change_frame.loc[change_frame.strategy=="pilot_safeguarded_v01","changed_selections"].sum()==0
    lines=["# 不收敛样本诊断与正式模拟求解策略","",
           "更新日期：2026-10-07。数值试验于 2026-09-15 完成，本次核查两阶段 pilot 并确定求解策略。原始 pilot 和各补充试验分别保存。正式 1000 次/场景模拟尚未启动。",
           "\n## 结论\n",
           "正式主分析采用 safeguarded 联合 GEE。保留原有均值/相关矩方程，改进连续时间相关参数的数值优化，并采用确定顺序的阻尼和残差求根兜底；无法通过方程残差检查的拟合明确标为失败。两阶段 GEE 作为全流程敏感性分析，不仅替换失败样本。",
           "\n## 原始 19 个失败样本\n",
           "18 个为二元结局的 EX/AR1/CTAR1，1 个为 Gaussian CTAR1。bootstrap 保留了重复抽样，每个失败样本含 28–34 名不同原始受试者。旧程序增加到 1000 次迭代仍全部失败。",
           "\n连续时间 AR1 的相关参数优化原来只在 alpha 线性区间做一次有界局部搜索。Gaussian 失败样本在零附近跳动。改为对 log(alpha) 扫描多个极小值区间，并删除不影响最小值的残差乘积平方常数后，得到稳定的小正相关解：独立根求解诊断得到 alpha 约 0.00051449，系数步长残差约 3.6e-13。这支持该样本属于数值优化问题。",
           "\n二元失败轨迹呈现均值与相关矩估计之间的反馈；部分相关参数达到限制边界且系数幅度增大。1/2 或 1/4 步长并不普遍有效。B01_ind 的第 14 次模拟、第 10 次 bootstrap、EX 结构在零初值的 1/4 阻尼诊断中找到一个边界解，但预设的独立拟合初值重试仍未收敛（编号均从 0 开始）。因此，剩余案例应称为预设算法未收敛，不能称为方程无解。独立拟合初值及零初值的原方程数值最小二乘根搜索未通过验收；优化器停止标志也不等于求得 GEE 解。",
           "\n## 保持原相关优化的诊断对比\n",markdown_table(diagnostic),
           "\n上述阻尼对比最多 500 次，根求解最多 400 次函数评估；成功阈值分别为 1e-8 和 1e-7。它们用于判断机制，不与完整策略的运行时间直接比较。",
           "\n## 相同 600 次 pilot 的完整策略比较\n",markdown_table(compact),
           "\n每种策略均完成 20 个场景 × 30 次模拟，包含 1,950 次完整数据拟合、19,500 次 CV 拟合、39,000 次 OOB 拟合，总计 60,450 次拟合。原始 19 个失败不是 19 次整场模拟失败，而是分布于 11 次模拟中的 bootstrap 候选拟合失败。改进联合策略剩余 18 个失败分布于 10 次模拟，OOB 拟合失败率为 18/39,000 = 0.0462%。三种策略的 13 个选择规则均在 600 次模拟中可用，没有新增失败案例。",
           "\n全部策略复用了完全相同的训练数据、测试数据、交叉验证划分和 bootstrap 抽样种子。时间为各自 2 个进程运行的实际墙钟时间，包括汇总；受系统负载影响，不是独立重复的性能基准。",
           "\n## 完整数据拟合与原 pilot 的系数变化\n",markdown_table(maxes),
           "\n比较的是 exposure 系数。完整逐样本差异和各选择准则的选择变化保存在 coefficient_changes_vs_original.csv 与 selection_changes_vs_original.csv。",
           "\n改进联合策略与原 pilot 相比，全部 13 个准则的结构选择均未改变，完整数据 exposure 系数的最大绝对差仅约 6.71e-9。两阶段策略的完整数据系数最大绝对差约 0.0342，主双轨规则 DT_1SE_CIC 在 4/600 次模拟中改变结构选择。数值修复对本批选择结果影响很小，而两阶段不能视为原联合解的等价替代。",
           "\n## 冻结的主分析求解顺序\n",
           "1. 联合更新最多 100 次；CTAR1 使用去常数的相关最小二乘目标，在对数相关尺度上搜索，明确包括 alpha=0。",
           "2. 若失败，从独立 GEE 初值重新开始，使用 1/4 步长，最多 300 次。",
           "3. 若仍失败，从独立 GEE 初值对 profile 后的估计方程做数值最小二乘求根，max_nfev=200（不含数值 Jacobian 所需的额外评估）。求根后最多再做 30 次联合更新并检查。",
           "4. safeguarded 的相关结构分支要求最终最大系数步长残差 <=2e-7；IND、显式固定相关参数和 two_stage 分支沿用内部验收上限 1e-5（内部迭代步长容忍度为 2e-7）。保留条件数和发散检查。仅优化器 success=True 不足以接受。这里的残差是 max(abs(B^{-1}U))，不是未标准化的原始 score。完整数据拟合保存了该值；成功的 CV/OOB 拟合尚未逐项保存它，不能将完整数据最大值当作所有重抽样拟合的最大值。",
           "5. 不因拟合失败换用更小的相关上限、不更换数据、不挑选更有利的系数或 p 值。无法验收则记录失败。",
           "6. OOB 在所有候选结构共同成功的 bootstrap 轮次上比较，至少保留 80%；否则该次模拟 OOB 选择不可用。失败率和共同保留比例同时报告。这是预先规定的失败处理规则，不是无偏风险保证。",
           "\n共同成功轮次使同一求解策略内的候选在相同验证数据上比较，但不同策略可能保留不同轮次。因此跨策略 OOB 选择差异同时包含估计流程和有效重抽样轮次变化。数值最小二乘求解的是局部最小化问题，其终止条件不要求残差为零，见 [SciPy least_squares 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html)。本研究因此另行检查方程步长残差。",
           "\n## 两阶段敏感性分析\n",
           "对每个训练样本先拟合独立 GEE，再由其 Pearson 残差估计各结构相关参数，随后固定相关参数拟合均值。该流程在全部结构、完整数据拟合、CV 和 OOB 中统一应用。它改变 nuisance 参数估计流程，不能与联合 GEE 的失败补救混用。均值错设时，其方差估计和 estimand 还需要单独研究。",
           "\n## 解释限制\n",
           "600 次为 20 个场景各 30 次，只用于数值验证和先导分析。失败减少不等于统计性能提高；两阶段全收敛也不保证更小偏差或正确覆盖率。联合策略未找到的根不等于数学上不存在解。当前策略选择来自 pilot 诊断，正式研究应清楚披露，并使用独立于 pilot 的随机种子。",
           "\n## 本地正式运行\n",
           "已确定主分析使用 safeguarded，敏感性分析在全流程统一使用 two_stage，两者使用相同的新 base seed 20261007。每个场景计划 1000 次模拟，CV 为 5 折重复 5 次，bootstrap 为 100 次，独立测试集为 5000 名受试者。按用户要求，将代码和运行说明打包后在用户本地启动；本次不启动正式模拟。"]
    (out/"SOLVER_REPORT.md").write_text("\n".join(lines),encoding="utf-8")
    print(frame.to_string(index=False));print(maxes.to_string(index=False))


if __name__=="__main__":main()
