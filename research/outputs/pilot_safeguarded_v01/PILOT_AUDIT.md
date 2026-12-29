# Pilot 运行核查报告

完成 20 个场景 × 30 次重复，共 600 次。
使用 5 折受试者交叉验证、重复 2 次，每次模拟 20 次 cluster bootstrap，独立测试集 1000 名受试者。
实际墙钟耗时 110.00 秒，2 个计算进程；所有 replicate 耗时相加为 197.61 秒，两者含义不同。

## 拟合失败率

| stage | attempted | failed | failure_rate |
| --- | --- | --- | --- |
| full | 1950 | 0 | 0 |
| cv | 19500 | 0 | 0 |
| oob | 39000 | 18 | 0.00046154 |

共 10 次模拟包含至少一次拟合错误。失败保留在分母中，不通过删除失败来提高结果。

## 失败原因

| stage | structure | error | count |
| --- | --- | --- | --- |
| oob | AR1 | safeguarded joint solver failed: no convergence in 100 iterations | no convergence in 300 iterations | nonzero residual at least-squares stationary point | 7 |
| oob | CTAR1 | safeguarded joint solver failed: no convergence in 100 iterations | no convergence in 300 iterations | nonzero residual at least-squares stationary point | 4 |
| oob | EX | safeguarded joint solver failed: no convergence in 100 iterations | no convergence in 300 iterations | nonzero residual at least-squares stationary point | 6 |
| oob | EX | safeguarded joint solver failed: no convergence in 100 iterations | strict final score check | nonzero residual at least-squares stationary point | 1 |

## 失败样本复算

尚未进行提高迭代上限的诊断。

## 选择规则可用率

| method | attempted | successful | availability |
| --- | --- | --- | --- |
| CIC | 600 | 600 | 1 |
| CIC_MD | 600 | 600 | 1 |
| CV | 600 | 600 | 1 |
| DT_0.5SE_CIC | 600 | 600 | 1 |
| DT_1SE_CIC | 600 | 600 | 1 |
| DT_1SE_CIC_MD | 600 | 600 | 1 |
| DT_2SE_CIC | 600 | 600 | 1 |
| DT_classic1SE_CIC | 600 | 600 | 1 |
| DT_rel1pct_CIC | 600 | 600 | 1 |
| DT_upper1pct_CIC | 600 | 600 | 1 |
| OOB | 600 | 600 | 1 |
| PRESS | 600 | 600 | 1 |
| QIC | 600 | 600 | 1 |

## 场景耗时与失败

| scenario | replicates | fit_attempts | failed_fits | affected_replicates | primary_unavailable | mean_seconds | median_seconds | p95_seconds | max_seconds |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| G01_ind | 30 | 2790 | 0 | 0 | 0 | 0.18581 | 0.17913 | 0.26067 | 0.29582 |
| G02_ex | 30 | 2790 | 0 | 0 | 0 | 0.1979 | 0.20026 | 0.23163 | 0.2429 |
| G03_ar1 | 30 | 2790 | 0 | 0 | 0 | 0.19746 | 0.1952 | 0.24666 | 0.25669 |
| G04_ex_weak | 30 | 2790 | 0 | 0 | 0 | 0.23179 | 0.22282 | 0.36063 | 0.40474 |
| G05_ex_strong | 30 | 2790 | 0 | 0 | 0 | 0.20073 | 0.18914 | 0.28703 | 0.30458 |
| G06_small_null | 30 | 2790 | 0 | 0 | 0 | 0.18397 | 0.1856 | 0.20914 | 0.21352 |
| G07_large | 30 | 2790 | 0 | 0 | 0 | 0.33051 | 0.30905 | 0.41488 | 0.54334 |
| G08_long_ar1 | 30 | 2790 | 0 | 0 | 0 | 0.30884 | 0.30538 | 0.35798 | 0.38366 |
| G09_irregular_ar1 | 30 | 3720 | 0 | 0 | 0 | 0.53717 | 0.51371 | 0.70655 | 0.75006 |
| G10_irregular_ctar1 | 30 | 3720 | 0 | 0 | 0 | 0.50206 | 0.49324 | 0.58483 | 0.62729 |
| G11_unbalanced_ctar1 | 30 | 3720 | 0 | 0 | 0 | 0.55065 | 0.52921 | 0.719 | 0.81951 |
| G12_outside | 30 | 3720 | 0 | 0 | 0 | 0.50328 | 0.49305 | 0.58868 | 0.61621 |
| G13_omit_nonlinear | 30 | 2790 | 0 | 0 | 0 | 0.22637 | 0.21876 | 0.27256 | 0.28518 |
| G14_omit_time | 30 | 2790 | 0 | 0 | 0 | 0.22058 | 0.21079 | 0.26299 | 0.29149 |
| G15_heteroscedastic | 30 | 2790 | 0 | 0 | 0 | 0.22318 | 0.21891 | 0.27105 | 0.28699 |
| G16_large_null | 30 | 2790 | 0 | 0 | 0 | 0.28152 | 0.27325 | 0.36745 | 0.38117 |
| B01_ind | 30 | 2790 | 2 | 2 | 0 | 0.33007 | 0.31104 | 0.55477 | 0.55564 |
| B02_latent_ex | 30 | 2790 | 9 | 3 | 0 | 0.36656 | 0.28712 | 0.76631 | 1.4363 |
| B03_latent_ar1_null | 30 | 2790 | 1 | 1 | 0 | 0.3088 | 0.28987 | 0.41598 | 0.47502 |
| B04_latent_ctar1 | 30 | 3720 | 6 | 4 | 0 | 0.69985 | 0.60133 | 1.1957 | 1.8197 |

## 完整性核查

检查通过：场景和重复次数齐全、无重复记录、训练/测试/选择种子分离、代码指纹匹配、成功拟合的系数与评价量有限、最终估计方程残差达标、双轨所选模型属于容忍集合、选择频率含失败项合计为 1、CSV 与原始 JSON 一致。


最大最终估计方程步长残差 3.03e-08。双轨主规则在 266/600 次可比较模拟中改变了纯 CV 的选择；这只说明规则有实际作用，不证明性能改善。

## 解释范围

本轮目的是运行核查和失败诊断。每场景只有 30 次重复，不能据此确认新方法优越、名义覆盖率达标或预测不劣。AR1/CTAR1 的边界标志记录迭代过程中是否触及约束，不等同于不收敛；当前正相关限制下 IND 情景触及零边界属于预期。
UN 尚未纳入本轮核心候选集。等间隔单位时间下 CTAR1 与 AR1 重合，故只保留 AR1；不规则时间场景包含 CTAR1。未启动正式 1000 次/场景模拟。