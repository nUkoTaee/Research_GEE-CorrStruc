# GEE 工作相关结构的选择

对新受试者的边际均值预测接近时，能否利用相关结构的差异提高回归估计精度？这里比较固定结构、QIC、CIC、交叉验证、bootstrap 和带预测容忍集合的双轨规则。主规则 `DT_1SE_CIC` 先按受试者配对的交叉验证损失筛选，再在容忍集合中取 CIC 最小者。1 SE 是启发式阈值，不能保证预测非劣效。

**当前阶段为试运行和探索性验证。** 三种求解策略使用同一组 20 个场景 × 30 次重复。正式主分析计划每场景 1,000 次，仓库中的 pilot 不能替代它。FEV1 扩展研究单独比较七个固定候选，未改变正式方案。

## 从哪里开始

| 目的 | 入口 |
|---|---|
| 查阅研究问题、估计目标、场景和求解规则 | [研究方案](research/PROTOCOL.md) |
| 在 Windows 上配置环境、测试、续跑 | [本地运行手册](research/local_run/README.zh-CN.md) |
| 查看程序 | [场景与生成机制](research/design.py) · [GEE 拟合](research/gee_engine.py) · [选择规则](research/selection.py) · [运行器](research/run_study.py) · [汇总](research/summarize.py) |
| 复核三组 pilot | [初版](research/outputs/pilot_v02/PILOT_AUDIT.md) · [改进联合求解](research/outputs/pilot_safeguarded_v01/PILOT_AUDIT.md) · [两阶段](research/outputs/pilot_two_stage_v01/PILOT_AUDIT.md) |
| 追查失败和容忍集合 | [求解器对照](research/outputs/solver_diagnosis_v01/SOLVER_REPORT.md) · [失败、残差和模拟精度](research/outputs/mechanism_audit_v01/MECHANISM_RESEARCH_REPORT.md) |
| 检查长期相关、时间衰减与独立噪声 | [扩展结构研究](research/outputs/structure_comparison_v01/README.md) · [数据说明](dat/README.md) |
| 查找早期 R、R Markdown、绘图笔记本及旧论文 | [历史项目索引](legacy/README.md) |

## 先验证，再计算

从仓库根目录运行。使用 Python 3.12 和独立虚拟环境。Windows 的锁定版本和日志入口见[运行手册](research/local_run/README.zh-CN.md)。其他环境可按下列命令验证基本功能，包版本不同会使断点清单不同。

```sh
python -m pip install -r research/requirements.txt
python -m pytest -q -rs -p no:cacheprovider research/test_research.py research/tools
python research/run_study.py --profile smoke --scenarios all --solver safeguarded --seed 20261008 --workers 2 --out research/outputs/local_smoke_joint_v01
```

模拟与合成数据测试可以离线使用已安装的依赖。没有真实队列文件时，测试只跳过依赖该文件的一项。Smoke 共 40 份模拟数据，只验证程序链路。运行正式主分析时须显式指定 `safeguarded`，直接调用运行器的默认值仍是历史版本 `legacy`。

## 如何解读现有结果

- 每种策略在 600 份模拟数据上分别完成 1,950 个全样本拟合、19,500 个 CV 拟合和 39,000 个袋外重抽样拟合。失败均在最后一类，初版 19 次，改进联合求解 18 次，两阶段 0 次。两阶段改变了估计过程，作为完整的敏感性分析保留。
- 主规则与单独使用 CIC 在 581/600 份数据上选择相同。评估双轨规则时，需要直接比较它与 CIC 的配对差异。
- 真实数据上的均值预测误差和残差相关拟合损失对应不同问题。七种结构采用共同的两阶段估计方法，结果用于提出可检验的机制假设。

仓库保留三组完整 pilot 的逐次 JSON、清单、汇总表、诊断轨迹和旧版 smoke 快照。不同求解器的重复是配对的。旧清单记录当时版本，新增运行请另选输出目录。不要用新数据覆盖快照。原始队列文件、本机环境、未发表草稿、参考文献全文、迁移备份及新运行日志均保留在版本控制之外。
