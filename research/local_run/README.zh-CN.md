# 本地计算包：先验证，再运行正式模拟

本包把耗时模拟留给你的 Windows 电脑执行。入口默认只显示帮助，不会自动开始正式模拟。研究代码与已验证 pilot 使用相同版本；此目录只增加便于运行、记录日志的入口。

## 1. 环境与第一次运行

需要 **Windows、64 位 Python 3.12**。参考环境是 Python 3.12.14。解压时保留 `research/` 的目录层级，在包含 `research` 的文件夹打开 PowerShell，依次运行：

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\research\local_run\run.ps1 -Action Setup
powershell -NoProfile -ExecutionPolicy Bypass -File .\research\local_run\run.ps1 -Action Test
powershell -NoProfile -ExecutionPolicy Bypass -File .\research\local_run\run.ps1 -Action Smoke -Workers 2
```

`ExecutionPolicy Bypass` 只作用于这一次 PowerShell 进程，不修改系统级设置。已允许运行脚本时，可以直接输入 `& .\research\local_run\run.ps1 -Action Test`。

- Setup 在包根目录创建独立的 `.local-venv`，按 `requirements.lock.txt` 安装精确版本，需要联网。不会使用或修改现有的 `.research-venv`。
- 默认通过 `py -3.12` 找解释器。若没有 Python launcher，可在 Setup 命令末尾加 `-SetupPython 'C:\你的路径\python.exe'`。
- Test 运行核心数值测试和 `research/tools` 下随附的测试。完整仓库还包含机制诊断和扩展结构测试。缺少本地 `dat/FEV1.txt` 时仅跳过依赖该数据的核对。早期轻量包包含 22 项测试，两个失败样本仍在原目录位置。
- Smoke 是 20 个场景 × 2 次重复的小规模端到端检查，用独立 seed `20261008`，结果在 `research/outputs/local_smoke_joint_v01`。先确认测试和 Smoke 正常完成，再运行正式模拟。
- 每次非 Setup 操作都会检查锁定的包版本，发现不一致便停止，不自动更新环境。若精确版本无法安装，请保留报错返回给我们，不要自行删掉版本限制继续正式计算。

## 2. 正式计算（分别显式启动）

主分析：

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\research\local_run\run.ps1 -Action Full -Workers 2
```

主分析完成后，再运行统一两阶段敏感性分析：

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\research\local_run\run.ps1 -Action Sensitivity -Workers 2
```

| 项目 | 主分析 Full | 敏感性 Sensitivity |
|---|---|---|
| 求解策略 | `safeguarded` 联合 GEE | `two_stage` 统一两阶段估计 |
| 输出目录 | `research/outputs/formal_joint_v01` | `research/outputs/formal_two_stage_v01` |
| 正式 seed | `20261007` | `20261007`（配对） |
| 规模 | 20 场景 × 1,000 次重复 | 相同 |
| 每次重复的重抽样 | 5 折 × 5 次 CV，100 次 bootstrap | 相同 |
| 独立测试样本 | 5,000 个簇 | 相同 |

候选结构是 IND、EX、AR1，非等间距场景另含 CTAR1；暂不加入 UN。两策略采用相同训练、验证和测试随机种子，便于配对比较；不要为“减少失败”更改其中一组的 seed。

默认 2 个并行进程。可将 `-Workers 2` 改为适合电脑的正整数（上限 128）；并行更多不保证更快，会增加内存需求。建议分开运行主分析与敏感性分析，避免同时争抢资源。这里不以 pilot 耗时承诺正式模拟时间，正式重抽样量明显更大。

## 3. 断点、日志与失败处理

每完成一次场景重复就保存一个 `rep_00000.json` 等文件。中断后重新运行**同一条命令**，会跳过已经保存的重复，仅计算缺失部分。先确认旧进程已经退出，再恢复；不要同时启动两个写入同一输出目录的进程。

恢复要求源码、配置、seed、Python 完整版本和记录的依赖版本保持一致。`manifest.json` 不一致时程序会拒绝混入已有结果；本入口额外检查所有锁定包。并行进程数可以改变。若必须改模型、源码或配置，应明确开一个新的输出版本，不能删除 manifest 绕过检查。

原运行器的 `execution.json` 在每次正常完成/恢复后会更新，**只表示那一次调用的耗时**，不是所有断点调用的累计耗时。本入口另在 `research/outputs/local_run_logs` 为每次子命令生成唯一、不会与以前调用重名的文件：

- `.console.log`：屏幕输出，同时保存标准输出和标准错误；
- `.started.json`：启动时间、完整参数与日志位置；
- `.finished.json`：完成时间、该次耗时和退出码。

强制结束进程、关闭终端或断电时，结束记录可能来不及写入；启动记录和已保存的重复结果仍可用于追查。Ctrl+C 中断后也应检查是否仍有 Python 工作进程存活。不要删除尚未检查的日志。计算文件存在不等于科学上合格，后续仍需汇总失败率和选择规则可用率。

当前配对 pilot 中，改进联合求解仍保留 **18 次不收敛拟合**，均出现在 bootstrap；统一两阶段 pilot 为 **0 次失败**。两阶段方法改变了估计过程，不能仅拿它修补主分析失败样本。主分析失败应如实记录，沿用既定共同有效 OOB 样本与可用率阈值，不可更换随机种子、降低收敛标准或只重做不理想的重复。

运行器结束时会自动生成 `RESULTS.md` 和 CSV 汇总。本入口不调用 pilot 专用审计脚本。GitHub 仓库含完整的三组 pilot。单独发布的轻量压缩包只含两个用于回归测试的 pilot 样本，不能当作完整结果再次汇总。

## 4. 算完后交回什么

保留两个正式输出文件夹、`local_run_logs` 和原代码包。可以将整个 `research/outputs` 压缩后返回，尤其要保留每次重复的 JSON、各自的 `manifest.json`、汇总 CSV、`RESULTS.md` 和日志。我们再检查完整性、失败模式、配对效应差异与 Monte Carlo 误差，决定哪些结果可进入论文。

## 原始命令（便于核对）

入口只是调用下列已有程序，没有替换研究算法；建议使用上述入口，确保额外保留日志。包根目录下的等价主命令是：

```powershell
& .\.local-venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider research\test_research.py research\tools
& .\.local-venv\Scripts\python.exe research\run_study.py --profile smoke --scenarios all --solver safeguarded --seed 20261008 --workers 2 --out research\outputs\local_smoke_joint_v01
& .\.local-venv\Scripts\python.exe research\run_study.py --profile full --scenarios all --solver safeguarded --seed 20261007 --workers 2 --out research\outputs\formal_joint_v01
& .\.local-venv\Scripts\python.exe research\run_study.py --profile full --scenarios all --solver two_stage --seed 20261007 --workers 2 --out research\outputs\formal_two_stage_v01
```
