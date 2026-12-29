# 可选的 FEV1 数据

模拟无需真实数据。复现队列分析时，将有权使用的原始文本放在仓库根目录下的 `dat/FEV1.txt`。此目录只跟踪本说明。不要把历史模拟生成的 `fev1_sim_no_missing.csv` 当作该文件。

本次用的是 Six Cities Study 的 Topeka 样本。文件的六列依次为受试者编号、当次身高（米）、当次年龄（年）、基线身高、基线年龄和 log(FEV1)。[读取程序](../research/tools/audit_residual_structures.py)在每名受试者内按年龄排序。用于核对的样本量为 300 人、1,994 次观测，原始文件 SHA-256 为 `a2a54fb856cf0e48dd99906f86e7bda80385d4818a5e2579553bf3aaf2838bd7`。

在独立工作副本中从根目录依次运行下列命令。程序会重写相应的汇总文件。折分敏感性分析会比对首轮划分和输入文件指纹。

```sh
python research/tools/audit_residual_structures.py
python research/tools/compare_structures.py
python research/tools/check_split_stability.py
```

公开结果只保留聚合信息。历史 R 笔记中涉及真实资料的代码另需同目录下的本地文件，见[历史索引](../legacy/README.md)。
