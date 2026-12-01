# 输入、参数与输出

每份 JSON 对应一个样本和一个参考靶标。路径相对于配置文件。输入目录和输出目录分开；每次运行创建新目录，避免混合不同细胞、参数或上次失败的树。数据准备只需 Python 3.9+ 标准库，NJ/MP 使用 R、ape、phangorn，ML 使用 IQ-TREE 和 R/ape。环境中需要 `Rscript`，启用 ML 时还需 `iqtree3`、`iqtree2`、`iqtree` 之一。可用 [Conda 环境](../assets/environment.yaml) 创建。

## 两种共识输入

| 配置项 | `archive-v3` | `ccs-cell-barcode` |
|---|---|---|
| `input_dir` | 一个样本的 `06_cellConsensus/<sample>` | 一个靶标的上游输出目录，可含多个样本 |
| 参考投影 | `cell_consensus.tsv.gz` 的 `cell, seq` | `cell_consensus.aligned.tsv.gz` 的 `cell_key, sample, target, status, aligned_sequence` |
| 变异 | `cell_variants.tsv.gz`，已通过共识的事件 | 同名表，包含候选事件。仅使用 `accepted=True, conflict=False` 的谱系 SNV |
| 统计 | `cell_stats.tsv` 的 `cell, status, cov_start, cov_end` | 同名表，按 `sample, cell_key` 选择 `status=pass` |
| 可选 `cells` | 一行一个原始 `cell`，如 `AAACAACGATGCACGC` | 一行一个完整 `cell_key`，如 `CS6_AAACAACGATGCACGC` |

新格式示例。使用上游实际产物的样本大小写、靶标名和参考版本。

```json
{
  "format": "ccs-cell-barcode",
  "input_dir": "upstream/library01/run01",
  "reference": "refs/hmf10.fa",
  "sample": "m6con2",
  "target": "HMF10",
  "cells": "subsets/m6con2_cell_keys.txt",
  "output_dir": "trees/m6con2-HMF10-subset01"
}
```

`reference` 可为普通或 gzip FASTA，`target` 精确匹配记录名。归档表本身不含样本字段，请从该样本的独立目录取表。新格式按同一 `cell_key` 核对共识、变异和统计，有 `run_manifest.json` 时还核对完成状态、靶标和可用的参考校验信息。带插入或移除缺失的分子序列会改变后续碱基位置，请使用参考坐标投影。

## 从细胞到位点

- 位点名采用 1-based 参考坐标，如 `487:C>T`。每一列代表一个已在合格细胞中接受的 C→T 或 G→A SNV。对该事件读作 `1`（检出）、`0`（可评估且未检出）、`NA`（不可评估）。其他等位变化不能据这个 `0` 排除。
- 归档按 `cov_end - cov_start` 和非 `.` 字符数分别计算覆盖跨度、覆盖比例。默认跨度至少为 `floor(参考长度 × 0.5)`，且非点字符占比 ≥0.5。可用 `min_coverage_frac`、`min_covered_frac` 分别覆盖；正数 `min_coverage_length` 取代跨度的比例门槛。保持原脚本的判定，归档 `status` 用于汇总，只有 `.` 记作不可评估，缺失 `-` 在没有该事件时编码为 `0`。
- 新格式沿用上游 `pass` 判定。投影中的 `N` 和 `-` 在 SNV 矩阵均记 `NA`，冲突细胞整体排除。通过的谱系 SNV 还须与参考和投影相符。
- 在全样本合格细胞中，每个位点至少有 `min_cells_per_site` 个非缺失值，默认 2。指定 `cells` 时按唯一 ID 精确匹配，在选中细胞中移除全缺失或仅有一种非缺失状态的列。随后两种路径都按非缺失细胞计算突变比例，保留严格小于 `max_mut_frac` 的位点，默认 0.8。
- 最终位点上完全缺少观测的细胞列在 `no_observed_sites.txt` 并退出建树。二元 FASTA 把 `NA` 写成 `?`，并增加一条全零的 `REF`。多个细胞即使编码完全相同也各自保留树叶。`distinct_cell_profiles` 统计不含外群的不同编码字符串，单是缺失位置不同也会分开计数。当原细胞名占用 `REF` 或含有 Newick 特殊字符时，`tips.tsv` 提供可逆映射。

## 树方法

| 方法 | 实际实现 | 运行参数 |
|---|---|---|
| `nj`（默认） | phangorn 二元 `phyDat`，`dist.hamming`，NJ，以 `REF` 定根 | `n_bootstrap=100`，与 MP 共用 |
| `ml`（默认） | IQ-TREE `-st BIN -m GTR2+FO+I+R10 -bb 1000 -o REF` | `iqtree_model`、`iqtree_bootstrap`（≥1000）、`threads`（默认 1） |
| `mp`（可选） | NJ 起始树，`pratchet(maxit=1000, k=10)`，ACCTRAN，`REF` 定根 | bootstrap 每次重新求 NJ 起点，`pratchet(maxit=100, k=5)` |

`methods` 可写上述任意非空组合。默认 `seed=1`，传给 R 和 IQ-TREE。历史模型字符串未包含 `+ASC`。树和分支支持度取决于输入位点、缺失值、模型及随机搜索，支持度解读须结合日志。

## 核验运行

- `cell_mutation_matrix_lineage.tsv` 为子集与频率筛选前的全样本矩阵。`filtered_matrix_for_tree.tsv`、`alignment.fasta`、`tips.tsv` 对应实际建树输入。只需核对这些产物时，在运行命令末尾加 `--prepare-only`，状态为 `prepared`。
- 成功的方法各有目录 `nj/`、`ml/` 或 `mp/`，其中 `tree_<method>.nwk` 是经解析核验的定根树，另有 PDF 和 `method.log`。ML 保留 IQ-TREE 原始 `tree_ml.treefile`、报告和日志。超过 200 个树叶的 PDF 显示扇形总览，逐细胞标签和支持度可从 Newick 读取。
- `run.json` 记录配置、输入与实现的 SHA256、筛选计数、方法状态、实际版本和日志警告。`skipped` 说明零匹配、无可用位点、细胞不足等原因；`failed` 表示至少一个步骤失败。逐方法查看记录，失败方法的诊断文件位于 `work_<method>/`。修正原因后使用新的输出目录复跑所需方法。
