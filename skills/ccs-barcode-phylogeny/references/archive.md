# parse_barcode_v3 的复核记录

归档项目为 `/public/data/cqh_data/proj_archive/_archived/proj_hmf/proj_hmf10_0316/parse_barcode_v3`。相对路径均以该目录为起点。旧 `config.yaml` 中的绝对路径指向运行时的 `run5`，复核使用归档内实际存放的文件。

## 原流程和已有产物

1. `pipeline/rules/06_mutation_calling.smk` 调用 `call_mutations_v2.py`，以 `res/06_cellConsensus/<sample>/` 下三张表和 `res/ref/ref.fa` 生成突变矩阵。建树选取 `res/results/07_mutation/<sample>/cell_mutation_matrix_lineage.tsv`。
2. 全样本规则在 `08_phylogenetic_tree.smk`，其树目标在归档 Snakefile 的 `rule all` 内被注释。实际留存的是 `09_subsample_phylogeny.smk` 这一分支的结果。该分支由 `filter_matrix_by_cells.py` 选择细胞、去掉恒定或全缺失的位点，再由 `matrix_to_fasta.py` 施加频率阈值。分支结果在 `res/results/09_sub_phylogeny/<sample>/`。
3. 归档 `build_tree.R` 实现 NJ 和 MP，IQ-TREE 命令见规则文件与每个样本的 `tree_ml.log`。实际使用二元模型 `GTR2+FO+I+R10`、1,000 次 ultrafast bootstrap、`REF` 外群和 12 线程。配置中的 NJ/MP bootstrap 次数为 100。

下表根据实际矩阵、Newick 和 IQ-TREE 日志核对。树叶数包含一个人工外群 `REF`。通过 ape 解析后，每棵留存树的细胞叶集合均与同目录最终矩阵完全一致。

| 样本 | 全样本矩阵（细胞 × 位点） | 最终子集矩阵 | 树叶数 | 留存的树 |
|---|---:|---:|---:|---|
| CS6 | 4,187 × 486 | 396 × 318 | 397 | NJ、ML、MP |
| CS7 | 6,008 × 544 | 696 × 505 | 697 | NJ、ML |
| CS8 | 5,906 × 537 | 640 × 471 | 641 | NJ、ML |
| Ctrl4 | 4,300 × 543 | 1,017 × 505 | 1,018 | NJ、ML |
| Ctrl6 | 3,161 × 532 | 664 × 426 | 665 | NJ、ML |
| Ctrl7 | 5,233 × 506 | 1,231 × 479 | 1,232 | NJ、ML |

六份 `tree_ml.log` 都出现 `WARNING: bootstrap analysis did not converge`。文件存在和叶集合一致可核对计算产物，分支支持度的稳定性仍受这一警告限制。其余五个样本的 MP 树未在归档中找到。

## 新技能验证

- **归档 CS6。** 原配置中的子集名单路径在本机已失效。用归档 `filtered_matrix.tsv` 第一列恢复 396 个已入选细胞，在临时目录从 cell consensus 三表重建。全样本矩阵、最终子集矩阵和二元 FASTA 与归档逐字节一致。该检查验证名单之后的处理，无法独立追溯原名单如何选出细胞。396 个细胞有 198 种不同的最终编码谱型。以 100 次 bootstrap 实跑 NJ，核验了 397 个树叶和 `REF` 根位置。
- **现有共识格式。** 使用 `E02_ccsCellBarcodeAll_1122_codex` 已有小规模验证运行 `work/pilot_runs/m46_hmf10_1` 的 m6con2/HMF10。统计表含 16 个 pass、1 个 low_coverage 和 26,119 个无匹配 reads 的该样本细胞。16 个入树细胞、31 个位点、8 种谱型。默认 NJ 和 ML 均得到含 `REF` 的 17 叶树。此次小样 ML 也记录了 bootstrap 未收敛警告。
- **独立复算。** 同一小规模运行的 m4cs14/HMF10 有 10 个 pass 细胞。由共识、变异和统计表独立重算了 10 × 18 个矩阵值（含 4 个缺失值），并核对了包括 `REF` 的 11 条 FASTA，全部一致。该例的 6 种编码中包含仅缺失位置不同的情况。
- **三种方法。** 用合成的 16 个细胞和 120 个二元位点运行 NJ、ML 和 MP。测试将 NJ/MP bootstrap 调为 5 以缩短验证时间，ML 保持 1,000。检查逐方法状态、树叶、PDF 和名称映射。实际测试环境为 Python 3.12.3、R 4.5.3、ape 5.8-1、phangorn 2.12.1、IQ-TREE 3.0.1。环境文件给出依赖范围，具体运行版本写在每次运行的 `run.json` 和方法日志中。

重做归档抽查时，从归档目录执行下列命令生成匹配名单，将输出及运行配置放在独立的新分析目录。`config.example.json` 的路径按配置位置调整。

```bash
awk -F '\t' 'NR > 1 {print $1}' res/results/09_sub_phylogeny/CS6/filtered_matrix.tsv > "<分析目录>/cs6_cells.txt"
```

配置的 `cells` 指向这个文件，再用 `--prepare-only` 生成矩阵与 FASTA，分别与 `07_mutation/CS6`、`09_sub_phylogeny/CS6` 下对应文件执行 `cmp`。若需执行包括三个外部方法的回归测试，启用以上运行环境后执行：

```bash
CCS_PHYLO_TEST_TREES=1 python -B -m unittest discover -s "<skill目录>/tests" -v
```
