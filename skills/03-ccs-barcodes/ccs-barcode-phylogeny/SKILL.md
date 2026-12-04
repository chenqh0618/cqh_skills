---
name: ccs-barcode-phylogeny
description: "仅在用户指名 ccs-barcode-phylogeny 时，从 HMF 细胞共识和变异证据按样本、靶标构建谱系树。默认 NJ 和 ML，可指定 MP 或细胞子集。"
compatibility: "Codex 或 Claude Code。按方法使用 Python、R 或 IQ-TREE，环境文件随目录提供。"
disable-model-invocation: true
---

# 从 cell consensus barcode 构建细胞谱系树

用户指名 `$ccs-barcode-phylogeny` 或 `ccs-barcode-phylogeny` 时使用。HMF barcode 提供参与建树的谱系位点，cell barcode 标识树叶上的细胞。

1. **定位共识证据。** 确定一个样本、一个靶标、匹配的参考 FASTA 和共识结果目录。按[输入契约](references/workflow.md)选择 `archive-v3` 或 `ccs-cell-barcode`。前者使用归档单样本目录，后者在上游共识输出内按样本选择，并关联 `cell_key`、状态和证据标记。只有分子 FASTA 时，先定位配套的参考坐标表、逐细胞变异表和统计表。
2. **明确入树细胞。** 全样本使用通过该输入格式筛选的细胞。指定亚群时提供单列细胞列表并核对 ID 格式，报告提交数、匹配数及未匹配 ID。多个样本或靶标分别运行，各用一个新输出目录。
3. **运行。** 复制[配置示例](assets/config.example.json)，填写实际路径。默认以 C→T、G→A SNV 构建二元矩阵，使用全零外群 `REF`，运行 NJ 与 IQ-TREE ML。用户指定 MP 时将 `mp` 写入 `methods`。需要复核矩阵、频率阈值或指定方法时查阅[算法与参数](references/workflow.md)。项目示例的历史命令和产物见[归档复核](references/archive.md)。

```bash
python -B "<skill目录>/scripts/run_phylogeny.py" --config "<分析目录>/analysis.json"
```

命令中 `<skill目录>` 指本技能目录的绝对路径，`<分析目录>` 指存放本次配置的目录。

4. **交付。** 从 `run.json` 读取实际入树的细胞、位点、不同编码数和各方法状态。给出矩阵、二元 FASTA、树文件和 PDF 的位置。完成目录中的树均已核验叶集合及 `REF` 根位置。报告 ML 的 bootstrap 收敛警告。不同编码数包含缺失模式的差异，不能直接估算克隆数。相同编码的细胞之间缺乏可区分分叉顺序的 barcode 证据。`REF` 代表假定的全零状态，亲缘关系是基于所保留位点的推断。
