---
name: ccs-cell-barcode
description: "仅在用户明确指名 ccs-cell-barcode 时使用。从 CCS、HMF9/HMF10 参考和细胞白名单获取逐 read 靶序列及细胞共识，支持截短样本标签补救、细胞条码一次编辑补救、UMI 边界调整和匹配分级。按完整单倍型分簇，以质量加权生成 UMI 共识并结合 RNA 编辑模型推断细胞 DNA 候选。"
compatibility: "Codex 或 Claude Code。Python/pysam、pbmm2、seqkit，Snakemake 可选。"
disable-model-invocation: true
---

# CCS → 细胞匹配、UMI 与 HMF 共识

交付匹配 reads 的 HMF 靶序列和质量值、每个 UMI 的共识、细胞 DNA 单倍型候选和支持证据。HMF barcode 是靶序列，cell barcode 标识细胞，UMI 用于分子分组。建树、注释和差异分析另按任务开展。

## 1. 核对输入

先读[输入、参数和输出约定](references/workflow.md)，准备带质量值的 CCS BAM 或 FASTQ、参考、样本内细胞白名单和独立输出目录。输入和已有结果只读。

- 内置 HMF9/HMF10 默认在原参考 91–1170 统计覆盖和变异。换构建体可提供外部 FASTA。核对实际引物及 [分析区间](references/workflow.md#生物学有效区间)。
- 混样输入提供 11 bp 标签 FASTA。已核验的 HMF9/HMF10 自动取得引物，其他混样参考需指定 `sample_assignment.primer`。已拆样输入直接填写 `sample`。
- 本项目的定向 read 结构为 `…HMF… → UMI(12) → cell barcode(16) → 尾接头`。细胞条码反向互补后查白名单，UMI 保持定向 read 上的序列。其他建库先用少量 reads 确认长度和方向。

## 2. 匹配和分级

1. [样本分配](references/workflow.md#样本分配)优先查找完整标签。无完整命中时，以唯一正向引物定位并精确核对全部残留标签后缀，默认 4–10 bp。反向或歧义命中不再补救。
2. 定位唯一合格正向尾接头，在已分配样本内先精确匹配细胞，命中标 1 级。未命中时同时尝试一次缺失、替换或插入，按每个窗口独立检查长度和碱基、截取 UMI。标准布局下 15、16、17 bp 条码分别需要接头前至少 27、28、29 bp。
3. 仅在细胞和 UMI 都唯一时接收补救结果，标 2 级。多种解释指向相同身份时保留全部解释，read 只计一次。[等级](references/workflow.md#细胞匹配与分级)只反映细胞匹配方式，与样本分配来源分开记录。
4. [reads → UMI](references/consensus.md) 只保留定向 C→T、G→A。按完整判别串分簇，簇内用 Phred 和匹配等级加权，按原始 read 数选主簇并保留次簇冲突。
5. [UMI → cell](references/consensus.md) 每个原始 UMI 至多贡献一个分子观察。候选必须可回查完整 read。结合 RNA 表观回复概率对完整 DNA 候选排序，多个型各有充分支持时保留全部，排除出单型 FASTA。

## 3. 配置并执行

复制[配置模板](assets/config.example.json)并填写实际路径。使用新的输出目录，从含质量的 CCS 启动。旧逐位点投票参数和缺少对齐质量、匹配等级的数据库不能用于本流程。模板中的读长与比对长度阈值来自 HMF10 示例。HMF9 或读长未知时先把三个长度阈值设为 `null`，检查预检样本的分布。优先复用已有环境，必要时使用[环境文件](assets/environment.yaml)。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json"
```

检查预检中的 `algorithms`、引物、最短后缀、条码及转录方向、区间和 `consensus`。基础与高背景 RNA 回复率、补救权重是未校准的工作假设，换体系须复核。多个文库使用 `--batch "<项目>/batch.json"`（[示例](assets/batch.example.json)）。原生入口和 [Snakemake](workflow/Snakefile) 共用[资源预算、检查点与清理规则](references/workflow.md#并行ssd-与恢复)。同一输入、配置、代码与软件可加 `--resume` 续跑，有变化时使用新输出目录。

按样本适配参考时，在库配置设置 `"sample_reference": true`。仅校正 C→T、G→A。每个有见证的可信 UMI 单倍型独立计票，同一原始 UMI 的覆盖仅计一次。默认每位有效 UMI ≥100、有效比例 ≥50%、ALT 票占比 >90% 才替换。持有完整来源运行与经核验的匹配数据库时，可用 `--sample-reference "<项目>/sample_reference.json"` 独立重算。参数和证据见[样本参考](references/sample-reference.md)。

## 4. 核验与交付

- 核对 `run_manifest.json` 中 `status=complete`，以及 `state/run.json` 中 `scratch_state=cleaned`。
- 用 `sample_assignment_summary.tsv`、`cell_matching_summary.tsv` 和 `qc_summary.tsv` 汇总样本来源、1 级和 2 级匹配数、细胞与 UMI 歧义数。两级之和应等于 `matched`。特别检查 4–6 bp 的短后缀。
- 核对 FASTQ 与映射按 `read_key` 一一对应。抽查原始窗口、白名单细胞、UMI 和变异证据。
- 启用样本参考时核对 `sample_reference/references/index.tsv`、`sample_reference/calls/reference_counts.tsv.gz` 与 `change_support.tsv`，区分单倍型票、去重 UMI 数和原始 read 支持。
- 交付 `matched_reads.fastq.gz`、`read_cell_map.tsv.gz`、`umi_stats.tsv.gz`、`haplotypes.tsv.gz`、`cell_stats.tsv`、`cell_consensus.aligned.tsv.gz`、`cell_consensus.fasta.gz` 和运行记录入口。
- 报告原始与完整入簇 UMI 数、次簇冲突、多型、RNA 例外、低深度和最终可判比例。默认严格输出至少需要 3 个独立完整 UMI、80% 可判碱基。`pass` 只代表满足筛选要求，不能证实 DNA 真值或单拷贝。

[测试与验证范围](references/validation.md)列出回归依据。仅为创建或安装本技能时不启动项目全量分析。
