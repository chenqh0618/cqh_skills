---
name: ccs-cell-barcode
description: "仅在用户明确指名 ccs-cell-barcode 时使用：从 CCS、HMF9/HMF10 参考和细胞白名单获取匹配细胞的逐 read 靶序列及细胞共识序列。"
compatibility: "Codex 或 Claude Code。Python/pysam、pbmm2、seqkit，Snakemake 可选。"
disable-model-invocation: true
---

# CCS → 匹配细胞的 HMF barcode 序列

交付两个层级：保留质量值的匹配 read 靶序列，以及按 cell–UMI、cell 两级计算的共识序列。这里 **HMF barcode 是靶序列，cell barcode 是细胞身份，UMI 是分子分组标签**。任务到序列与证据交付结束；建树、Seurat 注释和差异表达另按用户任务处理。

## 1. 核对输入与建库结构

读取 [输入、参数与输出约定](references/workflow.md)。定位 CCS BAM/FASTQ、cell whitelist、输出目录；参考选择内置 `hmf9` / `hmf10`，实际构建体不同时提供外部 FASTA。混样 CCS 另需 sample-tag FASTA；已拆样 CCS 显式指定 sample。

样本标签和白名单以文件实际内容为准。选择参考不会自动设置标签长度、接头或读长过滤。内置 HMF9/HMF10 默认只在原坐标 91–1170 内调用变异和统计覆盖；其他引物设计显式设置 `analysis_interval`，依据和口径见[有效区间](references/workflow.md#生物学有效区间)。

本项目已验证的布局是 `…HMF… → UMI(12) → cell barcode(16) → 尾接头`，三代 cell barcode 对应白名单的反向互补。其他建库在运行前用小样本确认布局与读长。输入与原有结果只读；新分析写到独立输出目录。

完成条件：每个 CCS 文件的样本来源可确定，参考目标与白名单可解析，所选布局有项目证据，参数已写入配置。

## 2. 配置并执行

复制 [配置模板](assets/config.example.json) 到目标项目后填写实际路径。模板的三个长度阈值来自 HMF10 示例，不通用：HMF9 或读长未知时设为 `null`，先检查小样本分布。

使用已有合适环境；需要新环境时采用 [环境文件](assets/environment.yaml)。实际版本由运行记录保存，不把环境文件当成锁定版本。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json"
```

命令中 `<skill目录>` 指本技能目录的绝对路径，`<项目>` 指存放配置的项目目录；references 中的命令沿用同一写法。

完整链路：参考比对与方向统一 → 样本分配 → 尾接头定位 → sample 内白名单精确匹配 → 提取匹配 reads 的靶序列 → UMI 共识 → cell 共识 → 输出一致性核验。

多个独立文库使用 `--batch "<项目>/batch.json"`（[批次示例](assets/batch.example.json)），可与 `--dry-run`、`--resume` 组合；通过 Snakemake 调用时使用[同一原生流程](workflow/Snakefile)。启动前按 [并行、SSD 与恢复](references/workflow.md#并行ssd-与恢复) 检查并发、CPU 预算和缓存空间。失败时用同一配置加 `--resume` 继续。

默认沿用已确认的项目加权规则。运行或解释共识时读取 [共识规则与序列含义](references/consensus.md)，尤其区分加权比例与普通比例、UMI 组大小与位点支持 read 数、参考坐标投影与从头组装。

完成时，持久输出中 `run_manifest.json` 的 `status` 为 `complete`，`state/run.json` 的 `scratch_state` 为 `cleaned`。

## 可选：按样本适配参考并重新调用

用户要求按样本参考分析时使用。从原始 CCS 启动时在库配置设置 `"sample_reference": true`；已有匹配 read 证据时使用 `python "<skill目录>/scripts/ccs_cell_barcode.py" --sample-reference "<项目>/sample_reference.json"`。替换规则、配置和产物见[固定坐标的样本参考](references/sample-reference.md)。

## 3. 核验并交付

- 对照 `qc_summary.tsv` 核验筛选、匹配、细胞汇总；read FASTQ 与映射表必须一一对应。
- 抽查原始 read、标准方向 cell barcode、样本与白名单 cell ID，核对插入/缺失在最终序列中的表达。
- 交付 `matched_reads.fastq.gz`、`read_cell_map.tsv.gz`、`cell_consensus.fasta.gz`，同时给出统计、变异证据与运行记录入口。说明通过、低覆盖、歧义和无匹配细胞数量。
- 无匹配、低质量或低覆盖不等于无突变；参考投影 FASTA 的非变异碱基也不能据此解释为独立验证的野生型。`pass` 只表示该流程覆盖和冲突检查通过。

相同输入、代码、配置与软件可用 `--resume` 复用完整阶段；改变任一项时使用新输出目录。恢复时首先检查上游状态，避免混用旧结果。仅为创建或安装本技能，不启动用户项目的全量分析。

最终简洁报告产物位置、实际参数、验证范围与剩余限制。测试方法和已验证范围见 [验证记录](references/validation.md)。
