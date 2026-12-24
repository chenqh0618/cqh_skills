---
name: ccs-barcode-reads
description: "从原始 PacBio CCS BAM、记录条码参考、sampleTag 和细胞白名单分配 sample、cell barcode 与 UMI。按样本和靶标交付保留完整序列的比对 BAM、逐 read 元数据、样本参考、有效区、C/G 谱系位点及离线 QC。内置 HMF9/HMF10 cDNA 读段结构和原始参考，也支持同结构的自定义 recode barcode 文库，止于读段证据层。"
---

# CCS 读段匹配与样本参考

## 1. 核对输入

先读[输入和匹配规则](references/workflow.md)。每库指定一个已知记录靶标，多个 BAM 可属于同一文库。分库处理不同靶标或混样方案。预拆样文件可直接指定 sample。保留原始 UMI，不合并邻近序列，不执行细胞共识或聚类。

**HMF9 / HMF10 cDNA** 的[原参考与读段结构](references/builtin-references.md)已内置。用 `"reference": {"builtin": "hmf9"}` 或 `"reference": {"builtin": "hmf10"}` 同时加载 1,170 bp 原参考、正向引物、11 bp 标签设计、91–1170 候选区、UMI12、反向互补 cell16 和尾接头。查看任一设计及完整原序列可执行 `python3 "<技能目录>/scripts/ccs_barcode_reads.py" --show-builtin hmf9`。

按本库登记表提供 [Fi 编号与样本名的对应关系](assets/hmf9.example.json)，也可沿用[标签 FASTA](assets/config.example.json)。不同库可以复用同一 Fi 编号，不推测样本身份。核对白名单和 GEM 分区。自定义参考需指定实际引物、方向和生物学区间。多库见[批次配置](assets/batch.example.json)。

## 2. 预检与执行

Linux，Python ≥3.11、pysam、pbmm2、SeqKit。见[环境](assets/environment.yaml)。使用新的持久输出目录和独立、已存在的缓存根目录。命令中的 Python 须能导入 pysam，工具可在 PATH 或配置的绝对路径中。

```bash
python -B "<技能目录>/scripts/ccs_barcode_reads.py" --config "<项目>/library.json" --dry-run
python -B "<技能目录>/scripts/ccs_barcode_reads.py" --config "<项目>/library.json" --resume
```

多库用 `--batch "<项目>/batch.json"` 替换 `--config`。真实执行才读取全部 CCS。只在输入、配置、代码和软件未变时续跑。维护技能时使用合成数据和已有小样验证，不启动项目全量分析。

## 3. 核对交付

查看[产物和统计定义](references/outputs.md)。单库 `report.html` 概览各步损失和覆盖曲线，`qc/recovery.tsv` 便于多库汇总。确认 `run_manifest.json` 的 `status=complete`、`scratch_state=cleaned`。批次还需核对每库状态。

- `samples/<sample>/<target>/matched.bam` 始终比对到原参考，保留两端序列、质量及所有匹配 reads。按 BAM 标签 `zk` 连接 `read_metadata.tsv.gz` 的 `read_key`。按需运行 `scripts/export_fastq.py --bam <matched.bam> --output <新文件.fastq.gz>` 导出对齐靶段。
- 仅在估计参考和有效区时去掉最深的至多 10% UMI，边界并列整组保留。逐位置以剩余全部 reads 为覆盖分母，以该位 Q≥20 的实测 A/C/G/T 为 ALT 频率分母。
- 有效区内单一 ALT 严格超过 80%、可测 UMI ≥100 且 ALT 涉及 ≥3 个细胞才替换样本参考。默认有效区覆盖率 ≥50%。按校正后参考的 C/G 确定候选谱系位点。以上门槛可配。

交付时说明各库输入、分样、精确和补救匹配、UMI 与细胞回收。指出极端扩增、排除的 reads 比例、低支持位点以及与 UMI 等权判断不一致的替换。样本背景可能包含广泛共享的编辑，不能单凭它推断祖先 DNA、细胞共识或克隆关系。验证范围见[验证记录](references/validation.md)。
