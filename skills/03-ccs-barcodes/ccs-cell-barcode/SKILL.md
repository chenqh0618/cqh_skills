---
name: ccs-cell-barcode
description: "仅在用户明确指名 ccs-cell-barcode 时使用。从原始 CCS、统一 HMF9/HMF10 参考和细胞白名单生成逐细胞 HMF 共识。细胞条码最多补救一次编辑，保留每个 UMI 的全部簇，按细胞层最大簇的原始读段数与两种占比筛选，最后标记样本高频与特异候选位点。"
compatibility: "Codex 或 Claude Code。Python 3.11+、pysam、pbmm2、SeqKit，Snakemake 可选。"
disable-model-invocation: true
---

# CCS 到细胞 HMF barcode

cell barcode 是细胞标识，UMI 是原始分组键，最终序列来自 HMF 靶区。每个靶标只用一份统一参考。样本标记在共识完成后计算，不回写序列、分簇或参考。

## 1. 数据与预检

读[输入约定](references/workflow.md)和[共识定义](references/consensus.md)。使用新输出目录，保留历史版本。按样本和 GEM 分区维护唯一键，HMF9 与 HMF10 分库。输入为带质量的 CCS BAM 或四行 FASTQ、细胞白名单及混样库 11 bp 标签 FASTA。已拆样输入指定 sample。

- 从[配置模板](assets/config.example.json)开始。默认 `consensus_method=cluster_vote` 且 `sample_reference=false`。该模式拒绝开启样本参考或传入旧版参考校正参数。核对引物、方向、读长和有效区。项目内置参考采用 91–1170，闭区间 1,080 bp。
- 样本先查完整标签，未命中才用唯一正向引物及其前方实际剩余的 4–10 bp 完整后缀。分别报告完整、7–10 bp、4–6 bp 来源。
- 定向结构为 HMF → 12 nt UMI → 16 nt cell barcode → 尾接头。cell barcode 反向互补后查本样本白名单，UMI 保持 read 方向。先精确匹配，再检查一次替换、缺失或插入，仅细胞和 UMI 均唯一才接受。多种单编辑解释落在同一身份时只计一条。设置 `cell_rescue_max_edits=0` 可做精确对照，最大值为 1。

```bash
python "<技能目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json" --dry-run
python "<技能目录>/scripts/ccs_cell_barcode.py" --config "<项目>/config.json" --resume
```

批次改用 `--batch "<项目>/batch.json"`，见[批次示例](assets/batch.example.json)和 [Snakemake](workflow/Snakefile)。预检核对参考、`analysis_interval`、分样、`cell_rescue_max_edits`、`consensus`、`site_flags` 与 SSD 预算。仅相同输入、配置、代码和环境可续跑。

## 2. 两层聚类和共识

1. 同靶标、同细胞、同原始 UMI 内先分簇。每条 read 只归一个簇。保留全部簇，包括次簇、单 read 簇和不可判簇。每簇按位点投票生成一条共识。
2. 同细胞的所有 UMI 簇共识再分簇。按**共识序列条数**选择唯一最大簇，并列则保留候选、不给最终序列。默认要求这个簇有 **≥3 条原始 reads**，占该细胞全部匹配 reads 的 **≥40%**，且其一级共识条数占该细胞全部 UMI 内簇数的 **≥30%**。三项均含等号，未过线不改选次簇。
3. 最终对获选簇的每条 UMI 簇共识等权逐位点投票。两层都取可测 A/C/G/T 的严格多数，缺测、平票或无严格多数写 N。HMF 默认仅用两种定向差异作为分簇依据，所有实测碱基均可进入投票。
4. `cell_consensus.fasta.gz` 为主共识，至少一位可判。默认允许一个 UMI 提供 ≥3 条 reads。要复现旧双 60% 规则，在新目录显式指定 `min_raw_reads=1` 并把两个比例设为 0.60。按 `supported_pass` 查看复核子集，`cell_consensus.supported.fasta.gz` 仅保留每位获 ≥3 个不同原始 UMI 一致支持、合计 ≥80% 有效区可判的序列。这里额外遮蔽弱支持位点，绝不替换多数碱基。不同簇数不能直接当作不同分子数。

## 3. 标记与交付

单库自动输出 `sample_sites.tsv.gz`，在两套最终序列内分别按细胞计票。凑齐所有动物后执行跨库比较。每个样本与靶标组合只输入一次，输出路径须为新文件。

```bash
python "<技能目录>/scripts/site_flags.py" --runs "<库1>" "<库2>" --output "<项目>/sample_site_flags.tsv.gz"
python "<技能目录>/workflow/compare_tiers.py" --sites "<项目>/sample_site_flags.tsv.gz" --output-dir "<项目>/markers"
```

同一非参考碱基在可判细胞中超过 90% 且可判细胞 ≥100 时标为本样本高频。跨鼠分为共享、其他样本也有一定频率、样本富集候选或对照不足。优先查看两套序列一致的 `sample_specific_sites.tsv`，单版入选的 `sample_specific_review.tsv` 及逐样本 `sample_specific_by_sample.tsv`。输出目录必须新建。查看每个靶标的可比较鼠数和低覆盖动物中的同碱基读出，再解释标记。内置 HMF10 的 419、756 仅加复核标志。

核对 `run_manifest.json` 的 `complete` 与 `state/run.json` 的 `cleaned`。交付 FASTQ、分样和匹配审计、逐 read 证据、原始 UMI 与全部簇、细胞统计与两份 FASTA、逐位点和样本标记、运行清单。按动物、靶标报告回收、并列、最大簇不足 3 条原始 reads 和达到数量要求后两种占比分别失败的数量、UMI 深度、极端扩增和阈值敏感性。[验证范围](references/validation.md)包括合成用例和项目回放。

技术共识不能证实 DNA 型、完整相位、克隆数或祖先关系。单个 UMI 也可能贡献多个簇。以往的单倍型似然、样本参考和谱系导出仅供[显式旧版复现](references/legacy-consensus.md)，与当前文件不可混读。只维护技能时不启动项目全量原始 BAM 分析。
