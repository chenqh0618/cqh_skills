# 产物、阈值与证据边界

## 每个样本与靶标

在 `samples/<sample>/<target>/` 中读取以下文件。零匹配也生成可打开的空 BAM 及索引、表头、全部白名单状态、全长原参考副本和逐位置零深度统计。

| 文件 | 用途 |
|---|---|
| `matched.bam`、`matched.bam.bai` | 原参考坐标排序的匹配主记录，保留完整 SEQ、QUAL 和两端 soft clips |
| `read_metadata.tsv.gz` | 每条匹配 read 一行，顺序与 BAM 一致。按列名和 read_key 关联 |
| `umi_stats.tsv.gz` | 每个 cell_key × 原始 UMI 的匹配数、精确和补救数、是否参与估计 |
| `cell_stats.tsv.gz` | 全白名单的 reads、UMI、最大 UMI 深度与占比、估计池中的组数与 reads 数 |
| `identity_qc.tsv` | 身份窗口最低质量、接头和引物观测、匹配类型的频数。各指标不可相加 |
| `raw_reference.fasta`、`sample_reference.fasta` | 两份等长序列，FASTA 记录名均为靶标。前者与 BAM 对应，后者是样本背景 |
| `site_statistics.tsv.gz` | 原参考全长逐位点统计，包含无覆盖和设计区外的位置 |
| `background_mutations.tsv` | 实际写入样本参考的替换及完整证据 |
| `effective_regions.bed` | 有效位置按相邻坐标合并为不重叠的 0-based 半开区间，无表头，不跨缺口 |
| `lineage_sites.tsv` | 有效且样本参考为 C 或 G 的位置，含方向、分母、替换依据、复核标志 |
| `summary.json` | 样本回收、估计池、替换、低支持和谱系位点计数 |

## 读段身份

BAM 保留原 QNAME、原文库 read group 和可保留的输入标签。新增 `zk:Z`（read_key）、`zs:Z`（样本）、`CB:Z`（白名单正向条码）、`UR:Z`（原始 UMI）、`zg:i`（1 精确，2 补救）。已有标签与新增值冲突会报错。以 `zs` 为分样结果，原始 `@RG` 仍描述来源文库。跨库关联时加入 library。独立运行之间相同比对起点的 read 可能重排，按 read_key 对齐后比较内容。多输入合并时要使用相容的 read group 定义。

元数据含完整标签或实际后缀、匹配方法 `exact / primer_suffix / provided`、引物状态、方向、尾接头位置及 MapQual、CIGAR、原始长度、rq、np 等。所有 read 窗口均相对于 BAM 中定向后的完整序列。区间为 0-based 半开，位点表的 pos 为原参考 1-based。

- `cell_barcode_raw` 保留方向转换前的实测窗口。等效多解的窗口、类型和长度列均以逗号对应排列。质量取所有等效窗口的最低值。预拆样的标签相关列为空。
- `umi_size` 为同样本、同靶标、同细胞、同原始 UMI 的全部匹配 reads 数。`used_for_reference=0` 仅表示该 UMI 未用于本次估计。BAM、元数据以及按需 FASTQ 都包含这些读段。
- `callable_bases` 为全参考直接测得的合格碱基数，`effective_covered_bases` 为其中落在最终有效区域的数量，二者均逐 read 计算。
- 用 `export_fastq.py` 导出的靶段为 `[query_start,query_end)`，保留插入和碱基质量，去掉 soft clips。FASTQ 标题用 read_key，输出须为新文件。

## 参考估计

在每个样本 × 靶标内按 UMI size 降序，从最大深度起按整组剔除。上限为 `floor(trim_top_fraction × UMI总数)`。若下一档同深度 UMI 的数量超过剩余额度，则该档及后续全部保留。例如 30 个 UMI 均为单读时不排除任何组。以 `trim_budget`、`excluded_umis`、`excluded_reads` 核对实际影响。

从剩余读段按原始 CIGAR 逐位置投影。精确和补救身份等权。仅 M、=、X 上的 A/C/G/T，原参考也为 A/C/G/T，且质量 ≥ `filters.min_base_quality`（默认 20）时有碱基票。未覆盖、低质量、N、删除、跳过均无票。每条 read 每位至多一票，不按质量额外加权。

| 位点字段 | 定义 |
|---|---|
| `remaining_reads` | 此样本和靶标参与估计的全部匹配 reads，包含在该位没有覆盖的 reads |
| `depth`、`missing` | 合格四碱基票数之和，以及 remaining_reads 减去该和 |
| `reads_A/C/G/T`、`reads_fraction_A/C/G/T` | 四种实测碱基的独立计数和各自占 depth 的比例。零分母为 NA |
| `coverage`、`effective` | depth / remaining_reads。仅设计区内有有效分母且覆盖率 ≥ min_coverage 的可评估位置进入有效区 |
| `callable_umis`、`callable_cells` | 至少一条合格观测的不同 UMI 组和不同细胞数 |
| `umi_support_*`、`cell_support_*` | 有至少一条该碱基合格读段的不同组和细胞数。同一组或细胞可支持多个碱基 |
| `umi_votes_*`、`voting_umis`、`umi_fraction_*` | 组内合格读数严格过半的碱基获该组一票。无多数则该位弃权。比例分母为非弃权组数 |
| `ins_anchor_reads`、`deleted_reads` | 插入左锚点的读数、被删除位置的读数。均要求左锚点有合格观测，插入还要求序列为 A/C/G/T 且平均质量达标。仅用于审计 |
| `read_alt`、`umi_alt`、`discordant` | 分别按 reads 与 UMI 投票，超过 alt_frequency 的单一非参考碱基。两者不同则标 1，包括仅一方过线 |
| `raw_ref`、`sample_ref`、`reason` | 原始碱基、最终碱基、替换或保留原因 |

默认 `min_coverage=0.50`。仅有效区内同一 ALT 严格超过 `alt_frequency=0.80`、该位可测 UMI ≥ `min_callable_umis=100` 且支持该 ALT 的不同细胞 ≥ `min_alt_cells=3` 时替换。80/100 不替换，81/100 还须满足 UMI 与细胞门槛。可测 UMI 包括有实际观测但投票弃权的组。UMI 等权统计只作复核，不额外过滤。

`replaced` 表示已替换。检查 `outside_design`、`ambiguous_reference`、`no_callable_reads`、`low_coverage`、`no_dominant_alt`、`low_umi_support` 和 `low_cell_support` 区分原参考保留的原因。样本层 `no_matched_reads`、`no_effective_sites`、`insufficient_umis` 分别表示无匹配、无有效位、所有有效位置均不满足 UMI 数门槛。`ok` 表示有位置可评估，不保证每位均可校正。

参考估计只改写样本 FASTA 内的单碱基，保持原始坐标及 BAM。有效位置中按校正后的 C、G 分别给出 C→T、G→A 方向。这些是候选观测位置，不代表已发生谱系编辑。样本间比较保留原参考和各自有效位置集合，限制在可比较坐标内。

## 库级 QC 与复现

- `qc/raw_qc.tsv` 与 `qc/raw_distributions.tsv` 记录每份原始 BAM 的长度、passes、质量和缺失量。rq ≥0.99 / 0.999 为 read Q20 / Q30，分母限有效 rq。用向下取整的 −10 log10(1−rq) 统计 QV，rq=1 单列。碱基 Q20 / Q30 按 Phred 0–93 的实际 QUAL 计。分位数使用 nearest rank。
- `audit/alignment.tsv.gz` 按主记录给出过滤结果与接头搜索片段数。`audit/assignment.tsv.gz` 对通过比对筛选的每条 read 给出分样和细胞结果。未分样 read 没有细胞判定。
- `qc/flow.tsv`、`losses.tsv` 给出各阶段的输入和去向，`assignment.tsv`、`cell_matching.tsv` 展开分样来源与匹配等级。未分配到样本的 reads 只计入库级损失。
- `qc/recovery.tsv` 包含样本回收、窗口质量、扩增、参考和谱系计数，`qc/distributions.tsv.gz` 为全白名单每细胞 reads、UMI 和每 UMI 读深的频数。细胞回收率分母是本样本全白名单。跨靶标汇总细胞时先按样本和细胞去重。
- `state/` 记录阶段回执，`logs/` 保留外部工具日志。审核 `config.resolved.json`、`run_manifest.json`、样本数以及 BAM、映射、UMI 和细胞读数是否相符。仅在最终对账完成后自动清理本次缓存。续跑时复核交付文件 SHA256。
