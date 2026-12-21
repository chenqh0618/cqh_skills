# 输入、运行与输出

## 输入

配置接受 JSON；YAML 另需 PyYAML。相对输入/输出路径以配置文件所在目录为基准。

`inputs` 每项有唯一 `id`、CCS `path`、`sample`。支持 BAM、四行 FASTQ 和 gzip FASTQ。一个文件含多个样本时使用 `sample: null` 并提供 `sample_tags`；已拆分文件填写 sample，可令 `sample_tags: null`。原始 subreads、FASTA、缺少质量值的 reads 不作为可靠序列输入。

同一输入的原始 read ID 必须唯一，多个输入通过 `input_id::read_id` 区分。FASTQ 标题首个空白前字段为 read ID。预检逐条检查四行结构、非空 ID、序列与可打印质量的等长性。按文件将输入条数与 BAM 主记录数对账，外部比对报告跳块或错误时停止。对大型 BAM 建议另填 `execution.expected_primary_reads`。

参考有两种互斥配置：内置 `"reference": {"builtin": "hmf9"}`（或 `hmf10`，名称不区分大小写），外部 `"reference": {"fasta": "data/custom.fa", "target": "custom_target"}`。内置参考无需额外路径，随 skill 搬迁仍可用，加载时核对文件与序列 SHA256；来源见 [内置参考说明](builtin-references.md)。外部 FASTA 可含多个记录，需要指定本次唯一目标。单记录可省略 target。样本与目标名只允许字母、数字、点、下划线和短横线，禁止独立的 `.` 和 `..`。不能同时指定 builtin 和 fasta，也不能给内置参考指定冲突的 target。

生效配置会将内置名称解析为包内 FASTA 的实际路径和 target，运行记录保留实际参考的 SHA256。比对索引写入本次运行的 SSD 子目录。HMF9/HMF10 分别运行。样本分配使用按原参考统一方向的完整 read，保留前端未对齐序列。

### 生物学有效区间

E02 的 `config/sample_tag.effective.tsv` 中，去掉样本标签后，24 条 HMF9 正向引物的靶特异区均唯一匹配原参考 70–90，24 条 HMF10 唯一匹配 71–90（1-based，含两端）。两者均从 91 起调用。样本分配仍利用 read 前端的标签。

顶层参数 `analysis_interval` 接受原参考坐标上的闭区间，如 `[91,1170]`；设置为 `"full"` 可按全长调用。省略时，靶标名和碱基序列 SHA256 均匹配内置 HMF9/HMF10 即采用本项目 cDNA 区间，其他参考用全长。同一参考用于不同引物设计时应显式填写实际区间。解析后的起止坐标写入 `config.resolved.json` 和运行记录。

有效区内实际确定的碱基数为 `resolved_bases`，分母为区间长度（默认 1,080）。`supported_bases` 还要求逐位点的不同原始 UMI 支持。主共识要求最大簇至少 3 条原始 reads、原始占比 ≥40%、一级共识占比 ≥30% 且至少一位可判（默认），复核版默认至少 864 位可判。所有匹配 reads 和全部 UMI 内簇均进入相应分母。固定坐标投影在区间外写 N，位置 745 仍对应原坐标 745。SNV、INS 以锚点判定，DEL 的锚点和全部被删碱基都必须在区间内。跨界 DEL 在该 read 区内涉及的被删碱基视为不可评估。

### 样本分配

`sample_tags` 是 FASTA，标题为样本名，序列为 11 bp A/C/G/T 标签。同序列映射多个样本时报错。不同混池复用标签时，每库使用自己的 FASTA 和配置。已指定 sample 的输入直接按 `provided` 计数，包括混合使用已拆样与混样文件的情况。

默认配置可省略，完整写法为

```json
{
  "sample_assignment": {
    "primer": null,
    "min_suffix_length": 4
  }
}
```

对于混样文件，靶标名和序列 SHA256 与内置 HMF9/HMF10 一致时，可自动取得项目引物。其余参考须指定目标方向的 `primer`。标签长度、碱基、引物或窗口不满足要求时预检报错。已指定样本的文件不依赖引物或标签。

**第一步，完整标签优先。** 在定向 read 的前 `filters.sample_search_bases` 个碱基内（默认 100）查找标签及其反向互补的完整 11 bp 序列。选择最左命中。同一位置若对应不同样本或方向，记为 `ambiguous_sample`。反向优先记为 `reverse_sample_tag`。已分配、反向和歧义都不进入第二步，即使后续未命中细胞白名单也不改分样本。

**第二步，引物定位。** 仅当上述窗口内没有完整命中时，搜索完整正向引物靶特异段，序列不含 sample tag。引物必须完全落在搜索区内，且在整条 read 上只有一个正向命中。使用的项目引物如下。

| 靶标 | 正向引物靶特异段 | 原参考坐标（1-based） |
| --- | --- | --- |
| HMF9 | `CATCGGCGATCGTGCCAAGGC` | 70–90 |
| HMF10 | `ATCGCCGCCCAGACTGTTGC` | 71–90 |

设引物前有 k 个碱基。只在 `min_suffix_length ≤ k ≤ 10` 时比较 read 的前 k 位和各样本标签的末 k 位。仅唯一精确匹配可以分配。以 `CGACTAACCTG` 为例，`ACCTG` 可匹配其 5 位后缀，`TCCTG` 不会缩为 `CCTG` 重试。样本标签只做精确比较，完整标签错配时不截短重试。

`min_suffix_length` 可取 4–10 的整数。项目 6 个标签从末 4 位开始都可区分，但 4–6 位的最小汉明距离仅为 1。若需更保守的对照，设为 7 并使用新输出目录。换引物设计时显式填写目标方向的 `primer` 和实际 `analysis_interval`，两者独立生效。在其他数据上先验证方向、引物和标签集。不同样本共享同一后缀时，该长度的歧义命中不分配。

单库 `--dry-run` 的 `effective_config.sample_assignment` 展示引物和最短后缀。单库和批次的 `algorithms.sample_assignment` 按输入 ID 报告 `two_step` 或 `provided`，`algorithms.cell_matching` 为 `exact_then_one_edit`。`algorithms` 写入运行清单，仅用于描述实际算法。配置只接受已定义的参数。

### 细胞白名单

白名单可用 `Ctrl6_ACCCTCACAGGTGTTT-1` 这样的单列列表，或带表头 TSV：

```tsv
sample	cell_barcode	cell_id
Ctrl6	ACCCTCACAGGTGTTT	Ctrl6_ACCCTCACAGGTGTTT-1
CS6	AAACCCAAGCCTTCTC	original_cell_identifier
```

TSV 的 cell_id 可省略。只有 `AAAC…-1` 的列表需能确定唯一样本。数字后缀从匹配键去掉，原 cell ID 保留。同样本、同 barcode 对应不同 cell ID 时停止，避免合并不同 GEM 分区；不同分区应使用不同 sample。

匹配键为 `(sample, whitelist_forward_barcode)`，导出唯一 `cell_key=sample_barcode`。同 barcode 在不同样本中独立。额外白名单细胞仍记录为 `no_matched_reads`。

### 细胞匹配与分级

样本确定后，用 SeqKit fish 在完整定向 read 上定位正向尾接头。只保留分数达到 `adapter_min_score` 的区间，重复的相同区间合并。无命中记为 `no_tail_adapter`，多个不同区间记为 `multiple_tail_adapters`。细胞匹配不会改变样本归属。

设接头起点为 p，白名单条码长度为 C（至少 2），UMI 长度为 U（至少 1）。对每个候选长度 L 都检查 p ≥ L+U 且 `seq[p-L-U:p]` 全为 A/C/G/T。条码取 `seq[p-L:p]`，按 `cell_orientation` 转到白名单方向。UMI 取 `seq[p-L-U:p-L]`，方向保持不变。下标从 0 开始，右端不含。

优先用长度 C 的合格窗口精确查本样本白名单，命中标 1 级。若该窗口不合格或未精确命中，对同一接头并列检查以下候选。每条 read 最多允许一次编辑。

| 相对白名单的观测 | 条码长度 L | 标准布局最少上游长度 | 判定 |
| --- | --- | ---: | --- |
| `deletion` 缺失 | C−1 | 27 bp | 白名单条码去掉一位后与观测序列相同 |
| `substitution` 替换 | C | 28 bp | 两个等长序列仅一位不同 |
| `insertion` 插入 | C+1 | 29 bp | 观测序列去掉一位后与白名单条码相同 |

较长窗口缺少上游碱基或额外包含 N 时，仍检查合格的较短窗口。所有窗口都过短记为 `short_barcode_region`。长度足够但所有可用窗口均含非 A/C/G/T 碱基时记为 `ambiguous_barcode_or_umi`。UMI 不做纠错，也不用已有分子深度打破并列。

**合并判定。** 同聚物中的多个等效编辑位置先去重。无候选为 `not_in_sample_whitelist`，跨细胞冲突为 `ambiguous_cell_barcode`，细胞唯一而 UMI 不同为 `ambiguous_umi`。这些 reads 仅进审计。补救候选仅有一个细胞且所有可行解释的 UMI 相同时接受为 2 级，保留所有匹配长度和类型，输出和分组只计一次。

**分级只反映细胞匹配方式。** 后缀分样的 read 仍可精确匹配细胞。两级 reads 进入同一 UMI 组并等权投票。默认 `cell_rescue_max_edits=1`，改为 0 仅允许精确匹配。不能设为 2 或更高。每个有效观测窗都与白名单独立核对，`read_cell_map.tsv.gz` 的 `cell_edit_distance` 对应 0 或 1。多解不相加。

## 参数的实际含义

| 参数 | 含义 |
| --- | --- |
| `layout.tail_adapter` | 目标方向上的尾接头 |
| `cell_length / umi_length` | 从接头起点向前依次截取 cell barcode、UMI，默认 16、12 |
| `cell_orientation` | `reverse_complement` 或 `forward`，将 cell barcode 转到白名单方向；UMI 保持目标方向 |
| `min_mapq` | pbmm2 MAPQ，默认 ≥20 |
| `min_read_length / max_read_length` | 完整 CCS 长度；默认 `null`，不限制 |
| `min_aligned_bases` | aligned query 长度，含插入、不含 soft clips；默认 `null`，不限制 |
| `sample_search_bases` | 定向 read 前端搜索区，默认 100 bp。混样输入要求能容纳完整标签以及完整引物加最短后缀。 |
| `adapter_min_score` | 唯一正向尾接头的 fish 分数，默认 ≥5 |
| `min_base_quality` | 默认 Q20，允许 1–93 的整数。插入检查片段平均质量，缺失要求可用锚点 |

`consensus_method` 默认 `cluster_vote`。方法、适用条件和判定顺序见[共识说明](consensus.md)。从[当前模板](../assets/config.example.json)填写，旧版参数会在预检中被拒绝。

默认模式只使用统一参考，`sample_reference` 省略或为 false。不要传入 `sample_reference_config` 或 `lineage`。通过 `review_positions`、`site_flags` 配置后验标记，这些参数不影响共识。历史文件只能使用[显式旧版](legacy-consensus.md)复现。

## 并行、SSD 与恢复

每份配置对应一个独立文库分析。`inputs` 可含多个共同参与匹配和共识的 CCS 文件。多个独立文库各自填写配置及持久 `output_dir`，再把配置路径加入批次的 `configs`。批次内相对路径以批次 JSON 所在目录解析。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/library.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/library.json"
python "<skill目录>/scripts/ccs_cell_barcode.py" --batch "<项目>/batch.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --batch "<项目>/batch.json" --resume
snakemake --snakefile "<skill目录>/workflow/Snakefile" --config run_config="<项目>/library.json" --cores 4
```

`--dry-run` 检查输入、配置与缓存根目录并输出资源计划。原生入口和 Snakemake 共用检查点和清理逻辑。Snakemake 的 `--cores` 至少等于单库 `threads`。工具可在 `PATH` 或 `tools.pbmm2`、`tools.seqkit` 指定。Linux 环境需要 Python 3.11+ 和 pysam。

| 设置 | 生效方式 |
| --- | --- |
| `threads` | 单库 CPU 预算，默认 4。比对和排序分享预算；1 核时先比对再排序。fish 每块使用一个工作线程。 |
| `execution.evidence_workers` | 提取进程数，默认取 `threads` 和 8 中的较小值，上限为 `threads`。 |
| `execution.chunk_records` | 默认 20,000。按 BAM 记录边界提取，按连续 FASTQ 记录分块执行 fish。两者均按输入块序合并，跨块重复主 read ID 导致该库失败。 |
| `execution.expected_primary_reads` | 如有独立计数，可填预期主 read 数，合并后核验。 |
| `scratch_root` | 默认为 `/home/data/cqh/analysis_cache`。目录须存在、可写且与输出目录分开。每个输出目录对应独立且有归属标记的缓存子目录。 |
| `execution.estimated_scratch_bytes` | 可填该库预估峰值。默认取输入文件总字节数的 48 倍，基于 E01 的压缩 BAM 粗估。对齐质量新增了临时存储开销，优先检查小规模试跑的峰值。其他压缩率、未压缩 FASTQ 或已测得峰值时用实际估计覆盖。 |
| `execution.ssd_reserve_bytes` | 保留空间，默认 1 GiB。批次按文件系统和在跑文库的估计占用安排启动，完成的文库释放预算。 |
| 批次 `max_parallel_libraries`、`cpu_budget` | 默认最多 2 库。CPU 总预算受当前进程可用核心数限制，各库的 `threads` 之和须在预算内。 |

批次在配置旁写入 `<批次文件名>.status.json`，记录各库的阶段、提取进度、磁盘余量和退出状态。目录需要可写。每库在持久输出目录保存 `logs/`、`state/`、生效配置、最终产物与运行清单。BAM、排序临时文件、SQLite、分块和 fish 命中表在 SSD 上。新生成的 BAM 按坐标排序；相同坐标内的 read 次序可随比对运行变化，FASTQ 和映射表仍逐行对应。

`report` 核对比对和匹配去向、逐条 FASTQ 与映射、等级、原始 UMI 和簇总数、最大簇读数与两种占比、通过细胞与两套 FASTA。通过后写入 `state/primary_manifest.json`，自动清理该库专属 SSD 目录，随后写入 `run_manifest.json` 和 `state/delivery.done.json`。`state/run.json` 记录清理状态及清理前文件大小。失败时保留缓存。用 `--resume` 核对输入、参数、代码和软件，复用完整阶段或提取块。已完成的运行复核持久文件。损坏或缺失的持久产物可从原始输入重建。

输入、配置、代码或软件变化时请使用新输出目录。签名覆盖相关 Python 脚本、批次入口、Snakefile 和内置参考 manifest。小文件记录 SHA256，大型 CCS 记录路径、大小及纳秒修改时间。最终目录检查点另保存产物哈希。禁止让输出路径、软链接或硬链接覆盖输入。

## 输出接口

| 文件 | 内容 |
| --- | --- |
| `matched_reads.fastq.gz` | 每条匹配 read 的 HMF 对齐 query 序列；目标方向，保留插入/质量，去掉 soft clips |
| `sample_assignment.tsv.gz` | 每条保留 read 的样本来源和判定。按 `read_key` 关联原审计和映射，详见表后说明。 |
| `sample_assignment_summary.tsv` | 按 sample、method、reason、tag_length 统计分配阶段的 `reads` 与最终匹配细胞的 `matched_reads`。 |
| `cell_matching_summary.tsv` | 按 sample、sample_method、tag_length、最终 reason 和匹配分级统计 reads，包含未匹配记录。 |
| `read_cell_map.tsv.gz` | 与 FASTQ 同顺序一一对应。保留 read_key、input_id、read_id、sample、cell_id、cell_key、标准/原始 cell barcode、UMI、target、ref_start/ref_end、mapq，末尾追加分级列。 |
| `cell_consensus.fasta.gz` | 唯一最大簇通过读段数、两种占比要求且至少有一个可测碱基。每条序列保持原参考长度。 |
| `cell_consensus.supported.fasta.gz` | 通过主共识筛选且有足够多原始 UMI 支持的子集。逐位点弱支持改为 N。 |
| `cell_consensus.aligned.tsv.gz` | 各有匹配的细胞、状态及两种序列。相应层级不通过时整行序列为 N。 |
| `read_evidence.tsv.gz` | 每条 read 的 cell–UMI 身份、有效覆盖、原始变异、等级、分簇、定向 ALT、屏蔽区间和参考坐标质量。 |
| `umi_stats.tsv.gz` | 每个原始 UMI 的两级 reads 数、簇数、第一和第二簇深度、判别位置。 |
| `umi_clusters.tsv.gz` | 每个 UMI 内簇一行，含真实支持数、判别串、示例 read、全部簇共识及细胞层簇 ID。 |
| `cell_clusters.tsv.gz` | 全部细胞层簇的排名、序列、簇共识数、原始 reads 数、不同 UMI 数、两种占比与入选标志。 |
| `cell_variants.tsv.gz` | 主共识序列的全部 SNV，含四碱基投票支持与不同 UMI 支持、定向标志、复核标志、是否在支持版保留。 |
| `sample_sites.tsv.gz` | 以两套最终序列分别统计每个样本每个位置的 A/C/G/T、缺测与本样本标记。 |
| `cell_stats.tsv` | 全白名单的 reads、原始 UMI、全部簇数、主簇支持、最大单 UMI 贡献、可判长度、通过与拒绝原因。 |
| `alignment_audit.tsv.gz`、`matching_audit.tsv.gz` | 前者记录每条主 read 的比对筛选原因，后者记录每条保留 read 的样本、最终匹配原因和分级。 |
| `qc_summary.tsv` | 分样、匹配、等级与来源、全部 UMI 和簇、分层通过数和单碱基差异总数。各阶段不能相加。 |
| `config.resolved.json`、`run_manifest.json` | 生效配置、输入、代码指纹、真实软件版本、完成时间和输出清单 |

`sample_assignment.tsv.gz` 的 `method` 取 `exact`（完整标签）、`primer_suffix`（截短后缀）、`provided` 或 `unassigned`。`reason` 记录分配判定，`cell_result` 记录已分配样本的细胞匹配结果。混样输入的 `observed_tag` 和 `tag_length` 描述实际比较的序列，`tag_start_0based` 和 `primer_start_0based` 是定向 read 上的起点，未检查或不适用时留空。失败原因包括未找到前端引物、多个引物、后缀过短、上游长度至少 11、后缀不符及样本或方向歧义。

`read_cell_map.tsv.gz` 和 `matching_audit.tsv.gz` 共有三个分级字段。匹配成功时匹配审计的 `reason` 和分样表的 `cell_result` 均为 `matched`。未匹配的审计记录中，三个分级字段留空。

| 字段 | 取值 |
| --- | --- |
| `cell_match_grade` | 1 为精确匹配，2 为补救。 |
| `cell_match_type` | `exact` 或所有支持同一身份的编辑类型，按长度从小到大以逗号分隔。 |
| `cell_match_lengths` | 与类型一一对应的实际观测长度，如 `15,16`。 |

`cell_barcode` 始终是最终白名单条码，`cell_barcode_raw` 保存定向 read 上未经反向互补的实测窗口。多解时后者按相同顺序用逗号分隔。例如 `deletion,substitution` 对应 `15,16`，并列两个原始条码窗口，但只对应一条 UMI 和一条 FASTQ 记录。类型统计中此组合单独计数，每条 read 只计一次。

`read_cell_map.tsv.gz` 另记录 `sample_method`、`tag_length`、`tail_start_0based`、`tag_min_q`、`umi_min_q`、`cell_min_q`、`tail_prefix_exact`。多窗口取各窗口中最低的质量，已拆样的标签及其质量留空。接头字段检查实际起点是否精确匹配前 10 bp，接头更短时检查全段。`identity_windows` 为逐步收紧的 QC，不能相加。尾接头位置和条码质量用于复核，未据此改写 UMI 或匹配身份。数据库和逐 read 证据中的 `tag_length=0` 专指已拆样。

FASTQ 标题和 `read_evidence.tsv.gz` 按 `read_key` 连接映射表复核身份与等级。读取 TSV 时按列名解析。1 级数加 2 级数应等于 `matching.matched`，并与映射、FASTQ、全部细胞 reads 总数一致。单独筛除映射行不会改变已生成的共识。

read 的 ref_start/ref_end 和 UMI coverage 是 **0-based、右端不含**；变异 pos 为 **1-based**。插入/缺失采用左锚点，插入 alt、缺失 ref 均包含锚点。谱系投影不保留 indel，FASTA 长度固定。

零匹配仍输出白名单状态、样本位点的零覆盖、空 FASTA、表头及 QC。按原坐标和实测碱基追溯见[两层共识](consensus.md)。跨库运行 `site_flags.py` 时指定每个已完成库目录，单独输出样本富集及共享高频标记。
