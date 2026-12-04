# 输入、运行与输出

## 输入

配置接受 JSON；YAML 另需 PyYAML。相对输入/输出路径以配置文件所在目录为基准。

`inputs` 每项有唯一 `id`、CCS `path`、`sample`。支持 BAM、四行 FASTQ 和 gzip FASTQ。一个文件含多个样本时使用 `sample: null` 并提供 `sample_tags`；已拆分文件填写 sample，可令 `sample_tags: null`。原始 subreads、FASTA、缺少质量值的 reads 不作为可靠序列输入。

同一输入的原始 read ID 必须唯一，多个输入通过 `input_id::read_id` 区分。FASTQ 标题首个空白前字段为 read ID。

参考有两种互斥配置：内置 `"reference": {"builtin": "hmf9"}`（或 `hmf10`，名称不区分大小写），外部 `"reference": {"fasta": "data/custom.fa", "target": "custom_target"}`。内置参考无需额外路径，随 skill 搬迁仍可用，加载时核对文件与序列 SHA256；来源见 [内置参考说明](builtin-references.md)。外部 FASTA 可含多个记录，但必须指定本次唯一目标；单记录可省略 target。不能同时指定 builtin 和 fasta，也不能给内置参考指定冲突的 target。

生效配置会将内置名称解析为包内 FASTA 的实际路径和 target；运行记录保留实际参考的 SHA256。比对索引写入本次运行的 SSD 子目录。HMF9/HMF10 分别运行。比对、read 长度过滤和 sample-tag 搜索使用原参考与原始 read。

### 生物学有效区间

E02 的 `config/sample_tag.effective.tsv` 中，去掉样本标签后，24 条 HMF9 正向引物的靶特异区均唯一匹配原参考 70–90，24 条 HMF10 唯一匹配 71–90（1-based，含两端）。两者均从 91 起调用。样本分配仍利用 read 前端的标签。

顶层参数 `analysis_interval` 接受原参考坐标上的闭区间，如 `[91,1170]`；设置为 `"full"` 可按全长调用。省略时，靶标名和碱基序列 SHA256 均匹配内置 HMF9/HMF10 即采用本项目 cDNA 区间，其他参考用全长。同一参考用于不同引物设计时应显式填写实际区间。解析后的起止坐标写入 `config.resolved.json` 和运行记录。

`covered_bases` 为区间内可用位点并集长度，`covered_fraction` 的分母为区间长度。项目默认分母 1,080 bp，覆盖门槛 0.5 对应至少 540 bp。每条匹配 read 及其 UMI 身份均保留，零有效覆盖的观察在逐位点分母中贡献零。固定坐标投影在区间外写 N；位置 745 仍对应原坐标 745。SNV、INS 以锚点判定，DEL 的锚点和全部被删碱基都必须在区间内。跨界 DEL 在该 read 区内涉及的被删碱基视为不可评估，其他有独立证据的碱基仍可计数。

`sample_tags` 是 FASTA，标题为样本名、序列为实际标签，长度直接读取。原项目标签实际为 11 bp，旧配置中的 12 不是固定要求。同序列映射多个样本时报错。

白名单可用 `Ctrl6_ACCCTCACAGGTGTTT-1` 这样的单列列表，或带表头 TSV：

```tsv
sample	cell_barcode	cell_id
Ctrl6	ACCCTCACAGGTGTTT	Ctrl6_ACCCTCACAGGTGTTT-1
CS6	AAACCCAAGCCTTCTC	original_cell_identifier
```

TSV 的 cell_id 可省略。只有 `AAAC…-1` 的列表需能确定唯一样本。数字后缀从匹配键去掉，原 cell ID 保留。同样本、同 barcode 对应不同 cell ID 时停止，避免合并不同 GEM 分区；不同分区应使用不同 sample。

匹配键为 `(sample, whitelist_forward_barcode)`，导出唯一 `cell_key=sample_barcode`。同 barcode 在不同样本中独立。额外白名单细胞仍记录为 `no_matched_reads`。

## 参数的实际含义

| 参数 | 含义 |
| --- | --- |
| `layout.tail_adapter` | 目标方向上的尾接头 |
| `cell_length / umi_length` | 从接头起点向前依次截取 cell barcode、UMI，默认 16、12 |
| `cell_orientation` | `reverse_complement` 或 `forward`，将 cell barcode 转到白名单方向；UMI 保持目标方向 |
| `min_mapq` | pbmm2 MAPQ，默认 ≥20 |
| `min_read_length / max_read_length` | 完整 CCS 长度；默认 `null`，不限制 |
| `min_aligned_bases` | aligned query 长度，含插入、不含 soft clips；默认 `null`，不限制 |
| `sample_search_bases` | 定向 read 前端搜索区，默认 100 bp |
| `sample_min_score` | seqkit fish MapQual 分数需严格大于该值，默认 >50；不是 pbmm2 MAPQ |
| `adapter_min_score` | 唯一正向尾接头的 fish 分数，默认 ≥5 |
| `min_base_quality` | 默认 Q20；插入检查片段平均质量，缺失要求可用锚点 |

样本分配取最高 fish 分数，再取最左起点；同等级仍指向不同样本/方向则标记歧义。最高命中为反向时不分配。多个不同正向尾接头不强行选取。细胞白名单只做精确匹配，不含默认 1 bp 纠错；UMI 也按精确序列分组。

## 并行、SSD 与恢复

每份配置对应一个独立文库分析。`inputs` 可含多个共同参与匹配和共识的 CCS 文件。多个独立文库各自填写配置及持久 `output_dir`，再把配置路径加入批次的 `configs`。批次内相对路径以批次 JSON 所在目录解析。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/library.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --config "<项目>/library.json"
python "<skill目录>/scripts/ccs_cell_barcode.py" --batch "<项目>/batch.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --batch "<项目>/batch.json" --resume
snakemake --snakefile "<skill目录>/workflow/Snakefile" --config run_config="<项目>/library.json" --cores 4
```

`--dry-run` 检查输入、配置与缓存根目录并输出资源计划。原生入口和 Snakemake 共用检查点和清理逻辑。Snakemake 的 `--cores` 至少等于单库 `threads`。工具可在 `PATH` 或 `tools.pbmm2`、`tools.seqkit` 指定。Linux 环境需要 Python 3.11+ 和 pysam；入口在旧版本下直接退出。

| 设置 | 生效方式 |
| --- | --- |
| `threads` | 单库 CPU 预算，默认 4。比对和排序分享预算；1 核时先比对再排序。fish 每块使用一个工作线程。 |
| `execution.evidence_workers` | 提取进程数，默认取 `threads` 和 8 中的较小值，上限为 `threads`。 |
| `execution.chunk_records` | 默认 20,000。按 BAM 记录边界提取，按连续 FASTQ 记录分块执行 fish。两者均按输入块序合并，跨块重复主 read ID 导致该库失败。 |
| `execution.expected_primary_reads` | 如有独立计数，可填预期主 read 数，合并后核验。 |
| `scratch_root` | 默认为 `/home/data/cqh/analysis_cache`。目录须存在、可写且与输出目录分开。每个输出目录对应独立且有归属标记的缓存子目录。 |
| `execution.estimated_scratch_bytes` | 可填该库预估峰值。默认取输入文件总字节数的 48 倍，基于 E01 的压缩 BAM 粗估。其他压缩率、未压缩 FASTQ 或已测得峰值时用实际估计覆盖。 |
| `execution.ssd_reserve_bytes` | 保留空间，默认 1 GiB。批次按文件系统和在跑文库的估计占用安排启动，完成的文库释放预算。 |
| 批次 `max_parallel_libraries`、`cpu_budget` | 默认最多 2 库。CPU 总预算受当前进程可用核心数限制，各库的 `threads` 之和须在预算内。 |

批次在配置旁写入 `<批次文件名>.status.json`，记录各库的阶段、提取进度、磁盘余量和退出状态。目录需要可写。每库在持久输出目录保存 `logs/`、`state/`、生效配置、最终产物与运行清单。BAM、排序临时文件、SQLite、分块和 fish 命中表在 SSD 上。新生成的 BAM 按坐标排序；相同坐标内的 read 次序可随比对运行变化，FASTQ 和映射表仍逐行对应。

`report` 检查保留数与匹配去向、匹配数与细胞总数、每条 FASTQ 与映射的 read key、通过细胞与 FASTA 标识符。核验记录落盘后自动清理该库的 SSD 子目录。`state/run.json` 记录清理状态和清理前文件字节总数。失败保留缓存；`--resume` 核对输入、参数、代码和软件，并复用完整阶段及提取块。清理中断也可用同一命令重试。已清理的完整结果按持久文件清单复核；持久产物损坏或丢失时可从原始输入重建。

旧版结果可继续读取。旧版未完成任务使用原版本恢复，或用新版选择新输出目录。小文件记录 SHA256，大型 CCS 记录路径、大小及纳秒修改时间。

## 输出接口

| 文件 | 内容 |
| --- | --- |
| `matched_reads.fastq.gz` | 每条匹配 read 的 HMF 对齐 query 序列；目标方向，保留插入/质量，去掉 soft clips |
| `read_cell_map.tsv.gz` | 与 FASTQ 同顺序一一对应；read_key、input_id、read_id、sample、cell_id、cell_key、标准/原始 cell barcode、UMI、target、ref_start/ref_end、mapq |
| `cell_consensus.fasta.gz` | 仅 pass 细胞；标题主键为 cell_key，描述保留原 cell_id；移除缺失、纳入插入、未覆盖为 N |
| `cell_consensus.aligned.tsv.gz` | 有匹配 reads 的所有细胞；长度等于参考，N 为不可用/歧义，`-` 为通过共识的缺失；插入见变异表 |
| `read_evidence.tsv.gz` | 每条匹配 read 的 cell–UMI 身份、有效覆盖（0-based 半开区间）及有效变异（1-based 锚点），可直接统计 read 层热点 |
| `umi_stats.tsv.gz` | 每 cell–UMI 的 read 数、singleton、可用覆盖区间、接受变异数 |
| `umi_variants.tsv.gz`、`cell_variants.tsv.gz` | 全部候选及支持度；`accepted=True` 表示通过，cell 表另有 conflict |
| `cell_stats.tsv` | 全部白名单细胞的 reads/UMI/覆盖/变异/冲突数量和状态 |
| `alignment_audit.tsv.gz`、`matching_audit.tsv.gz` | 每条主 read 的比对筛选原因；每条保留 read 的样本/细胞匹配结果 |
| `qc_summary.tsv` | 各阶段数量/淘汰原因；primary_reads 是总量，retained 与筛除原因是其分解，不能重复相加 |
| `config.resolved.json`、`run_manifest.json` | 生效配置、输入、代码指纹、真实软件版本、完成时间和输出清单 |

read 的 ref_start/ref_end 和 UMI coverage 是 **0-based、右端不含**；变异 pos 为 **1-based**。插入/缺失采用左锚点，插入 alt、缺失 ref 均包含锚点。FASTA 长度随 indel 改变。

状态优先级：`no_matched_reads` → `no_coverage` → `ambiguous` → `low_coverage` → `pass`。零匹配是可报告的空结果，仍输出表头、白名单细胞状态和 QC。
