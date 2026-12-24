# 运行与判定规则

## 输入

所有路径相对于配置 JSON 所在目录解析。工具命令用 PATH 名称或绝对路径。一个配置对应一个已知靶标的一种建库设计。未实现同 BAM 内多靶标竞争分配。

| 设置 | 含义 |
|---|---|
| `library` | 文库标识，缺省用配置文件主名 |
| `inputs` | 非空数组，每项有唯一的 `id`、原始未比对 CCS BAM 的 `path`。混样文件的 `sample` 留空或填 null，预拆样文件填样本名 |
| `reference` | 用 `{"builtin":"hmf9"}` 或 `{"builtin":"hmf10"}` 同时加载[内置 HMF cDNA 结构和原参考](builtin-references.md)。外部用 `{"fasta":"data/raw.fa","target":"Target1"}`，多记录时须指定唯一记录名 |
| `analysis_interval` | 原参考 1-based 闭区间 `[first,last]` 或 `"full"`。省略时仅对靶标名和序列哈希均匹配的内置设计采用 91–1170，其他参考默认全长 |
| `exclude_intervals` | 从候选区排除的原参考闭区间列表，如 `[[1,30],[990,1010]]`。引物定位与生物学区间分别设置，变更引物时核对两者 |
| `sample_tags` | 混样时必填。内置 HMF 可填 Fi 编号到样本名的对象。所有设计均可用标签 FASTA 路径，标题用样本标识，序列为目标方向的纯 A/C/G/T。一个样本一条，序列在库内唯一。全部预拆样时省略 |
| `whitelist` | 当前库的细胞名单。所有样本须与标签及预拆样声明的并集相同。接受 TSV 或单列列表，可 gzip 压缩 |

内置 HMF 的 `layout`、`sample_assignment` 和 `analysis_interval` 均可省略。显式字段覆盖对应的预设值，`sample_assignment.primer=null` 仍自动使用靶标引物。通过 `--dry-run` 和 `run_manifest.json` 的 `algorithms.hmf_cdna` 查看设计名、原参考序列哈希、预期顺序、标签来源与覆盖预设的字段。实际参数见 `config.resolved.json`。

例如 `"sample_tags":{"Fi3":"MouseA","Fi5":"MouseB"}` 仅启用 Fi3 和 Fi5。按当前库给出全部实际使用的 Fi，对应关系见[示例](../assets/hmf9.example.json)。缺少映射时不自动使用六个标签，也不会把 Fi 编号作为样本名。内置 Fi 模式要求 11 bp 标签。换用自定义标签时传入原有 FASTA 路径。

同一输入内 primary read ID 须唯一。跨输入以 `input_id::read_id` 区分。不要重复添加同一 BAM。每库独立维护 sampleTag 与 sample 的对应关系。文库、输入、样本及靶标名限字母、数字、点、横线、下划线，不能为单独的点或双点。

白名单示例，字段间为 Tab。最后一列可省略。

```tsv
sample	cell_barcode	cell_id
Mouse1	ACCCTCACAGGTGTTT	ACCCTCACAGGTGTTT-1
Mouse2	ACCCTCACAGGTGTTT	ACCCTCACAGGTGTTT-1
```

单列可用 `Mouse1_ACCCTCACAGGTGTTT-1`。只有一个样本时可直接用 `ACCCTCACAGGTGTTT-1`。匹配键去掉数字后缀，保留原始 cell_id。规范键为 `cell_key=sample_barcode`。同样本、同条码对应多个 cell_id 时停止。不能靠 `-1`、`-2` 拆分 GEM，先把分区用独立且可分配的 sample 标识区分。

## 比对和读段结构

按 pbmm2 CCS preset 对原始参考重新比对。保留未比对记录用于核算总量，次比对与补充比对不参与分配。按主记录核对输入与比对后恢复到原方向的 ID、序列和质量汇总指纹。默认 `min_mapq=20`，不设长度下限。可在 `filters` 中指定原始读长的 `min_read_length`、`max_read_length` 和对齐 query 长度 `min_aligned_bases`。无序列、无质量或不合法的输入需查看错误与审计。

统一到原参考正向，在完整定向 read 上定位两端，结构顺序固定。前端为 sampleTag 和正向引物，靶段后以尾接头起点为锚向前读取 cell barcode 和 UMI。引物可以与参考重叠，允许目标和 UMI 间存在其他序列。

## 样本分配

1. `inputs[].sample` 非空时使用 `provided`。否则在定向 read 的前 `sample_search_bases` 个碱基内查找完整标签及其反向互补，默认 100 bp。取最左命中，同起点有样本或方向冲突则拒绝。最左是反向标签也拒绝。完整命中优先，不依赖前端引物是否完整。
2. 仅无完整命中时，要求正向引物完整落在搜索区内且在整条 read 中唯一。以引物前实际全部 k 个碱基精确匹配标签末 k 位。只接受唯一样本，不截短重试，不纠正错配。细胞匹配失败不重新分配样本。
3. `sample_assignment.tag_length` 为全库统一标签长度，默认 11，最小 5。`min_suffix_length` 默认 4，至少 4 且小于完整标签长度。HMF 的 4–6 bp 后缀区分余量有限，可在新输出目录用 7 做保守对照。
4. `sample_assignment.primer` 指不含 sampleTag 的正向特异序列。内置 HMF9 为 `CATCGGCGATCGTGCCAAGGC`（70–90），HMF10 为 `ATCGCCGCCCAGACTGTTGC`（71–90）。其他混样参考显式配置引物。

## 细胞与 UMI

SeqKit fish 用 `layout.tail_adapter` 搜索尾接头，只认正向且 MapQual ≥ `filters.adapter_min_score` 的命中，默认 5。相同区间去重，无命中或多个不同命中均拒绝。SeqKit fish 在部分版本上遇到 N 会终止。仅搜索接头时将含模糊碱基的读段分成连续 A/C/G/T 段，命中还原到整条定向 read 坐标。若片段从缺口后开始且命中缺少接头前缀，跳过该不确定起点。所有分样和身份窗口仍查原序列。

设尾接头从 p 开始，条码实测长度 L，UMI 长 U。取 `[p-L,p)` 为 cell barcode，`[p-L-U,p-L)` 为 UMI。默认 `cell_length=16`、`umi_length=12`、`cell_orientation=reverse_complement`，可切换为 `forward`。UMI 保持定向 read 方向。

- 先用标准长度精确查本样本白名单。未命中且 `cell_rescue_max_edits=1` 时，分别检查标准长度减一、标准长度和加一的窗口，对应缺失、替换、插入。每个窗口均独立要求长度足够、UMI 和条码全为 A/C/G/T。
- 仅所有可行解释都指向同一个细胞及同一 UMI 时接受。等效窗口按长度排列，一条 read 只计一次。可把补救上限设为 0。原始 UMI 不做近邻合并，身份窗口质量仅作 QC。

## 执行与恢复

示例见[HMF9 与 Fi 编号](../assets/hmf9.example.json)、[HMF10 与标签 FASTA](../assets/config.example.json)和[批次 JSON](../assets/batch.example.json)。`tools.pbmm2`、`tools.seqkit` 可指定实际可执行文件。当前项目已有 `envs/ccs-cell-barcode/bin` 环境可复用，也可按[独立环境](../assets/environment.yaml)安装。软件与脚本版本写入运行清单。

- `threads` 默认 4。比对和排序共享预算。fish 用 `execution.chunk_records` 分块，默认 20,000。样本统计最多同时使用 `execution.evidence_workers` 个进程，默认取线程数和 8 的较小者。可用 `execution.expected_primary_reads` 核对全库输入。
- `scratch_root` 须为输出目录之外已存在的可写目录，默认 `/home/data/cqh/analysis_cache`。磁盘预算沿用旧流程的保守估计，临时空间默认按 BAM 字节数的 48 倍，可按实际试跑用 `execution.estimated_scratch_bytes` 覆盖。`ssd_reserve_bytes` 默认 1 GiB。持久输出空间单独预留。
- 批次路径相对批次文件。每库独立输出，`cpu_budget` 和 `max_parallel_libraries` 约束并行。拒绝重复样本与靶标组合、重复 BAM 或输出路径嵌套。同一样本同一靶标的多份相同建库输入应在同一配置中合并。批次文件旁的 `.status.json` 记录进度。
- `--dry-run` 检查参数、工具路径、参考、标签、白名单、磁盘设置与 BAM 格式、头和首条记录，不扫描所有 CCS。正式运行保留缓存至结果核验通过，失败可用 `--resume` 从已完成阶段恢复。输入、参数、代码或环境变化时使用新目录。大 BAM 用路径、字节数和纳秒修改时间绑定，参考、白名单、标签和脚本另存 SHA256。
