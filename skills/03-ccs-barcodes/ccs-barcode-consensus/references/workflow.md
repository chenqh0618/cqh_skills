# 运行与输入

## 配置

从[示例](../assets/config.example.json)复制。只需 `runs` 与 `output_dir` 即可运行默认方法。可将整个技能目录与已完成的上游文库目录分别搬迁，运行时无需原项目、原始 CCS、上游脚本或比对软件。相对路径均从配置文件所在目录解析。

仅运行逐事件投票的最小示例

```json
{
  "runs": ["reads/library_a"],
  "output_dir": "results/consensus_previous",
  "method": "previous"
}
```

要在同一套输入上运行三法，把 `method` 改为 `all` 并选择新输出目录。无需为不同方法复制、筛选或转换上游目录。

| 键 | 含义 |
|---|---|
| `runs` | 已完成的上游文库目录数组，一库或多库。批量运行上游后，可从其 `.status.json` 的 `libraries[].output` 取目录 |
| `run_label` | 可选。展示在离线报告顶部，适合标记小样、参考版本或试验批次 |
| `output_dir` | 新目录。相同签名续跑时用原目录。不写入上游 |
| `method` | `fast` 默认，或单选 `cluster_based`、`previous`。`both` 比较前两法，`all` 比较三法。联跑仅做一次 BAM 读段解析和归组 |
| `match_grade` | 默认 `all`，包含精确及上游唯一补救的匹配。`G1` 只用 cell_match_grade=1，不额外限制 sampleTag 来源或长度 |
| `workers` | 默认 2，按样本与靶标组合并行，受当前可用 CPU 数限制 |
| `scratch_root` | 可选的已存在可写目录。省略时使用 Python 系统临时目录。建议大文库显式指定高速盘，避开输入和交付目录 |
| `family_memory_limit` | 一个 UMI 原始匹配数超过该值就从磁盘回读，默认 4096。无读数截断或下采样 |
| `annotations` | 可选 scRNA 注释 TSV 或 TSV.GZ，用于分层统计 |
| `thresholds` | [多数投票、聚类和通用分层阈值](consensus.md)。只覆盖需要改变的字段 |
| `previous` | [事件投票参数](previous.md)，包括权重、两类比例、UMI 支持及事件覆盖门槛。仅对 `previous` 生效 |

## 对接上游

- 读取 `run_manifest.json` 的 `config`、`signature` 和交付哈希。要求状态为 complete，缓存已清理。允许整体搬迁目录，文件相对位置和内容须保持一致。库级输入为 `qc/recovery.tsv`、`qc/flow.tsv`、`qc/raw_qc.tsv`。
- 每个 `samples/<sample>/<target>/` 读取 matched BAM 与 BAI、read_metadata、umi_stats、cell_stats、raw_reference、sample_reference、effective_regions、lineage_sites、site_statistics 及 summary。使用上游原始的同序 BAM 与元数据，通过 zk 和 read_key 核验身份。UMI 表沿用上游 cell_key、UMI 排序。
- 检查原参考长度、样本参考与逐位点表、有效 BED 及 C/G 表。以原参考坐标投影，保留不连续有效区，按样本参考解释差异。谱系位点须与有效区内的样本参考 C/G 及方向逐一相符。删除不提供 A/C/G/T 观测，`previous` 另统计有合格锚点的删除事件与跨度。
- 禁止重复 library、重复样本与靶标。一个建库的多份 CCS 应先在上游合并。不同 GEM 分区需先用独立样本名分开。同一细胞跨靶标的 cell_key、cell_barcode、cell_id 必须一致。白名单不完全相同时报告并集和交集。

## 可选注释

每行一个细胞。要求 sample 和 cell_key，或 sample 加 cell_barcode / barcode。barcode 按白名单正向，移除末尾数字分区后缀。至少给出 cellclass、celltype 之一。可提供白名单的子集。输入样本之外的行单列计数，输入样本内重复键、与白名单并集不符的键、矛盾的两套标识均报错。

```tsv
sample	barcode	cellclass	celltype
Mouse1	ACGTTGTTAGTACCGA-1	Epithelial	AT2
```

## 运行、恢复与资源

`--dry-run` 读取上游清单、QC、参考、有效区以及 BAM 头和索引，检查文件大小和小文件摘要。不会扫描完整 BAM 或新建输出。预估临时空间按并行组合的读数与参考位宽计算，实际值受 SQLite 页、标识符长度和插入删除事件影响。另为每种方法的位点证据预留空间，规模随可评估细胞数和有效位点数相乘。

正式运行校验所用上游文件的 SHA256，按样本与靶标把坐标序读段转换为可按细胞和 UMI 顺序查询的临时 SQLite，完成后释放。超深 UMI 逐次从游标读取，内存仍需容纳一个细胞的一级簇、不同判别模式与搜索状态。判别位点复杂时精确搜索代价可很高。内存吃紧时先降低并行数。

`state/progress.json` 显示进度。失败后排查具体身份、文件或资源问题。输入、配置、脚本、页面资源及 Python/pysam 版本不变时，`--resume` 复用已完成且文件哈希仍一致的组合，重新生成未完成或损坏的组合。签名变化使用新输出目录。完成标志为 `run_manifest.json` 的 `status=complete`、`scratch_state=cleaned` 以及 `validation.json` 的 `status=passed`。
