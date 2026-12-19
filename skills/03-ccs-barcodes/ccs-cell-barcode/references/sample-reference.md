# 固定坐标的样本参考

每个样本、靶标和原始参考位置独立校正。只允许原 C 改为 T、原 G 改为 A。固定原有比对、样本、细胞、UMI 和匹配等级，在样本参考上重新表达每条 read 的变异，再执行两层共识。原参考结果同时保留。

## 开启和参数

单库配置和 batch 中的每份库配置均可加入以下设置。默认关闭，启用后可省略整个 `sample_reference_config` 使用下列默认值。

```json
{
  "sample_reference": true,
  "sample_reference_config": {
    "min_valid_umis": 100,
    "min_valid_fraction": 0.5,
    "alt_frequency": 0.9
  }
}
```

`min_valid_umis` 为正整数，另外两个参数为 0 到 1 的比例。预检和运行清单中的 `algorithms.sample_reference` 为 `directional_umi_haplotypes`。原生入口在第一次生成 UMI 簇时累计证据，存入 `state/reference_votes.json`。在释放 `matched.sqlite` 前完成第二次调用。结果位于该库输出的 `sample_reference/references/` 和 `sample_reference/calls/`。新旧规则须使用不同输出目录。

## 如何计票

1. 用原参考上的[完整 UMI 单倍型簇](consensus.md)及其质量加权共识。两级匹配都参与。纳入有完整 read 见证的 singleton、dominant 主簇，以及同一原始 UMI 内其他有见证且达到支持门槛的簇。没有选出主簇时也逐簇应用门槛。门槛为 `max(secondary_reads, ceil(secondary_frac × 该 UMI 原始 reads 数))`，默认至少 2 条且至少占 10%。没有见证的簇不投票。
2. 每簇在其直接可判定位置投 1 票。同一 UMI 有多个可信簇时，无论该位相同还是相异，均逐簇计票。仅有一个簇能判定的位点只计 1 票。不再叠加 UMI 展示序列。细胞是否通过最终筛选不影响校正。后续 cell 共识仍按每个原始 UMI 至多一个分子观察处理。
3. 每个位点按 `(cell_key, UMI)` 去重计算覆盖。至少一条 read 有合格实测碱基或合格缺失证据即计入 `covered_umis`。至少一个可信簇有直接共识即计入 `valid_umis`。不定向的替换、删除部分、低质量或缺测碱基均不投 REF 或 ALT 票。插入不增加坐标，合格的锚点碱基仍可判。输出序列用 N 表示未知，不引入 `-`。
4. 仅当 `valid_umis ≥ min_valid_umis` 且 `valid_umis / covered_umis ≥ min_valid_fraction` 时检查 ALT。原 C 位使用 T 票数除以 C 和 T 总票数，原 G 位使用 A 票数除以 G 和 A 总票数。比值须**严格大于** `alt_frequency` 才替换。默认 100/200 个有效 UMI 通过覆盖门槛，90/100 票不替换，91/100 票替换。99 个有效 UMI 即使有 120 张 ALT 票也保留原碱基。

## 独立重算

使用完整来源运行的主参考、`cell_stats.tsv`、清单及 SHA256 核验过的 `matched.sqlite`。数据库须保留 CIGAR 对齐的 `qualities`、匹配 `grade` 和 `by_cell_umi` 索引。独立入口从匹配数据库按细胞和 UMI 回放原参考分簇，使用来源共识参数和本次指定的区间。数据库缺失或旧库缺少证据时从原始 CCS 启动。要重新分配样本、细胞或 UMI，也须从原始 CCS 启动。

```json
{
  "workers": 1,
  "reference_dir": "../outputs/references",
  "sample_reference_config": {
    "min_valid_umis": 100,
    "min_valid_fraction": 0.5,
    "alt_frequency": 0.9
  },
  "libraries": [{
    "library": "library1", "target": "HMF9",
    "source_run": "../inputs/completed_run",
    "matched_database": "/scratch/library1/matched.sqlite",
    "database_sha256": "<verified member sha256>",
    "reference_fasta": "../inputs/hmf9.fa",
    "output_dir": "../outputs/runs/library1"
  }]
}
```

路径相对于配置文件。每个样本 × 靶标由一个文库提供。`sample_reference_config` 采用本次批次设置，库内设置逐项覆盖，未指定项使用本技能默认值。`analysis_interval` 默认继承来源清单的原坐标闭区间，可在本次批次顶层指定或按库覆盖，`"full"` 表示全长。校正与重算使用同一区间，区间外覆盖为零，参考保留原碱基。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --sample-reference "<项目>/sample_reference.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --sample-reference "<项目>/sample_reference.json"
```

只构建参考可用 `python "<skill目录>/scripts/sample_reference.py" --config "<项目>/sample_reference.json" --stage reference`。重复运行会检查输入、代码、区间、参数和产物哈希。

## 证据与复核

`references/index.tsv` 登记每个样本和靶标的 FASTA、原新参考哈希、替换数与有效区间。`reference_counts.tsv.gz` 保留每个位置的 `old_ref`、`new_ref`、`changed`、原始 read 计数 `covered/A/C/G/T/DEL` 及以下字段。分母为零时相应比例留空。

| 字段 | 含义 |
|---|---|
| `covered_umis`、`valid_umis`、`valid_fraction` | 去重覆盖数、去重有效数及后者占前者的比例 |
| `valid_haplotypes`、`ref_haplotypes`、`alt_haplotypes` | 可判定簇总数、REF 票、定向 ALT 票 |
| `alt_fraction` | ALT 票占可判定簇总数的比例 |
| `multihaplotype_umis` | 在该位点贡献至少两票的不同原始 UMI 数 |
| `decision_reason` | 依次判定 `outside_interval`、`not_directional_target`、`no_coverage`、`low_valid_umis`、`low_valid_fraction`、`low_alt_frequency`、`changed` |

`change_support.tsv` 仅列实际替换。原有 `cover_umis` 等于计数表的 `covered_umis`，`support_umis` 指至少有一条原始 read 支持新碱基的 UMI 数。保留原始 read、细胞及最大单 UMI 贡献，同时列出校正判据。复核计票须查看**原参考**的 `haplotypes.tsv.gz` 中 `level=umi` 的行、`umi_stats.tsv.gz` 和 `read_evidence.tsv.gz`。覆盖分母使用 read 的 `coverage_0based` 并集，UMI 展示序列的覆盖已去除屏蔽位置。

第二次调用的变异均相对样本参考，INDEL 的锚点表示随新参考更新。RNA 背景只使用原参考和样本参考共同为 A 的位置。原 G 校正为 A 后，该位不再参与相对 G→A 的评分。高频共有编辑可能被吸收，单倍型票数不能解释为独立分子数或克隆比例。
