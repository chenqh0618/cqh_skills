# 样本背景的固定坐标校正（仅旧版）

> 仅供显式设置 `consensus_method=legacy_haplotype` 的[历史流程](history/legacy.example.json)。当前默认方法见[两层投票](consensus.md)。

校正回答某只动物该靶标的常见实测碱基。它无法判定未编辑祖先的 DNA 序列。原始参考、原坐标、实际读出、样本背景和谱系状态分别保留。所有校正固定比对、样本、细胞、UMI 与匹配等级，不改变长度或重做局部比对。

## 开启

单库或批次中的库配置可使用下列参数。省略 `sample_reference` 时关闭。模板已开启。

```json
{
  "sample_reference": true,
  "sample_reference_config": {
    "min_valid_umis": 100,
    "min_valid_fraction": 0.5,
    "alt_frequency": 0.9,
    "min_trusted_umis": 3,
    "min_support_cells": 3
  }
}
```

计数门槛为正整数，比例范围为 0 到 1。预检与运行清单中算法名为 `acgt_one_vote_per_umi_v2`。这里的 `min_trusted_umis` 用于整个样本的背景，`lineage.min_trusted_umis` 用于单个细胞的性状。

## 计票

1. 按[四碱基竞争](legacy-consensus.md#四碱基如何竞争)逐位置判断。同一组中多条 PCR 读数和多个单倍型簇都不能增加票数。一个 (cell_key, UMI) 在该位置最多支持一个 A/C/G/T，混合未决组弃权。其他位置照常评估。细胞的单型状态不参与参考选择。
2. `covered_umis` 包含有合格实测或合格删除的组。`valid_umis` 是四种有效碱基票之和。默认要求有效组 ≥100 且占覆盖组 ≥50%。在有效票中选择唯一最多的碱基。原参考为 N 或第一名并列时不替换。
3. 替代碱基在全部有效票中的比例必须 **严格大于** 90%。同时，在剔除深 UMI 的单读近邻，并要求有完整标签或预拆样、精确细胞、远离 indel 的同碱基 read 后，该碱基还须在可信子集中唯一领先并严格超过 90%，默认至少 3 个可信 UMI 且分属至少 3 个细胞。两个比例分别以各自四碱基总票数为分母。实际 90/100 不替换，91/100 仍要通过可信子集和细胞数检查。
4. 允许任意 A/C/G/T 背景差异，分别标记 `directional` 或 `other_background`。高支持非定向差异仍然保留在实际碱基表。达不到校正条件时保留原参考，同时报告原因，后续不允许弱 REF 因多数读数被投影屏蔽而胜出。

## 第二轮与单独重算

原生入口在原参考首轮生成 `state/reference_votes.json`，绑定算法、来源签名、数据库、细胞表、靶标、区间及共识参数。第二轮前另核对首轮回执中的投票表哈希。在 `matched.sqlite` 清理前生成 `sample_reference/references/` 和 `sample_reference/calls/`。

独立入口要求完整主运行、其 `cell_stats.tsv`、完全相同的原参考 FASTA 和已关闭并完成检查点的匹配库。数据库字段为 `read_key` 主键、`cell_key`、`umi`、`coverage`、`variants`、`qualities`、`grade`、`tag_length`，要求 `by_cell_umi(cell_key,umi,read_key)` 索引。标签长度 0 专指明确预拆样，4–10 为后缀，11 为完整标签。只有七列的旧库须按 read_key 从实际样本分配与映射记录恢复来源，不能把未知来源写成 0 或 11。缺少可核验的来源或需要重做分样、细胞、UMI 匹配时，从原始 CCS 开始。

```json
{
  "workers": 1,
  "reference_dir": "../outputs/references",
  "libraries": [{
    "library": "library1",
    "target": "HMF9",
    "source_run": "../inputs/completed_run",
    "matched_database": "/scratch/library1/matched.sqlite",
    "database_sha256": "<核验过的 SHA256>",
    "reference_fasta": "../inputs/hmf9.fa",
    "output_dir": "../outputs/runs/library1"
  }]
}
```

相对路径以配置文件为基准。每个样本与靶标只能由一个库提供。各库输出、公共参考目录与全部输入互不重叠。库内参数覆盖批次的同名项，`sample_reference_config` 未指定时用本版默认值。区间和 `lineage` 默认继承来源设置，可按批次或库覆盖。只能用原数据库确实含有的范围。已裁切的导出证据不能当作全长库。

```bash
python "<skill目录>/scripts/ccs_cell_barcode.py" --sample-reference "<项目>/sample_reference.json" --dry-run
python "<skill目录>/scripts/ccs_cell_barcode.py" --sample-reference "<项目>/sample_reference.json"
```

独立预检读取完整数据库核对 SHA256、索引、等级、标签、质量和覆盖，大库需要时间。正式运行先核实实际库，再判断能否复用。仅生成背景可运行 `scripts/sample_reference.py --config ... --stage reference`。已记录的上一轮参考发生变化时，旧回执和调用移入 `previous/`，当前目录需重新取得对应 `recall.done.json` 后才可交付。对重要比较仍建议使用不同目录。

## 输出与复核

`references/index.tsv` 给出样本、靶标、库、原新 FASTA 指纹、替换数和区间。`calls/reference_counts.tsv.gz` 每个原坐标一行，列出 `old_ref`、`new_ref`、`changed` 与 `covered/A/C/G/T/DEL` 原始 read 数，以及以下分子字段。

| 列 | 含义 |
|---|---|
| `covered_umis`、`valid_umis`、`valid_fraction` | 覆盖、有效组及比例，零分母留空 |
| `mixed_umis`、`discordant_umis` | 组内多碱基、竞争达到门槛而弃权的组 |
| `umi_A` 至 `umi_T` | 各实测碱基的单 UMI 票 |
| `trusted_A`、`replicated_A`、`trusted_cells_A` 等 | 各碱基有可信 read 的组数，其中至少两条可信读数的组数，及可信支持覆盖的不同细胞数 |
| `leading_base`、`leading_fraction` | 唯一首位碱基及总体份额 |
| `trusted_umis`、`trusted_leading_fraction` | 可信总票数和总体领先碱基在可信票中的比例 |
| `directional_alt_fraction` | 原 C 位的 T 或原 G 位的 A 占全部有效四碱基票的比例 |
| `change_class`、`decision_reason` | 校正种类和首个未满足条件，如 `trusted_disagreement`、`low_support_cells` |

`change_support.tsv` 只列真实替换。表中 `support_umis` 指至少有一条原始 read 支持新碱基的 UMI 数，和四碱基投票结果分开。另列单组最大贡献及有支持的细胞数。回放以源区间覆盖并集和四碱基组内实测为准，不能把旧版单倍型簇票当成新计数。

第二轮变异相对新参考重新编码。包含实测旧锚点的插入或删除可以同时出现相对新参考的 SNV。被删碱基本身始终无碱基票。原 G 改为 A 后原 G 读出仍可在实测表看到。RNA 背景只取两参考共同的 A。对校正过的位置查看两轮的 `lineage_sites.tsv.gz` 及 `changed_mixed_positions`。谱系矩阵将这类位置单列。方向与阈值敏感性见[性状说明](lineage.md)。
