# 评价与选择

## 先冻结知识和分母

在 `evaluation` 中设置身份参照、状态程序和保护条件。下列字段示例只说明接口。仅在已知来源和独立性时声明 `independent`。每个程序需同时定义在 `panels.modules` 或选用的预设中。配置中的列名对应输入 obs 或 Seurat metadata。

```json
{
  "evaluation": {
    "label": "reference_type", "parent": "lineage", "reference_kind": "external",
    "reference_genes": ["FeatureA","FeatureB"],
    "markers": {"TypeA": ["Marker1","Marker2"]},
    "confirmation": {"TypeA": "Marker3"},
    "protected_labels": ["TypeA"],
    "states": ["Program1"],
    "contrast": {"group": "treatment", "test": "cs", "control": "control", "strata": ["time"]}
  }
}
```

- `external` 表示外部转移标签，`independent` 表示独立参照，`internal` 仅评价项目内部一致性。显式标签优先于自动映射。小鼠肺跨研究 L2 中拒识细胞保留在总分母，详细身份评价仅用接受者。L3 分模型、研究、证据级别和父群另列。[统一参考](unified-reference.md)
- `markers` 用于选参时的辅助鉴别，`confirmation` 用于排序完成后的复核，二者成员必须分离。两类显式基因在建模前从两套 HVG 中预留。按共同 RNA 的单基因或多基因均值计分。传入 `reference_genes` 时给出生成标签实际使用的完整基因集合。不要用空列表代替未知。独立于 RNA 的参照可用 `independent`。内源标签、外部参照特征未知或与 HVG、面板或标签模型重叠时，整个对应签名只作诊断。自动载入的参考 marker 会核对实际重叠，不追溯更改原模型。查看 `marker_overlap.tsv` 与 `signal_hvg_overlap.tsv`。
- 以训练单位的簇内标签比例等权映射给留出单位，在同一父类内计算平均精确率 AP 与成员阳性率之差。无正例或负例时该项缺失。复核 marker 无论表现如何均不改变排序。预留基因仍源于相同细胞，与独立队列复现有区别。
- `protected_labels` 是应重点复核的身份。稀有类型即使未达全局宏平均门槛，也保留逐单位计数与召回。可按先验和业务用途设 `min_protected_recall`、`min_cluster_jaccard`、`max_effect_shift`、`direction_floor`，均默认 null。四项依次约束各保护身份逐单位平均召回、各种子配对最低簇匹配、每项同期重构偏移绝对值、原始差值绝对值达到指定水平且非零时保留方向。效应阈值仅用于预先声明的状态分数。缺少相应独立单位、种子或效应证据时不能通过该硬条件。若只有不满足条件的近优候选，暂停推荐，查看 `evidence_checks.tsv.gz`。
- 身份与状态的空间读数使用相同面板。按独立单位和 `sample_strata` 无放回取样，默认每层最多 200、总计 20,000 个细胞，ASW 最多 4,000 个。`panel_ids` 可由手动清单提供。固定细胞集上拟合后再留出独立单位评价。原始聚类分区的初筛与复核使用全量已获参照的细胞。

## 按用途选择

1. **身份图谱**。在高维空间从其他单位找 k 个邻居预测身份。默认每种身份至少 20 个参考阳性细胞、3 个独立单位。先对有该身份的每个单位计算 F1，再按身份、上级类型等权汇总。查看各类召回、删一单位后的方向、ASW 及同身份同条件内的跨单位混合偏差。混合是描述性诊断。
2. **工作分区**。所有成功分区都按全量已获参照细胞算留单位宏 F1。默认保留距全局最高 F1 不超过 0.01 的全部分区，另加入每个策略的最高项、家族近优中较粗者、保护身份召回代表、指定 `detail_ids` 及匹配的未校正对照。总数不超过 `full_partition_limit`（默认 100）全部深评。检查 `all_partitions.tsv.gz` 的 `near`、`selected` 和 `review_reason`。没有可用身份参照时只能做稳定性诊断。深评先复现原种子分区，ARI 必须为 1，再比较额外种子。近优且满足保护条件时优先最低种子 ARI，其次是共同可估的留出 marker AP 增量及较粗分辨率。种子覆盖不齐时不按不完整读数排名。原图重放仅检查聚类随机性。
3. **类型内连续状态**。按固定标签、`state_type_column` 或单一身份的 `state_population` 建跨单位邻域，预测未整合 RNA 程序。每单位算 Spearman ρ，再按共同支持的类型与程序等权。只在正向相关候选中优选。距最高 ρ 不超过 0.01 时按各程序效应绝对偏移的平均名次比较。`contrast` 以独立单位算分层两组均值差，要求每臂至少两个单位。配对和纵向设计需单独处理。原始效应和邻域重构之差仅衡量信号保留。没有程序或身份信息时明确缺项。

4. **同期处理效应保留**。指定程序和同期对比时单独判断。留出一只动物后，各组可选邻居的比例可能不同。对每个单位，用同一类型中其他单位的所有可选细胞的平均分数作为均匀随机近邻的预期值，然后按原设计计算 `effect_chance`。原始处理差值与邻域重构方向相反时，不能直接归因于整合。对可比的非零原始效应（绝对值不小于预先声明的 `direction_floor`，未指定时取全部非零项）要求全部同向，且重构绝对偏移小于随机预期的偏移。各类型和程序等权。没有符合条件的候选时该用途暂不推荐。此处的 `value` 是相对随机预期的误差改善，不是处理差值本身。

两项容差分别由 `f1_tolerance` 和 `rho_tolerance` 预先设置。它们是实际选择规则，不是显著性界限。每个用途同时说明比较范围、未校正对照、备选和证据不足之处。自动建议与逐研究参考排名分别解释，不拼成一个分数。

## 跨策略比较

在 `evaluation/` 读取下表。出现缺项时结合 `coverage.tsv`、`metrics.tsv.gz`、`evaluation_cells.tsv.gz` 和实际配置，不能将缺失当作零。未产生相关比较时不写空结果表。

| 文件 | 解读 |
|---|---|
| `decisions.tsv`、`recommendations.tsv` | 分用途取舍、相对基线和备选的差值、明细、并列或无法推荐的原因 |
| `strategy_pairs.tsv`、`cluster_matches.tsv.gz` | 全细胞 ARI、NMI 和簇交叉计数。双向覆盖、Jaccard、相互最佳匹配含并列。根据贡献比例识别拆分与合并，避免把个别离群细胞当作新群 |
| `cell_changes.tsv.gz`、`cell_consistency.tsv.gz`、`pair_by_unit.tsv.gz` | 同一个 cell 在两种方案中所属簇的成员集合 Jaccard，以及相对锚点的平均值和相互最佳比例。近邻 Jaccard 在固定评价面板上计算，剔除自己、等距按 ID 排序。图专属方法缺失该项 |
| `sensitivity.tsv.gz`、`sensitivity_summary.tsv`、`near_neighbors.tsv.gz` | 匹配记录的单轴变化和两端都在 F1 容差内的相邻参数。数值轴比较相邻实测值。整合方法比较包含方法特有参数，标作 integration_recipe。同一数据反复试参不增加独立样本量 |
| `reference_by_unit.tsv`、`cluster_support.tsv.gz` | 全量参考覆盖和未判定分母，代表分区逐簇单位数、最大单位贡献、主要身份占全簇比例和原种子最低匹配 Jaccard |
| `effect_preservation.tsv.gz` | 各程序 × 类型 × 条件的原始效应、重构值、偏移、反向与相对匹配基线的变化。负的 change_vs_control 表示绝对偏移缩小 |

详细逐细胞比较以工作分区建议为锚点，纳入备选、每个策略按全量 F1 选出的代表（`representatives_per_family` 默认 1）、`compare_ids` 和匹配对照。对代表方案补入相邻实测分辨率，以及各轴有非零变化时绝对 F1 差最大的一对，见 `strategy_pairs.tsv` 的 `reason`。逐细胞综合一致性只汇总锚点与代表的比较。未能推荐时采用可复现的展示锚点，不能作为优选。没有全网格两两展开。分区 ID 后缀 `_r0` 等是列序号，实际数值看 `resolution`。

## 手动清单

已有可追溯的高维坐标和分区可直接用 `"$PY" -B "$S/evaluate_strategies.py" evaluation_input.json --out evaluation`。加 `--screen-only` 可只生成初筛。已有网页可据 `evaluation.json` 接线。路径相对清单，表格为 TSV 或 TSV.GZ，唯一 `cell_id` 必须与固定集合完全一致。

```json
{
  "cells":"cells.tsv.gz", "unit":"animal", "label":"type", "reference_kind":"external",
  "condition":["time","treatment"],
  "spaces":[{"id":"pca30","family":"none","params":{"backend":"scanpy","dims":30},
    "coordinates":"pca.tsv.gz","baseline":"pca30",
    "partitions":[{"id":"pca_k15_r04","resolution":0.4,"params":{"k":15},
      "labels":{"path":"clusters.tsv.gz","column":"r04"},"seed":1234,
      "repeats":{"1235":{"path":"other.tsv.gz","column":"r04"}}}]}]
}
```

高维表含 `cell_id` 和有序数值列。也可用 `coordinates` 指向 NPY，另给 `coordinate_ids` 表和 `dimensions` 前 d 维。只有图时用 `graph_only:true`，不填坐标。每个 `baseline` 应匹配同口径空间。`record` 对应真实 viewer 分支。手动清单的 `states`、`markers` 和 `confirmation` 指向已冻结的分数列，须附上游特征重叠审计。`diagnostic_markers` 和 `diagnostic_confirmation` 用身份名列出仅可诊断的签名，省略时全部作诊断。只有已核实无重叠才填空数组。原生重放可用自动生成的 `native_scanpy`、`native_seurat` 或提供已核验的 `repeats` 三者之一。
