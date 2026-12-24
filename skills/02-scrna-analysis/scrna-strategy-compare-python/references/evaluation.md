# 系统评价的计算与交付

完整比较在原有 F1、kNN 逐信号排名之外执行这一流程。一次评价选一个可比较的固定细胞集、参照层级和拟合方式。同一来源的不同类型、直接拟合和参考投射各自运行。已有可追溯的标签、图和 RNA 分数可以复用。

## 统一参考

对已核实的小鼠肺或气道完整任务，优先按照[统一参考流程](unified-reference.md)准备 `mouse_lung_reference`。启用时主评价使用跨研究参考标签，L3 逐研究另列，原始 Gene 和 UCell 逐信号定位保留。未启用时按本页通用接口执行。

## 自动接口

运行器直接生成 `evaluation_input.json` 和专用逐细胞表。任务配置中的 `evaluation.label`、`parent` 和 `state_type_column` 指向 H5AD 的 obs 字段。`evaluation.states` 填经过核实的程序模块 ID，`markers` 是参照类别到单个留出基因符号的映射，`contrast` 使用 `input.condition_keys` 内的列和字符串分组。无可靠参照时只作可得的稳定性或状态诊断。仅有单一类型且来源明确时可指定 `state_population`。保留真实 ID 和分组，参考拒识不计为其他类型的阳性。把同一信号用于建模、参照或选参时，核查 `marker_overlap.tsv`，标为探索性一致性证据。与面板或任一实际 HVG 集重叠的参照 marker 不参与 AP 优选。另见 `signal_hvg_overlap.tsv` 中的基因、模块、状态与建模特征重叠。

未超过 `full_partition_limit` 时，运行器默认深评所有成功的原始分区。大网格使用下述分阶段选择。各空间以相同 HVG 数、同预处理及同维数的第一条未校正 PCA 作为拓扑比较基线。没有匹配基线时不填基线差值。scVI 潜空间的跨样本读数可独立报告。`graph_only` 仅比较分区，不给 BBKNN 赋予 PCA 的 ASW、混合、连续状态近邻或空间分数。

## 手工或历史输入

把项目对象中的实际数据导出为下列接口。路径相对评价清单，TSV 与 TSV.GZ 均可。细胞 ID 是字符串，顺序可按 ID 对齐，缺失、重复和多余成员需查清。每次以相同细胞集合的高维表示评分，UMAP/tSNE 用于展示。

```json
{
  "cells": "cells.tsv.gz",
  "unit": "donor", "sample_strata": ["lineage"],
  "label": "reference_type", "parent": "reference_lineage", "reference_kind": "external",
  "condition": ["time", "treatment"],
  "markers": {"TypeA": "heldout_A", "TypeB": "heldout_B"},
  "baseline": "pca", "seed": 17, "k": 20,
  "spaces": [
    {"id": "pca", "family": "none", "params": {"pc": 30}, "coordinates": "pca.tsv.gz"},
    {"id": "adjusted", "family": "harmony", "record": "harmony_k20",
     "params": {"pc": 30}, "coordinates": "corrected.npy", "coordinate_ids": "ids.tsv.gz",
     "partitions": [
       {"id":"harmony_k20_r04","resolution":0.4,"params":{"k":20},"seed":1234,
        "labels":{"path":"clusters.tsv.gz","column":"r0.4"},
        "repeats":{"1235":{"path":"second_seed.tsv.gz","column":"r0.4"}}}
     ]}
  ]
}
```

- `cells` 有唯一的 `cell_id`。指定 `unit` 为样本、供体或动物中实际独立的单位。缺少重复时保留描述性读数。设定 `label` 时声明 `reference_kind` 为 `external`（外部转移）、`independent`（独立获得）或 `internal`（内部注释一致性），`parent` 可省略。默认未知标签为空串、unknown、ambiguous，可用 `unknown` 覆盖。用外部图谱时，记录作者层级映射、留样本校准与拒识，并将固定调用按 ID 连接一次。报告跨物种、平台或词表差异。候选产生的聚类列用于分区评价。
- 坐标 TSV 有 `cell_id` 和有序数值列，`dimensions` 可选用实际列名列表。NPY 形式使用二维数值矩阵和行 ID 表，`dimensions` 可选用前 d 维。每个唯一的“表示 × 有效维数”登记一次，可挂多张图和多档分区。比较不同预处理时，以同一归一化/HVG/维度下的未校正空间为基线，可逐空间指定 `baseline`，记录各范围。失败空间可登记 `status: failed` 和 `reason`，下载覆盖表保留失败原因。
- `condition` 是受保护的分层字段。在同一参考身份和生物条件内重求高维近邻，跨单位的期望为 1−(本单位在层内的细胞数−1)/(层内总细胞数−1)。观察与期望的差保留正负方向。缺少交叉技术重复时只能解释单位混合；缺少分层设计时不估计该项。
- `markers` 指向预先留出的单基因表达或身份面板分数，来自共同的未整合表达层。簇映射用训练单位的簇内标签比例等权投票，在留出单位和同一上级身份内计算 marker AP、阳性率及 AP 增量。记录定义标签、拟合 HVG、选参面板与所用基因的重叠。
- 默认在每个固定参考身份内分别建邻域。可用 `state_type_column` 指定类型列，或对已按单一身份切片的对象用 `state_population` 声明其成员身份。每个类型及程序的共同可评分独立单位至少达到 `min_units` 才能参与推荐。类型内恒定的程序保留缺项原因。提供 `states`（固定程序列名列表）。有处理对比时按实际分组填写，例如 `"contrast":{"group":"treatment","test":"treated","control":"control","strata":["time"]}`。独立单位的条件归属需明确，两臂各至少两个单位。此入口计算独立两组均值差，配对或纵向设计需按其设计另建对比。跨单位近邻预测只使用坐标。比较每单位 Spearman ρ、同单位相对基线的近邻 Jaccard、每个程序和条件的 RNA 与重构效应及偏移。
- `record` 是原图 manifest 的准确 ID。缺少对应图时省略它；分区可以显式设为 null。相同父空间可在各分区指定不同的 record。参数与 viewer 重叠的字段逐项核对。分辨率不在 viewer 轴上时，为各嵌入的聚类页附上实际包含的 `resolutions` 数组，便于准确定位。
- `panel_ids` 可指定预先冻结的唯一细胞 ID 子集。可用 `asw_panel_ids` 提供该面板内经核实且有标签的固定 ASW 子集。否则常规面板按单位及 `sample_strata` 无放回抽样，每层默认上限 200，总上限 20,000。ASW 共同子样本默认最多 4,000。默认身份宏平均门槛为 20 个细胞、3 个独立单位，均可在清单覆盖。先对各有该身份的独立单位求 F1、再按身份和上级类型等权。参考覆盖与每单位 TP、调用及阳性数随表保存。空间在全样本上拟合时，这些读数评估已拟合图谱的跨样本可读性。

## 运行与复用

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/evaluate_strategies.py" evaluation_input.json --out evaluation_run
python3 "$SCRNA_COMPARE_DIR/scripts/build_viewer.py" compare_manifest.json --evaluation evaluation_run/evaluation.json --output compare_evaluated.html
```

计算入口使用 NumPy、pandas、SciPy 与 scikit-learn。生成网页只需要 Python 标准库。评价写入新的输出目录，失败时丢弃本次未完成的临时目录。项目适配器保存源文件、版本、RNA 层、实际面板和映射的来源。相同输入与参数直接使用已核验的评价产物。

- 所有可用空间按共同面板计算。分区不超过 `full_partition_limit`（默认 100）时，全量有参照细胞参与 ARI 和跨样本映射。更大的网格先在同一面板上计算轻量 F1，详细阶段再用全量成员。相同细胞的视觉参数变体复用同一评价。
- 唯一空间数超过 `full_space_limit`（默认 12）时，先对共同面板计算跨样本身份和程序读数，再对基线与每个策略家族在这两项各自领先的代表复核条件效应和类型内拓扑。可用 `space_detail_ids` 指定空间入围集，已登记的基线一同复核。
- 默认每个策略家族按基础 F1 选一个分区，再补入未校正基线代表。缺少身份分数时取较粗分辨率作为稳定性诊断。可用 `detail_ids` 冻结本轮深评集合（同时列入用户指定方案和需要的基线）。`--screen-only` 输出初筛表及候选清单，供大任务核对耗时和准备原生图的换种子结果。只在同阶段、相同口径和共同可算分母上比较候选。
- `run_compare.py` 的原图重放信息在分区的 `native_scanpy` 字段。校验图摘要、细胞顺序和形状，按原种子、迭代数与 resolution 在同一张稀疏邻接图重跑 igraph 加权 Leiden。仅当原分区 ARI=1 时保留重复种子标签、两两 ARI 和逐簇最佳匹配 Jaccard。其他算法提供 `repeats`，不要同时传两种入口。显式关闭重复种子用 `clustering.repeat_seeds=[]`，无稳定性证据时不得报告零稳定性。
- 输出 `metrics.tsv.gz`（指标、分母、层级、单位和缺失原因）、`coverage.tsv`、`evaluation_cells.tsv.gz`、`recommendations.tsv`、供 viewer 装载的 `evaluation.json` 及运行资源。混淆为 k 个高维近邻中同簇异标签的比例，碎片化为 1−Σp²。这里使用 scINTILLA 的原始分项思路。scIB 的身份保留与混合、scIB-E 的类型内结构评价分别解读。[scIB](https://doi.org/10.1038/s41592-021-01336-8) · [scINTILLA v2 预印本](https://www.biorxiv.org/content/10.64898/2026.07.27.740477v2.full) · [scIB-E](https://doi.org/10.1186/s13059-025-03869-z)

## 推荐的读法

身份图谱按分层跨单位 F1 给出可用空间，展示各上级类型 F1 差值、较难身份的召回、ASW 与条件内混合。分辨率结合 F1、共同“身份 × 单位”的留出 AP 增量、最低种子 ARI 和簇匹配。连续状态比较相同“程序 × 单位”的相关，在可估的共同对比上按程序分别比较绝对效应偏移。原始与预测效应值随结果公开。

`f1_tolerance` 与 `rho_tolerance` 默认各 0.01，是可提前调整的实际差异容差。接近最佳身份 F1 的分辨率优先考虑稳定性；接近最佳相关的空间优先考虑各程序的效应偏移名次。报告固定预测删一单位的差值范围、换种子次序变化和比较分母。信息不足时说明适用范围。一个候选可同时适用于身份图谱、另一个适用于类型内状态。逐信号 F1 和 kNN 的原图定位继续用于查找具体基因或模块的富集分支。
