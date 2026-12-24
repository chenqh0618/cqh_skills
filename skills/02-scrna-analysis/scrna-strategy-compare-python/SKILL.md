---
name: scrna-strategy-compare-python
description: "用于用户要求以 Python、AnnData 或 Scanpy 在固定细胞集上比较多种 scRNA 整合与聚类策略，或更新该比较的评分、图表及离线页面。支持未校正 PCA、Harmony、Scanorama、scVI 和 BBKNN，提供按样本的评价与左右对比 HTML。普通单方案分析、单独注释和 Seurat 工作流不触发。"
---

# Python scRNA 多策略整合比较

用同一批细胞、同一套未整合 RNA 和独立样本证据判断哪些参数适合身份图谱、分辨率选择或类型内状态。计算、评分、换种子和网页数据导出均可用 Python 完成。

按用户指定的策略和项目规范确定范围。输入只读，已有结果仅补图或更新 HTML 时从对应阶段继续。比较不改变原 QC 和细胞成员，不自行追加差异检验、轨迹推断或最终注释。

## 先核实输入

1. 读项目数据入口、样本表及上游记录。核实完整 RNA counts 的位置、feature 注释、物种组织、独立生物单位、批次和需要保护的条件。用 `obs_names` 作唯一细胞键。不同文库可能有同名条码，先按明确的文库映射建立全局 ID。
2. 用 [配置模板](assets/reference_config.json) 写任务内 JSON。输入可为完整 H5AD，指定 `counts_layer` 为命名层、`X` 或 `raw.X`。从其他格式转换、选择子集、处理重复符号及依赖准备见[输入与计算](references/analysis.md)。没有原始计数时不要将对数值或整合表示当作 counts。历史数表、坐标仍可单独评分或作图。
3. 用户值优先，其次是当前项目设置。模板只提供起点。先运行预检，向用户简述细胞范围、分支、预计产物和关键限制。核对 `unit_key` 与 `batch_key` 的真实含义，特别是供体、处理和时间是否混杂。没有独立单位时设置 `unit_key: null`，只作描述。

## 选择策略和共同信号

- 默认比较 `none`、`harmony`、`scanorama`。按需求增减策略、设置稀疏参数网格或选用 `scvi`、`bbknn`。按[计算方法与参数](references/analysis.md#策略和网格)区分全基因 log1p、PCA 特征、整合维数、下游维数、聚类图 k 和展示邻域。scVI 用计数拟合每个指定潜变量维数。BBKNN 产生邻接图，按原图做 UMAP 和 Leiden，仅参与适用的评价。
- 重新拟合默认仅在 HVG 中排除线粒体基因组编码基因、胞质核糖体蛋白、Sry 及常见性别标记，合并项目指定排除表。检查实际载荷和建模基因，保留全基因 RNA 用于展示和评分。
- 按[面板与评分](references/panels-and-plots.md)核实共同拟合的基础 celltype 和每种类型的 Gene、正向 pyUCell、连续身份面板。用项目或用户的定义优先，单一类型内再分状态时省略细胞类型身份栏。缺失、未评分、实测零分别记录。技术与样本组图按[字段和单位](references/cell-context.md)准备，缺少来源时保留缺项说明。
- 已确认的小鼠肺或气道可用 `scripts/select_mouse_lung_panels.py --list` 选择[上皮](references/mouse-lung-panels.md)、[免疫](references/mouse-lung-immune-panels.md)、[基质](references/mouse-lung-stromal-panels.md)、[内皮](references/mouse-lung-endothelial-panels.md)面板。完整比较默认按[分层参考流程](references/unified-reference.md)接入单独安装的 `mouse-lung-reference`，记录拒识，分开解释 L1、L2 和逐研究 L3。用户指定参照或关闭时服从选择。参考缺失时报告原因并保留其余结果。

## 执行与续跑

将 `SCRNA_COMPARE_DIR` 设为本技能 `SKILL.md` 所在目录的绝对路径，`PY` 设为项目 Python。以下命令在任务目录运行。配置中的输入路径相对配置文件，`--out` 指向新目录。

```bash
S="$SCRNA_COMPARE_DIR/scripts"
"$PY" -B "$S/run_compare.py" compare.json --check
"$PY" -B "$S/run_compare.py" compare.json --out run_01
```

- 只做计算可加 `--fit-only`。更新面板并重算对应评价时使用 `--reuse-fit run_01/fit --out run_02`。复用检查输入、程序、依赖、拟合参数及产物摘要。仅修图时用已保存的底表和绘图脚本。只更新网页时用 [build_viewer.py](references/viewer.md) 读原 `viewer.json`。
- 核对 `run.json`、`branches.tsv` 和 `fit/fit.json`。退出码 2 也可能表示部分成功，先看状态和日志。缺少依赖、细胞不足或某分支失败时记录具体原因，修复可解决的输入与环境问题。不能用未校正空间冒充成功整合。

## 评价与交付

- [逐信号簇 F1](references/signal-clusters.md) 与 [kNN 局部纯度](references/knn-marker-purity.md) 共用高信号定义。各图分支跨分辨率只保留一个优胜簇，局部纯度使用实际高维表示。逐样本核对入选计数。
- [系统评价](references/evaluation.md) 使用外部、独立或内部参照及共同分母。区分跨样本身份、分区稳定性、类型内程序和条件内单位混合。查看 `signal_hvg_overlap.tsv`，识别建模与评分共用的基因。条件字段仅用于评价分层，无法保证整合保留处理效应。缺少参照、独立样本或可比空间时说明无法推荐的用途。UMAP 外观和单项混合程度都不足以决定最优策略。
- 检查实际表示、聚类列和覆盖范围。验收[离线页面](references/viewer.md#验证)的默认图层、固定色阶、两侧切换、排名、全基因查询及本地资源。交付 `site/compare.html` 连同整个 `site/`，附 `resolved.json`、`branches.tsv`、`ranking/`、`evaluation/metrics.tsv.gz`、`evaluation/recommendations.tsv` 和主要限制。大对象按需用 [load_branch.py](scripts/load_branch.py) 装回所选分支。

## 调用示例

```text
使用 $scrna-strategy-compare-python 比较 lung.h5ad 的固定细胞。
counts 在 layers["counts"]，sample 是独立动物，按 batch 整合，保护 time 和 treatment。
比较 none、Harmony、Scanorama，HVG 2000，拟合 50 PCs，用 20/30 维，
k=15/30，Leiden 0.4/0.8。用项目面板，交付 UMAP、t-SNE 和离线对比页。
```

```text
使用 $scrna-strategy-compare-python 保留 run_01 的图和分区，
从 modules.json 替换正向模块，更新逐信号排名、评价和 HTML。
```
