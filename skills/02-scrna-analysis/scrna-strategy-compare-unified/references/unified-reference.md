# 小鼠肺统一参考流程

## 何时接入

新建完整比较且已核实为小鼠肺或气道时，解析 `assets/reference_config.json` 的 `reference_policy`，默认选用独立的 `mouse-lung-reference`。显式任务设置优先。仅重做历史页面时保持原清单。若需用新包复核已有网格，将新映射、数表与 HTML 写入独立目录。不得凭文件名猜物种、组织、细胞范围或基因符号。

两个技能可以并列安装，也可以把 `MOUSE_LUNG_REFERENCE_SKILL` 指向参考技能目录。需要完整参考时，在每台服务器执行一次 `python3 "$MLR/scripts/configure_reference.py" set /path/to/ref/mouse_lung_reference/v1.0 --full`，其中 `MLR` 为参考技能目录。数据位置按 `--reference`、`MOUSE_LUNG_REFERENCE_DIR`、本机配置、内置精简包依次解析。已绑定目录失效时会报错。用 `--version` 核对版本。不同的显式版本或清单摘要不得混用。未启用此功能时，通用比较和旧网页均无额外运行依赖。

导出或公开共享时，在独立参考技能的 `references/NOTICE.md` 或相应离线目录中查阅来源条款。保留数据集编号、原研究署名和衍生步骤。对外部指定版本沿用实际版本自身的来源说明。

运行器仅在 `input.species="Mus musculus"`、`input.tissue` 为 `lung`、`airway` 或 `lung and airways` 且提供独立单位时自动接入。`reference_policy.mode` 取 `auto`、`off` 或 `on`。显式 `evaluation.label` 优先于自动参考。`scope` 默认为空字符串，单谱系分析填写下文四类之一。运行器传入 `fit/rna.h5ad` 的 `layer:counts`，在 `mapping/` 写入固定参考输出。仅有部分参考产物时不能自行补全。手动接入示例如下。

## 固定 RNA 与细胞身份

```bash
S="$SCRNA_COMPARE_DIR/scripts"
python3 "$S/reference_bridge.py" --check --version 1.0
python3 "$S/reference_bridge.py" query.h5ad --scope Epithelial --version 1.0 --out mapping
```

- 输入 H5AD 为完整 RNA，细胞 × 小鼠基因符号。默认 X 是计数。X 是每细胞 10,000 归一化的自然对数 `log1p` 时加 `--layer log1p`。计数位于命名层时用 `--layer layer:counts` 等。所有策略使用相同细胞、表达、身份和状态。完整度不足时停止对应映射并报告。
- 单谱系可用 `Epithelial`、`Endothelial`、`Stromal`、`Immune`。四大类共同建图时省略 `--scope`。一个样本只能对应一个处理与时间组合。元数据中的 `unit` 应为实际独立动物或供体。
- `mapping/assignments.tsv.gz` 的 `reference_label` 只含跨研究 L2 和拒识，`reference_parent` 是通过校准的 L1。单谱系评价进一步屏蔽跨谱系标签，但原始调用仍在映射表中。`l2` 保留单研究暂定结果。若计算样本构成，要用全量映射并同时报告拒识数和分母。

## 系统评价

在[通用评价清单](evaluation.md)中加入以下对象，并保留 `cells`、`unit`、`spaces`、实际分区和设计字段。示例中的 `mapping` 和可选的 `reference` 都相对评价清单。仅传术语层级或未提供映射不能产生逐细胞评价。

```json
{
  "mouse_lung_reference": {
    "species": "Mus musculus",
    "tissue": "lung",
    "mapping": "mapping",
    "scope": "Epithelial",
    "version": "1.0"
  }
}
```

该块启用统一身份，替换通用清单的 `label`、`parent` 和 `reference_kind`。未指定 `markers` 时自动使用参考模型留出的基因。显式 `mode: off` 或省略整块时执行旧接口。传入 `contrast` 时以个体为单位在同一时间层内计算组间差异。初筛仍使用统一 L2。正式评价还会生成 L1 诊断及 L3 表。

```bash
python3 "$S/evaluate_strategies.py" evaluation_input.json --out evaluation
```

| 读数 | 口径 |
|---|---|
| 身份与分区 | L2 以主身份为参照，按样本和父类汇总。联合对象额外计算 L1 的跨样本 F1，含已通过 L1、未通过 L2 的细胞。单谱系不估计 L1 F1。 |
| `subtypes.tsv` | 只有在相同模型、实验、证据等级和父类中有至少两个可比较的互斥亚型时才排名。每个亚型至少 20 个细胞、3 个独立单位。对拒识和不适用者分别留痕。 |
| `states.tsv.gz` 与 `effects.tsv.gz` | 在适用 L2 内，用其他样本的 k 近邻估计每个细胞的固定 RNA 分数。逐样本计算 Spearman ρ。各组至少两个单位时，输出重建效应减实测效应。 |
| `state_by_signal.tsv.gz` | 同一类型和签名在各空间共同可估的样本上等权平均 ρ。分数只在自身定义内比较。 |
| `state_by_study.tsv.gz` | 按处理模型、研究、证据层、类型分别排序。签名等权。默认与最高 ρ 相差 ≤0.01 时，优先较小的同期效应绝对偏移。无共同对比则按 ρ 排序。 |
| `reference_metrics.tsv.gz`、`subtypes_support.tsv`、`signal_population_coverage.tsv` | 逐样本与类型证据、缺失或无法参与排名的原因。 |

L3 没有指定细分父类的连续程序可在其 L1 内分类型检查。它们描述表达相似性，不能直接用作细胞归属、差异显著性或谱系证据。展示不同研究的相近状态时按别名查找，保留各自的数值与排名。

## 连接比较页

另备 `views.tsv`。每一行对应已完成的分支和二维嵌入。`path` 是相对该 TSV 的实际坐标表，含 `cell_id` 和指定的 x、y 列。`space` 对应评价清单中的高维表示 ID。不同图参数可以共用同一坐标表。以下是表头和示例行。

```text
record	embedding	path	x	y	space
harmony_k20	UMAP	xy/harmony.tsv.gz	UMAP_1	UMAP_2	harmony
harmony_k20	tSNE	xy/harmony.tsv.gz	tSNE_1	tSNE_2	harmony
```

```bash
python3 "$S/prepare_reference_panel.py" --mapping mapping --scope Epithelial \
  --views views.tsv --rankings evaluation --version 1.0 --out reference_panel
python3 "$S/build_viewer.py" viewer.json --evaluation evaluation/evaluation.json \
  --output site/compare.html
```

在 `viewer.json` 顶层添加 `"reference_panel": "reference_panel/index.json"`。使用外部包时，映射、评价和面板准备都指定该版本。面板准备阶段生成与实际清单绑定的离线参考目录，按细胞 ID 对齐二维坐标，写出内容寻址的数据块。生成器会收集所需文件，校验长度与摘要。移动 `site/` 时保留整个目录结构。

左右两侧可独立选择 L1、L2、拒识、来源诊断、L3 连续分数或研究内互斥亚型。按模型、研究、父类、证据层和检索词筛选。通过「来源、处理条件与签名」查看原标签和分组支持，通过「定位组内首位」跳到对应空间。相同签名跨策略使用固定色阶。组内排名不能跨不同研究、标签、归一化尺度或查询总体直接比较。
