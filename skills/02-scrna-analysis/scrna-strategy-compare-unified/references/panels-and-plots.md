# 共同面板与信号

## 按当前对象选择面板

先明确真正共同拟合的基础类型，依显示顺序放入 `input.celltypes`。同一个基础类型内再细分时不展示多类型身份栏。父类与子类不重复计数。连续身份分数和状态相似性不证明细胞来源。

- 小鼠肺或气道用 `species: "Mus musculus"` 及正确 tissue，选 `panels.preset: "mouse_lung"`。[上皮](mouse-lung-epithelial-panels.md) · [免疫](mouse-lung-immune-panels.md) · [基质](mouse-lung-stromal-panels.md) · [内皮](mouse-lung-endothelial-panels.md) · [分层参考](unified-reference.md)
- 成人原代人肺用 `species: "Homo sapiens"`、`tissue: "lung"`、`stage: "adult"`，选 `human_lung`。查看[成人肺四类面板](human-lung-panels.md)与[巨噬细胞程序](macrophage-ucell.md)。如需跨阶段参考可独立使用 `human-lung-reference` 后按 ID 加入标签或分数。人肺面板不启用小鼠参考。
- 两个后端在一次运行内读取同一份资源，`panels.json` 保存选中定义及来源。`select_mouse_lung_panels.py` 和 `select_human_lung_panels.py` 均支持 `--list`、`--immune` 等整类选择或按顺序指定类型。单类也可用相应完整 preset 名称。仅选择面板不改成员。跨物种不要自动套用同名类型。

```bash
"$PY" -B "$S/select_mouse_lung_panels.py" --list
"$PY" -B "$S/select_mouse_lung_panels.py" AT1 AT2 --format modules > modules.json
```

## 自定义面板

模板 `preset` 默认为 null。用项目已有定义优先，记录 `source`。先按适用的知识预选身份、稀有群体和状态程序，再确定哪些程序进入 `evaluation.states`。下例仅演示字段结构。

```json
{
  "input":{"celltypes":["TypeA","TypeB"]},
  "panels":{
    "genes":["G1","G2","G3"],
    "modules":{"ID_A":["G1","G2"],"ID_B":["G3","G4"],"Program1":["G5","G6"]},
    "cellclass_identity":{"LineageA":["G1","G4"]},
    "by_celltype":{
      "TypeA":{"genes":["G1"],"modules":["ID_A"],"identity_module":"ID_A"},
      "TypeB":{"genes":["G3"],"modules":["ID_B"],"identity_module":"ID_B"}
    }
  },
  "evaluation":{"states":["Program1"]}
}
```

`modules_file` 可替代 `modules`，内容为模块名到正向成员列表的字典。默认 replace 整套替换，merge 按名覆盖预设。自定义 Gene 列表整体替换。未分配项进入公共页。替换面板时同步调整 `by_celltype`、`identity_module`、状态程序和来源。

共同打分在完整 RNA log1p 上使用 pyUCell，默认 max_rank 1500、平均并列秩、无平滑。采用精确符号交集，缺失、未评分与实测全零分别留在 `coverage.tsv`。匹配不足两个成员或超过最大秩时不计分。展示某个状态不会自动把它加入推荐。不要把已用于建模或选择的基因重新声明为独立验证。

## 展示与诊断

- 生物学组图每页最多六项，按实际数量排布。相同信号跨策略沿用相同数值和色阶。技术及样本字段按[单位和来源](cell-context.md)核对。历史信号按 `cell_id` 对齐后可用 `plot_signal_panels.py` 与 `plot_cell_context.py` 单独补图。
- [簇 F1](signal-clusters.md)和[高维 kNN 纯度](knn-marker-purity.md)共用固定高信号定义，检查 `ranking/` 中的逐信号排名和逐样本合计。默认阈值为全体第 90 百分位，要求值为正，保留并列。它们定位信号富集，不能替代参考身份验证。
- [离线页面](viewer.md)可并排比较相同信号在不同策略中的分布。无统一参照或未提供的信号保留缺项说明。
