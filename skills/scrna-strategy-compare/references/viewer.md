# 本地左右对比页

## 结果清单接口

生成器只消费已经画好的组图，不读取 Seurat、不计算分数。用任务内 JSON 清单连接实际产物。清单中的图片路径相对于清单文件，评价表路径相对于评价摘要。生成器直接链接 HTML 目录内的文件，将目录外的图片和下载表收集到同级 `<页面名>_assets/`，再生成目录内的相对 URL。相同内容的外部图片可供多个分支复用。支持 PNG/JPEG/WebP/SVG，不接受远程或 data URL。

```json
{
  "title": "某细胞集的策略比较",
  "description": "固定细胞集，左侧按类别查看组图，右侧各 resolution 聚类。",
  "notes": ["每个模块使用的 assay/layer 和面板来源见评分表。"],
  "axes": [
    {"key": "normalization", "label": "Normalization", "values": ["LogNormalize", "SCT"]},
    {"key": "integration", "label": "Integration", "values": ["none", "harmony"]},
    {"key": "pc", "label": "PC", "values": [15, 25]}
  ],
  "records": [
    {
      "id": "ln_none_pc15",
      "params": {"normalization": "LogNormalize", "integration": "none", "pc": 15},
      "status": "completed",
      "views": {
        "UMAP": {
          "gene": [{"path": "figures/ln_none_pc15/genes.png", "caption": "RNA/data；6基因，2×3"}],
          "module": [{"path": "figures/ln_none_pc15/modules.png", "caption": "RNA/data UCell；9模块，3×3"}],
          "technical": [{"path": "figures/ln_none_pc15/technical.png", "caption": "QC 原单位，固定色阶"}],
          "metadata": [{"path": "figures/ln_none_pc15/metadata.png", "caption": "样本属性，固定颜色"}],
          "cluster": [{"path": "figures/ln_none_pc15/clusters.png", "caption": "resolution=0.15/0.35"}]
        }
      }
    },
    {
      "id": "sct_harmony_pc25",
      "params": {"normalization": "SCT", "integration": "harmony", "pc": 25},
      "status": "failed",
      "reason": "在本次输入上该表示空间未计算成功。",
      "views": {}
    }
  ]
}
```

- `axes` 是实际参数轴，顺序也是下拉框顺序；可添加 HVG、SNN k、UMAP min.dist 等任意轴，名称不限定为 E10 的五个参数。单一固定结果可用空轴列表。
- `values` 为字符串或有限数值，按给定顺序显示。`params` 必须包含且仅包含所有轴，每个组合唯一；相同组合有多个 run 时添加 run/version 轴。
- 不要求笛卡尔积齐全。选择器从左到右约束后续可选值，前序参数改变后，后序保留仍有效的选择，否则选第一个实际存在值。清单中的 failed 组合仍可选并显示原因；默认选择第一条记录。
- `views` 按真实嵌入命名，例如 UMAP、tSNE；后端 reduction 作为轴、caption 或 notes 明确记录。同一 view 的左右图必须使用同一坐标。缺少某嵌入就不提供该选项。
- 每类图都是 page 列表，一页只放一个对象；不同基因／模块数量在绘图阶段排版。左侧用四个内容按钮切换 `gene`、`module`、`technical`、`metadata`，选中项高亮。整份清单缺少的类别隐藏，当前嵌入缺少的类别禁用。多页左图在页码框两侧提供“上一页”和“下一页”，首尾禁用对应方向。切换类别从第一页开始，页码框支持直接跳页。旧清单可省略新字段。
- completed 记录至少有一个 view；每个 view 需要 cluster 图和至少一种左图。关闭任一左图类别时可省略该键或传空列表，缺失类型不会显示为可用。failed 记录需要 reason 且 views 为空，避免露出旧结果。
- 完成态路径不存在／空文件时构建失败。文件在页面生成后被移动或服务器无法读取时，页面清除旧图并提示失败路径，避免左右配错。
- `caption` 与 `notes` 填实际表达层、分数尺度、坐标来源和关键限制；例如 PATS/ADI 用相同面板必须注明。标题与说明以文本渲染，避免把用户字符解释为 HTML。

## 按信号的最高 F1 定位

完整排名可在清单顶层提供可选的 `f1_targets` 数组。每个“类型、信号”取本页排名表已有的 `rank=1`；按 celltype 和排名范围分别关联，不得跨主扫描、补充投射或不同细胞集取优。核对胜出 branch 的参数与清单记录一致，使用原始 resolution、簇号、F1 和 `same_f1_branches`。并列时沿用排名脚本的次序。没有排名数据的旧清单直接沿用手动选择。

```json
"f1_targets": [
  {"signal_type":"gene","signal":"Sftpc","branch":"ln_none_pc15","resolution":0.4,"cluster":"2","f1":0.48,"same_f1_branches":1},
  {"signal_type":"module","signal":"AT1_mature","label":"Mature AT1","branch":"ln_none_pc15","resolution":0.2,"cluster":"0","f1":0.37},
  {"signal_type":"gene","signal":"Absent","reason":"无高信号细胞"}
]
```

`signal` 保留排名表的 ID，`label` 为实际作图名称，缺省时取 ID。在胜出记录的每种嵌入中，Gene 或 UCell 页面对象应通过 `signals` 列出该页实际画出的名称，如 `{"path":"figures/genes.png","signals":["Sftpc","Ager"]}`。生成器逐嵌入匹配唯一页码并内嵌离线索引。缺页、重名跨页或分支失败会报错。不可排名条目仅提供 `reason`，在选择框中禁用。

选择信号会同步全部建图参数、左图类别和页码，在右图标题旁显示目标 resolution、簇号和 F1。手动更改建图参数、左图类别或页码会清除定位；切换嵌入时保持定位。右侧继续使用同一分支的聚类组图。

## F1 与 kNN 双指标定位

可另行提供顶层 `knn_targets` 数组；信号类型、ID、展示标签、branch ID、页定位和不可排名原因与 `f1_targets` 相同。一个 kNN 第一名记录示例：

```json
{"signal_type":"gene","signal":"Sftpc","branch":"ln_none_pc15_k20","k":20,"purity":0.42,"baseline":0.10,"same_purity_branches":1}
```

数值使用实际结果。若手动参数含 k，其值须与该记录一致。kNN 条目省略 resolution 和 cluster。两种指标齐全时默认 F1，切换指标会带入同一信号；没有可用第一名时显示原因并保留参数。只提供一套索引时使用相应指标，均未提供时保留手动模式。

## 生成与更新

```bash
python3 <skill>/scripts/build_viewer.py <task>/results/viewer_manifest.json \
  --output <task>/strategy_comparison_local.html --check

python3 <skill>/scripts/build_viewer.py <task>/results/viewer_manifest.json \
  --output <task>/strategy_comparison_local.html
```

`--check` 只检查清单和文件；新输出默认拒绝覆盖。用户授权更新该可再生成页面时加 `--replace`。已有关键结果版本按目标项目约定保留，不用本脚本移动分析数据。

样式与交互随 HTML 保存，图片仍为相对路径，不嵌入图片。文件可以直接从本地打开；若需 HTTP，以交付 HTML 所在目录为根启动 `python3 -m http.server --bind 127.0.0.1`，具体端口与访问方式按用户环境处理。只管理本次启动的测试进程，不停止用户已有服务。

## 验证

```bash
python3 <skill>/scripts/test_viewer.py
```

测试使用临时素材，覆盖不同参数轴、缺失组合、非默认基因／模块数量对应的分页、失败分支、路径转义、图片缺失和有界输出更新；Node 可用时执行生成 HTML 的实际 JS、模拟 DOM 事件，并断言左右图片路径和显示状态。Node 缺失时跳过交互测试并明确报告。

这类 DOM 测试不等于浏览器解码和布局验收。验收时仅开放交付目录，检查图片与下载表都能从这个根目录访问。有浏览器时额外打开真实页面，检查 `img.complete && naturalWidth > 0`、控制台、两种展示模式、参数切换、放大、窄屏和本地 HTTP 访问。只取得 HTTP 200 或只通过语法检查不能报告“浏览器功能正常”。

## 系统评价入口

生成器接受可选 `--evaluation <evaluation.json>`，或在 viewer manifest 中用相对路径声明 `evaluation`。使用[计算入口](evaluation.md)生成该摘要。构建时将摘要一并写入 HTML、校验 TSV 链接并相对输出页面重定位，直接以 file:// 打开时也能切换用途、展开指标和定位图页。未提供评价的旧清单仍可直接使用。推荐条目只有在关联到已完成记录时才显示原图按钮。分区可由记录的 resolution 轴定位，或在每个嵌入的 cluster 页对象附上实际 `resolutions` 列表，精确标明同页包含哪几档。纯空间基线允许只展示数值。
