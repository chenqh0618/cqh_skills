# 本地左右对比页

## 统一参考

小鼠肺统一参考的清单可添加 `"reference_panel":"reference_panel/index.json"`。[构建与核查](unified-reference.md#连接比较页)列出输入、版本绑定与交互方式。带参考页默认右框为 Reference，两框均可切回静态组图或 Gene。省略该字段的原清单继续原显示逻辑。

## 两框操作

- **同方案 · 两种图层** 由两个框共用分支和嵌入，分别选择图层与页码。通常左侧显示 Cluster，右侧优先显示分层参考或第一个有实际图片的信号。指标跳转自动回到该模式。
- **跨方案 · 左右独立** 的 A 和 B 可分别选择任意成功分支，嵌入下拉框取交集，缺少共同嵌入时说明原因。默认同步图层和页码，同一基因在各自坐标中按固定 RNA 值和色阶着色。同步 Reference 时按 track ID 对齐。关闭同步后可分别选页、查基因和查看参考。
- **分区对照** 从 `strategy_pairs.tsv` 对应的评价记录选择已比较分区，显示两侧目标分辨率、ARI 和 NMI。新生成的配对图会单独显示所选分辨率，历史组图按各小图标注查找。手动换方案时清除配对读数。不要比较两个散点的屏幕位置来推断细胞迁移。
- `--stage render --from-evaluation eval_01` 默认读取已经冻结的评分、排名和系统评价。源目录未计算信号排名时只保留可用项。加 `--rank-signals` 可补算。仅修改 HTML 模板或排序跳转时使用下方生成器重建页面，无需再次计算二维布局。

## 面板内的全基因查询

新建完整比较时，参考配置 `html.gene_expression` 默认为 `true`。已启用 Gene 的左右面板各有一个查询框，初始显示预设组图。输入基因名后按 Enter 或点击候选，在该面板显示单基因大图。清空输入可回到原页。切换嵌入或策略保留两侧基因，点图可放大。上方排名搜索继续按实算 F1／kNN 定位原图。

`run_compare.py` 使用完整 `fit/rna.h5ad` 的 X 和 `views.tsv` 自动生成 `gene_expression/index.json`。重建查询块时可直接运行以下命令，`target-sum` 须与 RNA 的实际归一化目标一致。

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/prepare_gene_expression.py" run_01/fit/rna.h5ad run_01/views.tsv \
  --target-sum 10000 --out new_gene_expression
```

`views.tsv` 每个完成的 branch × embedding 一行，需含 `record`、`embedding`、`path`、`x`、`y` 列。`path` 相对该 TSV，指向包含唯一 `cell_id`、实际 x/y 列的坐标表。各图覆盖固定成员，按 ID 对齐。表达矩阵的列名为唯一基因名或未映射原 ID。由调用方确认是完整的非负 RNA log1p。重复符号须在原始计数上先行合并。

`gene_expression` 指向查询索引，相对于 viewer 清单。每块记录稀疏非零位置和 float32 表达，坐标用 float64，按内容校验。默认按固定细胞 P1–P99（含零）着色，端点重合时按实际范围，保留全零基因。导出器的 `limits` 可登记预设面板的实际边界。生成器将数据打包在 HTML 旁，浏览器只在查询时加载。没有可靠表达矩阵的历史页面省略该索引。

## 结果清单接口

生成器读取组图及可选的全基因查询索引。用任务内 JSON 清单连接实际产物。清单中的图片路径相对于清单文件，评价表路径相对于评价摘要。生成器直接链接 HTML 目录内的文件，将目录外的图片和下载表收集到同级 `<页面名>_assets/`，再生成目录内的相对 URL。相同内容的外部图片可供多个分支复用。支持 PNG/JPEG/WebP/SVG，不接受远程或 data URL。

```json
{
  "title": "某细胞集的策略比较",
  "description": "固定细胞集，共用整合参数，两框独立选择内容。",
  "celltypes": ["TypeA", "TypeB"],
  "signal_panels_per_page": 6,
  "by_celltype": {
    "TypeA": {"genes": ["GeneA"], "modules": ["program_A"]},
    "TypeB": {"genes": ["GeneB"], "modules": ["program_B"]}
  },
  "notes": ["每个模块使用的 assay/layer 和面板来源见评分表。"],
  "axes": [
    {"key": "normalization", "label": "Normalization", "values": ["log1p", "pearson"]},
    {"key": "integration", "label": "Integration", "values": ["none", "harmony"]},
    {"key": "pc", "label": "PC", "values": [15, 25]}
  ],
  "records": [
    {
      "id": "ln_none_pc15",
      "params": {"normalization": "log1p", "integration": "none", "pc": 15},
      "status": "completed",
      "views": {
        "UMAP": {
          "gene": [
            {"path": "figures/ln_none_pc15/type_a_genes.png", "celltypes": ["TypeA"], "signals": ["GeneA"], "caption": "TypeA · GeneA，RNA log1p"},
            {"path": "figures/ln_none_pc15/type_b_genes.png", "celltypes": ["TypeB"], "signals": ["GeneB"], "caption": "TypeB · GeneB，RNA log1p"}
          ],
          "module": [
            {"path": "figures/ln_none_pc15/type_a_modules.png", "celltypes": ["TypeA"], "signals": ["program_A"], "caption": "TypeA · Program A，RNA UCell 0–1"},
            {"path": "figures/ln_none_pc15/type_b_modules.png", "celltypes": ["TypeB"], "signals": ["program_B"], "caption": "TypeB · Program B，RNA UCell 0–1"}
          ],
          "cellclass_identity": [{"path": "figures/ln_none_pc15/classes.png", "signals": ["class_A", "class_B"], "signal_labels": {"class_A": "Class A", "class_B": "Class B"}, "caption": "大类身份，RNA UCell 0–1"}],
          "celltype_identity": [{"path": "figures/ln_none_pc15/types.png", "celltypes": ["TypeA", "TypeB"], "signals": ["identity_A", "identity_B"], "signal_labels": {"identity_A": "TypeA", "identity_B": "TypeB"}, "caption": "两类的连续 RNA 身份评分，跨分支固定色阶"}],
          "technical": [{"path": "figures/ln_none_pc15/technical.png", "caption": "QC 原单位，固定色阶"}],
          "metadata": [{"path": "figures/ln_none_pc15/metadata.png", "caption": "样本属性，固定颜色"}],
          "cluster": [{"path": "figures/ln_none_pc15/clusters.png", "resolutions": [0.2, 0.4], "caption": "resolution 0.2、0.4"}]
        }
      }
    },
    {
      "id": "pearson_harmony_pc25",
      "params": {"normalization": "pearson", "integration": "harmony", "pc": 25},
      "status": "failed",
      "reason": "在本次输入上该表示空间未计算成功。",
      "views": {}
    }
  ]
}
```

- `axes` 按下拉框的展示顺序列出本次登记的参数轴，例如 HVG、图 k 或 UMAP min.dist。单一固定结果可用空轴列表。
- `values` 为字符串或有限数值，按给定顺序显示。`params` 必须包含且仅包含所有轴，每个组合唯一；相同组合有多个 run 时添加 run/version 轴。
- 不要求笛卡尔积齐全。选择器从左到右约束后续可选值，前序参数改变后，后序保留仍有效的选择，否则选第一个实际存在值。清单中的 failed 组合仍可选并显示原因；默认选择第一条记录。
- `views` 按真实嵌入命名，例如 UMAP、tSNE；后端 reduction 作为轴、caption 或 notes 明确记录。同一分支同一嵌入的各图层共用坐标。缺少某嵌入就不提供该选项。
- 新绘制的生物信号图登记 `signal_panels_per_page: 6`。Gene、UCell 和两种连续身份实图页在 `signals` 中按实际顺序列出 1 至 6 个 ID。旧清单按既有图页读取。
- 新比较在清单顶层登记本次共同拟合的 `celltypes`。每个完成的嵌入均需 `cellclass_identity`。多个基础类型时另需 `celltype_identity`，单个类型时省略。两栏都接受分好页的连续身份评分组图。若基础类型清单确实未定，传 `[]` 并在 notes 说明来源限制。旧清单可直接重建，省略顶层 `celltypes` 时沿用原有校验口径。
- 多类型清单的 `gene`、`module` 和 `celltype_identity` 各自覆盖所有纳入类型。每页的 `celltypes` 列出该页信号所属类型，公共页可省略此字段，逐信号归属保存在解析配置。图注写明内容与评分口径。页码选择框展示类型名称，切换类别从第一页开始。根据用户显式范围关闭 Gene 或 UCell 时，该键传空列表。
- 完整多类型比较从解析配置取 `panels.by_celltype` 写入清单顶层 `by_celltype`。生成器将每个类型的 `genes`、`modules` 与各嵌入该类型页及公共页的信号 ID 核对。若某个类型的所有信号共用一页，在该页列出对应类型名。
- 查找或匹配后仍缺少适用面板时，保留文字页，如 `{"celltypes":["TypeB"],"signals":["program_B"],"reason":"该模块只匹配到一个基因，无法计算 UCell。"}`。已有 ID 的缺项计入清单核对，仅有类型、尚无可靠定义时可省略 `signals`。原因页省略 `path`，可与有图页一起翻页。排名跳转只定位实图。
- completed 记录至少有一个 view，每个 view 需要 cluster 图和至少一种信号或背景图层。内容选择器只列整份清单登记过的类别，个别嵌入缺少的类别标为不可用。failed 记录需要 reason 且 views 为空。
- 完成态路径不存在／空文件时构建失败。文件在页面生成后被移动或服务器无法读取时，页面清除旧图并提示失败路径，避免左右配错。
- `caption` 与 `notes` 填实际表达层、分数尺度、坐标来源和关键限制。同名程序采用不同来源时注明实际成员和定义。标题与说明以文本渲染，避免把用户字符解释为 HTML。

## 评估指标和信号搜索

系统评价下方独立一行显示**评估指标、Gene、UCell score、Identity**。点击后三个框可展开列表，输入 ID 或展示名可忽略大小写匹配部分文字。用鼠标点击或方向键和 Enter 确认，Esc 取消输入。切换评估指标时保留已选信号。

- Gene 和 UCell score 的候选来自 F1 与 kNN 排名记录。当前指标可排名的项定位到最佳分支、嵌入和对应页，缺项显示原因。
- Identity 将两个身份图栏合并搜索，候选名标注 cellclass 或 celltype。新身份页用 `signals` 列出本页稳定 ID，可用 `signal_labels` 给这些 ID 设置展示名。同一层级同一 ID 的展示名须一致，两层级允许重名。缺少索引的历史图仍可用下方图层按钮浏览。
- 若身份有实算的第一名，在对应排名条目中将 `signal_type` 填为实际的 `cellclass_identity` 或 `celltype_identity`，保留排名表的信号 ID。生成器按层级和 ID 核对最佳分支各嵌入的原图页。仅有图的身份在当前分支和嵌入内定位，显示“仅展示”。若当前嵌入缺图，页面显示缺项原因。

## 按信号的最高 F1 定位

完整排名在清单顶层提供 `f1_targets` 数组。共同整合的对象使用全体固定细胞上的排名，页面的 celltype 表示面板归属。分别拟合的细胞集、主扫描和补充投射各自关联本范围内的 `rank=1`。核对胜出 branch 的参数、原始 resolution、簇号、F1 和 `same_f1_branches`。并列时沿用排名脚本的次序。没有排名数据的旧清单沿用手动选择。

```json
{"f1_targets": [
  {"signal_type":"gene","signal":"GeneB","branch":"ln_none_pc15","resolution":0.4,"cluster":"2","f1":0.48,"same_f1_branches":1},
  {"signal_type":"module","signal":"program_A","label":"Program A","branch":"ln_none_pc15","resolution":0.2,"cluster":"0","f1":0.37},
  {"signal_type":"celltype_identity","signal":"identity_A","label":"TypeA","branch":"ln_none_pc15","resolution":0.4,"cluster":"2","f1":0.45},
  {"signal_type":"gene","signal":"Absent","reason":"无高信号细胞"}
]}
```

`signal` 保留排名表的 ID，`label` 是用于展示的名称。新比较在每个 Gene 或 UCell 页的 `signals` 中列出实际信号 ID。不同定义必须使用不同 ID，共享 ID 在多个类型页重复展示时，两种排名均跳至当前嵌入内第一次实际绘制该信号的页。旧清单继续按展示名称唯一匹配。缺少目标图页或分支失败会报错。不可排名条目以 `reason` 记录原因。

在同方案模式，选中有排名的信号会同步全部建图参数，左框切回 Cluster，右框定位对应信号。F1 同时定位目标分辨率并标明簇号。kNN 显示邻居数和纯度，左框打开该分支的簇图。手动更改任一框的内容或页码会清除排名定位并保留另一框的图页。切换嵌入时按该嵌入的真实排名页码定位。仅展示身份只更新右框。

## F1 与 kNN 双指标定位

可另行提供顶层 `knn_targets` 数组；信号类型、ID、展示标签、branch ID、页定位和不可排名原因与 `f1_targets` 相同。一个 kNN 第一名记录示例：

```json
{"signal_type":"gene","signal":"GeneB","branch":"ln_none_pc15","k":20,"purity":0.42,"baseline":0.10,"same_purity_branches":1}
```

数值使用实际结果。若手动参数含 k，其值须与该记录一致。kNN 条目省略 resolution 和 cluster。两种指标齐全时默认 F1，只有一种时显示该指标。没有排名记录时仍可检索已登记的身份图，并可手动选择分支参数。

## 生成与更新

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/build_viewer.py" results/viewer_manifest.json \
  --output strategy_comparison_local.html --check

python3 "$SCRNA_COMPARE_DIR/scripts/build_viewer.py" results/viewer_manifest.json \
  --output strategy_comparison_local.html
```

`--check` 只检查清单和文件；新输出默认拒绝覆盖。用户授权更新该可再生成页面时加 `--replace`。已有关键结果版本按目标项目约定保留，不用本脚本移动分析数据。

生成器内联搜索和绘图逻辑，图片和查询数据块使用本地相对路径。交付目录支持本地文件和 HTTP 两种打开方式。可在该目录运行 `python3 -m http.server --bind 127.0.0.1`。

## 验证

在 file 和 HTTP 两种模式下，核对两套分支对应不同坐标、同步和取消同步、分区对照数值、全基因查询及窄屏。缺少浏览器时只报告实际完成的检查。

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/test_viewer.py"
```

测试使用临时素材，覆盖多类型比较、单类型细分、旧清单、逐类型信号缺项、共享信号排名跳转及文件路径。Node 可用时执行生成页面的 JS，检查参数、嵌入、图层和分页切换后的左右图片。

修改全基因查询时，用 `python3 "$SCRNA_COMPARE_DIR/scripts/test_scanpy_compare.py"` 验证 RNA 导出及细胞顺序。在未启用分层参考且具备两种不同策略坐标、两种嵌入的测试页运行 `node "$SCRNA_COMPARE_DIR/scripts/test_gene_browser.cjs" compare.html GeneA GeneB ZeroGene`，三个参数分别替换为两个有表达的基因和一个已收录的全零基因。浏览器测试使用本机可加载的 playwright-core 和 Chromium，可用 `CHROMIUM_PATH` 指定浏览器。它会在 file 和本机 HTTP 模式下检查双侧绘图、切换、清空、放大、快速查询和资源加载失败后的恢复。

浏览器验收时分别从本地文件和以交付目录为根的 HTTP 服务打开页面。检查实际适用的身份栏与其他图层、左右图解码、参数切换、分页、放大、窄屏和下载表，确认缺项页显示原因并清除上一页的图片。

## 系统评价入口

生成器接受可选 `--evaluation <evaluation.json>`，或在 viewer manifest 中用相对路径声明 `evaluation`。使用[计算入口](evaluation.md)生成该摘要。构建时将摘要一并写入 HTML、校验 TSV 链接并相对输出页面重定位，直接以 file:// 打开时也能切换用途、展开指标和定位图页。未提供评价的旧清单仍可直接使用。推荐条目只有在关联到已完成记录时才显示原图按钮。分区可由记录的 resolution 轴定位，或在每个嵌入的 cluster 页对象附上实际 `resolutions` 列表，精确标明同页包含哪几档。纯空间基线允许只展示数值。
