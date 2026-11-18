# 本地左右对比页

## 结果清单接口

生成器只消费已经画好的组图，不读取 Seurat、不计算分数。用任务内 JSON 清单连接实际产物。图像路径相对于清单文件所在目录；生成器转换为相对于 HTML 的 URL，保留本地链接。支持 PNG/JPEG/WebP/SVG，不接受远程或 data URL。

```json
{
  "title": "某细胞集的策略比较",
  "description": "固定细胞集，左侧基因或模块，右侧各 resolution 聚类。",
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
- 每类图都是 page 列表，一页只放一个对象；不同基因／模块数量在绘图阶段排版。多页显示“组图页”选择框；只有基因／模块模式，没有单变量选择框。
- completed 记录至少有一个 view；每个 view 需要 cluster 图和至少一种左图。关闭模块时传 `module: []`，缺失类型不会显示为可用。failed 记录需要 reason 且 views 为空，避免露出旧结果。
- 完成态路径不存在／空文件时构建失败。文件在页面生成后被移动或服务器无法读取时，页面清除旧图并提示失败路径，避免左右配错。
- `caption` 与 `notes` 填实际表达层、分数尺度、坐标来源和关键限制；例如 PATS/ADI 用相同面板必须注明。标题与说明以文本渲染，避免把用户字符解释为 HTML。

## 生成与更新

```bash
python3 <skill>/scripts/build_viewer.py <task>/results/viewer_manifest.json \
  --output <task>/strategy_comparison_local.html --check

python3 <skill>/scripts/build_viewer.py <task>/results/viewer_manifest.json \
  --output <task>/strategy_comparison_local.html
```

`--check` 只检查清单和文件；新输出默认拒绝覆盖。用户授权更新该可再生成页面时加 `--replace`。已有关键结果版本按目标项目约定保留，不用本脚本移动分析数据。

样式与交互随 HTML 保存，图片仍为相对路径，不嵌入图片。文件可以直接从本地打开；若需 HTTP，在包含 HTML 和图片的目录启动 `python3 -m http.server --bind 127.0.0.1`，具体端口与访问方式按用户环境处理。只管理本次启动的测试进程，不停止用户已有服务。

## 验证

```bash
python3 <skill>/scripts/test_viewer.py
```

测试使用临时素材，覆盖不同参数轴、缺失组合、非默认基因／模块数量对应的分页、失败分支、路径转义、图片缺失和有界输出更新；Node 可用时执行生成 HTML 的实际 JS、模拟 DOM 事件，并断言左右图片路径和显示状态。Node 缺失时跳过交互测试并明确报告。

这类 DOM 测试不等于浏览器解码和布局验收。有浏览器时额外打开真实页面，检查 `img.complete && naturalWidth > 0`、控制台、两种展示模式、参数切换、放大、窄屏和本地 HTTP 访问。只取得 HTTP 200 或只通过语法检查不能报告“浏览器功能正常”。
