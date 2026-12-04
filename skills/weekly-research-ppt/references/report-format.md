# 从证据清单到可编辑的 PPTX

`python -B scripts/build_report.py 内容稿.json [--output 成品.pptx或目录]`。默认在当前目录发布文件。脚本接受 UTF-8 JSON。本机需要 Python、python-pptx、Pillow、fontconfig 和中文字体，渲染检查使用 LibreOffice 与 Poppler。模板位于 skill 内，生成周报时可从任意目录调用。手动调整后续报告样式时，在 PowerPoint 的幻灯片母版中编辑带“周报｜”前缀的版式，保留命名占位符 `w.*`。示范页用于预览。

## 内容稿

下面用技能模板自身的可核查信息示范内容结构。实际汇报应替换成当期材料，`period` 直接使用收集脚本的首条记录。各项 `sources` 写成可定位的说明，使用实际路径加行号、表名、图号或会话时间。需要逐页补充口头讲解时填 `notes`。有较长章名时，用 `short_title` 提供简短页眉。没有掌握汇报人的署名时可以省略 `presenter`。

```json
{
  "period": {"start":"2026-11-30","end":"2026-12-06","as_of":"2026-12-04T15:00:00+08:00","timezone":"Asia/Shanghai"},
  "chapters": [{
    "title":"原模板的图文版式",
    "summary":"核查单图及双图母版的图片占位符。",
    "work":[{"label":"核查两种版式的图框","status":"已核对","sources":["原始《模板.pptx》 / GMU｜单图大版式、GMU｜双图对照"]}],
    "background":{"question":"不同展示任务可使用多少图框？","context":"组会常需展示一幅主图或并排比较两个条件。","gap":"先核对源文件中的实际版式。","takeaway":"本章只讨论源文件中的图框配置。","sources":["原始《模板.pptx》 / 幻灯片母版"]},
    "methods":[{"layout":"flow","title":"按占位符类型盘点图框","lead":"检查同一母版中的两个布局。","steps":[{"label":"选择版式","text":"定位单图与双图布局。"},{"label":"核对类型","text":"逐一确认图片占位符。"}],"takeaway":"按图片占位符的类型计数。","sources":["原始《模板.pptx》 / slideLayout5.xml、slideLayout6.xml"]}],
    "results":[{"layout":"matrix","title":"单图与双图版式分别提供一和两个图框","lead":"同一画幅下比较图框数量。","columns":["版式","图片占位符数量"],"rows":[["单图大版式","1"],["双图对照","2"]],"takeaway":"版式选择决定可并排容纳的图片数量。","sources":["原始《模板.pptx》 / GMU｜单图大版式、GMU｜双图对照"]}],
    "conclusions":[{"title":"按比较任务选择图框数量","lead":"本期核查针对母版结构。","finding":"两种版式支持不同的比较任务。","basis":"两个母版的图片占位符数量已核对。","limit":"实际投影可读性取决于图内标签密度。","sources":["原始《模板.pptx》 / 幻灯片母版"]}],
    "actions":[{"task":"置入实际图","done":"轴标和图例可辨"}]
  }],
  "coverage":[{"scope":"原模板","detail":"核对本章引用的两个母版。","sources":["原始《模板.pptx》"]}]
}
```

- `work` 是每章的完整工作索引，生成器按实际行序写入附录和备注，可用长表自动续页。除了结果，方法、背景与结论也各自提供 `sources`。用 `coverage` 写明实际读过哪些项目、会话和记录，说明归档、缺失和权限对结论的影响。空周期以 `"chapters":[]` 表示，`coverage` 仍须给出。
- `methods` 和 `results` 各由一页或多页内容组成。每页都有 `layout`、`title`、`lead`、`takeaway` 和 `sources`。按一页能读清的内容分配版式。

| layout | 专有字段 | 适合的证据 |
| --- | --- | --- |
| `flow` | `steps` 含 2 至 4 个 `{"label":"…","text":"…"}` | 研究方法、实际工作流或核查步骤 |
| `figure` | `images` 含一项 `{"path":"…","caption":"…"}` | 一幅细节较多的结果图 |
| `pair` | `images` 含两个图与各自的图注 | 相同量纲或明确对照的两幅图 |
| `split` | 一个图与图注，另加 `reading` | 主图与旁侧解读 |
| `matrix` | `columns` 含 2 至 4 个列名，`rows` 为相同列数的文字数组 | 调研来源、证据、局限，或工作流运行与验证状态 |

图片路径可为绝对路径，或相对于内容稿的路径。图片项可附 `source`，将图号和图注映射到原始图表或结果文件。使用临时导出图时应填上持久的原始位置。引用可打开的 PNG、JPEG 等图片。原图是 PDF 时，可用 `pdftoppm -f 页码 -l 页码 -singlefile -r 180 -png 源文件.pdf 临时前缀` 导出，并将原 PDF 路径与页码写入 `sources`。保持原图比例，比较图使用一致的单位与颜色。数字与判断应能回到记录或数据表。

简短的单一行动出现在末张结论页。多项或较长行动自动生成独立行动页。行动写作建议和核验条件，已有记录明确的责任人或日期才写入。若内容超过版式空间，生成器报出相关字段，拆分方法、结果、结论或缩短文字后重跑。

## 放映检查

从生成命令的输出取得实际成品路径并赋给 `weekly_pptx`。用专用临时目录渲染，逐页查看 PNG。需要时可用 `pdftotext -layout` 比较渲染文字与内容稿。

```bash
weekly_preview=$(mktemp -d)
libreoffice "-env:UserInstallation=file://$weekly_preview/lo-profile" --headless --convert-to pdf --outdir "$weekly_preview" "$weekly_pptx"
weekly_stem=$(basename "$weekly_pptx" .pptx)
pdftoppm -r 110 -png "$weekly_preview/$weekly_stem.pdf" "$weekly_preview/slide"
```

