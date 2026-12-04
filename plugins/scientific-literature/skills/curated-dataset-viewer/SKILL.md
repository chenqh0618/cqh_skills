---
name: curated-dataset-viewer
description: >-
  Displays curated scientific datasets as an interactive table with source
  evidence quotes, pipeline progress, and source paper links. Supports
  filtering, sorting, and CSV or Excel (.xlsx) export. Use when showing curation
  results or tracking a running curation pipeline.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
---

# 文献数据查看器

使用插件的 `dataset_viewer`。以一个任务目录存放输入清单、结果表和相关论文。整理开始时调用 `open_run`，传入任务目录的绝对路径，以及其中的相对文件名。可以先登记尚待生成的结果表。

```json
{"artifactDir":"/absolute/path/to/curation","inputsFile":"paper_ids.txt","dataFile":"curated_dataset.json","status":"running","stage":"search"}
```

将返回的 `viewerUrl` 交给用户，并保存 `runId`。检索、获取全文、抽取和校验推进时使用 `update_run` 更新阶段。已登记文件写入后浏览器自动更新记录数和数据表。结束时调用 `update_run(runId=…, status="ready", stage="validate")`。通过 `get_progress` 查询进度，通过 `get_state` 查询当前配置与筛选条件。

结果可以是记录列表或带 `answer` 列表的对象。保留原始 `provenance`，包括每列的来源、页码、引用文字及证据坐标。浏览器可搜索、按列排序、回看来源以及导出筛选后的 CSV 或 XLSX。使用 `set_view` 可设置列筛选、隐藏列和分页。用户要求关闭本次任务时使用 `clear_run`。多个任务分别使用各自的 `runId`。

文件参数、数据格式与进度字段见 [run_fields.md](references/run_fields.md)。
