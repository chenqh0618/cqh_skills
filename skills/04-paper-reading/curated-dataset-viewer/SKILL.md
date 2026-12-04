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
compatibility: "Codex、Claude Code 或终端。使用 uv 和浏览器，读取整理结果及来源文件。MCP 可选。"
---

# 文献数据查看器

浏览已有数据表，筛选、排序、回看每列的原文证据，并导出 CSV 或 XLSX。输入为记录列表或含 `answer` 记录列表的 JSON。保留结果中的 `provenance`、原文和补充材料，以便回看引用。

## 从结果文件启动

把 `viewer_dir` 设为本 skill 的实际目录。机器上需要 uv 和浏览器。

```bash
viewer_dir="/absolute/path/to/curated-dataset-viewer"
uv run --script "$viewer_dir/viewer/server.py" dataset --open "/absolute/path/to/curated_dataset.json"
```

在浏览器打开终端输出的本机 URL，保留前台进程以继续查看，按 Ctrl+C 退出。简单启动以结果文件所在目录为证据根目录。如果数据表与论文位于不同子目录，可用下方的配置方式指定它们的共同根目录。

如果已有完整的打开参数，可将其保存为 JSON 文件，并把 `--open 结果文件` 换成 `--open-config 参数文件`。其中 `artifactDir` 是任务的绝对目录，证据路径可相对此目录填写。输入和输出字段见 [run_fields.md](references/run_fields.md)。

## 在客户端通过 MCP 操作

按所用客户端选择一条注册命令。注册后的服务与独立网页使用同一种结果格式。

```bash
# Codex
codex mcp add dataset_viewer -- uv run --script "$viewer_dir/viewer/server.py" dataset
# Claude Code
claude mcp add --scope user --transport stdio dataset_viewer -- uv run --script "$viewer_dir/viewer/server.py" dataset
```

通过 `open_run` 提交下列参数并保存 `runId` 和 `viewerUrl`。整理进行中可先登记预期输出，通过 `update_run` 更新阶段、文件和状态。使用 `get_progress` 查看进度，`set_view` 调整筛选、排序和分页，`get_state` 读取当前配置，`clear_run` 关闭任务。

```json
{"artifactDir":"/absolute/path/to/curation","dataFile":"curated_dataset.json","inputsFile":"paper_ids.txt","status":"running","stage":"search"}
```
