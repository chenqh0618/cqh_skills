---
name: citation-check-viewer
description: Open citation audit results in a live local browser, inspect metadata discrepancies, review claim evidence in PDFs and record review marks. Use after citation-checker or when asked to inspect an existing audit.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
compatibility: "Codex、Claude Code 或终端。使用 uv 和浏览器，读取已有的引用核查结果。MCP 可选。"
---

# 引用核查查看器

浏览引用与书目差异，定位原文证据，保存条目的审阅标记。输入为 `citation-checker` 的 `extraction.json` 及同目录原文。没有安装核查 skill 时也可打开既有结果。

## 从结果文件启动

把 `viewer_dir` 设为本 skill 的实际目录。机器上需要 uv 和浏览器。

```bash
viewer_dir="/absolute/path/to/citation-check-viewer"
uv run --script "$viewer_dir/viewer/server.py" citations --open "/absolute/path/to/extraction.json"
```

在浏览器打开终端输出的本机 URL，保留前台进程以继续查看，按 Ctrl+C 退出。简单启动会一并读取同目录的 `verification.json`、`fact_check.json` 以及唯一的 `manuscript.*`。参考文献 PDF 默认使用 `ref-N.pdf`。

如果已有完整的打开参数，可将其保存为 JSON 文件，并把 `--open 结果文件` 换成 `--open-config 参数文件`。其中 `artifactDir` 是任务的绝对目录，证据路径可相对此目录填写。其他 PDF 文件名可在 `referencesPaths` 中按参考文献 ID 指定。

## 在客户端通过 MCP 操作

按所用客户端选择一条注册命令。注册后的服务与独立网页使用同一种结果格式。

```bash
# Codex
codex mcp add citations_viewer_mcp -- uv run --script "$viewer_dir/viewer/server.py" citations
# Claude Code
claude mcp add --scope user --transport stdio citations_viewer_mcp -- uv run --script "$viewer_dir/viewer/server.py" citations
```

通过 `load_audit` 提交下列参数并保存返回的 `runId` 和 `viewerUrl`。补入原文并重新核查后，用同一 `runId` 刷新。用 `get_state` 查看审阅标记。标记按任务目录和具体核查内容保存。

```json
{"artifactDir":"/absolute/path/to/audit","extractionPath":"extraction.json","verificationPath":"verification.json","factCheckPath":"fact_check.json","manuscriptPath":"manuscript.md"}
```
