---
name: citation-check-viewer
description: Open citation audit results in a live local browser, inspect metadata discrepancies, review claim evidence in PDFs and record review marks. Use after citation-checker or when asked to inspect an existing audit.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
---

# 引用核查查看器

使用插件的 `citations_viewer_mcp`。确认工作目录中已有 `extraction.json`，再调用 `load_audit`，传入本次任务的绝对目录 `artifactDir` 以及相对文件名 `extractionPath`。按实际产物附上 `verificationPath`、`factCheckPath`、`manuscriptPath`。引用全文默认读取同目录的 `ref-N.pdf`，其他文件用 `referencesPaths` 将参考文献 ID 映射到目录内的文件。

```json
{"artifactDir":"/absolute/path/to/audit","extractionPath":"extraction.json","verificationPath":"verification.json","factCheckPath":"fact_check.json","manuscriptPath":"manuscript.md"}
```

返回值中的 `viewerUrl` 是浏览器链接。将其和本次核查的文献数、需要注意的差异一并交给用户。保留 `runId`，用它再次调用 `load_audit` 可刷新原链接。查询已选标签页和已审阅条目时调用 `get_state(runId=…)`。同一目录、同一份核查中，内容变化的条目需要重新审阅。

浏览器可查看书目信息、元数据差异、论断与原文证据。点击“定位证据”可在 PDF 或文本中定位引文。补入缺失的全文后，按 citation-checker 的全文核查步骤重新生成结果，再刷新本次任务。MCP 不可用时提供已生成的结果文件链接。
