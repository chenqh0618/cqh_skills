# Viewer files and progress

Pass an absolute task directory as `artifactDir`. MCP input paths are relative to that directory. Verified provenance may also contain absolute paths located inside it. `dataFile` names the primary result, `dataFiles` lists additional tables, `inputsFile` is an optional paper list and `schemaFile` is an optional JSON schema. Supply at least one input or data file. On update, null removes an optional field. Use the returned `runId` for subsequent calls.

### Shape A: `{status, answer}` Object (Current Curator Output)

```json
{
  "status": "completed",
  "answer": [
    {
      "Assay": "RT-qPCR",
      "Host": {"Species": "Gallus gallus"},
      "provenance": {
        "source_type": "pdf_text",
        "type": "text",
        "paper_id": "PMC8092828",
        "file_path": "data/downloads/PMC8092828/main.pdf",
        "page_number": 2,
        "target_text": "Five chickens tested positive by RT-qPCR.",
        "box": {"x": 0.12, "y": 0.34, "width": 0.76, "height": 0.03},
        "rects": [{"x": 0.12, "y": 0.34, "width": 0.76, "height": 0.03}]
      }
    }
  ]
}
```

When no source papers match, the pipeline writes:

```json
{
  "status": "INSUFFICIENT_SOURCE_DOCUMENTS",
  "answer": []
}
```

### Shape B: Bare JSON List

```json
[
  {
    "Assay": "RT-qPCR",
    "Host": {"Species": "Gallus gallus"}
  }
]
```

--------------------------------------------------------------------------------

## 3. Inputs File (`inputsFile`)

Plain text (`paper_ids.txt`), one paper ID per line (`#` comments and blank
lines ignored):

```text
# Influenza batch
PMC8092828
10091591
10.1038/s41586-020-2012-7
```

A JSON list is not parsed; each line counts as one ID. IDs that name the same
paper (`PMC123` and `pmc123`, or `10.1038/abc` and `10_1038_abc`) count once.
The server ignores a list larger than 10 MB.

--------------------------------------------------------------------------------

## Progress

`get_progress` returns `live` with status, stage, message, paper count, row count and start time. Set status to `running`, `ready` or `error`. The stages are `search`, `retrieve`, `extract` and `validate`. Counts come from the current paper list and result files. Use `update_run` for stage transitions.

`set_view` accepts search text, sorting objects with `id` and `desc`, column filters with `id` and `value`, column order, hidden column names and page sizes 50, 100, 250 or "all". Export uses the visible columns and all matching rows.

<!-- Adapted for the cqh_skills Codex port of Scientific Literature 1.1.0. -->
