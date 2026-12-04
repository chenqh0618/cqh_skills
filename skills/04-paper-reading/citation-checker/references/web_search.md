# Web search fallback

For each reference on the checker’s `Needs web search` line, use the host’s web search and page-opening tools. Start with the title, first author, year and DOI. For software or a dataset, open the project or dataset landing page. Confirm identity against the original citation before recording a match.

Read the primary publisher, repository or official project page. Check author names, year and venue against the visible record. Use the separately installed `paper-finder` skill when an eligible open full text is needed. A search snippet or abstract alone cannot establish a full-text claim.

Update the corresponding entry in `verification.json` using the [verification schema](verification.schema.json). Preserve the extracted values, note discrepancies, record the actual source URLs, and set `matched_source` to `web_search` for a verified web match. Leave unresolved items distinguishable. Validate the file with the skill's `scripts/validate_output.py`.

<!-- Adapted for the cqh_skills Codex port of Scientific Literature 1.1.0. -->
