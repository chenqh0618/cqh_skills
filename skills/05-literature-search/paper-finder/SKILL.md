---
name: paper-finder
description: >
  Use when downloading academic papers / literature (as pdfs, xmls, tex,
  txt, figures, or supplements). Do NOT use for paper search or querying paper
  metadata without downloading.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
compatibility: "Codex 或 Claude Code。uv 和网络。需要模型解析出版商网页时使用已登录的 Codex CLI。"
---

# Paper finder skill

Resolve script and reference paths relative to this installed SKILL.md. Run the scripts from the task's working directory, using absolute script and output paths in shell examples.

## Prerequisites

1.  **`uv`**: Check that `uv --version` succeeds before running the downloader.
2.  **Database access**: A free `OPENALEX_API_KEY` enables OpenAlex content downloads;
    other open-access routes may work without it. `USER_EMAIL` enables Unpaywall and identifies
    polite requests to OpenAlex and NCBI. Set optional values in the local environment or a private `~/.env` file. Check presence without displaying their contents.
3.  **Publisher links**: When a landing page needs model interpretation, the downloader uses
    the local `codex exec` login. Set `PAPER_FINDER_MODEL` to override the user's default model.
4.  Respect the terms and rate limits of each service and each retrieved work's license.

## Workflow

1.  Call the get_papers script. Example:

```bash
uv run scripts/get_papers.py --input_json \
'[{"doi": "10.1038/s41586-024-07487-w", "name_by": "doi", "content_needed": ["fulltext_pdf"]}]' \
--download_dir </path/to/download_dir>
```

-   The input is a JSON list representing target papers (or path to an
    equivalent JSON file).
-   The script is designed to work efficiently for bulk runs. If you need
    multiple papers, run once providing them all as a list.
-   Each target should have one or more id fields populated. Valid ids: `pmcid`,
    `doi`, `pmid`, `arxiv`, `openalex`, `title`. Set all ids you've been
    provided. Do not set ids from your own knowledge.
-   Each target should have a `name_by` field, indicating which id to use to
    name the output directory. The corresponding id must be populated.
-   Each target should have a `content_needed` field, containing a list of
    content types to download. Valid values: `fulltext_any`, `fulltext_pdf`,
    `fulltext_xml`, `fulltext_txt`, `fulltext_tex`, `figures`, `abstract`,
    `supplements`. Specify the minimal set that fulfills your needs. The script
    will keep exploring until *all* needed content is found (or all avenues have
    been exhausted). Typical settings:
    -   The paper will be read by a human: `["fulltext_any", "fulltext_pdf"]`
        (gets a PDF if possible, secures the full text in any other format as a
        fallback)
    -   A high level overview is sufficient: `["abstract"]` (may still download
        the full text if that's the easiest way to get the abstract)
    -   Paper will be read by an LLM, and we care about the methods /
        conclusions more than the raw data: `["fulltext_any"]`
    -   We need data likely to be in figures: `["fulltext_any", "figures"]`:
        (this request may be fulfilled e.g. by downloading a PDF; the figures
        aren't guaranteed to appear as separate files)
    -   Information in supplementary materials is required: `["fulltext_any",
        "supplements"]` (Note: supplements are especially hard to get
        programmatically and this may fail)
-   Each paper's output will appear in its own directory under `download_dir`.
-   For large bulk downloads, run the script in the background and report its
    progress to the user periodically; for small downloads (1-5 papers), running
    in the foreground is preferred.

2.  Check the summary in `download_dir/logs.json` for what was/wasn't
    downloaded. Each downloaded paper directory also gets its own `logs.json`
    with just that paper's entry.
3.  It contains a JSON list, with one entry per target paper.
4.  The `found` field contains a summary keyed on the type of content.
    Successful download example:

    `{"fulltext_any": {"source": "pmc_s3", "license": "CC BY", "filenames":
    ["main.pdf"]}}` Unsuccessful download example:
    `{"fulltext_pdf": {"source": null, "license": "unknown", "filenames": []}}`
    `filenames` gives the names of the relevant files in the paper's output
    directory. Full-text downloads (such as `main.pdf`, `main.xml`, `main.txt`,
    or `src/`) automatically satisfy `abstract` (and `main.pdf` / `src/` satisfy
    `figures`, while `src/` satisfies `supplements`), so separate files like
    `abstract.txt` are not written when full text is fetched first.

5.  The `logs` field contains details of each download method tried and the
    results.

6.  If the script fails to fetch some content, you may try other methods on your
    own.

    -   Do not spend more than 5 minutes in total without asking the user
        whether they want you to continue. Give them a summary of what's missing
        and what else you could try.
    -   Look at the script logs and don't retry methods that have already failed
        unless you strongly believe you can work around the error.
    -   Do not use shadow libraries (e.g. libgen, sci-hub)
    -   Do not attempt to scrape PDFs not in the open access subset from PubMed
        Central.

7.  Provide the user with a brief summary of what was and wasn't successfully
    downloaded.

8.  If the user has a clearly preferred format / storage location for papers,
    ask whether they want to move the downloaded files there. Ensure when you do
    so that you adhere to the user's existing naming scheme and directory
    structure.
