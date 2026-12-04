# Scientific Literature for Codex

在 Codex 中检索论文、获取开放全文、核查引用，或从多篇文献整理带出处的数据表。插件包含 19 个 skills。引用核查和数据整理各有一个实时浏览器查看器。

## 安装

```bash
codex plugin marketplace add chenqh0618/cqh_skills --ref main
codex plugin add scientific-literature@cqh-skills
```

在新开的 Codex 会话中调用。已用 Codex CLI 0.174.0 验证。请让 `codex` 和 `uv` 在启动 Codex 的环境中可执行。Python 脚本和查看器通过 uv 获取各自的依赖，完整工作流推荐 Python 3.12。首次获取依赖、查询数据库和下载全文都需要联网。

```text
$scientific-literature:pubmed-database 检索近五年讨论肺康复的系统综述，列出 PMID 和原文链接。
$scientific-literature:citation-checker 核查 manuscript.md 的参考文献与论断，把结果保存在 audit/ 并打开查看器。
$scientific-literature:dataset-curator 从这几篇论文提取样本量、测量方法及原文证据，保存到 curation/。
```

各 skill 的实体目录位于插件的 [skills/](skills/) 下。仓库顶层的同名入口通过相对链接指向这些目录。涉及多个 skills、模型或查看器的流程请整包安装。

## Skills

| Skill | 用途 |
| --- | --- |
| [pubmed-database](skills/pubmed-database/SKILL.md) | 检索 PubMed、获取书目和摘要，关联 PMC 全文。 |
| [literature-search-europepmc](skills/literature-search-europepmc/SKILL.md) | 查询 Europe PMC、引文和开放全文。 |
| [literature-search-openalex](skills/literature-search-openalex/SKILL.md) | 按作者、机构、主题或引用关系查询 OpenAlex。 |
| [literature-search-arxiv](skills/literature-search-arxiv/SKILL.md) | 检索 arXiv，获取论文 PDF 或源码。 |
| [literature-search-biorxiv](skills/literature-search-biorxiv/SKILL.md) | 按日期或 DOI 获取 bioRxiv、medRxiv 预印本。 |
| [clinical-trials-database](skills/clinical-trials-database/SKILL.md) | 查询 ClinicalTrials.gov 的研究登记及试验字段。 |
| [openfda-database](skills/openfda-database/SKILL.md) | 查询 openFDA 数据集并统计或下载结果。 |
| [paper-finder](skills/paper-finder/SKILL.md) | 按文献标识符批量获取可访问的全文、图件和补充材料。 |
| [paper-processing](skills/paper-processing/SKILL.md) | 解析论文和附件，保留文本、图表及定位信息。 |
| [citation-checker](skills/citation-checker/SKILL.md) | 从稿件抽取引用、核对书目信息，并通过全文检查论断。 |
| [citation-check-viewer](skills/citation-check-viewer/SKILL.md) | 在浏览器检查书目差异、定位原文引句并标记已审阅。 |
| [dataset-curator](skills/dataset-curator/SKILL.md) | 按指定字段提取记录，核实原始文件和逐字段出处。 |
| [curated-dataset-viewer](skills/curated-dataset-viewer/SKILL.md) | 查看整理进度、筛选和排序数据、回看来源并导出 CSV/XLSX。 |
| [map-ncbi-taxonomy](skills/map-ncbi-taxonomy/SKILL.md) | 将物种名称映射到 NCBI Taxonomy 术语与编号。 |
| [map-uberon](skills/map-uberon/SKILL.md) | 将解剖部位映射到 Uberon 术语。 |
| [predictingthepast](skills/predictingthepast/SKILL.md) | 用 Aeneas/Ithaca 处理拉丁语或古希腊语铭文，按需下载模型权重。 |
| [workflow-skill-creator](skills/workflow-skill-creator/SKILL.md) | 将可重复的科研工作流整理为可安装的 skill。 |
| [credentials](skills/credentials/SKILL.md) | 配置文献服务使用的可选凭据。 |
| [uv](skills/uv/SKILL.md) | 检查 uv 并运行含内联依赖的 Python 脚本。 |

## 模型与数据库

引用抽取、元数据差异复核、全文论断核查以及出版商网页的下载链接识别通过 `codex exec` 使用现有 ChatGPT 登录。可用 `codex login status` 检查。脚本在独立临时目录中以只读方式运行这些模型步骤，将所需的稿件、引文或候选链接发送到 Codex。默认读取本机配置中的模型及推理强度。用 `CITATION_CHECKER_MODEL`、核查脚本的逐步模型参数或 `PAPER_FINDER_MODEL` 可指定其他可用的 Codex 模型。

| 可选配置 | 用途 |
| --- | --- |
| `NCBI_API_KEY` | 提高 NCBI 请求额度。 |
| `OPENALEX_API_KEY` | 使用个人 OpenAlex 配额，访问要求密钥的内容下载接口。 |
| `FDA_API_KEY` | 提高 openFDA 请求额度。 |
| `USER_EMAIL` | 为 NCBI/OpenAlex 标识请求者，并启用 Unpaywall 查询。 |
| `CROSSREF_EMAIL`、`CROSSREF_API_KEY` | 配置 Crossref 请求联系邮箱或已有的 Plus 订阅。 |

在进程环境或调用脚本支持的用户 `~/.env` 中配置数据库凭据。其他数据库按各自的访问和限流规则工作。本体文件缓存在 `$XDG_CACHE_HOME/scientific-literature/ontologies`，默认位于 `~/.cache` 下。

## 实时查看器

Codex 随插件启动两个 stdio MCP 服务。引用核查通过 `citations_viewer_mcp.load_audit` 打开结果，数据整理通过 `dataset_viewer.open_run` 打开结果。两者都接收本次任务的绝对目录 `artifactDir`，返回 `runId` 和本机浏览器链接 `viewerUrl`。更新时携带原 `runId`，已打开的页面会刷新。

工作目录内保留稿件、数据表和相关来源文件。查看器仅在运行 Codex 的机器上监听回环地址，链接在对应 MCP 进程运行期间有效。SSH 场景可转发返回链接中的端口。结束会话后可从相同产物重新打开。引用审阅标记保存在插件数据目录中，并按文件和具体核查结果区分。输入格式和工具参数见 [引用查看器](skills/citation-check-viewer/SKILL.md) 和 [数据查看器](skills/curated-dataset-viewer/SKILL.md)。

## 来源与许可

本版 `1.1.0-codex.1` 基于 Google Antigravity Scientific Literature `1.1.0` 的本地发行包。沿用上游脚本、参考资料、数据格式与版权声明。Codex 适配包括插件清单、模型调用、路径与账户说明，以及两个本地查看器的实现。上游项目、插件内的 Apache-2.0 许可证及数据源使用条款见 [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills)、[LICENSE](LICENSE) 和 [SKILL_LICENSES.md](SKILL_LICENSES.md)。
