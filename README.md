# cqh_skills

37 个可单独复制的 skill，按 8 个研究和工具类别组织。每个名称链接到该 skill 的用途、宿主要求和运行说明。

## 安装一个 skill

从仓库根目录选择一个具体的 skill 文件夹，完整复制到客户端的用户级目录。示例为 `scrna-strategy-compare`。要安装到 Claude Code，将 `skills_home` 设为 `"$HOME/.claude/skills"`。

```bash
src="skills/02-scrna-analysis/scrna-strategy-compare"
skills_home="$HOME/.agents/skills"
dest="$skills_home/${src##*/}"
mkdir -p "$skills_home"
if [ -e "$dest" ] || [ -L "$dest" ]; then
    echo "已有同名入口，请先核对其内容和指向：$dest"
else
    cp -R "$src" "$dest"
fi
```

在 Codex 中用 `$scrna-strategy-compare` 调用，在 Claude Code 中用 `/scrna-strategy-compare` 调用。单个目录包含它的脚本、模板、参考资料及静态资源。组合工作流按步骤另行安装搭配的 skill。例如从零整理文献数据时，可依次使用检索、`paper-finder`、`paper-processing` 和 `dataset-curator`，再用 `curated-dataset-viewer` 浏览结果。已有论文或结果时可以直接进入对应步骤。

旧版用户如有指向 `skills/<名称>` 的软链接，可从下面的分类目录重新复制，或将链接改指新的实体目录。从 Scientific Literature 插件迁移时，改用对应 skill 的短名称。仍启用旧插件的客户端可在新入口验证后卸载旧插件，避免同名功能重复。

## 科研项目管理

| Skill | 用途 |
|---|---|
| [program-init](skills/01-project-management/program-init/SKILL.md) | 初始化按分析单元组织的项目，管理探索、发表和归档。 |
| [notion-research-space-init](skills/01-project-management/notion-research-space-init/SKILL.md) | 按现有样板或内置规范搭建 Notion 科研项目和主题知识库，管理课题与任务，分空间积累假说和证据，共享文献与技术方法。 |
| [notion-analysis-publish](skills/01-project-management/notion-analysis-publish/SKILL.md) | 将分析结果、图表和附件发布到 Notion 研究任务，自动匹配项目与课题，更新时保留人工补充和复核意见。 |
| [weekly-research-ppt](skills/01-project-management/weekly-research-ppt/SKILL.md) | 从指定时段的研究记录和产物制作组会周报 PPTX。 |

## scRNA 分析

| Skill | 用途 |
|---|---|
| [human-lung-reference](skills/02-scrna-analysis/human-lung-reference/SKILL.md) | 按成人、儿童、胎肺查询人肺组织参考，映射身份、评分并导出代表表达。含离线查看器与[公开汇总版](skills/02-scrna-analysis/human-lung-reference/references/interface.md)，逐样本查询需本机完整库。[来源与再使用说明](skills/02-scrna-analysis/human-lung-reference/references/NOTICE.md) |
| [mouse-lung-reference](skills/02-scrna-analysis/mouse-lung-reference/SKILL.md) | 独立查询和映射小鼠肺分层参考，含离线目录与精简数据包。可[按服务器绑定完整参考](skills/02-scrna-analysis/mouse-lung-reference/references/interface.md)。搭配多策略比较时把两个技能并列安装。[来源与再使用说明](skills/02-scrna-analysis/mouse-lung-reference/references/NOTICE.md) |
| [scrna-strategy-compare-unified](skills/02-scrna-analysis/scrna-strategy-compare-unified/SKILL.md) | 单独或联合运行 Seurat 与 Scanpy，共用固定 RNA、全量分区初筛和生物学评价，追踪簇与细胞归属变化，按用途推荐并生成离线双策略对比页。 |
| [scrna-strategy-compare](skills/02-scrna-analysis/scrna-strategy-compare/SKILL.md) | 在固定细胞集上比较整合、降维和聚类策略，生成评价表和离线对比页面。支持[成人肺](skills/02-scrna-analysis/scrna-strategy-compare/references/human-lung-panels.md)、小鼠肺面板和小鼠肺分层参考。 |
| [scrna-strategy-compare-python](skills/02-scrna-analysis/scrna-strategy-compare-python/SKILL.md) | 从 H5AD 运行 Scanpy 整合与 Leiden 比较，按样本评价并生成离线双栏页面。 |
| [scrna-integration-delivery](skills/02-scrna-analysis/scrna-integration-delivery/SKILL.md) | 组织 scRNA 整合与注释结果，整理身份面板、组成图和交付文件。 |

## CCS 条形码分析

| Skill | 用途 |
|---|---|
| [ccs-barcode-reads](skills/03-ccs-barcodes/ccs-barcode-reads/SKILL.md) | 从 CCS BAM 按样本和靶标匹配细胞与 UMI，输出读段、元数据、样本参考、有效区及谱系位点。 |
| [ccs-barcode-consensus](skills/03-ccs-barcodes/ccs-barcode-consensus/SKILL.md) | 从同一套 ccs-barcode-reads 产物用 fast、cluster_based 或 previous 生成细胞共识、C/G 谱系编码和证据分层，支持三法配对比较及离线质控。 |
| [ccs-barcode-phylogeny](skills/03-ccs-barcodes/ccs-barcode-phylogeny/SKILL.md) | 按样本从细胞共识和类型注释构建 HMF 单倍型多叉树，支持近零枝折叠、严格多数共识、两法对照和离线图册。 |

旧版 [ccs-barcode-phylogeny](https://github.com/chenqh0618/cqh_skills/tree/archive-ccs-barcode-phylogeny-20261228/skills/03-ccs-barcodes/ccs-barcode-phylogeny) 已于 2026-12-28 归档，保留逐细胞二元 NJ、ML、MP 流程及原配置。

旧版 [ccs-cell-barcode](https://github.com/chenqh0618/cqh_skills/tree/archive-ccs-barcodes-20261224/skills/03-ccs-barcodes/ccs-cell-barcode) 和 [ccs-barcode-qc](https://github.com/chenqh0618/cqh_skills/tree/archive-ccs-barcodes-20261224/skills/03-ccs-barcodes/ccs-barcode-qc) 已于 2026-12-24 归档，供复现历史分析时查阅。

## 论文阅读、证据核查与数据整理

| Skill | 用途 |
|---|---|
| [biomedical-paper-detail-reader](skills/04-paper-reading/biomedical-paper-detail-reader/SKILL.md) | 逐图解读生物医学原始研究，梳理证据链并生成 HTML。 |
| [biomedical-paper-mainline-reader](skills/04-paper-reading/biomedical-paper-mainline-reader/SKILL.md) | 围绕关键科学问题串联论文证据，提炼研究启发。 |
| [biomedical-paper-story-reader-beginner](skills/04-paper-reading/biomedical-paper-story-reader-beginner/SKILL.md) | 为初学者讲解背景、实验读出和关键图，生成离线报告。 |
| [paper-processing](skills/04-paper-reading/paper-processing/SKILL.md) | 从论文和补充材料中提取可定位的文本、图表及坐标。 |
| [citation-checker](skills/04-paper-reading/citation-checker/SKILL.md) | 核对参考文献元数据，并在全文中检查稿件论断的依据。 |
| [citation-check-viewer](skills/04-paper-reading/citation-check-viewer/SKILL.md) | 在浏览器定位引文证据，比较书目信息并保存审阅标记。 |
| [dataset-curator](skills/04-paper-reading/dataset-curator/SKILL.md) | 按用户字段从论文提取结构化记录，为数据保留逐字段出处。 |
| [curated-dataset-viewer](skills/04-paper-reading/curated-dataset-viewer/SKILL.md) | 浏览整理出的数据、回看原文证据，按筛选结果导出 CSV 或 XLSX。 |

## 论文检索与获取

| Skill | 用途 |
|---|---|
| [pubmed-database](skills/05-literature-search/pubmed-database/SKILL.md) | 检索 PubMed，获取书目、摘要并关联 PMC 全文。 |
| [literature-search-europepmc](skills/05-literature-search/literature-search-europepmc/SKILL.md) | 检索 Europe PMC、引文和开放获取全文。 |
| [literature-search-openalex](skills/05-literature-search/literature-search-openalex/SKILL.md) | 按作者、机构、主题及引用关系查询 OpenAlex。 |
| [literature-search-arxiv](skills/05-literature-search/literature-search-arxiv/SKILL.md) | 检索 arXiv 预印本，获取元数据、全文或源码。 |
| [literature-search-biorxiv](skills/05-literature-search/literature-search-biorxiv/SKILL.md) | 按日期、学科或 DOI 查找 bioRxiv 和 medRxiv 预印本。 |
| [paper-finder](skills/05-literature-search/paper-finder/SKILL.md) | 根据论文标识符获取可访问的全文、图件和补充材料。 |
| [ablesci-fulltext](skills/05-literature-search/ablesci-fulltext/SKILL.md) | 按 DOI 通过科研通求助并核验论文全文或补充材料。 |

## 外部数据库查询

| Skill | 用途 |
|---|---|
| [clinical-trials-database](skills/06-external-databases/clinical-trials-database/SKILL.md) | 查询 ClinicalTrials.gov 的试验登记、入排标准与研究状态。 |
| [openfda-database](skills/06-external-databases/openfda-database/SKILL.md) | 查询 openFDA 的不良事件、召回、标签等监管数据。 |

## 术语与本体映射

| Skill | 用途 |
|---|---|
| [map-ncbi-taxonomy](skills/07-ontology-mapping/map-ncbi-taxonomy/SKILL.md) | 把自由文本中的物种名称映射为标准分类名称和 Taxonomy ID。 |
| [map-uberon](skills/07-ontology-mapping/map-uberon/SKILL.md) | 将解剖部位等自由文本映射至 Uberon 本体术语。 |
| [lung-metabolic-gene-sets](skills/07-ontology-mapping/lung-metabolic-gene-sets/SKILL.md) | 按肺细胞类型、代谢通路或人鼠基因查询代谢模块，追溯成员角色和文献证据。 |

## 辅助工具

| Skill | 用途 |
|---|---|
| [claude-statusline](skills/08-utilities/claude-statusline/SKILL.md) | 配置 Claude Code 终端状态栏的显示字段、主题和颜色。 |
| [cubox](skills/08-utilities/cubox/SKILL.md) | Cubox 官方 Skill，检索和阅读收藏、导出划线笔记、保存网页及整理标签。需安装 `cubox-cli`。 |
| [gdrive-upload](skills/08-utilities/gdrive-upload/SKILL.md) | 仅点名时使用。通过 rclone 将本地文件分块上传到 Google Drive，检查同名文件并核对校验值。 |
| [workflow-skill-creator](skills/08-utilities/workflow-skill-creator/SKILL.md) | 将已经完成的工作流提炼成可复用的 skill。 |

旧版 [create-calendar-dida](https://github.com/chenqh0618/cqh_skills/tree/archive-create-calendar-dida-20261224/skills/08-utilities/create-calendar-dida) 已于 2026-12-24 归档。

### Cubox 官方版本同步

[同步工作流](https://github.com/chenqh0618/cqh_skills/actions/workflows/sync-cubox.yml) 每天北京时间 06:17 检查 [Cubox 官方正式版](https://github.com/OLCUBO/cubox-cli/releases/latest)，也可在 Actions 页面选择 **Run workflow** 手动检查。通过校验后，工作流只将 Cubox 目录的变化提交到 `main`。当前版本、上游提交及许可见 [SOURCE.md](skills/08-utilities/cubox/SOURCE.md)。

复制安装的 Skill 和本机 CLI 需要另行更新。按 [Cubox 指南](https://help.cubox.pro/ai/agents) 配置登录，凭据只保存在本机。若工作流因上游文件结构、许可证或版本异常而停止，请先核对上游差异，再调整同步规则。

## 文献运行环境与来源

文献服务脚本通过 uv 读取内联 Python 依赖。引用抽取及全文论断核查使用已登录的 Codex CLI，`paper-finder` 在解析部分出版商页面时也调用 `codex exec`。凭据按数据源在本机配置。科研通和 Claude 状态栏等入口有各自的账户、工具或宿主要求，见对应说明。

两个查看器均支持从结果文件启动本地浏览器页面，也支持单独注册 stdio MCP。打开、注册和刷新方式见[引用核查查看器](skills/04-paper-reading/citation-check-viewer/SKILL.md)和[文献数据查看器](skills/04-paper-reading/curated-dataset-viewer/SKILL.md)。已有审阅标记使用原任务目录识别。迁移旧插件时，可以将 `PLUGIN_DATA` 指向存有原 `reviews.sqlite3` 的目录。默认状态目录为 `$XDG_STATE_HOME/scientific-literature` 或 `~/.local/state/scientific-literature`。

来自 Scientific Literature 的 16 个 skill 分别随附 `LICENSE` 和 `SOURCE.md`。后者记录上游项目、Codex 移植版本和适用的数据服务说明。

## 维护检查

修改两个查看器共享的服务或网页时，同步各自的 `viewer/`。修改文献模型调用模块时，同步 `citation-checker` 和 `paper-finder` 的 `scripts/codex_model.py`。在仓库根目录运行目录一致性检查和离线文献回归测试。

```bash
python3 -B -m unittest discover -s tests -p test_catalog.py
python3 -B -m unittest discover -s tests -p test_sync_cubox.py
uv run --script tests/test_literature.py
```
