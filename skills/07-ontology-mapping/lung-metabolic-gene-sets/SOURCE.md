# 数据版本与来源

本 skill 封装用户整理的《肺组织代谢基因集体系》v1.0，原包名为 `lung_metabolic_gene_sets_v1.zip`，整理日期为 2026-12-05。`references/v1.0/` 保存原包顶层的 19 份成品。构建代码、人工整理底稿和修订前审计位于原包的 `provenance/` 中。原说明和质量报告中的“本次”指产生该快照的整理工作。[原始说明](references/v1.0/README_zh.md) · [构建统计](references/v1.0/build_statistics.json) · [检索策略](references/v1.0/search_strategy.tsv)

原包 SHA256 为 `a5cd333cc8a33ebd4ee63b7739696533a9b1134f5906f411866d30b6ea6179e6`。公开的 19 份文件保留原始字节。可从 skill 根目录运行 `sha256sum -c references/v1.0.sha256` 与原包记录的摘要比对。[逐文件校验和](references/v1.0.sha256)

## 随附数据的归属

- **MSigDB**。Hallmark 对照表收录 Human MSigDB 2026.2.Hs 的 15 个 Hallmark 集合，并附本版计算的交集。主表也使用该版 Reactome 集合索引。MSigDB 的权利人为 Broad Institute、Massachusetts Institute of Technology 和 Regents of the University of California。使用这些资源时保留原集合名称、来源及适用的许可和署名。[Human MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp) · [MSigDB 许可与署名条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Human-GEM**。反应上下文表取自 SysBioChalmers 的 Human-GEM 2.1.1，按整理基因选择 3,982 条模型反应，包含 GPR、标识符和边界。筛选、符号对应及与肺模块的关联属于本次整理。模型上游采用 CC BY 4.0，Human2 的引用为 Luo 等，2026。[模型版本](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.1) · [模型论文](https://doi.org/10.1073/pnas.2516511123) · [模型许可](https://github.com/SysBioChalmers/Human-GEM/blob/v2.1.1/LICENSE.md)
- **其他来源**。KEGG（Kanehisa Laboratories）提供父通路锚点，Reactome 提供过程参考，MetaCyc/BioCyc 提供部分生化交叉参考。人基因命名来自 HGNC，人鼠同源主要来自 HCOP。数据库快照清单逐项记录访问地址、成功或失败状态及已下载文件的摘要。438 条来源记录同时包括论文、正式更正和数据库条目。[快照清单](references/v1.0/database_snapshot_manifest.tsv) · [逐条来源与核查范围](references/v1.0/literature_and_database_sources.tsv) · [KEGG 使用条款](https://www.kegg.jp/kegg/legal.html)

## 直接读取

TSV 使用 UTF-8 BOM，以制表符分列。主表中的基因、模块关联和来源 ID 通常以英文分号分隔。成员表中的 `previous_symbols` 与 `alias_symbols` 使用竖线分隔。空字段的解释应以字段字典和对应审计表为准。[主表字段字典](references/v1.0/field_dictionary.tsv) · [符号与别名](references/v1.0/gene_membership_and_symbol_audit.tsv)
