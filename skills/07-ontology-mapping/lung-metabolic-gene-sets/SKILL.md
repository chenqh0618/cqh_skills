---
name: lung-metabolic-gene-sets
description: 离线查询肺组织代谢相关通路和基因。用于按肺细胞类型或生化过程选取模块、从人或鼠基因反查通路、核对同源映射与文献证据，或为转录组分析选择对应的候选 GMT。
metadata:
  publisher: chenqh0618
  data-version: "1.0"
---

# 肺组织代谢通路与基因参考

v1.0 收录 20 个通路大类、342 条人工整理的模块记录，覆盖 836 个人核心基因和 859 个小鼠候选映射符号。以 `module_id` 连接过程、细胞情境、基因角色与证据。模块编号属于本参考库，KEGG、Reactome 等数据库的官方编号另列在主表中。[模块主表](references/v1.0/lung_metabolic_modules.tsv) · [字段定义](references/v1.0/field_dictionary.tsv) · [版本与来源](SOURCE.md)

## 从问题找到模块

Python 3 标准库即可运行。下面的命令以本 skill 目录为工作目录，也可从任意目录用脚本绝对路径运行。输出为 UTF-8 JSON。

~~~bash
python3 scripts/lookup.py cell AT2
python3 scripts/lookup.py module 表活 --celltype AT2
python3 scripts/lookup.py module EPI_004
python3 scripts/lookup.py gene Lpcat1 --species mouse --celltype AT2
~~~

- **从通路出发**。`module` 在分类、过程名和生化定义中匹配关键词。拿到编号后再查一次，可读取完整定义、区室、各角色成员、相关模块、来源链接及正式更正。例如 `EPI_004` 记录 AT2 表面活性物质中 DPPC 的再酰化重塑，核心为 `LPCAT1/Lpcat1`，与通用模块 `UNI_P14` 共享该成员。引用时可一并核对原始论文及图 5C 的标签更正。[原始研究](https://pubmed.ncbi.nlm.nih.gov/20407208/) · [正式更正](https://doi.org/10.1172/JCI38061C1)
- **从基因出发**。用 `--species human` 或 `--species mouse` 指定输入物种。人基因可用 HGNC 符号、旧名、别名、HGNC ID、Ensembl 基因 ID 或 Entrez ID。小鼠可用本版选定对应中的符号、MGI ID 或 Ensembl 基因 ID。Ensembl 查询使用无版本后缀的稳定 ID。查询人基因 `TAZ` 会返回 `TAFAZZIN` 与 `WWTR1` 两个候选，使用返回的 HGNC ID 可分别复查。读取 `matched_members.role` 区分核心、辅助、功能负调控及应答调控因子。[基因成员与符号表](references/v1.0/gene_membership_and_symbol_audit.tsv)
- **从细胞出发**。`cell` 使用索引中的完整细胞类型或状态名称，默认列出类型和大类情境模块。加 `--include-general` 同时列出通用候选。AT2 有 13 个情境模块，另有 232 个通用候选。`module` 和 `gene` 的 `--celltype` 筛选始终含通用候选。父类继承以 `parent_candidate_terms` 为准，例如 `Alveolar_macrophage` 可使用显式标注给 `Macrophage` 的候选。[48 个细胞类型与状态](references/v1.0/celltype_applicability.tsv)

## 解释成员与证据

1. 按 `scoring_role` 区分代谢执行（`execution`）、调控装置（`regulation`）、转录应答（`transcriptional_response`）和背景功能（`context_only`）。例如 `RESP_001` 的核心是抗氧化与解毒应答基因，`NFE2L2` 单列为应答调控因子。功能负调控成员的注释方向也应单独保留。
2. 报告人鼠转换时保留 `mouse_mapping_status`。例如人 `SCD` 对应 `Scd1–Scd4`，`SCD5` 在本版未获共识，`GSTA4` 和 `GSTT1` 有人工补充标记。需要按本版规则互为唯一的子集时读取 `gene_set_mouse_reciprocal_unique`。直接在小鼠实验中涉及的成员单列于 `mouse_direct_functional_members`。[人鼠同源审计](references/v1.0/human_mouse_orthology_audit.tsv)
3. 引用结论时给出模块编号、物种、适用细胞和直接支持该表述的来源。`evidence_tier` 区分肺功能、肺关联、非肺功能和数据库整理四种依据，`evidence_scope` 说明验证了什么。具体到单个基因时优先核对其成员行的 `gene_specific_evidence_ids`。用关系表识别不同细胞情境下重复出现的过程。[来源总表](references/v1.0/literature_and_database_sources.tsv) · [81 篇原始研究与 4 条更正](references/v1.0/literature_evidence.tsv) · [模块关系](references/v1.0/module_relationships.tsv)

## 选择转录组候选集

| 用途 | 人 | 小鼠 |
|---|---|---|
| 代谢执行过程 | [50 个集合](references/v1.0/candidate_execution_human_min5.gmt) | [49 个集合](references/v1.0/candidate_execution_mouse_min5.gmt) |
| 下游转录应答 | [6 个集合](references/v1.0/candidate_transcriptional_response_human_min5.gmt) | [6 个集合](references/v1.0/candidate_transcriptional_response_mouse_min5.gmt) |

GMT 的筛选门槛是人核心至少 5 个，小鼠版还要求映射后的鼠核心至少 5 个。197 条模块只有 1–2 个人核心基因，优先逐基因报告。另有 85 条含 3–4 个，适合在报告检出成员和单基因影响后作探索性解释。对实际表达矩阵，先看样本和细胞类型内的核心基因覆盖，再按独立动物或受试者比较。转录评分反映相关表达程序，代谢通量需要独立的功能测量。[原始使用说明](references/v1.0/README_zh.md) · [快照质量报告](references/v1.0/quality_report.md)

如需宽通路对照，可查 Hallmark 原集合及其与模块的交集。解释具体模型反应时，可查 Human-GEM 的基因–蛋白–反应规则，其中的 AND/OR 逻辑和模块成员列表含义不同。[Hallmark 对照](references/v1.0/benchmark_reference_sets.tsv) · [Human-GEM 反应上下文](references/v1.0/human_gem_reaction_context.tsv)
