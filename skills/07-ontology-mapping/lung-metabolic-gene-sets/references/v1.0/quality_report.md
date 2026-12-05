# 交付质量核验

版本 1.0；日期 2026-12-05。本文件记录数据结构与关键语义检查，不代表已经在用户数据上验证生物学结论。

| 核验项 | 结果 | 说明 |
|---|---|---|
| 模块编号唯一 | 通过 | 342 |
| 核心gene和来源非空 | 通过 | 每条记录均有核心、过程定义和source_id |
| 人基因均为HGNC Approved | 通过 | 957 |
| 主表基因无重复且计数相符 | 通过 | 人/鼠核心分别核验 |
| 模块及gene级来源均可连接 | 通过 | [] |
| 关系表端点有效 | 通过 | 75 |
| 成员明细与主表一致 | 通过 | 1186 |
| 调控因子未混入RESP核心 | 通过 | 7个应答集 |
| 小执行模块按反应锚点标记 | 通过 | 未靠填入身份marker扩充集合 |
| T细胞未误匹配Mast_cell | 通过 | 精确token+显式父类 |
| AT2不自动继承气道特定模块 | 通过 | 细胞大类和类型范围同时筛选 |
| 肺泡巨噬细胞获得显式父类候选 | 通过 | 保留Macrophage候选条件说明 |
| 原始文献无重复与错配 | 通过 | 81篇，另有4条正式更正 |
| candidate_execution_mouse_min5.gmt成员有效 | 通过 | 49条；鼠家族扩张不用于将小模块凑过门槛 |
| candidate_transcriptional_response_mouse_min5.gmt成员有效 | 通过 | 6条；鼠家族扩张不用于将小模块凑过门槛 |
| candidate_execution_human_min5.gmt成员有效 | 通过 | 50条；鼠家族扩张不用于将小模块凑过门槛 |
| candidate_transcriptional_response_human_min5.gmt成员有效 | 通过 | 6条；鼠家族扩张不用于将小模块凑过门槛 |
| database_snapshot_manifest.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| search_strategy.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| human_mouse_orthology_audit.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| field_dictionary.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| literature_and_database_sources.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| lung_metabolic_modules.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| benchmark_reference_sets.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| celltype_applicability.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| human_gem_reaction_context.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| literature_evidence.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| gene_membership_and_symbol_audit.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |
| module_relationships.tsv结构 | 通过 | 行列一致、UTF-8 BOM、无嵌入制表符/换行 |

## 保留的已知限制

- 生化独立性与统计独立性不同。342条为模块记录，部分在不同细胞情境复用，关系表有75条明确关系/高重叠/同单gene警示。
- 197条核心只有1–2个人gene，85条为3–4个，60条至少5个。这反映生化粒度，不是需要通过加入泛marker修补的缺陷。
- 证据层级以模块主要支持为准。47条肺功能、7条肺关联、24条非肺功能、264条数据库整理；这些分类不代表行内每个基因都有同级肺功能验证。
- 5个人gene未获得本版共识鼠映射：AKR1C2、GSTM5、SCD5、SLC25A6、SULT1A3。不能据此断言不存在鼠同源。
- GSTA4/GSTT1使用官方鼠资源人工补充；GSTA4资源明确写putative ortholog。这两项均排除在规则下互为唯一比较集合之外。
- Reactome官方批量接口本次未成功，成员交叉核验主要依赖官方MSigDB Reactome 2026.2.Hs索引及精确Reactome页。
- MetaCyc/BioCyc仅7条模块获得4个公开交叉参考，未获取受登录限制的完整gene集；空白不等于该数据库不存在相关过程。
- 正式更正：LPCAT1图5C标签、DUOX1图5、TFEB补图S14B已记录；内皮FAO更正明确acetyl-CoA不能净生成OAA，不能把标记TCA解释为净补充。
- 原始数据尚未提供或读入：未进行肺细胞表达覆盖筛选、评分、差异统计、同位素通量拟合或实验验证。
