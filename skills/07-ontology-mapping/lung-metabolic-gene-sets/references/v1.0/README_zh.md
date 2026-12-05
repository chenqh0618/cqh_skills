# 肺组织代谢基因集体系 v1.0

整理日期：2026-12-05（Asia/Shanghai）。

本体系用于把肺上皮、基质、内皮、免疫细胞的转录组信号拆解为可追踪的生化过程和代谢调控候选。主表有342条模块记录、20个一级分类，核心覆盖836个人基因及859个鼠候选映射符号；包括不同细胞情境下的过程复用，不能表述为342个完全独立、互不重叠的反应。

## 1. 从哪些文件开始

| 文件 | 内容与用法 |
|---|---|
| lung_metabolic_modules.tsv | 主表：342条、46字段；每行一个执行过程、调控装置、响应程序或明确标记的背景功能 |
| field_dictionary.tsv | 主表每个字段的中文解释、取值与缺失值含义 |
| literature_evidence.tsv | 81篇原始研究与4条正式更正；规范PMID、DOI、PMCID、年份、期刊、核查范围及关联模块 |
| literature_and_database_sources.tsv | 438个来源记录：论文、更正、数据库反应/通路、标准基因集、命名与同源资源；不是438篇论文 |
| gene_membership_and_symbol_audit.tsv | 1186条模块—基因—角色记录；含HGNC/Ensembl/Entrez、旧名、数据库命中、可用gene级证据 |
| human_mouse_orthology_audit.tsv | 1616条人鼠候选对应，保留资源支持、选择/拒绝及人工补充理由 |
| celltype_applicability.tsv | 48个细胞类型/状态条目的候选模块索引；精确名称匹配和显式父类候选继承 |
| module_relationships.tsv | 75条情境复用、子过程、集合重叠和相同单gene警示 |
| human_gem_reaction_context.tsv | 3982条与已选gene关联的模型反应，保留GPR AND/OR；并非每条都对应其所在自定义模块 |
| database_snapshot_manifest.tsv | 实际下载URL、成功/失败、字节数和SHA256；便于辨别本次快照 |
| benchmark_reference_sets.tsv | 15个官方Hallmark宽集合及与自定义模块的交集，作为独立的广义对照 |
| candidate_execution_human_min5.gmt | 50个人执行过程评分候选 |
| candidate_execution_mouse_min5.gmt | 49个鼠执行过程评分候选；人源核心和映射后鼠核心均至少5个 |
| candidate_transcriptional_response_human_min5.gmt | 6个人转录应答评分候选 |
| candidate_transcriptional_response_mouse_min5.gmt | 6个鼠转录应答评分候选 |
| search_strategy.tsv | 主题检索与引用追溯的可复用检索式概括，并非完整逐次搜索日志 |
| quality_report.md | 实际核验结果、主要证据/映射/访问限制 |
| build_statistics.json | 机器可读统计 |

所有TSV为UTF-8带BOM、制表符分列；gene和其他多值列表以英文分号分隔。空白表示没有提供、没有匹配或不适用，不等于已证实不存在。文件内无整篇论文正文或摘要复制。

## 2. 五层结构与四种解释角色

| module_layer | 数量 | 定义 |
|---|---:|---|
| universal | 210 | 通用生化能力候选；须有表达支持，不能假定在所有肺细胞中均活跃 |
| cellclass_specific | 57 | 某大类或一组相关类型中具有功能偏重；仍受applicable_celltype限制 |
| celltype_specific | 43 | 特定细胞类型/状态的功能情境；并不保证排他表达 |
| regulatory_general | 22 | 15条一般调控装置，加7条明确独立标记的下游转录应答 |
| regulatory_specific | 10 | 与特定细胞类型、修复/激活/分化环境有关的调控装置 |

scoring_role是与层级正交的第二维度：

- execution：307条，酶、反应载体、具有明确运输方向的膜蛋白或紧密耦联过程。多步单元仅在具有一致输入/输出时保留；方向相反、分叉或不同区室的过程尽可能拆开。
- regulation：25条，AMPK、mTORC1、Rag、HIF、SREBP、PPAR、LXR、NRF2、ISR、TFEB等调控装置或细胞特异调控。RNA量通常不足以读出磷酸化、核转位或酶活。
- transcriptional_response：7条，NRF2、HIF1、SREBF1、SREBF2、PPARA、LXR、ATF4的下游代谢应答。它们跨多个反应，特意不冒充一个独立生化过程。TF本身放在response_regulators字段；目标gene仍可能受其他因子调节。
- context_only：3条，脂滴包被、黏蛋白折叠和证据不足以直接解读为通量的脂氧素候选；不作为主要代谢执行分数。

core、supporting、functional_negative_regulator和response_regulator_annotation四种gene角色分列。负调控是功能注释，不能机械地将其表达分数从正调控分数中相减。

## 3. 一级通路范围

| 一级分类 | 模块记录数 |
|---|---:|
| 糖代谢 | 18 |
| 丙酮酸与三羧酸循环 | 12 |
| 呼吸链与能量转移 | 12 |
| 脂肪酸、酮体与乙酰辅酶A | 24 |
| 甘油脂与甘油磷脂 | 29 |
| 胆固醇与异戊二烯代谢 | 16 |
| 鞘脂代谢 | 10 |
| 氨基酸与含氮小分子代谢 | 48 |
| 一碳单位与甲基供体代谢 | 13 |
| 核苷酸与胞外嘌呤代谢 | 20 |
| 维生素与辅酶 | 23 |
| 氧化还原与ROS代谢 | 26 |
| 糖基化与糖链 | 22 |
| 异生物代谢 | 8 |
| 分泌蛋白加工与背景功能 | 2 |
| 营养物与代谢物转运 | 3 |
| 代谢调控 | 32 |
| 细胞外基质生物合成 | 5 |
| 脂质介质代谢 | 13 |
| 铁稳态与金属代谢 | 6 |

“营养物转运”一级类别仅收纳跨通路的代表性运输；糖、脂质、核苷酸等专属运输归到各自生化类别，因此不能用该类的3条推断全体系只收录3个转运过程。

## 4. 如何使用六类来源

| 来源 | 本次实际使用 | 解释边界 |
|---|---|---|
| KEGG | 官方hsa通路、gene及gene–pathway关系；239条模块有实际核心gene命中的父通路锚点 | 父通路归属不证明自定义子过程的每个gene都执行同一反应 |
| Reactome | 精确反应/过程记录，辅以官方MSigDB的Reactome成员索引；271条带Reactome参考 | 官方API/批量下载本次返回访问错误，未声称成功取得完整实时Reactome反应导出 |
| MSigDB | 2026.2.Hs官方Reactome JSON含1867集合，235条自定义模块与指定父集合有真实交集；Hallmark另表 | 宽集合只用作父集合或对照；不整体复制并命名为独立反应 |
| MetaCyc / BioCyc | 4个公开存档/官方交叉参考用于7条模块的生化边界核对，包含HumanCyc与跨物种MetaCyc | 原站部分访问需账户，未取得完整gene成员库；没有用其他库替代后声称来自MetaCyc |
| Metabolic Atlas / Human-GEM | 官方Human-GEM2.1.1（模型日期2026-10-07）；311条模块至少一个核心gene被网络收录 | 网络收录不等于肺内活跃；未在本用户数据上进行通量约束/拟合 |
| 原始文献 | 81篇正式发表原始研究；按肺功能、肺关联、非肺功能、数据库边界区分 | 不是81篇全部逐图精读；每个来源实际阅读/核对范围在文献表说明 |

HGNC用于人符号标准化，HCOP用于人鼠同源，Europe PMC用于出版元数据核对。这些属于辅助标识资源，不能替代功能实验。

本次是围绕明确主题的结构化证据检索、引用追溯和人工生化整理，不宣称已经完成预注册、双人独立筛文献的PRISMA系统综述，也没有虚构检索总命中数、排除数或文献饱和度。检索重点是可定义底物/产物或明确调控方向的原始功能研究；仅凭细胞marker相关性不建立新的独占代谢模块。

## 5. 过程拆分示例及其依据

### 5.1 AT2表面活性物质

EPI_001—EPI_003把Kennedy PC合成拆为胆碱磷酸化（CHKA/CHKB）、CDP-choline形成（PCYT1A）、向DAG转移磷酸胆碱（CHPT1/CEPT1）。EPI_004保留LPCAT1重酰化生成饱和PC；EPI_005处理PRDX6相关磷脂水解，EPI_006为PG形成，EPI_007为ABCA3相关层板小体脂质装载，EPI_008为MFSD2A相关LPC摄取/回收。合成、重塑、装载和回收并不互为同义词。

直接肺研究示例：[Bridges等，LPCAT1，2010，PMID20407208](https://pubmed.ncbi.nlm.nih.gov/20407208/)；[Wong等，MFSD2A，2022，PMID35150739](https://pubmed.ncbi.nlm.nih.gov/35150739/)。LPCAT1原文的图5C标签更正已连接。细胞身份marker如SFTPC不用于给酶模块“补足”gene数。

### 5.2 基质细胞前体与胶原生成

STE_001—STE_004分别涉及丝氨酸、甘氨酸、谷氨酰胺和脯氨酸相关前体；STE_005—STE_009区分胶原脯氨酸羟化、赖氨酸羟化、糖基化与细胞外交联。MTHFD2相关线粒体一碳过程与SHMT2甘氨酸形成、下游THF再生分开考虑，不能简单把所有一碳gene解释成核苷酸合成。

肺纤维母细胞的直接依据包括[2025 Nat Commun，PMID41115888](https://pubmed.ncbi.nlm.nih.gov/41115888/)；髓系—间质鸟氨酸供给的依据包括[2025 JCI，PMID40875483](https://pubmed.ncbi.nlm.nih.gov/40875483/)。这些疾病模型主要为肺纤维化，不能直接等同烟雾暴露下的确定机制。

### 5.3 内皮：FAO、核苷酸与NO

STE_021定义的是CPT1A—SLC25A20—CPT2肉碱穿梭。其支持内皮dNTP的经典证据来自非肺血管模型，[PMID25830893](https://pubmed.ncbi.nlm.nih.gov/25830893/)的[正式更正](https://www.nature.com/articles/nature14624)明确：脂肪酸acetyl-CoA进入并标记TCA不等于净补充TCA，也不能净生成OAA；需与葡萄糖/谷氨酰胺等补充底物共同解释。NOS3生成NO、ASS1/ASL再生精氨酸、BH4合成/再生和DDAH1清除ADMA也分别建模。

### 5.4 免疫：底物分支和终产物

巨噬细胞ARG1水解精氨酸与NOS2产生NO属于不同分支；多胺合成区分ODC1、AMD1、SRM、SMS及降解/回收步骤。花生四烯酸释放、白三烯和前列腺素中间体、LTB4/LTC4/LTD4/LTE4及PGE2/PGD2/TXA2的终产物过程分开。AM胆固醇转运与磷脂降解分开，[PMID28860566](https://pubmed.ncbi.nlm.nih.gov/28860566/)直接支持GM-CSF/胆固醇稳态的肺巨噬细胞功能情境。

### 5.5 氧化还原与铁稳态

GSH合成、GSSG还原、一般过氧化物清除、GPX4脂质过氧化物还原、FSP1-CoQ还原、BH4路径、铁摄取/储存/输出和NCOA4铁蛋白自噬分开。GPX7/GPX8相关ER蛋白氧化与GPX1/2/3的经典GSH过氧化物还原不混为一项；NQO1与不同还原当量偏好的NQO2分列。

与烟雾直接相关的证据包括[Yoshida等，2019，PMID31316058](https://pubmed.ncbi.nlm.nih.gov/31316058/)；FSP1/CoQ机制则引用[2019 Nature，DOI10.1038/s41586-019-1707-0](https://doi.org/10.1038/s41586-019-1707-0)，明确标为非肺机制研究。单独看到NCOA4或GPX4转录变化不能诊断铁死亡。

## 6. 细胞适用范围

48行索引包含类型与状态两种粒度，不是48个互斥细胞群。AT2、Club、Goblet、成熟Ciliated、Ciliated_precursor、Basal_differentiating分别列出；Activated_T_cell、Activated_CD4_T、Activated_CD8_T、Activated_B_cell、Cycling_lymphocyte与一般T/B细胞分开。

匹配采用完整token。Alveolar_macrophage/Interstitial_macrophage可继承Macrophage候选，aCap/gCap可继承Capillary_endothelial候选，具体父类列在parent_candidate_terms。普通T_cell不会因为名称子串而匹配Mast_cell。大类模块同样必须满足主表的celltype范围。

AT1、ionocyte、PNEC、部分周细胞以及aCap/gCap的独占代谢程序在本版没有被强行构建。缺少独占模块表示证据整理的空白，不表示细胞缺少代谢。可先评估表达支持的通用过程，再积累亚型干预证据。本版细胞特异性是功能情境标记，不是已训练的分类器。

## 7. 人鼠映射与旧基因名

本体系以人HGNC Approved符号定义核心，再用HCOP官方人鼠15列数据映射。规则依次优先HGNC人工断言；否则使用Ensembl且至少3资源支持；再否则NCBI且至少3资源支持；最后至少5资源支持。合格一对多保留，鼠符号去重；所有候选和未选弱支持保留在审计表。

957个全部角色人gene中，902个为规则下互为唯一映射，28个一对多、20个多对一、5个未达共识、2个人工补充。859个鼠核心符号不是859个严格一对一同源。human SCD的鼠家族扩张、GLUD2与GLUD1映到同一鼠gene、部分CYP的底物/组织特异性，都需要单独解释。名称大小写转换从未被当作同源映射。

未获本版共识：AKR1C2、GSTM5、SCD5、SLC25A6、SULT1A3。GSTA4→Gsta4和GSTT1→Gstt1由官方鼠资源补充，其中GSTA4资源使用putative ortholog措辞，均排除在gene_set_mouse_reciprocal_unique之外。规则下互为唯一也不等于经过完整进化树确认的严格单拷贝同源。

输入矩阵可能仍使用旧符号，例如TAFAZZIN旧名TAZ、PEDS1旧名TMEM189、COXFA4旧名NDUFA4、GFUS旧名TSTA3。审计表保留previous_symbols、alias_symbols与Ensembl ID。TAZ还可指WWTR1的蛋白别名，不能全局盲替换。建议以Ensembl稳定ID和原始物种注释对照后映射，并记录歧义。

## 8. 在scRNA-seq / snRNA-seq中的建议分析顺序

1. 先完成cellclass/celltype与状态注释，核对输入gene符号和物种。按主表范围选择模块，不按全细胞平均表达筛出所谓“专属通路”。
2. 按样本×细胞类型统计核心成员的检出数、表达覆盖和缺失原因。单核数据与整细胞数据的胞质/线粒体转录本捕获差异应单独处理。
3. 对197条1–2基因过程，优先逐gene的样本级分析、反应锚点热图和上/下游过程一致性；不机械使用独立AUCell/ssGSEA分数。
4. 对85条3–4基因模块，标为探索性，报告检出成员与leave-one-gene-out敏感性。阈值“5”只是本版导出候选GMT的透明筛选规则，不是普适有效性标准。
5. 对至少5基因且覆盖合理的执行集合，可使用UCell等方法做细胞层面的描述，并在样本层面检验差异。GMT将执行集与转录应答分开；装置集不混入。
6. 比较实验单位应以独立动物/受试者为主。可按样本×celltype做pseudobulk或样本汇总，模型纳入设计中的暴露、时间、批次及必要协变量；不能把每个细胞当独立生物重复。若无足够重复，只能描述，不能以细胞数量补偿。
7. 同一celltype内比较条件/时间。跨celltype的分数差异可能由检出率、总RNA、细胞状态与集合背景造成，不直接排名“代谢高低”。细胞类型丰度变化与细胞内代谢变化分开分析。
8. 检查mtRNA比例、线粒体质量、细胞周期、应激、污染与双细胞对结果的影响。呼吸链建议报告核编码/线粒体编码拆分敏感性；不要把核/线粒体表达一致或不一致直接解释为ATP产量。
9. 结合module_relationships控制重叠；在同一证据链中，通用与细胞情境复制不能作为两条独立机制证据。进行多重比较校正时保留事先定义的检验族与所用去冗余策略。
10. 把转录证据与蛋白/磷酸化、代谢物、耗氧/酸化、功能干预以及必要的同位素示踪相互验证。转录分数代表相关表达程序，不能直接替代酶活、代谢物浓度、净通量或细胞间物质交换。

方法背景：[UCell，PMID34285779](https://pubmed.ncbi.nlm.nih.gov/34285779/)；[Compass，PMID34216539](https://pubmed.ncbi.nlm.nih.gov/34216539/)；[SCENITH，PMID33264598](https://pubmed.ncbi.nlm.nih.gov/33264598/)。Compass式网络推断和SCENITH功能读出与本表的转录评分不是同一种测量。本次未运行这些方法。

### R读取示例

~~~r
modules <- read.delim("lung_metabolic_modules.tsv",
                      sep = "\t", fileEncoding = "UTF-8-BOM",
                      stringsAsFactors = FALSE, check.names = FALSE,
                      comment.char = "")
execution <- subset(modules, scoring_role == "execution")
mouse_sets <- setNames(
  strsplit(execution$gene_set_mouse, ";", fixed = TRUE),
  execution$module_id
)
# 上述仅为读取；还需按celltype、样本检出覆盖与同源标记筛选。
~~~

## 9. 若用于CS vs Ctrl多时间点肺组织

可以优先考察AT2的PC合成/重塑/回收、气道的异生物活化与清除、NRF2下游应答与实际还原执行、AM胆固醇/磷脂/铁处理、纤维母细胞前体与胶原修饰，以及内皮糖代谢/NO/FAO候选。比较每个时间点的条件效应，再检验暴露×时间是否有支持；发育、衰老、细胞比例和批次可能混杂时间趋势。

这是一组预先可定义的分析方向，并非本用户数据中已经观察到的结果。肺纤维化、肺泡蛋白沉积症、急性损伤、哮喘和非肺血管模型的功能证据，均不能未经验证直接改写成CS/COPD机制。后续实验应从具体底物→产物与细胞来源出发，而非只按宽通路富集P值排序。

## 10. 正式引用与后续维护

使用时建议表述：“基于KEGG、Reactome/MSigDB、Human-GEM及原始文献人工整理的肺代谢过程模块，版本1.0，整理日期2026-12-05”，并引用实际讨论模块关联的原始研究及所用数据库。不要称其为KEGG/Reactome官方发布的肺细胞专属基因集，也不要把有限MetaCyc交叉核对描述为完整整库导入。

更改核心gene、同源策略、适用celltype或评分角色时应升版并保留差异记录。完整包中的provenance目录保留人工整理输入和构建代码；大型官方快照和受原站分发条款约束的整库未再分发。若要重建，须按manifest取得相应官方输入并核对SHA256，不能用后来变化的在线数据库假装同一次快照。
