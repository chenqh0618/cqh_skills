# 来源、署名和再使用

人肺组织单细胞参考 v1.0 是本地研究用汇编。2026 年 12 月 17 日核对公开记录。发布图片、表格、矩阵或其他衍生成果时，请引用每个入选条目的原始研究和实际使用的数据版本，保留原作者、DOI、登录号、取材限制与本次加工说明。版本内的研究索引 studies.tsv 逐项指向论文和数据，sources.tsv 与 supplements.tsv 提供文件地址和 SHA-256。未列单篇论文时使用数据库条目署名。

## 如何引用

- 使用 HLCA 子集时同时引用 [Sikkema 等，Nature Medicine 2023](https://doi.org/10.1038/s41591-023-02327-2)、相关原始队列和 [HLCA 数据版本所在集合](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293)。各原队列仍只计一次。
- 数据经 [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/tos) 取得时保留来源集合、数据文件版本、作者及论文信息。完整库 provenance/cellxgene_citations.tsv 保存原始数据引用。研究条件和授权需逐项核实。
- LungMAP 数据和元数据使用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。遵循 [LungMAP 署名说明](https://www.lungmap.net/about-lungmap/citing-lungmap/)，请列数据团队及论文、LungMAP 数据库、下载日期、使用的 LM 编号及资助号 U24-HL148865。涉及 LMEX0000004388、LMEX0000004390、LMEX0000004396、LMEX0000004415、LMEX0000009416。使用门户时可引 [Gaddis 等](https://pubmed.ncbi.nlm.nih.gov/36413377/)。婴幼儿肺发育不良使用 [Xin Sun 团队的 CELLxGENE 集合](https://cellxgene.cziscience.com/collections/3a5dbf8a-9b3e-4309-b4c5-d8a024f83734)。
- GEO、UCSC Cell Browser、HCA 及各出版社附表请按研究索引中的具体链接引用。停烟荟萃基因表来自 [Heimbach 等](https://doi.org/10.1016/j.trsl.2026.06.012)，按表 S4–S6 的效应方向和本文档所述规则筛选，供体时间来自 [Watanabe 等表 1](https://academic.oup.com/ajrcmb/article/67/6/708/8428598)。使用这些资料时一并列出其复用的原始队列。
- 分析方法可写为“按公开样本元数据选择人肺组织，统一人类基因符号和取材信息，按供体或发布的聚合单位生成表达参考，按发育阶段将查询 RNA 与健康参考比对。另以来源特异性正负向基因集计算秩评分。”请补入实际使用的版本、清单摘要、条目 ID、校准和剔除条件。

## 再使用边界

原始文章、附表、表达数据和软件各自的许可继续适用。提供下载入口不能替代再分发许可。转交数据、公开发布或商业使用前，逐项核对数据使用协议和原作者要求。不得尝试识别供体。相关人类研究仍须遵循机构要求。研究仅使用公开的非识别化记录，不申请受控原始读段和临床链接。

完整库保留原始文件是为了复核，其中原始综合图谱、整包归档可含被筛除的材料。分析请从 processed、sample_profiles 或精简库读取。只将筛选后的肺组织用于本参考。对患者的诊断、干预效果或个体暴露史不能凭本库的匹配或评分作出判断。

## GitHub 公开精简包

本版提供公开资料整理出的研究索引、标记与表达统计、身份模型、校准及验证摘要。表达列按条目汇总，部分稀有条目支持单位较少，查看时请核对 `blocks`、`donors` 和取材限制。支持表按条目与筛选条件汇总，不提供供体编号、样本或文库编号、逐人临床表、逐细胞矩阵、原始附表或论文全文。引用与再使用仍须遵守各来源要求。原始精简包与本版清单摘要分别见 `manifest.json` 内的 `source_manifest_sha256` 和实际清单文件的 SHA-256。
