# Mouse Lung Reference v1.0 的来源与再使用

核对日期为 2026-12-16。使用本包或导出其中的材料时，请保留条目 ID、模型、研究编号、作者、原始出处和处理说明。对外发布或商业使用前，应按具体来源核对授权范围及第三方材料的例外。各来源的权利和署名要求继续适用。

## 数据与论文的区别

本包保存小鼠基因符号、类型和状态标签、基因所属的统计分组及顺序、分组表达摘要、校准结果与拟合参数。研究内标签经过整理和跨研究映射，作者条目与重建候选分别标识。基因列表经过筛选、去重和方向整理，保留的候选统计记录可能多于实际评分成员。原始测序文件、逐细胞矩阵、论文正文、图版和补充工作簿不随本包分发。

12 个 GEO 系列在核对时均标记为公开。[NCBI GEO 声明](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)说明了数据库的使用政策及提交者可能保留的权利。下列论文许可适用于相应论文所覆盖的材料。论文、附表、另行存档的数据以及独立拟合的模型，其使用条件需要分别核对。

请特别留意非商业和禁止演绎条款。对受这些条款保护的内容，署名不能替代许可。没有查到额外授权时，不应将导出功能视为完整表格、候选排序或其改编版本可以任意再分发的证明。使用者需按用途核实相关权利。来源编号与原论文、补充表和具体条目的关系可通过参考目录及注册表追溯。

## 逐项来源

### GSE124872 · Angelidis 等，2019

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124872) · [论文](https://doi.org/10.1038/s41467-019-08831-9) · [论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。使用年龄、分群、表达和表 S1 的统计记录，汇总时识别与 GSE141259 复用的对照细胞。

### GSE168299 · Sauler 等，2022

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168299) · [论文](https://doi.org/10.1038/s41467-022-28062-9) · [论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。根据已处理表达矩阵和作者标签计算相对表达、标记和参考原型。

### LungMAP Adult · Salomonis Lab，AltAnalyze3

[成年肺与气道参考文件](https://github.com/SalomonisLab/altanalyze3/tree/7eb69f0d3e370fa8a733da41729238e515120e25/altanalyze3/components/cellHarmony/flask/references/Mouse/Lung/Adult-Lung-Airway) · [固定版本的 Apache 2.0 许可](https://github.com/SalomonisLab/altanalyze3/blob/7eb69f0d3e370fa8a733da41729238e515120e25/LICENSE)。感谢 Salomonis Lab、LungMAP 和各贡献研究。取自提交 7eb69f0d3e370fa8a733da41729238e515120e25 的两个参考文件，经基因选择、表达向量重排、标准化、来源计数和标记提取。该项目的许可文本随技能保存于 references/licenses/altanalyze3-LICENSE.txt。各贡献数据集另见 atlas_origins.tsv，保留其原有权利及署名要求。

### LungMAP CellRef · Guo 等与 LungMAP Consortium，2023

[LMEX0000004397](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397&view=downloads) · [Guo 等的论文](https://doi.org/10.1038/s41467-023-40173-5) · [数据与论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。从 LungMAP 下载的文件为 LungMAP_MouseLung_CellRef.v1.1.h5ad，日期为 2026-12-16。保留发育时期与作者类型，按来源分组计算表达并整理 Data S6 的基因标记。

感谢 Minzhe Guo、Geremy Clair 及共同作者、Cincinnati Children’s Hospital Medical Center、Pacific Northwest National Laboratory、参与构建小鼠参考的各研究团队和 NHLBI LungMAP Consortium。LungMAP Data Coordinating Center 获 U24-HL148865 支持。请同时引用 [Gaddis 等的 LungMAP 门户论文](https://pubmed.ncbi.nlm.nih.gov/36413377/)及 [LungMAP 数据门户](https://data-browser.lungmap.net/)，并参照[署名指引](https://www.lungmap.net/about-lungmap/citing-lungmap/)和[数据使用政策](https://www.lungmap.net/resources/data-access-policy/)。

### GSE141259 · Strunz 等，2020

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259) · [论文](https://doi.org/10.1038/s41467-020-17358-3) · [论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。全肺和高分辨率上皮分开汇总。补充表 1、3 的差异统计用于组织独立的亚型、过渡状态和程序。

### GSE218813 · Hu 等，2024

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218813) · [论文](https://doi.org/10.1183/13993003.02071-2023) · [论文许可 CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。只使用小鼠实验和表 5 的小鼠列，按统计量筛选并排列标记。涉及受该许可保护的材料，商业使用需另核实授权。

### GSE103354 · Montoro 等，2018

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103354) · [论文](https://doi.org/10.1038/s41586-018-0393-7) · [存档稿的使用说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC6295155/)。整理 droplet、fullLength 和 PulseSeq 的表达、标签、候选亚群和补充表 1–3、5–9 的统计事实。30 个相关条目保留 20,897 条候选基因记录，其中 879 条用于评分。存档稿说明了学术研究及数据挖掘用途。此次未查到完整候选排序的独立再分发许可，单独提取、再发布或用于商业用途前应向作者或出版方确认。

### GSE102580 · Plasschaert 等，2018

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102580) · [论文](https://doi.org/10.1038/s41586-018-0394-6) · [存档稿的使用说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC6108322/)。使用 GEO 小鼠计数和作者分群计算参考表达。存档稿说明学术研究和数据挖掘用途。

### GSE262927 · Niethamer 等，2025

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262927) · [论文](https://doi.org/10.1016/j.stem.2024.12.002) · [存档稿的使用说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC11805657/)。从 GEO 计算已标注组与示踪候选的表达，另记录图 3、6 所报道的有关基因。存档稿标明文本挖掘用途，未声明整篇论文的开放再分发许可。

### GSE211335 · Godoy 等，2023

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211335) · [论文](https://doi.org/10.7554/eLife.80900) · [论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。使用存档聚类编号和图 4–6 所报告的类型信息。其他候选标签和表达差由本包独立计算。

### GSE128944 · Niethamer 等，2020

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128944) · [论文](https://doi.org/10.7554/eLife.53072) · [论文许可 CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。按分选方式重建表达群，分别记录图 2、5 的标记基因和重建候选。

### GSE104154 · Xie 等，2018

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104154) · [论文](https://doi.org/10.1016/j.celrep.2018.03.010) · [论文许可 CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。匹配 GEO 条码和作者标签，记录表 S2 中两个时间点的基因关联。该论文许可不授权传播受保护材料的改编版。

### GSE210341 · Tsukui 等，2024

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210341) · [论文](https://doi.org/10.1038/s41586-024-07660-1) · [作者方法](https://github.com/TatsuyaTsukui/AlveolarLineage) · [存档稿的使用说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC12088911/)。根据公开方法独立实现 MNN 重建，在本地数据上计算候选，另记录论文所述标记。存档稿注明文本挖掘用途。

### GSE303713 · Hering 等，2026

[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303713) · [论文](https://doi.org/10.1038/s42003-026-10741-8) · [论文许可 CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。补充数据中的分组、条码和检出信息用于核对细胞归属，图 4b 对应的数值用于提取各组正向标记。另从 GEO 计算候选和表达统计。该论文许可不授权传播受保护材料的改编版。
