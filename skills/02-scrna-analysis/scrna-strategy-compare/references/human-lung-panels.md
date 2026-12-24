# 成人肺组织面板

[选择器](../scripts/select_human_lung_panels.py) · [评分与布局](panels-and-plots.md) · [M01–M11](macrophage-ucell.md) · [逐数据集检查表](human-lung-validation.tsv)

用于成人原代人肺组织和人类 gene symbol。默认按当前项目的共同整合范围选取。培养、灌洗液、外周血、发育肺以及不同取材区需另核适用性。四套定义可离线使用，无需外部参考库或小鼠文件。单独复制时一并保留 `scripts/lung_panels.py`、人肺选择器和四份人肺 JSON 的相对路径。

| 预设 | 基础入口 | 子入口 | Gene | UCell | 其中 MSigDB | 仅表达项 |
|---|---:|---:|---:|---:|---:|---:|
| [human_lung_epithelial](../assets/human_lung_epithelial.json) | 13 | 2 | 139 | 71 | 33 | 20 |
| [human_lung_immune](../assets/human_lung_immune.json) | 10 | 19 | 211 | 103 | 40 | 33 |
| [human_lung_stromal](../assets/human_lung_stromal.json) | 8 | 2 | 104 | 63 | 35 | 17 |
| [human_lung_endothelial](../assets/human_lung_endothelial.json) | 6 | 4 | 76 | 50 | 26 | 13 |
| **合并去重** | **37** | **27** | **495** | **231** | **84** | **82** |

仅表达项计入 Gene。UCell 包括 37 个基础身份、27 个子入口身份、81 个类型相关程序、2 个公共应激程序和 84 个通路。另有 6 组单独的 cellclass 评分。数量按 ID 统计，共享成员多的信号不能当作独立证据。

## 选择与导出

从任务目录运行。先将 `SCRNA_COMPARE_DIR` 指向本技能目录。

~~~bash
hs="$SCRNA_COMPARE_DIR/scripts/select_human_lung_panels.py"
python3 "$hs" --list
python3 "$hs" AT2 AT1 Club_secretory TRB_secretory > distal.json
python3 "$hs" AM IM Monocyte cDC1 cDC2 > myeloid.json
python3 "$hs" AT2 AM Pericyte aCap > mixed.json
python3 "$hs" --endothelial --stromal > vascular_stroma.json
python3 "$hs" --epithelial --immune --stromal --endothelial > human_all.json
python3 "$hs" AM IM --format modules > macrophage_modules.json
python3 "$hs" AM IM --format gmt > macrophage_modules.gmt
~~~

- 默认 JSON 保留逐类型的 Gene、UCell、身份和证据。选择器按输入顺序展开别名并去重共享信号，重复指定同一入口会报错。整类和具名入口分开使用。`Macrophage` 返回完整巨噬面板。只需 11 项用户配方时见[提取示例](macrophage-ucell.md#选择和导出)。
- `by_celltype[名称].identity_module` 指向该入口的连续身份代理。选择子入口会同时提供 `parent` 和对应的 `gene_info`。子入口沿用父入口的逐基因注释，身份以当前入口的 `identity_module` 为准。鉴别标志 `negative_context` 供对照，不参与扣分。
- 混选标识为 `human_lung`。例如查看 `AM_core` 的依据，单类读 `provenance.marker_evidence.AM_core`，混选读 `provenance.by_component.human_lung_immune.marker_evidence.AM_core`。通过其中的 `source` 关联 `provenance.sources`。只有完整 JSON 含有这些信息。
- 大类面板覆盖上皮、内皮、免疫、成纤维、血管壁及平滑肌相关细胞、间皮。每个对象按同一 RNA 和 cell ID 冻结用于[簇 F1](signal-clusters.md)、[近邻纯度](knn-marker-purity.md)和[系统评价](evaluation.md)的信号。身份代理可与 UCell 图复用分数。身份与对照用的模块不自动进入类型内状态推荐。单个基础类型内再分状态时省略 celltype 身份栏。

## 各类的选择与解释

**上皮**　肺泡选 `AT2 AT1`，同时观察表面活性物质、HHIP、应激、炎症、混合肺泡及异常基底样程序。`Alv_repair_like` 取自人肺纤维化组织的 Transitional AT2 阳性标志。KRT8、KRT19 和 CLDN4 单独显示。混合表达需核对双细胞、环境 RNA 及同一细胞中的共表达。

- 气道选 `Club TRB_secretory Goblet Ciliated Basal`，可单选 `Deuterosomal`、`Suprabasal`。别名 `Club_secretory` 归到 `Club`。远端分泌相关的 RAS、pre-TB、TRB 和 AT0 在不同研究中定义有差异。保留原始名称，结合 SCGB3A2、SCGB1A1、SFTPB 和 SFTPC 判读。[Rustam 等](https://doi.org/10.1164/rccm.202207-1384OC) · [Basil 等](https://doi.org/10.1038/s41586-022-04552-0) · [Murthy 等](https://doi.org/10.1038/s41586-022-04541-3)
- `PNEC Ionocyte Tuft` 和 `SMG_serous SMG_mucous SMG_duct` 分别用于稀有上皮和黏膜下腺。核对气道部位和稀有群的供体支持。[Deprez 等](https://doi.org/10.1164/rccm.201911-2199OC) · [Madissoon 等](https://doi.org/10.1038/s41588-022-01243-4)
- `NUPR1` 单独显示实测表达，保留原文关注的降低方向。纤维化来源的候选标志不证明 COPD 特异性或细胞转化。[Sauler 等](https://doi.org/10.1038/s41467-022-28062-9) · [Habermann 等](https://doi.org/10.1126/sciadv.aba1972) · [Adams 等](https://doi.org/10.1126/sciadv.aba1983)

**免疫**　髓系基础入口为 `Macrophage Monocyte Dendritic_cell Neutrophil Mast_cell`。巨噬可单选 `AM IM MoMac`，单核可用 `cMono ncMono`，DC 可用 `cDC1 cDC2 pDC`。`MoMac` 表示单核样转录背景，不证明来源。中性粒面板直接取自成人肺内的阳性标记，独立于缺少该类的成人参考映射主模型。不要把模糊的 DC1、DC2 数字直接当作 cDC1、cDC2。嗜酸和嗜碱粒细胞缺少本版可分开的成人肺依据，未设独立入口。

- 淋巴基础入口为 `T_cell B_cell Plasma_cell NK_cell ILC`。T 可选 `CD4_T CD8_T Treg GammaDelta_T MAIT`。结合泛 T 身份，γδ 面板偏向 Vδ1，必要时复核受体。B、浆细胞和 NK 可选 `Naive_B Memory_B IgA_plasma IgG_plasma NK_CD16hi NK_CD56bright`。注意环境免疫球蛋白及 NK、细胞毒 T 和 ILC 的重叠。[Travaglini 等](https://doi.org/10.1038/s41586-020-2922-4) · [Madissoon 等](https://doi.org/10.1038/s41588-022-01243-4)
- 先核实巨噬身份，再比较 IFIT、CCL、金属硫蛋白、抗原呈递、脂质处理、SPP1 及[用户程序](macrophage-ucell.md)。M08 的六个成员与 LTRC 图 3a,b 报告的 IM_CHIT1 标记一致，不能就此把全部高分细胞判为 IM。[Zhang 等](https://doi.org/10.1038/s41588-025-02480-z) · [Morse 等](https://doi.org/10.1183/13993003.02441-2018)

**基质**　四种区域相关参考为 `Alveolar_fibroblast Adventitial_fibroblast Peribronchial_fibroblast Subpleural_fibroblast`。另有 `Myofibroblast Pericyte Smooth_muscle Mesothelial`。平滑肌子入口用 `ASMC VSMC`。结合 CTHRC1 基质重塑、炎症、免疫调节、补体、弹性纤维和收缩背景。血管平滑肌与周细胞有交叉，先核实 MYH11、CNN1 等平滑肌背景。胸膜下或支气管周围定位需独立空间证据。[HLCA](https://doi.org/10.1038/s41591-023-02327-2) · [Madissoon 等](https://doi.org/10.1038/s41588-022-01243-4) · [LTRC](https://doi.org/10.1038/s41588-025-02480-z)

**内皮**　基础入口为 `Arterial_EC Venous_EC Systemic_EC Aerocyte_capillary_EC General_capillary_EC Lymphatic_EC`。可用 `aCap gCap LEC`。细分可选 `Pulmonary_arterial_EC Pulmonary_venous_EC Systemic_arterial_EC Systemic_venous_EC`。体循环和动静脉是交叉的分类维度，避免相加。COL15A1 也见于成纤维细胞。核对趋化、通透性、剪切力及增殖、萌芽样程序，`EC_tip` 仅含 KCNE3、ANGPT2。[Schupp 等的人肺结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC8300155/) · [Madissoon 等](https://doi.org/10.1038/s41588-022-01243-4) · [Zhang 等](https://doi.org/10.1038/s41588-025-02480-z)

## 成员与证据

人肺标记组合由技能整理，保留来源及解释限制。每个细胞类型的 `lineage` 描述参考背景。保留选用的正向成员和单独的鉴别标志，完整原始签名须回查对应研究。组合未经统一分类器训练，不能用于直接判定解剖位置或疾病。

1. [HLCA 附表 6](https://doi.org/10.1038/s41591-023-02327-2) 按 `marker_for` 保留标志对应的注释层级和非特异性提醒，排除鼻腔专用列。[LTRC 附表 1](https://doi.org/10.1038/s41588-025-02480-z) 只取调整 P < 0.05、平均 log₂FC ≥ 0.25、目标检出比例更高的阳性成员。两表分别用 `HLCA_S6` 和 `LTRC_S1` 标记，`addresses` 与基因顺序对应。论文正文人工摘选的基因另附图号和定位。
2. 使用本地 `human-lung-reference` v1.0 中成人组织的原作者或图谱标签。取 `markers.tsv.gz` 中 `unit_balanced_label_difference` 的正向标记，保留 `registry.tsv.gz` 条目 ID、原标签、测序方式、条件和原始排名（≤55）。共涉及 122 条参考记录。这里选取阳性候选重新评分，不能替代参考库的正负向秩分或身份映射。相同原始队列与再分析不构成独立重复，单核聚合来源也不能代替供体统计。
3. 功能补充采用 [Human MSigDB 2026.2.Hs](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/) 的 Hallmark 27 项、GO BP 39 项和 Reactome 18 项。GMT 与 JSON 的顺序、符号、集合 ID 及链接已核对。成员完整保留，仅添加展示与解释信息。按当前对象另记交集和缺失，包含负调节因子的过程不能按高分推断净方向。
4. 核对用 Cell Ranger GRCh38-2024-A。全部 495 个展示基因均在该注释中，项目 14 样本的符号映射表也能逐一唯一匹配。通路成员可能包括未测的 miRNA 或不同版本符号。缺失与测得全零分开报告，不能因为官方集合较大便默认全部匹配。

使用时引用实际入选记录的原始研究、队列和图谱。经 [HLCA 数据集合](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) 取得的参考同时保留原始队列与整合图谱署名。MSigDB 归 Broad Institute, Inc.、Massachusetts Institute of Technology 和 Regents of the University of California 所有。[使用条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Hallmark](https://doi.org/10.1016/j.cels.2015.12.004) · [Human MSigDB 集合](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp)

## 表达与身份检查

取人肺参考 v1.0 的 `processed` 中成人 scRNA 原始计数。每个数据集按供体和原标签分层，对 `hs1:` 加观测 ID 的 UTF-8 字符串计算 SHA-256，按摘要升序每层至多取 8 个细胞。保留原始特征全集，按符号精确匹配。表内的 GSE173896 包括 COPD 和非肿瘤对照，未作病例对照比较。结果仅用于面板开发检查，部分程序经过复核调整，不能作为独立外测性能或疾病结论。

| 数据 | 供体 | 细胞 | 展示基因匹配 / 有检出 | 未匹配符号 |
|---|---:|---:|---:|---|
| [GSE136831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831) 健康供肺 | 28 | 4,459 | 491 / 489 | AQP1、CD68、FKBP11、MS4A7 |
| [GSE178360](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178360) 远端气道 | 3 | 985 | 495 / 488 | 无 |
| [GSE173896](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173896) 手术非肿瘤组织 | 16 | 2,736 | 493 / 492 | RGS5、SOD2 |

每个数据集的 231 个模块和 6 组大类参考均匹配至少两个成员。以每细胞一万归一化后 log1p 的完整矩阵直接调用 UCell 2.14.0，平均并列秩、上限 1500、无平滑。以原计数独立重算，成员数 n 取实际交集，正值贡献为 `max(1500 − rank, 0)`，除以 `1500n − n(n+1)/2`。全部 1,938,660 个数值最大绝对误差 < 8×10⁻¹⁶。可计算不保证生物学特异性。

[身份检查表](human-lung-validation.tsv) 按原始标签及参考库的 `label_crosswalk.tsv.gz` 对照。每位供体两侧至少各 3 个细胞，大类与其他可比大类比较，基础类型与同谱系其他有明确入口的类型比较，子入口只与同一父类内有明确细分的其他子入口比较。表中保留目标和对照原标签、供体数、两侧细胞总数、供体内 AUROC 的中位数和四分位数，以及目标细胞中评分 > 0 的供体中位比例。仅 30 个基础入口、9 个子入口有可比读数，低供体数及稀有群仅供复核。

- GSE136831 的 Club 中位 AUROC 为 0.63，结合杯状和远端分泌信号判读。GSE173896 的 CD4 T 和 CD8 T 分别为 0.67 和 0.59，建议在已确定的 T 细胞内复核。GSE178360 中只有 1 个抽样细胞的 ionocyte 分数大于零。
- 表中 `label_check` 单列两组容易误配的对照。GSE173896 中强行把 DC1、DC2 当作 cDC1、cDC2，供体内中位 AUROC 分别为 0.48、0.28。保留原标签，按上层 DC 查看。GSE136831 的 T_Regulatory 与 T_Cytotoxic 也不能当作全体 CD4、CD8 的对照。

## 离线复核

常规选择只需要四份 JSON 与选择脚本。来源核验可选用[核验脚本](../scripts/verify_human_lung_sources.py)。`HLR_DIR` 指向 v1.0 数据目录，完整包可复查两张原始附表。GitHub 汇总包和原版精简包使用各自的清单摘要核验，二者共用相同的条目和 marker 文件。没有原始附表时，核验报告会注明未检查。`MSIG_DIR` 存放上述发行目录中 `h.all`、`c5.go.bp`、`c2.cp.reactome` 的 `.v2026.2.Hs.symbols.gmt` 和 `.v2026.2.Hs.json` 六个文件。两项参数可分别使用。

~~~bash
python3 "$SCRNA_COMPARE_DIR/scripts/verify_human_lung_sources.py" --reference "$HLR_DIR" --msigdb "$MSIG_DIR"
python3 -B -m unittest discover -s "$SCRNA_COMPARE_DIR/scripts" -p 'test_*panels.py'
~~~
