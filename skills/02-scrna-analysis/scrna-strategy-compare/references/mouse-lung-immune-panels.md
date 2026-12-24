# 小鼠肺免疫细胞面板

[内置字典](../assets/mouse_lung_immune.json) · [选择器](../scripts/select_mouse_lung_panels.py) · [评分与绘图](panels-and-plots.md) · [上皮面板](mouse-lung-epithelial-panels.md)

`mouse_lung_immune` 仅适用于已确认的小鼠肺和小鼠基因符号。12 类基础面板和 15 个可单独提取的细分入口覆盖 240 个展示基因、135 个 UCell 模块、18 个已纳入 Gene 的单基因提示项。另沿用上皮面板的 7 组 cellclass 评分。按需选择，不因字典存在某一项就假定样本中存在相应细胞。

其中 [M01–M11 巨噬细胞 UCell 模块](macrophage-ucell.md) 来自用户提供的人肺配方。小鼠版只保留人到鼠目标唯一的成员，随 `Macrophage`、`AM`、`IM` 分别导出 11、8、10 组。身份程序不变。

## 提取

从任务目录运行，`SCRNA_COMPARE_DIR` 指向当前技能目录。已有项目定义优先，先核实当前对象范围。

~~~bash
selector="$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py"
python3 "$selector" --list
python3 "$selector" --immune > immune_definitions.json
python3 "$selector" Macrophage Monocyte Dendritic_cell > myeloid.json
python3 "$selector" AM IM > macrophage_subsets.json
python3 "$selector" AT2 Club AM Neutrophil > epithelial_immune.json
python3 "$selector" --immune --format modules > immune_modules.json
python3 "$selector" --immune --format gmt > immune_modules.gmt
~~~

- 完整 JSON 中 `by_celltype` 列出逐类型的 `genes`、`gene_info`、`modules`、`identity_module`、`expression_only` 和 `lineage`。只包含一个基础类型时仍可展示身份代理模块，但按原规则省略 celltype 身份栏。跨上皮和免疫选择保留请求顺序、`components`、全部归属和去重后的有序并集。
- `--immune` 导出全部基础类型。细分项在原字典的 `subsets` 内，按名称调用时投影到同一个 `by_celltype` 接口，并标明 `parent`。例如 `Macrophage` 一栏已经包含 AM、IM、损伤与功能程序。仅在目标明确分层时选择 `AM IM`。避免把父类、子类与状态当作彼此独立的组成分母。
- `--format modules` 输出可传给 `panels.modules_file` 的正向成员字典，`--format gmt` 按模块 ID、标签、正向成员输出。两种精简格式均不含单基因项、解释用反向标志或大类身份，使用时一并保留完整 JSON 以查解释及来源。不要把含元数据的完整 JSON 直接作为 `modules_file`。
- 逐类型以 `identity_module` 计算连续身份代理分数。身份和 UCell 栏可共用同一矩阵的相同分数。`negative_context` 是需核对的鉴别线索，不参与评分，也不是排除门。模块优先在相应父群内解释，绘图仍覆盖全部固定细胞。
- `provenance.sources` 按来源 ID 给出模型和证据定位。公开来源含资源链接，用户配方 `MAC_USER` 记录原始定义的 SHA-256。基因的 `sources`、模块的 `sources` 与补充的 `context_sources`、`lineage.sources` 分开记录。来源支持标志、过程或模型背景，手工组合是技能内的候选面板，未经原论文作为统一分类器验证。定向检索范围为 PubMed、Europe PMC 开放获取文献和期刊原文，更新于 2026-12-15。

## 基础类型、来源和身份程序

下表给出每类身份评分的完整正向成员。Gene 和 UCell 数包含公共项与附录，跨类型有重叠。进入 `by_celltype[名称].lineage` 查具体来源、证据边界和对应文献。

| 名称 | Gene / UCell | 身份程序 | 正向成员 | 主要来源与维持 |
|---|---|---|---|---|
| `Macrophage` 巨噬细胞 | 75 / 69 | `Mac_core` | Mertk、Fcgr1、Adgre1、Cd68、Mrc1、Lgmn、C1qa、Lpl、Marco、Axl | 肺泡与间质均有驻留细胞。胎肝单核细胞、早期卵黄囊谱系和成年血液单核细胞的贡献取决于位置、年龄和暴露。 |
| `Monocyte` 单核细胞 | 33 / 36 | `Mono_core` | Lyz2、Lst1、Csf1r、Ms4a7、Ccr2、Plac8 | 成年主要来自骨髓造血，经血液循环。经典型可向非经典型转化，入肺后可停留或向巨噬及抗原呈递样细胞分化。 |
| `Dendritic_cell` 树突细胞 | 40 / 32 | `DC_core` | Flt3、Zbtb46、Irf8、Cd74、H2-Ab1 | 成年 cDC 多来自骨髓 DC 前体，经血到肺分化。早期胎肺存在不同前体。pDC 的祖细胞路径有多种证据。 |
| `Neutrophil` 中性粒细胞 | 32 / 32 | `Neu_core` | Ly6g、Csf3r、Retnlg、Cxcr2、S100a8、S100a9 | 主要在骨髓完成粒细胞发育，血中循环、肺毛细血管滞留或炎症募集后进入组织和气腔。 |
| `Eosinophil` 嗜酸性粒细胞 | 19 / 23 | `Eos_core` | Epx、Prg2、Ccr3、Il5ra、Alox15、Siglecf | 骨髓前体产生并经血进入肺，组织停留和局部信号继续塑造成熟状态。 |
| `Basophil` 嗜碱性粒细胞 | 20 / 24 | `Bas_core` | Mcpt8、Prss34、Cd200r3、Hdc、Fcer1a | 以成年骨髓生成、血液循环补充为主。肺发育及炎症时可见局部适应。 |
| `Mast_cell` 肥大细胞 | 24 / 26 | `Mast_core` | Kit、Cpa3、Tpsb2、Tpsab1、Ms4a2、Hdc | 结缔组织型可胎内建立并局部维持，黏膜型在出生后受骨髓前体补充，过敏炎症时可扩大。 |
| `T_cell` T 细胞 | 61 / 41 | `T_core` | Cd3d、Cd3e、Cd3g、Cd247、Trac、Trbc1、Trbc2 | 造血祖细胞进入胸腺分化，成熟后经循环进入肺，部分在局部形成记忆或长期驻留。非常规 T 有不同发育波次。 |
| `B_cell` B 细胞 | 33 / 30 | `B_core` | Cd79a、Cd79b、Ms4a1、Cd19、Pax5、Ebf1 | 常规 B2 主要来自骨髓，外周成熟后进入肺。早期造血也能贡献 B 系。抗原应答后可出现记忆及局部分化。 |
| `Plasma_cell` 浆母细胞与浆细胞 | 20 / 24 | `Plasma_core` | Jchain、Mzb1、Sdc1、Prdm1、Xbp1、Derl3 | 由激活的 B 细胞经滤泡外或生发中心途径分化，局部生成与其他部位迁入均可能。 |
| `NK_cell` 自然杀伤细胞 | 24 / 25 | `NK_core` | Ncr1、Klrb1c、Klrd1、Klrk1、Eomes、Nkg7 | 常规 NK 主要由骨髓淋巴系前体产生，循环与肺内组织相关群体并存。 |
| `ILC` 辅助型先天淋巴细胞 | 36 / 30 | `ILC_core` | Il7r、Thy1、Id2、Rora、Icos | 淋巴系前体经不同发育波次播散和局部适应，成年期补充和组织维持比例依亚群而变。 |

### 细分入口

| 名称 | Gene / UCell | 身份程序 | 正向成员 | 父类和限定 |
|---|---|---|---|---|
| `AM` 肺泡巨噬细胞 | 42 / 57 | `AM_mature` | Pparg、Fabp4、Siglecf、Car4、Marco、Itgax、Ear1 | `Macrophage` 区分 Em-AM、Mo-AM 需示踪。Siglecf、CD11b、Spp1 和 Mmp12 随成熟与暴露变化。肺泡腔定位需空间或灌洗证据。 |
| `IM` 间质巨噬细胞 | 40 / 54 | `IM_core` | C1qa、C1qb、C1qc、Ms4a7、Fcrls、Maf、Stab1 | `Macrophage` 两大表型与 IM1/2/3 大致对应。NAM 有卵黄囊示踪支持，BAM 来源比例未定。空间亚群不能和表型重复计数。 |
| `Classical_monocyte` 经典单核细胞 | 20 / 28 | `Mono_classical` | Ly6c2、Ccr2、Vcan、Plac8、Fn1 | `Monocyte` 经典和过渡状态可连续。转录图谱不能证明已经外渗或最终分化方向。 |
| `Nonclassical_monocyte` 非经典单核细胞 | 20 / 24 | `Mono_nonclassical` | Nr4a1、Fcgr4、Cx3cr1、Treml4 | `Monocyte` CD64⁺ CD16.2⁺ 组织单核群向 IM 过渡的证据有限。需区分单核、IM 和血管内细胞。 |
| `cDC1` 常规树突细胞 1 型 | 22 / 25 | `DC_cDC1` | Xcr1、Clec9a、Batf3、Irf8、Cadm1、Itgae | `Dendritic_cell` Xcr1 低不能完全排除，尤其注意发育早期。与 CD8 T、pDC 区分。 |
| `cDC2` 常规树突细胞 2 型 | 24 / 27 | `DC_cDC2` | Sirpa、Irf4、Clec10a、Cd209a、Mgl2 | `Dendritic_cell` Sirpa 和 Itgam 与单核吞噬细胞共享。Fcgr1 高不能确认为单核来源。 |
| `pDC` 浆细胞样树突细胞 | 18 / 23 | `DC_pDC` | Siglech、Tcf4、Bst2、Ccr9、Grm8 | `Dendritic_cell` 不能依据 Bst2 或干扰素应答指定 pDC，需结合 Siglech、Tcf4 及排除 B 系等。 |
| `CD4_T` CD4 T 细胞 | 35 / 34 | `T_CD4` | Cd4、Cd40lg、Il7r、Tcf7 | `T_cell` Treg 是部分 CD4 T 的细分。Th1、Th2、Th17 与 Tfh 为候选程序，需在 CD4 T 内解释。 |
| `CD8_T` CD8 T 细胞 | 29 / 30 | `T_CD8` | Cd8a、Cd8b1、Trac、Cd3d | `T_cell` 先排除 NK、DC 等。细胞毒和组织滞留分别评估，不能仅凭 Cd69 标为 TRM。 |
| `Treg` 调节性 T 细胞 | 20 / 27 | `T_Treg` | Foxp3、Il2ra、Ctla4、Ikzf2、Tnfrsf18 | `T_cell` Foxp3 联合其他调节因子判读。Helios、Areg 单独不能确定起源或抑制功能。 |
| `GammaDelta_T` γδ T 细胞 | 22 / 26 | `T_gamma_delta` | Trdc、Trgc1、Trgc2 | `T_cell` 依据 TCR γδ 锚点及效应程序分层。IL-17 表达和保护或损伤方向不能简单等同。 |
| `NKT_like` 先天样 T 细胞候选 | 23 / 24 | `T_innate_like` | Zbtb16、Xcl1、Klrb1b、Klrk1、Cd3e | `T_cell` 此分数不区分 iNKT 与 MAIT。核查双细胞、TCR 和特异性四聚体，缺少验证时保留候选。 |
| `ILC1_like` 1 型 ILC 候选 | 16 / 21 | `ILC1_program` | Tbx21、Itga1、Cxcr6、Il7r、Ncr1 | `ILC` 小鼠肺稀有，需与常规和驻留 NK、T 细胞区分。RNA 证据有限时保留 NK/ILC1 未分辨。 |
| `ILC2` 2 型 ILC | 21 / 25 | `ILC2_core` | Gata3、Rora、Il1rl1、Il7r、Icos、Klrg1 | `ILC` 与 Th2、Treg、肥大细胞交叉，ST2 与 Il18r1 随阶段变化。 |
| `ILC3` 3 型 ILC | 17 / 22 | `ILC3_core` | Rorc、Il7r、Il23r、Ccr6 | `ILC` 与 Th17、γδT17 和 MAIT17 区分。Rorc 或 Il22 单独不能证明身份或血管外常驻。 |

### 结合解剖、谱系和细胞状态阅读

- **肺泡与间质**　年轻稳态 AM 主要由胎儿单核细胞建立，AT2 来源 GM-CSF、PPARγ 和 TGF-β 参与。成年单核细胞可补充 AM 并长期留存。IM 有早期胚胎贡献及成年回补，更新与暴露相关。CD206 高组约对应 IM1/IM2，低组约对应 IM3。NAM 的卵黄囊谱系证据限原文定义的神经气道群，BAM 的来源比例尚未明确。两者与 IM 表型重叠，均需空间证据。[AM 发育](https://pubmed.ncbi.nlm.nih.gov/24043763/) · [IM 示踪](https://pubmed.ncbi.nlm.nih.gov/31481690/) · [NAM](https://pubmed.ncbi.nlm.nih.gov/32220976/) · [BAM](https://pubmed.ncbi.nlm.nih.gov/36173678/)
- **募集与长期驻留**　`Mac_transitional`、`Mono_tissue_like` 和 `Mac_injury` 支持单核样或损伤状态。联合 `AM_mature`、`IM_core` 与时间、组织位置提出 Mo-AM 或 Mo-IM 候选。博来霉素模型的 Mac0 核心为 Spp1、Fn1、Lpl。烟雾可使不同来源 AM 同时上调 Spp1、Mmp12、Gpnmb 和 CD11b。不能以此、Ms4a3 当前 RNA 或拟时序指定来源或必经路径。[回补](https://pubmed.ncbi.nlm.nih.gov/36928411/) · [Mac0](https://pubmed.ncbi.nlm.nih.gov/41535251/) · [烟雾示踪](https://pubmed.ncbi.nlm.nih.gov/43073484/)
- **DC 与单核吞噬细胞**　CD74/MHC II 同见于 B 和 IM。结合 DC 核心、cDC1、cDC2、pDC、`DC_migration`、`DC_inflammatory` 和单核/巨噬背景看。迁移和成熟是跨亚群状态。炎性 cDC2 可表达 Fcgr1，不能只凭 CD64 认定 MoDC。pDC 的发育路径仍有不同示踪证据。[炎性 cDC2](https://pubmed.ncbi.nlm.nih.gov/32392463/) · [共享克隆前体](https://pubmed.ncbi.nlm.nih.gov/35180378/) · [淋巴系贡献](https://pubmed.ncbi.nlm.nih.gov/31213723/)
- **粒细胞和肥大细胞**　S100a8/9 与单核细胞共享，Siglecf 与 AM 共享。嗜酸细胞在部分建库中容易漏检。嗜碱与肥大细胞共享 Hdc、Cpa3 和 FcεRI，可比较 Mcpt8/Prss34 和 Kit/Mcpt4/Tpsb2，诱导型肥大细胞也可表达 Mcpt8。[嗜酸细胞指南](https://pubmed.ncbi.nlm.nih.gov/42033750/) · [肺肥大细胞](https://pubmed.ncbi.nlm.nih.gov/32946563/)
- **淋巴细胞**　先查 TCR、B 系和细胞毒背景。Nkg7 高不能区分 NK 与细胞毒 T。γδ T 需同时核对 Trdc 和 γ 常数区。NKT 样与 MAIT 不能仅凭共表达拆分，必要时结合相应 TCR 或四聚体。ILC 要检查 TCR 掉落与 NK、肥大细胞混入。B 细胞结合 Pax5、Ms4a1 与分泌装置确认浆细胞，Ig 单独高表达需排查环境 RNA。[先天样 T](https://pubmed.ncbi.nlm.nih.gov/32868763/) · [ILC2](https://pubmed.ncbi.nlm.nih.gov/31816636/) · [浆细胞](https://pubmed.ncbi.nlm.nih.gov/25894659/)
- **取材**　肺组织消化会回收血管内白细胞，血液、肺实质和灌洗液的组成不可直接合并。肺血管内也有 ILC3，CD69 或单时间点 RNA 不能证明组织驻留。血管内排除、空间和命运示踪证据分别回答不同问题。[血管内标记](https://pubmed.ncbi.nlm.nih.gov/24385150/) · [肺血管 ILC3](https://pubmed.ncbi.nlm.nih.gov/40253407/)

## 重点过程和实际集合 ID

| 问题与建议 | 程序或单项（单基因只看表达） | 证据 |
|---|---|---|
| **肺泡稳态及表活脂质**　先看 AM 分化、脂质外排和溶酶体处理。联合查看 Pparg、Abcg1、Pla2g15 与 Csf2ra。AT2 提供的 Csf2 需在配对的上皮群核对。 | `AM_mature`、`AM_lipid`、`Mac_CSF2R`、`HALLMARK_CHOLESTEROL_HOMEOSTASIS`、`HALLMARK_FATTY_ACID_METABOLISM` | [24043763](https://pubmed.ncbi.nlm.nih.gov/24043763/) · [34431978](https://pubmed.ncbi.nlm.nih.gov/34431978/) · [25263125](https://pubmed.ncbi.nlm.nih.gov/25263125/) · [20064973](https://pubmed.ncbi.nlm.nih.gov/20064973/) · [15294901](https://pubmed.ncbi.nlm.nih.gov/15294901/) |
| **间质异质性与免疫调节**　在巨噬细胞内对照 Folr2 高与 MHC II 高群。NAM、BAM 需成像定位。将 Il10 配体、感知装置及细胞来源分开。 | `IM_core`、`IM_Folr2`、`IM_MHCII`、`IM_NAM_like`、`IM_BAM_like`、`IM_chemokines`、`IM_IL10`、`IL10_sensing` | [31481690](https://pubmed.ncbi.nlm.nih.gov/31481690/) · [42358977](https://pubmed.ncbi.nlm.nih.gov/42358977/) · [32220976](https://pubmed.ncbi.nlm.nih.gov/32220976/) · [36173678](https://pubmed.ncbi.nlm.nih.gov/36173678/) · [40306274](https://pubmed.ncbi.nlm.nih.gov/40306274/) |
| **单核募集与补位**　分开观察 Ccl2/Ccl7 产生群、Ccr2 受体、经典/巡逻单核和趋向 AM/IM 的过渡表达，不能由连续得分计算迁移率。 | `Mono_classical`、`Mono_nonclassical`、`Mono_tissue_like`、`Mac_transitional`、`Mac_CCL`、`Mono_CCR2`、`GOBP_MONOCYTE_CHEMOTAXIS` | [36928411](https://pubmed.ncbi.nlm.nih.gov/36928411/) · [31481690](https://pubmed.ncbi.nlm.nih.gov/31481690/) · [43073398](https://pubmed.ncbi.nlm.nih.gov/43073398/) |
| **损伤与基质重塑**　联合比较 Spp1、Gpnmb、Fn1、Lpl、Trem2 和基质蛋白酶。损伤程序可跨发育来源及疾病模型。 | `Mac_injury`、`Mac_Trem2`、`Mac_matrix`、`HALLMARK_TGF_BETA_SIGNALING` | [38348034](https://pubmed.ncbi.nlm.nih.gov/38348034/) · [43073484](https://pubmed.ncbi.nlm.nih.gov/43073484/) · [39509324](https://pubmed.ncbi.nlm.nih.gov/39509324/) · [41535251](https://pubmed.ncbi.nlm.nih.gov/41535251/) · [39971937](https://pubmed.ncbi.nlm.nih.gov/39971937/) |
| **吞噬、凋亡细胞清除与吞噬体成熟**　先区分被吞噬细胞和吞噬细胞，再看 Mertk、Axl、Cd36 与 Rubcn。RNA 不测量清除能力或 LC3 相关吞噬通量。 | `GOBP_APOPTOTIC_CELL_CLEARANCE`、`GOBP_PHAGOCYTOSIS_ENGULFMENT`、`GOBP_PHAGOSOME_MATURATION`、`Mac_Rubcn`、`HALLMARK_APOPTOSIS` | [19264974](https://pubmed.ncbi.nlm.nih.gov/19264974/) · [34852704](https://pubmed.ncbi.nlm.nih.gov/34852704/) |
| **先天炎症、IL-1 与 NLRP3**　区分髓系炎性输出、NF-κB 应答和复合物装配。Gsdmd、Nlrp3 与 Il1b RNA 不能证明裂解、焦亡或成熟 IL-1β 释放。 | `Myeloid_inflam`、`GOBP_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY`、`GOBP_INTERLEUKIN_1_MEDIATED_SIGNALING_PATHWAY`、`GOBP_NLRP3_INFLAMMASOME_COMPLEX_ASSEMBLY`、`HALLMARK_TNFA_SIGNALING_VIA_NFKB`、`HALLMARK_INFLAMMATORY_RESPONSE`、`HALLMARK_IL6_JAK_STAT3_SIGNALING`、`HALLMARK_COMPLEMENT` | [36045672](https://pubmed.ncbi.nlm.nih.gov/36045672/) · [41445736](https://pubmed.ncbi.nlm.nih.gov/41445736/) · [38348034](https://pubmed.ncbi.nlm.nih.gov/38348034/) |
| **氧化应激与线粒体**　分别查看氧化酶装置、抗氧化响应、能量代谢和线粒体自噬，控制线粒体比例与测序深度。不能直接推断氧爆发、耗氧、代谢通量或膜电位。 | `Myeloid_NOX2`、`Oxidative_NRF2`、`HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY`、`HALLMARK_HYPOXIA`、`HALLMARK_GLYCOLYSIS`、`HALLMARK_OXIDATIVE_PHOSPHORYLATION`、`GOBP_MITOPHAGY`、`HALLMARK_MTORC1_SIGNALING`、`HALLMARK_XENOBIOTIC_METABOLISM` | [21490276](https://pubmed.ncbi.nlm.nih.gov/21490276/) · [NOX2](https://reactome.org/content/detail/R-HSA-5668629) · [NRFPROG](https://reactome.org/content/detail/R-HSA-9818027) |
| **中性粒募集与颗粒程序**　在 CXCL–CXCR2 轴分开看产生端和接收端。颗粒合成、释放与 NET 形成各需独立证据，Padi4 只看单基因。 | `Myeloid_CXC`、`GOBP_NEUTROPHIL_CHEMOTAXIS`、`Neu_early`、`Neu_secondary`、`Neu_mature`、`Neu_inflam`、`GOBP_NEUTROPHIL_DEGRANULATION`、`Neu_PAD4` | [38348034](https://pubmed.ncbi.nlm.nih.gov/38348034/) · [32719519](https://pubmed.ncbi.nlm.nih.gov/32719519/) · [32027864](https://pubmed.ncbi.nlm.nih.gov/32027864/) · [30993117](https://pubmed.ncbi.nlm.nih.gov/30993117/) |
| **嗜酸粒细胞与二型炎症**　Il5 与 Il5ra 分开查，区分 AM 共享的 Siglecf。Ctsl 在特定弹性蛋白酶模型有功能证据，不能直接套用烟雾模型。 | `Eos_core`、`Eos_granules`、`GOBP_EOSINOPHIL_CHEMOTAXIS`、`Eos_CTSL`、`ILC_IL5`、`REACTOME_INTERLEUKIN_4_AND_INTERLEUKIN_13_SIGNALING` | [37816708](https://pubmed.ncbi.nlm.nih.gov/37816708/) · [41514064](https://pubmed.ncbi.nlm.nih.gov/41514064/) · [42033750](https://pubmed.ncbi.nlm.nih.gov/42033750/) |
| **肥大与嗜碱细胞效应**　区分结缔组织和黏膜型，检查 IgE 受体、组胺和白三烯分支。表达不能指示实际脱颗粒量。 | `Mast_CT`、`Mast_mucosal`、`Bas_core`、`FcER_core`、`Histamine_Hdc`、`GOBP_REGULATION_OF_MAST_CELL_DEGRANULATION`、`GOBP_LEUKOTRIENE_BIOSYNTHETIC_PROCESS`、`REACTOME_FC_EPSILON_RECEPTOR_FCERI_SIGNALING` | [32946563](https://pubmed.ncbi.nlm.nih.gov/32946563/) · [37462672](https://pubmed.ncbi.nlm.nih.gov/37462672/) · [38567293](https://pubmed.ncbi.nlm.nih.gov/38567293/) |
| **抗原加工、DC 成熟及迁移**　分别看交叉呈递与 MHC II 程序。迁移成熟及单核样炎性状态可跨 cDC 亚型。 | `APC_MHCII`、`REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION`、`REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION`、`DC_cDC1`、`DC_cDC2`、`DC_migration`、`DC_inflammatory`、`DC_pDC` | [37251386](https://pubmed.ncbi.nlm.nih.gov/37251386/) · [32392463](https://pubmed.ncbi.nlm.nih.gov/32392463/) · [32269339](https://pubmed.ncbi.nlm.nih.gov/32269339/) |
| **干扰素应答**　对照短 ISG 与两类 Hallmark。多个细胞类型可同步应答，IFN 相关评分不能确定细胞因子来源。 | `ISG_short`、`HALLMARK_INTERFERON_ALPHA_RESPONSE`、`HALLMARK_INTERFERON_GAMMA_RESPONSE`、`NK_IFNG` | [41445736](https://pubmed.ncbi.nlm.nih.gov/41445736/) · [32719519](https://pubmed.ncbi.nlm.nih.gov/32719519/) · [39269281](https://pubmed.ncbi.nlm.nih.gov/39269281/) |
| **辅助 T、γδT17 与 IL-17 应答**　先分别确认 CD4 αβ T、γδ T 与 ILC，再看 IL-17 产生和受体端应答。特定烟雾模型中 γδT17 有组织保护证据，不能把高分预设为致损。 | `T_Th1`、`T_Th2`、`T_Th17`、`T_gamma_delta`、`T_gd17`、`T_IL17A`、`GOBP_RESPONSE_TO_INTERLEUKIN_17`、`GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY` | [41360788](https://pubmed.ncbi.nlm.nih.gov/41360788/) · [32038664](https://pubmed.ncbi.nlm.nih.gov/32038664/) · [26300430](https://pubmed.ncbi.nlm.nih.gov/26300430/) |
| **T 细胞记忆、共抑制与 Treg 修复**　联合初始、滞留、共抑制及 Treg 身份。Pdcd1 或 Tox 表达不能确诊耗竭。Areg 也可来自 ILC 或上皮。 | `T_naive`、`T_retention`、`T_checkpoint`、`T_Treg`、`Treg_repair`、`Repair_AREG`、`HALLMARK_IL2_STAT5_SIGNALING` | [30899267](https://pubmed.ncbi.nlm.nih.gov/30899267/) · [22896631](https://pubmed.ncbi.nlm.nih.gov/22896631/) · [29899446](https://pubmed.ncbi.nlm.nih.gov/29899446/) · [31207603](https://pubmed.ncbi.nlm.nih.gov/31207603/) · [39386607](https://pubmed.ncbi.nlm.nih.gov/39386607/) |
| **NK、CD8 与 DC 协作**　区分细胞毒装备和细胞身份。IL-15 反式呈递及真实杀伤需要正交验证，NKT 样评分必须先确认 TCR。 | `NK_core`、`NK_effector`、`DC_IL15`、`DC_IL15RA`、`Cytotoxicity`、`T_CD8`、`T_innate_like`、`GOBP_T_CELL_MEDIATED_CYTOTOXICITY` | [20228194](https://pubmed.ncbi.nlm.nih.gov/20228194/) · [29676596](https://pubmed.ncbi.nlm.nih.gov/29676596/) · [32868763](https://pubmed.ncbi.nlm.nih.gov/32868763/) |
| **ILC 与上皮警报信号**　先排除其他淋巴系和髓系，结合 IL-33/ST2、ILC2 效应和 ILC3 区室差异。Ncr1 阳性 ILC 需与 NK 复核。 | `ILC1_program`、`ILC2_core`、`ILC2_effector`、`ILC3_core`、`ILC_IL22`、`IL33_ST2`、`GOBP_INTERLEUKIN_33_MEDIATED_SIGNALING_PATHWAY` | [31816636](https://pubmed.ncbi.nlm.nih.gov/31816636/) · [31128962](https://pubmed.ncbi.nlm.nih.gov/31128962/) · [40253407](https://pubmed.ncbi.nlm.nih.gov/40253407/) · [42307017](https://pubmed.ncbi.nlm.nih.gov/42307017/) |
| **B 细胞、滤泡及三级淋巴结构**　分开考察 CXCL13、BAFF、Tfh、GC B 与趋化。iBALT/TLS 的形成和成熟需空间组织学，免疫子集可能漏掉基质信号。 | `TLS_signals`、`Mac_CXCL13`、`BAFF_ligand`、`BAFF_receptor`、`T_Tfh`、`B_naive`、`B_GC`、`B_memory`、`GOBP_LYMPHOCYTE_CHEMOTAXIS`、`GOBP_GERMINAL_CENTER_FORMATION`、`GOBP_B_CELL_RECEPTOR_SIGNALING_PATHWAY` | [23742729](https://pubmed.ncbi.nlm.nih.gov/23742729/) · [28039405](https://pubmed.ncbi.nlm.nih.gov/28039405/) · [32849550](https://pubmed.ncbi.nlm.nih.gov/32849550/) · [20811344](https://pubmed.ncbi.nlm.nih.gov/20811344/) · [21666689](https://pubmed.ncbi.nlm.nih.gov/21666689/) |
| **浆细胞与抗体分泌**　联合分泌装置和 B 系标志的相对变化，单独核查 Ig 环境 RNA、增殖和类别转换证据。 | `Plasma_core`、`B_secretion`、`B_IgA`、`GOBP_IMMUNOGLOBULIN_PRODUCTION`、`HALLMARK_PROTEIN_SECRETION`、`HALLMARK_UNFOLDED_PROTEIN_RESPONSE` | [25894659](https://pubmed.ncbi.nlm.nih.gov/25894659/) · [30257949](https://pubmed.ncbi.nlm.nih.gov/30257949/) · [40139187](https://pubmed.ncbi.nlm.nih.gov/40139187/) |
| **增殖、解离应激与损伤背景**　按样本与细胞类型对照。增殖不等于发育起源，p53 或周期下降不证明衰老。 | `Cell_cycle`、`HALLMARK_E2F_TARGETS`、`HALLMARK_G2M_CHECKPOINT`、`HALLMARK_P53_PATHWAY`、`IEG`、`Heat_shock` | [43073398](https://pubmed.ncbi.nlm.nih.gov/43073398/) · [41445736](https://pubmed.ncbi.nlm.nih.gov/41445736/) · [DENISENKO2020](https://doi.org/10.1186/s13059-020-02048-6) · [OFLANAGAN2019](https://doi.org/10.1186/s13059-019-1830-0) |

16 个全类型共用模块包括 `Cell_cycle`、`ISG_short`、`Oxidative_NRF2`、`IEG`、`Heat_shock` 及对应的细胞周期、IFN、炎症、ROS、缺氧、糖酵解、氧化磷酸化等 Hallmark。先看样本、细胞深度、核糖体/线粒体比例与解离应激，再区分组成变化与同类型内的程序变化。若研究条件效应，以独立动物为单位，避免把同一只鼠的细胞当作重复。身份标志不能同时充当独立的保留验证集。

## 成员、缺项和适用范围

先按物种和注释版本精确匹配，记录每个模块的请求成员、命中、缺失和别名依据。不要将 `Siglec5` 自动替换为 `Siglecf`，在 org.Mm.eg.db 3.22.0 中它也可指向 Siglece。单类导出的 `provenance.symbol_notes` 列出旧图谱核对过的别名示例，[混选时按预设查看](panels-and-plots.md#按当前对象选择面板)。选择器不会自动修改表达矩阵。保留实测全零。按交集评分时少于 2 个成员记 NA，单个关键基因缺失时另列解释限制。

下表保留原 124 个模块的检查结果。新增 11 组已核对 GRCm39 2024-A 注释，33 个不同成员均可匹配。尚未在下列三套表达数据上重测新增模块。

| 检查对象 | Gene 精确匹配 → 核对别名后 | 满足最少 2 成员的模块 | 解释 |
|---|---:|---:|---|
| Cell Ranger GRCm39 2024-A | 240 → 240 | 124 / 124 | 仅查注释。77 组人工整理成员及解释用基因可匹配。完整通路有 42 个不同符号未匹配，原集合保留。 |
| [LungMAP CellRef v1.1](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) | 231 → 237 | 124 / 124 | 15,621 个 Immune 行，含 91 个原标注为巨核/血小板的参考行。发育图谱，缺 Siglecf、Trdc、Ighd。γδ 模块只剩两条 γ 常数区，不能证实 γδ 身份。 |
| [Tabula Muris Senis Droplet Lung](https://doi.org/10.6084/m9.figshare.12654728.v1) | 224 → 229 | 123 / 124 | 19,209 个免疫标签细胞。T_gamma_delta 无足够成员，保留 NA。原 Myeloid Dendritic Type 1/2 编号与 Xcr1/Clec9a 和 Cd209a/Sirpa 分布不按同号对应。 |
| [Tabula Muris 2018](https://pubmed.ncbi.nlm.nih.gov/30283141/) 肺聚合参考 | 224 → 229 | 123 / 124 | 5,404 个细胞派生 71 个聚合列，仅作粗略对照，不能作为 71 只动物。 |

实测使用 R 4.5.3、UCell 2.14.0、maxRank 1500、平均并列秩、无平滑、各参考完整特征空间。CellRef 用 X，按 DataID 核对。Senis 取 raw.X，按每细胞 1 万归一化后 log1p，并按 mouse.id 核对。两者均先在标签和样本编号内求均值，再对有该标签的编号等权。部分编号为混池。AM、IM、单核的组合信号可提供参照，MHC II 高 IM 和 BAM 样模块在 DC 中也可很高，NKT 样需先核查 TCR。身份标签和入选标志可能共享知识，检查只反映覆盖和表型一致性，不能视为分类准确率、机制或独立验证。

[Hu 等公开的肺嗜酸粒细胞](https://doi.org/10.6084/m9.figshare.29816303.v1) Fig4a_sc_lung.rds 中 1,195 个细胞均为同一批次的 Eosinophil。RNA counts > 0 的检出率为 Epx 1.2%、Prg2 24.4%、Ccr3 56.6%、Alox15 50.0%，六个核心成员至少检出一个为 981/1195。该资料只检查检出，不能估计其他细胞中的假阳性。

## 数据库与许可

47 组保留 Mouse MSigDB 2026.1.Mm 完整命名成员，包括 22 个 MH、21 个 M5 GO:BP、4 个 M2 CP:REACTOME。与 Broad 原始 GMT 按成员集合逐一核对，URL 与 SHA-256 位于 `provenance.gene_set_release.verified_releases`。总库哈希对应 msigdbr 26.1.1 本地全库压缩导出。官方集合按正向成员读入，可能包含生物学上的抑制因子，不能从高分推导净激活。原有 77 组候选标志与表达程序含继承的即时应答和热休克技术背景。另有 11 组用户配方的同源投影，来源及映射独立登记。代谢候选核对了 `lung-metabolic-gene-sets` v1.0 的 IMM_001–005、IMM_014 和 RESP_001，使用时不依赖另一个技能。

Mouse MSigDB 版权归 Broad Institute, Inc.、Massachusetts Institute of Technology 和 Regents of the University of California。保留原 ID 和成员，本面板新增选择、标签和说明。[MSigDB 条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [GSEA](https://pubmed.ncbi.nlm.nih.gov/16199517/) · [Hallmark](https://pubmed.ncbi.nlm.nih.gov/26771021/) · [Mouse MSigDB](https://pubmed.ncbi.nlm.nih.gov/37704782/) · [GO](https://pubmed.ncbi.nlm.nih.gov/41413728/) · [Reactome](https://pubmed.ncbi.nlm.nih.gov/41251150/)
