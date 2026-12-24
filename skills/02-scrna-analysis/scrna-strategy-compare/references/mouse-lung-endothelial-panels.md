# 小鼠肺内皮细胞面板

[内置字典](../assets/mouse_lung_endothelial.json) · [选择器](../scripts/select_mouse_lung_panels.py) · [评分规则](panels-and-plots.md) · [上皮](mouse-lung-epithelial-panels.md) · [免疫](mouse-lung-immune-panels.md) · [基质](mouse-lung-stromal-panels.md)

`mouse_lung_endothelial` 配套 5 个基础类型、2 个可选子入口、116 个展示基因、73 个多基因 UCell 模块和 26 个仅看表达的单基因项。单基因项已计入展示基因。四套预设共享 7 组 cellclass 身份参考。

## 判读顺序

1. 先用 Pecam1、Cdh5、Erg、Esam 等联合确认内皮。血管与淋巴分开后，再区分动脉、静脉和两类毛细血管。aCap 对应 CAP2，gCap 对应 CAP1。Car4 可来自肺泡巨噬细胞，Lyve1 可来自间质巨噬细胞，Pdpn 也标记 AT1。

2. 小鼠静脉需区分肺循环与体循环。体循环静脉内皮在小鼠主支气管附近稀少，不能从人肺分布推定小鼠远端样本的比例。第三方图谱若只给一个静脉标签，不可用作两个子型的独立真值。

3. 烟雾研究建议先在同一血管床内比较连接、脂质应激、毛细血管修复和内皮死亡，再单独检查淋巴内皮凝血、运输及炎症反应。EC_iCAP_like、EC_EndMT_like 和 EC_LEC_valve 均为候选程序，不能证明细胞转分化或瓣膜结构。

## 提取

从任务目录执行，`SCRNA_COMPARE_DIR` 指向本技能目录。先核实物种、肺组织和对象层级。保留项目已有定义，按需补入信号。

~~~bash
selector="$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py"
python3 "$selector" --list
python3 "$selector" --endothelial > endothelial_definitions.json
python3 "$selector" Arterial_EC Venous_EC LEC > endothelial_example_1.json
python3 "$selector" aCap gCap > endothelial_example_2.json
python3 "$selector" Pulmonary_venous_EC Systemic_venous_EC > endothelial_example_3.json
python3 "$selector" --endothelial --format modules > endothelial_modules.json
python3 "$selector" --endothelial --format gmt > endothelial.gmt
python3 "$selector" --stromal --endothelial > structural.json
python3 "$selector" AT2 AM Alveolar_fibroblast aCap > mixed.json
~~~

选择器按请求顺序返回规范类型。整类参数只展开基础入口，父类已含子类信号。按名称选子类时，`by_celltype` 返回独立清单、`parent` 和从父类继承的 `gene_info`。原始字典的 `aliases`、`subsets` 供查找全部可选项。

可用别名包括 `aCap` → `Aerocyte_capillary_EC`、`CAP2` → `Aerocyte_capillary_EC`、`gCap` → `General_capillary_EC`、`CAP1` → `General_capillary_EC`、`LEC` → `Lymphatic_EC`、`Pulmonary_vein_EC` → `Pulmonary_venous_EC`、`Systemic_vein_EC` → `Systemic_venous_EC`。不要把别名、父子群和状态相加计数。

取 `--format modules` 的结果写入 `panels.modules_file`，GMT 也只包含评分用正向成员。保留完整 JSON 查询来源、基因、单基因说明及鉴别背景。`negative_context` 不作减分或排除门。单一基础类型内仍按技能规则省略 celltype 身份栏，不改变固定细胞集。

## 基础类型、来源与边界

| 入口及身份模块 | 完整正向成员 | 来源与定位 | 判读限制与证据 |
|---|---|---|---|
| **动脉内皮细胞** `Arterial_EC`，`EC_arterial` | Gja5、Gja4、Efnb2、Bmx、Cxcl12、Dkk2、Dll4 | 心肺共同祖细胞可贡献近端血管内皮。肺动脉至远端细动脉存在血管口径和区域相关内皮程序，部分动脉内皮表达 Cxcl12。 | 不要把 P3 动脉梯度直接当作成年肺固定亚群。Sox17、Dll4 与血管生长程序交叉，需结合 Gja5、Bmx、Efnb2 和血管定位。 [23873040](https://pubmed.ncbi.nlm.nih.gov/23873040/) [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [36239312](https://pubmed.ncbi.nlm.nih.gov/36239312/) [41542612](https://pubmed.ncbi.nlm.nih.gov/41542612/) [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [24153254](https://pubmed.ncbi.nlm.nih.gov/24153254/) |
| **静脉内皮细胞** `Venous_EC`，`EC_venous` | Nr2f2、Vwf、Selp、Ackr1、Prss23 | 发育期肺血管丛建立静脉回流。成年肺存在肺循环静脉内皮和少量体循环支气管静脉相关内皮。Slc6a2 示踪显示特定损伤后肺静脉内皮可贡献邻近毛细血管修复。 | 两种静脉来源和分布不可互换。Vwf、Ackr1、Selp 等需配合分支标志，在远端肺样本中尤其防止误报体循环群。 [35042002](https://pubmed.ncbi.nlm.nih.gov/35042002/) [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [41542612](https://pubmed.ncbi.nlm.nih.gov/41542612/) |
| **气体交换型毛细血管内皮（aCap / CAP2）** `Aerocyte_capillary_EC`，`EC_aCap` | Car4、Apln、Ednrb、Tbx2、Fibin、Chst1、Emp2 | 晚期胎肺至围生期毛细血管内皮发生特化，与 AT1 邻近，受局部 VEGFA 支持。成年在特定模型下可由 gCap 或肺静脉标记后代补充。 | Apln 在修复性 gCap 也可上调，Hpgd 在两类毛细血管均可检出。Car4 需排除巨噬细胞，不能由混合信号推断分化方向。 [33057196](https://pubmed.ncbi.nlm.nih.gov/33057196/) [32059772](https://pubmed.ncbi.nlm.nih.gov/32059772/) [34927678](https://pubmed.ncbi.nlm.nih.gov/34927678/) [36220570](https://pubmed.ncbi.nlm.nih.gov/36220570/) [40845320](https://pubmed.ncbi.nlm.nih.gov/40845320/) [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [37078698](https://pubmed.ncbi.nlm.nih.gov/37078698/) |
| **一般型毛细血管内皮（gCap / CAP1）** `General_capillary_EC`，`EC_gCap` | Gpihbp1、Aplnr、Kit、Plvap、Wfdc1、Sema3c、Cd36 | 发育期毛细血管内皮产生的广泛群体。成年可自我更新，并在稳态及损伤后参与毛细血管床补充，某些模型出现向 aCap 分化的示踪证据。 | 仅部分细胞在指定条件具有祖细胞功能。勿把所有 Kit 或 Aplnr 阳性细胞定义为干细胞。iCAP 样程序需同日龄和同血管床对照。 [33057196](https://pubmed.ncbi.nlm.nih.gov/33057196/) [34927678](https://pubmed.ncbi.nlm.nih.gov/34927678/) [37078698](https://pubmed.ncbi.nlm.nih.gov/37078698/) [37233732](https://pubmed.ncbi.nlm.nih.gov/37233732/) [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [39818203](https://pubmed.ncbi.nlm.nih.gov/39818203/) [42389786](https://pubmed.ncbi.nlm.nih.gov/42389786/) |
| **淋巴内皮细胞** `Lymphatic_EC`，`EC_lymphatic` | Prox1、Flt4、Ccl21a、Lyve1、Mmrn1、Reln、Nrp2 | 小鼠肺气道和大血管附近淋巴管有 Pax3 标记的旁轴中胚层贡献。经典胚胎静脉出芽与较新 Etv2、Prox1 阳性前体直接指定模型均有证据，层级及时间窗不同。 | 现有研究不能确定成年肺各种发育路径的比例。Lyve1 与间质巨噬细胞共享，Pdpn 也标记 AT1。瓣膜和集合管信号仅作探索。 [31130354](https://pubmed.ncbi.nlm.nih.gov/31130354/) [39747454](https://pubmed.ncbi.nlm.nih.gov/39747454/) [17908929](https://pubmed.ncbi.nlm.nih.gov/17908929/) [20932899](https://pubmed.ncbi.nlm.nih.gov/20932899/) [14634646](https://pubmed.ncbi.nlm.nih.gov/14634646/) [38343832](https://pubmed.ncbi.nlm.nih.gov/38343832/) |

## 可选细分入口、来源与边界

| 入口及身份模块 | 完整正向成员 | 来源与定位 | 判读限制与证据 |
|---|---|---|---|
| **肺循环静脉内皮** `Pulmonary_venous_EC`，父类 `Venous_EC`，`EC_pulmonary_venous` | Slc6a2、Car8、Cpe、Ptgs1、Nr2f2、Fgl2 | 位于肺静脉回流系统。Slc6a2 诱导示踪支持其在流感或高氧损伤后向邻近毛细血管床扩增和贡献后代。 | Slc6a2 及该组合在损伤相关体循环静脉中也可升高。结合体循环对照和解剖位置，证据不足时保留 Venous_EC。RNA 不能证明静脉来源。 [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [35042002](https://pubmed.ncbi.nlm.nih.gov/35042002/) [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) [TRUCHIDATA](https://zenodo.org/records/10838993) |
| **体循环静脉内皮** `Systemic_venous_EC`，父类 `Venous_EC`，`EC_systemic_venous` | Col15a1、Vwa1、Ackr1、Selp | 对应支气管体循环相关静脉内皮表型。Schupp 等在小鼠肺整合数据中识别 117 个该型细胞，约占内皮 0.5%，多与主支气管区域相关。 | 先排除淋巴内皮及成纤维混入。在静脉内确认 Col15a1、Vwa1 与 Ackr1、Selp 共现，对照损伤相关的 sCap 样程序并核对位置。远端切块可缺失该群，独立胚胎来源尚不明确。 [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) [TRUCHIDATA](https://zenodo.org/records/10838993) |

## 研究问题和对应基因集

在同一类型、同一时间窗内比较。完整成员与鉴别标志见字典中的 `modules`。下表标注「表达」的项目在 `expression_only` 中查询，不能作为单基因 UCell。

| 问题与证据背景 | 模块 ID 与单基因 |
|---|---|
| **动静脉分区和远端动脉**　比较 Gja5、Bmx、Efnb2 与 Nr2f2、Slc6a2。Cxcl12 相关细动脉模式先按发育阶段分层，Sox17 和 Dll4 有跨群表达，需血管定位。 [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [36239312](https://pubmed.ncbi.nlm.nih.gov/36239312/) [41542612](https://pubmed.ncbi.nlm.nih.gov/41542612/) [24153254](https://pubmed.ncbi.nlm.nih.gov/24153254/) [42093597](https://pubmed.ncbi.nlm.nih.gov/42093597/) | `EC_arterial` `EC_arteriole` `EC_venous` `EC_Notch` `REACTOME_SIGNALING_BY_NOTCH`。表达 `Cxcl12` |
| **肺循环和体循环静脉**　Slc6a2、Car8、Cpe 是肺静脉线索，在损伤模型可与体循环静脉重叠。结合 Col15a1、Vwa1 及 Ackr1、Selp，在静脉背景核查位置。远端肺可缺主支气管。 [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [42428584](https://pubmed.ncbi.nlm.nih.gov/42428584/) [ADULTFILE](https://cellxgene.cziscience.com/collections/606dc65c-ebd8-4f93-ac86-d0789c04863f) [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) [TRUCHIDATA](https://zenodo.org/records/10838993) | `EC_venous` `EC_pulmonary_venous` `EC_systemic_venous` `EC_systemic_context`。表达 `Slc6a2`、`Col15a1`、`Vwa1`、`Ackr1` |
| **体循环标志重叠与损伤相关毛细血管**　小鼠博来霉素研究中，部分毛细血管同时表达 Col15a1、Vwa1 和 Aplnr 等基因。以静脉程序 Ackr1、Selp 和内皮空间定位对照。Ebf1 与 Tshz2 也见于淋巴内皮，扩展分数不能直接命名静脉。 [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) [ATLASSTRUCT](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) [ADULTFILE](https://cellxgene.cziscience.com/collections/606dc65c-ebd8-4f93-ac86-d0789c04863f) [TRUCHIDATA](https://zenodo.org/records/10838993) [TRUCHICODE](https://doi.org/10.5281/zenodo.15706476) | `EC_systemic_venous` `EC_SV_injury` `EC_sCap_like` `EC_systemic_context`。表达 `Aplnr`、`Ackr1` |
| **气血屏障的两类毛细血管**　对照 Car4、Ednrb、Apln 与 Gpihbp1、Aplnr、Kit，结合 AT1 的 Vegfa。Hpgd 在两群均可检出。Apln 和 Aplnr 是不同的配体和受体基因。 [33057196](https://pubmed.ncbi.nlm.nih.gov/33057196/) [32059772](https://pubmed.ncbi.nlm.nih.gov/32059772/) [36220570](https://pubmed.ncbi.nlm.nih.gov/36220570/) [34927678](https://pubmed.ncbi.nlm.nih.gov/34927678/) [40845320](https://pubmed.ncbi.nlm.nih.gov/40845320/) | `EC_aCap` `EC_gCap` `EC_VEGF` `REACTOME_SIGNALING_BY_VEGF`。表达 `Apln`、`Aplnr`、`Hpgd` |
| **损伤后毛细血管补充**　同时追踪增殖、Procr、Apln 和静脉标志。稳态与某些损伤下 gCap 可贡献修复，Slc6a2 示踪也提示肺静脉参与。RNA 过渡不能确定细胞来路。 [33057196](https://pubmed.ncbi.nlm.nih.gov/33057196/) [32091393](https://pubmed.ncbi.nlm.nih.gov/32091393/) [37078698](https://pubmed.ncbi.nlm.nih.gov/37078698/) [39653825](https://pubmed.ncbi.nlm.nih.gov/39653825/) [37233732](https://pubmed.ncbi.nlm.nih.gov/37233732/) | `EC_regen` `GOBP_ENDOTHELIAL_CELL_PROLIFERATION` `HALLMARK_G2M_CHECKPOINT`。表达 `Procr`、`Apln`、`Atf3`、`Slc6a2` |
| **炎症性毛细血管状态**　限定在 CAP1 或 CAP2 内比较 Ntrk2、Sparcl1 和 Cd74、Ciita。流感后 iCAP 研究提供背景，这里是重新整理的精简候选。正常 CAP1 也可表达其中部分，需排除混合免疫信号。 [39818203](https://pubmed.ncbi.nlm.nih.gov/39818203/) [ADULTFILE](https://cellxgene.cziscience.com/collections/606dc65c-ebd8-4f93-ac86-d0789c04863f) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) | `EC_iCAP_like` `REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION` `HALLMARK_INTERFERON_GAMMA_RESPONSE` `HALLMARK_INTERFERON_ALPHA_RESPONSE` |
| **肺气肿、血管丢失与再生**　结合 Lrg1、内皮死亡、芽生和血管床组成。弹性蛋白酶模型、香烟烟雾及年龄相关纤维化分别评估。单细胞占比受解离和回收率影响，需独立血管密度证据。 [34287647](https://pubmed.ncbi.nlm.nih.gov/34287647/) [35078977](https://pubmed.ncbi.nlm.nih.gov/35078977/) [18718906](https://pubmed.ncbi.nlm.nih.gov/18718906/) [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) | `EC_sprout` `GOBP_ENDOTHELIAL_CELL_APOPTOTIC_PROCESS` `HALLMARK_APOPTOSIS` `HALLMARK_HYPOXIA`。表达 `Lrg1` |
| **内皮对肺泡上皮的支持**　将 VEGF 受体、Foxf1 与 Rras、Mmp14 和上皮再生分开。配体来源、局部蛋白酶和空间相邻均需独立核查，EC 转录不能说明 AT2 已再生。 [22036563](https://pubmed.ncbi.nlm.nih.gov/22036563/) [26779814](https://pubmed.ncbi.nlm.nih.gov/26779814/) [37137915](https://pubmed.ncbi.nlm.nih.gov/37137915/) [32059772](https://pubmed.ncbi.nlm.nih.gov/32059772/) | `EC_VEGF` `REACTOME_SIGNALING_BY_VEGF` `EC_regen`。表达 `Foxf1`、`Mmp14` |
| **连接、运输与渗漏**　比较 Cldn5、Cdh5、Esam、Tjp1 和小窝装置，结合 VEGFR2 与 Angpt2。屏障 RNA 与跨细胞运输、磷酸化及渗漏实测不同，烟雾还可影响膜脂。 [21984567](https://pubmed.ncbi.nlm.nih.gov/21984567/) [23980650](https://pubmed.ncbi.nlm.nih.gov/23980650/) [21873444](https://pubmed.ncbi.nlm.nih.gov/21873444/) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) | `EC_barrier` `EC_caveolae` `EC_Tie` `GOBP_REGULATION_OF_VASCULAR_PERMEABILITY` `REACTOME_TIGHT_JUNCTION_INTERACTIONS` `REACTOME_VEGFR2_MEDIATED_VASCULAR_PERMEABILITY`。表达 `Angpt2` |
| **血管芽生与壁细胞稳定**　配合 Esm1、Dll4、Angpt2、内皮 Pdgfb 和间质 Pdgfrb、Angpt1。比较增殖、成熟及局部周细胞，不把界面两侧 RNA 合成一条已证实的信号。 [23980650](https://pubmed.ncbi.nlm.nih.gov/23980650/) [42089350](https://pubmed.ncbi.nlm.nih.gov/42089350/) [37078698](https://pubmed.ncbi.nlm.nih.gov/37078698/) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) | `EC_sprout` `EC_Tie` `REACTOME_SIGNALING_BY_PDGF` `GOBP_BLOOD_VESSEL_MATURATION` `GOBP_BLOOD_VESSEL_REMODELING` `REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS`。表达 `Pdgfb`、`Angpt2` |
| **剪切应答、NO 与舒缩平衡**　Klf2、Klf4 结合 Nos3，分别查看精氨酸再生、BH4 供给、Ptgis 和 Edn1。比较同一血管床及壁细胞的 cGMP 相关程序，转录不能量化血流或压力。 [35883633](https://pubmed.ncbi.nlm.nih.gov/35883633/) [25359860](https://pubmed.ncbi.nlm.nih.gov/25359860/) [16049344](https://pubmed.ncbi.nlm.nih.gov/16049344/) [STE_NO](https://reactome.org/content/detail/R-HSA-202131) | `EC_flow` `EC_NO_support` `REACTOME_METABOLISM_OF_NITRIC_OXIDE_NOS3_ACTIVATION_AND_REGULATION`。表达 `Nos3`、`Ptgis`、`Edn1` |
| **BMP 和 Notch 背景**　关注 Acvrl1、Bmpr2、Eng 和 Id 家族，在动脉内与 Notch 共同解读。受体剂量和细胞状态改变信号方向，需蛋白活性证据。 [32998516](https://pubmed.ncbi.nlm.nih.gov/32998516/) [19366699](https://pubmed.ncbi.nlm.nih.gov/19366699/) [26471266](https://pubmed.ncbi.nlm.nih.gov/26471266/) [23818617](https://pubmed.ncbi.nlm.nih.gov/23818617/) | `EC_BMP` `EC_Notch` `REACTOME_SIGNALING_BY_BMP` `REACTOME_SIGNALING_BY_NOTCH` |
| **白细胞黏附与募集**　同一内皮亚型内比较 Icam1、Vcam1、Sele、Selp 和炎症应答。静脉本底、免疫细胞污染及解离应激均可影响读数。 [38440076](https://pubmed.ncbi.nlm.nih.gov/38440076/) [23980650](https://pubmed.ncbi.nlm.nih.gov/23980650/) [38343832](https://pubmed.ncbi.nlm.nih.gov/38343832/) [34030460](https://pubmed.ncbi.nlm.nih.gov/34030460/) | `EC_adhesion` `GOBP_ENDOTHELIAL_CELL_ACTIVATION` `HALLMARK_TNFA_SIGNALING_VIA_NFKB` `HALLMARK_IL6_JAK_STAT3_SIGNALING` |
| **抗凝、促凝与纤溶**　同时看 Thbd、Procr、Tfpi 和 F3、Vwf、Serpine1。凝血级联包含血浆来源因子，应逐个核查，并与纤维蛋白沉积和引流功能分开。 [35322079](https://pubmed.ncbi.nlm.nih.gov/35322079/) [38440076](https://pubmed.ncbi.nlm.nih.gov/38440076/) [40676263](https://pubmed.ncbi.nlm.nih.gov/40676263/) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) | `EC_antithrombotic` `EC_prothrombotic` `REACTOME_FORMATION_OF_FIBRIN_CLOT_CLOTTING_CASCADE`。表达 `Tfpi`、`Serpine1`、`Procr` |
| **烟雾与淋巴运输障碍**　慢性烟雾小鼠有淋巴血栓和引流异常早于明显肺气肿的报道。结合 Erg、F2r、Tfpi、Ccl21a 和黏附表达，核对引流、免疫滞留及三级淋巴结构。部分分子证据来自人细胞实验。 [35322079](https://pubmed.ncbi.nlm.nih.gov/35322079/) [38440076](https://pubmed.ncbi.nlm.nih.gov/38440076/) [38343832](https://pubmed.ncbi.nlm.nih.gov/38343832/) [30946031](https://pubmed.ncbi.nlm.nih.gov/30946031/) [40676263](https://pubmed.ncbi.nlm.nih.gov/40676263/) [39437762](https://pubmed.ncbi.nlm.nih.gov/39437762/) [41989887](https://pubmed.ncbi.nlm.nih.gov/41989887/) | `EC_lymphatic` `EC_adhesion` `EC_barrier`。表达 `Erg`、`F2r`、`Tfpi`、`Ccl21a` |
| **淋巴管生成与集合管特征**　在 Prox1、Flt4 阳性的淋巴背景中观察 VEGF-C 受体和 Foxc2、Gata2、Itga9。瓣膜候选的依据来自其他组织，不用作固定肺亚群。 [20932899](https://pubmed.ncbi.nlm.nih.gov/20932899/) [14634646](https://pubmed.ncbi.nlm.nih.gov/14634646/) [26214525](https://pubmed.ncbi.nlm.nih.gov/26214525/) [26214523](https://pubmed.ncbi.nlm.nih.gov/26214523/) [31130354](https://pubmed.ncbi.nlm.nih.gov/31130354/) [39747454](https://pubmed.ncbi.nlm.nih.gov/39747454/) | `EC_LEC_growth` `EC_LEC_valve` `GOBP_REGULATION_OF_LYMPHANGIOGENESIS` `REACTOME_SIGNALING_BY_VEGF` |
| **糖酵解、脂肪酸和淋巴代谢**　联合 Pfkfb3、细胞周期、Cd36、Fabp4、肉碱穿梭和淋巴 Prox1 调控背景。静息、增殖和分化对脂肪酸代谢的需求不同，不能把摄取当氧化。 [23911327](https://pubmed.ncbi.nlm.nih.gov/23911327/) [25830893](https://pubmed.ncbi.nlm.nih.gov/25830893/) [30146488](https://pubmed.ncbi.nlm.nih.gov/30146488/) [28024299](https://pubmed.ncbi.nlm.nih.gov/28024299/) [STE_LEC](https://www.nature.com/articles/nature21028) [STE_LIPID](https://pubmed.ncbi.nlm.nih.gov/23911327/) [STE_PURINE](https://journals.physiology.org/doi/10.1152/ajplung.00340.2014) | `EC_lipid` `EC_FAO` `EC_LEC_metabolism` `EC_purine` `HALLMARK_GLYCOLYSIS` `HALLMARK_FATTY_ACID_METABOLISM` `HALLMARK_MTORC1_SIGNALING` `HALLMARK_OXIDATIVE_PHOSPHORYLATION`。表达 `Pfkfb3` |
| **烟雾、鞘脂和氧化损伤**　分开检查脂肪酸氧化相关装置、神经酰胺合成、氧化应激和内皮死亡。脂种及外来囊泡贡献需脂质组或细胞间递送证据。 [31555131](https://pubmed.ncbi.nlm.nih.gov/31555131/) [21873444](https://pubmed.ncbi.nlm.nih.gov/21873444/) [40055817](https://pubmed.ncbi.nlm.nih.gov/40055817/) [18718906](https://pubmed.ncbi.nlm.nih.gov/18718906/) | `EC_ceramide` `EC_FAO` `REACTOME_SPHINGOLIPID_METABOLISM` `HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY` `GOBP_MITOPHAGY` `HALLMARK_APOPTOSIS` |
| **内皮间质程序共现**　在保留内皮背景的细胞内核查间质谱，排除环境 RNA、双细胞及周细胞混入。EndMT 需要额外命运与空间证据。 [33771973](https://pubmed.ncbi.nlm.nih.gov/33771973/) [41933932](https://pubmed.ncbi.nlm.nih.gov/41933932/) [37137915](https://pubmed.ncbi.nlm.nih.gov/37137915/) | `EC_core` `EC_EndMT_like` `HALLMARK_TGF_BETA_SIGNALING` `REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS` `GOBP_BLOOD_VESSEL_REMODELING` |
| **衰老、应激与样本处理**　年龄、细胞周期、炎症和样本解离均可影响 Atf3、Cdkn1a 及分泌样程序。需要多类独立读出确认衰老，注意丢失的濒死细胞。 [39121846](https://pubmed.ncbi.nlm.nih.gov/39121846/) [40769983](https://pubmed.ncbi.nlm.nih.gov/40769983/) [37233732](https://pubmed.ncbi.nlm.nih.gov/37233732/) [32487174](https://pubmed.ncbi.nlm.nih.gov/32487174/) [31623682](https://pubmed.ncbi.nlm.nih.gov/31623682/) | `GOBP_CELLULAR_SENESCENCE` `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` `HALLMARK_P53_PATHWAY` `HALLMARK_E2F_TARGETS` `HALLMARK_UNFOLDED_PROTEIN_RESPONSE` `IEG` `Heat_shock`。表达 `Atf3`、`Cdkn1a`、`Cdkn2a` |

## 公开数据核查

按作者原始标签保留本大类，共 104,770 个细胞记录。五个文件来自四项研究。每个模块在与完整特征表相交后有至少 2 个可匹配成员，均实际计算了 UCell。完整命中与可评分须分开记录。

| 参考文件 | 细胞数 | 汇总单位 | 展示基因精确 → 核对后 | 成员全部匹配的模块 |
|---|---:|---|---|---:|
| [LungMAP CellRef v1.1](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) | 16,443 | 17 DataID | 114 → 116 / 116 | 48 / 73 |
| [Zepp 发育图谱](https://cellxgene.cziscience.com/collections/48d354f5-a5ca-4f35-a3bb-fa3687502252) | 24,883 | 7 发育阶段 | 116 → 116 / 116 | 59 / 73 |
| [TMS Droplet](https://doi.org/10.6084/m9.figshare.12654728.v1) | 2,785 | 15 mouse.id | 110 → 116 / 116 | 46 / 73 |
| [TMS FACS](https://doi.org/10.6084/m9.figshare.12654728.v1) | 2,479 | 14 mouse.id | 110 → 116 / 116 | 46 / 73 |
| [成年肺流感修复图谱](https://cellxgene.cziscience.com/collections/606dc65c-ebd8-4f93-ac86-d0789c04863f) | 58,180 | 25 donor_id | 114 → 114 / 116 | 48 / 73 |

- CellRef 中 EC_aCap 在 CAP2 和 CAP1 的按细胞均值为 0.514 和 0.043，EC_gCap 在 CAP1 和 CAP2 的均值为 0.396 和 0.178。两种方向在 15 个可比 DataID 中均一致。Hpgd 在 CAP1 检出 78.8%，在 CAP2 检出 77.8%，不能单独分型。

- 成年修复图谱中 EC_aCap 在 CAP2 和 CAP1 的均值为 0.617 和 0.055，EC_gCap 在 CAP1 和 CAP2 为 0.508 和 0.206。两种方向在 25 个 donor_id 中均一致。该时间序列混有基线和流感后样本，不能据此推断香烟烟雾效应。

- 成年修复图谱的外膜成纤维标签中 50.2% 检出 Col15a1。单个 Col15a1 或 Vwa1 阳性不足以界定体循环静脉。五份主参考矩阵均缺独立体循环静脉标签。EC_systemic_context 在这些原始内皮标签中均以淋巴内皮均值最高，不能用于识别体循环静脉。另查 Truchi 数据的分组重建与位置证据。

- 成年修复图谱未提供 Ccl21a 和 Pdpn 对应特征。EC_lymphatic 其余 6 个成员仍可评分。保留 Ccl21d、Ccl21e、Ccl21f 各自的符号，不合并到 Ccl21a。TMS FACS 的 Capillary Type 2 Cell 和 Lymphatic Cell 标签各只有 1 个细胞，不能作为分型验证。

CellRef 用 lineage_level1 和 celltype_level3，DataID 不自动等于独立小鼠。Zepp 只有 pooled 标识，按发育阶段汇总。TMS 两种平台各按 mouse.id 与 free_annotation 汇总。Capillary 等标签的 cell_ontology_class 与 free_annotation 冲突，核对内皮与壁细胞分数后保留后者。成年肺基线和流感后按 donor_id 与 author_cell_type 汇总，按 sacrifice_day 分层查看。

基因检出定义为计数大于 0。对每个标签先按编号或阶段求均值再等权汇总，另保留直接按细胞求均值。R 4.5.3 和 [UCell 2.14.0](https://pubmed.ncbi.nlm.nih.gov/34285779/) 按全 RNA 特征排序，maxRank=1500，并列秩取平均，无平滑。原始计数和逐细胞 log1p(CP10K) 排名等价。只用匹配成员，低于 2 个记 NA。受原标注用基因、年龄、模型和回收偏好影响，这些数据只说明相容性，不能作为独立分类准确率或差异检验。

## 静脉分支补充核查

五份主参考之外，再查 [Truchi 等原始研究](https://pubmed.ncbi.nlm.nih.gov/40769983/)、[公开 Seurat 对象](https://zenodo.org/records/10838993)和[发表版分析代码](https://doi.org/10.5281/zenodo.15706476)。对象包含 45,311 个细胞，其中 8,895 个内皮细胞，来自 36 个小鼠编号。博来霉素和 PBS、不同日龄和时间点合并作标志分布核查，不计算疾病效应。

存档 cellstate 标为 SV EC 的 391 个细胞，celltype 全为 gCap。依发表版 Fig. 2 脚本，用存储的 80 个主成分在毛细血管和静脉内分别重建邻接图和分组，k=10，分辨率 0.6。原 391 个细胞全部对应毛细血管簇 8，按发表版称 sCap。原 653 个 Venous EC 中，静脉簇 2 的 144 个归入 SV EC，其余 509 个归入 PV EC。新分组是本次用 Seurat 5.5.1 重建的结果，不能当作独立标注的真值。

| 本次重建的分组 | 细胞数 | Slc6a2 检出率 | Ackr1 检出率 | EC_pulmonary_venous | EC_systemic_venous | EC_sCap_like |
|---|---:|---:|---:|---:|---:|---:|
| PV EC | 509 | 78.0% | 3.5% | 0.288 | 0.026 | 0.059 |
| SV EC | 144 | 85.4% | 39.6% | 0.482 | 0.172 | 0.043 |
| sCap | 391 | 0.3% | 1.0% | 0.008 | 0.075 | 0.263 |

上表为按细胞均值。在同时检出两类静脉的 31 个小鼠编号中，28 个的 EC_systemic_venous 在 SV EC 更高，但只有 1 个的 EC_pulmonary_venous 在 PV EC 更高。Slc6a2 及其组合只提示静脉背景。不得用两个分数的大小直接二选一，需结合体循环与毛细血管信号和空间定位。证据不足时保留 Venous_EC。

## 文献和版本

2026-12-15 定向检索 PubMed、Europe PMC、期刊及开放原文，以小鼠肺单细胞、空间原位、发育及损伤示踪研究为主。字典收录 73 个不同 PMID，含方法、综述和跨物种机制背景。每条记录保留适用模型与证据位置。部分资料按摘要和数据库记录核对。手工面板是候选组合，论文未必使用整套向量。

Mouse MSigDB 2026.1.Mm 中选用 16 个 MH、9 个 M5 GO:BP 和 12 个 M2 CP:REACTOME 完整集合，发布文件及校验值见 `provenance.gene_set_release`。MH 为同源转换集合。保留完整成员，含负调节因子，高分不能确定通路方向。代谢候选另与 lung-metabolic-gene-sets v1.0 的 STE 条目核对，来源 ID 和小鼠成员保存在 `provenance.sources`。

使用小鼠符号。按 Cell Ranger GRCm39-2024-A 注释核对展示基因和手工候选。仅对明确的旧版特征采用 org.Mm.eg.db 3.22.0 及对应记录核对的别名。单类导出的 `provenance.symbol_notes` 提供示例。[混选时按预设查看](panels-and-plots.md#按当前对象选择面板)。实际对象需重新核验，缺失特征与测得全零分开报告。

Mouse MSigDB 由 Broad Institute、MIT 和 Regents of the University of California 提供。[使用条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。PubMed 相关记录按 [NCBI 政策](https://www.ncbi.nlm.nih.gov/home/about/policies/) 与各出版者条款使用。
