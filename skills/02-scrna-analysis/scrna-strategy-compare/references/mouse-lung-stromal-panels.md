# 小鼠肺基质细胞面板

[内置字典](../assets/mouse_lung_stromal.json) · [选择器](../scripts/select_mouse_lung_panels.py) · [评分规则](panels-and-plots.md) · [上皮](mouse-lung-epithelial-panels.md) · [免疫](mouse-lung-immune-panels.md) · [内皮](mouse-lung-endothelial-panels.md)

`mouse_lung_stromal` 配套 6 个基础类型、5 个可选子入口、123 个展示基因、73 个多基因 UCell 模块和 22 个仅看表达的单基因项。单基因项已计入展示基因。四套预设共享 7 组 cellclass 身份参考。

## 判读顺序

1. 先区分肺泡间质、外膜鞘、气道上皮下、血管壁和胸膜。成纤维细胞的胶原背景不能覆盖全部基质。血管壁附近同时核对 Pdgfrb、Rgs5、Higd1b 和 Myh11，间皮结合 Msln、Upk3b 与 Wt1。排查内皮、免疫、上皮混入时优先看完整组合。

2. 支气管周围成纤维信号 Fib_peribronchial 单列在外膜和肌成纤维面板作鉴别。三轴研究的肺泡管群也能表达 Hhip、Fgf18 和 Lgr6。相近命名的群在不同研究中存在交叉，不能把它们全部归给外膜，也不能仅用 RNA 将其拆成互斥的解剖单元。

3. 成年烟雾研究优先看肺泡支持与损伤修复、HHIP 和炎症微环境、弹性纤维与胶原周转、血管壁重塑。原位和示踪证据来自不同年龄与损伤体系。不要直接把 Pdgfra 高的发育亚群、博来霉素后 Cthrc1 高的状态或烟雾后的细胞变化相互替代。

## 提取

从任务目录执行，`SCRNA_COMPARE_DIR` 指向本技能目录。先核实物种、肺组织和对象层级。保留项目已有定义，按需补入信号。

~~~bash
selector="$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py"
python3 "$selector" --list
python3 "$selector" --stromal > stromal_definitions.json
python3 "$selector" Alveolar_fibroblast Adventitial_fibroblast Myofibroblast > stromal_example_1.json
python3 "$selector" ASMC VSMC Pericyte > stromal_example_2.json
python3 "$selector" Ductal_myofibroblast Alveolar_myofibroblast > stromal_example_3.json
python3 "$selector" --stromal --format modules > stromal_modules.json
python3 "$selector" --stromal --format gmt > stromal.gmt
python3 "$selector" --stromal --endothelial > structural.json
python3 "$selector" AT2 AM Alveolar_fibroblast aCap > mixed.json
~~~

选择器按请求顺序返回规范类型。整类参数只展开基础入口，父类已含子类信号。按名称选子类时，`by_celltype` 返回独立清单、`parent` 和从父类继承的 `gene_info`。原始字典的 `aliases`、`subsets` 供查找全部可选项。

可用别名包括 `ASMC` → `Airway_smooth_muscle`、`VSMC` → `Vascular_smooth_muscle`、`SCMF` → `Alveolar_myofibroblast`、`LipoFB` → `Lipofibroblast`、`Airway_SMC` → `Airway_smooth_muscle`、`Vascular_SMC` → `Vascular_smooth_muscle`。不要把别名、父子群和状态相加计数。

取 `--format modules` 的结果写入 `panels.modules_file`，GMT 也只包含评分用正向成员。保留完整 JSON 查询来源、基因、单基因说明及鉴别背景。`negative_context` 不作减分或排除门。单一基础类型内仍按技能规则省略 celltype 身份栏，不改变固定细胞集。

## 基础类型、来源与边界

| 入口及身份模块 | 完整正向成员 | 来源与定位 | 判读限制与证据 |
|---|---|---|---|
| **肺泡成纤维细胞** `Alveolar_fibroblast`，`Fib_alveolar` | Npnt、Slc7a10、Col13a1、Wnt2、Scube2、Tcf21、Ces1d | 位于肺泡间隔。早期 Wnt2 与 Tbx2 相关间充质谱系贡献肺间质。成年 Scube2 标记的肺泡成纤维群支持 AT2，特定损伤后可产生炎症及纤维化相关后代。 | Pdgfra 和 Tcf21 可跨群。与外膜、气道上皮下成纤维群交叉核对。MANC 是特定报告与功能定义，不能直接替换整类。 [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [31870435](https://pubmed.ncbi.nlm.nih.gov/31870435/) [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [28886382](https://pubmed.ncbi.nlm.nih.gov/28886382/) [38987592](https://pubmed.ncbi.nlm.nih.gov/38987592/) [40875468](https://pubmed.ncbi.nlm.nih.gov/40875468/) [30675802](https://pubmed.ncbi.nlm.nih.gov/30675802/) |
| **外膜成纤维细胞** `Adventitial_fibroblast`，`Fib_adventitial` | Pi16、Col14a1、Mfap5、Serpinf1、Dcn、Cd34 | 支气管血管束外膜鞘中的局部间质，属于发育肺间质分支。小鼠可见 Il33、Ccl11 富集及 Adh7 富集表型，部分提供 ILC2 等细胞所处的微环境。 | 外膜与气道上皮下位置不同。单独 Cd34、Pi16、Il33 或不同图谱的 AF2 标签均不足以定群，成年补充比例尚不确定。 [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [30824323](https://pubmed.ncbi.nlm.nih.gov/30824323/) [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [40353369](https://pubmed.ncbi.nlm.nih.gov/40353369/) |
| **肌成纤维细胞** `Myofibroblast`，`MyoF_core` | Acta2、Tagln、Tnc、Tgfbi、Pdlim3、P2ry14 | 发育期有包绕肺泡管的群和次级隔嵴相关短暂群。成年损伤可由肺泡成纤维细胞等局部谱系进入收缩或产基质状态，具体贡献随损伤模型改变。 | 同时检查间质与收缩标志。Acta2 也见于壁细胞，Cthrc1 高产基质群与收缩群不完全重合。不能把发育、疾病及消退期当作单一谱系。 [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [33707239](https://pubmed.ncbi.nlm.nih.gov/33707239/) [30178747](https://pubmed.ncbi.nlm.nih.gov/30178747/) [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [38987592](https://pubmed.ncbi.nlm.nih.gov/38987592/) [42084917](https://pubmed.ncbi.nlm.nih.gov/42084917/) |
| **周细胞** `Pericyte`，`Pericyte_core` | Higd1b、Cox4i2、Pdgfrb、Rgs5、Kcnj8、Abcc9、Cspg4 | 毛细血管及小血管外侧的壁细胞。胚胎心肺祖细胞和血管周围前体可产生相关后代。Higd1b 标记群在小鼠低氧研究中呈毛细血管支持和小动脉重塑相关异质性。 | Pdgfrb、Rgs5、Notch3 与平滑肌交叉。先排除内皮与双细胞，检查 Higd1b、Cox4i2、Kcnj8、Abcc9 和血管定位，不能直接宣称转分化。 [23873040](https://pubmed.ncbi.nlm.nih.gov/23873040/) [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [42089350](https://pubmed.ncbi.nlm.nih.gov/42089350/) [39806101](https://pubmed.ncbi.nlm.nih.gov/39806101/) [35722109](https://pubmed.ncbi.nlm.nih.gov/35722109/) [38243138](https://pubmed.ncbi.nlm.nih.gov/38243138/) [29359814](https://pubmed.ncbi.nlm.nih.gov/29359814/) |
| **平滑肌细胞** `Smooth_muscle`，`SMC_core` | Myh11、Cnn1、Actg2、Lmod1、Tagln、Acta2 | 早期心肺共同祖细胞及局部间充质产生气道与血管两类平滑肌。成熟细胞分别围绕气道或血管，肺血管疾病可有已存在平滑肌的局部扩增。 | 用 Myh11、Cnn1 和成熟收缩谱确认父群。两支位置和功能不同。文献中 ASMC 也可能指动脉，本字典固定指气道。 [23873040](https://pubmed.ncbi.nlm.nih.gov/23873040/) [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [41969103](https://pubmed.ncbi.nlm.nih.gov/41969103/) [29359814](https://pubmed.ncbi.nlm.nih.gov/29359814/) [26446956](https://pubmed.ncbi.nlm.nih.gov/26446956/) |
| **胸膜间皮细胞** `Mesothelial`，`Mesothelial_core` | Msln、Upk3b、Wt1、Lrrn4、Gpm6a、Krt19 | 中胚层来源，覆盖脏层胸膜。胎肺 Wt1 相关间皮可进入间充质。成年胸膜特定损伤下有局部增殖和出现肌成纤维样后代的示踪证据。 | Msln 在损伤后可能下降，Wt1 和 Krt19 均不能单用。远端肺取材是否保留胸膜会强烈影响检出，不能把胎鼠结果外推为成年肺纤维化通用来源。 [40178979](https://pubmed.ncbi.nlm.nih.gov/40178979/) [24130328](https://pubmed.ncbi.nlm.nih.gov/24130328/) [41738167](https://pubmed.ncbi.nlm.nih.gov/41738167/) [ATLASSTRUCT](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) |

## 可选细分入口、来源与边界

| 入口及身份模块 | 完整正向成员 | 来源与定位 | 判读限制与证据 |
|---|---|---|---|
| **脂成纤维样细胞** `Lipofibroblast`，父类 `Alveolar_fibroblast`，`Fib_lipogenic` | Plin2、Pparg、Lpl、Tcf21、Ces1d、Rxra | 按肺泡成纤维细胞中的脂滴相关表型组织。Tcf21 诱导标记结果依赖发育时间窗。部分 Plin2 或 Pdgfra 相关后代在损伤与消退期间同时呈脂质和基质程序。 | 转录特征可连续变化。需排除高脂质处理的肺泡巨噬细胞，并用脂滴定位确认，不设为互斥谱系。 [30675802](https://pubmed.ncbi.nlm.nih.gov/30675802/) [27867035](https://pubmed.ncbi.nlm.nih.gov/27867035/) [37824216](https://pubmed.ncbi.nlm.nih.gov/37824216/) [42084917](https://pubmed.ncbi.nlm.nih.gov/42084917/) [21721951](https://pubmed.ncbi.nlm.nih.gov/21721951/) |
| **气道平滑肌** `Airway_smooth_muscle`，父类 `Smooth_muscle`，`SMC_airway` | Crh、Lgr6、Actg2、Hhip、Myh11 | 胚胎间充质产生围绕支气管与细支气管的收缩细胞。损伤时局部平滑肌可参与 Fgf10 相关上皮支持。 | 成熟收缩谱内看 Crh、Lgr6 和 Hhip。与肺泡管肌成纤维样群共享部分标志，需核对气道包绕位置。 [23873040](https://pubmed.ncbi.nlm.nih.gov/23873040/) [28886383](https://pubmed.ncbi.nlm.nih.gov/28886383/) [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [21985786](https://pubmed.ncbi.nlm.nih.gov/21985786/) [36543133](https://pubmed.ncbi.nlm.nih.gov/36543133/) [40353369](https://pubmed.ncbi.nlm.nih.gov/40353369/) |
| **血管平滑肌** `Vascular_smooth_muscle`，父类 `Smooth_muscle`，`SMC_vascular` | Lmod1、Pdgfrb、Notch3、Aoc3、Map3k7cl、Cnn1 | 胚胎心肺与血管周围祖细胞对血管中膜有贡献。低氧和血管重塑研究见局部平滑肌扩增及特定 Notch3 相关后代。 | 与周细胞共享 Pdgfrb 与 Notch3。须有成熟收缩背景，确认血管中膜位置。不能默认病变新生平滑肌来自周细胞。 [23873040](https://pubmed.ncbi.nlm.nih.gov/23873040/) [42089350](https://pubmed.ncbi.nlm.nih.gov/42089350/) [29359814](https://pubmed.ncbi.nlm.nih.gov/29359814/) [26446956](https://pubmed.ncbi.nlm.nih.gov/26446956/) [32794408](https://pubmed.ncbi.nlm.nih.gov/32794408/) [39806101](https://pubmed.ncbi.nlm.nih.gov/39806101/) |
| **肺泡管肌成纤维细胞** `Ductal_myofibroblast`，父类 `Myofibroblast`，`MyoF_ductal` | Cdh4、Hhip、Lgr6、P2ry14、Aspn | 小鼠出生后 Cdh4 标记的肺泡管周围肌成纤维细胞可保留到成熟期，空间上沿终末细支气管远端肺泡管分布。 | Cdh4、Hhip、Lgr6 组合偏出生后。和气道平滑肌、Hhip 阳性支气管周围成纤维群有重叠，必须结合位置和收缩程度。 [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [40353369](https://pubmed.ncbi.nlm.nih.gov/40353369/) [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) |
| **肺泡肌成纤维细胞（次级隔嵴相关）** `Alveolar_myofibroblast`，父类 `Myofibroblast`，`MyoF_septal` | Pdgfra、Tgfbi、Tnc、Agt、Egfem1、Pdlim3 | 肺泡形成期 Pdgfra 高群与次级隔嵴形成有关，随后大量消退。发育示踪支持其与长期保留的肺泡管群存在差异。 | 本入口优先用于出生后肺泡化，SCMF 是近似标签。成年修复中同一模块升高不能重新赋予发育身份。 [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [33707239](https://pubmed.ncbi.nlm.nih.gov/33707239/) [34927678](https://pubmed.ncbi.nlm.nih.gov/34927678/) [30178747](https://pubmed.ncbi.nlm.nih.gov/30178747/) |

## 研究问题和对应基因集

在同一类型、同一时间窗内比较。完整成员与鉴别标志见字典中的 `modules`。下表标注「表达」的项目在 `expression_only` 中查询，不能作为单基因 UCell。

| 问题与证据背景 | 模块 ID 与单基因 |
|---|---|
| **肺泡成纤维细胞与 AT2 支持**　先确认 Npnt、Slc7a10、Scube2 的肺泡组合。结合 Fgf7、Fgf10、Wnt2 和上皮对应受体，区分稳态支持与损伤时配体变化。MANC 报告群与转录聚类不一一对应。 [38987592](https://pubmed.ncbi.nlm.nih.gov/38987592/) [28886382](https://pubmed.ncbi.nlm.nih.gov/28886382/) [28886383](https://pubmed.ncbi.nlm.nih.gov/28886383/) [37884305](https://pubmed.ncbi.nlm.nih.gov/37884305/) | `Fibroblast_ECM` `Fib_alveolar` `Fib_AT2_support` `Fib_Wnt_response` `HALLMARK_WNT_BETA_CATENIN_SIGNALING` `REACTOME_SIGNALING_BY_FGFR`。表达 `Scube2`、`Fgf10` |
| **烟雾相关上皮修复与 Wnt**　小鼠研究提示 Fgf10 相关修复以及 Ogn、Wnt5a 相关的跨细胞影响。分别比较三个基因，结合 AT2 的应答和损伤读出，避免把相反方向的调控因子合成一项。 [43145412](https://pubmed.ncbi.nlm.nih.gov/43145412/) [27979969](https://pubmed.ncbi.nlm.nih.gov/27979969/) [37884305](https://pubmed.ncbi.nlm.nih.gov/37884305/) [22761892](https://pubmed.ncbi.nlm.nih.gov/22761892/) | `Fib_Wnt_response` `HALLMARK_WNT_BETA_CATENIN_SIGNALING`。表达 `Fgf10`、`Ogn`、`Wnt5a` |
| **脂滴与可逆的产基质表型**　在已确认的肺泡间质中对照脂滴和胶原。Plin2、Pparg、Lpl 在肺泡巨噬细胞同样可高，需用 Ptprc、Adgre1 等排除混合。脂质与产基质程序可并存。 [30675802](https://pubmed.ncbi.nlm.nih.gov/30675802/) [37824216](https://pubmed.ncbi.nlm.nih.gov/37824216/) [27867035](https://pubmed.ncbi.nlm.nih.gov/27867035/) [42084917](https://pubmed.ncbi.nlm.nih.gov/42084917/) [21721951](https://pubmed.ncbi.nlm.nih.gov/21721951/) | `Fib_lipogenic` `GOBP_LIPID_DROPLET_ORGANIZATION` `HALLMARK_FATTY_ACID_METABOLISM` `Fib_Cthrc1` `Fib_collagen`。表达 `Plin2` |
| **外膜免疫微环境**　在 Pi16、Col14a1、Dcn 背景比较 Il33、Ccl11、Tslp 和 Adh7。将局部 ILC2、Th2 反应与上皮来源分开，分泌和免疫互作需独立验证。 [30824323](https://pubmed.ncbi.nlm.nih.gov/30824323/) [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) | `Fib_adventitial` `Fib_adventitial_alarmin` `Fib_adventitial_Adh7`。表达 `Adh7`、`Il33` |
| **气道上皮下成纤维与 HHIP–IL-7**　Hhip、Aspn、Fgf18 群须和外膜、肺泡管、气道平滑肌对照。遗传扰动研究支持 HHIP 与免疫微环境相关，在烟雾模型仍须检查 Il7、淋巴细胞及区域定位。 [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [34375314](https://pubmed.ncbi.nlm.nih.gov/34375314/) [36822205](https://pubmed.ncbi.nlm.nih.gov/36822205/) [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) | `Fib_peribronchial` `Fib_HH_response` `HALLMARK_HEDGEHOG_SIGNALING` `MyoF_ductal` `SMC_airway`。表达 `Hhip`、`Il7` |
| **炎症过渡与趋化**　在肺泡和外膜内分别比较趋化因子与应答，不因 Ccl2 或 Il6 出现就设立新谱系。感染、纤维化和慢性烟雾模型的炎症持续性分别评估。 [38987592](https://pubmed.ncbi.nlm.nih.gov/38987592/) [39998887](https://pubmed.ncbi.nlm.nih.gov/39998887/) [34375314](https://pubmed.ncbi.nlm.nih.gov/34375314/) | `Fib_inflammation` `HALLMARK_IL6_JAK_STAT3_SIGNALING` `HALLMARK_TNFA_SIGNALING_VIA_NFKB` `HALLMARK_INTERFERON_GAMMA_RESPONSE` `HALLMARK_INTERFERON_ALPHA_RESPONSE` |
| **次级隔嵴形成和肺泡管结构**　肺泡化阶段查看 Pdgfra 高、Tnc 和弹性纤维程序，成熟组织另查 Cdh4、Hhip、Lgr6 及远端导管位置。不能把出生后隔嵴形成解读为成年病理纤维化。 [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [30178747](https://pubmed.ncbi.nlm.nih.gov/30178747/) [33707239](https://pubmed.ncbi.nlm.nih.gov/33707239/) [34927678](https://pubmed.ncbi.nlm.nih.gov/34927678/) [40118721](https://pubmed.ncbi.nlm.nih.gov/40118721/) | `MyoF_core` `MyoF_ductal` `MyoF_septal` `Fib_elastin` `GOBP_ELASTIC_FIBER_ASSEMBLY` `REACTOME_SIGNALING_BY_PDGF` |
| **纤维化、扩增和消退**　先确认 Cthrc1 本身并比较收缩谱与基质谱。部分小鼠模型的肺泡成纤维后代发生扩增或消退延迟。Fas、Adamts4 与周期提供互补线索。 [32317643](https://pubmed.ncbi.nlm.nih.gov/32317643/) [38987592](https://pubmed.ncbi.nlm.nih.gov/38987592/) [40875468](https://pubmed.ncbi.nlm.nih.gov/40875468/) [42103706](https://pubmed.ncbi.nlm.nih.gov/42103706/) [33290280](https://pubmed.ncbi.nlm.nih.gov/33290280/) [42084917](https://pubmed.ncbi.nlm.nih.gov/42084917/) | `Fib_Cthrc1` `HALLMARK_TGF_BETA_SIGNALING` `GOBP_FIBROBLAST_ACTIVATION` `GOBP_FIBROBLAST_PROLIFERATION` `HALLMARK_APOPTOSIS`。表达 `Cthrc1`、`Adamts4`、`Fas` |
| **胶原合成与氨基酸供给**　分开观察丝氨酸至甘氨酸和谷氨酰胺至脯氨酸相关酶，结合胶原转录、mTORC1 和 ATF4 背景。基因表达不能证明代谢流向或通量。 [27836973](https://pubmed.ncbi.nlm.nih.gov/27836973/) [29019702](https://pubmed.ncbi.nlm.nih.gov/29019702/) [30973753](https://pubmed.ncbi.nlm.nih.gov/30973753/) [32668192](https://pubmed.ncbi.nlm.nih.gov/32668192/) [STE_AA](https://pubmed.ncbi.nlm.nih.gov/27836973/) | `Fib_collagen` `Fib_serine_glycine` `Fib_proline` `REACTOME_COLLAGEN_BIOSYNTHESIS_AND_MODIFYING_ENZYMES` `HALLMARK_MTORC1_SIGNALING` `HALLMARK_TGF_BETA_SIGNALING` |
| **ECM 成熟、弹性纤维与降解**　羟化、交联、弹性支架和蛋白酶按方向分开。结合 Has2 及烟雾暴露年龄。净沉积、交联程度和弹力下降需要组织及功能证据。 [42976707](https://pubmed.ncbi.nlm.nih.gov/42976707/) [42103706](https://pubmed.ncbi.nlm.nih.gov/42103706/) [STE_ECM](https://reactome.org/content/detail/R-HSA-1650808) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) [MSIGGO](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M5) | `Fib_hydroxylation` `Fib_crosslink` `Fib_matrix_turnover` `Fib_elastin` `REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION` `GOBP_COLLAGEN_FIBRIL_ORGANIZATION` `GOBP_ELASTIC_FIBER_ASSEMBLY` `REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX`。表达 `Has2` |
| **基质硬度及机械反应**　比较黏附与 YAP/TAZ 候选靶基因。Ccn1、Ccn2 也受 TGF-β 和取样应激影响，需用定位或力学测量确认。 [25502501](https://pubmed.ncbi.nlm.nih.gov/25502501/) [33707239](https://pubmed.ncbi.nlm.nih.gov/33707239/) [MSIGRE](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M2) | `Fib_mechanics` `REACTOME_SIGNALING_BY_HIPPO` `REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS` `HALLMARK_TGF_BETA_SIGNALING` `IEG` |
| **周细胞和微血管稳定**　以 Higd1b、Cox4i2、Kcnj8 联合确认，观察 Angpt1 与内皮 Tek、Pdgfb 的邻近关系。低氧下部分周细胞出现 Vim 和收缩程序，需和已有平滑肌扩增分开。 [39806101](https://pubmed.ncbi.nlm.nih.gov/39806101/) [42089350](https://pubmed.ncbi.nlm.nih.gov/42089350/) [35722109](https://pubmed.ncbi.nlm.nih.gov/35722109/) [38243138](https://pubmed.ncbi.nlm.nih.gov/38243138/) [29359814](https://pubmed.ncbi.nlm.nih.gov/29359814/) | `Pericyte_core` `Pericyte_capillary` `Pericyte_contractile` `REACTOME_SIGNALING_BY_PDGF` `GOBP_BLOOD_VESSEL_REMODELING`。表达 `Higd1b`、`Vim`、`Angpt1` |
| **气道平滑肌和上皮微环境**　在成熟收缩群内查 Crh 和 Lgr6，再结合 Fgf10 和 Hedgehog 背景。Actc1 不是气道专属。将气道损伤修复和肺泡维护的配体来源分别定位。 [21985786](https://pubmed.ncbi.nlm.nih.gov/21985786/) [36543133](https://pubmed.ncbi.nlm.nih.gov/36543133/) [35302583](https://pubmed.ncbi.nlm.nih.gov/35302583/) [40353369](https://pubmed.ncbi.nlm.nih.gov/40353369/) [ATLASSTRUCT](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) | `SMC_core` `SMC_airway` `Fib_HH_response` `GOBP_SMOOTH_MUSCLE_CONTRACTION`。表达 `Crh`、`Actc1`、`Fgf10` |
| **血管平滑肌和肌化**　结合 Myh11、Lmod1、Cnn1、血管壁定位及 Notch3，分开观察持续收缩、基质分泌和增殖。过渡谱可由相邻细胞混合造成。 [29359814](https://pubmed.ncbi.nlm.nih.gov/29359814/) [26446956](https://pubmed.ncbi.nlm.nih.gov/26446956/) [32794408](https://pubmed.ncbi.nlm.nih.gov/32794408/) [41969103](https://pubmed.ncbi.nlm.nih.gov/41969103/) [36099047](https://pubmed.ncbi.nlm.nih.gov/36099047/) | `SMC_core` `SMC_vascular` `SMC_synthetic` `GOBP_SMOOTH_MUSCLE_CONTRACTION` `GOBP_SMOOTH_MUSCLE_CELL_PROLIFERATION` `GOBP_BLOOD_VESSEL_REMODELING` `REACTOME_SIGNALING_BY_PDGF`。表达 `Notch3` |
| **NO 与 cGMP 血管反应**　在壁细胞查鸟苷酸环化酶、Prkg1 和 Pde5a，另查内皮 Nos3。生成与降解方向不同，净血管张力不能由总分确定。 [37349733](https://pubmed.ncbi.nlm.nih.gov/37349733/) [MSIGGO](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M5) | `SMC_cGMP` `GOBP_NITRIC_OXIDE_CGMP_MEDIATED_SIGNALING` `Mural_core` |
| **胸膜覆盖与修复**　用 Msln、Upk3b、Wt1 核查胸膜覆盖，联合 Krt19 和上皮排除标志。特定胸膜损伤研究可见间质后代，普通远端肺的共表达证据不足。 [24130328](https://pubmed.ncbi.nlm.nih.gov/24130328/) [41738167](https://pubmed.ncbi.nlm.nih.gov/41738167/) | `Mesothelial_core` `Mesothelial_repair` `Fib_HH_response` `HALLMARK_TGF_BETA_SIGNALING`。表达 `Msln` |
| **衰老、周期与应激**　结合 Cdkn1a、Cdkn2a、周期、损伤和分泌相关过程。先排查解离、低测序深度和年龄效应。表达层面的 SASP 或 p53 不能代替细胞衰老验证。 [39121846](https://pubmed.ncbi.nlm.nih.gov/39121846/) [41844702](https://pubmed.ncbi.nlm.nih.gov/41844702/) [32487174](https://pubmed.ncbi.nlm.nih.gov/32487174/) [31623682](https://pubmed.ncbi.nlm.nih.gov/31623682/) | `GOBP_CELLULAR_SENESCENCE` `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` `HALLMARK_P53_PATHWAY` `HALLMARK_E2F_TARGETS` `HALLMARK_G2M_CHECKPOINT` `IEG` `Heat_shock`。表达 `Cdkn1a`、`Cdkn2a` |
| **线粒体、氧环境与蛋白稳态**　在同一细胞类型内看氧化磷酸化、糖酵解、ROS、缺氧和蛋白折叠应答，核对 mitochondrial RNA 比例和每细胞检出基因数。线粒体自噬 RNA 不能给出通量。 [MSIGMH](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp) [MSIGGO](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp#M5) [38243138](https://pubmed.ncbi.nlm.nih.gov/38243138/) | `HALLMARK_OXIDATIVE_PHOSPHORYLATION` `HALLMARK_GLYCOLYSIS` `HALLMARK_HYPOXIA` `HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY` `HALLMARK_UNFOLDED_PROTEIN_RESPONSE` `GOBP_MITOPHAGY` |

## 公开数据核查

按作者原始标签保留本大类，共 86,480 个细胞记录。五个文件来自四项研究。每个模块在与完整特征表相交后有至少 2 个可匹配成员，均实际计算了 UCell。完整命中与可评分须分开记录。

| 参考文件 | 细胞数 | 汇总单位 | 展示基因精确 → 核对后 | 成员全部匹配的模块 |
|---|---:|---|---|---:|
| [LungMAP CellRef v1.1](https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397) | 21,443 | 17 DataID | 119 → 123 / 123 | 43 / 73 |
| [Zepp 发育图谱](https://cellxgene.cziscience.com/collections/48d354f5-a5ca-4f35-a3bb-fa3687502252) | 27,507 | 7 发育阶段 | 123 → 123 / 123 | 57 / 73 |
| [TMS Droplet](https://doi.org/10.6084/m9.figshare.12654728.v1) | 2,345 | 16 mouse.id | 118 → 123 / 123 | 43 / 73 |
| [TMS FACS](https://doi.org/10.6084/m9.figshare.12654728.v1) | 860 | 14 mouse.id | 118 → 123 / 123 | 43 / 73 |
| [成年肺流感修复图谱](https://cellxgene.cziscience.com/collections/606dc65c-ebd8-4f93-ac86-d0789c04863f) | 34,325 | 25 donor_id | 122 → 122 / 123 | 44 / 73 |

- CellRef 发育肺有 16 个 DataID 同时包含 ASMC 和 VSMC。气道模块在 15 个编号中 ASMC 均值更高，血管模块在 16 个编号中 VSMC 均值更高。Actc1 的按细胞检出率在 ASMC 为 23.3%，VSMC 为 40.4%，不适合单独区分气道。

- CellRef 的 MyoF_core 在 16 个可比编号中有 9 个为 SCMF 高于 ASMC，MyoF_septal 为 16 个。TMS Droplet 中 MyoF_core 在 Myofibroblast 和 Airway Smooth Muscle 的按细胞均值分别为 0.428 和 0.432，后者仅 13 个细胞。需要成熟平滑肌程序和解剖位置共同判别。

- 成年修复图谱中，外膜与支气管周围标签的 Fib_adventitial 均值分别为 0.589 和 0.201，Fib_peribronchial 为 0.109 和 0.615。两个方向均在 25 个 donor_id 中一致。MyoF_ductal 同样偏高于支气管周围标签，提示程序重叠，不能证实肺泡管位置。该图谱特征表中缺 Cthrc1，不能把其余 5 个成员的高分解读成 Cthrc1 阳性。

- Zepp 的 ASM_SCMF 是合并标签，不能验证气道平滑肌和次级隔嵴的分界。CellRef 和成年修复图谱中的 AF2 对应不同的表达背景，按来源保留原标签。细分的脂成纤维、肺泡管等入口缺少跨图谱一致的独立标签。

CellRef 用 lineage_level1 和 celltype_level3，DataID 不自动等于独立小鼠。Zepp 只有 pooled 标识，按发育阶段汇总。TMS 两种平台各按 mouse.id 与 free_annotation 汇总。Capillary 等标签的 cell_ontology_class 与 free_annotation 冲突，核对内皮与壁细胞分数后保留后者。成年肺基线和流感后按 donor_id 与 author_cell_type 汇总，按 sacrifice_day 分层查看。

基因检出定义为计数大于 0。对每个标签先按编号或阶段求均值再等权汇总，另保留直接按细胞求均值。R 4.5.3 和 [UCell 2.14.0](https://pubmed.ncbi.nlm.nih.gov/34285779/) 按全 RNA 特征排序，maxRank=1500，并列秩取平均，无平滑。原始计数和逐细胞 log1p(CP10K) 排名等价。只用匹配成员，低于 2 个记 NA。受原标注用基因、年龄、模型和回收偏好影响，这些数据只说明相容性，不能作为独立分类准确率或差异检验。

## 文献和版本

2026-12-15 定向检索 PubMed、Europe PMC、期刊及开放原文，以小鼠肺单细胞、空间原位、发育及损伤示踪研究为主。字典收录 64 个不同 PMID，含方法、综述和跨物种机制背景。每条记录保留适用模型与证据位置。部分资料按摘要和数据库记录核对。手工面板是候选组合，论文未必使用整套向量。

Mouse MSigDB 2026.1.Mm 中选用 18 个 MH、11 个 M5 GO:BP 和 8 个 M2 CP:REACTOME 完整集合，发布文件及校验值见 `provenance.gene_set_release`。MH 为同源转换集合。保留完整成员，含负调节因子，高分不能确定通路方向。代谢候选另与 lung-metabolic-gene-sets v1.0 的 STE 条目核对，来源 ID 和小鼠成员保存在 `provenance.sources`。

使用小鼠符号。按 Cell Ranger GRCm39-2024-A 注释核对展示基因和手工候选。仅对明确的旧版特征采用 org.Mm.eg.db 3.22.0 及对应记录核对的别名。单类导出的 `provenance.symbol_notes` 提供示例。[混选时按预设查看](panels-and-plots.md#按当前对象选择面板)。实际对象需重新核验，缺失特征与测得全零分开报告。

Mouse MSigDB 由 Broad Institute、MIT 和 Regents of the University of California 提供。[使用条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。PubMed 相关记录按 [NCBI 政策](https://www.ncbi.nlm.nih.gov/home/about/policies/) 与各出版者条款使用。
