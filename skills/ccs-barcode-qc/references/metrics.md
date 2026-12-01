# 统计口径

**原始 CCS。** 每条原始主记录计一次，按文库给出 reads、bases、读长、完整 passes 和 read QV 频数。rq 为预测准确率，Q20/Q30 分别按 rq ≥0.99/0.999；rq=1 单列，有限 QV 按整数向下取整。QUAL 按有效 Phred 0–93 的碱基统计；缺失 reads、碱基和标签分别报告。读长和 passes 分位数取 nearest rank。原始质量分母和分配阶段分母写入表。原始未分配 reads 保留在库层，UMI 仅在匹配所属细胞之后计数。[PacBio 规范](https://pacbiofileformats.readthedocs.io/en/13.1/BAM.html)

**细胞。** 以 sample + barcode 定位细胞，读数/UMI/状态另分靶标。使用全白名单计算回收，使用已注释子集分解 cellclass/celltype。E05 的 current、depth3、reads10、variant1 在同靶标 pass 上各自独立筛选。某类型细胞数为零时数量记 0、比例记 NA。共识未通过的事件字段记 NA；通过且零事件计入分母。每种含突变的细胞数均按细胞去重，不同类型的携带者可重叠。

**变异。** 使用 cell_variants 中已接受、无冲突且对应细胞 pass 的事件，按同细胞、同靶标内位置/REF/ALT/类型核验唯一性。沿用参考方向、1-based 坐标和上游左锚定 INDEL 表示。lineage = C→T + G→A；non_lineage = 其他 SNV + INS + DEL。展示 12 类原始 SNV、互补折叠的 6 类及接受规则。支持 UMI 是支持该等位事件的分子组数，同一 UMI 可支持多个事件。

**SBS96。** 用实际靶标参考的相邻碱基给接受 SNV 取上下文，中心为 A/G 时反向互补整个三联体及 ALT。一个机会为一个通过细胞在该参考位置有 A/C/G/T 中心，且三联体全部在有效区间内、参考两侧为确定碱基；同一中心为三种可能 ALT 各贡献一个机会。N 或删除的中心不贡献 SNV 机会。图展示已分类事件构成及每百万覆盖机会的检出次数。这是靶标内观测谱。[SBS96 定义](https://cancer.sanger.ac.uk/signatures/sbs/)

**分布图。** reads、UMI、接受事件的热图以全白名单作分母，覆盖率热图以该样本、靶标通过共识的细胞作分母。每格显示细胞数，对数色标按原始百分比标注，0 为白色，零分母为灰色 NA。覆盖率用 covered_bases / analysis_length。表另存原参考全长 ref_length、1-based 闭区间 analysis_start 与 analysis_end。100% 表示有效区间完整覆盖。原始与已比对 CCS 的逐 bp 频数按库统计。按主比对审计回查原始 unmapped reads，按长度从原始频数扣除，得到靶标主比对总体。样本密度用 sample_assigned 频数。三种口径均按原始完整 read 长度计算；10 bp 分箱的概率密度除以该曲线的全量 reads 数和箱宽。局部与全范围共用分母。

**逐位点热点。** 每个单位在每个覆盖坐标最多贡献一个分子。从 E02 逐 read 证据、UMI 有效覆盖与接受事件、通过 cell 共识的参考投影和接受事件分别计算；缺失有证据的区域计入覆盖，另按通过该靶标的 cell_key 限定 read/UMI 得到同细胞对照。所有事件可按左锚点或实际受影响位点计算，插入固定使用左锚点。lineage 只算 C→T/G→A，沿用同一覆盖分母。逐鼠数表的 in_analysis_interval 标记该位点是否纳入本次调用。区间外的 read、UMI、cell 覆盖均为 0，频率为 NA。逐鼠数表中的 covered、all_anchor、all_affected、lineage 均为单位数。分组表的 mouse_mean_frequency 仅在有覆盖的鼠间平均，pooled_frequency 为计数相加后的频率；均以 0–1 输出。排名不设最低覆盖，核对分子、分母和检出鼠数，可用同月两组并列图描述处理差异。

**共享组合。** 每只鼠、每个靶标独立按排序后的全套已接受坐标及等位变化计数。表同时保存完整组合与 SHA256 标识。依上游 INDEL 表示，覆盖缺口允许两个不同真实分子得到相同的观测组合。有效区间完整覆盖（表中子集名 full_reference）指区间内每个位点均有覆盖证据，含有证据的删除。零事件独列；distinct_nonempty、singleton_combinations、cells_in_shared 均限非空组合。技术重复、重复编辑和覆盖差异均影响组合共享。

**效应。** 对每只鼠先计算检出率、事件负担、类型组成，再对同月两组各自等权取均值，汇报处理减对照的差、最小值、最大值和有效小鼠数。比例差以百分点表示。细胞池化的分层量和小鼠等权差值分别保留。结合混库、时间、批次，并列各靶标深度解释结果。

**核验。** 每库按运行签名匹配证据，BAM 记录数对照 PBI 记录，参考哈希对照运行清单。逐细胞核对已接受事件、4 种双靶标调用，再按样本、类型、E06 总量对账。核对 SNV 折叠前后总数、SBS96 加未分类的计数、组合频数与可评估细胞数。
