# 产物与统计口径

## 样本目录

输出按 `samples/<sample>/<target>/<method>/` 分开。上一级靶标目录保存原参考、样本参考、有效 BED 和 lineage_sites.tsv。逐位坐标从 1 开始，BED 从 0 开始且末端不包含。细胞键为 sample 加下划线和白名单正向条码。跨表关联使用相同样本、靶标、方法及 cell_key。

| 产物 | 主要内容 |
|---|---|
| cell_consensus.fasta.gz | 标题为 cell_key。基础通过（A–D）每细胞一条，原参考全长，区间外和未过位点为 N |
| cell_consensus.multi_umi.fasta.gz | 仅保留 S2、S3 位点，达到设定覆盖的 A、B 细胞入选 |
| cell_consensus.strong.fasta.gz | 仅保留 S3 位点，达到设定覆盖的 A 级细胞入选 |
| cell_lineage.tsv.gz | 基础通过细胞的 code 字符串依照 lineage_sites.tsv 的位置升序排列。0 为参考，1 为 C→T 或 G→A，N 为未判或实测非预期替换。无 C/G 位点时 code 为空 |
| cell_stats.tsv.gz | 每个白名单细胞一行，含原始匹配和实际纳入深度、置信度、各类位点数、可判覆盖和失败原因。聚类路径另列最大簇、原始 UMI 数、全 N 成员、完整见证、并列及诊断门槛 |
| cell_site_evidence.tsv.gz | 进入细胞投票的每个细胞在每个有效位置一行，失败或不通过的位置也保留。无匹配、无纳入、无有效位点或选簇并列不产生位点行。按 cell_stats 的 status 限定通过细胞 |
| cell_variants.tsv.gz | 通过细胞主序列的全部 SNV，包含非定向替换、原参考、样本参考和支持证据。按样本参考解释 |
| umi_consensus.tsv.gz | 每个原始 UMI 的全组共识，也是 UMI 热点的来源。fast 和聚类法记录严格多数结果，previous 记录事件投影。聚类法最终只用获选一级簇的序列 |
| umi_variant_votes.tsv.gz、cell_variant_votes.tsv.gz | 仅 previous。两层全部候选 SNV、INS、DEL 及覆盖分母、加权比例、支持、是否接受和冲突判定 |
| cell_consensus.aligned.tsv.gz、cell_consensus.molecule.fasta.gz | 仅 previous。前者为有纳入读段的对齐序列，含删除符号和失败细胞。后者为通过细胞的变长分子序列。详见[事件投票](previous.md) |
| umi_clusters.tsv.gz、read_clusters.tsv.gz | 仅聚类方法。每个一级簇的实际序列、判别位置及模式，另按 read_key 追溯成员。cluster 编号在细胞、UMI 内唯一 |
| cell_clusters.tsv.gz、top_candidates.tsv.gz | 仅聚类方法。各轮互斥簇和首轮全部最高候选。成员格式为 UMI.簇号。候选可重叠，不累加分数。selected 标记唯一获选集合 |
| summary.json | 输入计数、质量参数、纳入与聚类审计、置信层计数、分布、共享组合、热点和替换谱摘要 |

三法共用的 `status` 包括 pass、no_matched_reads、no_eligible_reads 和 no_effective_sites。两种多数法还可能出现 no_supported_bases，聚类法有 tied_largest。previous 另有 no_coverage、ambiguous、low_coverage。未获码的替换数为 NA，获码但没有替换为 0。零获码时仍交付全白名单状态和有效空文件。样本参考支持不足不自动剔除细胞，须结合上游状态解释。

## 位点表

下面的多数票字段适用于 fast 和 cluster_based。previous 的 candidate 为最终事件投影碱基，按[事件表、直接支持与参考回填](previous.md)解读。三法仅对原参考坐标上的 A/C/G/T 做替换统计。

- ref 为样本参考，candidate 为过滤前物理多数，base 为实际输出。tier 和 reason 的意义见[判定算法](consensus.md)。unobserved 表示所选成员无合格实测，no_unit_vote 表示有 reads 但一级均弃权，no_majority 表示细胞投票无严格多数，low_support 表示获胜碱基未达到支持要求。
- selected_depth 为纳入最终细胞投票的单位中该位有效 reads 数。units_A/C/G/T 为未归一化一级票数。weight_A/C/G/T 为精确票重，可能是 `2/3` 形式的字符串，四者之和等于 voting_umis。conflicting_umis 为出现多种一级碱基的原始 UMI 数。
- support_units、supporting_umis、independent_umis 依次为支持 candidate 的一级单位、不同原始 UMI、无内部冲突的原始 UMI 数。support_reads 仅累计支持单位中投向 candidate 的同位实测 reads，exact_support_reads 为其中 G1 的子集。max_unit_support_reads 为单个支持单位的最大值。无 candidate 时这些支持数均为 0。

## 汇总表与报告

- `qc/sample_target_summary.tsv` 统计每个样本、靶标、方法。matched 表示有匹配 reads，included 表示筛选后仍有 reads。回收分母分别为白名单与纳入细胞。`confidence.tsv` 展开等级，`upstream_*.tsv` 复用上游文库质量和匹配数据。
- `qc/sample_recovery.tsv` 按样本与方法跨靶标去重。任一通过以白名单并集为分母，全部通过以交集为分母。`qc/target_patterns.tsv` 中 1、0、- 分别代表获码、未获码、该靶标白名单无此细胞。顺序按 targets。明细见每个样本的 `cell_recovery.<method>.tsv.gz`。
- `qc/annotations.tsv` 在提供注释时统计各样本与靶标的已注释子集、cellclass、celltype。每个分层用其自身已注释细胞数作分母。不同层级不可相加。
- 联跑时，`qc/method_comparison.tsv`、`grade_transitions.tsv`、`discordant_sites.tsv.gz` 记录各对方法的获码交集、等级变化及每个不一致碱基的两种证据。逐靶标 method_comparison.tsv.gz 仅列有匹配的细胞。比较限双方获码且该位均有 A/C/G/T，定向冲突进一步限双方在相同 C/G 坐标均可编码 0/1。仅有缺测差异、无共同位点和碱基冲突分列。
- `both` 保留原 fast、cluster 列名。`all` 用 method_a、method_b 标明三组两两对照。a_only、b_only 为仅一方通过，grade_a、grade_b 给出等级转移。计数以每对方法的全白名单为分母，每个样本和靶标在三组中重复出现。比较时选定一组，不能把三组相加。未涉及聚类的配对，其选簇指标为 NA。
- 方法目录中的 distributions.tsv 分层统计深度、UMI 簇数、有效区覆盖和替换分布。每细胞 reads 与 UMI 包含零，UMI 深度以纳入 UMI 为分母，覆盖与替换只统计通过细胞。分箱下界含等号，100% 单列。各层相加可得全部细胞的相应统计。
- hotspots.tsv.gz 提供 read、原始 UMI、一级簇（仅聚类）、最终 cell 各层 A/C/G/T 数量。all、pass、shared_pass 依次为全部纳入、同方法获码细胞、所有联跑方法均获码细胞。shared_pass 在 `both` 取两法交集，在 `all` 取三法交集。分子层使用这些细胞的全部纳入成员，包含未入选簇。cell 层仅计获码序列。每个单位在每个坐标最多一票，频率分母为该层该位的可判单位。previous 的 UMI 层和细胞层均按投影序列计数，含保留的参考碱基。方向频率仅在样本参考 C/G 定义。区间外深度 0，零分母记 NA。
- spectrum.tsv 给出 12 类、互补折叠 6 类及 SBS96。按样本参考取上下文，A/G 中心反向互补整个三联体与 ALT。只有三联体连续位于有效区且该细胞中心位可判时才给每种可能 ALT 各贡献一个机会。边界事件计 unclassified。事件数与每百万机会频次分开解释。all 和对应等级是重叠口径。
- combinations.tsv.gz 在样本内按靶标和方法统计完整的排序替换集合及其 SHA256。pass 和 full_effective 分别为基础通过和有效区完整。lineage、full_lineage 限至少一个谱系位置可判、全部谱系位置可判的细胞，只计定向替换。零事件记点号，单例与共享统计只含非空组合。
- report.html 可离线打开。样本、靶标、方法限定当前视图，置信筛选用于分子、位点及替换谱。热点与共享组合保持其明示队列，方法对照独立选择配对，跟随样本和靶标。聚合面板为计数池化。样本参考或有效区不同的样本不可直接按字符串合并。

## 方法间的强支持冲突

每对方法先取双方均获码的细胞，再取双方该位均达到 S3 的位置，计为 joint_S3_bases。每个细胞的每个位置在一组对照内至多计一次。joint_S3_discordant 为此集合内碱基不同的位置数，joint_S3_lineage_discordant 为其中双方均可作谱系编码且 0/1 相反的子集。这里衡量位点支持，未要求整条序列达到 A 级。用 discordant_sites.tsv.gz 的 joint_S3=1 定位差异。涉及聚类时核对 qc_gate、top_umis 和 n_umis，涉及 previous 时回查候选事件表。对照结果不回写序列或等级。
