# 两层单倍型共识（仅旧版）

> 仅供显式设置 `consensus_method=legacy_haplotype` 的[历史流程](history/legacy.example.json)。当前默认方法见[两层投票](consensus.md)。

每个文库和靶标分别处理。先按样本内的 `cell_key` 和定向 UMI 归组，再把同一细胞的分子放在一起推断。单参考、样本参考和 Snakemake 使用同一实现。默认参数见[配置模板](history/legacy.example.json)。

**先分清产物。** `umi_stats.tsv.gz` 保存每个原始 UMI 的序列和去向，`haplotypes.tsv.gz` 保存两层的候选，`cell_consensus.aligned.tsv.gz` 保存细胞可判定位置。只有达到严格条件的单型结果进入 `cell_consensus.fasta.gz`。模型首选的候选可能未通过发布条件。未决、混合和低深度细胞应从表中复核。

## 1. 四碱基证据和定向投影

- 在原参考坐标上按 CIGAR 读取每个碱基及 Phred。默认低于 Q20、无比对、N、有效区外或跨界删除中失去锚点的碱基均为未知。插入不增加参考长度。
- 每条 read 同时记录实测 A/C/G/T 和定向投影。实测层保留全部 SNV，删除覆盖的位置没有碱基票。定向层只允许当前 C→T、G→A。其他 SNV 和删除记入 `masked_0based`，不能投 REF 票。
- `read_evidence.tsv.gz` 保留全部原始事件。把 `coverage_0based` 内位置置为参考，按 `lineage_alt_positions` 写入 T 或 A，即得屏蔽后的 read 投影。移除 `masked_0based` 后得到可参与判定的直接证据。原始 A→G 在屏蔽前单独用于 RNA 背景。
- `quality_zlib_b64` 为参考坐标上的质量向量。Python 用 `zlib.decompress(base64.b64decode(value))` 解码。第 i 个字节对应原参考 i+1，0 表示无合格实测碱基，非零减 1 得 Phred。这是全参考的比对质量，分析时还须限制到有效区间和直接测量位置。
- 在任何单一等位或混合等位判定之前核对质量向量全长。区间内非零值须在 `min_base_quality + 1` 到 94 之间，有质量的位置加合格删除必须恰好等于原始覆盖。缺失 BLOB、非法等级、错位质量、冲突 SNV 或错误删除会停止。删除后紧接插入时，可以用最后一个被删坐标作为表示锚点，该位没有碱基实测。
- 覆盖区间采用 0-based 半开坐标。其他位置列表、变异 pos 均为 1-based。`[]` 表示空集合，空字段表示未分配或不适用。只在同一参考和同一判别集合内比较簇编号。

### 四碱基如何竞争

1. 对一个原始 UMI 的每个位置统计 A/C/G/T 读数。一致则调用该碱基。有竞争时使用 `min(Phred,40) × 匹配等级权重`。质量赢家必须同时达到 `min_base_frac` 的权重占比和读数占比。以该位置实测 A/C/G/T 的 reads 为分母。
2. 若其他碱基总读数达到 `max(secondary_reads, ceil(secondary_frac × 该位实测数))`，该 UMI 在这个位置弃权，标记 `discordant_positions`。任何出现两种碱基的位置还记入 `mixed_positions`。不能判定该位置不妨碍 UMI 在其他位置提供证据。
3. 在定向分簇之前，检查实测 REF 与允许的定向 ALT 合计的读数比例、权重比例。任一低于 `min_base_frac` 或四碱基判定为非定向替换时，记 `blocked_positions` 并阻止该位置进入该 UMI 的定向投票。例如，同一组有 42 条 A 和 1 条 C，原参考为 C，不允许删除 A 后让仅有的 C 单独胜出。
4. 细胞实测序列要求该碱基在有测量的全部原始 UMI 中达到 `min_base_frac`，并至少达到 `min_cell_umis`。两种碱基各达到该数时写 N。若有非定向读数且合格定向与 REF 合计未达到 `min_base_frac`，细胞定向序列相应位置也写 N。分母包括在该位有测量但无法给出唯一碱基的 UMI。
5. `observed_sequence` 为逐位置实测共识，不能据此认定全串共现。`aligned_sequence` 是下述相位判定的展示。换参考后用 `changed_mixed_positions` 检查原、新碱基各有至少 `min_cell_umis` 个 UMI 的情况。两者都保存在[性状明细](lineage.md)中。

## 2. reads → UMI

### 2.1 完整单倍型分簇

对每个 UMI，先用所有 reads 统计各位置直接测到 REF、ALT 的次数。通过位图表示 0、1、未知三种状态。判别集合 S 覆盖整个有效区间中符合条件的位点，位置的远近不影响分簇。

1. n 为原始组大小。n ≤ 2 时纳入所有出现过 ALT 的位置。其余组纳入 ALT 支持达到 `max(secondary_reads, ceil(secondary_frac × n))` 的位置，另纳入有 ALT 且从未直接测到 REF 的位置。默认阈值 2 条、10%。单次弱差异留给簇内质量判定。
2. 仅将 S 上全部直接可测的 read 按完整 0/1 串精确分簇。缺任一判别位置的 read 不强行补齐或加入多个簇，保留在总分母中。S 为空时，至少有一个直接测量碱基的 read 才可加入空模式簇。
3. 采用全串相等关系，避免通过部分重叠的中间 read 串联两个不相容模板。例如 `110、101、011` 各自形成候选，即使每对 ALT 都有共同支持，也不会生成 `111`。完整指 S 上有直接见证，不要求单条 read 覆盖全部 1,080 bp。
4. 按原始完整 reads 数排序，平票只按位图排序展示。`secondary_conflict=1` 表示第二簇达到步骤 1 的支持门槛。即使主簇获选，保留此标记和次簇。存在冲突不等于证实 UMI 碰撞。

### 2.2 簇内质量加权和 UMI 选择

对簇内每个直接可判定位置，read 权重为 `min(Phred, 40) × grade_weight`。精确匹配权重为 1，补救匹配默认 0.75。两种等位中权重较大者占总权重至少 70% 才接受，否则记 N。单一等位的有效列占比为 1。非判别位置若产生额外 ALT，须有该簇的同一条 read 同时支持这些 ALT 及完整 S，缺乏见证的组标为 partial。

`cell_match_grade` 描述条码精确或补救匹配，UMI 取自相应窗口。没有额外推测独立的 UMI 等级。分样后缀长度不换算为 Phred。设置 `rescued_weight=1` 可检查不降权的结果。分级只影响簇内碱基支持，不改变簇人数，也不将同一 UMI 拆成多票。

完整成员至少占原始组 80%，最大簇至少占原始组 2/3 且达到次簇 4 倍，才能选择主簇。单条有效 read 标为 `singleton`。其余获选组标为 `dominant`。`no_coverage`、`partial`、`ambiguous` 不提供 cell 完整型票。未决组可展示共同证据，ALT 须全部成员在该位直接可测且一致，UMI 内至少两条支持。组合信息仍以候选表为准。

启用[样本参考校正](sample-reference.md)时，使用上述原参考四碱基实测票，每个原始 UMI 对每个位点至多一票。所有原始 UMI 的覆盖按实测和合格删除的并集计算。样本参考确定后重跑两层共识。以下 cell 规则在两次调用中相同。

## 3. UMI → Cell

### 3.1 每个原始 UMI 至多一个分子观察

- 只从 singleton 和 dominant UMI 构建判别集合。原始 UMI 数 ≤2 时使用全部实测 ALT，其余细胞使用至少 2 个 UMI 支持的 ALT 和有 ALT 但无直接 REF 的位置。
- 对每个拟加入簇的 UMI，要求 S 完整可测，并回查其主簇中至少一条原始 read，须共同支持 cell 判别串、UMI 判别串及 UMI 选中的额外 ALT。`cell_witness_read` 记录该 read。多个分支、PCR 深度及补救解释均不增加分子票数。
- 通过复核的 UMI 按 cell 判别串精确分簇。`n_complete` 为实际入簇的不同 UMI 数。`n_umis` 还包括未决 UMI，用于限制判定时的缺失比例。
- S 外仅有单个 ALT 和直接 REF 共存时，ALT 比例超过 10% 的位置写 N。全部 REF 包括 A/T 也须在选定簇有至少 `min_cell_umis` 个直接 REF 支持才可进入严格序列。未决 UMI 独有的 ALT 不自动判为 REF。

### 3.2 RNA 编辑与 DNA 候选排序

假定参考采用转录方向。在参考 G 的位置，DNA 已编辑为 A 后，RNA 上的 A→I 可能读作 G。一个已经标记的 cDNA 通常固定了这次读出，因此模型作用于不同 UMI。UMI 内 G/A 差异保留在第一层，不能直接归为 RNA 编辑。

对有 A、G 混合的判别位置，从原参考和本次参考共同为 A 的位置估计背景。排除距候选位点 ≤50 bp 的区域及合格 indel 两侧 10 bp。可测机会达到 70% 且至少有一个机会时，远端 A→G ≥2 次记高背景，否则记低背景。仅统计通过原始联合见证检查的主簇 reads。高或低标签分别要达到原始 UMI 全组 reads 的 80%，未达标记未知。低与未知使用基础回复率，未知另列。

候选 DNA 型限于有完整实测见证的单倍型。给定一个候选，逐个分子评估它在所有判别位置的读出。设 ε 为对称的分子级错误概率，ρ 为 RNA 表观回复概率。

| 条件 | 读出 ALT 概率 | 读出 REF 概率 |
| --- | ---: | ---: |
| DNA 为 REF | ε | 1−ε |
| DNA 为 ALT | 1−m | m |

其中 `m = ρ × (1−ε) + (1−ρ) × ε`。C→T 令 ρ=0。G→A 令 ρ 取基础值或该分子的高背景值。对每个候选把全部完整 UMI 和位点的对数概率相加，减去全 REF 型的同一分数，得到 `log_lr_vs_ref`。实现按位点汇总充足统计量后，对完整候选求和。一个 UMI 不会在不同位点选择不同的 DNA 模板。

- `rank=1` 表示单 DNA 型假设下的优先候选。`log_lr_gap` 是首、次候选自然对数似然差。只有一个候选时差值留空。平票仅排序展示，`best_dna_alt_positions` 留空。
- `rna_compatible_positions` 记录其他完整串相对首选型仅有 A 读作 G 时涉及的位置。`rna_resolved=1` 表示判定使用了下方的高背景例外。原始 G 始终不计为 A 票。
- 这是带条件独立假设的相对似然。参数是工作假设，未用配对 DNA 标定。分数不代表后验概率或 DNA 真值。多个候选可来自多拷贝、混合来源、表达差异或技术噪声，不能直接推断拷贝数。

### 3.3 严格单型 FASTA 条件

1. 至少 3 个不同原始 UMI。完整入簇比例 ≥80%。首选候选自身有 ≥3 个完整 UMI 直接支持，且占全部原始 UMI ≥2/3。
2. 有竞争型时，首选相对次选似然至少 10 倍。任意两个不同完整型各有 ≥3 个 UMI 支持，标 `multiple_haplotypes`，保留所有候选，禁止进入单型 FASTA。即使二者只差一个 G/A 位点也保留该不确定性。
3. 首选型支持数至少是最大竞争簇的 4 倍。仅当竞争串相对首选串全部差异均为高背景 UMI 的 A 读作 G，且高背景回复率大于 0，才可豁免这项倍数要求。其余 UMI 数量、直接支持、似然和混合判据不变。任何 C→T 分歧均禁止豁免。
4. 最终确定碱基比例 `resolved_fraction` ≥80%，HMF 默认区间对应 ≥864 bp。原始覆盖 `covered_fraction` 只作审计。
5. `no_matched_reads`、`no_coverage`、`multiple_haplotypes`、`low_umi_depth`、`partial`、`ambiguous`、`low_coverage` 均不写入严格 FASTA。低深度或多型结果看 `haplotypes.tsv.gz`。未选定单型时只显示共同确定的位置。已选型但覆盖不足的 `low_coverage` 仍展示候选，`n_display_variants` 记录展示值。只有 `pass` 才有非零的细胞 `n_accepted_variants`。禁止删除 N 后用作单倍型 ID。

## 4. 参数与复核

| consensus 配置键 | 默认值 | 用途 |
| --- | ---: | --- |
| `min_covered_frac` | 0.80 | 细胞最终可判定比例 |
| `min_complete_frac` | 0.80 | 两层完整入簇比例 |
| `dominant_frac` | 2/3 | 两层主簇占原始成员比例 |
| `dominant_ratio` | 4 | 主簇相对最大竞争簇的支持倍数 |
| `secondary_reads`、`secondary_frac` | 2、0.10 | UMI 层判别位置与次簇报警门槛 |
| `min_cell_umis` | 3 | 不同 UMI 最低支持和多型阈值 |
| `min_base_frac` | 0.70 | 四碱基读数与质量支持、簇内等位质量比例 |
| `rescued_weight` | 0.75 | 2 级 read 的质量系数 |
| `molecule_error` | 0.01 | ε，范围为 (0,0.5) |
| `rna_rate`、`rna_high_rate` | 0.05、0.50 | 基础及高背景 ρ，均在 [0,1)，高背景值不低于基础值 |
| `min_likelihood_ratio` | 10 | 单型首、次候选最小似然比 |

建议先看每个样本的 `n_umis`、`n_complete`、`secondary_conflict`、`multiple_supported`、`rna_resolved` 和各状态分母，再解释 FASTA 数量。未验证 RNA 方向或需要敏感性分析时，将两个回复率同时设为 0，在新目录对照。不能将不同参考的相对 ALT 直接合并。样本参考的高频位点可能已经吸收了共有编辑，先核对 `change_support.tsv`。

## 5. 如何追溯一条细胞序列

按 `cell_key` 取 `cell_stats.tsv` 与 `haplotypes.tsv.gz` 的 cell 行。候选 `cluster` 为判别集合中 ALT 坐标列表。按 `cell_key + cell_cluster` 回到 `umi_stats.tsv.gz`，核对支持的不同 UMI 数和 `cell_witness_read`。再以 `cell_key + umi` 查 UMI 层候选，以 `read_key` 查 `read_evidence.tsv.gz`、`read_cell_map.tsv.gz` 和匹配 FASTQ。

候选表的 `support` 在 UMI 层计 reads，在 cell 层计不同 UMI。`grade1_support` 分别计精确 reads 和主簇含精确 read 的 UMI。`witness` 分别为 read_key 和 UMI。候选序列的非判别区域按簇内证据展示，严格输出仍以筛选后的序列为准。`umi_variants.tsv.gz` 的权重列只在有 REF 与 ALT 竞争时计算。`cell_variants.tsv.gz` 区分全部可用 UMI 的直接支持和完整串的联合支持。未参与似然评分的位置不填模型字段。


`grade1_support` 只说明相应主簇含精确 read。要检查共同见证必须看 `trusted_witness_read`、`trusted_joint_reads`，再按 read_key 复核标签、碱基、质量与完整判别串。同一 UMI 中另一个未覆盖判别集合的精确 read 不能代替该见证。单型候选以外的证据见[谱系性状](lineage.md)。
