# 从观测到谱系性状（仅旧版）

> 仅供显式设置 `consensus_method=legacy_haplotype` 的[历史流程](history/legacy.example.json)。当前默认方法见[两层投票](consensus.md)。

每只动物、每个靶标单独处理。把三件事分开判断。细胞中有没有一条占优的完整单倍型，某个位置有无可信读出，多个位置的 ALT 是否在同一批分子上共同出现。三者可以得到不同答案。

| 证据 | 典型用途 | 主要限制 |
|---|---|---|
| `cell_consensus.fasta.gz` | 复核严格单型和原流程状态 | 全长门槛会影响入选，仍含复核位点 |
| `lineage_cells.tsv.gz` 和导出的 `core` 矩阵 | 保守性状，保留局部证据 | 原始 UMI 可能不独立，需要看近邻和多型 |
| `recurrent_*.tsv.gz` 和 `recurrent` 矩阵 | 找出反复出现、可能只占 UMI 内少数的定向读出 | 受共同扩增、模板混合、比对和热点影响，不能解释为 DNA 基因型 |

## 按来源和坐标筛查

- 所有原始分组和分样记录均保留。可信 read 要求细胞精确匹配，且具有完整 11 bp 样本标签或来自已拆样输入。使用该 read 支持某位时还要求避开合格 indel 的锚点、受影响区及两侧 10 bp。术语“可信”只描述过滤条件。
- 不自动改写 UMI。标记同一细胞和靶标内，邻近至少 3 条可信 reads 的较深 UMI 的单读组。近邻指等长串汉明距离 1，或首尾错开 1 bp 后其余完全匹配。两种解释重叠只标一次。记录可信 reads 最多的邻居，同深度按 UMI 字符串顺序选出。对很短的 UMI，此规则特异性有限。
- 主参考和样本参考都保留完整单型判定。另在 **reads → UMI 和 UMI → cell 两层之前** 移除本样本已换参考的坐标、`lineage.exclude_positions`，保留原区间和覆盖分母。右侧 `panel_*` 字段记录这套判定，不能用在最终变异表中删行替代。
- 默认 `"auto"` 只对名称及序列指纹均匹配的 HMF10 在有效区内单列 419、756。前者有大量 UMI 内 A/G 混合，后者在一个动物的参考选择上对支持来源和阈值敏感。均保留实际碱基及原分簇。对新体系核实后可传入显式的一组原参考 1-based 坐标。如 `[419]` 或 `[]`，方括号覆盖自动名单，已校正坐标仍单列。
- 对其他样本也要检查是否存在类似热点。高频变化、跨动物多次出现的相同 ALT 及局部重复序列可能破坏唯一谱系标记的假设。不能依靠名称匹配给外部构建体套用本项目坐标。

## 保守性状 core

1. 先读[四碱基证据](legacy-consensus.md)。位点取全部有合格 A/C/G/T 的原始 UMI 为分母。要求获选等位的有效 UMI 占比达到 `consensus.min_base_frac`，默认 70%，且没有第二种碱基达到 `min_cell_umis`。至少两个可信非近邻 UMI 支持相反等位时，该位也记未知。
2. 在原参考与当前参考相同且未被屏蔽的 C/G 坐标上，REF 与定向 ALT 的支持门槛相同。至少 `min_cell_umis` 个剔除上述单读近邻的 UMI，默认 3 个。其中至少 `lineage.min_trusted_umis` 个有可信 read 直接支持，默认 2 个。至少 `lineage.min_replicated_umis` 个各有两条或更多可信 reads 直接支持，默认 1 个。可信支持是总支持的子集。第二条 read 不增加分子票数。
3. 若屏蔽后的严格单型已经确定相反状态，则局部性状记未知。细胞覆盖不足，或其他位点有多型时，共同确定的局部性状仍可使用。多个候选 ALT 必须再次满足步骤 2 的全部支持条件，且同一 UMI 内必须有**同一条 read 同时测到全部候选 ALT**。缺一位、两两共现、另一条 read 的高质量都不能代替。无法共同验证时保留 `local_alt_positions` 和原因，矩阵中的这些位置均为 `?`。
4. 有通过联合见证的 ALT 时，输出的每个 REF 也必须由携带整组 ALT 的相同 reads 满足步骤 2。只在另一条不相交 read 上覆盖的 REF 不进入该组合。不同 REF 之间未要求一条 read 同时覆盖整段。
5. `lineage_cells.states` 记录上述分子共识阶段的状态。导出 core 时还检查下一节的重复读出。两个或以上彼此不相邻的 UMI 中已有重复 ALT 时，已有 REF 降为未知，见 `withheld_ref_positions`。不能把被撤销的 REF 自动替换成 ALT。
6. 可用 `--require-replicated-alt-pair` 做更严的阳性敏感性检查。要求至少两个互不相邻的 UMI 各有至少两条可信联合见证。未达到时整组阳性改为未知，REF 保留上述基本标准。该对照只改变阳性要求。

所有比例使用配置数值的十进制表示进行整数比较。一个位点没有直接测量时始终保留缺失。模型推断的 RNA 表观回复不计为真实 ALT，`pass` 不自动给任何位点投票。

## 重复 ALT 候选 recurrent

这一路保留不同 UMI 中反复出现但未达到组内多数的读出，尤其适合复核混合组。每个原始 UMI 在一个判据下最多贡献一次支持。默认执行以下规则。

1. 限定完整标签或已拆样且细胞精确的 reads。按原始 UMI 统计这些 reads 的总数 d。只取 d ≥2 的组，依 d 降序、UMI 字典序决定检查次序。保留当前 UMI，标记与它直接相邻的剩余 UMI，不沿邻居继续扩展。原始组、相邻对象和各自支持数全部保留。此处对多读组也查近邻。筛选在查看 ALT 之前进行。
2. 每个支持 read 在该位置须达到 Q30，同时满足上游质量过滤、直接测量、原参考与当前参考同一 C/G、非复核位点、远离 indel。单个 UMI 内至少 k 条这样的 read 实测到同一个 ALT。k 为 `max(secondary_reads, ceil(secondary_frac × d))`，默认至少 2 条且占该 UMI 所有可信来源 reads 的至少 10%。未测成员仍在 d 内。混合 UMI 只作“见过该 ALT”的重复证据。
3. 每个位置至少有 `min_cell_umis` 个保留组达到 k，才进入该细胞的候选集合。针对整个集合重新检查各 UMI。每个 UMI 至少有 k 条 read **各自** 实测到集合中所有 ALT，才贡献一次联合支持。至少 `min_cell_umis` 个这样的 UMI 才写入阳性。若只分别支持不同子集，保留子集的见证并标记 `unphased`，所有这些 ALT 在该矩阵中写 `?`。子集未列的位置可能是缺测。
4. 重复候选矩阵的 0 表示满足 core 的实测 REF，且至少 3 个保留组各有足量 Q30 REF。每组要求 REF 数至少为 k 且达到 `min_base_frac × d`。任何组出现达到 k 的 ALT 都阻止写 0，包括被标为邻居的组。0 仍不等于排除低比例变异。
5. 对每个达到整组支持门槛的候选，重新逐 read 查看原有 ALT 见证 UMI。以相同的来源、质量、距离和 d 区分四种情况。单条 read 同时读到整组 ALT、同时读到整组 REF、完整读到 REF/ALT 的其他组合、存在缺测或非定向碱基。不同 reads 上各自见过 REF 不能拼作完整 REF。在同一 UMI 有至少 k 条完整 REF 时标记 `repeated_ref=1`，保留两种见证。该标志不改变候选或矩阵，整组 REF 没有达到门槛也不证明是单一模板。
6. 一个 UMI 可在同一位置同时含有多条 REF 和 ALT。重复候选反映读出存在，组内比例不能解释为 DNA 拷贝频率。细胞占优型与重复 ALT 候选不同的原因可能包括混合来源、转录、扩增和分组误差。没有配对 DNA 时不要把两种矩阵合并、择优拼接或当成互相独立的验证。

近邻诊断参考了 [UMI-tools 的网络去重说明](https://umi-tools.readthedocs.io/en/latest/the_methods.html)。本流程的首尾错位检查、逐层保留和按深度贪心筛选是本项目的敏感性规则，未调用该工具或套用其 directional 分组。Q30、分组支持和复核位置均需在新数据复核。

## 输出和追踪

| 文件 | 如何读 |
|---|---|
| `umi_stats.tsv.gz` | `observed_sequence` 为四碱基测量，`aligned_sequence` 为定向投影。核对 `mixed_positions`、`discordant_positions`、`blocked_positions`、`near_singleton`、`near_anchor` 和见证。可信与重复支持区间均为 0-based 半开。 |
| `lineage_sites.tsv.gz` | 有原始 SNV、换参考或复核位置的稀疏表。按 A/C/G/T 给出 reads、有效 UMI、去单读近邻后的 UMI、可信 UMI、重复可信 UMI。省略的行不能自动赋 0。`candidate` 表示至少两组支持但未达到全部来源门槛。`competing_allele` 仅表示存在竞争或不足以选定该 ALT。 |
| `lineage_branches.tsv.gz` | 屏蔽后每个完整型的判别位置、ALT、完整成员、单读及近邻、可信联合支持和代表性 read。`supported_branch` 仅判断支持数量，不裁定唯一 DNA 型。 |
| `lineage_cells.tsv.gz` | 每个有匹配的细胞一行。原状态、屏蔽后状态、换参考的双向支持、局部位置、联合支持和 `states`。可信见证按 `[UMI,read_key,可信联合reads数]` 记录。 |
| `recurrent_umis.tsv.gz` | d ≥2 的分组，`neighbor_of` 及各达到 k 的 `[坐标,ALT读数]`。 |
| `recurrent_sites.tsv.gz` | 至少一个 UMI 达到 k 的位置，列出全部组、非邻近组、其中 ALT 占比达到 `min_base_frac` 的组。 |
| `recurrent_patterns.tsv.gz` | 同一 read 上的阳性子集，见证为 `[UMI,代表read_key,共同支持读数,d]`。先看 `full_panel=1`，再核对 `support`，同一 UMI 不得跨子集累加。 |
| `recurrent_joint_support.tsv.gz` | 每个阳性组合的每个联合见证 UMI 一行。核对 `joint_alt_reads`、`joint_ref_reads`、`other_complete_reads` 和 `incomplete_reads` 之和等于 `trusted_reads`。分别保留代表性 ALT 和 REF 的 read_key。两侧均达到 `minimum_reads` 时标记 `repeated_ref`，`alt_dominant` 另按完整 ALT 比例是否达到 `min_base_frac` 计算。两者可能同时为 1。 |
| `recurrent_cells.tsv.gz` | 逐细胞候选、相位未决、撤回 REF 和独立的重复读出状态。 |
| `lineage_loci.tsv.gz`、`recurrent_loci.tsv.gz` | 按样本、靶标、原坐标给出两种状态数和未知数。分母是有匹配的细胞。前者为导出前的 core，最终以导出目录的 sites 表为准。 |

`states` 长度等于原参考全长，下标 p−1 对应原坐标 p。绝不能删除问号或把问号当成 0。对候选用 cell_key、UMI、read_key 查 `read_evidence.tsv.gz`、`read_cell_map.tsv.gz` 和匹配 FASTQ。原生映射另含 UMI 和细胞条码的最低 Phred，复核时回到原始 CCS 检查边界和更换参考后的局部比对。

## 导出与使用限制

[使用命令](../SKILL.md#3-交付和谱系入口)接受完整原参考运行或样本参考 calls 目录。一次选定一个样本，每个靶标一个目录。拒绝输入哈希损坏、不同参考模式、参数不符、重复靶标和同键不同 cell_id。缺失的另一靶标全部写 `?`，两个靶标并排展示，未推断跨靶标相位。

- 默认 `--min-state-cells 1`，保留两种状态均实测过的位点。`--min-state-cells 2` 要求两侧至少各两个细胞。空矩阵仍有表头和来源回执。
- `matrix.tsv.gz` 只含至少一个可定性状的细胞。`coverage.tsv.gz` 保留白名单并列出匹配靶标、可判性和是否纳入。`positive_support.tsv.gz` 给出阳性过滤前的支持检查。`sites.tsv` 给出最终位点分母。`matrix_manifest.json` 记录输入、参数、代码与输出指纹。
- `two_per_state` 只判断该列的观测计数。检查有效位置重叠、跨样本重复、相邻位点共现、深度和高扩增 UMI 的影响。同一组阳性在其他动物中出现时也要检查是否包含在更大的阳性集合内。多处共同编辑可以高度相关。不能直接按位点数充当独立事件数或对含大量缺测的相同阳性集合指定亲缘。
- 分别报告新增和失去的细胞、两类性状各自的覆盖、有效分支和无法共同验证的位置。必要时用不同输出目录对比去掉短标签、改变回复率、提高 `secondary_frac` 或 `min_cell_umis` 的影响。后两者也改变聚类门槛。任何放宽都不构成生物学验证。
