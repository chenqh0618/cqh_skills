# 全部 UMI 内簇与细胞层最大簇投票

输入和表格见[工作流](workflow.md)。示例见[配置](../assets/config.example.json)。以下定义适用于默认的 `cluster_vote`。

## 1. 计数单位和可测碱基

每个文库固定一个靶标，在该靶标的统一参考上比对、分样和定位细胞。分子分组键为 `cell_key + umi`，其中 `cell_key` 含样本和白名单正向条码。不同靶标分开。原始 UMI 不作近邻合并，序列相同或相近不能证明物理分子数。

在有效区内，CIGAR 的直接比对、Q≥20、实测 A/C/G/T 才有碱基票。低质量、无覆盖、删除和参考 N 没有票。插入按锚点记录，定长输出不增加列。变异和判别位置为原参考 1-based，覆盖为 0-based 半开。质量向量用 `zlib.decompress(base64.b64decode(quality_zlib_b64))` 得到，每位 0 表示无合格观测，非零减 1 为 Phred。质量向量是全参考长度，仍要限制有效区。实测值可以用该向量和原参考加 SNV 重建。审计的 `lineage_alt_positions` 和 `masked_0based` 只描述定向投影，非定向替代仍参与四碱基投票。

## 2. 两层使用同一分簇算法

对每个原始 UMI 的 reads 分别执行以下操作。随后，将每个簇汇总为一条序列，在细胞内用所有这些序列重复操作。两层都重新选择判别位点。

1. 组内有 n 个成员。默认某位置同时有 ≥ceil(0.10 × n) 个 C 和 T，且原参考为 C，或同时有同样下限的 G 和 A，且原参考为 G，该位置才用于分簇。只有 1 个成员时不设判别位点。2 个成员时观察到两种允许碱基即可区分。其余组同时受 `marker_min_count` 下限约束。分母包含该位缺测的成员。
2. `marker_bases=directional` 只在上述两个轴上取判别串。其他碱基和缺测在串上记 N。可选 `acgt` 使用任意两种达到门槛的碱基，判别串保留实测 A/C/G/T。两种设置都在位点投票时保留四碱基。
3. 按判别位置顺序取整个串，完全相同才归同簇。N 单独匹配 N，不作通配，防止部分覆盖将互相冲突的读段串在一起。整条都无有效观测的成员单独成组，与仅在判别位点缺测的成员分开。没有判别位点时，所有有观测的成员同簇。覆盖不同也可能导致分簇。没有达到判别下限的孤立差异仍参加投票。
4. 每个成员只进一个簇。每位统计该簇直接可判成员的 A/C/G/T，某碱基票数严格大于实测票数的一半时接受，否则记 N。只有一票时按该票调用。Q20 以上不做质量加权，精确、救援匹配等权。不补齐缺测，不按 RNA 模型推定其他碱基。
5. 第一层所有簇均写入 `umi_clusters.tsv.gz`。同一 UMI 内不同簇都能进入第二层，在不同或相同细胞簇中各占一票。每个细胞簇也有完整的成员数、原始读段数和共识。簇 ID 仅在父组内唯一。第一层编号按 read_key 排序后的首次出现顺序，第二层按共识序列数降序。同票排序仅用于展示。

## 3. 细胞筛选与示例

设同一细胞有 R 条匹配 reads、U 个原始 UMI、K 个 UMI 内簇。要求 U ≤ K ≤ R。细胞层每簇有 k 条第一层共识，它们来自互不重复的 r 条原始 reads。所有簇的 k 之和等于 K，r 之和等于 R。

- 选 k 唯一最大的簇。两个簇的 k 并列即拒绝，原始扩增深度不破平。同一最大簇必须满足 r ≥ `min_raw_reads`（默认 3）、r / R ≥ `min_raw_fraction`（默认 0.40）、k / K ≥ `min_consensus_fraction`（默认 0.30）。用整数交叉相乘比较占比。数量检查只看簇内读数 r，允许 k 或不同 UMI 数小于 3。最大簇未过线时保留所有候选，不换成其他簇。
- 最终每个位置以获选簇内 k 条序列各投一票，按严格多数给出实测碱基。通过三项要求且有至少一个可判位点写入 `cell_consensus.fasta.gz`。读数和 UMI 不再加权。其他簇的票不进入最终序列。
- 若 UMI 甲内有 2 条 C 和 1 条 T，乙和丙各有 1 条 T，其他位置相同，参考为 C，则第一层得到甲的 C、甲的 T、乙的 T、丙的 T，共 4 条。第二层 T 簇有 3/4 条共识，代表 3/5 条原始 reads，刚好满足 3 条下限并通过两项占比，最终为 T。若甲内有 9 条 C 和 1 条 T，其余不变，T 簇仍有 3/4 条共识，原始 reads 仅 3/12，拒绝。
- `cell_stats.tsv` 的状态依次区分没有匹配 `no_matched_reads`、首位并列 `tied_largest`、首簇无可判位点 `no_call`、最大簇读数不足 `low_raw_reads`、达到读数下限但双占比都低 `low_both_fractions`、仅一项低 `low_raw_fraction` 或 `low_consensus_fraction`、通过 `pass`。并列时 `top_reads` 和 `raw_fraction` 为空。未通过细胞的候选序列只看 `cell_clusters.tsv.gz`。
- `resolved_bases` 为唯一最大簇的可判位点数，即使未通过也可用于扫描阈值。通过且可判比例 ≥0.80 标 `coverage_pass=1`。按整数计数扫描时，同时要求 `top_consensuses > runner_consensuses`、`resolved_bases > 0` 和 `top_reads >= min_raw_reads`，避免把并列当成通过。

例如最大簇从 15 条匹配 reads 中占 6 条，且从 10 条一级共识中占 3 条，若唯一最大并且有可判碱基，则两个比例均恰好过线。若最大簇包含 2 条原始 reads，即使占比均为 100% 也标记读数不足。复现旧双 60% 筛选时，在新输出目录显式配置 `consensus.min_raw_reads=1`、`consensus.min_raw_fraction=0.60` 和 `consensus.min_consensus_fraction=0.60`。

## 4. 原始 UMI 支持复核

原始 reads 数可以受扩增影响。对唯一最大簇的每个位点，在同一原始 UMI 内对所有入选的第一层簇去重。只有一类实测碱基时给该碱基一份支持，出现竞争碱基则该 UMI 在本位弃权。N 没有票。默认要求已有共识碱基得到 ≥3 个不同原始 UMI 的支持，否则仅在复核版记 N。该独立计数不重排簇、不替换多数碱基。

`supported_bases` 为满足上述计数的位点数。`supported_pass=1` 要求主共识通过，且该数覆盖 ≥80% 有效区。内置 HMF 的默认门槛为 864/1,080。结果在 `cell_consensus.supported.fasta.gz`。两套序列均保持原参考长度，区间外填 N。表中 `n_accepted_variants` 和 `n_supported_variants` 只统计相应通过序列的 SNV，定向子集分别看 `n_directional`、`n_supported_directional`。不使用带 N 的完整字符串作为克隆 ID。

## 5. 最后生成样本标记

对每个样本、靶标和原坐标，分别从主共识序列（保留历史层级名 `dual`） 及多 UMI 支持序列 `supported` 计票。一个有明确碱基的细胞给一票。每个层级单独统计 A/C/G/T 和未知数。可判细胞 ≥100 且同一非参考碱基占比**严格超过** 90% 才标记 `background_alt`。参考占比严格超过 90% 记 `reference`，其余记 `mixed`，深度不足或参考为 N 则为 `insufficient`。HMF10 的 419、756 仅标 `review=1`。这些注释不参与前面的分簇和投票。

用 [site_flags.py](../scripts/site_flags.py) 聚合所有独立文库，同一靶标要求同参考、同区间，每个样本与靶标组合只出现一次。对本鼠高频 ALT，其他可评估动物中也有该 ALT 达到高频则标 `shared_background`。否则其他可评估动物少于 3 只记 `insufficient_comparators`。对照充足且每只其他可评估动物该 ALT 频率均 ≤10% 记 `sample_enriched`，其余记 `variable_background`。另报其他样本数、同高频数、最高频率、ALT 细胞总数。样本富集限于可评估群体，不能据此声称其他小鼠绝对没有读出。

### 跨版本复核

将上述跨库表交给 [compare_tiers.py](../workflow/compare_tiers.py)，按同一动物、靶标、坐标和替代碱基核对两个层级。若该替代碱基在两版中都为 `sample_enriched`，列入 `sample_specific_sites.tsv`。仅一版富集或两版在同一位置指向不同碱基时，列入 `sample_specific_review.tsv`。逐动物和靶标的可评估位点数、通过列表和复核列表见 `sample_specific_by_sample.tsv`，无候选的样本也列出。

对照中覆盖不足的动物不参与富集门槛，仍保留其数目、相同 ALT 的细胞数和总可判细胞数。若其他鼠的相同 ALT 仅因掉到最小覆盖以下而被排除，该位置不宜直接称为本鼠独有。两版使用共同材料，一致性无法代替独立 DNA 验证。

## 参数与追溯

| 配置 | 默认 | 影响 |
|---|---:|---|
| `consensus.marker_bases` | directional | HMF 两个定向轴，或显式 acgt |
| `consensus.marker_min_count` | 1 | 组大小 ≥3 时每种判别碱基最少票数 |
| `consensus.marker_min_fraction` | 0.10 | 组大小 ≥3 时每种判别碱基最低占比 |
| `consensus.min_raw_reads` | 3 | 最大簇内的原始读段数下限，正整数 |
| `consensus.min_raw_fraction` | 0.40 | 最大簇的原始 read 占比 |
| `consensus.min_consensus_fraction` | 0.30 | 最大簇的第一层共识占比 |
| `consensus.min_distinct_umis` | 3 | 复核版每位所需的同碱基原始 UMI 数 |
| `consensus.min_covered_frac` | 0.80 | 覆盖标志及复核版可判比例 |
| `site_flags.min_cells` | 100 | 样本内每位可判细胞数下限 |
| `site_flags.background_fraction` | 0.90 | 样本内高频门槛，使用严格大于 |
| `site_flags.other_max_fraction` | 0.10 | 样本富集允许的其他动物最高频率 |
| `site_flags.min_other_samples` | 3 | 评估富集所需其他可评估样本数 |
| `review_positions` | auto | 内置 HMF10 标记 419、756，也可指定区间内位置列表 |

按 `cell_key` 查 `cell_stats.tsv` 与 `cell_clusters.tsv.gz`，按 `cell_key + cell_cluster` 回到 `umi_clusters.tsv.gz`，再按 `cell_key + umi + umi_cluster` 回到 `read_evidence.tsv.gz`。原始 FASTQ 和映射按 `read_key` 对齐。`example_read` 只举出一名成员，不能单独见证整条投票序列。样本标记按 `sample + target + tier + pos` 连接，还须检查 ALT 等于该行的 `top_base`。
