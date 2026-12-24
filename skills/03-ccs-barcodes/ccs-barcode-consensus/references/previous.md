# previous · 逐事件加权投票

选择 `"method": "previous"` 单独调用，或 `"method": "all"` 与另外两法在同批 reads 上比较。仍从[同一文库目录](workflow.md)开始，不重新比对、归属细胞或估计参考。以下规则从读段归类完成后生效。

## 从读段提取候选

按样本、靶标、`cell_key`、原始 UMI 分组。样本参考与原参考等长，所有事件按样本参考描述，保留 BAM 的原始 CIGAR 和坐标。候选键为 `(pos, ref, alt, type)`，位置从 1 开始。同一 read 对同一候选最多支持一次。

| 事件 | 判据与覆盖 |
|---|---|
| SNV | 有效 BED 内 M、=、X 上的 A/C/G/T 且质量达到上游门槛即提供覆盖。与样本参考不同时提出候选 |
| INS | 左锚点在有效区且已有合格覆盖，插入序列全为 A/C/G/T，平均碱基质量达到上游门槛。以锚点为 REF，锚点加插入为 ALT，不增加参考覆盖 |
| DEL | 左锚点已有合格覆盖，锚点和被删坐标全部在有效区。REF 为锚点加被删序列，ALT 为锚点。整个删除跨度计入该 read 的事件覆盖 |

删除跨越 BED 缺口时整项排除，避免截短成另一种变异。插入只检查左锚点的有效区归属。合格删除贡献的覆盖在后续拒绝该候选时仍保留。低质量、N、软剪切和跳过不提供碱基证据。上游 `callable_bases` 与 `effective_covered_bases` 仍按直接观测的碱基核验。

## 两层投票

每个候选独立检验。仅上游 `lineage_sites.tsv` 指定方向的 C→T、G→A 属于定向 SNV。其他替换、插入和删除走普通规则。设覆盖候选锚点的单位数为 `n`，支持完全相同事件的单位数为 `k`，该候选的支持权重为 `w`。加权比例为

```text
w × k / (w × k + n − k)
```

同一锚点的其他候选对本候选都仅作非支持单位。两层阈值均含等号。

1. **read → UMI**。单位为 read。每个通过比例的候选均上送细胞层。UMI 的覆盖为整组 read 事件覆盖的并集，保留单读 UMI。UMI 内有相互冲突的候选时，投影序列将冲突处记为 N，细胞投票仍接收每个通过候选。
2. **UMI → cell**。单位为覆盖锚点的原始 UMI。先检查同一比例，再要求至少一个支持 UMI 的**纳入 reads 总数**达到 `strong_umi_min_reads`，或支持 UMI 数达到 `weak_min_umis`。这两个条件只限制变异。`match_grade=G1` 时按筛选后的组大小计算。
3. **覆盖与冲突**。细胞覆盖为全部纳入 UMI 事件覆盖的并集，分母为有效 BED 并集长度。未被接受的事件不会造成冲突。同一锚点同类型的不同等位事件、相交的删除，或删除覆盖另一个事件锚点，均判冲突。同一锚点的 SNV 和插入可并存。依次判定无有效区、无覆盖、冲突、覆盖不足，其余进入 FASTA。

例如参考 C 的同一个 UMI 有 1 条 T、3 条 C。定向候选比例为 10/13，超过 0.30。若细胞仅有这个 UMI，细胞层比例为 1，组内共有 4 条 reads，候选 T 通过。若该细胞只有一条读到 T 的 read，UMI 层仍通过，细胞层未达变异支持要求，该有覆盖位置保留 C 并标记 `REF`。

## 可配置参数

以下键均位于配置顶层的 `previous` 对象中。只覆盖需要修改的键。

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `lineage_weight` | 10 | 定向 SNV 支持单位的权重，正数。其他候选权重固定为 1 |
| `lineage_min_frac` | 0.30 | 定向 SNV 最低加权比例 |
| `other_min_frac` | 0.70 | 其他事件最低比例 |
| `strong_umi_min_reads` | 4 | 单个支持 UMI 的最小组深度 |
| `weak_min_umis` | 3 | 多组支持所需的最少 UMI 数 |
| `min_covered_frac` | 0.50 | 细胞事件覆盖最低比例 |

## 序列、投票明细和置信度

- 先在覆盖处填样本参考，未覆盖和有效区外写 N，再应用无冲突的接受事件。`cell_consensus.aligned.tsv.gz` 保留有纳入 reads 的细胞，包括失败细胞的状态、删除符号 `-` 和冲突处的 N。`cell_consensus.molecule.fasta.gz` 仅含通过细胞，写入接受的插入、移除删除，长度可变。
- 主 `cell_consensus.fasta.gz` 保持原参考长度，忽略插入，将接受的删除写为 N。谱系码、热点、替换谱、置信掩码和跨法比较均使用固定坐标。`REF` 在谱系码中按样本参考写 0。这个 0 可能源于变异证据不足。
- `umi_variant_votes.tsv.gz` 和 `cell_variant_votes.tsv.gz` 包含两层的所有候选。`n_cover`、`n_support` 分别为覆盖单位和支持单位数。`strong_support` 在细胞层计达到组深度的支持 UMI 数。`weight`、`min_fraction`、`weighted_fraction`、`passes_vote`、`passes_confidence`、`accepted`、`conflict` 显示每步判定。UMI 层每条 read 算一个成员，`passes_confidence` 恒为 1。冲突标志仅针对该层已接受的事件。
- `cell_stats.tsv.gz` 中 `covered_bases / covered_fraction` 决定细胞覆盖门槛，`callable_bases / coverage` 只计投影中的 A/C/G/T。`n_accepted_variants`、`n_conflicting_variants`、`n_insertions`、`n_deletions` 按事件计，包含失败细胞的诊断信息。`cell_variants.tsv.gz` 只列通过细胞的最终 SNV。
- 位点表的 `voting_umis` 为覆盖该位的 UMI 数。`units_A/C/G/T` 统计 UMI 接受的 SNV 或有同碱基实测支持的参考投影，一个 UMI 可支持多个冲突候选。`weight_A/C/G/T` 填 NA，逐候选权重见事件表。`selected_depth` 为实测碱基深度。支持 reads 计实际同位同碱基数，`independent_umis` 另排除冲突投影。
- 仅对已确定的碱基描述支持程度。`S3`、`S2`、`S1R` 和 A–D 分层沿用[通用证据阈值](consensus.md)。缺少同碱基实测 UMI 支持的参考回填记 `REF`，其余既未达 S2 也未达单组深读要求的碱基记 `S1`。删除和冲突分别记 `deleted` 和 `conflict`。`thresholds.coverage` 用于分层和严格 FASTA，`previous.min_covered_frac` 决定本法基础通过。通用 `min_support_units` 和 `min_support_reads` 不会二次筛掉本法的变异。
- 比较获码率时同时检查 `REF`、单 UMI、低覆盖、冲突和逐位支持。默认定向权重可让少数观测成为已接受替换。参考回填也会增加可编码位置和替换谱的覆盖机会。
