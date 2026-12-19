# 内置 HMF 靶序列

本文件只记录两条内置参考的来源与核验；配置写法和加载校验见[输入](workflow.md#输入)。

| 名称 | 包内文件 | FASTA 标题 | 长度 | SnapGene 来源区间（1-based、两端包含） |
| --- | --- | --- | --- | --- |
| hmf9 | [hmf9.fa](../assets/references/hmf9.fa) | HMF9 | 1170 bp | `4-19 HMF9.dna`：8325–9494，正链 |
| hmf10 | [hmf10.fa](../assets/references/hmf10.fa) | HMF10 | 1170 bp | `4-19 HMF10.dna`：11107–12276，正链 |

来源载体位于归档项目 `proj_HMFmmu/data_scRNA_v1/temp/载体/`。完整原始路径、文件 SHA256、序列 SHA256、cDNA 有效区间、项目正向引物靶特异段、软件版本与交叉核验记录保存于 [manifest.json](../assets/references/manifest.json)。运行只依赖包内 FASTA 和清单，不读取原项目或载体文件，也不需要 Biopython。引物来自 E02 的 48 条生效登记，坐标和适用条件见[样本分配](workflow.md#样本分配)。

## 边界依据与交叉核验

- HMF9：SnapGene 的 `EGFP+Pool9F+HMF9+BuffR (keep)` 复合注释中，第 3 段为 `[8324, 9494)`；它的起点等于 YCP1 引物注释终点，终点等于 YCP3 引物注释起点。
- HMF10：`mCherry+Pool10F+HMF10+BuffR (keep)` 的第 3 段为 `[11106, 12276)`，同样由 YCP1/YCP3 注释界定。
- 两段均与归档 `temp.fa` 中各自的 `HMF9_EGFP` / `HMF10_mCherry` 记录的唯一子串完全相同。
- HMF10 还与原 CCS 流程 `parse_barcode_v3/res/ref/ref.fa` 及另一个归档项目 `proj_hmf_0321/data/hmf10.fa` 的完整参考完全相同。

这是注释界定的 HMF barcode 主体，不包含 EGFP/mCherry、PoolF 或 BuffR 全段。提取只改变 FASTA 排版，没有编辑、补齐或纠正碱基。

项目使用不同构建体时提供外部 FASTA，不要覆盖包内文件。两条参考的真实 CCS 验证范围见[验证记录](validation.md)。
