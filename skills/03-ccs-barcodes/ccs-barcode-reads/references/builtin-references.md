# HMF9 与 HMF10 的 CCS 读段结构及原始参考

## 选择内置设计

| 设计 | 原参考 | 正向引物的靶特异序列（5′ → 3′） | 原参考中的引物位置 | 候选区 |
|---|---|---|---|---|
| `hmf9` | [HMF9，1,170 bp](../assets/references/hmf9.fa) | `CATCGGCGATCGTGCCAAGGC` | 70–90 | 91–1170 |
| `hmf10` | [HMF10，1,170 bp](../assets/references/hmf10.fa) | `ATCGCCGCCCAGACTGTTGC` | 71–90 | 91–1170 |

`reference.builtin` 同时选择参考和结构，大小写均可。单独查看以下任一预设只需 Python 3.11+，输出包括完整参考序列 `raw_reference_5to3`、带标签的六条完整正向引物 `full_primers_5to3`、接头及其反向互补序列。

```bash
python3 "<技能目录>/scripts/ccs_barcode_reads.py" --show-builtin hmf9
python3 "<技能目录>/scripts/ccs_barcode_reads.py" --show-builtin hmf10
```

## 完整读段的预期顺序

按原参考正向描述 5′ → 3′。原始 BAM 中读段可为反向互补，完成比对后再统一方向。参考坐标为 1-based 闭区间。

```text
HMF9   5′  Fi(11) · HMF9[70–90]  · HMF9[91–1170]  · 下游可变段 · poly(A) · UMI(12) · RC(cell barcode)(16) · 尾接头  3′
HMF10  5′  Fi(11) · HMF10[71–90] · HMF10[91–1170] · 下游可变段 · poly(A) · UMI(12) · RC(cell barcode)(16) · 尾接头  3′
```

- **前端**　完整正向引物由 11 bp 样本标签与靶特异段拼接而成，HMF9 共 32 bp，HMF10 共 31 bp。靶特异段已在原参考内，拼接预期序列时只取一次。两条原参考均保留前 90 bp，不移动下游坐标。
- **下游**　两条载体的靶段之后均可见 55 bp BuffR 序列 `GTGGCAATTGTTAGGCGACCTTACATCCAGAAGAGTTGTTGCTCCACGACATGCC`。实测 cDNA 可有不同长度的下游区和 A 串。该段和 poly(A) 仅描述结构，不强制完整出现，不计入 1,170 bp 原参考，也不按固定偏移切 UMI。
- **尾端**　定向 read 上的尾接头为 `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`（33 bp），反向互补为 `ACACTCTTTCCCTACACGACGCTCTTCCGATCT`。从唯一正向接头起点向前取 cell barcode 并反向互补查白名单，再向前取 UMI，UMI 保持定向 read 方向。标准条码长度为 16，补救时联合评估 15、16、17 bp 窗口。
- **实际允许的偏差**　完整标签可直接分样。无完整标签时才按唯一引物和实际剩余的 4–10 bp 标签后缀补救。完整预期结构用于核对建库设计，不要求 reads 完整覆盖靶区。细节见[匹配规则](workflow.md#样本分配)。

## 现用六条 Fi 标签

| Fi | 5′ → 3′ | Fi | 5′ → 3′ |
|---|---|---|---|
| Fi1 | `CCACAGACTCC` | Fi4 | `ACTAAGACTAG` |
| Fi2 | `CCTATGCCAAC` | Fi5 | `ATACTGCACCT` |
| Fi3 | `CGACTAACCTG` | Fi6 | `ACCTGAAGCTG` |

前端设计来自已更正的 48 条引物登记及 8 库实际运行配置。HMF9 与 HMF10 共用这六条标签。每个文库独立给出 [Fi 到样本名映射](../assets/hmf9.example.json)或[样本标签 FASTA](../assets/config.example.json)。预拆样输入直接填 sample。白名单始终从本次输入读取。

## 原始参考来源

| 名称 | 包内文件 | FASTA 标题 | 长度 | SnapGene 来源区间（1-based、两端包含） |
| --- | --- | --- | --- | --- |
| hmf9 | [hmf9.fa](../assets/references/hmf9.fa) | HMF9 | 1170 bp | `4-19 HMF9.dna` 的 8325–9494，正链 |
| hmf10 | [hmf10.fa](../assets/references/hmf10.fa) | HMF10 | 1170 bp | `4-19 HMF10.dna` 的 11107–12276，正链 |

来源载体位于归档项目 `proj_HMFmmu/data_scRNA_v1/temp/载体/`。完整原始路径、文件 SHA256、序列 SHA256、cDNA 候选区间、项目正向引物靶特异段、软件版本与交叉核验记录保存于 [manifest.json](../assets/references/manifest.json)。运行只依赖包内 FASTA 和清单，不读取原项目或载体文件，也不需要 Biopython。引物来自 E02 的 48 条生效登记，坐标和适用条件见[样本分配](workflow.md#样本分配)。

## 边界依据与交叉核验

- HMF9 取自 SnapGene 的 `EGFP+Pool9F+HMF9+BuffR (keep)` 复合注释中，第 3 段为 `[8324, 9494)`。它的起点等于 YCP1 引物注释终点，终点等于 YCP3 引物注释起点。
- HMF10 对应 `mCherry+Pool10F+HMF10+BuffR (keep)` 的靶段，原始序列坐标为 `[11106, 12276)`，同样由 YCP1/YCP3 注释界定。
- 两段均与归档 `temp.fa` 中各自的 `HMF9_EGFP` / `HMF10_mCherry` 记录的唯一子串完全相同。
- HMF10 还与原 CCS 流程 `parse_barcode_v3/res/ref/ref.fa` 及另一个归档项目 `proj_hmf_0321/data/hmf10.fa` 的完整参考完全相同。

这是注释界定的 HMF barcode 主体，不包含 EGFP/mCherry、PoolF 或 BuffR 全段。提取只改变 FASTA 排版，没有编辑、补齐或纠正碱基。

项目使用不同构建体时提供外部 FASTA，不要覆盖包内文件。两条参考的真实 CCS 验证范围见[验证记录](validation.md)。
