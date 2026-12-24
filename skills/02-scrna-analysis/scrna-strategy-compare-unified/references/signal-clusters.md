# 每个基因和模块的特异性集中前三簇

运行 `--stage full` 或指定 `--rank-signals` 时交付 `signal_cluster_top3.tsv` 和入选簇的逐样本计数表；只更新图件时按用户指定范围执行。

1. 在固定细胞集上按 cell ID 对齐聚类标签及一套公共信号。基因使用同一 RNA 对数归一化层，模块使用同一完整 RNA 表达层、基因全集和面板参数的 UCell 原值。按归一化分别计算的绘图分数可继续用于展示。记录排名输入来源、覆盖和细胞集合。
2. 对每个信号独立计算全体细胞第 90 百分位数（线性插值），高信号定义为值为正且大于等于阈值。保留并列，记录实际数量；用户指定阈值时记录实际口径。缺失基因、评分不可用、全零、全体都属高信号或没有多簇分区时在交付说明中逐信号注明。相同面板可复用计算，输出保留每个请求名称。
3. 每个信号和每个成功分区导出全部簇的一行一簇计数。为每个 **resolution 之前的建图分支** 分配稳定 branch ID，包含归一化、整合、建图 reduction、HVG、PC、k 及本次其他实际建图参数。UMAP/tSNE 展示同一分区时复用这组行。簇号取原始标签。
4. 运行 `python3 "$SCRNA_COMPARE_DIR/scripts/rank_signal_clusters.py" counts.tsv.gz signal_cluster_top3.tsv`。输入表可用 TSV 或 TSV.GZ，每次调用使用一种高信号定义，额外建图参数列原样输出。必填列如下。

| 字段 | 口径 |
|---|---|
| signal_type, signal | gene 或 module，用户指定的名称 |
| branch, normalization, integration, reduction, hvg, pc, k | 实际分支和建图参数；不适用的轴显式记 NA |
| resolution, cluster | 数值分辨率、原始簇号 |
| top_pct, cutoff | 高值百分比（默认 10）、实际数值阈值 |
| n_cells, n_clusters, n_high | 总细胞数、该分区簇数、全体高信号细胞数 |
| size, hits | 该簇大小、簇内高信号数 |

纯度为 hits/size，捕获率为 hits/n_high，F1 为 2×hits/(size+n_high)。脚本按整数计数精确比较 F1，先在同一分支的所有 resolution 和簇中取最高者，再从不同分支取 F1 最高的三簇。同分先取较高纯度，再依次按 branch ID 字典序、数值 resolution 和簇号升序；数字簇号按整数排序。两个同分计数字段分别记录同一分支内并列最高 F1 的候选行数，以及整个分支优胜集合中具有该 F1 的分支数（均含自身）。不足三支照实交付，脚本将不可排名或覆盖不足的原因计数写入标准错误。若缺失 feature 等情况没有计数行，另在任务说明中登记。

从固定细胞值和每条入选记录的原始簇标签独立复算 hits、size、n_high，逐生物样本输出这三个计数，并核对逐样本合计。按信号确认分支唯一、最高三支排序正确。该排名描述同一批细胞上某信号的集中程度；跨样本一致性可由逐样本表评估。
