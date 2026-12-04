# kNN Marker Purity：局部高信号纯度

在独立固定的细胞集中评估每个信号。与 F1 共用逐细胞原值和高信号定义：固定 RNA 对数归一化表达或完整 RNA 上的原始 UCell 分数，默认要求大于 0 且达到该信号的第 90 百分位（线性插值，保留并列）。H 为实际满足条件的细胞数，N 为细胞总数。

- 使用分支实际用于建图的高维坐标与下游维数。按欧氏距离取每个细胞的 k 个其他近邻，排除同一 cell ID，允许同一样本。保留方向，等距按 cell ID 字典序排序。直接使用高维表示或经过同口径验证的有序 kNN 索引；剪枝 SNN 的邻接关系有不同含义。
- 纯度 = 高信号中心指向高信号邻居的有向边数 / (H × k)。输出原始分子、分母、分数、H 及随机邻居基线 (H−1)/(N−1)。同一信号的所有分支共享阳性细胞集合。稀有阳性、阳性细胞集中于单一生物样本、不同 k 对应的邻域尺度都会影响读数。这是本数据上的描述性空间集中度。
- 相同高维表示与有效维数只求一次最大 k，前缀给出较小 k；同一 k 的结果在各个嵌入和 resolution 间共用。记录空间哈希、坐标维数、cell ID 顺序、k、距离、自身及等距规则。脚本使用 SciPy cKDTree 精确查询（eps=0），分块处理；边界并列扩展到全部候选再决定前 k。
- 一个比较范围内，每个信号按整数分子/分母的精确分数选前三个不同建图分支。同分按 branch ID 字典序，保留同分分支数。H=0、H=1、全体高信号、信号缺失或全部候选分数相同时登记原因。H=1 时可报告纯度零；H=0 时纯度无定义。按中心细胞所属独立样本输出入选分支的高信号中心数、高—高边数与邻居位点数，汇总后复核总体分数。
- 验收用手算例检验自身排除、等距和不同 k；真实坐标抽样用穷举距离复核。输出同一范围的全分支表、前三名和入选分支的样本计数，直接拟合与投射等不同范围分别排名。指标独立于聚类，不产生目标簇或最佳 resolution。

## 可复用脚本

在具备 NumPy、pandas 和 SciPy 的环境运行。坐标表与信号表包含同一批唯一 cell_id，支持 TSV/TSV.GZ。维数列顺序与真实高维坐标一致，示例的三维及 k 仅示范接口：

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/knn_marker_purity.py" score --coordinates pcs.tsv.gz --dimensions PC_1 PC_2 PC_3 --signals rna.tsv.gz --kind gene --columns GeneA GeneB --space-id ln_none_hvg2000_pc3 --k 15 20 30 --output one_space.tsv.gz
python3 "$SCRNA_COMPARE_DIR/scripts/knn_marker_purity.py" rank --scores all_branch_scores.tsv.gz --top3 top3.tsv --unavailable unranked.tsv
```

合并同一固定范围内的单空间表后调用 rank。批量同时评分基因和模块时，可导入 exact_neighbors、high_signal_masks、edge_counts、score_rows、rank_purities；edge_counts 接收按设计表编码的样本序号并返回每个 k、样本、信号的高—高有向边数。gene/module 与真实 signal ID 构成联合键。使用 `scripts/test_knn_marker_purity.py` 验证运行环境。HTML 接线见[展示接口](viewer.md)。
