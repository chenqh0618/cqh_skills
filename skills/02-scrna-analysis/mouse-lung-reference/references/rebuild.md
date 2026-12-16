# 构建和验证 v1.0

## 使用与重建分离

查询和映射使用[当前绑定的参考或内置精简包](interface.md)。重建时将 `CACHE` 和 `BUILD` 设为项目工作区中的独立目录。构建、下载、校准和导出入口会检查解析后的路径，拒绝在已封装的参考目录中写入。软链接沿用目标目录的文件系统权限，部署时建议用只读挂载。保留下载清单、环境、来源授权和结果摘要。重新分发前核对各数据集的许可。未将原始单细胞矩阵或用户细胞装入技能。

```bash
python3 "$MLR/scripts/build_reference.py" --cache "$CACHE" --out "$BUILD/v1.0" \
  --download --workers 2 --rscript Rscript
python3 "$MLR/scripts/validate_reference.py" --reference "$BUILD/v1.0"
python3 "$MLR/scripts/build_explorer.py" --reference "$BUILD/v1.0" --out "$BUILD/explorer.html"
```

- `--download` 仅请求来源清单内的公开文件。已有缓存会校验 SHA-256。使用固定缓存时可省略下载选项。默认 Rscript 需能运行 Seurat、Matrix、data.table 和 batchelor。
- 可分段使用 `--stage sources`、`--stage profiles`、`--stage compile`。第三步自动写入清单及校验，`--stage seal` 仅供按组件构建的未封装目录使用。请勿在开启 Python 优化、禁用 assert 的环境中重建。版本清单是可复核的文件记录，算法或条目发生变动需另发版本。
- 复用现有来源重新编译时，可在独立的 `CACHE` 下把 `raw`、`provenance`、`processed`、`reconstructed` 和 `sample_profiles` 链接到完整版本的同名目录。将 `calibration` 保留为独立可写目录，执行 `--stage compile`。从原始数据重新构建时请使用独立的可写工作缓存。
- 原始输入在 `raw`，补充材料在 `provenance/literature`。`processed/*.h5ad` 按细胞保存表达和元数据。X 为 log 表达，`layers` 留存实际提供的输入层。`sample_profiles/*.h5ad` 保存来源分组的均值和检出率，`reconstructed` 保存候选成员、marker 及特征，`calibration` 保存留出明细。项目实测完整缓存约 11 GiB，重建时还需预留临时空间。

## 处理方法

1. 用 [原始文件清单](sources.tsv) 和 [补充清单](supplements.tsv) 固定来源和哈希。`gene_names.R` 核对 GSE124872 表达文件。`prepare_sources.py` 按数据集解析符号、显式输入层、样本、处理和时间，使用 `author_evidence.py` 及 `paper_sets.py` 回连作者标签和基因表。
2. `reconstruct.py` 对缺注释部分保留本地编号。常规候选要求至少 300 个检出基因且线粒体比例 ≤20%，按平均丰度分层选择 2,000 个变异特征。以固定种子 31415 在至多 25,000 个细胞上拟合 30 维 PCA，建立近邻图并运行 Leiden，分辨率 0.8。GSE211335 保留公开编号。GSE210341 单独运行 `tsukui_mnn.R`，使用 200–7,500 个检出基因的开区间和线粒体比例 <15%，fastMNN 取 d=50、k=20，最终按 38 维和 0.3 分辨率重建。候选簇只按 [审阅的成员摘要](reconstructed_membership.json) 对应。编号置换可按完全一致的成员重排。成员变化须重新核对标记与类型，并采用新版本。
3. `make_profiles.py` 检查复用的细胞，生成分来源、分样本、分处理和标签的表达谱。`compile_reference.py` 保留原始定义和别名。优先用可匹配的作者 marker，其余从来源分组平衡的均值差生成同类对照候选。正向取前 30、负向取前 15，保留未截断的候选表。缺少对应条码的发表程序不进入表达矩阵。
4. `identity_model.py` 用成年适用对照的共同特征训练。先在研究内等权平均同类分组，再在有覆盖的研究间平均中心化余弦相似度。各折重选每个标签的 32 个特征，去除留出标记和技术特征。只对初判为内皮的细胞用谱系内前 48 特征的并集和加权多项逻辑回归细分，C=0.25。查询缺失时原型在共同特征上归一化，内皮逻辑模型采用训练均值补缺。任一需要的特征集覆盖不足 70% 时停止相应映射。
5. 以来源单位和研究分别留出。按来源分组留出结果在正例及首选各至少 10 个、正例至少 3 个来源分组、最终接收至少 10 个且校准精确率 ≥90% 的约束下选取相似度和分差阈值。L1 被拒识时同步拒识 L2。至少两个可学的留出研究且汇总召回 ≥0.30 才进入 L2 主评价。校准数据用于选阈值和模型，不能当作独立终验。
6. `score_states.py` 使用 maxRank=1,500、并列平均秩。缺失特征按截断秩处理。对长度 n 的签名，分量等于各基因非负 `1500 − rank` 之和除以 `1500n − n(n+1)/2`。正负分量作差。任一非空方向覆盖不足一半，或原本有多个正向基因但实际不足两个时，X 返回 NA。单基因条目直接使用 log 表达，仅供诊断。
7. `subtypes.py` 仅对有同一父类、同一模型和同一实验的可比较互斥标签建组。每单位每标签最多抽 120 个细胞，以留出来源分组计算的标准化分数和前两名差距定阈值。至少 10 个正例、2 个分组、8 个真阳性且精确率 ≥90% 才启用。33 个比较组测试 84 个定义，81 个通过。签名在同一研究内确定，因此属于描述性校准。

## 检查

```bash
python3 -B -m unittest discover -s "$MLR/tests" -p 'test_*.py'
Rscript "$MLR/tests/test_reader.R" "$MLR"
```

构建环境记录在 [Python 版本](python_versions.txt) 和 [R 版本](R_versions.txt)。这些是实际验证环境，不要求所有查询方安装重建依赖。重新运行可能因数值库、求解器和图算法版本不同而得到不同的候选分区。保留原始摘要并核对差异。
