# 输入、后端和运行阶段

## 配置入口

[完整模板](../assets/reference_config.json)提供缺省值。JSON 可只写需覆盖的字段，对象按键合并，列表整体替换。相对输入路径以配置文件为根。每条策略选自己的 `backend` 和 `batch_key`。同方法的多种配置给不同的 `name`，只用英文、数字、下划线和连字符。

下面是一份混合示例。列名和基因只演示接口，实际使用时按项目核实。如无合适参照或程序，删除对应评价字段，缺项会反映在建议中。

```json
{
  "input": {
    "h5ad": "query.h5ad", "counts_layer": "counts",
    "unit_key": "animal", "batch_key": "batch", "condition_keys": ["time","treatment"],
    "species": "Mus musculus", "tissue": "lung", "celltypes": ["AT1","AT2"]
  },
  "hvg": {"batch_key": "batch"},
  "seurat": {"normalization_key": "batch"},
  "strategies": [
    {"backend": "seurat", "method": "none"},
    {"backend": "seurat", "method": "rpca", "params": {"k.weight": 50}},
    {"backend": "scanpy", "method": "none"},
    {"backend": "scanpy", "method": "harmony", "batch_key": "batch"},
    {"backend": "scanpy", "method": "harmony", "name": "harmony_animal", "batch_key": "animal"}
  ],
  "grid": {"hvg": [2000], "pca_fit": 40, "integration_dims": 30,
           "dims_use": [15,30], "k": [15,30], "resolutions": [0.2,0.4,0.8]},
  "panels": {"preset": "mouse_lung"},
  "reference_policy": {"scope": "Epithelial"},
  "evaluation": {"protected_labels": ["AT1","AT2"],
    "contrast": {"group":"treatment","test":"cs","control":"control","strata":["time"]}}
}
```

输入换为 `"seurat_rds": "query.rds", "assay": "RNA"` 时去掉 `h5ad`。可只选一个后端。未写 `backend` 时 H5AD 默认 Scanpy，RDS 默认 Seurat。省略整个 `strategies` 时，H5AD 用未校正、Harmony、Scanorama，RDS 用 LogNormalize 搭配未校正、Harmony、RPCA。跨后端共用同一份输入。不得拼接两批不同筛选的结果冒充同一比较。

- H5AD 必须有完整基因的 RNA 计数。层可指定名称、`X` 或 `raw.X`。后者读取 `raw.var`。先查来源，整数检查不足以鉴别计数。RDS 读取 Seurat 指定 assay 的 counts，多个 counts 层需基因集相同且细胞不重叠。RDS 会启动 R 导出稀疏矩阵，保留原始键。
- `cells_file` 为含字符串 `cell_id` 的 TSV 或 TSV.GZ，按清单顺序读取。也可用 `obs_filter`，例如 `{"lineage":["Epithelial"], "time":["2M","4M"]}`，列内并集、跨列交集。两项互斥。未指定时用全部细胞。缺失或重复 ID、负数、分数计数及空文库均需先定位。
- `symbol_key` 可指定 feature 注释列。相同符号按原始计数合并并核对每细胞总数，未映射项保留原 ID，退出 HVG。符号大小写用于面板精确匹配。建模默认排除线粒体、胞质核糖体蛋白、Sry 等性别标记及显式预留基因。提供 `chromosome_key` 时线粒体按染色体识别。项目额外排除项写入 `hvg_exclusions.extra_symbols`。核对 `features.tsv.gz`、每个空间的 `hvg_file`、实际载荷与 `marker_overlap.tsv`。
- `unit_key` 是独立动物、样本或供体，缺失时显式设 null。整合使用 `batch_key`，仅做未校正分析且无该列时设 null。若批次与处理、时间或供体混杂，注明不能分别识别的效应。`condition_keys` 只用于设计检查与评价分层，不是模型约束。
- 共用 RNA 为每细胞按 `normalization.target_sum` 缩放后取自然对数 log1p。完整矩阵和 counts 在 `fit/rna.h5ad`。新任务先确定[面板](panels-and-plots.md)和[验证规则](evaluation.md)，不要在看过结果后把同一信号称为独立证据。

## 后端差异

| 方面 | Seurat | Scanpy |
|---|---|---|
| 预处理 | `LogNormalize` 或 `SCT`。VST 或 SCT 逐归一化单位排名，按进入前 N 的单位数及中位排名选择合格基因。SCT 使用 PrepSCTIntegration 补齐共同残差 | `log1p`、`log1p_scaled`、解析 `pearson` 残差，scVI 用 `counts`。HVG 选择 `seurat` 或 `seurat_v3`，可按 `hvg.batch_key` 分层，按命中数、中位数和有效层数合并 |
| 表示 | 未校正 PCA、R Harmony 或 RPCA 锚点与 IntegrateEmbeddings | 未校正 PCA、harmonypy、Scanorama、scVI、BBKNN |
| 分区 | FindNeighbors SNN，`k.param=k`，FindClusters 算法 4、leidenbase、modularity | 常规图 n_neighbors=k+1，预留自身，igraph 无向加权 Leiden modularity |
| 种子复核 | 重新读取原始 Graph RDS | 读取校验后的稀疏图 |

- Seurat 的 `normalization_key` 默认使用全局 `input.batch_key`。SCT 和 RPCA 同用时，该分支需按同一分组拟合 SCT。不同分组可另建配置并核对各自基线。Harmony 可独立更改整合分组。RPCA 的 `k.anchor`、`k.score`、`k.weight` 受批次大小和锚点数量约束，失败原因在 `seurat.log` 与分支表。Seurat 内部 gene ID 用 `g` 加一基索引，按模型特征表还原原始符号，防止对象自动改名。
- `pca_fit` 小于细胞数和 HVG 数。Harmony、Scanorama 和 RPCA 用 `integration_dims`，仅由 `dims_use` 决定下游维度。策略可分别覆盖 `dims_use` 与 `k`。模型特有参数写入 `params`。稀疏组合以 `--check` 的分支表为准，查看 `fit.json` 的实际参数。SCT 和解析 Pearson 残差是两种不同方法。
- scVI 每个指定潜维数独立用计数训练。检查训练预算、日志和收敛，不能仅据接口成功认定充分训练。BBKNN 按 `neighbors_within_batch` 建原生图，不展开普通 k。只参加分区、簇富集和稳定性评价。UMAP 使用原图，不给它分配校正欧氏坐标、kNN 纯度或 t-SNE。
- 匹配的未校正对照须在相同后端、预处理、实际 HVG 清单和维度内。分区另匹配 k 和 resolution。对照不足保留缺项。跨后端只比较实际流程结果，同名参数数值未必等价。

## 环境

统一 CLI 使用 Python 3.11 或 3.12。可在独立环境按[依赖表](../scripts/requirements.txt)安装。Seurat 单独拟合与数值评价使用公共 Python 依赖和 R，普通 Scanpy 任务不启动 R。UCell 用 pyUCell，普通 UMAP 用 umap-learn，t-SNE 用 scikit-learn。需要 BBKNN、scVI 或 seurat_v3 时分别准备 bbknn、与硬件相符的 PyTorch 和 scvi-tools、scikit-misc。

R 侧需 Seurat 5、SeuratObject、Matrix、jsonlite、leidenbase，按需准备 harmony、sctransform、glmGamPoi。选择 `seurat.rscript`，或设 `SCRNA_RSCRIPT` 为可按 `Rscript 脚本 参数…` 接收参数的可执行文件。若项目提供 `bash 启动器 -f 脚本 --args 参数…`，将 `SCRNA_R_LAUNCHER` 设为启动器路径并留空前两项。原图复核与拟合使用相同环境。R 的整合依赖与 Python 的包相互独立。预检验证配置与输入，不能保证所有原生方法成功。

## 验证与复用

```bash
S="$SCRNA_COMPARE_DIR/scripts"
"$PY" -B "$S/run_compare.py" compare.json --check
"$PY" -B "$S/run_compare.py" compare.json --stage screen --out screen_01
"$PY" -B "$S/run_compare.py" compare.json --stage evaluate --reuse-fit screen_01/fit --out eval_01
"$PY" -B "$S/run_compare.py" compare.json --stage render --from-evaluation eval_01 --out site_01
```

- 数值阶段可以同时将 `embedding.umap` 和 `embedding.tsne` 设为 null。渲染时再启用至少一个，BBKNN 需要 UMAP。可直接使用 `--stage full` 一次计算、评价、生成信号排名和页面。`evaluate` 或 `render` 加 `--rank-signals` 可单独启用排名。读取 `evaluation/decisions.tsv` 不依赖网页。
- `--stage fit` 只保留模型、原图和原始分区。`--reuse-fit` 复核输入、特征、拟合计划、实际软件、训练代码和产物摘要。更改预留基因、用于拟合的设置或需增加元数据列时重新拟合。单独修改展示参数不会改变拟合签名。渲染复用核验 `evaluated.json`，更改生物学设置时重新评价。保留引用中的原目录和相对位置。
- 用 `fit/design.tsv` 检查实际独立单位、整合分组和条件的交叉。检查 `requested.json`、`resolved.json`、`run.json`、`branches.tsv`、`fit/fit.json`、`evaluation/coverage.tsv`。部分成功返回 2，命令行错误也可返回 2，检查状态记录。失败分支不降级为未校正空间。若展示失败而已取得完整 `evaluated.json`，可修复后单独渲染。不要覆盖既有结果。
- 用 `"$PY" -B "$S/load_branch.py" screen_01/fit --branch 分支ID --out chosen.h5ad` 装回原始表示、图及分区。加 `--layouts site_01` 可同时装入已核验的展示坐标。`scripts/evaluate_strategies.py` 也可[复核历史清单](evaluation.md#手动清单)。
- 配置 R 启动器后可额外运行混合后端测试。维护时用 `"$PY" -B -m unittest discover -s "$S" -p 'test_*.py'`，按实际后端抽查代表性输入、输出覆盖、细胞和特征对齐、基线、原图重放与推荐。展示验收见[浏览器检查](viewer.md#验证)。
