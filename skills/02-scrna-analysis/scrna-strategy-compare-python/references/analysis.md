# 输入、计算与复用

## 环境与命令

在任务目录执行。`SCRNA_COMPARE_DIR` 是技能根目录，`PY` 是项目 Python。沿用能满足依赖的项目环境。若需要独立环境，可在项目约定的位置创建，以下以 Python 3.12 和 CPU 为例。核心流程只需 Python [依赖表](../scripts/requirements.txt)，网页运行无需 Node。BBKNN、scVI、seurat_v3 的额外依赖按所选分支安装。

```bash
python3.12 -m venv .venv
PY="$PWD/.venv/bin/python"
S="$SCRNA_COMPARE_DIR/scripts"
"$PY" -m pip install -r "$S/requirements.txt"
# 只为对应可选方法安装
"$PY" -m pip install 'bbknn>=1.6' scikit-misc
# scVI 先按硬件和项目环境选用匹配的 PyTorch
"$PY" -m pip install 'scvi-tools>=1.3,<1.5'
```

本次 CPU 验证组合包含 python 3.12.14、 anndata 0.13.5、 scanpy 1.12.6、 numpy 2.5.5、 scipy 1.18.1、 pandas 3.1.2、 scikit-learn 1.10.0、 igraph 1.0.0、 pyucell 0.8.0、 harmonypy 2.1.0、 scanorama 1.7.4、 scvi-tools 1.4.3、 torch 2.16.0+cpu、 bbknn 1.6.0、 scikit-misc 0.5.3。这些版本用于复核，其他兼容组合可用下面的测试确认。scVI 小样本短训练只验证接口和产物，不评价收敛或生物学质量。

```bash
"$PY" -B -m unittest discover -s "$S" -p "test_*.py"
```

[模板](../assets/reference_config.json)兼作缺省值。以下是一个可改写的小网格。字段名、物种和基因仅示范参数接口。在实际分析中保留用户和项目指定值。配置未列出的对象字段从模板补齐，列表整体替换，未知参数和重复 JSON 键报错。

```json
{
  "input": {
    "h5ad": "query.h5ad", "counts_layer": "counts",
    "unit_key": "donor", "batch_key": "library", "condition_keys": ["treatment"],
    "species": "Homo sapiens", "tissue": "blood"
  },
  "hvg": {"flavor": "seurat", "batch_key": "library"},
  "strategies": [
    {"method": "none"},
    {"method": "harmony", "params": {"theta": 2}},
    {"method": "scanorama", "params": {"knn": 15}},
    {"method": "bbknn", "params": {"neighbors_within_batch": 3}},
    {"method": "scvi", "dims_use": [20], "k": [15], "params": {"max_epochs": 100, "accelerator": "cpu"}}
  ],
  "grid": {"hvg": [2000], "pca_fit": 50, "integration_dims": 50, "dims_use": [20, 30],
           "k": [15, 30], "resolutions": [0.4, 0.8]},
  "embedding": {"umap": {"n_neighbors": 30, "min_dist": 0.3}, "tsne": {"perplexity": 30}},
  "panels": {"genes": ["CD3D", "CD79A"], "modules_file": "modules.json"},
  "evaluation": {"label": "upstream_type", "reference_kind": "internal"}
}
```

```bash
"$PY" -B "$S/run_compare.py" compare.json --check
"$PY" -B "$S/run_compare.py" compare.json --out run_01
```

预检会读所选计数和元数据并做归一化，列出软件版本、分支和已能识别的限制。它不拟合、不写结果，不能预判所有后端错误。小对象同步缩小 HVG、`pca_fit`、`integration_dims`、`dims_use`、图 k、展示邻域和评价 k。不要隐式缩小用户明确指定值。先运行一个有判断价值的小网格，再决定是否扩大。每一项计算都要保留明确的参数及失败原因。

## 固定细胞与表达层

- `input.h5ad` 应为 cells × RNA features，原始计数可在指定 `layers`，也可明确声明 `X` 或 `raw.X`。后者读 `raw.var`。AnnData 的 `raw` 字段名本身不保证为原始计数。核对生成记录。拒绝负数、非整数、非有限值及空文库。完整 RNA 包含非 HVG。针对只保留 HVG 的历史对象，回到可复核的原始矩阵按 ID 对齐。
- 从 10x H5、MTX 或其他格式开始时在任务内用 Scanpy/AnnData 转换。核对 RNA 模态、方向、条码、feature ID、基因组和文库标识。多库先按稳定 ID 对齐，登记缺失和技术性未测，避免交集丢基因或并集擅自填零。比如单个已核实的 10x RNA H5 用 `sc.read_10x_h5(path, gex_only=True)`，先保存原符号列，再用唯一的 `gene_ids` 作 var 索引。不要把软件补出的同名后缀当作新基因。
- `cells_file` 是带 `cell_id` 表头的 TSV/TSV.GZ，保留原字符串和清单顺序。或者指定 `obs_filter`，如 `{"lineage":["Epithelial"],"time":["2M","4M"]}`，同列取并集，跨列取交集，保留源对象顺序。两个入口都省略时用全部细胞。源对象、清单和结果各自检查唯一性。
- `unit_key` 是实际独立的动物或供体。无可核验单位时设为 null，不使用细胞、处理组或捕获库冒充生物重复。`batch_key` 是整合目标，在仅未校正策略中可为 null。`condition_keys` 用于标明需要保护的实验条件，只在评价中分层，不会自动约束整合模型。`hvg.batch_key` 控制特征排名分层，默认 null 表示合并排名。三种分组各自核实。批次与生物差异混杂时报告限制，保留未校正空间比较。
- 默认为 `var_names` 已是符号。显式设置 `symbol_key` 读取已有的同一物种及注释版本符号列。按精确符号合并重复行的原始计数，验证每个细胞的总量，保存原键映射。部分空符号或仍为 Ensembl ID 的项保留原 ID 和计数、标记 `unmapped`、排除建模。全为未映射 ID 时先补注释。未映射基因可能影响技术比例和面板覆盖。
- 完整表达按每细胞 `normalize_total(target_sum)` 和自然对数 `log1p` 保存至 `fit/rna.h5ad` 的 X，原始聚合计数保存至 `layers["counts"]`。保留使用到的 obs 字段。技术指标以该计数为准，nFeature 是检出的合并后基因数。参考端从计数按自己的固定口径映射。

## HVG 排除规则

按[模板](../assets/reference_config.json)逐类设置 `enabled`。线粒体优先读取完整的 `input.chromosome_key`，识别 M、MT、chrM、chrMT，否则按符号模式。核糖体匹配完整胞质 RPL/RPS 符号，包括 Rplp0、Rpsa，保留 Rps6ka3、Rps19bp1、MRPL/MRPS。性别标记按 `symbols_by_species` 对应物种的名单精确匹配，含 Sry，不排除整条 X/Y 染色体。匹配忽略大小写。其他物种按实际注释调整规则，查阅 `input.json` 的未配置提示。`extra_symbols` 加入项目排除表，核实 `extra_not_found` 和 `features.tsv.gz` 的命中项。技术比例独立使用注释掩码。

按每个 HVG 分层剔除被排除和方差为零的基因，再用 Scanpy 计算统计量。`seurat` 取 log1p 的标准化离散度，`seurat_v3` 取原始计数的标准化方差，后者需要 scikit-misc。按有限分数降序，同分按输入顺序。指定多个分层时，按进入各层前 N 的层数降序、可估排名中位数升序、有效层数降序取 N。该合并规则由本技能实现。候选不足直接报告失败。保存逐层排名、实际选中基因和 PCA 载荷。

## 策略和网格

每个 `strategies` 元素可设置唯一 `name`（英文、数字、下划线、连字符），可覆盖 `dims_use` 与 `k`，从而运行稀疏组合。同名方法比较不同参数时给不同名称。默认在每种 HVG 数目下比较所有指定策略。更换拟合维数、整合维数、展示参数或 HVG 口径时分开运行，注明比较范围。

| 方法 | 输入与产物 | 参数和适用范围 |
|---|---|---|
| `none` | HVG 上中心化 PCA，不校正 | 保留同预处理、同 HVG 数及同维度的未校正基线 |
| `harmony` | [harmonypy](https://github.com/slowkow/harmonypy) 校正 PCA | 支持 theta、lamb、sigma、nclust、max_iter_harmony 等。按实测矩阵形状识别方向，保存实际参数 |
| `scanorama` | [Scanorama](https://scanpy.readthedocs.io/en/stable/generated/scanpy.external.pp.scanorama_integrate.html) 在 PCA 上按批次整合 | `knn`、`sigma`、`alpha`、`approx`、`batch_size`。按批次分块后写回原始行号，检查块数和行数 |
| `scvi` | [SCVI](https://docs.scvi-tools.org/en/stable/api/reference/scvi.model.SCVI.html) 用共同 HVG 的整数计数和批次，输出模型及潜表示 | `normalization=counts`。每个指定维数单独训练，不截断一个更高维潜在空间。可配 `max_epochs`、`batch_size`、`n_layers`、`accelerator`、`gene_likelihood`。检查训练充分性 |
| `bbknn` | [BBKNN](https://scanpy.readthedocs.io/en/stable/generated/scanpy.external.pp.bbknn.html) 从 PCA 直接构建批次平衡图 | `neighbors_within_batch` 按批次指定，另可配 `trim`、`computation`，不展开普通图 k。UMAP 直接使用原图。无校正欧氏表示，省略 t-SNE、高维空间评分、L3 空间排名和欧氏 kNN 纯度 |

PCA 分支 `normalization` 取 `log1p`、`log1p_scaled` 或 `pearson`。前两者共用固定 log1p，其中 `log1p_scaled` 先按基因标准差缩放，再在 PCA 内隐式中心化。`pearson` 按全基因文库总量和基因总量得到独立期望 μ，按 `(x−μ)/sqrt(μ+μ²/θ)` 算解析 Pearson 残差并截到 ±√细胞数，分块只生成 HVG 部分，单个 float32 残差矩阵受 `max_dense_gib` 限制。该限制不包含 PCA 及其他内存。不同预处理使用同一选择规则得到的 HVG，便于比较。不要把 Pearson 残差称为 SCTransform，也不将 Scanorama 当作 RPCA 的复现。

`pca_fit` 须小于细胞数和 HVG 数。Harmony/Scanorama 以 `integration_dims` 输入，再用前 `dims_use` 维。Scanpy 普通图 `n_neighbors=k+1`，预留查询细胞本身，记录实际求图参数和稀疏图。UMAP 的 `n_neighbors` 单独设定，`tsne` 默认关闭。Leiden 在原始高维图上用 igraph、无向加权、modularity 和显式迭代数，二维坐标只用于绘图。每个 k 共享同一空间的布局，每个 resolution 独立保存。不同随机种子的重复只重算原图分区。

## 复用、失败和下游

- `run.json` 记录软件版本、输入摘要、耗时和范围。`requested.json`、`resolved.json` 分开保留用户请求和解析值。`fit/fit.json` 保存实际表示和图参数、细胞与基因顺序摘要、相对产物路径和校验值。scVI 的潜变量没有 PC 顺序意义。对比时看实际参数，特别注意后端返回与输入相同的坐标。
- `--fit-only` 可只保留计算，`--reuse-fit run_01/fit --out run_02` 校验签名后复用完整拟合。模块、排名阈值或图层修改可重算后半程。源数据、使用的 obs 列、训练代码、环境或网格改变会拒绝复用。单纯网页改动直接用旧清单生成，不触发分析。无论哪种方式都保留旧版。若新报告引用旧的 fit，保留两者相对位置供重建。发布只需整个 `site/`。
- 成功退出码 0，部分成功为 2，命令行误用也可能返回 2。检查 `run.json` 而非仅看退出码。失败看 `failure.log`、`fit/issues.log`、`reference_failure.log` 和 `branches.tsv`。没有成功分支时不生成伪结果。新增环境不要写入共享依赖。
- 按 `branches.tsv` 的实际 branch 列提取一个 H5AD。全基因 RNA、所选高维表示、原图、布局和所有原始 Leiden 标签一起装回，`uns["comparison_json"]` 记录语义。BBKNN 在 `obsm["X_pca"]` 保留图的输入，校正体现在 `obsp["connectivities"]`。可用 `sc.tl.leiden(..., adjacency=a.obsp["connectivities"])` 继续用原图。普通 UMAP 的邻域独立于 Leiden 图，重画时读取保存的坐标。

```bash
"$PY" -B "$S/load_branch.py" run_01/fit --branch none_h2000_d30_k15 --out chosen.h5ad
```
