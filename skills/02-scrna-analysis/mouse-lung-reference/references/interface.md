# 版本、数据模型与调用接口

## 选择版本

`scripts/ref_store.py` 的 `resolve(reference, version)` 按显式路径、`MOUSE_LUNG_REFERENCE_DIR`、技能内置目录的顺序选择。传入版本父目录时默认选择 `v1.0`。传入一个现有版本目录或其 `manifest.json` 时直接读取它，并检查显式版本。找不到、版本不符或文件摘要不符时失败。使用者记录清单的 SHA-256。两个包即使版本字符串相同，只要摘要不同就需要分别管理。所有数据使用小鼠基因符号。

## 文件约定

| 包内文件 | 使用方式 |
|---|---|
| `manifest.json` | schema、物种、版本、维度、方向、文件字节数和 SHA-256。摘要用于核对完整性，不提供数字签名。 |
| `registry.json` 与 `registry.tsv.gz` | 每行或对象为一个定义。JSON 列表保留方向、顺序、父类型和别名。TSV 的多值字段用竖线分隔。 |
| `studies.tsv`、`models.json`、`taxonomy.tsv` | 文献和数据链接、模型名称、L1/L2 词表、父类族、同义名与留出标记。词表中的类型有不同的分类资格。 |
| `support.tsv.gz` | 按 ID、模型、研究、处理组、时间、组织汇总细胞和来源分组。`source_units` 列出来源单位。一个单位可能参与多行，跨行不可直接相加当作独立重复。 |
| `centroids.npz` | 521 条表达谱 × 3,984 个基因，`ids` 和 `genes` 定义顺序。`means` 为均值，`detection` 为检出率，`variance` 为来源分组间样本方差，`standardized` 为每行减均值并除 L2 范数的向量。无观测为 NaN。 |
| `centroids.tsv.gz` | 仅均值，方向为基因 × 表达谱，第一列 `gene`。缺测为 NA。 |
| `markers.tsv.gz` | 候选基因长表。`direction` 为 +/-，`rank` 保留组内顺序，`used` 指明实际评分基因。 |
| `identity.npz`、`calibration.tsv`、`training_blocks.tsv.gz`、`transfer.tsv` | L1/L2 训练原型、内皮判别参数、拒识规则、训练分组和留出结果。`centroids.npz` 不能替代专用分类器。 |
| `subtypes.json` 与 `subtype_calibration.tsv` | 研究内互斥组、标准化和拒识规则、各标签校准支持与局限。 |
| `sources.tsv`、`supplements.tsv`、`atlas_origins.tsv`、`exclusions.tsv` | 原始文件、补充材料及摘要，混合图谱来源，数值构建中排除的未分配或低质量群。 |

## Python

```python
import os, sys
sys.path.insert(0, os.path.join(os.environ["MLR"], "scripts"))
from mouse_lung_reference import MouseLungReference

ref = MouseLungReference(version="1.0")
rows = list(ref.query(celltype="AT2", study="GSE168299", arm="RA", time="10mo"))
support = ref.support(rows[0]["id"])
ids = [r["id"] for r in rows if r["has_profile"]]
ids, genes, means = ref.matrix(ids, genes=["Sftpc", "Ager"])
print(ref.version, ref.manifest_sha256, means.shape)
```

先 `export MLR=/实际路径/mouse-lung-reference`。`query` 还支持自由词、`model`、`cellclass`、`kind`、`grade` 和 `gene`。`matrix` 保留请求顺序。缺少整条表达谱或精简包没有的基因会报错。单个来源没测到该基因时返回 NaN。

## R

```r
root <- Sys.getenv("MLR")
source(file.path(root, "scripts/read_reference.R"))
ref <- read_mouse_lung_reference(path=file.path(root, "references"), version="1.0",
    celltype="AT2", study="GSE168299", matrices=TRUE)
ref$centroids["Sftpc", , drop=FALSE]
ref$support
```

R 读取需要 `jsonlite` 和 `digest`。表达矩阵按列只返回有实测代表谱的条目。`registry` 保留符合条件的无谱条目。

## 命令行

`lookup.py` 与 `export_reference.py` 支持 `all/model/study/cellclass/celltype/gene/state/id/search`。加 `--model`、`--study`、`--celltype`、`--grade`、`--kind`、`--arm` 或 `--time` 相交筛选。处理组与时间使用来源原值，必须在同一行有非零细胞支持。筛中某条目后 `--support` 返回该条目其余组别和时间，方便对照。`gene` 检索正式计分集，完整候选基因查 `markers.tsv.gz`。

导出格式为 `registry`、`markers`、`support`、`centroids`、`npz`、`json` 或 `gmt`。文本输出以 `.gz` 结尾时压缩。正负向 GMT 分行，单独运行普通富集时请先明确要使用哪一方向。默认不覆盖已有导出文件。

## 查询输出

- `assignments.tsv.gz` 包含 L1/L2 首选、次选、分差、来源独立原型诊断、拒识原因、最终 `l1` 和 `l2`。`reference_parent`、`reference_label` 为主评价输入，`tier` 描述最相似类型的资格。`score_method` 区分相关性和内皮分数。`agreement` 的分母只包括拥有该类型及同谱系竞争类型的研究。分母为零时留空。
- `identity_scores.npz` 按 `cells` × `genes` 保存浮点分数。这里 `genes` 是兼容导出层的轨道名称，含类型、谱系和分差。内皮细分分数只解释预测为内皮谱系的细胞。`heldout.tsv.gz` 与 `marker_coverage.tsv` 用于独立留出标记诊断。
- `states.h5ad` 的 X 为细胞 × 条目，`var_names` 为参考 ID。正负分量分存 `layers["positive"]` 和 `layers["negative"]`。单基因条目在 X 中直接使用 log 表达。以 `var.usable` 和 `score_coverage.tsv` 检查覆盖，不能将缺失填成零。`mapping.json` 与 H5AD 的 `uns` 记录版本信息。
- `subtypes.tsv.gz` 每行对应细胞和一个适用的 `comparison`。`top` 仅表示最高分，`call` 才是阈值后的 ID 或 `unknown`。不符合父类型的细胞没有该行。`subtype_coverage.json` 汇总受检与通过数。

`input_matrix` 默认 `--layer counts` 表示 X 是计数，`--layer log1p` 表示 X 是已归一化的 log 值。若原始计数在其他层，使用其名称。层名本身为 `counts` 或 `log1p` 时可用 `--layer layer:counts` 或 `--layer layer:log1p` 显式读取该计数层。合并重复符号须在计数尺度进行，已 log 的重复符号会拒绝。
