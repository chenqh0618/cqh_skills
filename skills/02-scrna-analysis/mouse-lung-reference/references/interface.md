# 版本、数据模型与调用接口

## 按主机配置完整参考

技能内置可离线使用的精简包。完整 v1.0 约 10.76 GiB，需另行提供现有本机版本目录或已挂载的共享目录。可将同一份参考作为多个项目的只读输入。不要把用户配置或大矩阵放入技能目录。`configure_reference.py` 使用 Python 3.11 以上的标准库。

```bash
export MLR="$HOME/.agents/skills/mouse-lung-reference"
python3 "$MLR/scripts/configure_reference.py" set /path/to/ref/mouse_lung_reference/v1.0 --version 1.0 --full
python3 "$MLR/scripts/configure_reference.py" show
python3 "$MLR/scripts/configure_reference.py" check
python3 "$MLR/scripts/configure_reference.py" check --full
```

- `set` 核对精简包、来源表、矩阵索引及完整目录文件列表，保存解析后的版本目录、主机名、版本，以及 `manifest.json`、`SHA256SUMS`、`matrices.tsv` 的 SHA-256。检查失败时保留原配置。`set --full` 额外逐文件计算校验和。完整目录中应保留校验表列出的原始结构，避免添加输出文件。
- `show` 显示当前使用的路径、来源、版本、精简或完整类型和配置位置。`check` 复核精简模型及签名。`check --full` 需要完整目录，逐文件验证大矩阵及其他来源。日常读取只核对所绑定的三个清单摘要、矩阵路径和所用参考文件，无需每次扫描全部表达数据。
- 配置位于 `$XDG_CONFIG_HOME/mouse-lung-reference/hosts/<主机名>.json`，默认根目录为 `~/.config`。按用户和主机名区分，换服务器后重新执行一次 `set`。移动已绑定目录或切换版本后也要重新执行 `set`。`python3 "$MLR/scripts/configure_reference.py" unset` 仅移除本机绑定。
- 路径优先级从高到低为命令行 `--reference` 或 API 的显式路径、环境变量 `MOUSE_LUNG_REFERENCE_DIR`、当前主机配置、内置精简包。若环境变量仍存在，修改主机配置不会覆盖它。显式路径和环境变量可指向精简包或完整包。可传版本目录、其中的 `manifest.json` 或包含 `v1.0/` 的父目录。传父目录时以 `--version` 选择版本，省略时使用 `1.0`。
- 当前选中的参考不存在、版本不符、清单被替换或挂载失效时停止。可检查挂载、明确指定其他参考或解除绑定。记录实际 `manifest.json` 的 SHA-256，同版本号且摘要不同的包需分别管理。完整检查只能核对当前校验表，获取新版本时还应核对可信来源。所有数据使用小鼠基因符号。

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

完整版本另有 `matrices.tsv`。其中 `processed/` 的 17 份 H5AD 按细胞保存表达，`sample_profiles/` 的 19 份 H5AD 按来源单位和标签保存均值与检出率。按 `study`、`dataset` 和 `branch` 选取数据，区分原始与候选分支。各分支之间可能复用细胞。`input_layer` 记录实际输入尺度。`raw/` 下的原始 H5AD 不计入上述加工矩阵。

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
print(ref.path, ref.version, ref.manifest_sha256, means.shape)
```

先 `export MLR=/实际路径/mouse-lung-reference`。`query` 还支持自由词、`model`、`cellclass`、`kind`、`grade` 和 `gene`。`matrix` 保留请求顺序。缺少整条表达谱或精简包没有的基因会报错。单个来源没测到该基因时返回 NaN。

使用已配置的完整参考时，可按需读取单个来源的分组矩阵。

```python
import csv
import anndata as ad

with (ref.path / "matrices.tsv").open(encoding="utf8") as f:
    row, = [r for r in csv.DictReader(f, delimiter="\t")
            if r["dataset"] == "GSE168299" and r["branch"] == "original"]
profiles = ad.read_h5ad(ref.path / row["path"])
print(profiles.shape, profiles.layers["fraction"].shape)
```

## R

```r
root <- Sys.getenv("MLR")
source(file.path(root, "scripts/read_reference.R"))
ref <- read_mouse_lung_reference(version="1.0",
    celltype="AT2", study="GSE168299", matrices=TRUE)
ref$centroids["Sftpc", , drop=FALSE]
ref$support
```

R 读取需要 `jsonlite` 和 `digest`。`ref$path` 和 `ref$manifest_sha256` 记录实际目录和版本摘要。`path=` 可显式覆盖默认选择。表达矩阵按列只返回有实测代表谱的条目。`registry` 保留符合条件的无谱条目。

## 命令行

`lookup.py` 与 `export_reference.py` 支持 `all/model/study/cellclass/celltype/gene/state/id/search`。加 `--model`、`--study`、`--celltype`、`--grade`、`--kind`、`--arm` 或 `--time` 相交筛选。处理组与时间使用来源原值，必须在同一行有非零细胞支持。筛中某条目后 `--support` 返回该条目其余组别和时间，方便对照。`gene` 检索正式计分集，完整候选基因查 `markers.tsv.gz`。

导出格式为 `registry`、`markers`、`support`、`centroids`、`npz`、`json` 或 `gmt`。文本输出以 `.gz` 结尾时压缩。正负向 GMT 分行，单独运行普通富集时请先明确要使用哪一方向。默认不覆盖已有导出文件。

## 查询输出

- `assignments.tsv.gz` 包含 L1/L2 首选、次选、分差、来源独立原型诊断、拒识原因、最终 `l1` 和 `l2`。`reference_parent`、`reference_label` 为主评价输入，`tier` 描述最相似类型的资格。`score_method` 区分相关性和内皮分数。`agreement` 的分母只包括拥有该类型及同谱系竞争类型的研究。分母为零时留空。
- `identity_scores.npz` 按 `cells` × `genes` 保存浮点分数。这里 `genes` 是兼容导出层的轨道名称，含类型、谱系和分差。内皮细分分数只解释预测为内皮谱系的细胞。`heldout.tsv.gz` 与 `marker_coverage.tsv` 用于独立留出标记诊断。
- `states.h5ad` 的 X 为细胞 × 条目，`var_names` 为参考 ID。正负分量分存 `layers["positive"]` 和 `layers["negative"]`。单基因条目在 X 中直接使用 log 表达。以 `var.usable` 和 `score_coverage.tsv` 检查覆盖，不能将缺失填成零。`mapping.json` 与 H5AD 的 `uns` 记录版本信息。
- `subtypes.tsv.gz` 每行对应细胞和一个适用的 `comparison`。`top` 仅表示最高分，`call` 才是阈值后的 ID 或 `unknown`。不符合父类型的细胞没有该行。`subtype_coverage.json` 汇总受检与通过数。

`input_matrix` 默认 `--layer counts` 表示 X 是计数，`--layer log1p` 表示 X 是已归一化的 log 值。若原始计数在其他层，使用其名称。层名本身为 `counts` 或 `log1p` 时可用 `--layer layer:counts` 或 `--layer layer:log1p` 显式读取该计数层。合并重复符号须在计数尺度进行，已 log 的重复符号会拒绝。
