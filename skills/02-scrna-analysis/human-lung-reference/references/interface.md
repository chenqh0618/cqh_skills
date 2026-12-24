# 人肺组织 v1.0 接口

## 选择参考和环境

`HLR` 为人肺技能目录。只读精简参考位于 `$HLR/references/v1.0`。按安装位置设置 HLR，激活满足依赖的环境。命令中的 `python` 也可替换成其他兼容解释器。使用 Python 3.11 及以上版本，查询只依赖标准库，映射、评分与矩阵操作使用 NumPy、SciPy、pandas、h5py、AnnData 和 threadpoolctl。重训另用 scikit-learn。R 读取需要 jsonlite 和 digest。

```bash
export HLR="$HOME/.agents/skills/human-lung-reference"
export PYTHONNOUSERSITE=1
python "$HLR/scripts/configure_reference.py" show
python "$HLR/scripts/validate_reference.py" --version 1.0
```

Python 命令、Python 读取器和 R 接口按如下顺序选择路径。

1. 显式的 `--reference`、`reference=` 或 R 的 `path=`。可以传版本目录、manifest.json 或含 v1.0 的上级目录。
2. 环境变量 `HUMAN_LUNG_REFERENCE_DIR`。
3. 当前主机的 `$XDG_CONFIG_HOME/human-lung-reference/hosts/<主机名>.json`，未设置 XDG 时使用 `~/.config`。绑定记录路径及三份清单的 SHA-256。`set` 确认完整性后才替换旧记录。`unset` 只移除本机绑定。
4. 内置精简参考。已指定的版本、绑定或路径不匹配时停止。临时使用内置版本可显式传 `--reference "$HLR/references/v1.0"`。

`configure_reference.py check --full` 复核完整包所有文件。`validate_reference.py` 复核矩阵维度、校准、样本边界、表间一致性及精简包哈希，另加 `--full` 还会扫描完整数据。所有输出请写入参考以外的新目录。

## 公开汇总版与本机参考

清单中的 `distribution=public-aggregate` 表示 GitHub 汇总版。此版沿用 v1.0 的条目、marker、模型和代表表达。`source_manifest_sha256` 记录来源清单摘要，运行记录应保存**实际选用的清单摘要**。供体去重、训练折隔离和临床记录的检查在打包前使用原版精简库完成，汇总版可验证条目与观测总量，无法据此重新核对单个供体。

为支持直接复制，汇总版将 `centroids.npz` 中的两轴和均值与 `centroids_detection.npz`、`centroids_variance.npz`、`centroids_standardized.npz` 分开存放。请保留全部文件。下方 Python 接口及 NPZ 导出可读取两种布局，R 直接读均值表。

## 查询与导出

```bash
python "$HLR/scripts/lookup.py" celltype AT2 --stage adult --model COPD --grade author --limit 5
python "$HLR/scripts/lookup.py" study GSE173896 --smoking former --quit-min-months 24 --support --limit 2
python "$HLR/scripts/lookup.py" study GSE302339 --quit-year 2009 --unit-type donor --support --limit 2
python "$HLR/scripts/lookup.py" model Cessation --grade paper --limit 4
python "$HLR/scripts/lookup.py" gene FABP4 --cellclass Immune --limit 8
python "$HLR/scripts/export_reference.py" study GSE173896 --condition COPD --smoking former --quit-min-months 24 --format support --out clinical.tsv.gz
python "$HLR/scripts/export_reference.py" celltype AT2 --stage adult --format centroids --out AT2.tsv.gz
python "$HLR/scripts/export_reference.py" all --grade paper --format gmt --out published.gmt
# 以下命令需要已绑定的完整库
python "$HLR/scripts/export_reference.py" study GSE173896 --celltype AT2 --condition COPD --smoking former --quit-min-months 24 --format profiles --genes SFTPC AGER --out AT2_blocks.tsv
```

模式有 `all/model/study/cellclass/celltype/gene/state/id/search`。`gene` 在条目实际使用的正、负 marker 内精确匹配，`search` 可查部分名称、别名和登录号。某基因未作为 marker 时仍可能存在于表达矩阵。发育阶段用 `adult/fetal/pediatric/unknown`。`--grade` 为 `author/atlas/paper/candidate`。`--kind` 为 `subtype/state/transition/program`。

`condition`、`smoking`、`tumor`、`donor_id`（仅含供体编号的本机参考）、`unit_type`、`assay`、`site`、`severity`、`quit_basis`、`quit_year` 和停烟时长上下界必须匹配同一条支持记录。停烟月数含两端，未知不能匹配任何数值。`--site` 按子串匹配。`condition` 针对原始分组，`model` 针对条目的研究场景。原文签名没有逐供体支持记录，样本过滤会将其排除。

|格式|输出|
|---|---|
|registry / json|完整定义和来源。JSON 中正、负基因是数组。|
|support|汇总版按条目和条件组合提供观测数与样本块数。不能跨条目相加为独立供体数。本机逐样本版可按 `dataset + block` 去重。|
|markers|按条目和方向列出排序、统计量、是否进入实际评分。|
|gmt|每一方向独立一行，名称为 ID 加 `_positive` 或 `_negative`。|
|centroids / npz|有实测表达的整条定义。TSV 为基因 × 条目，NPZ 为条目 × 基因，含均值、检出、方差、标准化值和两轴。|
|profiles|仅完整包。给定基因和条目后取样本块。`--field means` 或 `--field detection`。输出无数据的基因为 NA。|

同一条目内的样本筛选不会改变其总体均值。需要特定时长、单人或肺叶值时使用 `profiles`。按供体比较时，在同一类型、技术和分组内先按 `cells` 加权合并该人的多文库或组织块，再比较不同人。聚合样本、测序池、来源组和标本均按各自单位解释。`--replace` 仅供主动替换既有导出。

## Python

```python
from pathlib import Path
import os, sys
sys.path.insert(0, str(Path(os.environ["HLR"]) / "scripts"))
from human_lung_reference import HumanLungReference

ref = HumanLungReference(version="1.0")
entries = list(ref.query(study="GSE173896", celltype="AT2", condition="COPD",
                         smoking="former", quit_min_months=24))
ids = [r["id"] for r in entries if r["has_profile"]]
keys, genes, values = ref.matrix(ids, ["SFTPC", "AGER"], field="means")
print(ref.path, ref.manifest_sha256, keys, genes, values)
print(ref.support(ids[0])[0])
if (ref.path / "matrices.tsv").exists():
    blocks = ref.unit_frame(ids, ["SFTPC", "AGER"], smoking="former",
                            condition="COPD", quit_min_months=24)
    print(blocks[["donor_id", "quit_months", "cells", "SFTPC", "AGER"]])
```

`support(id)` 获取条目完整支持。`unit_frame` 重新传入所需的样本过滤。`matrix` 接受明确的列表，按请求顺序返回，字段为 `means/detection/variance/standardized`。缺少 ID、无表达的论文签名或精简面板外的基因会报错。面板内某来源未测的值用 NaN。方差为来源单位均值间的样本方差，只有一个单位时不可估。聚合 metacell 无单细胞检出率。

## R

```r
source(file.path(Sys.getenv("HLR"), "scripts", "read_reference.R"))
x <- read_human_lung_reference(version="1.0", study="GSE173896",
                               celltype="AT2", condition="COPD", smoking="former",
                               quit_min_months=24, matrices=TRUE)
print(x$manifest_sha256)
print(x$registry[, c("id", "name", "grade", "has_profile")])
print(unique(x$support[, c("unit_type", "quit_months", "cells", "blocks")]))
print(x$centroids[c("SFTPC", "AGER"), , drop=FALSE])
```

R 矩阵方向为基因 × 有实测谱的条目。用 ID 连接 registry 与矩阵列，不依赖顺序。选择 `matrices=FALSE` 可只读目录。读完整逐细胞矩阵时先用 `matrices.tsv` 筛选目标，再按 `path` 读取。跨环境读取以 H5AD 和 TSV 为准。

## 输入整理

输入 H5AD 的方向为细胞 × 人类基因符号。需要唯一、非空的细胞 ID。物种元数据存在时必须为人。优先使用保留完整基因的非负整数 RNA 计数。`--layer counts` 读 X，`--layer layer:counts` 读命名层。`--layer log1p` 仅接受 X 已按每细胞 10,000 归一化并取自然对数 log1p 的矩阵。重复符号应在计数上相加。出现 Ensembl ID 时先按同一版本的注释转换，不能用大写转换代替物种或同源关系。模型至少需要 70% 的身份特征，输入至少 3,000 个基因，此下限并不保证高变基因子集可用。

输入已经是人类基因符号时可直接映射。只要仍有未转换的 Ensembl ID 或空名，映射和评分都会要求核对，防止归一化时静默丢失计数。以下三种整理方式按实际注释来源任选其一，仅读取原始计数。输出另存于空目录。需要读命名层时加 `--layer layer:counts`。

```bash
# 与该 RNA 同版本的制表符分隔文件。两列名必须为 gene_id 和 symbol。
python "$HLR/scripts/prepare_symbols.py" raw.h5ad --gene-table gene_mapping.tsv --out converted
# 已在 var 中给出基因符号的文件。
python "$HLR/scripts/prepare_symbols.py" raw.h5ad --var-column gene_name --out converted
# 已核对过注释，确认剩余 ENSG 名称只是没有独立符号的占位名。
python "$HLR/scripts/prepare_symbols.py" annotated.h5ad --from-names --out converted
```

按表转换时，仅对纯人类 ENSG 编号移除末尾数字版本。无对应行或映射冲突时停止。表中已有的精确符号可与编号混合。不会按同源关系、大小写或旧别名猜测。按原始行顺序合并同名计数，排除无名和没有独立符号的行。`feature_map.tsv.gz` 保留输入及处理结果。`umi_check.tsv.gz` 可核对每细胞的原始、排除和保留量。`conversion.json` 另有哈希与零计数行数。输出 `converted/query.h5ad` 只带计数、细胞 ID、符号和物种，不写入原对象中的临床分组、聚类和其他元数据。核对此表后将下方 `input.h5ad` 替换为实际路径。

## 映射与评分

```bash
python "$HLR/scripts/map_reference.py" input.h5ad --stage adult --out mapped --version 1.0
python "$HLR/scripts/score_states.py" input.h5ad --out mapped --version 1.0 \
  --stage adult --assignments mapped/assignments.tsv.gz
```

- `assignments.tsv.gz` 为逐细胞结果。`reference_parent` 是 L1，`reference_label` 是有跨研究支持的 L2。`l2` 另含有限证据类型，`l2_top` 和 `l2_runner_up` 是备选。保留 `reference_reason`、`tier`、`l1_reason`、`l2_reason` 以及相近候选差距。`agreement` 仅在能比较的来源原型内统计。`score_method` 区分相似度与条件分类分数，不可把所有分数理解为概率。
- `identity_scores.npz` 的 `cells` 为行，兼容字段 `genes` 实际存放类型和诊断项名称，`values` 为矩阵。类型列为原型相关得分，`L2_score` 为选择最佳身份时的分数。`heldout.tsv.gz`、`marker_coverage.tsv` 保存未参与拟合的复核标记。`external_evidence.tsv` 将查询中各标签的细胞数与同阶段公开外测分母、拒识和一致性并列。它不会调整判定。`mapping.json` 记录输入文件与版本摘要、RNA 层、特征覆盖和类型计数。
- `states.h5ad` 以细胞为行，条目 ID 为列。X 为正向减负向，单基因条目另按方法说明取 log 表达。`layers/positive`、`layers/negative` 分别保留方向分量。`score_coverage.tsv` 给出缺失、可评分及变异标记。`scoring.json` 保存运行摘要。`--stage all` 会对所有阶段计算连续分数，不能改变映射使用的身份阶段。
- `subtypes.tsv.gz` 按细胞和 `comparison` 保存研究内部的候选、通过阈值的判定和分差，`subtype_coverage.json` 为通过量。只有提供匹配的 `--assignments` 时才作互斥判定。`call=unknown` 需保留。评分会核对输入、层、版本和身份结果哈希。
- 同一研究同一阶段、技术、条件及父类内才可比较互斥亚型。跨疾病、跨来源和跨平台的原始分数不能直接排成通用排序。表达程序可共存。对来源特异的程序按供体聚合并检查深度、年龄、吸烟、手术和技术混杂。

## 按谱系取分数

`--scope Epithelial` 选取上皮相关签名，所有输入细胞仍保留在文件中。只分析上皮细胞与作者或论文定义的状态时，可按下面的方式连接身份和条目。若还需要过渡与表达程序，在 `kind` 中显式加入 `transition` 和 `program`。样本数按供体计算，不能用通过映射的细胞数代替。

```python
from pathlib import Path
import os, sys
import pandas as pd
import anndata as ad

sys.path.insert(0, str(Path(os.environ["HLR"]) / "scripts"))
from human_lung_reference import HumanLungReference

ref = HumanLungReference(version="1.0")
dest = Path("mapped")
calls = pd.read_table(dest / "assignments.tsv.gz", dtype=str, keep_default_na=False,
                      index_col="cell_id")
scores = ad.read_h5ad(dest / "states.h5ad", backed="r")
try:
    assert scores.uns["manifest_sha256"] == ref.manifest_sha256
    assert calls.index.is_unique and set(calls.index) == set(scores.obs_names)
    meta = pd.DataFrame.from_dict(ref.entries, orient="index").loc[scores.var_names]
    rows = calls.loc[scores.obs_names, "reference_parent"].eq("Epithelial")
    cols = (meta.cellclass.eq("Epithelial") & meta.kind.eq("state") &
            meta.grade.isin(["author", "paper"]) & scores.var.usable)
    # 避免一次载入全部细胞、全部签名和三层矩阵。按列切片后再筛选行。
    x = scores.X[:, cols.to_numpy()][rows.to_numpy(), :]
    selected = pd.DataFrame(x, index=calls.loc[scores.obs_names].index[rows],
                            columns=scores.var_names[cols])
    print(selected.shape)
finally:
    scores.file.close()
```

上例按 `reference_parent` 选大谱系，保留 L2 拒识。要限定明确的二级身份，用 `reference_label` 并单独汇报未知比例。仅按名称查找时注意，`state` 查询模式还能匹配名称及别名，严格的类型过滤请另加 `--kind state`。

## 成人髓系复核

成人主要 L2 暂不含中性粒细胞。若组织中保留了中性粒细胞，单核调用容易混入这些细胞。运行成人映射后，先完成含免疫签名的评分，可使用全谱系或 `--scope Immune`。再运行下列命令。

```bash
python "$HLR/scripts/review_myeloid.py" mapped --version 1.0 --out myeloid_review.tsv.gz
```

输出逐细胞列出原映射及 PedDev 成人健康子集的四个签名分数。`difference` 为 Neutrophil 减去三条单核签名最高值。四条对应的 ID 依次为 `HLR1_903f968bd95bae`、`HLR1_e5a972f99748db`、`HLR1_ecde491ce3feb0` 和 `HLR1_739d473b27e355`。值越大越偏中性粒方向，仅用于在有髓系依据的群体内排查。不可据正负号切分身份或据此推断比例。该脚本保留所有细胞原始身份，不回写映射文件。复核证据及分母见[验证报告](validation.md#成人中性粒细胞与单核细胞)。
