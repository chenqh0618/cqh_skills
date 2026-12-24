"""Create the shared reference entry page from the release inventories."""
from pathlib import Path
import json,csv
import pandas as pd
from ref_store import read,protect_outputs,digest
def overview(pack,root):
    protect_outputs(root)
    m=read(pack/'manifest.json')
    d=pd.read_table(pack/'dataset_summary.tsv')
    a=pd.read_table(pack/'registry.tsv.gz')
    old=d[d.unit_type!='meta_sample']
    nonnested=old[old.role!='nested']
    aggregate=d[d.unit_type=='meta_sample']
    e=a.groupby('grade').size()
    formats=len(read(pack/'models.json'))
    definitions=len(a)
    studies=m['study_records']
    note=f"""# 人肺组织单细胞参考 v{m['version']}

[离线检索与表达对照](explorer/index.html) · [研究与文献](studies.tsv) · [研究与验证工作簿](reference_guide.xlsx) · [数据索引](dataset_summary.tsv) · [验证图表](public_validation.pdf) · [验证报告](validation.md)

本库提供原代人肺组织 scRNA、snRNA 和单列的聚合参考。{studies} 条研究记录、{formats} 个检索场景、{definitions:,} 条定义，其中 {m['profiles']:,} 条有实测代表表达。研究记录包含原始队列、汇总图谱、二次分析和只贡献基因表的研究。

## 先选任务

- **确定身份**。选择成人、胎肺或出生后未成年模型，输入未整合的 RNA。四个主要谱系分别为上皮、内皮、间质和免疫。成人有 36 个可用于跨研究映射的主要细分身份，胎肺和儿童各 20 个。保留拒识。成人主要身份不含中性粒细胞，单核调用需做[髓系复核](interface.md#成人髓系复核)。胎肺和一日龄新生儿细分标签的外部召回较低，应先看验证结果。
- **比较吸烟与停烟**。先限定取材和疾病，再选人。GSE173896 有 13 名既往吸烟者的停烟月数，GSE302339 有 26 名可用供体的戒烟年份。月份和日历年不是同一指标。病例来自横断面，不能推出恢复速度。
- **查询病理状态**。单列肺气肿、COPD、IPF、其他间质病、BPD 及感染相关肺组织。手术非肿瘤组织只作情境参考和补充验证。原文签名、图谱与本地候选分开比较。见 [证据说明](evidence.md)。
- **加载矩阵**。先按 [清单](matrices.tsv) 确认来源、观测单位、原始层、基因数和分组，再读取对应 H5AD。模型和签名的命令及 R/Python 示例见 [接口](interface.md)。

## 实际口径

|类别|本版记录|
|---|---:|
|有原始作者分群支持的定义|{e['author']:,}|
|图谱定义|{e['atlas']:,}|
|文献基因表或程序|{e['paper']:,}|
|本地映射或对比候选|{e['candidate']:,}|
|表达文件及一一对应的样本块文件|各 {len(d)} 个|
|逐细胞或逐核文件，不含 metacell|{len(old)} 个|
|逐细胞或逐核观测行，不含单列的 AT2 嵌套分支|{int(nonnested.observations.sum()):,}|
|单列的嵌套 AT2 观测|{int(old[old.role=='nested'].observations.sum()):,}|
|多人聚合文件|{len(aggregate)} 个，共 {int(aggregate.observations.sum()):,} 个 metacell|
|精简表达面板|{m['centroid_genes']:,} 个基因|

上表给出文件中的行数，包含未判定和仅供审计的观测。跨项目复用、技术重复、分选和合池会影响可比性，不能解释为独立样本或估计人群构成。LTRC 的两种发布口径单列。`unit_type` 不是 donor 的记录都不应作为个人统计。

## 文件导航

|文件或目录|用途|
|---|---|
|[studies.tsv](studies.tsv)、[screening.tsv](screening.tsv)|原始出处、复用、限制与重点排除|
|[clinical_coverage.tsv](clinical_coverage.tsv)、[sample_index.tsv.gz](sample_index.tsv.gz)、[source_units.tsv.gz](source_units.tsv.gz)|组别、来源单位、取材、年龄、吸烟史、可比样本与实际代表量|
|[label_crosswalk.tsv.gz](label_crosswalk.tsv.gz)、[taxonomy.tsv](taxonomy.tsv)|原始分群与父类，未进入参考的标签及原因|
|[registry.tsv.gz](registry.tsv.gz)、[support.tsv.gz](support.tsv.gz)、[markers.tsv.gz](markers.tsv.gz)|定义、样本块支持与方向 marker。多条定义可共享同一支持块|
|`processed/`、`sample_profiles/`|细胞或聚合观测与样本块均值。各队列分文件保存，禁用整库拼接计票|
|[calibration.tsv](calibration.tsv)、[external_summary.tsv](external_summary.tsv)、[external_labels.tsv](external_labels.tsv)|供体校准与独立外测，可比标签分母单列|
|[myeloid_review.tsv](myeloid_review.tsv)|成人作者标注的中性粒与单核细胞在不同供体及取材中的混淆和复核|
|[secondary_summary.tsv](secondary_summary.tsv)、[smoking_transfer.tsv](smoking_transfer.tsv)、[smoking_projected.tsv](smoking_projected.tsv)|病例与手术组织补充检验，已发表吸烟程序跨研究复核|
|`calibration/validation/`、`provenance/qc/`|混淆矩阵、逐细胞判定、条码匹配、年龄冲突及原始计数核对|
|[PubMed 检索](provenance/pubmed.tsv)、[GEO 检索](provenance/geo_search.tsv)、[ArrayExpress 补检](provenance/arrayexpress_search.tsv)|检索条件和候选索引。同目录包含相应的候选清单与可核对的记录|
|[来源文件](sources.tsv)、[配套表格](supplements.tsv)、[复建方法](rebuild.md)|文件地址、版本、大小、校验值和算法。`provenance/builder/` 为生成时脚本快照|
|[再使用说明](NOTICE.md)、[精简清单](manifest.json)、[完整校验值](SHA256SUMS)|署名、使用限制、模型与完整包的版本校验|

公共下载原件位于 `raw/`。原始混合归档可含被排除材料，使用筛选后的处理矩阵。共享的 HLCA 原件在同一 scRNA 库的 `ref/singler_lung/raw/HLCA_full.h5ad`，完整性摘要单独记录。逐细胞查询无需重新读取该文件。

## 本机调用

```bash
export HLR="$HOME/.agents/skills/human-lung-reference"
export HUMAN_LUNG_REFERENCE_DIR="/path/to/human_lung_reference/v1.0"
python3 "$HLR/scripts/lookup.py" study GSE173896 --condition COPD --smoking former --quit-min-months 24 --limit 3
python3 "$HLR/scripts/validate_reference.py" --version 1.0
```

精简清单 SHA-256 为 `{digest(pack/'manifest.json')}`。完整清单的摘要同时登记在共享资源目录。参考目录按只读使用，查询结果请写到独立项目。
"""
    (root/'README.md').write_text(note,encoding='utf-8')
