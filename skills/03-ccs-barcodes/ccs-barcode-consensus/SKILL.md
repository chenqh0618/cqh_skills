---
name: ccs-barcode-consensus
description: "从 ccs-barcode-reads 的文库输出生成每个样本和靶标的逐细胞共识、C/G 谱系编码及离线质控。支持 fast 两层多数投票、cluster_based 通配符聚类、previous 逐事件加权投票，以及同批读段的两法或三法比较。"
---

# CCS 细胞共识与证据分层

## 1. 选择方法

输入为一个或多个已完成的 `ccs-barcode-reads` 文库输出根目录，每个目录含 `run_manifest.json`、`qc/` 和 `samples/`。只有原始 CCS 时先完成上游匹配。已有文库输出即可独立运行本技能。

三法沿用同一套 matched BAM、白名单、细胞和原始 UMI 归属、样本参考、有效 BED、谱系位点及碱基质量门槛。按样本和靶标分别调用。默认纳入全部匹配 reads，`match_grade=G1` 只纳入细胞精确匹配。保留 `used_for_reference=0` 的读段。

| `method` | 适用口径 |
|---|---|
| `fast`（默认） | 在 UMI 内、细胞内依次取实测碱基的严格多数，再检查同位支持 |
| `cluster_based` | 按定向状态求最大兼容簇，簇内按原始 UMI 归一化投实测碱基票。最大簇并列则不出序列 |
| `previous` | 对每个 SNV、插入和删除分别进行两层加权投票。覆盖但未接受变异的位置保留样本参考。默认有效区覆盖 ≥50% 且无事件冲突才通过 |
| `both` | 比较 `fast` 与 `cluster_based`，保留双法表结构 |
| `all` | 一次读取同批证据，运行三法并输出三组两两对照 |

前两种方法见[多数投票和聚类](references/consensus.md)。使用 `previous` 时先读[事件投票与序列重建](references/previous.md)，区分参考回填与实测支持。需要比较三法时直接使用 `all`。

## 2. 执行

按[运行与输入](references/workflow.md)核对文库、样本、GEM 分区及磁盘。从[配置示例](assets/config.example.json)复制到项目，填写 `runs`、新建结果路径 `output_dir` 和所需 `method`。路径相对配置文件解析。使用 Linux、Python ≥3.11 和 pysam，见[环境](assets/environment.yaml)。

```bash
python -B "<技能目录>/scripts/ccs_barcode_consensus.py" --config "<项目>/consensus.json" --dry-run
python -B "<技能目录>/scripts/ccs_barcode_consensus.py" --config "<项目>/consensus.json" --resume
```

## 3. 核验与交付

- 核对 `run_manifest.json`、`validation.json` 和离线 `report.html`。按[产物与统计口径](references/outputs.md)分别报告 `qc/sample_recovery.tsv` 的跨靶标去重细胞数和 `qc/sample_target_summary.tsv` 的逐靶标通过数。
- 交付完整样本目录。`samples/<sample>/<target>/<method>/cell_consensus.fasta.gz` 与 `cell_lineage.tsv.gz` 使用原参考坐标。`previous` 另交付应用插入和删除的 `cell_consensus.molecule.fasta.gz`，使用固定坐标序列定位谱系位点。
- 说明参考支持、单 UMI、补救匹配、选簇并列、参考回填和方法冲突对结论的影响。置信度描述支持强度，技术共识及共享组合本身不能证明克隆、相位或祖先关系。
- 维护技能时使用合成数据与已有小样，见[独立验证](references/validation.md)。
