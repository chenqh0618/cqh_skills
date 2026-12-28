---
name: ccs-barcode-phylogeny
description: "仅在用户指名 ccs-barcode-phylogeny 时使用。读取 ccs-barcode-consensus 输出或固定坐标共识清单及细胞类型注释，按样本建立 HMF9、HMF10 与双靶拼接的 DNA 单倍型多叉树。支持近零枝折叠、UFBoot 严格多数共识、两法对照和离线图册。"
disable-model-invocation: true
---

# CCS 单倍型谱系树

1. **确定输入。** 优先使用已完成的 `ccs-barcode-consensus` 根目录和逐细胞类型注释。单方法目录自动识别，多方法默认取 `fast`，可指定 `cluster_based` 或 `previous`。只有独立文件时按[输入契约](references/workflow.md)填写清单。使用固定参考坐标，变长分子 FASTA 不能用于本流程。
2. **检查参考和范围。** 优先用样本特异参考。缺失时需要原参考和筛选 celltype 前的全部通过细胞，按单一替代碱基严格超过 60% 重估。逐样本建树，默认合并所选类型，相同单倍型保留各类型成员数。默认运行可用单靶、双靶拼接和定向替换 ≥1、≥2 两档。
3. **预检并运行。** 将[配置示例](assets/config.example.json)复制到分析目录，路径相对配置文件解析。检查预检输出的注释匹配、参考来源、组合大小、可建树组数。使用 Linux、Python、IQ-TREE 3 和 Node.js，见[环境与操作](references/workflow.md)。

```bash
conda run -n ccs-barcode-phylogeny python -B "<技能目录>/scripts/run_phylogeny.py" --config analysis.json --dry-run
conda run -n ccs-barcode-phylogeny python -B "<技能目录>/scripts/run_phylogeny.py" --config analysis.json --resume
```

默认 `--polytomy`。可切换为 `--consensus50` 或 `--both`，后者共享一次搜索。G4 先跑 1000，未收敛再跑 2000，仍未收敛才切换 G 值。完整参数、重试顺序和分枝定义见[算法与结果](references/analysis.md)。

4. **核验交付。** 确认 `run_manifest.json` 为 complete、`validation.json` 为 passed。交付 `results.html`、`atlas.html`、`phylogeny.xlsx` 和 `offline.zip`。分别报告去重入树细胞、单倍型、收敛状态、无可检验内部枝、跳过原因、模型边界和参考支持警告。标出改用其他 G 值的组。相同序列、树上相邻或多叉不能单独证明克隆关系或分化顺序。

维护和回归测试见[验证](references/validation.md)。旧版二元 NJ、ML、MP 的输入和命令见[归档版本](https://github.com/chenqh0618/cqh_skills/tree/archive-ccs-barcode-phylogeny-20261228/skills/03-ccs-barcodes/ccs-barcode-phylogeny)。
