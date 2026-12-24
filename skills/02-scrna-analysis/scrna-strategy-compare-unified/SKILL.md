---
name: scrna-strategy-compare-unified
description: "在同一批 scRNA 细胞上比较多种整合流程、建图或聚类参数，解释哪些细胞和生物学信号改变，并按用途选择方案。可单用 Seurat、Scanpy 或联合比较，支持复核已有分区和离线双策略页面。适用于选参和策略比较，单方案分析、独立注释和差异检验另行处理。"
---

# scRNA 整合策略比较

先明确要支持的下游判断。分开评价身份图谱、工作分区和类型内状态。有处理对比时另判效应保留。用户明确点名旧版时使用对应旧版。输入只读，遵从项目输出约定。

## 设计比较

1. 从项目记录核实 counts、物种、组织、独立动物或供体、文库和处理条件。只筛选一次。各分支共用 cell ID、未整合 RNA、参考标签和样本分母。没有独立单位用 `unit_key: null`，仅作描述。
2. 用[配置示例与后端规则](references/analysis.md)和[模板](assets/reference_config.json)准备任务目录内的 JSON。优先采用用户和项目设定。保留同口径未校正对照。不同后端的 k、图和分辨率各有含义。选择影响判断的小网格后再扩展。
3. 拟合前按[证据与选择规则](references/evaluation.md)确定参照、要保护的稀有身份、状态程序、同期对比和预留基因。核对[面板与物种](references/panels-and-plots.md)。小鼠肺默认按[分层参考](references/unified-reference.md)调用独立的 `mouse-lung-reference`。成人肺可选人肺面板。其他组织优先使用项目定义。

## 运行

将 `SCRNA_COMPARE_DIR` 设为此目录的绝对路径，`PY` 设为项目 Python。Seurat 另需可执行的 `Rscript` 或 `SCRNA_RSCRIPT`。在任务目录运行，先说明预检得到的范围、分支和限制。每次写新目录。

```bash
S="$SCRNA_COMPARE_DIR/scripts"
"$PY" -B "$S/run_compare.py" compare.json --check
"$PY" -B "$S/run_compare.py" compare.json --out run_01
```

默认 `evaluate` 完成数值比较。只算模型用 `--stage fit`，只初筛用 `--stage screen`。改评价用 `--reuse-fit run_01/fit`，仅补页面用 `--stage render --from-evaluation run_01`。要全量信号排名及页面可一次用 `--stage full`。只更新已有 HTML 见[查看器](references/viewer.md)。

## 回答选参问题

- 先核对 `run.json`、`branches.tsv` 和 `evaluation/all_partitions.tsv.gz`。检查每个全量 F1 近优分区及其对照是否入围，核对实际重放和缺项。初筛结果不作最终推荐。
- 从 `evaluation/decisions.tsv` 逐用途说明首选、可替代方案、与未校正基线的得失和限制。结合[跨策略表](references/evaluation.md#跨策略比较)指出具体哪些簇拆分或合并、哪些细胞依赖参数、哪些结论稳定。重点复核拒识分母、稀有群体、最不稳定簇、预留标记和逐样本效应偏移。
- 证据不足时明确无法优选的用途。不要用二维外观、单项混合、单基因富集或一个总分替代判断。留出发生在评价阶段。条件分层不会约束整合，正式处理推断回到逐样本观测。
- 按请求交付参数、对比表、失败清单和结论。页面连同整个 `site/` 交付。已完成的工作按[验证与复用](references/analysis.md#验证与复用)核对，保留历史版本。
