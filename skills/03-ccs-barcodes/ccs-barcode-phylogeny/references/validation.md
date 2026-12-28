# 维护与验证

在技能目录下运行。自动化测试只生成合成序列，临时目录随测试清理。设置 `IQTREE` 可指定二进制路径，默认从 PATH 读取 iqtree3。若缺 IQ-TREE 或 Node.js，集成测试会标为跳过，应在完整环境补测。

```bash
python -B -m unittest discover -s tests -v
```

测试覆盖独立清单、上游交付校验、缺参考重估、严格 60% 边界、注释与重复键、定向掩码、缺口投影、拼接、混合末端、未建树组、搜索顺序和回退、严格过半支持、拓扑回读、续跑及损坏阶段重建。

同时检查 Codex 的 `agents/openai.yaml` 中 `allow_implicit_invocation: false` 与 Claude Code 的 `disable-model-invocation: true`。仅支持通用前置字段的校验器会把后一个字段报告为未知键。

## 独立交付检查

额外工具仅在维护时需要。将实际生成的 offline.zip 解压到一个空目录。在解压目录执行 `sha256sum -c SHA256SUMS`。以下命令在技能目录执行，最后一个参数为解压目录。

```bash
Rscript tests/check_trees.R /path/to/unpacked
python -B tests/check_workbook.py /path/to/unpacked
CHROME=/path/to/chromium node tests/check_atlas.cjs /path/to/unpacked
```

- R 需要 ape。独立核验叶集合、各二分、REF 中点定根、ML 末端距离、真实多叉节点和展示高度。
- Python 需要 openpyxl。回读工作簿的每张数据表，对照源 TSV 的所有行。
- Node.js 需要 playwright-core 和本机 Chromium。直接通过 file:// 打开本地页面，核对索引过滤、各布局和支持度折叠、节点与成员、离线链接、三种树文件导出。每个目录最多检查前 12 组，覆盖全跳过、单方法及双方法输出。

## 真实小样回归

用已完成的 fast、cluster_based、previous 各选含可建树和末端不足的样本靶标。对照既有独立结果核实参考改写、选中细胞和单倍型 FASTA。对已留存的重复树重新统计精确支持，特别检查恰好 50% 与过半但取整为 50% 的分枝。对 G4 两轮未收敛的小树检查选中模型、对应重复树和固定拓扑拟合的一致性。真实输入、产物和机器路径均留在本地。
