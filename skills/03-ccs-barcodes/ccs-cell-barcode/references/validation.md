# 测试与已验证范围

## 运行测试

```bash
CCS_TEST_TOOL_DIR="<环境>/bin" \
CCS_TEST_SNAKEMAKE="<环境>/bin/snakemake" \
python -B -m unittest discover -s "<skill目录>/tests" -v
```

基础测试只需标准库；CIGAR 与分块测试需 pysam，流水线测试需 pbmm2/seqkit，Snakemake 测试需显式设置 `CCS_TEST_SNAKEMAKE`。缺少依赖时对应测试跳过。查看 unittest 的 skipped 数量，不能把跳过算通过。

端到端测试调用真实 pbmm2/seqkit，用合成 CCS 检查完整靶序列的精确相等，不只检查文件存在。测试覆盖白名单格式与样本内匹配、方向与接头、两级加权及支持度边界、覆盖缺失与低质量、插入/缺失与冲突等位、空匹配、内置参考的选择与校验、分块合并与重复 read 拒绝、缓存归属与中断清理、恢复限制、有效区间边界与跨界缺失、样本参考的替换阈值与等位重写。

## 真实数据回归

归档 HMF10 回归需要另行提供归档项目位置。脚本只写新的 work-dir，生成输入子集、流程日志、结果和 `validation_summary.json`；选定样本与 barcode 是回归用例，不是生产运行默认值。

```bash
python "<skill目录>/tests/validate_project.py" \
  --project "<归档>/proj_hmf10_0316" \
  --work-dir "<新建的验证目录>" \
  --tool-dir "<环境>/bin"
```

重做并行预检对照时，将新批次中的配置按原文库命名，然后执行：

```bash
python "<skill目录>/tests/compare_pilots.py" --batch "<项目>/pilots/batch.json" \
    --baseline-root "<E01 单元>/work/pilot_runs" --replay-aligned-bam
```

## 已验证范围

| 日期 | 数据 | 核对内容 |
| --- | --- | --- |
| 2026-11-19 | 内置 HMF9/HMF10 参考；合成 CCS | 来源载体注释、长度与 SHA256；共识与参考逐碱基一致 |
| 2026-11-19 | 归档 HMF10 Ctrl6 的 3 个完整 cell barcode 组（498 reads）；`raw_ccs.bam` 前 1,000 条 | read→cell/UMI 身份和通过变异与归档一致；混样拆分全链路数量守恒 |
| 2026-11-22 | E01 四个文库（HMF9、HMF10 各两个）各前 10,000 条 CCS | 并行与 SSD 版本的 11 份持久产物与基线一致 |
| 2026-11-24 | E02 的 m2_hmf9、m2_hmf10 各 10,000 条 CCS | 91–1170 区间内的覆盖与变异；原始 BAM 与 matched.sqlite 两个入口的样本参考和三层调用一致 |

逐项数字、软件版本和相对归档流程的修正清单见 [变更与验证历史](../CHANGELOG.md)。

## 未验证与限制

- 真实数据验证均为小规模非随机抽样（文件前缀或选定细胞组），不能据此推断全量数据性能或生物学结论。
- 未执行全量 HMF10 重算、全量准确度评估、嵌合体/多拷贝识别或 HMF9 参数优化。
- 预检数据中没有跨有效区间左边界的真实 DEL，该情形只用构造记录验证。
