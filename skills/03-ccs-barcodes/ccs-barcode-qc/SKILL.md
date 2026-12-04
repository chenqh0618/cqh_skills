---
name: ccs-barcode-qc
description: "仅在用户指名 ccs-barcode-qc 时使用（HMFmmu 项目专用）：结合原始 CCS、HMF 细胞共识证据及 scRNA 注释，统计测序回收、细胞 barcode 质量、突变谱和共享组合，交付离线 HTML。"
compatibility: "Codex 或 Claude Code。依赖 HMFmmu 项目的上游共识、注释、BAM 和项目配置。"
disable-model-invocation: true
---

# CCS barcode 质量统计

用户点名 `$ccs-barcode-qc` 或 `ccs-barcode-qc` 后使用。复跑沿用原调用。这里的 cell barcode 标识一个样本内的细胞，HMF barcode 是该细胞的靶标共识，UMI 在细胞和靶标内标识分子组。

**适用范围：HMFmmu 项目专用。**流程依赖 program-init 的单元结构和本项目四类上游单元的产物布局（E02 证据、E03 注释、E05 调用、E06 分布），并把 HMF9/HMF10 双靶标、四种调用口径和 HMF9 关注位点写在代码里。必需的文件、键和列见[输入清单](references/inputs.md)。其他项目不能直接套用：先按清单准备同构产物并修改清单末尾列出的代码假设，向用户说明后再运行。

从实际运行记录读取每库的有效区间。本项目新版 cDNA 证据用 91–1170（1,080 bp）统计覆盖率和三层热点，旧版无区间记录的调用按当时的全长口径解释。对比两次结果时，同时核对参考和有效区间。

按样本参考重新调用后，将 `sample_reference_manifest` 指向本次参考 FASTA 索引并提供新调用目录和原质控对照。校正后的变异、共识状态、SBS96 与热点均按对应样本的参考解释。

1. 在项目约定的分析单元中准备配置，按[输入清单](references/inputs.md)核对上游文件齐全，按[输入和运行](references/run.md)定位实际生效的文库、参考、白名单及注释。两个靶标和样本身份都能与已发布证据对应后运行。
2. 按[输入和运行](references/run.md)的命令执行配置驱动入口 `scripts/run_qc.py`，生成原始 CCS 质量、细胞证据、分层计数、图表及中文方法和结果页。首次运行读取全部 BAM，后续可复用相同输入和实现的逐库统计。查看失败阶段的日志，解决问题后从相同入口重试。
3. 按[指标与核验](references/metrics.md)阅读结果，各图表的分母、归一化和计数单位以该文件为准。先确认读数损失的步骤、两种细胞分母和每只鼠可评估的细胞数，再解读类型、时间与处理。位点热点先核对 read、UMI、cell 三层的覆盖分母，再比较频率。经过共识的变异和共同出现的变异组合分别解释。
4. 核验 `outputs/validation/delivery.json`、输入版本以及 HTML 内的主要图和下载链接。交付报告、逐细胞表和复现记录。按项目约定记录样本异常和证据边界，供用户裁决单元发表。
