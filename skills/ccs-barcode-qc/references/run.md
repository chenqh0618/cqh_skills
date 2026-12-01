# 项目输入与运行

以单元 `config/qc.json` 为入口。将同目录的 [HMF 项目配置](hmf-profile.json) 复制至单元 config，按[必需输入清单](inputs.md)填写各键并核对上游文件。单元 ID 通过项目根的 `python3 .project/units.py path ID` 解析，因此单元迁移后仍可重建。groups 先写对照、再写处理，时长按项目习惯为数字加 M。原始数据或上游变更时，先更新同批次依赖的上游单元。

使用带 NumPy、pandas、Matplotlib 的 Python 3.11+，另需可显示中文的 Noto Sans CJK 字体。bam_python 指向已安装 pysam 的解释器。根据可用 CPU 和读盘带宽设置 workers。新版普通调用和样本参考调用均使用持久化的 read_evidence.tsv.gz。旧版普通调用的热点阶段需要 SQLite 和 GNU tar/zstd，从已核验归档中读取 matched.sqlite。可用 hotspot_scratch 指向本次分析独占的可写暂存目录，默认使用单元 work。解出的数据库按成员大小与 SHA256 核对，分库计数核验并持久化后清理；相同输入复跑直接复用计数。主入口接受单个配置文件，逐库工作位于单元 work，输出位于 outputs 和 reports。

`<skill目录>` 指本技能目录的绝对路径，`<单元>` 指本次分析单元的根目录。

```bash
python -B "<skill目录>/scripts/run_qc.py" --config "<单元>/config/qc.json"
```

适配参考模式在配置中设置 sample_reference_manifest（相对于单元根的 index.tsv）、可选 sample_reference_runs（默认 outputs/runs）及 upstream.baseline_qc（对应原参考的已完成质控单元）。用原 evidence 角色核对共同的读取身份、深度及输入文库；用各新调用目录中的 recall.done.json、逐 read 证据与 UMI/cell 表计算新结果。参考组成按所选样本汇总。baseline_qc 的原样本回收、突变和热点表用于实际新旧对照。区间变化时，报告分别记录旧、新区间，并按新调用重算覆盖率、突变分箱与通过细胞数。相同 BAM 输入与算法的逐库原始质量和读长缓存可复制到本单元 work/qc，运行时仍按输入与代码指纹核对。

同一单元一次运行一个任务。逐库产品通过校验后才记录完成；改变输入或统计实现会刷新相关缓存。已交付单元若改变输入或结论，依项目约定先保留原版本。首次项目运行可在单元 scripts 保存技能快照，用快照入口和同一配置复现。
