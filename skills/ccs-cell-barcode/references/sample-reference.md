# 固定坐标的样本参考

按样本及靶标统计原坐标上的 A/C/G/T/DEL；一个 ALT 的 reads 占全部有效覆盖严格超过 90% 时替换参考碱基。之后逐 read 重写相对等位，重新运行 UMI 和细胞共识。

从原始 CCS 启动时，在标准单库配置中设置 `"sample_reference": true`。单库或 batch 运行会在释放 matched.sqlite 前完成第二次调用，产物位于该库输出的 sample_reference/references 和 sample_reference/calls 下。缺省执行原先的单参考流程。已有项目运行使用下方的独立批次入口。

采用已完成流程的主参考、cell_stats 和经核验的 matched.sqlite。命令将结果写入独立输出目录，保留原始样本归属、read 标识、细胞、UMI、质量过滤与比对坐标。原始 matched.sqlite 已归档时只提取已登记的数据库成员，并核对 SHA256。细胞共识复用 barcode_core 的实现。

```json
{
  "workers": 1,
  "reference_dir": "../outputs/references",
  "libraries": [{
    "library": "library1", "target": "HMF9",
    "source_run": "../inputs/completed_run",
    "matched_database": "/scratch/library1/matched.sqlite",
    "database_sha256": "<verified member sha256>",
    "reference_fasta": "../inputs/hmf9.fa",
    "output_dir": "../outputs/runs/library1"
  }]
}
```

`analysis_interval` 可在批次顶层指定，也可按文库覆盖。未指定时继承来源运行记录的区间；旧运行没有区间记录时，按主参考靶标名和序列匹配本项目的 cDNA 预设。显式 `"full"` 可复算旧全长口径。校准和后续三层调用均使用同一区间。区间外保留原参考碱基，计数表标 `in_analysis_interval=0`，有效覆盖为零。FASTA 保留全长，索引记录原坐标起止与有效长度。

路径相对于配置文件。每个样本 × 靶标由一个文库提供。主入口 `--sample-reference "<项目>/sample_reference.json"` 可续跑；只需构建参考时使用 `python "<skill目录>/scripts/sample_reference.py" --config "<项目>/sample_reference.json" --stage reference`。0 覆盖、恰好 90%、多个 ALT 合计超过阈值均保持原碱基；1/1 采用，支持深度另报。合并索引记录样本、靶标、FASTA 相对路径、原新参考哈希及替换数。

逐文库 reference_counts.tsv.gz 保存所有位置的五类读数和新旧参考。change_support.tsv 保存每项替换的支持/覆盖 reads、分子组及细胞数，以及最大单 UMI 贡献。read_evidence.tsv.gz 保留校正后每条 read 的等位及覆盖。umi_stats、umi_variants、cell_stats、cell_variants、投影序列和通过细胞的 FASTA 均采用样本自己的参考。只改 SNV，INDEL 的序列表示按新参考更新。反向残余变异按新 REF 分类。高频背景的遗传来源需独立证据。
