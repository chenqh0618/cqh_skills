# 输入与运行

## 从上游结果开始

将 [JSON 示例](../assets/config.example.json) 复制到项目目录。所有配置路径相对 JSON 所在目录解析。上游输出可以整体搬迁。脚本只读取实际使用的共识文件，无需原始 BAM、匹配程序或单细胞表达矩阵。

```json
{
  "consensus_dir": "consensus",
  "annotations": "annotations.tsv.gz",
  "output_dir": "trees/pooled",
  "celltypes": ["AT2", "Club"],
  "method": "both"
}
```

- `consensus_dir` 指向含 `run_manifest.json`、`validation.json`、`qc/sample_target_summary.tsv` 与 `samples/` 的根目录。核对完成状态、校验记录及所用文件的 SHA256。每次调用选择一种上游共识。单方法目录自动识别，多方法目录默认选择 `fast`。用 `consensus_method` 指定 `fast`、`cluster_based` 或 `previous`。
- 逐样本、靶标从 `samples/<sample>/<target>/` 读取 `sample_reference.fasta`、`raw_reference.fasta`、`effective_regions.bed`。样本参考缺失时记录原因并从原参考重估。现有文件损坏、标识矛盾或坐标不一致时停止核查。上游 `insufficient_umis` 等状态随结果保留。
- 从方法子目录读取 `cell_stats.tsv.gz` 和 `cell_consensus.fasta.gz`，要求通过键集合一致。`previous` 另读取 `cell_consensus.aligned.tsv.gz`。将对齐表中的 `-` 替换为 N 后必须与定长 FASTA 一致，建树保留原缺口。根据最终参考重新计算定向替换。不要直接使用旧参考下的 lineage code 或变长 molecule 序列。

## 独立文件

将 JSON 的 `consensus_dir` 替换为 `"inputs": "inputs.tsv"`，其余配置相同。[清单示例](../assets/inputs.example.tsv) 每个样本、靶标一行，文件名相对清单解析。只提供实际拥有的靶标。所有行应来自同一共识方法，缺省标记为 `standalone`。

| 字段 | 约定 |
|---|---|
| `sample`、`target` | 样本名及 HMF9 或 HMF10，组合唯一 |
| `consensus` | 已通过细胞的固定坐标 FASTA，可 gzip，标题首字段为唯一 cell_key，保留 N 或 -，不含 REF |
| `sample_reference` | 优先使用的样本参考 FASTA，记录名为靶标或单条 REF |
| `raw_reference` | 原参考 FASTA。已提供样本参考时可省略，省略后没有参考改写对照 |
| `all_pass` | 缺少样本参考时，必须填写 1 并提供原参考，确认共识包含该样本、靶标的所有通过细胞。仅有目标亚群时请提供样本参考 |
| `stats` | 可选 TSV，含 cell_key、status。提供时核对全部 pass 与 FASTA 的一一对应 |
| `aligned` | 可选 TSV，含 cell_key、status、aligned_sequence。用于恢复 previous 的缺口，建议连同固定坐标 FASTA 提供 |
| `effective_regions` | 可选 BED，0 起点、右端不含。缺省检查全长，提供时区间外应为 N |

只需样本参考、共识和注释时，清单可缩至前四列。多条参考 FASTA 以 target 精确选取，参考碱基为 A/C/G/T，分组内参考和所有细胞序列等长。未提供统计表时视 FASTA 的所有记录为已通过，脚本无法自行证明它覆盖了全样本。没有任何已通过细胞时允许空 FASTA。

## 细胞注释与组合

注释为逐细胞 TSV 或 TSV.GZ，按 `sample + cell_key` 关联。也接受 `sample + barcode` 或 `sample + cell_barcode`，默认去掉条码末尾的数字分区后缀、转大写，再拼成 `sample_barcode`。不同 GEM 分区应在样本名中区分。独立文件中的自定义 FASTA ID 可直接用同名 cell_key。两套标识同时出现时须一致。可选 cell_id 用于显示，唯一匹配依据仍为样本内的 cell_key。

```tsv
sample	barcode	celltype
Mouse1	ACGTTGTTAGTACCGA-1	AT2
Mouse1	ACGTTGTTAGTACCGT-1	Club
```

默认优先取 `celltype_id`，否则取 `celltype`，可用 `celltype_column` 指定列名。重复键、类型缺失或指定类型全部缺失时停止。未匹配注释和未注释的输入细胞分别列出。参考重估使用全部通过细胞，包括没有注释的细胞。入树需有匹配注释。

| 目的 | JSON 配置片段 |
|---|---|
| 合并全部已注释类型 | 省略 celltypes 和 celltype_groups |
| 仅一个类型 | `"celltypes": ["AT2"]` |
| 合并多种类型 | `"celltypes": ["AT2", "Club"]` |
| 分开建树，也保留联合组 | `"celltype_groups": {"AT2":["AT2"], "Club":["Club"], "joint":["AT2","Club"]}` |

这两个配置项互斥。组之间允许成员重复。`samples` 可指定样本数组，默认使用全部样本。`barcodes` 可选 `["HMF9", "HMF10", "HMF9_HMF10"]` 的子集，默认按每个样本实际提供的靶标展开。`thresholds` 默认 `[1,2]`，数字为定向替换总数下限。`method` 支持 `polytomy`、`consensus50`、`both`，同名命令行开关优先。`run_label` 为报告标题。

## 环境与运行

从分析项目根目录执行下列命令，按实际位置填写技能目录和配置文件。环境安装在该项目的 `envs/ccs-barcode-phylogeny`。每个项目通过 `-p` 指定自己的安装位置。[依赖清单](../assets/environment.yaml)固定 IQ-TREE 3.1.4，其他运行依赖指定最低版本。迁移到新的 Linux 主机时，复制完整技能目录，在新项目根目录重新创建环境。

```bash
skill="/path/to/ccs-barcode-phylogeny"
prefix="$PWD/envs/ccs-barcode-phylogeny"
# 仅首次安装时执行
conda env create -p "$prefix" -f "$skill/assets/environment.yaml"
conda run -p "$prefix" python -B "$skill/scripts/run_phylogeny.py" --config analysis.json --dry-run
conda run -p "$prefix" python -B "$skill/scripts/run_phylogeny.py" --config analysis.json --resume
```

从子目录运行时，先在项目根目录设好 `prefix` 并保留该变量。脚本从环境的 PATH 查找 `node` 和 `iqtree3`。如需指定其他 IQ-TREE 位置，可在分析 JSON 中设置 `iqtree`，相对路径从该 JSON 所在目录解析。每次运行的 `provenance.json` 记录实际版本和 IQ-TREE 二进制哈希。

预检读取所有使用的序列和注释，计算分组大小，不写入结果、不执行搜索。正式运行使用新目录。`workers` 默认为 2，受可用 CPU 限制，每个 IQ-TREE 进程单线程。大组会保留多轮 UFBoot 文件，预留临时空间和离线包空间。`seed` 默认为 22701222。

从 `state/progress.json` 查看进度。相同配置、输入、脚本、展示资源与软件版本下使用 `--resume` 恢复。仅复用通过回执、输入和输出哈希检查的完整搜索、共识及拟合阶段。中断轮次从相应起点重跑，未完成和隔离的文件保留在 `.work/`，不进入交付包。迁移后若输入路径、运行环境或配置发生变化，使用新输出目录。已交付的 `offline.zip` 可直接解压浏览，无需安装建树环境。
