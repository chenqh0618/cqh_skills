# 必需输入清单

本技能为 HMFmmu 项目专用。清单按 `scripts/` 实际读取的路径整理，列出代码显式引用或对账的键和列；文件可以有更多列。任一文件缺失、键集合不一致或对账不等时流程报错停止，不会跳过。路径解析与运行方式见[输入和运行](run.md)。

## 配置键

| 键 | 必需 | 含义 |
|---|---|---|
| `project`、`unit` | 是 | 项目根和本单元根，相对于配置文件 |
| `upstream.evidence`、`annotations`、`calls`、`distribution` | 是 | 上游单元 ID 或相对项目根的路径 |
| `sample_info` | 是 | 动物信息表，相对于项目根 |
| `references.HMF9`、`references.HMF10` | 是 | 单记录 FASTA，相对于 evidence 单元；SHA256 须等于各库 `run_manifest.json` 的记录 |
| `bam_python` | 是 | 带 pysam 的解释器，相对于项目根 |
| `workers` | 是 | 并行进程数 |
| `groups` | 是 | `[对照, 处理]`，须等于 `sample_info` 中 `treat` 的取值集合 |
| `hotspot_scratch` | 否 | 旧版证据解包目录，默认 `work/qc/hotspot_scratch` |
| `sample_reference_manifest`、`sample_reference_runs`、`upstream.baseline_qc` | 适配参考模式 | 见下文 |
| `expected_totals`、`expected_samples` | 否 | 验收参考值，给出时逐项核对 |

`sample_info`：每只动物一行，列 `sample`、`treat_time`、`treat`、`batch`。

## evidence（本项目为 E02）

登记文件由 E02 单元自己的脚本生成，不属于 `ccs-cell-barcode` 的输出接口。

| 路径（相对单元根） | 用到的键或列 |
|---|---|
| `config/input_manifest.json` | `libraries.<库>`：原始 CCS BAM 的 `path`、`bytes`、`mtime_ns`、`pbi_records`，以及 `target`、`samples` |
| `config/active_runs.json` | `libraries.<库>`：`output_dir`（该库运行目录）、`validation`（核验回执）；库集合须与上表相同 |
| 核验回执 | `status` 为 `passed`，`run_signature` 等于运行清单的 `signature` |
| `outputs/tables/cell_hmf9_hmf10.tsv.gz` | `sample`、`cell_id`，两个靶标各自的 `<靶标>_status`、`_n_reads`、`_n_umis`、`_n_accepted_variants` |
| `outputs/tables/sample_target_summary.tsv` | `sample`、`target`、`whitelist_cells`、`matched_reads`、`umis`、`pass_cells`、`pass_cells_with_accepted_variants` |
| `outputs/tables/ccs_mix_read_flow.tsv` | `ccs_mix`、`target`、`input_ccs_reads`、`unmapped_reads`、`mapped_primary_reads`、`alignment_retained_reads`、`sample_assigned_reads`、`whitelist_matched_reads` |

每个库的运行目录是 `ccs-cell-barcode` 的输出：

- `run_manifest.json`：`status` 为 `complete`，另读 `signature`、`config.consensus`、`config.analysis_interval`（缺省按全长）和 `reference_and_whitelist[0].sha256`。
- `cell_stats.tsv`、`cell_variants.tsv.gz`、`cell_consensus.aligned.tsv.gz`、`umi_stats.tsv.gz`、`umi_variants.tsv.gz`、`alignment_audit.tsv.gz`。
- 逐 read 证据。运行清单记录了 `analysis_interval` 时读取 `read_evidence.tsv.gz`。没有记录时改从归档读取 `matched.sqlite`，需要 `outputs/validation/<库>.archive.json`（`status` 为 `verified`，含 `library`、`run_signature`、`archive`、`bytes`、`file_manifest`、`manifest_sha256`）及其指向的 tar.zst 归档和成员清单。

## annotations（E03）

| 路径 | 用到的列 |
|---|---|
| `outputs/tables/cell_annotations.tsv.gz` | `sample`、`barcode`（保留后缀）、`cellclass`、`celltype`；键唯一且无缺失 |
| `outputs/tables/sample_celltype_counts.tsv` | `sample`、`cellclass`、`celltype`、`n_cells`；完整的样本 × 类型格网 |

## calls（E05）

| 路径 | 用到的列 |
|---|---|
| `outputs/tables/cell_barcode_calls.tsv.gz` | `sample`、`barcode`、`current_call`、`depth3_call`、`reads10_call`、`variant1_call`；细胞集合须与注释表相同 |
| `outputs/tables/sample_distribution.tsv` | `rule`、`sample`、`level`、`cellclass`、`celltype`、`n_cells`、`n_neither`、`n_hmf9_only`、`n_hmf10_only`、`n_both` |

## distribution（E06）

| 路径 | 用到的列 |
|---|---|
| `outputs/tables/sample_cell_recovery.tsv` | `library`、`sample`、`target`、`sample_assigned_reads`、`cell_matched_reads`、`cell_fraction_of_assigned` |
| `outputs/tables/read_length_summary.tsv` | 原样复制到本单元 |
| `outputs/tables/sample_cell_bins.tsv` | `sample`、`target`、`metric`、`bin_label`、`min_inclusive`、`max_inclusive`、`n_cells`、`fraction_of_whitelist_cells` |
| `outputs/tables/read_length_by_bp.tsv.gz` | `library`、`target`、`sample`、`scope`（用 `sample_assigned`）、`length_bp`、`n_reads` |
| `outputs/validation/counts.json` | `input_ccs_reads`、`sample_assigned_reads`、`cell_matched_reads`、`whitelist_cells` |

## 适配参考模式追加

| 路径 | 用到的键或列 |
|---|---|
| `sample_reference_manifest`（相对本单元根的 `index.tsv`） | `library`、`sample`、`target`、`fasta`、`sha256`、`n_changes`；须覆盖全部库 × 样本 |
| `<sample_reference_runs>/<库>/`（默认 `outputs/runs`） | `recall.done.json`、`reference.done.json`、`reference_counts.tsv.gz`、`change_support.tsv`、`read_evidence.tsv.gz`，以及与普通运行同名的五张 cell/UMI 表 |
| `upstream.baseline_qc` 的 `outputs/tables/` | `sample_target_qc.tsv`、`hotspot_sample_counts.tsv.gz` |

## 写在代码里的项目假设

换项目前需要先改这些地方，配置无法覆盖：

- 靶标固定为 HMF9 和 HMF10，每个细胞按双靶标对账（`summarize.py` 的 `TARGETS`、`CALLS`）。
- 四种调用口径 `current`、`depth3`、`reads10`、`variant1` 及其阈值（`summarize.py`、`figures.py`）。
- HMF9 的关注位点 737、738、739、743、745、754（`reference_qc.py` 的 `FOCUS`，`report.py`）。
- 单元 ID 通过 program-init 的 `.project/units.py path` 解析，输出固定写入单元的 `outputs/`、`reports/`、`work/qc/`、`logs/`（`common.py`、`run_qc.py`）。
- 分组恰为两组，按同月对照与处理比较（`groups`）。
