# Technical 与 Metadata 组图

在固定细胞集的每个实际嵌入上，Technical 给连续 QC 数值着色，Metadata 给样本属性着色。默认技术图上排为 nCount、nFeature、线粒体比例，下排为核糖体比例、SoupX 去除百分比、Scrublet 评分。样本属性默认检查 time、treatment、batch、group、sample。将参考配置中的角色映射到来源表实际存在的列。自定义字段、顺序或关闭某一组时沿用本次要求。

`run_compare.py` 读取 `context.technical_roles` 的顺序，`context.scrublet` 和 `context.soupx_removed_percent` 接收已核实的 obs 列名，分别用 0–1 连续分数和 0–100 百分数。`context.metadata` 是有序的 obs 列名，空列表时按条件、批次和独立单位展示。`context.palettes` 可按列名提供有序类别到颜色的映射。解析后写入 `context.json`，原值见 `context.tsv.gz`。以下绘图配置例子是底层接口。中文图名优先使用本机 Noto Sans CJK，其他环境可设置 `SCRNA_COMPARE_CJK_FONT` 指向本地的中文字体。

## SoupX 和 Scrublet

- 逐细胞 SoupX 去除比例若为 0–1 的小数，保留原列并乘 100 得到 `soupx_removed_percent`。若从配对的输入和校正计数计算，核对相同 feature 范围与正分母，使用 `100 × (1 − corrected_nCount / input_nCount)`。样本级污染率不能代替逐细胞去除比例。
- `scrublet` 使用 Scrublet 连续原分。先核实已有分数的算法、计数层、捕获库范围、参数及 cell ID。Scanpy 的 `obs["doublet_score"]` 需确认来自 Scrublet。禁止将 scDblFinder 分数、样本内分位、阈值判定或其他双细胞指标标为 Scrublet。上游筛选和历史下载列可保留。
- 没有现成分数时，仅在具备每个物理捕获库完整的 filtered 原始 RNA UMI、明确的预期双细胞率及种子时补算。按库在去污染、额外 QC 及细胞类型筛选前的矩阵上各算一次，复用到各对象和投射。核实每个样本是否对应独立捕获库。不要在整合表达、校正矩阵或分群子集上补算。
- 逐库保存分数来源、输入指纹、软件版本、特征排除规则、参数、种子及命中数。无法提供的指标从绘图字段中省略，在配置和 viewer 的 `notes` 中注明缺项、受影响的库与原因。遇到重复键、样本错位或评分不完整时先核查，禁止填零或因此删细胞。评分仅作读图参考，不参与筛选、分支评价或双细胞率估计。

任务脚本可从本技能的 `scripts/prepare_scrublet.py` 导入 `capture_scrublet`。每次传入同一捕获库的目标 ID，已有分数用以全局 cell ID 为索引的 Series（列名 `scrublet` 或已核实的 `doublet_score`）。仅补算时依赖 Scanpy，此时 `filtered` 为单库完整 AnnData，`X` 是原始计数，`obs_names` 已按同一规则添加库前缀。额外参数传给 `scanpy.pp.scrublet`。

```python
from prepare_scrublet import capture_scrublet

if verified_scores is not None:
    scores = capture_scrublet(target_ids, existing=verified_scores)
else:  # 已核实完整计数、预期率及参数
    scores = capture_scrublet(target_ids, filtered=full_capture, expected_doublet_rate=rate,
                              seed=seed, **scrublet_options)
```

## 准备逐细胞表和样式

- 以唯一 cell ID 对齐坐标、技术值与样本属性。样本级表先核对 sample 唯一性及其与逐细胞记录的一致性。保留原值和真实单位，例如计数、检出 feature 数、百分数。核对原始或校正 counts 口径；重算百分比时保存具体物种的 feature 规则和分母。
- 在固定的可比细胞集上为每项技术指标一次确定 P1–P99 显示端点。两端相等时用实际范围；常量保留其数值。色条显示原单位，端点外仅截断颜色。分类颜色按设计表固定，优先复用可核验的来源配色。类别值用字符串，按实际时间、分组和样本顺序登记完整图例。某组内缺席的已登记类别在图例标注 (0)。
- Technical 每页最多六项，五至六项采用两行三列，原有四项保留两行两列，超过六项分页。Metadata 每页最多五项，小图自带图例，超过八个类别的字段另用一个图例格。五项中含一个多类别 sample 时，输出两行三列的颜色总览。底表缺失值须记录，并在输入准备阶段明确处理，程序会报告不完整数值或未映射的类别。

以下绘图配置示例使用校正后 RNA 的四项指标、两项逐细胞技术指标及一个样本属性。

```json
{
  "seed": 1234,
  "quantiles": [0.01, 0.99],
  "technical": [
    {"column": "corrected_nCount", "label": "nCount", "unit": "UMIs"},
    {"column": "corrected_nFeature", "label": "nFeature", "unit": "detected features"},
    {"column": "corrected_percent_mito", "label": "Mitochondrial", "unit": "% of RNA counts"},
    {"column": "corrected_percent_ribo", "label": "Ribosomal", "unit": "% of RNA counts"},
    {"column": "soupx_removed_percent", "label": "SoupX removed (%)", "unit": "% of input UMIs"},
    {"column": "scrublet", "label": "Scrublet score", "unit": "raw score (0–1)"}
  ],
  "metadata": [{"column": "condition", "label": "Treatment", "palette": {"control": "#396F9C", "treated": "#C2633A"}}]
}
```

在具备 NumPy、pandas、SciPy、Matplotlib 和 Pillow 的 Python 环境调用 `scripts/plot_cell_context.py`。输入为 TSV 或 TSV.GZ；坐标与属性表可有不同顺序，必须具有相同的一组唯一 ID。命令行中每个嵌入指定各自的输出目录：

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/plot_cell_context.py" --coordinates coords.tsv.gz --xy UMAP_1 UMAP_2 \
  --attributes cell_attributes.tsv.gz --config resolved_context.json \
  --output figures/branch/UMAP --title "Harmony" --subtitle "2,000 HVGs · 20 PCs · UMAP"
```

脚本返回两组页面记录，路径相对于该输出目录。将路径换算至 viewer manifest 所在目录，并在图注登记校正口径、显示端点或分类色表来源。批量计算也可调用 `render(coordinates, attributes, config, output_dir, title, subtitle)`，两个 DataFrame 均以 cell ID 为索引，其中坐标只含两列。实际坐标、细胞值、样式或渲染代码变化时更新相应的组图；同一嵌入跨 k、resolution 共用一份图。QC 和样本分类用于读图，逐信号 F1 的输入仍为基因与模块。
