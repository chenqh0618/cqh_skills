# Technical 与 Metadata 组图

在固定细胞集的每个实际嵌入上，Technical 给连续 QC 数值着色，Metadata 给样本属性着色。默认检查 nCount、nFeature、线粒体和核糖体比例，以及 time、treatment、batch、group、sample。将参考配置中的角色映射到来源表实际存在的列，记录未提供的项目。自定义字段、顺序或关闭某一组时沿用本次要求。

## 准备逐细胞表和样式

- 以唯一 cell ID 对齐坐标、技术值与样本属性。样本级表先核对 sample 唯一性及其与逐细胞记录的一致性。保留原值和真实单位，例如计数、检出 feature 数、百分数。核对原始或校正 counts 口径；重算百分比时保存具体物种的 feature 规则和分母。
- 在固定的可比细胞集上为每项技术指标一次确定 P1–P99 显示端点。两端相等时用实际范围；常量保留其数值。色条显示原单位，端点外仅截断颜色。分类颜色按设计表固定，优先复用可核验的来源配色。类别值用字符串，按实际时间、分组和样本顺序登记完整图例。某组内缺席的已登记类别在图例标注 (0)。
- Technical 每页最多四项。Metadata 每页最多五项，小图自带图例，超过八个类别的字段另用一个图例格。五项中含一个多类别 sample 时，输出两行三列的颜色总览。底表缺失值须记录，并在输入准备阶段明确处理；程序会报告不完整数值或未映射的类别。

解析后的绘图 JSON 示例（此处仅演示两个字段）：

```json
{
  "seed": 1234,
  "quantiles": [0.01, 0.99],
  "technical": [{"column": "library_umi", "label": "nCount", "unit": "UMIs", "limits": [1200, 18000]}],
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
