# 面板、评分与展示

## 确定对象范围和身份栏

配置的 `input.celltypes` 为空列表 时，根据本次共同拟合的细胞集、指定的生物学层级和上游筛选记录填入有序类型列表，并记录判定依据。若父类型列与细分列同时存在，以任务选定的层级为准。将 Leiden 簇和状态保留在各自的层级。若来源不足以列出基础类型，记录范围未定及原因，先交付大类身份和可用面板。已知为混合群体但缺少细分定义时，在 celltype 身份栏显示具体缺项。

| 对象 | cellclass 身份 | celltype 身份 | Gene 和 UCell |
|---|---|---|---|
| 单个基础类型内再聚类或细分状态 | 展示组织适用的各大类评分 | 省略 | 使用公共面板和该类型的专用面板 |
| 多个 celltype 共同拟合，包括同一大类内的多个类型 | 展示组织适用的各大类评分 | 每个纳入类型一幅评分图，可组图分页 | 公共面板加每个类型的专用基因和 UCell 模块 |

两种身份栏都用**连续分数**。例如只有上皮细胞的对象仍可展示上皮、内皮、免疫及基质面板在这些细胞上的分数。优先按 ID 复用项目已核验的身份评分及其原始口径，如加权 RNA marker 分数或 UCell。需要新评分时，按来源定义的成员、权重和方法在完整对象上计算。来源提供适用的正向 marker 集而未定义打分公式时，可使用固定 RNA 上的 UCell，并标为本次计算的面板分数。各图注明方法、表达层和色阶。保留独立参照在系统评价中的原有用途。

## 来源与逐类型 Gene、UCell 面板

1. 先取用户指定和本项目已有的定义，包括已完成单类型分析使用的完整基因和模块清单。对每个目标类型分别汇入 Gene **和** UCell，并保留公共信号。身份栏另用其适用的身份面板。
2. 有缺项时从适配的技能预设、与物种及组织匹配的图谱原始 marker 表、论文补充材料或版本化基因集依次补齐。核实实际成员、方向、适用范围和出处。对每一类保留检索后仍未取得的定义或实际特征覆盖不足的原因，在该栏展示缺项。已测量的全零表达保留数值。
3. 在解析配置中保存 `panels.cellclass_identity` 的大类面板与算法，以及 `panels.by_celltype` 中每个基础类型的基因 ID、UCell 模块 ID 与适用的身份评分定义。随表保存模块成员、与输入匹配的基因、来源和评分参数；项目定义可引用已冻结的逐细胞分数及其成员表。共享信号保留全部类型归属，同名而成员或评分口径不同的模块使用不同 ID。对相同成员和计算口径复用数值，保留不同生物学名称。
4. 在完整固定细胞集上计算或对齐每个信号，再叠加到每种实际嵌入的全部细胞上。按公共及各类型分页，共享信号可在公共页一次展示，或在对应类型页复用。输出前逐类型核对来源清单、实际 Gene 和 UCell 页面、固定 RNA 排名用信号及不可排名项。

## 按当前对象选择面板

根据样本表、对象元数据或筛选记录填写 `input.species`、`input.tissue` 和 `input.celltypes`。通用模板将 `panels.preset` 留空。用户和项目定义仍有缺项，且有证据确认相应细胞为小鼠肺细胞时，按需提取 [上皮 mouse_lung_epithelial](mouse-lung-panels.md)、[免疫 mouse_lung_immune](mouse-lung-immune-panels.md)、[基质 mouse_lung_stromal](mouse-lung-stromal-panels.md) 或 [内皮 mouse_lung_endothelial](mouse-lung-endothelial-panels.md)。未覆盖类型按各自适用的来源补齐。组织或物种未明时保留未知值，沿用已有且适用的项目定义，记录待补项。解析后的配置登记实际使用的预设、补入的信号及类型归属。

小鼠肺选择器 `scripts/select_mouse_lung_panels.py` 的 `--list` 列出四套基础类型、细分入口对应的父类和别名。可组合整类参数（如 `--stromal --endothelial`），或只提供有序类型名（如 `AT2 AM ASMC VSMC aCap gCap`）。两种输入方式分开使用。先展开别名再检查重复，输出保留规范类型名与请求顺序。筛选不改变细胞集合。只选子入口时继承父类的逐基因依据，按子入口独立的清单提取，不带入其他子入口的全部程序。

混选结果用 `preset=mouse_lung` 并保存 `components`、`provenance.by_component` 和合并的来源表。旧版未分组的 `assets/mouse_lung.json` 仍指向上皮，不能用它替代混选输出。四套面板复用 7 组大类身份参考，定义相同的信号只计一次。整类参数只表示选择所有基础入口。用户未指定细分层级时，不把状态或子入口另计为基础类型。父子群同时展示须注明非互斥。

运行器对已确认的小鼠肺、气道使用 `"preset": "mouse_lung"` 和有序 `input.celltypes`，或指定对应的单套预设。列表要来自对象范围，不能把选择器返回的所有类型当作实际观察到的细胞。只有用户要求且来源适配时才保留相应的子入口。

## 自定义面板与覆盖

以下示范比较两个共同拟合的基础类型。把示例替换成项目已有定义，在 `source` 中写明来源。`genes`、`modules` 是完整定义，`by_celltype` 只分配图页和身份模块。可用 `modules_file` 代替 `modules`，外部 JSON 为相同的模块名到基因列表的映射，路径相对任务配置。

```json
{
  "input": {"celltypes": ["TypeA", "TypeB"]},
  "panels": {
    "genes": ["GeneA", "GeneB", "GeneC"],
    "modules": {"A_core":["GeneA","GeneD"], "B_core":["GeneB","GeneE"]},
    "cellclass_identity": {"Class":["GeneC","GeneF"]},
    "by_celltype": {
      "TypeA": {"genes":["GeneA"], "modules":["A_core"], "identity_module":"A_core"},
      "TypeB": {"genes":["GeneB"], "modules":["B_core"], "identity_module":"B_core"}
    },
    "source": "Project panel version and evidence"
  }
}
```

`panels.genes` 非 null 时整体替换 Gene 集，`modules_mode=replace` 整套替换、`merge` 按名合并。空列表或空映射关闭对应图栏。未被逐类型分配的定义放公共页。自定义 `by_celltype` 使用实际存在的规范类型、基因和模块名。替换模块时同步更新 `identity_module`、`evaluation.states` 及逐类型归属。已有其他公式或加权分数只用独立绘图接口，注明算法和单位，不能改名为 UCell。

## 表达与 UCell

全基因 RNA 在 `fit/rna.h5ad` 的 `X`，所有策略按同一 cell ID 对齐。Gene 展示每细胞定量归一化后的 log1p。模块在同一 RNA 上用 [pyUCell](https://pyucell.readthedocs.io/en/latest/notebooks/parameters.html) 计算，默认 `max_rank=1500`、平均并列秩、CPU 单任务、无平滑。只支持正向、无后缀的基因符号清单。评分时按精确符号取交集，实测全零计入匹配，匹配不足两个或多于 max_rank 时显示原因。等成员签名只算一次。不能用缩放矩阵、残差、HVG 子集或整合坐标代替全基因 RNA。

`panels.json` 保存选中预设、来源与实际成员，`coverage.tsv` 保存覆盖率、匹配与缺失成员、全零标记和输出列。逐细胞值在 `signals.tsv.gz`，绘图 ID 到数值列和色阶的对应在 `signal_fields.json`。参考技能的 L3 评分独立记录，包含它自己的缺失成员规则和双向签名。

## 组图

- 四类连续生物信号均使用固定的 2 行 × 3 列画布。每组按输入顺序每六项分页，末页保留相同大小和空白格。图页在任一框使用同一文件。
- Cluster 组图每个 panel 一个 resolution，标题标 resolution 和簇数，共同参数放在总标题。
- 两侧必须采用同一 cell ID 顺序与同一嵌入坐标。每个 panel 使用相同坐标范围／纵横比；页面切换参数时同步两幅图。
- 同一基因在可比表达层的所有分支固定颜色范围。默认采用固定细胞集的 P1–P99，色条标注实际端点和表达单位。非负表达的上分位数为零而存在阳性值时，采用实际最大值作为上界并记录。
- UCell 模块图默认使用原始 0–1 分数，各页沿用相同尺度。使用每模块固定分位数时标出端点、单位和评分层。
- 缺失基因或缺少可用评分时登记缺项原因页。全零表达保留原始零值和相应色阶。
- 高表达／高分细胞最后绘制以减少遮盖。聚类颜色仅在声明的对应范围内有含义，不假定不同分辨率相同簇号代表相同细胞群。
- 用标准科学绘图工具直接生成组图，保留 PDF 与300 dpi PNG参考输出；按最终宽屏显示尺寸检查字体与边界。组图为可再生产物，当前用户允许的样式更新可覆盖。

每张图登记 branch、嵌入、类别、页、变量顺序、坐标来源、表达／分数来源和路径；原始逐细胞数值、面板覆盖、颜色范围与实际计算参数另存任务目录，供核查。

### 从已有坐标生成六格图

输入坐标和信号值为含唯一 `cell_id` 的 TSV 或 TSV.GZ。两表覆盖整个固定对象。配置按类别列出有序分组，公共组可省略 `celltypes`。示例中的类型、信号 ID 和数值列名按项目实际面板填写。

```json
{
  "gene": [{"celltypes":["TypeA"], "unit":"RNA log1p / 10k", "fields":[{"id":"GeneA"},{"id":"GeneB"}]}],
  "module": [{"celltypes":["TypeA"], "unit":"RNA UCell", "fields":[{"id":"program_A","column":"score_A","label":"Program A"}]}]
}
```

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/plot_signal_panels.py" --coordinates coords.tsv.gz --xy UMAP_1 UMAP_2 \
  --values signals.tsv.gz --config plot_fields.json --output figures/UMAP \
  --title "TypeA" --subtitle "UMAP | frozen RNA scores" > umap_pages.json
```

两个身份类别也使用此接口。每项可用 `limits` 指定固定上下界；UCell 模块默认 0–1，其他连续信号默认使用全表 P1–P99，端点相同时使用实际范围。身份 UCell 若采用 0–1，可在组上写 `"limits":[0,1]`。色条标出原值与单位。以 `{"id":"…","reason":"…"}` 登记缺项。返回的页记录包含 PNG 相对路径、有序 ID 和实际色阶，并生成配套 PDF。把图路径换算到 manifest 所在目录，合并对应的 Cluster、Technical、Metadata 页。每种唯一嵌入仅绘制一次。
