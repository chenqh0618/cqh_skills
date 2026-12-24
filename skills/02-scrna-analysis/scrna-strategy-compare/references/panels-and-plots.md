# 面板、评分与展示

## 确定对象范围和身份栏

配置的 `input.celltypes` 为 null 时，根据本次共同拟合的细胞集、指定的生物学层级和上游筛选记录填入有序类型列表，并记录判定依据。若父类型列与细分列同时存在，以任务选定的层级为准。将 Leiden 簇和状态保留在各自的层级。若来源不足以列出基础类型，记录范围未定及原因，先交付大类身份和可用面板。已知为混合群体但缺少细分定义时，在 celltype 身份栏显示具体缺项。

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

根据样本表、对象元数据或筛选记录填写 `input.species`、`input.tissue` 和 `input.celltypes`。通用模板将 `panels.preset` 留空。用户和项目定义优先，记录预设补入的信号及类型归属。物种、组织或适用范围不明时不自动选库。其余缺项按当前对象另查来源。

| 范围 | 选择器 | 单一大类的预设前缀 | 混选标识 |
|---|---|---|---|
| [成人肺](human-lung-panels.md) | [select_human_lung_panels.py](../scripts/select_human_lung_panels.py) | `human_lung_` | `human_lung` |
| 小鼠肺 | [select_mouse_lung_panels.py](../scripts/select_mouse_lung_panels.py) | `mouse_lung_` | `mouse_lung` |

单类后缀为 `epithelial`、`immune`、`stromal`、`endothelial`。小鼠肺各类说明见[上皮](mouse-lung-epithelial-panels.md)、[免疫](mouse-lung-immune-panels.md)、[基质](mouse-lung-stromal-panels.md)、[内皮](mouse-lung-endothelial-panels.md)。旧版 `assets/mouse_lung.json` 仅指向小鼠上皮。人肺仅使用人源定义。物种间的同名模块或同名细胞可有不同成员和层级。按物种、预设、实际成员、表达层和参数区分评分缓存，不能用基因大小写转换或混合字典补项。

- `--list` 给出四类基础入口、子入口与父类型的对应关系及别名。可组合整类参数（如 `--stromal --endothelial`），或指定有序类型（如 `AT2 AM ASMC VSMC aCap gCap`）。两种输入方式分开使用。先展开别名再检查重复，返回规范类型名与请求顺序。使用规范名连接 `celltypes`、`by_celltype` 和图页，保留上游原名对照。
- 整类展开基础入口，包含细分信号。单独选择子入口时按其清单提取，继承父入口对应的逐基因来源。选择不改变细胞集。父子类型同列时注明交叠。状态和组图中的对照标志不另计为细胞类型。
- 默认完整 JSON 保留 `genes`、`modules`、`expression_only`、`by_celltype`、`cellclass_identity` 和 `provenance`。单基因提示项已在 Gene 中。连续 celltype 身份用各条目的 `identity_module`，同一模块只算一次。`negative_context` 只作鉴别提示。正向评分成员取 `modules[id].genes`。仅 `--format modules` 输出适合 `panels.modules_file` 的成员字典，`--format gmt` 逐行输出模块 ID、标签和成员。
- 跨大类时，`components` 按请求顺序列出预设，`provenance.sources` 合并来源。每套预设自己的核查信息和标记依据在 `provenance.by_component[预设名]`，例如 `provenance.by_component.mouse_lung_immune.symbol_notes`。单一大类直接查看 `provenance`。小鼠混选时为兼容旧版保留取值无冲突的顶层核查字段，具体适用范围以各组件为准。发行文件的 `n_verified` 统计所用预设的完整目录，当前选出的模块按实际 `modules` 计数。
- 各物种内部共享大类参考，定义相同的信号按 ID 去重。Gene、UCell、身份图及用于评价的信号按共用规则处理。将身份 `identity/subtype`、状态和通路分开，按任务预先指定可排名程序。避免将选参用的同一组基因再声明为独立验证。

显式指定的范围优先。全局 `panels.genes` 列表整体替换默认 Gene 集，`modules_file` 为 `{模块名: [基因,...]}`，`modules_mode=replace` 整套替换，`merge` 按名合并，然后应用 `module_overrides` 和 `module_remove`。在用户保留的范围内标注逐类型归属，记录显式排除造成的缺项。明确给出空集合时关闭对应栏。null 表示使用上述默认解析流程。

用当前对象的 feature 注释核对面板请求的成员。先按标识符精确匹配，别名或 Ensembl 与 symbol 的转换须有该物种和注释版本的映射依据。对映射到同一目标的成员去重，歧义项列出原因。随本次结果保存请求、匹配与缺失成员、实际映射、覆盖比例、assay/layer 及参与评分的基因全集。实测全零的基因仍计为匹配。

## 表达与 UCell

基因图默认从 RNA/data 的 log-normalized 表达读取。若不存在 data layer，依据明确归一化规则从 counts 生成任务内展示层，记录该动作。不能随 active assay 改变基因表达单位；SCT scale.data 的 HVG 子集也不能代表完整基因空间。

UCell 默认按已选归一化策略显式映射 assay：LogNormalize→RNA、SCT→SCT，读取 data；用户也可指定所有分支统一 RNA。锁定 `maxRank=1500`、ties.method=average、无 smoothing，单线程为参考值，实际支持参数以安装版本为准。输出保存原始 UCell 数值，而不是绘图缩放值。

只在完整可用 assay 的 feature universe 上做秩评分；HVG 用于 PCA，不应用作评分截断。缺失面板基因先报告，再按声明的 intersection 口径计算；实际匹配少于2个基因则该模块记 NA 并说明不足，保留空面板占位，不填0。如果用户要求严格全覆盖，按该要求停止受影响评分。

按固定 `maxRank` 复算时优先让 `UCell::ScoreSignatures_UCell` 直接读取完整表达矩阵并显式传入参数。复用预存秩时核对实际截断值。实测 UCell 2.14.0 的 `precalc.ranks` 路径使用秩矩阵最大值加一，平均并列秩可能使其偏离 1500。若不一致，改用原表达矩阵直接评分。

复用上游分数前，核对固定细胞、实际匹配的成员、表达矩阵及其 assay/layer、参与排名的基因全集和评分参数。同名模块也需核对这些条件。相同的计算只做一次，按 cell ID 回接各分支。Harmony、RPCA、PC、k 或 resolution 改变时，只要评分输入相同即可共用分数。图注注明各图实际使用的 RNA 或 SCT 层及评分口径。

技术指标和样本分类的字段映射、连续色阶、分类图例与绘图命令见 [Technical 与 Metadata 组图](cell-context.md)。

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
