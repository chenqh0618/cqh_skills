---
name: scrna-strategy-compare
description: "仅在用户明确指名 scrna-strategy-compare 时使用。对固定细胞集比较 scRNA 整合、降维与聚类策略，绘制连续身份评分、基因、UCell、技术及样本组图，提供逐信号排名、分用途参数建议和离线对比 HTML。支持成人肺与小鼠肺面板，新建小鼠肺任务可接入分层参考。"
---

# scRNA 多策略比较

在同一组细胞上比较归一化、整合、降维与聚类策略。用共同的 RNA 信号和逐样本证据评价各分支，并在离线页面并排查看原图。

## 调用与边界

仅在用户明确指名 `$scrna-strategy-compare` 或要求使用本技能时启用；同一任务的续跑沿用该选择。普通 scRNA 请求、历史调用和其他文档引用不触发。Codex 已在 `agents/openai.yaml` 关闭隐式调用。

按当前项目环境组织计算，遵循用户指定的策略和范围。已有分析只需补图或更新 HTML 时，复用对应结果。新 QC、细胞筛选范围变更、标签判定、条件差异或轨迹分析需由任务另行指定。源对象只读，输出遵循目标项目约定。

从任务目录运行随附命令。先将 shell 变量 `SCRNA_COMPARE_DIR` 设为本次加载的 `SKILL.md` 所在目录的绝对路径。文内的 `scripts/`、`assets/` 和 `references/` 相对技能目录，命令里的数据输入和输出相对任务目录。

## 1. 确定输入与本次配置

从项目规范、数据入口和运行记录核实表达矩阵／Seurat 对象、指定细胞及顺序、sample/batch/group 字段、物种、组织和 feature 标识。用细胞 ID 清单或明确的 metadata 条件筛选一次，保存筛选记录，各分支使用同一组细胞。其他数据格式按实际环境适配并验证。

先采用用户指定的策略与参数，未指定项优先采用当前项目的适用配置，再从模板中选取适合数据规模和比较目的的参考值。可以只运行指定组合或稀疏网格。计算前说明实际分支、输入与预计产物，将解析后的配置写入任务目录。[分析方法与分阶段复用](references/analysis.md) · [参考参数模板](assets/reference_config.json)

完成条件：输入细胞集、批次字段、所需策略／参数轴、表达／评分层和输出位置明确；请求值与任何实际调整分别记录。

## 2. 按对象范围准备面板

**新建且已确认的小鼠肺或气道完整比较**默认调用独立安装的 `mouse-lung-reference`。按[统一参考流程](references/unified-reference.md)在固定 RNA 上映射一次，把跨研究 L1/L2 身份、拒识明细与逐研究 L3 分开保存。单谱系只核对 L1 一致性。L3 的状态可同时计分，互斥亚型只在对应研究内判定。显式指定其他参照或关闭时沿用用户选择。其他物种、组织和历史清单继续原流程。若参考技能或数据缺失，报告实际缺项，继续不依赖它的分析。

从用户指定的对象、筛选记录和上游注释确定此次**共同整合**的基础 celltype，按展示顺序写入配置。单个基础类型内再分状态、亚簇或精细亚型时，省略 celltype 身份栏。分别整合多个独立子集时对每个对象单独判定。

先用用户和项目定义，为每个纳入类型准备 Gene、UCell 及适用的身份面板，在同一固定细胞集上展示。模板 `panels.preset` 默认为 `null`。核实物种、组织、发育阶段和目标类型后，按需用对应预设补缺。未覆盖项另查与对象匹配的来源，记录依据。[面板选择与评分](references/panels-and-plots.md)

- [成人肺四类面板](references/human-lung-panels.md) 使用 `scripts/select_human_lung_panels.py`。四个 `human_lung_*` 预设采用人肺研究、图谱及 Human MSigDB，不引入小鼠同源程序。人肺 `--immune` 包括完整免疫面板，原有 [M01–M11](references/macrophage-ucell.md) 保留在巨噬细胞条目中。
  需要分阶段的人肺身份映射或逐研究状态评分时，可另用 `human-lung-reference` 在固定 RNA 上计算。其输出与下方小鼠专用的 `mouse_lung_reference` 和 Reference 面板分开使用。
- 小鼠肺的四个 `mouse_lung_*` 预设使用 `scripts/select_mouse_lung_panels.py`。[上皮](references/mouse-lung-epithelial-panels.md) · [免疫](references/mouse-lung-immune-panels.md) · [基质](references/mouse-lung-stromal-panels.md) · [内皮](references/mouse-lung-endothelial-panels.md)

两个选择器都可用 `--list` 查名称。可组合 `--epithelial`、`--immune`、`--stromal`、`--endothelial`，也可按顺序指定类型，如 `AT2 AM Pericyte aCap`。整类只展开基础入口并覆盖细分信号。选择面板不改变对象范围。按物种分别核对成员和评分，沿用相同的绘图、逐信号排名及系统评价。父子群不能重复计数，状态分数不能证明来源。

预设 Gene、UCell、cellclass 身份、celltype 身份组图统一按 2 行 × 3 列绘图，每页最多 6 项，尾页保留空位。用 `scripts/plot_signal_panels.py` 或等效实现从冻结的细胞值和坐标生成实际图片、色阶、信号 ID 和页码。技术、元数据和簇图使用其专用布局。

逐类型核对 Gene、UCell 及适用身份栏的来源、成员、实际匹配和评分口径。将查找后仍缺的面板及原因列在对应栏。缺失 feature 与实测零表达分别登记。

补画或新建技术指标、样本元数据时，读取[Technical 与 Metadata 组图](references/cell-context.md)，将实际字段、单位、类别顺序和配色写入配置。Technical 默认两行三列展示 nCount、nFeature、线粒体比例、核糖体比例、SoupX 去除百分比和 Scrublet 原始连续评分。优先复用可核实的逐细胞分数，缺失时仅在有完整分库 filtered 原始计数及必要参数的情况下按捕获库补算。缺项写明原因，保留固定成员和原有筛选。用随附绘图脚本在同一嵌入上生成连续或分类图。

## 3. 组织计算与结果

按 [分析方法](references/analysis.md) 组织归一化、共同特征、PCA／整合、下游嵌入、建图和聚类。拟合维数、整合维数、下游维数、嵌入邻居数、SNN 邻居数分别记录。所有分支保留实际使用的 reduction 和参数，不能根据名称推测。

新建分析或重新拟合时，LogNormalize 和 SCT 选择 HVG 均默认排除**线粒体基因组编码基因、胞质核糖体蛋白基因、性别决定基因 Sry 及常用性别标记**。按 [HVG 排除规则](references/analysis.md#hvg-排除规则)合并项目排除名单，过滤后按排名取足目标数，核对共同特征和 PCA／RPCA 实际使用的基因。可在 `hvg_exclusions` 中逐类调整。保留完整表达矩阵及原有 QC、Gene 展示和 UCell 评分范围。

按表达矩阵与面板签名计算／复用 UCell，再把分数按 cell ID 对齐到各嵌入。输入和参数相同的计算只做一次；更新图形不重复训练。关键结果按项目约定保留版本，失败分支有明确状态与原因；缓存只有在签名相符时可复用。

完成条件：要求的分支有对象／坐标／聚类／分数等可追溯产物或明确失败状态；各实际组合进入结果清单。

## 4. 按基因／模块计算簇 F1 和局部纯度

完整比较按[逐信号排名方法](references/signal-clusters.md)使用固定表达和评分计算每个簇的纯度、捕获率和 F1。运行随附排名脚本，每个建图分支跨 resolution 只取一个簇，交付逐信号前三名表及入选簇的逐样本计数。

完整比较同步按 [kNN Marker Purity](references/knn-marker-purity.md) 在实际高维建图空间计算局部高信号纯度，保存全分支得分、前三分支及逐样本计数；沿用已确定的信号阈值和比较范围。

## 5. 完整比较执行系统评价

按[系统评价与输入接口](references/evaluation.md)准备同一细胞集的原始 RNA 分数、参照、独立样本、实际高维表示和原生分区。各候选共用按 cell ID 冻结的未经整合 RNA 表达和程序分数，图形各自采用的展示层单独登记。运行 `scripts/evaluate_strategies.py`，按身份图谱、聚类分辨率、类型内状态分别交付建议、备选和逐样本证据。对大网格先初筛，再对入围分区评价留出 marker 和种子稳定性。结果注明参照来源、可比范围与缺项原因。仅补图、重建网页或用户明确限定评价范围时按该范围复用数表。

启用统一参考时，在评价清单中填写 `mouse_lung_reference`。系统评价自动接入主身份，并按处理模型、研究、证据层与父类型保存 L3 排名。避免把候选重建与作者证据混成总分。再评价历史结果时另建输出目录，保留旧标签、数表和网页。

## 6. 生成左右对比 HTML

读取 [展示清单与生成器](references/viewer.md)，将组图登记为 manifest。新建包含 Gene 的完整比较时，默认从固定细胞集的全基因 RNA 和实际嵌入运行 `scripts/prepare_gene_expression.R`，将输出索引登记在 `gene_expression`。两框选择 Gene 时均可直接输入基因独立着色。只取得历史组图时沿用静态浏览并说明数据范围。[准备全基因查询数据](references/viewer.md#面板内的全基因查询)

完整比较将实算的 `evaluation.json` 通过 `--evaluation` 接入展示。`scripts/build_viewer.py` 将模板、搜索控件和本地资源打包为离线 HTML。

新比较把基础类型清单和六格规则写入 manifest 的 `celltypes`、`signal_panels_per_page: 6`。完整多类型比较传入解析后的 `by_celltype`。每个可用嵌入登记各类别的实际图页。两框共用策略、参数和嵌入，初始左侧显示 Cluster，右侧显示 Gene，可独立切换图层和页码。完整比较登记 Gene 和 UCell 的 F1 与 kNN 第一名。输出普通 HTML 及可一起移动的本地资源目录。

身份图页登记实际信号 ID 和展示名。分支参数上方单列“评估指标、Gene、UCell score、Identity”。选择有排名的信号时，两框进入最佳分支，左框显示簇图，右框定位信号页。仅有图的身份在当前分支的右框查看。

有统一参考时，按[双栏 Reference 面板](references/unified-reference.md#连接比较页)生成 `reference_panel` 索引。检验按模型与研究筛选、别名查询、同一签名跨策略固定色阶、左右独立选择和排名跳转。图谱来源证据与当前查询得分分开解释。

## 7. 验证并交付

系统评价入口变更时运行 `scripts/test_evaluate_strategies.py`，在有代表性的真实输入上核对数值、推荐和原图定位。验证当前改动涉及的细胞／feature／分数对齐、实际维数和图名、参数覆盖及图形底表；数值验证和科学解释分开。对完整性、文字裁切、固定色阶和代表图做检查。

运行生成器检查及 `scripts/test_viewer.py`；新增 Technical/Metadata 图时，同时运行 `scripts/test_cell_context.py` 并核对单位、色阶与分类图例；JS 语法、真实初始化与选择事件必须测试，HTTP 200 仅证明文件可访问。有浏览器时检查本地文件和仅以交付目录为根的 HTTP 模式下两幅图实际解码、切换与放大；缺少浏览器时明确未做视觉验收，不宣称浏览器已通过。

完整比较交付 HTML、实际参数、评价长表、用途建议与关键限制。说明 HTML 与图片目录需保持相对位置。全部请求项已有结果或明确缺项时停止扩展。

## 调用示例

```text
使用 $scrna-strategy-compare 对 sample_subset.rds 的全部细胞比较
LogNormalize/SCT × none/Harmony/RPCA，按 sample 整合。
HVG 3000，先拟合50 PCs，分别用20/30 PCs，k=15/30，resolution=0.2/0.4。
关键基因和模块使用本项目提供的面板。
生成 UMAP/tSNE 左右对比 HTML，只使用本地图片链接。
```

```text
使用 $scrna-strategy-compare 更新已有比较结果：保留计算，
模块用我提供的 modules.json 整套替换，UCell 统一用 RNA/data，
只补模块图和本地 HTML。
```
