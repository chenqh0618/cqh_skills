---
name: scrna-strategy-compare
description: "仅在用户明确指名 scrna-strategy-compare 时使用。对固定细胞集比较 scRNA 整合、降维与聚类策略，绘制连续身份评分、基因、UCell、技术及样本组图，提供逐信号排名、分用途参数建议和离线对比 HTML。"
---

# scRNA 多策略比较

两个画框共用上方选择的整合策略、参数和嵌入。初始左框为 Cluster，右框为 Gene。每框内部独立选择 Cluster、Gene、UCell、cellclass 身份、适用的 celltype 身份、Technical 或 Metadata，并独立翻页。身份图按逐细胞连续评分着色。

## 调用与边界

仅在用户明确指名 `$scrna-strategy-compare` 或要求使用本技能时启用；同一任务的续跑沿用该选择。普通 scRNA 请求、历史调用和其他文档引用不触发。Codex 已在 `agents/openai.yaml` 关闭隐式调用。

这是流程规范、参考配置和展示工具，计算由 agent 按项目环境实现。用户指定的策略与范围优先；已有分析只需补图或更新 HTML 时，复用对应结果。本技能不自动开展新 QC、细胞删选、标签判定、条件差异或轨迹分析。源对象只读，输出遵循目标项目约定。

## 1. 确定输入与本次配置

先查项目规范、数据入口和实际运行记录，核实表达矩阵／Seurat 对象、指定细胞集合及顺序、sample/batch/group 字段、物种和 feature 标识。支持细胞 ID 清单或明确的 metadata 筛选；保留筛选审计，固定后的细胞成员在所有分支一致。其他数据格式按实际环境适配并验证，不默认为已转换。

读取 [分析方法与分阶段复用](references/analysis.md)，以用户要求 > 本次适用的项目配置 > [参考参数模板](assets/reference_config.json) 确定运行参数。模板给出 E10 风格的可替换参考值，不限定策略种类，也不强制完整网格。计算前说明分支规模、输入和预计产物，并把解析后的配置保存至任务目录；只有影响结果且无法解决的缺口才询问。

完成条件：输入细胞集、批次字段、所需策略／参数轴、表达／评分层和输出位置明确；请求值与任何实际调整分别记录。

## 2. 按对象范围准备面板

从用户指定的对象、筛选记录和上游注释确定此次**共同整合**的基础 celltype，按展示顺序写入配置。单个 AT2 内再分状态、亚簇或精细亚型，仍按一个 celltype 处理，省略 celltype 身份栏。分别整合多个独立子集时对每个对象单独判定。

按[面板、评分与图形](references/panels-and-plots.md)准备连续身份评分。多 celltype 时，Gene 和 UCell 均纳入公共面板及**每个纳入类型**已有的专用基因和模块，按类型组织，在全部固定细胞上计算和展示。优先使用项目面板，缺项从适配的技能预设、匹配物种与组织的可追溯来源补齐。小鼠肺上皮可用[内置字典](assets/mouse_lung.json)。

内置 `mouse_lung` 的 Gene 和 UCell 采用 E96 六类的完整主表和附录。按本次类型运行 `scripts/select_mouse_lung_panels.py AT2 Club` 等命令，保存解析结果。各类型的基因、程序及单基因表达项见[逐类型索引](references/mouse-lung-panels.md)。用户可显式替换基因、增删或替换模块。

Gene、UCell、cellclass 身份、celltype 身份统一按 2 行 × 3 列绘图，每页最多 6 项，尾页保留空位。用 `scripts/plot_signal_panels.py` 或等效实现从冻结的细胞值和坐标生成实际图片、色阶、信号 ID 和页码。技术、元数据和簇图使用其专用布局。

逐类型核对 Gene、UCell 及适用身份栏的来源、成员、实际匹配和评分口径。将查找后仍缺的面板及原因列在对应栏。缺失 feature 与实测零表达分别登记。

补画或新建技术指标、样本元数据时，读取[Technical 与 Metadata 组图](references/cell-context.md)，将实际字段、单位、类别顺序和配色写入配置，用随附绘图脚本生成同一嵌入上的连续或分类图。

## 3. 组织计算与结果

按 [分析方法](references/analysis.md) 组织归一化、共同特征、PCA／整合、下游嵌入、建图和聚类。拟合维数、整合维数、下游维数、嵌入邻居数、SNN 邻居数分别记录。所有分支保留实际使用的 reduction 和参数，不能根据名称推测。

按表达矩阵与面板签名计算／复用 UCell，再把分数按 cell ID 对齐到各嵌入。输入和参数相同的计算只做一次；更新图形不重复训练。关键结果按项目约定保留版本，失败分支有明确状态与原因；缓存只有在签名相符时可复用。

完成条件：要求的分支有对象／坐标／聚类／分数等可追溯产物或明确失败状态；各实际组合进入结果清单。

## 4. 按基因／模块计算簇 F1 和局部纯度

完整比较按[逐信号排名方法](references/signal-clusters.md)使用固定表达和评分计算每个簇的纯度、捕获率和 F1。运行随附排名脚本，每个建图分支跨 resolution 只取一个簇，交付逐信号前三名表及入选簇的逐样本计数。

完整比较同步按 [kNN Marker Purity](references/knn-marker-purity.md) 在实际高维建图空间计算局部高信号纯度，保存全分支得分、前三分支及逐样本计数；沿用已确定的信号阈值和比较范围。

## 5. 完整比较执行系统评价

按[系统评价与输入接口](references/evaluation.md)准备同一细胞集的原始 RNA 分数、参照、独立样本、实际高维表示和原生分区。各候选共用按 cell ID 冻结的未经整合 RNA 表达和程序分数，图形各自采用的展示层单独登记。运行 `scripts/evaluate_strategies.py`，按身份图谱、聚类分辨率、类型内状态分别交付建议、备选和逐样本证据。对大网格先初筛，再对入围分区评价留出 marker 和种子稳定性。结果注明参照来源、可比范围与缺项原因。仅补图、重建网页或用户明确限定评价范围时按该范围复用数表。

## 6. 生成左右对比 HTML

读取 [展示清单与生成器](references/viewer.md)，将组图登记为 manifest。完整比较将实算的 `evaluation.json` 通过 `--evaluation` 接入展示。随附的 `scripts/build_viewer.py` 将模板和搜索控件打包为离线 HTML。

新比较把基础类型清单和六格规则写入 manifest 的 `celltypes`、`signal_panels_per_page: 6`。完整多类型比较传入解析后的 `by_celltype`。每个可用嵌入登记各类别的实际图页，两个框共用此清单。完整比较登记 Gene 和 UCell 的 F1 与 kNN 第一名。输出普通 HTML 及可一起移动的本地资源目录。

身份图页登记实际信号 ID 和展示名。分支参数上方单列“评估指标、Gene、UCell score、Identity”。选择有排名的信号时，两框进入最佳分支，左框显示簇图，右框定位信号页。仅有图的身份在当前分支的右框查看。

## 7. 验证并交付

系统评价入口变更时运行 `scripts/test_evaluate_strategies.py`，在有代表性的真实输入上核对数值、推荐和原图定位。验证当前改动涉及的细胞／feature／分数对齐、实际维数和图名、参数覆盖及图形底表；数值验证和科学解释分开。对完整性、文字裁切、固定色阶和代表图做检查。

运行生成器检查及 `scripts/test_viewer.py`；新增 Technical/Metadata 图时，同时运行 `scripts/test_cell_context.py` 并核对单位、色阶与分类图例；JS 语法、真实初始化与选择事件必须测试，HTTP 200 仅证明文件可访问。有浏览器时检查本地文件和仅以交付目录为根的 HTTP 模式下两幅图实际解码、切换与放大；缺少浏览器时明确未做视觉验收，不宣称浏览器已通过。

完整比较交付 HTML、实际参数、评价长表、用途建议与关键限制。说明 HTML 与图片目录需保持相对位置。全部请求项已有结果或明确缺项时停止扩展。

## 调用示例

```text
使用 $scrna-strategy-compare 对 sample_subset.rds 的全部细胞比较
LogNormalize/SCT × none/Harmony/RPCA，按 sample 整合。
HVG 3000，先拟合50 PCs，分别用20/30 PCs，k=15/30，resolution=0.2/0.4。
关键基因改为 Sftpc,Ager,Scgb1a1,Orm1,Krt8,Cldn4；模块用小鼠肺上皮预设。
生成 UMAP/tSNE 左右对比 HTML，只使用本地图片链接。
```

```text
使用 $scrna-strategy-compare 更新已有比较结果：保留计算，
模块用我提供的 modules.json 整套替换，UCell 统一用 RNA/data，
只补模块图和本地 HTML。
```
