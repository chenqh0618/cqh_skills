# cqh_skills

个人 skills 的统一维护仓库，覆盖科研通全文与支持材料获取、生物医学论文解读、生物信息学项目组织、结果汇报、滴答清单日程创建与 CLI 状态栏配置。默认使用中文，科学结论以实际分析输出为依据。

| Skill | 用途 | 入口 |
| --- | --- | --- |
| `program-init` | 初始化以分析单元为核心的项目工作区：explore 单入口，用户裁决发表到 results 或归档；含单元管理脚本、依赖网络 HTML、单元 reports 与项目级假说-证据汇总。 | [SKILL.md](skills/program-init/SKILL.md) |
| `project-init-loose` | 初始化松耦合项目工作区，提供任务记录、索引与可恢复归档工具。 | [SKILL.md](skills/project-init-loose/SKILL.md) |
| `ablesci-fulltext` | 通过科研通按 DOI 选择求助论文全文或支持材料，分别去重、下载核验与采纳。 | [SKILL.md](skills/ablesci-fulltext/SKILL.md) |
| `create-calendar-dida` | 以滴答远端项目清单作为白名单，按内容归类日程、添加三维标签、判断优先级并安排日期。 | [SKILL.md](skills/create-calendar-dida/SKILL.md) |
| `clarify-report` | 生成通俗易读的 Markdown 报告，包含图表解读、证据链接和术语表。 | [SKILL.md](skills/clarify-report/SKILL.md) |
| `report-ppt` | 生成正式 PPTX，包含图表解读、逐页讲稿、证据来源和成品检查。 | [SKILL.md](skills/report-ppt/SKILL.md) |
| `weekly-research-ppt` | 点名使用。按自然周或指定时段盘点本人在服务器上的研究工作，使用内置广州医科大学模板生成分章组会 PPTX。 | [SKILL.md](skills/weekly-research-ppt/SKILL.md) |
| `analysis-pipeline-html` | 按步骤解释分析目的、方法与参数、结果和关键图表，生成离线单文件 HTML；默认展开本单元，可选完整上游流程。 | [SKILL.md](skills/analysis-pipeline-html/SKILL.md) |
| `scrna-integration-delivery` | 仅用户指名时组织 scRNA 整合注释交付；内置人／小鼠肺上皮 subtype、state 与 marker 候选，按指定范围整理或补图。 | [SKILL.md](skills/scrna-integration-delivery/SKILL.md) |
| `ccs-cell-barcode` | 仅用户指名时，从 CCS、HMF 参考和细胞白名单获取匹配 reads 与细胞共识序列，附可执行流程和证据。 | [SKILL.md](skills/ccs-cell-barcode/SKILL.md) |
| `ccs-barcode-qc` | 仅用户指名时使用，HMFmmu 项目专用：从 HMF barcode 测序和已完成的细胞共识生成读数回收、细胞质量、突变谱和共享组合的离线 HTML。 | [SKILL.md](skills/ccs-barcode-qc/SKILL.md) |
| `ccs-barcode-phylogeny` | 仅用户指名时，从 HMF 细胞共识构建全样本或亚群谱系树，默认 NJ 和 ML，可选 MP。 | [SKILL.md](skills/ccs-barcode-phylogeny/SKILL.md) |
| `biomedical-paper-detail-reader` | 生物医学原始研究逐图精读，梳理研究框架、证据链和结论边界，交付独立 HTML。 | [SKILL.md](skills/biomedical-paper-detail-reader/SKILL.md) |
| `biomedical-paper-mainline-reader` | 生物医学论文主线精读，聚焦关键证据，并提炼对肺损伤修复细胞动态与分子机制研究的可迁移启发，交付独立 HTML。 | [SKILL.md](skills/biomedical-paper-mainline-reader/SKILL.md) |
| `biomedical-paper-story-reader-beginner` | 面向生物医学初学者，在故事线中补足背景、术语、实验读出和对照原理，加入概念框及读图路线，交付离线单文件 HTML。 | [SKILL.md](skills/biomedical-paper-story-reader-beginner/SKILL.md) |
| `codex-statusline` | 配置 Codex CLI 原生状态栏，支持字段选择、实用预设、预览与配置备份。 | [SKILL.md](skills/codex-statusline/SKILL.md) |
| `claude-statusline` | 生成并安装 Claude Code 状态栏，支持列选择、主题及上下文和推理强度颜色提示。 | [SKILL.md](skills/claude-statusline/SKILL.md) |

## Scientific Literature 插件

Scientific Literature 将文献检索、开放全文获取、引用核查和有出处的数据整理组合为一个 Codex 插件，内含 19 个 skills 及两个实时浏览器查看器。完整目录、配置和调用示例见 [插件使用说明](plugins/scientific-literature/README.md)。

```bash
codex plugin marketplace add chenqh0618/cqh_skills --ref main
codex plugin add scientific-literature@cqh-skills
```

## 论文解读技能的关系与选择

- `biomedical-paper-detail-reader`：逐主图及关键补图精读，适合系统核查证据链。
- `biomedical-paper-mainline-reader`：围绕核心问题精读，并固定提炼对肺损伤修复课题的迁移启发。
- `biomedical-paper-story-reader-beginner`：独立的入门故事版，在需要时解释背景、术语、实验测什么、为什么需要对照，以及关键原图怎么看；保持对负结果和结论范围的核查。

仓库的故事解读技能保留 `biomedical-paper-story-reader-beginner`，可单独复制使用，所需资源均在其目录中。mainline 侧重关键证据与肺损伤修复课题的迁移启发；beginner 侧重面向初学者的背景、术语、实验原理和读图教学。

初学者版包含 `assets/report_template.html`、`references/teaching-example.md` 和 `references/experiment-guide.md`。模板提供概念讲解框、读图提示、证据锚点及可折叠术语区；参考资料帮助解释测量、对照和证据边界，教学例子不得当作论文事实。每个报告仍须按实际论文重建通常 3–5 个关键节点，生成可独立离线阅读的 HTML。

## 维护与本地入口

独立 skills 的源码、工作流、模板和测试维护在 `skills/<名称>/`。Scientific Literature 的源码随插件打包，顶层的 19 个同名入口通过相对链接共享这些目录。`adapters/claude/` 保留两个报告 skill 已有的 Claude 手动调用配置，并通过仓库内相对软链共享资源。

本地宿主的 skills 目录链接到此仓库，修改后在此仓库提交与推送。以下命令中的仓库路径需替换为实际克隆位置；已有同名入口时先核对并移至 skills 目录之外备份，再建立链接。

```bash
skill_repo="/absolute/path/to/cqh_skills"
mkdir -p "$HOME/.agents/skills" "$HOME/.claude/skills"
for name in project-init-loose program-init ablesci-fulltext create-calendar-dida clarify-report report-ppt analysis-pipeline-html biomedical-paper-detail-reader biomedical-paper-mainline-reader biomedical-paper-story-reader-beginner; do
    ln -sT "$skill_repo/skills/$name" "$HOME/.agents/skills/$name"
done
ln -sT "$skill_repo/skills/project-init-loose" "$HOME/.claude/skills/project-init-loose"
ln -sT "$skill_repo/skills/program-init" "$HOME/.claude/skills/program-init"
ln -sT "$skill_repo/skills/analysis-pipeline-html" "$HOME/.claude/skills/analysis-pipeline-html"
for name in clarify-report report-ppt; do
    ln -sT "$skill_repo/adapters/claude/$name" "$HOME/.claude/skills/$name"
done
mkdir -p "${CODEX_HOME:-$HOME/.codex}/skills"
ln -sT "$skill_repo/skills/codex-statusline" "${CODEX_HOME:-$HOME/.codex}/skills/codex-statusline"
ln -sT "$skill_repo/skills/claude-statusline" "$HOME/.claude/skills/claude-statusline"
```

使用时保留仓库完整目录及软链；本地入口依赖该克隆目录的位置。

## 调用

在已加载对应 skill 的 Codex 会话中手动调用，例如：

```text
$project-init-loose 为指定项目初始化 mgmt/analysis/explore 工作区。
$ablesci-fulltext 求助全文，DOI：10.1126/science.ael0508
$ablesci-fulltext 求助支持材料，DOI：10.1126/science.ael0508
$create-calendar-dida 把 proj_HMFmmu_scRNA 的结果报告整理安排在明天，全天完成。
$clarify-report 根据指定分析任务的结果目录生成中文 Markdown 报告，面向非本领域读者。
$report-ppt 根据指定分析任务的结果目录制作中文 PPTX，面向初级专业人员，汇报时长 15 分钟。
$weekly-research-ppt 汇总本周研究工作。也可指定上周、过去十天或起止日期。
$analysis-pipeline-html 为 E01 生成分析流程解读 HTML。
$analysis-pipeline-html 使用模式 2，从项目原始数据到 E01 结论讲解完整流程。
$scrna-integration-delivery 整理指定分析单元的整合注释结果，并补齐组成图。
$ccs-cell-barcode 使用指定 CCS、HMF10 参考和 cell whitelist，输出匹配 reads 与细胞共识序列；混样数据另提供 sample-tag FASTA。
$biomedical-paper-mainline-reader 围绕关键证据解读论文，并提炼对肺损伤修复课题的启发。
$biomedical-paper-story-reader-beginner 面向生物医学初学者解读这篇论文，先解释必要概念和实验原理，再带读关键图并生成离线 HTML。
$codex-statusline 为 Codex 配置显示模型、剩余上下文、用量限制、目录名和 Git 分支的状态栏。
```

`scrna-integration-delivery` 仅配置 Codex 用户级入口，关闭隐式调用；普通 scRNA 分析请求不会自动选用。详细目录、DotPlot 与组成规则在显式调用后按本次任务读取。

`ccs-cell-barcode` 同样关闭隐式调用，源码和必要脚本自包含，内置已核对来源的 HMF9/HMF10 靶序列（各 1170 bp），可用 `reference.builtin` 选择，也支持外部 FASTA。需要 Python/pysam、pbmm2、seqkit；Snakemake 为可选调度器，环境与配置模板在技能目录中。支持文库内分块和多文库并行；SSD 用于临时文件，每库核验后自动清理。HMF9 与 HMF10 均有 E01 真实 CCS 预检对照。安装入口：`ln -sT "$skill_repo/skills/ccs-cell-barcode" "$HOME/.agents/skills/ccs-cell-barcode"`。验证范围见技能内 `references/validation.md`。

Claude Code 使用对应的 `/project-init-loose`、`/clarify-report`、`/report-ppt`。调用报告 skill 时可指定任务范围、结果目录、读者或听众及详略要求；两个报告 skill 保留手动调用设置，`project-init-loose` 保留原有调用行为。

`analysis-pipeline-html` 可用 `$analysis-pipeline-html` 或 Claude Code 的 `/analysis-pipeline-html` 调用，也允许针对分析流程 HTML 请求自动选用。模式 1 默认只展开指定单元，上游作为输入概述；模式 2 按实际依赖纳入必要上游。默认输出单元内的 `analysis_pipeline.html` / `analysis_pipeline_full.html`，核心图表内嵌，来源链接保留用于回查。

Claude Code 状态栏使用 `/claude-statusline` 交互选择列和主题，或使用 `/claude-statusline dracula` 指定主题。两个状态栏 skill 的独立预览与安装命令见各自的 `SKILL.md`。

## 依赖与测试

`project-init-loose` 需要 Python 3.11+ 和 Git，Python 代码仅依赖标准库。现有项目的更新方式见 [MIGRATION.md](skills/project-init-loose/MIGRATION.md)。

`ablesci-fulltext` 需要正常浏览器访问科研通；使用 Python 后备方案时需要 Playwright 与 Chromium。全文 PDF 核验脚本需要 Python 3.11+ 和 Poppler（`pdfinfo`、`pdftotext`）。从 [配置模板](skills/ablesci-fulltext/references/config.example.json) 创建本地私有配置，设置权限为 `600`；真实凭据与下载文件不提交到仓库。全文流程已实测，支持材料已验证网页选项切换，尚未完成实际求助下载的端到端测试。

`codex-statusline` 需要 Python 3.11+ 和 Codex CLI，Python 脚本仅依赖标准库。它修改 `[tui].status_line`；可用字段以当前 Codex 版本为准。

`claude-statusline` 使用 Bun 运行生成器（未安装时可用 `npx -y bun`），生成的 Bash 脚本需要 `jq`。安装时写入 `~/.claude/scripts/statusline.sh` 并更新 `~/.claude/settings.json`。

`report-ppt/scripts/pptx_support.py` 使用 Python、`python-pptx` 和 Pillow。渲染页面预览还需要 LibreOffice（或 `soffice`）与 `pdftoppm`。制作中文幻灯片时需检查目标环境的中文字体；辅助模块默认使用 `Noto Sans CJK SC`。

`analysis-pipeline-html/scripts/html_report.py` 仅依赖 Python 3.10+ 标准库，负责内嵌已核实图片、重定位来源链接及静态结构检查。PDF 图页转换按需使用已有 Poppler 或 PyMuPDF；视觉检查使用可用浏览器。打包脚本不执行科学分析，也不自动核实科学结论。

从仓库根目录运行对应测试；PPT 测试使用可导入 `pptx` 和 `PIL` 的环境：

```bash
python3 -B -m unittest discover -s skills/project-init-loose/tests -v
python3 -B -m unittest discover -s skills/program-init/tests -v
python -B -m unittest discover -s skills/report-ppt/tests -v
python3 -B -m unittest discover -s skills/analysis-pipeline-html/tests -v
```

测试使用临时小项目、合成图片与幻灯片，验证工具行为；实际报告仍需按各 skill 的工作流核实科学证据与成品可读性。

## project-init-loose 历史

2026-09-12 从 [原独立仓库](https://github.com/chenqh0618/project-init-loose) 迁入 `skills/project-init-loose/`，保留截至 `37196849d0587def9d2b7e77ab6887df4aed2418` 的全部 7 次提交及原提交哈希。旧仓库归档用于回溯，后续开发在本仓库进行。

此次迁移调整 skill 的维护位置和本地入口。已有科研项目中的生成文件按各项目需要，通过迁移说明选择性更新。

