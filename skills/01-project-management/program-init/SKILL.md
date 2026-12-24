---
name: program-init
description: 初始化以分析单元为核心的生物信息学项目工作区，支持 Claude Code 和 Codex。用于 program-init、初始化项目，或创建 explore → results / _archived 骨架：explore 为唯一分析入口，完成后由用户裁决发表或归档；附带单元管理脚本、依赖网络 HTML、单元 reports 模板和项目级假说-证据汇总。
compatibility: "Codex 或 Claude Code。项目脚手架使用 Python 和 Git。"
---

# Program Init

为指定项目铺设 `explore/`（唯一分析入口）、`results/`（已发表的可靠结果）、`_archived/`、`mgmt/` 和 `.project/`。骨架、单元生命周期和所有索引由脚本固定；初始化只建立组织约定和背景清单，科学结论由后续真实分析产生。

## 初始化

1. 从用户指令或当前上下文确定目标目录并解析真实路径；无法确定时才询问。
2. 读已有规则、背景文档和数据入口，够说明研究背景、数据位置和样本设计即可；大型数据只看清单、元数据和浅层结构。
3. 运行脚手架（Python 3.11+ 与 Git，仅标准库）：

   ```bash
   python3 "<skill目录>/scripts/scaffold.py" "<项目绝对路径>" --domain scrna --env-mode shared
   ```

   三个参数都可省略、互相独立：`--domain` 记录分析领域；`--env-mode shared|project` 记录默认环境方式（依赖已满足的短期项目用 shared，长期或需新增依赖用 project，用户已有选择优先）；`--reference-root` 指定参考代码库。scRNA/snRNA 领域默认关联 `/public/data/cqh_data/proj_sync/tools_db/scRNA`，并应阅读其 `docs/PROJECT_USAGE.md`；其他领域不自动关联。
   脚本先检查全部受管理路径，有冲突即整体失败且不留半成品。冲突时与用户确认如何处理已有内容，不通过删除文件绕过。
4. 依据实际材料回填：根 `CLAUDE.md` 的项目名与一句话背景、`mgmt/PROJECT.md`（背景、科学问题、实验设计与独立重复）、`mgmt/RESOURCES.md`（研究数据真实路径）、`.project/DEPENDENCIES.md`（环境、参考数据、工具的实际路径与状态）。未知的写未知；只有缺失项妨碍当前要求时才询问。初始化不安装软件、不下载资源、不创建分析单元。
5. 已有规划文档时保留原件，把仍有效的方向和下一步整理进 `mgmt/PLAN.md`。
6. 简述生成位置、已填事实和仍未知的信息。用户同时授权了分析时直接继续：按生成的 `.project/WORKFLOW.md` 新建第一个分析单元。用户要求提交时只暂存本次生成和回填的文件。

## 生成后的工作方式

日常规则都在生成的项目里，此处只给全貌：

- 根 `CLAUDE.md`（`AGENTS.md` 为其软链）是唯一常驻规则：读取入口、分析哲学（先做能决定方向的分析，验证为决策服务，严格检查集中在发表前）和科学要求。
- `.project/WORKFLOW.md` 说明单元拆分、交付、发表与归档；`python3 .project/units.py` 负责 `new / start / finish / check / publish / archive / restore / path / index`。
- 每个单元：`ABSTRACT.md`、`AS_RUN.md`、`scripts/ logs/ outputs/`，以及 `reports/method.html`、`reports/results.html`；有假说时加 `hypotheses.toml`，由脚本渲染 `reports/hypothesis.html`。
- 项目根的 `UNITS.md`、`UNITS.html` 和 `HYPOTHESES.md`（已发表单元的假说与证据）均由 `index` 生成。`UNITS.html` 顶部可按名称、问题或当前结论检索全部、活跃或已发表单元。总表列出当前范围的命中项，依赖图同时显示这些单元的直接上下游，可跨范围查看。关系图默认按层次展示，也可切换到自动分簇的星云图并拖动节点。
- 按工作流精简保存。只留复现、证据追溯和下游复用所需的文件，避免保存大型中间对象，每张图默认只保存一份 PNG。交付前清理本次生成的无用临时文件。
- 三个状态的单元采用相同的 Git 规则，跟踪 `scripts/`、`config/`、`ABSTRACT.md`、`AS_RUN.md` 和可选的 `hypotheses.toml`。单元产物、报告、日志和缓存不纳入 Git。

本 skill 用于初始化新项目。已有 A/E 双入口项目如需迁移，应与用户逐项确认迁移范围。
