# 分析单元工作约定

工具：`python3 .project/units.py <命令>`（项目根运行，Python 3.11+）。目录结构、编号、索引和迁移都由它完成，不手工建目录或改索引。

```text
explore/E03_xxx/ ──用户裁决──▶ results/E03_xxx/    发表：可靠结果，供下游使用
                 └──────────▶ _archived/E03_xxx/  归档：放弃、被替代或无后续价值
```

## 拆分单元

一个单元回答一个可以独立下判断的问题，做完就能说「是 / 否 / 还看不出，下一步做什么」。

- 用户的一个要求包含多个这样的问题时，自主拆成多个单元并用 `--upstream` 串联，无需逐个请示。先开最能决定方向的那个；后续单元在上游有信号后再建，不预先铺满。
- 单元保持小而独立：一条清晰的数据流，产物能被别人不读脚本就用上。预计产物会被多个下游复用（如整合对象、注释表）时单独成单元。
- 修 bug、补图、同一问题下的参数敏感性留在原单元；问题、比较对象或推断目标变了就新开。

## 新建与执行

```bash
python3 .project/units.py new markerSensitivity --question '注释结果是否依赖 marker 选择' \
    --upstream E01 --hypothesis 'H02: 换用独立 marker 集后主要细胞类型比例不变'
python3 .project/units.py start E03
python3 .project/units.py finish E03 --status completed    # 或 failed
```

- 名称用 camelCase；`--question` 一行。`--hypothesis` 可重复、可省略：单元确实在检验一个可被结果否定的判断时才写，纯描述或数据处理单元不需要。`H02:` 前缀是项目级编号，跨单元检验同一假说时复用。
- 单元内：`scripts/` 代码、`logs/` 日志、`outputs/` 当前有效产物（可分 `figures/`、`tables/`、`objects/`）、`reports/` 讲解页；`config/`、`work/`（可重建的中间文件）按需自建。
- **路径**：单元会在三个目录间整体移动。脚本内部用相对单元根的路径；读取上游用 `python3 .project/units.py path E01` 得到其当前位置，不写死 `explore/…` 或 `results/…`。
- 选参考数据、工具和环境前查 `.project/DEPENDENCIES.md`；已验证可用的直接复用。新增依赖装进项目环境，不补装共享环境，缺依赖时明确失败。

## 精简保存

- **过程** 保留复现所需的最终脚本、配置、关键运行记录和必要日志。可重建的中间结果尽量不写入磁盘，确需暂存时放在 `work/`。本次生成的试验脚本、调试输出、临时图表和重复日志用完即清理。
- **结果** `outputs/` 只放支撑判断、追溯证据或供下游直接复用的有效产物。能用汇总表或必要字段交付时，避免复制完整数据。
- **大文件** 默认不为各步骤保存完整的 Seurat、AnnData 对象或表达矩阵。仅在文件是核心交付物、有明确下游用途或重算成本很高时保留，并在 `AS_RUN.md` 简述理由。仅为避免昂贵重算而保留的缓存放在 `work/`。
- **图片** 每张图默认只保存一份最终版 PNG，不同时导出 PDF。用户指定其他格式或确需矢量图时按需导出。

## 交付一个单元

执行结束后依次完成，然后向用户汇报：

1. **`ABSTRACT.md`**：问题、当前结论、关键数字与产物入口、范围与限制，一页以内。这是其他 agent 判断相关性的唯一低成本入口，结论变了就更新；顶部 TOML 块只通过工具或按原格式修改。
2. **`AS_RUN.md`**：最终实际执行的命令、输入、环境与影响结果的变更。只记最终事实，不记过程流水和纯样式调整。
3. **`reports/method.html`、`reports/results.html`** 按模板将黄色提示块替换成正文。面向没读过代码的合作者，先说为什么，再说做了什么。放图前实际看过，数字写明对象、分母和方向。`results.html` 的「下游」一节须列出可复用产物（没有时写明）并给出对下一步方向的判断。
4. **`hypotheses.toml`**（有假说时）：填 `verdict`、证据条目与 `next`。`reports/hypothesis.html` 由 `index` 生成，不手写。后补假说时复制 `.project/templates/unit/hypotheses.toml`。
5. **交付前清理** 核对大文件的用途，确认报告、假说证据和下游依赖不受影响。只清理本次生成且确认无用的临时文件、重复副本和过时草稿，保留关键结果的可追溯版本。
6. 运行 `python3 .project/units.py check E03` 与 `index`。
7. **给出裁决建议**：发表、归档或继续，各附一句依据，然后等用户决定。

**HTML 资源链接**　独立预览可能只开放 `reports/`，指向目录外的链接会失效。在 `reports/` 下为图表等资源建立相对软链接，HTML 用目录内的相对路径引用，避免复制文件。交付前以 `reports/` 为根目录验证资源可访问。

## 发表、归档与恢复

裁决属于用户。agent 负责给建议和预览，用户明确表态后才加 `--apply`。

```bash
python3 .project/units.py publish E03 --reason '用户确认：注释稳健，作为下游比例分析的基础'
python3 .project/units.py archive E02 --reason '被 E05 取代' --replacement E05
python3 .project/units.py restore E02          # results/ 或 _archived/ → explore/
```

- **发表前**是集中做严格检查的时点：对照实际输出核对关键数字、样本范围和比较方向，排查最可能推翻结论的一两个混杂或替代解释。工具要求状态 completed、文档无占位且链接有效、上游没有被归档；上游仍在 `explore/` 时只作提示，由用户判断是否可接受。
- 发表后需要改动结论或重跑：先 `restore` 回 `explore/`，改完重新裁决。补一张图、修正文字可原地进行。
- 归档要求单元未在运行，且没有尚未完成的下游依赖它。归档单元不直接执行，需要时先恢复。
- 预览输出的 `path_references` 列出其他单元和 `mgmt/` 中写着旧路径的文件，迁移后按需修正。
- 迁移是同文件系统 rename，不复制、不删除。清理已有文件以回收空间时，先列出具体文件、可释放空间与重算成本，取得用户授权后执行。原始数据只读，保留两份 md、脚本、配置和 reports。

## 查看与管理

- 人：打开项目根 `UNITS.html`，可切换全部 / 活跃 / 已发表三个范围，查看依赖网络与假说-证据。
- agent：读 `UNITS.md` 定位，再读候选 `ABSTRACT.md`；需要方法或追数字时才进 `AS_RUN.md`、脚本和结果表。
- `HYPOTHESES.md` 汇总已发表单元的假说与证据。方向调整和关键决定记在 `mgmt/PLAN.md`，保持当前状态而不是流水账。

## 按需审核

用户要求审核时才做，可委派 `reviewer` 角色。针对指定单元和问题，从实际文件和数字判断结论是否成立及适用范围；优先指出会改变科学判断的问题，不要求穷举复算。没有发现问题也是有效结果。

## Git

Git 跟踪规则文档、`mgmt/`、`.project/` 和三个生成索引。在 `explore/`、`results/`、`_archived/` 中，每个单元都跟踪 `scripts/`、`config/` 下的文件，以及单元根目录的 `ABSTRACT.md`、`AS_RUN.md` 和存在时的 `hypotheses.toml`。通用大文件和缓存忽略规则同样适用。

单元的 `outputs/`、`work/`、`logs/`、`reports/` 等其余内容不纳入 Git，按「精简保存」决定本地留存范围。项目级 `data/`、`envs/`、`resources_ref/` 和 `docs/` 继续按 `.gitignore` 忽略。
