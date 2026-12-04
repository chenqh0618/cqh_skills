# program-init

以「分析单元」为核心的生物信息学项目骨架，适用于 Claude Code 与 Codex。

```text
project/
├── CLAUDE.md / AGENTS.md      # 唯一常驻规则：入口、分析哲学、科学要求
├── UNITS.md / UNITS.html      # 生成：单元索引 / 依赖网络管理视图
├── HYPOTHESES.md              # 生成：已发表单元的假说与证据
├── .project/                  # WORKFLOW.md、DEPENDENCIES.md、units.py、templates/
├── mgmt/                      # PROJECT.md、RESOURCES.md、PLAN.md
├── explore/                   # 唯一分析入口
│   └── E03_markerSensitivity_1120_claude/
│       ├── ABSTRACT.md  AS_RUN.md  [hypotheses.toml]
│       ├── scripts/  logs/  outputs/
│       └── reports/  method.html  results.html  [hypothesis.html]
├── results/                   # 用户裁决「发表」后整目录移入
└── _archived/                 # 用户裁决「归档」后整目录移入
```

## 使用

```bash
python3 scripts/scaffold.py /absolute/project --domain scrna --env-mode shared   # 初始化
cd /absolute/project
python3 .project/units.py new cellTypeProportion --question '损伤与对照的细胞类型比例是否不同' \
    --upstream E03 --hypothesis 'H01: 损伤后 AT2 比例下降'
python3 .project/units.py start E05
python3 .project/units.py finish E05 --status completed
python3 .project/units.py check E05                       # 文档占位与链接
python3 .project/units.py publish E05 --reason '…'         # 预览；用户裁决后加 --apply
python3 .project/units.py archive E04 --reason '…' --replacement E02 --apply
python3 .project/units.py restore E04 --apply
python3 .project/units.py path E03                         # 供脚本按 ID 解析上游位置
python3 .project/units.py index                            # 重建三个索引与 hypothesis.html
```

`UNITS.html` 可离线查看。层次依赖图展示上下游顺序，星云网状图按当前可见依赖自动分簇。圆越大，直接相连的单元越多，虚线箭头表示跨簇依赖。拖动圆点或编号可调整位置。本次打开页面期间，切回同一张图会保留手动位置，点击「恢复自动布局」可重置当前图。

地址可带状态，例如 `UNITS.html#view=published&layout=network&unit=E03` 打开已发表单元的星云图，`#tab=hyp` 打开假说与证据。

## 验证

```bash
python3 -B -m unittest discover -s tests -v
```

测试只用临时小项目，覆盖脚手架冲突、单元创建与编号、发表／归档／恢复及其门槛、路径引用提示、假说渲染与项目级聚合、索引保护；不运行组学流程。
