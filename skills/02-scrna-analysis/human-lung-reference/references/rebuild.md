# v1.0 构建、校准与复核

## 生成 GitHub 汇总版

已有原始 v1.0 精简包时，在技能目录外新建输出。先设置 `HLR` 为此技能目录、`COMPACT` 为原版精简数据目录、`OUT` 为尚不存在的发布目录。原版清单摘要固定在 `scripts/package_public.py`。脚本核验原包，再依照允许列表复制研究目录、汇总统计、模型、标记和表达。它会按查询条件合并支持记录，移除逐人临床表、个体与样本编号，并分开存储表达字段。使用新目录的清单摘要重建查看器、工作簿。核对四种矩阵和两轴后再发布。禁止直接复制本机的逐人表、查看器和工作簿。

```bash
python "$HLR/scripts/package_public.py" --source "$COMPACT" --out "$OUT/v1.0"
python "$HLR/scripts/validate_reference.py" --reference "$OUT/v1.0"
python "$HLR/scripts/build_explorer.py" --reference "$OUT/v1.0" --out "$OUT/reference_explorer.html"
python "$HLR/scripts/make_workbook.py" "$OUT/v1.0" "$OUT/reference_guide.xlsx"
```

## 从原始材料复算本机库

复算另需本地的 `adams_donors.tsv` 与 `watanabe_lung.tsv`。可指向已经核验的原始 v1.0 精简包或完整库目录，见[临床表来源](evidence.md)。两份输入由 `scripts/ref_store.py` 的 `CLINICAL_SHA` 校验。缺少这两份输入时仍可直接使用和验证 GitHub 汇总包。

使用技能目录的 `scripts` 和 `references`。查询、映射和评分只读已有版本。仅在确需复算时新建互相独立的输出和缓存目录，勿在已封存版本内运行构建。输入原始文件可复用。重建依赖见 [Python](python_versions.txt) 和 [R](R_versions.txt)。记录的版本对应实际运行，不代表最低可用版本。

```bash
export HLR="$HOME/.agents/skills/human-lung-reference"
LIB=/path/to/scRNA
export HLR_CLINICAL_DIR=/path/to/local/clinical-inputs
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=python
R=Rscript
B=/scratch/human-lung-rebuild/v1.0
W=/scratch/human-lung-work
"$PY" "$HLR/scripts/build_reference.py" --out "$B" --cache "$W" --rscript "$R" \
  --hlca "$LIB/ref/singler_lung/raw/HLCA_full.h5ad" --download
"$PY" "$HLR/scripts/validate_reference.py" --reference "$B" --full
HLR_TEST_PACK="$B" "$PY" -m unittest discover -s "$HLR/tests" -v
"$R" --vanilla "$HLR/tests/test_reader.R" "$HLR" "$B"
```

`sources.tsv` 和 `supplements.tsv` 固定 URL、相对路径、文件大小和 SHA-256。`--download` 尝试续传缺少的输入。GEO 文本或网站发布物可能被替换，内容变化时拒绝继续使用旧版本号。可从已验证的完整目录按清单预置原件并去掉下载开关。HLCA 共享原件位于独立目录，构建时可用 `--hlca` 指定，也可准备清单对应的原始文件。完整包已包含筛选后矩阵，正常使用不依赖原件。

可按相同参数分别执行 `--stage prepare`、`profiles`、`models`、`compile`、`seal`。依次完成原始转换、作者定义样本块、冻结身份分类器及补充投射、条目和验证、离线目录及整库校验。`compile` 后的 `$W/compact` 已封存，若重新编译应使用新的缓存位置并带入已核验的模型。构建使用大规模稀疏矩阵，需为大文件和临时矩阵预留空间。大型 RDS 与全量单核数据建议错开运行。完整包还保留检索时的网页记录、题录、复建对照与核查结果，新下载不会重现旧网页时间戳。验证复建时应比较科学矩阵、分组、身份模型和阈值，不能只比较整个目录字节。

## 组织和表达

1. `sources.py` 按原始研究、样本、手术背景、解剖区和实验材料筛选。综合图谱按来源拆分。HLCA 读取原始计数，CELLxGENE 使用 raw/X。PedDev 读 counts 层。Murthy 的 Seurat 对象提供标签，以供体和条码回连 GEO 的 filtered 计数。其他 Seurat 对象只读取未整合的 RNA 计数，拆分层按实际名称合并。`source_audit.py` 核查重复发布物中可匹配的条码和共同基因。
2. 计数应非负、有限、整数。按来源提供的基因名称保留人类符号，去除无标识和仍为 Ensembl ID 的项。重复符号在计数层相加。基因注释版本不一致的文库先按一致的 ID 与符号取交集。只有名称的旧版输入采用无冲突的名称。每个来源保留 `provenance/qc/*.genes.tsv.gz`。去掉归并后无 RNA 的行，细胞 ID 加数据集前缀。
3. 已有作者数据沿用作者释放版本的选择，保留不适合计分的原始标签便于核查。无逐细胞分群的补充队列见 `extension.py`，至少 300 个检测基因、线粒体计数占比不高于 20%。GSE192483 在共同基因轴上执行相同阈值。统一下限不能替代每项研究的双细胞、环境 RNA 和组织损伤分析。未将这些候选加入身份训练、阈值选择或主要准确性测试。GSE227691 通过各样本过滤条码与 12 个分区中检测基因数达 200 的条码重叠作一一分配，要求双向唯一最优，并检查非空率和次优重叠，见 `GSE227691_gem_check.tsv`。
4. `profiles.py` 对计数做每个观测总量 10,000 归一化及自然对数 log1p，按供体、样本、文库、技术、条件、取材、原始标签及相应元数据建块。分别存放均值和阳性比例。相同供体的重复块按细胞数加权，来源单位之间等权。标准差异的参照组来自同来源、同阶段、同技术、同条件，按 70% 同谱系其他标签和 30% 全体其他标签的表达均值构建。缺少同谱系对照时用其余可比标签。
5. 使用固定的 1,800 个基因面板核查重复计数。每个观测至少命中 40 个非零面板基因才取稀疏列索引及计数的 BLAKE2b 128 位指纹。跨版本过滤、基因缺失或重新比对会降低检出重复的能力。另核查来源研究、文库及供体 ID。报告中分开统计供体、标本、来源组、测序池和 metacell。

## 身份模型

- 阶段固定为 adult、pediatric、fetal。L1 为上皮、内皮、间质和免疫。`taxonomy.py` 与 `source_labels.tsv` 记录词表。阶段内适当归并 T 细胞、平滑肌等子类，胎肺两种毛细血管先用共同父级。胎儿和未成年免疫群中部分子类回退到单核、巨噬或树突细胞。大类与细分类不会作为同一层级竞争。
- 锚定只选 `Healthy`、`tumor=no`、有供体 ID 的训练组。排除未分辨、过渡态、增殖等状态、细胞过少的块及无足够供体支持的类型。每块至少 3 个细胞。保留原型需至少 2 个供体和 12 个细胞。用训练队列基因交集，另剔除技术、应激、性别及部分易引入背景的标记。固定复核基因见 `taxonomy.tsv` 中的 heldout 列，不参与模型特征选择。
- 先求每一来源中每个供体和身份的均值，再等权形成来源内原型和跨来源的类型中心。按每种身份对同谱系及全局背景的加权差异选最多 40 个特征，合并去重。查询和来源原型以逆平方根均值权重、行中心化及单位长度处理。按各研究同类型相关度的均值选大谱系。成人按谱系采用加权 L2 正则化 logistic 分类器，胎肺仅上皮使用该分类器，儿童用原型。C=0.08，最大 2,000 次，tol=5×10⁻⁵。权重平衡研究、供体及身份，再开平方减小稀有群影响。缺失基因以训练均值补入分类器，原型只比较交集。
- 固定随机种子 312 和 541，用于分层预抽和每供体每类至多 100 个验证样本。5 折按供体分组，同人所有相关块在同折。每折重选特征和重拟合。以正确候选相似度与领先差第 1 百分位作下界，在网格中选取至少 10 个调用且校准精确率不低于 90% 的最大召回组合。至少需要 3 位供体。L1 拒识时同步拒绝 L2。另做整项研究留出，只有可测试研究至少 2 项、留研究召回至少 30% 且已校准的类型才列入主要 L2。该界线是本包的使用规则，不能理解为每个外部研究均能达到 90%。
- 预先冻结三个 NPZ、阈值和供体分块。训练将成人和胎肺的 BLAS 线程数定为 2，儿童为 1。改变并行浮点求和顺序可改变优化停止位置。按原环境复算比较 `calibration/replication.tsv`。外测、临床样本和用户项目均不用于调整冻结结果。

## 研究条目、marker 与评分

- `compile_reference.py` 分研究、分原始标签计算代表表达。标准化差异为目标与背景之差除以 `sqrt(0.04 + 目标均值 + 背景均值)`。正、负方向分别要求相应组检出率超过 6%，最多保留 55 个正和 30 个负排序项，其中至多 30 个正和 15 个负用于常规标签评分。少于 3 个观测、无法确定谱系、无可比标签或不足两个特异正 marker 时不建立定义。聚合样本不得解读成单细胞检出率。
- 本地组间候选程序在同一研究、阶段、技术、原始标签和肿瘤背景内比较。每组至少 3 位供体，每位至少 15 个该类细胞。要求均值差绝对值大于 0.09，除以 `sqrt(0.02 + 两组供体方差之和)` 后绝对值大于 0.35。逐一剔除任一供体后不能变号。两方向各需至少 3 个基因，分别要求所在组检出率大于 8%，各取最多 20 个。没有作显著性推断或多重校正。
- 论文表格提取见 `paper_sets.py`。Heimbach 在原表 q<0.05 且 |log₂FC|>0.2 的行中按方向选取至多 30 个基因，至少 3 个入选。Sauler AT2B 来源列只有负向基因，方向保留。LTRC 和胎肺的作者 marker 表不等于患者临床效应。只发表签名时没有样本均值或逐细胞成员。
- `score_states.py` 在全部输入基因上计算细胞内降序秩，正值并列用平均秩。零、未检出或未测成员按上限 1,500 处理。对含 n 个基因的每个方向求 `Σ max(1500-rank,0) / [1500n-n(n+1)/2]`。非空方向至少匹配一半，原有多于一个基因时至少匹配两个。两方向相减，无覆盖为 NA。单基因正向条目用原始 log 表达。分母含缺失成员，查看覆盖率后解释。
- 互斥亚型限定同一来源、阶段、技术、条件及父类，定义至少 2 个单位和 20 个观测。只在有可调用父级及同组对手时拟合阈值。采用留供体的中心和尺度，标准差下限 0.005。至少 10 个真实阳性样本、2 人、8 个正确调用、校准精确率至少 90%，否则不作肯定判定。marker 在研究内确定，留供体仅用于缩放，因此亚型校准不能当作独立外测。
- `validation.py`、`transfer_checks.py`、`validate_reference.py` 分别生成公开外测、补充疾病与吸烟检验和发布完整性核查。表格的分母与主要失败边界见 [验证报告](validation.md)。


## 附带的图表和工作簿

`render_validation.py` 从校准与外测表生成三页 PDF。`make_workbook.py` 从封存后的精简表生成八页签名与研究工作簿，制表环境另有 XlsxWriter 3.2.9。二者为阅读副本，分析优先使用 TSV、NPZ 和 H5AD。复算后可在独立输出目录运行以下命令。

```bash
"$PY" "$HLR/scripts/render_validation.py" "$W/compact" "$W/public_validation.pdf"
"$PY" "$HLR/scripts/make_workbook.py" "$W/compact" "$W/reference_guide.xlsx"
```

版本发布时检查图表与工作簿中的分母、来源和精简清单是否一致。若更换队列或模型，重新生成并审核说明、图表与目录，不能沿用旧版本的结论。


## 从完整库恢复本机精简技能

以下步骤恢复原始本机版本，含供体信息，仅适用于有本地完整库的环境。输出请选一个新目录。

完整库的 `provenance/builder/` 保留同版技能、脚本、测试和页面模板。使用经过核验的本地完整库即可在新目录重建同一精简包。运行前应从独立的资源登记记录确认 `SHA256SUMS` 的摘要。命令不更改原库、既有技能或主机绑定。

```bash
LIB=/path/to/scRNA
B="$LIB/ref/human_lung_reference/v1.0"
PY=python
SUM=$("$PY" -c 'import json,sys; print(next(r["metadata"]["checksum_manifest_sha256"] for r in json.load(open(sys.argv[1]))["resources"] if r["id"]=="human_lung_reference_v1_0"))' "$LIB/resources/catalog.json")
"$PY" "$B/provenance/builder/restore_skill.py" --reference "$B" --checksum-sha256 "$SUM" \
  --out "$HOME/local-references/human-lung-reference"
```

`review_myeloid.py` 给出成人单核与中性粒的事后复核。按事先冻结的 PedDev 成人定义计算连续差值，在五组外部或补充表达矩阵的作者分群中核对。逐细胞值保存在 `calibration/validation/myeloid_review_cells.tsv.gz`。这一步不参与模型、特征、阈值、亚型和公开主要外测结果的生成。
