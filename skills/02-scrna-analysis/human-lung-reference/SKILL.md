---
name: human-lung-reference
description: "在原代人肺组织 scRNA-seq、snRNA-seq 和远端肺分析中查询正常、发育、吸烟、停烟、COPD、IPF 及感染相关细胞身份、研究亚型、状态、marker 和表达参考。需要可追溯的人肺参考、分阶段 RNA 映射或状态评分时使用。仅限人肺组织。"
---

# 人肺组织单细胞参考库

v1.0 含 46 条研究记录、3,480 条定义和 2,937 条代表表达谱。成人、胎肺、出生后未成年分别提供 36、20、20 个有跨研究支持的 L2 身份。

将 `HLR` 设为本文件所在目录。GitHub 汇总版可离线查询、映射、评分、导出代表表达，无需下载逐细胞文件。支持记录按筛选条件汇总。供体编号、临床明细、逐样本表达和原始材料仅在另行配置的本机参考中使用。使用前核对 [来源与再使用说明](references/NOTICE.md)。

## 选择入口

- [离线目录](assets/reference_explorer.html) 支持固定一个条目，在另一研究中对照原始名称、marker、支持单位数、吸烟史及表达。页面对应随附版本。
- [研究与验证工作簿](assets/reference_guide.xlsx) 按问题汇总研究、表达分支、公开暴露记录、逐类外测和签名方向。
- [研究索引](references/studies.tsv) 和 [检索与证据](references/evidence.md) 区分原始研究、汇总图谱、同一数据再分析和仅有签名的来源。
- [验证与限制](references/validation.md) 和 [三页公开检验图表](assets/public_validation.pdf) 记录哪些类型可以跨研究使用、哪些需要复核。先确认样本的发育阶段、取材和 RNA 层。
- [文件与 Python/R 接口](references/interface.md) 用于其他技能和流水线。保存实际参考的版本、清单 SHA-256、条目 ID、过滤条件和缺失基因。
- [重建与方法](references/rebuild.md) 只在需要重新生成数据或审计来源时读取。

## 离线检索

Python 3.11 以上可直接查询。矩阵、映射和评分使用 NumPy、SciPy、pandas、h5py、AnnData、threadpoolctl。使用有这些依赖的 Python 环境，按安装位置设置 HLR。

```bash
export HLR="$HOME/.agents/skills/human-lung-reference"
export PYTHONNOUSERSITE=1
python "$HLR/scripts/lookup.py" celltype AT2 --stage adult --limit 8
python "$HLR/scripts/lookup.py" study GSE173896 --smoking former --quit-min-months 24 --condition COPD --support --limit 2
python "$HLR/scripts/lookup.py" study GSE302339 --quit-year 2009 --unit-type donor --limit 3
python "$HLR/scripts/lookup.py" gene SPP1 --cellclass Immune --limit 12
python "$HLR/scripts/lookup.py" all --model Cessation --grade paper
python "$HLR/scripts/export_reference.py" celltype AM --format centroids --out AM.tsv.gz
python "$HLR/scripts/export_reference.py" all --stage fetal --format gmt --out fetal.gmt
```

使用 `--unit-type donor` 限定明确供体。GSE173896 可查停烟月数。GSE302339 记录的戒烟年份不能换算成时长。筛选只保留同一条支持记录满足全部条件的定义。汇总版不支持按供体编号检索。代表谱覆盖定义中的整个来源组。取单独供体、时长或样本表达时使用完整包的 `--format profiles`。

## 映射与评分

输入是细胞 × 人类基因符号的 H5AD，细胞 ID 唯一。默认使用 X 的原始计数。已按每细胞一万归一化并取自然对数 `log1p` 时，两步均加 `--layer log1p`。命名计数层使用 `--layer layer:counts`。在计数层合并重复符号。输入为 Ensembl ID 时，先用 `prepare_symbols.py` 和同版本的注释表转换，核对每细胞的 UMI 保留量。命令见[输入整理](references/interface.md#输入整理)。排除 SCT 残差、整合表达、降维坐标和仅高变基因的输入。

```bash
python "$HLR/scripts/map_reference.py" query.h5ad --stage adult --out mapped
python "$HLR/scripts/score_states.py" query.h5ad --stage adult --out mapped \
  --assignments mapped/assignments.tsv.gz
```

1. 成人默认 `adult`，胚胎与胎肺选 `fetal`，出生后未成年选 `pediatric`。混龄对象分开调用。评分单独指定 `--stage all` 可查看其他阶段及阶段未明的相似程序。单谱系评分加 `--scope Epithelial`、`Endothelial`、`Stromal` 或 `Immune`。这个参数只筛签名列，仍为所有细胞评分。仅看上皮细胞时，按细胞 ID 连接 `reference_parent=Epithelial`。严格的状态列还要限定 `kind=state`，见[按谱系取分数](references/interface.md#按谱系取分数)。
2. L1 用 `reference_parent`，跨研究 L2 用 `reference_label`。保留 `unknown`、拒识原因和备选身份。`l2` 含仅在来源内支持的暂定判定。比较多套整合方案时，在同一份固定 RNA 上映射一次并复用，禁止用待比较的分组或聚类调整阈值。
3. L3 保留来源和原名。仅在同一个 `comparison` 内比较互斥亚型，使用通过阈值的 `call`。连续状态可以共存。先核对正负方向、覆盖率与测序深度。新生儿的平滑肌、肌成纤维、AT1/AT2、T/NK，胎肺的芽尖与早期气道祖细胞，成人的 Club 和部分间质类型尤其需要复核。查询结果另附 `external_evidence.tsv` 供逐类核对。
4. 统计按供体，区分细胞、细胞核、组织块、复用亚集、混样及 metacell。癌旁和远癌组织单列。既往吸烟不能替代明确停烟时长。横断面相似性不能确定可逆性、命运、疾病诊断或个体暴露史。

**成人髓系特别注意**　主模型没有中性粒细胞类别，单核判定可混入中性粒细胞。保留原分群。完成含免疫签名的评分后，使用 `python "$HLR/scripts/review_myeloid.py" mapped --out myeloid_review.tsv.gz` 查看同来源的四个分数和相对差值。详见[复核方法](references/interface.md#成人髓系复核)。不可把差值当成新身份或诊断。

## 可选的本机完整参考

仅在已有受信任的完整数据目录时绑定。本机未绑定时，直接运行最后一条命令核验内置汇总版。

```bash
python "$HLR/scripts/configure_reference.py" set /path/to/human_lung_reference/v1.0 --full
python "$HLR/scripts/configure_reference.py" show
python "$HLR/scripts/configure_reference.py" check --full
python "$HLR/scripts/validate_reference.py" --version 1.0
```

优先级为显式 `--reference`、`HUMAN_LUNG_REFERENCE_DIR`、当前用户在本机的配置、内置精简包。挂载失效或清单改变时停止。切换主机后重新绑定。`unset` 仅移除绑定。所有查询结果写到参考目录之外。
