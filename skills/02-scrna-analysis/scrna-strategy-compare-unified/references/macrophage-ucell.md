# 人肺与小鼠肺巨噬细胞 UCell 模块

[成人肺免疫字典](../assets/human_lung_immune.json) · [成人肺面板](human-lung-panels.md) · [小鼠肺免疫预设](mouse-lung-immune-panels.md) · [评分口径](panels-and-plots.md)

两物种的免疫字典各自包含下表的巨噬细胞状态程序。就 M01–M11 而言，`Macrophage` 收录 11 组，`AM` 收录 8 组，`IM` 收录 10 组。同一 ID 跨入口只算一次。完整入口另含身份、其他状态及功能模块。人肺按用户原始配方读取，不加载鼠版。

## 选择和导出

在任务目录运行，`SCRNA_COMPARE_DIR` 指向本技能目录。人肺 `--immune` 展开全部免疫基础类型。只需要 M01–M11 时，按固定 ID 从巨噬细胞成员字典提取，保留该模块组的原始顺序。

~~~bash
hs="$SCRNA_COMPARE_DIR/scripts/select_human_lung_panels.py"
mm="$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py"
python3 "$hs" Macrophage > human_macrophage.json
python3 "$hs" Macrophage --format modules | python3 -c '
import json, sys
all_sets = json.load(sys.stdin)
ids = [f"Mac_Hs_M{i:02d}" for i in range(1, 12)]
print(json.dumps({k: all_sets[k] for k in ids}, indent=2))
' > human_M01_M11.json
python3 "$hs" AM IM --format gmt > human_subsets.gmt
python3 "$mm" Macrophage > mouse_macrophage.json
~~~

- `human_M01_M11.json` 可用作 `panels.modules_file`。追加时使用 `modules_mode=merge`，按各入口原有归属并入。保留完整导出以查 `sources` 与成员。选取单独的 AM 或 IM 时直接按相应入口中 `Mac_Hs_M` 前缀过滤。
- 人版 ID 为 `Mac_Hs_M01` 至 `Mac_Hs_M11`，原中文名见 `label_zh`，英文短名见 `label`。鼠版使用 `Mac_Mm_M` 前缀。表中的“子入口”指 M01–M11 适用的子面板。
- [Zhang 等的人肺 LTRC 研究](https://doi.org/10.1038/s41588-025-02480-z)在图 3a,b 对 IM_CHIT1 的描述中列出与 M08 相同的六个成员。M08 继续标为用户配方。M09 核对 MMP9 和 MMP12 各自贡献。M1-like 与 M2-like 可同时活跃。分数不能单独确认来源、解剖定位、保护作用、胞葬效率或损伤。

| 编号 | 原名 | 人肺 | 小鼠肺 | 子入口 |
|---|---|---|---|---|
| M01 | 促炎型 AM | IL1B IL1A CXCL3 CXCL5 CCL2 | Il1b Il1a Cxcl5 | AM |
| M02 | 促炎趋化型巨噬细胞 | TNF CXCL8 CXCL2 CCL3 | Tnf Ccl3 | AM、IM |
| M03 | 单核来源炎症型 | VCAN S100A8 CCL2 CHIT1 | Vcan S100a8 Chit1 | AM、IM |
| M04 | 抗炎保护型 IM（ICM） | LGMN APOE MARCO | Lgmn Apoe Marco | IM |
| M05 | 免疫调节型 IM | LILRB4 IL10 IL1RN | Il10 Il1rn | IM |
| M06 | 胞葬与炎症消退型 | MERTK CD44 PPARG FABP5 ME1 | Mertk Cd44 Pparg Fabp5 Me1 | AM、IM |
| M07 | 补体及抗蛋白酶型 | C1QA C1QB C1QC SERPINA1 | C1qa C1qb C1qc | AM、IM |
| M08 | 异常修复／重塑型 IM | CHIT1 CHI3L1 PLA2G7 GPNMB MMP9 SPP1 | Chit1 Chil1 Pla2g7 Gpnmb Mmp9 Spp1 | IM |
| M09 | 蛋白水解损伤型 | MMP9 MMP12 | Mmp9 Mmp12 | AM、IM |
| M10 | M1-like | NOS2 CD40 IL1B TNF | Nos2 Cd40 Il1b Tnf | AM、IM |
| M11 | M2-like | MRC1 CD163 MSR1 TREM2 | Mrc1 Cd163 Msr1 Trem2 | AM、IM |

## 同源映射和解释限制

人版的 44 个成员记录涉及 39 个基因。使用 [MGI 人鼠同源报告](https://www.informatics.jax.org/downloads/reports/index.html) 中 2026-12-14 的 `HOM_MouseHumanSequence.rpt`，按 DB Class Key 关联人和鼠，合并每个人基因的所有同源组。鼠版保留 33 个不同基因，共 37 条成员记录。

- 按人到鼠的方向只取唯一目标。`CCL3 → Ccl3`、`CXCL5 → Cxcl5`、`FABP5 → Fabp5` 在反向上有多个对应人基因。其余 30 对双向唯一。
- `CCL2`、`CXCL2`、`CXCL3`、`SERPINA1` 各有多个鼠目标。`CXCL8`、`LILRB4` 在本次报告中没有鼠目标。以上 6 个基因均不计入鼠版。
- 人版 39 个、鼠版 33 个不同符号均已核对 Cell Ranger GRCh38 / GRCm39 2024-A 注释。鼠版 M08 中的 [Chi3l1](https://www.informatics.jax.org/marker/key/41331) 在该版注释下为 `Chil1`（ENSMUSG00000064246，MGI:1340899）。换用其他注释时核对稳定 ID，同一成员只计一次。
- 每个鼠版模块的 `human_module` 和 `excluded_human_genes` 记录来源及排除项。逐基因目标保存在 `provenance.macrophage_orthology.targets`，混选多类时见 `provenance.by_component.mouse_lung_immune` 下的同名记录。原配方与同源报告的校验值见 `provenance.sources`。

**鼠版 M02 仅保留 Tnf 和 Ccl3。M07 仅反映 C1q 相关转录，缺少抗蛋白酶成员。** 同编号跨物种需按实际成员分别解释。实际对象仍需逐项核对覆盖。交集不足两个成员时记为 NA，区分缺失与实测全零。
