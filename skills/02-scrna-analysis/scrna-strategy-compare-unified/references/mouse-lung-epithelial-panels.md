# 小鼠肺上皮面板

[内置字典](../assets/mouse_lung_epithelial.json) · [选择器](../scripts/select_mouse_lung_panels.py) · [评分规则](panels-and-plots.md) · [免疫](mouse-lung-immune-panels.md) · [基质](mouse-lung-stromal-panels.md) · [内皮](mouse-lung-endothelial-panels.md)

`mouse_lung_epithelial` 覆盖下表六类小鼠肺上皮细胞，共 98 个展示基因（含 6 个单基因表达项）和 45 个 UCell 模块。六类共用 6 个基因和 12 项程序。各行计数包含共有项和该类型的附录。四套小鼠肺预设共享 7 组 cellclass 身份参考。

从任务目录运行。第一条命令导出全部上皮面板，第二条只导出 AT2 和 Club。

```bash
python3 "$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py" --epithelial > epithelial_definitions.json
python3 "$SCRNA_COMPARE_DIR/scripts/select_mouse_lung_panels.py" AT2 Club > panel_definitions.json
```

选择器返回所选类型的有序并集和逐类型归属。模块的 `genes` 给出正向成员，`negative_context` 仅供解释，`expression_only` 项按各自的单基因表达展示。用来源 ID 在 `provenance.sources` 中查找原始证据和适用模型，身份代理分数的解释范围见各模块的 `interpretation`。在当前对象上另行核验实际成员并保存匹配表。

| Celltype | Gene | UCell | 身份代理程序 |
|---|---:|---:|---|
| AT2 | 29 | 21 | `AT2_surfactant` |
| AT1 | 21 | 19 | `AT1_mature` |
| Club | 22 | 19 | `Club_secretory` |
| Ciliated | 21 | 17 | `CIL_mature` |
| Basal | 23 | 18 | `Basal_core` |
| PNEC | 22 | 16 | `PNEC_NP` |

**共有基因**　Sftpc, Ager, Scgb1a1, Foxj1, Krt5, Ascl1

**共有 UCell**　IEG, Heat_shock, HALLMARK_E2F_TARGETS, HALLMARK_G2M_CHECKPOINT, HALLMARK_INTERFERON_ALPHA_RESPONSE, HALLMARK_INTERFERON_GAMMA_RESPONSE, HALLMARK_TNFA_SIGNALING_VIA_NFKB, HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY, HALLMARK_XENOBIOTIC_METABOLISM, HALLMARK_UNFOLDED_PROTEIN_RESPONSE, HALLMARK_HYPOXIA, HALLMARK_P53_PATHWAY

## AT2

- 主要基因　Sftpb, Abca3, Slc34a2, Etv5, Axin2, Tm4sf1, Lyz1, Il1r1, Orm1, Lrg1, Itga7, Lcn2, Il33, Cldn4, Krt8, Krt19, Sfn, Ndrg1, Plaur, Itgb6
- 附录基因　Car2, Hhip, Wif1
- 类型相关 UCell　AT2_surfactant, AEP_Wnt, primed_AT2, activated_AT2, DATP, PATS, ADI, BASC, AT2_human_WIF1
- 单基因表达项　Lyz1_AT2（Lyz1）

## AT1

- 主要基因　Hopx, Aqp5, Pdpn, Igfbp2, Gpm6a, Nnat, Vegfa, Col4a3, Col4a4, Lama3, Tead1, Cldn4, Krt8, Krt19, Sfn
- 类型相关 UCell　primed_AT2, DATP, PATS, ADI, AT1_mature, AT1_barrier, AT1_matrix
- 单基因表达项　AT1_immature（Nnat）

## Club

- 主要基因　Cyp2f2, Scgb3a1, Scgb3a2, Upk3a, H2-K1, AW112010, Cd74, Cd14, Itgb4, Sftpb, Muc5ac, Muc5b, Spdef, Agr2, Cyp1b1, Nqo1
- 类型相关 UCell　BASC, Club_secretory, Club_variant, Club_H2K1, Club_regional, Club_mucous, Club_smoke
- 单基因表达项　Club_human_RAS（Scgb3a2）

## Ciliated

- 主要基因　Dnah5, Rsph1, Tppp3, Dnai1, Dnah9
- 附录基因　Piwil4, Scgb3a2, Scgb3a1, Cyp2f2, Deup1, Cdc20b, Ccno, Foxn4, Fank1, Jazf1
- 类型相关 UCell　CIL_mature, CIL_MIWI2, CIL_deutero, CIL_axoneme, CIL_commit

## Basal

- 主要基因　Trp63, Krt15, Krt14, Notch1, Hes1
- 附录基因　Dlk2, Dll1, Lmo1, Snai2, Krt8, Krt4, Krt13, Ecm1, Krt17, Lamb3, Lamc2, Mmp7
- 类型相关 UCell　Basal_core, Basal_stem, Basal_hillock, Basal_repair, Basal_Notch, Basal_human_IPF
- 单基因表达项　Basal_luminal（Krt8）

## PNEC

- 主要基因　Calca, Chga, Chgb, Scg5, Resp18, Pcsk1, Scg2, Cartpt, Nmb, Adcyap1, Pomc, Agt, Notch2, Hes1, Piezo2
- 附录基因　Tubb3
- 类型相关 UCell　PNEC_NP, PNEC_granule, PNEC_peptides, PNEC_Notch
- 单基因表达项　PNEC_Tubb3（Tubb3）, PNEC_mech（Piezo2）

本预设的 PATS 成员为 Cldn4、Krt19、Sfn，ADI 成员为 Krt8、Plaur、Areg、Hbegf、Itgb6。投射分析使用相应基础类型的同一份面板。

十项 Hallmark 收录 Mouse MSigDB 2026.1.Mm MH 对应集合的成员。字典保留了发行版本和 GMT 文件校验值。来源为 Broad Institute、Massachusetts Institute of Technology 和 Regents of the University of California。引用见 Subramanian 等（2005）、Liberzon 等（2015）和 Castanza 等（2023）。[MH 来源](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collection_details.jsp) · [MSigDB 条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
