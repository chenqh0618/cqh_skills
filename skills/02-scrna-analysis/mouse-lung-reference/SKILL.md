---
name: mouse-lung-reference
description: "在小鼠肺、远端肺或气道单细胞分析中查询可追溯的细胞类型、研究特异亚型、状态与 marker，导出表达参考或映射固定 RNA。用户点名 mouse-lung-reference、要求调用统一分层参考或为小鼠肺整合策略提供外部参照时使用。"
---

# 小鼠肺单细胞参考库

可直接离线使用的 v1.0 含 14 个来源、11 类模型和 607 个条目。技能内置精简参考和离线目录，也可按主机绑定本地或挂载的完整参考。**查询、导出和映射均不需要下载原始大矩阵。**

公开使用或转交数据时，请先查阅[逐项来源、署名与再使用说明](references/NOTICE.md)。保留原始研究编号、条目出处与加工说明。离线目录的「来源与引用」也提供这份说明。

将 `MLR` 设为当前 `SKILL.md` 所在目录的绝对路径。下文的命令从调用方工作目录运行。Python 3.11 以上可做目录查询。矩阵读取需要 NumPy，细胞映射还需要 pandas、SciPy、AnnData、h5py 和 threadpoolctl。使用项目已有环境。

## 选择入口

- **浏览和检索**　直接打开 [离线参考目录](assets/reference_explorer.html)。选择处理模型、研究、父类型及证据来源。固定条目后切换另一研究，可对照两边的组别、时间、来源分组、marker 和代表表达。内置页只对应随附版本。
- **为其他技能提供数据**　调用下列命令，或使用 [Python、R 和文件接口](references/interface.md)。同时保存 `manifest.json` 的版本与 SHA-256、选中的条目 ID、查询范围和缺失基因。
- **细胞身份与状态**　上游确认物种、组织、来源样本和 RNA 层。按下方流程映射一次，在整个策略网格复用。已整合的低维坐标、批次校正表达、SCT 残差或 HVG 子集均不适合作为这里的 RNA 输入。
- **追溯与重建**　查阅 [来源与适用范围](references/evidence.md)、[构建和验证](references/rebuild.md) 以及 [研究索引](references/v1.0/studies.tsv)。逐细胞表达和来源分组矩阵见完整参考的 `matrices.tsv`。

```bash
python3 "$MLR/scripts/validate_reference.py" --version 1.0
python3 "$MLR/scripts/lookup.py" celltype AT2 --model Bleomycin --support
python3 "$MLR/scripts/lookup.py" search Krt8 --limit 12
python3 "$MLR/scripts/lookup.py" study GSE168299 --arm RA --time 10mo
python3 "$MLR/scripts/export_reference.py" celltype gCap --format centroids --out gCap.tsv.gz
python3 "$MLR/scripts/export_reference.py" all --grade paper --format gmt --out published.gmt
```

## 映射固定 RNA

输入为细胞 × 小鼠基因符号的 H5AD，细胞 ID 唯一。默认读取 X 中的原始计数。X 已是每细胞 10,000 归一化并 `log1p` 时，两条命令都加 `--layer log1p`。自定义计数层见接口说明。

```bash
python3 "$MLR/scripts/map_reference.py" query.h5ad --out mapped --version 1.0
python3 "$MLR/scripts/score_states.py" query.h5ad --out mapped --version 1.0 \
  --assignments mapped/assignments.tsv.gz
```

若查询限定为一个谱系，在第二条命令加 `--scope Epithelial`、`Endothelial`、`Stromal` 或 `Immune`。不指定时计算全部来源。单谱系任务按其原定范围筛选主评价标签，并把跨谱系调用保留作核查。

1. L1 包含上皮、内皮、间质和免疫。L2 取 `reference_label` 作为跨研究身份。保留 `unknown` 及拒识原因。`l2` 还包含通过单研究校准的暂定类型。查询分组与策略不得参与身份拟合或设阈值。
2. L3 按 `model → study → dataset → grade → id` 保存原名及签名。只在同一 `comparison` 内比较互斥亚型。多个连续程序可同时有分数。别名只用于检索，跨研究不合并同名原始分数。
3. 单独报告作者分群、文献签名、图谱和重建候选。基于样本或供体比较处理组。混样、分选管和文库不能直接视作独立动物。RNA 相似性不能证明谱系、命运或因果。

## 在每台服务器配置完整参考

没有外部目录时可直接使用内置精简包。需要逐细胞矩阵或原始来源时，先在本机准备或挂载完整版本目录。以下命令只保存路径和校验信息，首次配置建议加 `--full` 核对所有文件。

```bash
MLR="$HOME/.agents/skills/mouse-lung-reference"
python3 "$MLR/scripts/configure_reference.py" set /path/to/ref/mouse_lung_reference/v1.0 --full
python3 "$MLR/scripts/configure_reference.py" show
python3 "$MLR/scripts/configure_reference.py" check --full
```

Python、R 和 `scrna-strategy-compare` 依次优先使用显式路径、`MOUSE_LUNG_REFERENCE_DIR`、当前用户在本机的配置、内置 `references/v1.0`。已配置目录失效或版本校验失败时停止。可用 `--reference` 临时覆盖，或用 `python3 "$MLR/scripts/configure_reference.py" unset` 解除当前主机绑定，数据仍留在原处。

查看[配置位置、版本约束与矩阵读取示例](references/interface.md)。将完整版本目录作为只读输入，重建时另设缓存和输出目录。为指定版本生成独立页面可运行以下命令。

```bash
python3 "$MLR/scripts/build_explorer.py" --reference /path/to/v1.0 --out reference.html
```
