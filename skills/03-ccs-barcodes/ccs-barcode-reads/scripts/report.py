"""Self-contained Chinese report. Every chart is rendered locally from the exported tables."""
from html import escape
from pathlib import Path

from quality import qc_tables
from records import ratio, rows, sample_dir


CSS = """
*{box-sizing:border-box}body{margin:0;color:#183347;background:#f3f6f7;font:16px/1.6 system-ui,"Noto Sans CJK SC",sans-serif}
main{max-width:1180px;margin:auto;padding:24px}header,section,article{background:white;padding:22px 26px;margin:0 0 18px;border:1px solid #dbe5e6;border-radius:12px}
header{background:#123446;color:white}h1,h2,h3,p{margin:0 0 10px}h1{font-size:28px}h2{font-size:22px}h3{font-size:18px}
header p{color:#d2e8ed}small,.note{color:#486470;font-size:15px}.warn{color:#95451e;font-weight:600}
a{color:#006a71;text-underline-offset:3px;overflow-wrap:anywhere}nav{display:flex;flex-wrap:wrap;gap:8px 18px;margin:10px 0}
.scroll{max-width:100%;overflow:auto;margin:10px 0 16px}table{width:100%;font-size:15px;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:right;padding:7px 10px;border-bottom:1px solid #e2e9eb}th{background:#edf4f4}td:first-child,th:first-child{text-align:left}
tr:hover td{background:#f5faf9}.step{display:grid;grid-template-columns:7em 1fr 14em;gap:10px;align-items:center;margin-bottom:9px}
.step i{display:block;background:#087e81;height:16px;border-radius:2px}.step strong{text-align:right;font-variant-numeric:tabular-nums}
figure{margin:0;overflow:auto}svg{display:block;min-width:660px;width:100%}text{font-size:16px;fill:#355466}
@media(max-width:700px){main{padding:8px}header,section,article{padding:15px}.step{grid-template-columns:6em 1fr}.step i{grid-column:1/-1;grid-row:2}.step strong{font-size:14px}}
@media print{body{background:white}article{break-inside:avoid}main{padding:0}.scroll{overflow:visible}table{font-size:12px}th,td{padding:4px}}
"""
LABELS = {"primary": "原始主记录", "mapped": "成功比对", "retained": "比对质控通过",
          "assigned": "样本已分配", "matched": "细胞已匹配"}
STATUS = {"ok": "可评估", "no_matched_reads": "无匹配读段", "no_effective_sites": "无有效位点",
          "insufficient_umis": "可测 UMI 不足"}


def pct(value):
    return "NA" if value == "NA" else f"{float(value):.2%}"


def matrix(labels, contents):
    def line(tag, values):
        return "<tr>" + "".join(f"<{tag}>{v:,}</{tag}>" if isinstance(v, int) else
                                f"<{tag}>{escape(str(v))}</{tag}>" for v in values) + "</tr>"
    return ('<div class="scroll"><table><thead>' + line("th", labels) + "</thead><tbody>" +
            "".join(line("td", row) for row in contents) + "</tbody></table></div>")


def links(prefix, pairs):
    return "<nav>" + "".join(f'<a href="{prefix}{name}">{label}</a>' for name, label in pairs) + "</nav>"


def coverage(sites, limit):
    if sites[0]["coverage"] == "NA":
        return '<p class="warn">没有可用于估计的 reads。覆盖率为 NA。</p>'
    n = len(sites)
    def x(i):
        return 65 + (930 * i / n)
    def y(f):
        return 147 - f * 128
    svg = ['<figure><svg viewBox="0 0 1030 191" role="img" aria-label="逐位点覆盖率与有效区间">']
    for f in (0, .5, 1):
        svg.append(f'<path d="M65 {y(f)}H995" stroke="#d2e3e5"/><text x="54" y="{y(f)+5}" text-anchor="end">{f:.0%}</text>')
    step = max(1, (n+5)//6)
    for i in [1, *(k for k in range(step, n, step) if k > 1 and n-k >= step/2), *([n] if n > 1 else [])]:
        svg.append(f'<text x="{x(i-.5):.1f}" y="183" text-anchor="middle">{i}</text>')
    points = " ".join(f'{x(i+.5):.2f},{y(float(s["coverage"])):.1f}' for i, s in enumerate(sites))
    svg.append(f'<polyline points="{points}" fill="none" stroke="#185679" stroke-width="2"/>')
    svg.append(f'<path d="M65 {y(limit)}H995" stroke="#b35c23" stroke-dasharray="6,5" stroke-width="1.7"/>')
    start = None
    for i, s in enumerate([*sites, {"effective": "0"}]):
        if s["effective"] == "1" and start is None:
            start = i
        elif s["effective"] == "0" and start is not None:
            svg.append(f'<path d="M{x(start):.2f} 156H{x(i):.2f}" stroke="#168176" stroke-width="7"/>')
            start = None
        if s.get("reason") == "replaced":
            svg.append(f'<circle cx="{x(i+.5):.1f}" cy="{y(float(s["coverage"])):.1f}" r="4" fill="#b34031">'
                       f'<title>{i+1} {s["raw_ref"]} → {s["sample_ref"]}</title></circle>')
    return "".join(svg) + "</svg></figure>"


def sample_panel(cfg, s):
    name, target = s["sample"], s["target"]
    folder = sample_dir(cfg, name)
    sites = list(rows(folder / "site_statistics.tsv.gz"))
    changed = [r for r in sites if r["reason"] == "replaced"]
    warning = "warn" if s["reference_status"] != "ok" else "note"
    contents = [
        f'<article id="sample-{name}"><h2>{name} · {target}</h2>',
        f'<p class="{warning}">{STATUS[s["reference_status"]]}　有效区 {s["effective_bases"]:,} / '
        f'{s["design_bases"]:,} bp，共 {s["effective_regions"]} 段。谱系位点含 C {s["lineage_C"]} 个、G {s["lineage_G"]} 个。</p>',
        f'<p>匹配 {s["matched_reads"]:,} 条 reads，最大 UMI 占 {pct(s["largest_share"])}。'
        f'排除 {s["excluded_umis"]:,} / {s["umis"]:,} 个 UMI（上限 {s["trim_budget"]:,}），'
        f'估计参考使用 {s["remaining_reads"]:,} 条 reads，来自 {s["remaining_umis"]:,} 个 UMI。</p>',
        coverage(sites, cfg["reference_estimation"]["min_coverage"]),
        '<p class="note">横轴为原参考位置。蓝线为可测 reads 比例，虚线为覆盖门槛，绿色为有效区，红点为替换位置。</p>',
        f'<p>有 {s["low_support_candidates"]} 个高频 ALT 因 UMI 或细胞支持不足而保留原碱基。'
        f'有效区有 {s["discordant_sites"]} 个位置的高频 ALT 判断与 UMI 等权复核不一致，其中 {s["discordant_replacements"]} 个写入参考。</p>']
    if changed:
        contents.append(matrix(["位置", "替换", "可测 reads", "ALT 频率", "可测 UMI", "ALT 细胞", "UMI 等权频率"],
                               ((int(r["pos"]), r["raw_ref"] + " → " + r["sample_ref"], int(r["depth"]),
                                 pct(r["reads_fraction_" + r["sample_ref"]]), int(r["callable_umis"]),
                                 int(r["cell_support_" + r["sample_ref"]]), pct(r["umi_fraction_" + r["sample_ref"]]))
                                for r in changed)))
    contents.append(links(f"samples/{name}/{target}/", [
        ("matched.bam", "BAM"), ("matched.bam.bai", "BAI"), ("read_metadata.tsv.gz", "逐 read 表"),
        ("umi_stats.tsv.gz", "UMI"), ("cell_stats.tsv.gz", "细胞"), ("identity_qc.tsv", "身份质量"),
        ("raw_reference.fasta", "原参考"), ("sample_reference.fasta", "样本参考"),
        ("site_statistics.tsv.gz", "逐位点统计"), ("background_mutations.tsv", "背景替换"),
        ("effective_regions.bed", "有效区"), ("lineage_sites.tsv", "谱系位点")]))
    return "".join(contents) + '<a href="#overview">返回汇总</a></article>'


def report(cfg):
    raw, flow, samples, losses = qc_tables(cfg)
    path = Path(cfg["output_dir"]) / "report.html"
    settings = cfg["reference_estimation"]
    title = cfg["library"] + " · " + cfg["reference"]["target"]
    total = flow[-1]
    sections = [
        '<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
        f'<title>{title} | CCS 读段质控</title><style>{CSS}</style><body><main>',
        f'<header id="overview"><h1>{title} · CCS 读段质控</h1><p>{len(samples)} 个样本，'
        f'共 {total["reads"]:,} 条 reads 匹配白名单细胞，占原始输入的 {pct(total["raw_fraction"])}。</p></header>',
        '<section><h2>测序与回收</h2>']
    for r in flow:
        sections.append(f'<div class="step"><span>{LABELS[r["stage"]]}</span><i style="width:{r["raw_fraction"]*100:.4f}%"></i>'
                        f'<strong>{r["reads"]:,}　{pct(r["raw_fraction"])}</strong></div>')
    sections += ['<p class="note">各阶段百分比均以原始主记录数为分母。每条未通过的 read 只计入首个失败步骤。</p>',
                 matrix(["输入", "reads", "bases", "读长中位", "passes 中位", "rq Q20", "rq Q30", "碱基 Q20", "碱基 Q30"],
                        ((r["input_id"], r["reads"], r["bases"], r["length_p50"], r["passes_p50"],
                          *(pct(r[k + "_fraction"]) for k in ("reads_q20", "reads_q30", "bases_q20", "bases_q30"))) for r in raw)),
                 '<p class="note">读段质量以有有效 rq 的 reads 为分母，碱基质量以有有效 QUAL 的碱基为分母。缺测量见原始质控表。</p>']
    if losses:
        sections.append('<details><summary>查看各阶段损失</summary>' +
                        matrix(["阶段", "原因", "reads"], ((r["stage"], r["reason"], r["reads"]) for r in losses)) + '</details>')
    sections += ['</section><section><h2>样本和细胞回收</h2>',
                 matrix(["样本", "已分样", "匹配 reads", "匹配率", "精确", "补救", "UMI", "匹配细胞", "白名单", "回收率"],
                        ((s["sample"], s["assigned"], s["matched_reads"], pct(s["read_recovery"]), s["exact_reads"],
                          s["rescued_reads"], s["umis"], s["matched_cells"], s["whitelist"], pct(s["cell_recovery"])) for s in samples)),
                 '<p class="note">匹配率以本样本已分配的 reads 为分母，细胞回收率以本样本全部白名单细胞为分母。下表的标签来源统计覆盖已分样 reads，质量统计限已匹配 reads。</p>',
                 matrix(["样本", "完整标签", "后缀 ≥7", "后缀 4–6", "预拆样", "标签 Q20", "细胞码 Q20", "UMI Q20", "尾接头前缀精确"],
                        ((s["sample"], s["assigned_exact"], s["assigned_suffix_7_plus"], s["assigned_suffix_4_6"], s["assigned_provided"],
                          *(pct(ratio(s[k+"_q20"], s[k+"_assessed"])) for k in ("tag", "cell", "umi")),
                          pct(ratio(s["tail_prefix_exact_reads"], s["matched_reads"]))) for s in samples)),
                 '<p class="note">Q20 指窗口内最低质量达标，占该窗口可评估 reads 的比例。多种等效补救窗口取最低值。</p>',
                 matrix(["样本", "每细胞 reads P50 / P90", "每细胞 UMI P50 / P90", "UMI 深度 P50 / P90", "最大 UMI 占比"],
                        ((s["sample"], *(f'{s[k+"_p50"]} / {s[k+"_p90"]}' for k in ("reads_per_cell", "umis_per_cell", "reads_per_umi")),
                          pct(s["largest_share"])) for s in samples)),
                 '<p class="note">每细胞分布包含零匹配白名单细胞。最大 UMI 占比以本样本全部匹配 reads 为分母。</p></section>',
                 '<section><h2>样本参考与谱系位点</h2>',
                 f'<p>按深度最多排除 {settings["trim_top_fraction"]:.2%} 的 UMI，边界并列整组保留。候选区内 Q≥{cfg["filters"]["min_base_quality"]} 的实测碱基覆盖率 ≥{settings["min_coverage"]:.2%} 才纳入有效区。'
                 f'单一 ALT 频率严格超过 {settings["alt_frequency"]:.2%}、可测 UMI ≥{settings["min_callable_umis"]} 且 ALT 涉及 ≥{settings["min_alt_cells"]} 个细胞时写入样本参考。</p>',
                 '<p class="note">全部匹配 reads 仍在原参考坐标的 BAM 内。样本参考可能包含广泛共享的编辑，不能直接推定祖先 DNA。谱系位点仅表示有效区中样本参考为 C 或 G 的位置。</p>',
                 links("#sample-", [(s["sample"], s["sample"]) for s in samples]), '</section>']
    sections.extend(sample_panel(cfg, s) for s in samples)
    sections += ['<section><h2>数据与审计</h2>', links("qc/", [(f, f) for f in (
        "flow.tsv", "losses.tsv", "raw_qc.tsv", "raw_distributions.tsv", "assignment.tsv", "cell_matching.tsv",
        "recovery.tsv", "distributions.tsv.gz")]),
        links("", [("audit/alignment.tsv.gz", "比对审计"), ("audit/assignment.tsv.gz", "分样与细胞匹配审计"),
                   ("config.resolved.json", "运行配置"), ("run_manifest.json", "运行清单")]),
        '</section></main></body></html>']
    path.write_text("\n".join(sections))
    return [path]
