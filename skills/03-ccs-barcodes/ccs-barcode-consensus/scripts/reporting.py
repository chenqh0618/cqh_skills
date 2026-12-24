"""Bundle the charts and their small aggregate tables in a single offline page."""
import json

from inputs import ROOT
from qc import BIN_LABELS, TWELVE, SIX, SBS
from storage import check, rows


def site_data(folder):
    """Pack three series per cohort and layer. No per-cell records enter this chart."""
    ref = "".join((folder.parent / "sample_reference.fasta").read_text().splitlines()[1:])
    result = {"ref": ref, "scopes": {}}
    for r in rows(folder / "hotspots.tsv.gz"):
        layers = result["scopes"].setdefault(r["scope"], {})
        series = layers.setdefault(r["level"], [])
        check(len(series) == (int(r["pos"])-1)*3, "Hotspot positions out of order", folder)
        series.extend([int(r["covered"]), int(r["nonref"]), int(r["directional"])])
        if len(series) == 3*len(ref):
            # Zeros across the whole layer are common in sparse or empty libraries.
            if not any(series):
                layers[r["level"]] = []
    return result


def report(out, data, cfg):
    assets = ROOT / "assets"
    labels = [*TWELVE, *SIX, *SBS, "unclassified"]
    context = dict(data, run_label=cfg["run_label"], grades=["A", "B", "C", "D", "Fail"], bins=BIN_LABELS,
                   grade_filter=cfg["match_grade"], params=cfg["thresholds"], previous=cfg["previous"], labels=labels)
    shared = sorted(p.name for p in (out / "qc").glob("*.tsv*"))
    context["qc"] = shared
    context["annotations"] = list(rows(out / "qc/annotations.tsv")) if "annotations.tsv" in shared else []
    for s in context["records"]:
        d = out / "samples" / s["sample"] / s["target"] / s["method"]
        s["sites"] = site_data(d)
        linked = [p for p in d.iterdir() if p.is_file()]
        linked.extend(p for p in d.parent.iterdir() if p.is_file())
        linked.append(d.parent.parent / f"cell_recovery.{s['method']}.tsv.gz")
        s["downloads"] = sorted(p.relative_to(out).as_posix() for p in linked)
        required = ["cell_consensus.fasta.gz", "cell_lineage.tsv.gz", "cell_variants.tsv.gz", "cell_stats.tsv.gz"]
        if s["method"] == "previous":
            required += ["cell_consensus.molecule.fasta.gz", "cell_consensus.aligned.tsv.gz",
                         "umi_variant_votes.tsv.gz", "cell_variant_votes.tsv.gz"]
        check(all(p.is_file() for p in linked) and all((d / filename).is_file() for filename in required),
              "Missing local report link:", d)
    payload = json.dumps(context, ensure_ascii=False, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    html = (assets / "report.html").read_text()
    html = html.replace("/*STYLE*/", (assets / "report.css").read_text())
    html = html.replace("/*SCRIPT*/", (assets / "report.js").read_text()).replace("/*DATA*/", payload)
    (out / "report.html").write_text(html)
