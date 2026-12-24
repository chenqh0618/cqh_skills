"""Keep model, selection, and post-selection markers distinct on one frozen RNA layer."""

from pathlib import Path

import numpy as np
import pandas as pd

from inputs import marker_set, require


def prepare_markers(a, cells, ev, panel_genes, hvgs, ref, out, notes):
    reference = ev.get("reference_genes")
    if ref:
        with np.load(Path(ref["reference"]) / "identity.npz", allow_pickle=False) as model:
            reference = sorted({str(v) for key in ("genes", "ec_genes") if key in model for v in model[key]})
    reference_known = reference is not None or ev.get("reference_kind") == "independent"
    reference = set(reference or [])
    confirmation = marker_set(ev.get("confirmation", {}))
    evidence = []
    for purpose in ("markers", "confirmation"):
        mapping = ev.get(purpose, {})
        automatic = ref and purpose == "markers" and not mapping
        if automatic:
            covered = pd.read_csv(out / "mapping/marker_coverage.tsv", sep="\t", keep_default_na=False)
            mapping = {
                row.label: row.detected_features.split(",")
                for row in covered.itertuples()
                if row.detected_features
            }
        output = {}
        diagnostic = set()
        for label, genes in mapping.items():
            positions = a.var_names.get_indexer(genes)
            require((positions >= 0).all(), f"missing evaluation marker for {label}")
            if not automatic:
                column = purpose + ":" + label
                require(column not in cells, f"reserved column collision: {column}")
                cells[column] = np.asarray(a.X[:, positions].mean(axis=1)).ravel()
                output[label] = column
            for gene in genes:
                model = [key for key, features in hvgs.items() if gene in features]
                if not automatic:
                    require(not model, f"reserved marker entered model features: {gene}")
                reasons = []
                if gene in panel_genes:
                    reasons.append("panel")
                if model:
                    reasons.append("HVG")
                if gene in reference:
                    reasons.append("label_model")
                if not reference_known:
                    reasons.append("unverified_label_features")
                if ev.get("reference_kind") == "internal":
                    reasons.append("internal_reference")
                if purpose == "markers" and gene in confirmation:
                    reasons.append("confirmation")
                if reasons:
                    diagnostic.add(label)
                evidence.append(
                    dict(
                        purpose=purpose,
                        label=label,
                        gene=gene,
                        panel_overlap=gene in panel_genes,
                        hvg_overlap=",".join(model),
                        reference_overlap=gene in reference if reference_known else "unknown",
                        pre_reserved=not automatic,
                        issues="|".join(reasons),
                    )
                )
        ev[purpose] = output
        ev["diagnostic_" + purpose] = sorted(diagnostic)
        for item in evidence:
            if item["purpose"] == purpose:
                item["role"] = (
                    "diagnostic"
                    if item["label"] in diagnostic
                    else ("selection" if purpose == "markers" else "post_selection")
                )
    if evidence:
        pd.DataFrame(evidence).to_csv(out / "marker_overlap.tsv", sep="\t", index=False)
        notes.append(
            "marker_overlap.tsv 标明预留情况和证据用途。重叠或来源不明的面板只作诊断。"
            "复核基因不参与排名。留出单位只在评价时排除，所有细胞均参与拟合。"
        )
