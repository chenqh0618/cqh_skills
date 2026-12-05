#!/usr/bin/env python3
"""Look up modules, genes and cell contexts in the bundled lung metabolism reference."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


VERSION = "1.0"
DATA = Path(__file__).resolve().parents[1] / "references" / f"v{VERSION}"
SUMMARY = (
    "module_id", "pathway_class", "pathway_subclass", "independent_process",
    "scoring_role", "gene_set_human", "gene_set_mouse", "applicable_cellclass",
    "applicable_celltype", "evidence_tier", "source_ids",
)
MEMBER = (
    "role", "human_symbol", "hgnc_id", "mouse_symbols", "mouse_mapping_status",
    "gene_specific_evidence_ids", "gene_specific_evidence_type",
    "gene_specific_experimental_context",
)
CELL_GROUPS = {
    "type_context": "type_context_modules",
    "class_context": "class_context_modules",
    "general": "universal_and_general_regulatory_modules",
}


def table(name):
    with (DATA / f"{name}.tsv").open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def select(row, columns):
    return {key: row[key] for key in columns}


def tokens(value, delimiter=";"):
    return value.split(delimiter) if value else []


def describe(module):
    module_id = module["module_id"]
    members = [select(row, MEMBER) for row in table("gene_membership_and_symbol_audit")
               if row["module_id"] == module_id]
    sources = {row["source_id"]: row for row in table("literature_and_database_sources")}
    source_ids = tokens(module["source_ids"])
    corrections = [correction for key in source_ids
                   for correction in tokens(sources[key]["correction_record_ids"])]
    source_columns = (
        "source_id", "source_type", "title", "url", "pmid", "doi",
        "verified_scope", "correction_record_ids",
    )
    return {
        **module,
        "members": members,
        "sources": [select(sources[key], source_columns)
                    for key in dict.fromkeys(source_ids + corrections)],
        "relationships": [row for row in table("module_relationships")
                          if module_id in (row["module_id"], row["related_module_id"])],
    }


def find_modules(query, modules):
    exact = modules.get(query.upper())
    if exact is not None:
        return {"modules": [describe(exact)]}
    fields = ("pathway_class", "pathway_subclass", "independent_process", "biochemical_definition")
    return {
        "modules": [select(row, SUMMARY) for row in modules.values()
                    if any(query in row[field].casefold() for field in fields)]
    }


def human_candidates(query, members):
    genes = {row["human_symbol"]: row for row in members}
    columns = ("human_symbol", "hgnc_id", "human_ensembl", "human_entrez")
    candidates = []
    for gene in genes.values():
        matches = [key for key in columns if gene[key].casefold() == query]
        for key in ("previous_symbols", "alias_symbols"):
            if any(symbol.casefold() == query for symbol in tokens(gene[key], "|")):
                matches.append(key)
        if matches:
            item = select(gene, (*columns, "mouse_symbols", "mouse_mapping_status"))
            candidates.append({**item, "matched_fields": matches})
    return candidates


def mouse_candidates(query):
    identifiers = ("mouse_symbol", "mouse_ensembl", "mgi_id")
    columns = (*identifiers, "human_symbol", "hgnc_id", "relationship", "manual_source")
    return [
        select(row, columns) for row in table("human_mouse_orthology_audit")
        if row["selected"] == "1" and any(row[key].casefold() == query for key in identifiers)
    ]


def find_gene(query, species, modules):
    members = table("gene_membership_and_symbol_audit")
    if species == "human":
        candidates = human_candidates(query, members)
    else:
        candidates = mouse_candidates(query)
    canonical = {row[f"{species}_symbol"] for row in candidates}
    result = {"species": species, "candidates": candidates, "modules": []}
    if not canonical:
        return {**result, "resolution": "no_match"}
    if len(canonical) > 1:
        return {**result, "resolution": "ambiguous"}

    symbol, = canonical
    by_module = defaultdict(list)
    for row in members:
        symbols = [row["human_symbol"]] if species == "human" else tokens(row["mouse_symbols"])
        if symbol in symbols and row["module_id"] in modules:
            by_module[row["module_id"]].append(select(row, MEMBER))
    for module_id, matched in by_module.items():
        result["modules"].append({**select(modules[module_id], SUMMARY), "matched_members": matched})
    return {**result, "resolution": "resolved"}


def cell_context(name):
    cells = table("celltype_applicability")
    for cell in cells:
        if cell["celltype"].casefold() == name.casefold():
            groups = {module_id: group for group, column in CELL_GROUPS.items()
                      for module_id in tokens(cell[column])}
            return cell, groups
    names = ", ".join(cell["celltype"] for cell in cells)
    raise ValueError(f"细胞名称未收录：{name}。可用名称：{names}")


def run(args):
    modules = {row["module_id"]: row for row in table("lung_metabolic_modules")}
    context = {}
    if args.celltype is not None:
        cell, context = cell_context(args.celltype.strip())
        modules = {key: modules[key] for key in context}

    if args.command == "cell":
        result = {"modules": [select(row, SUMMARY) for key, row in modules.items()
                              if args.include_general or context[key] != "general"]}
        result["include_general"] = args.include_general
    else:
        query = args.query.strip().casefold()
        if not query:
            raise ValueError("请输入非空的查询词。")
        if args.command == "gene":
            result = find_gene(query, args.species, modules)
        else:
            result = find_modules(query, modules)
        result["query"] = args.query

    if args.celltype is not None:
        result["cell"] = select(cell, ("cellclass", "celltype", "parent_candidate_terms",
                                       "n_type_context", "n_class_context", "n_universal"))
        for row in result["modules"]:
            row["cell_context"] = context[row["module_id"]]
    return {"data_version": VERSION, **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    module = commands.add_parser("module", help="按模块编号或通路／过程关键词查找")
    module.add_argument("query", help="精确模块 ID 或分类、过程名、生化定义中的文字")
    gene = commands.add_parser("gene", help="按指定物种的基因符号或稳定 ID 反查")
    gene.add_argument("query")
    gene.add_argument("--species", choices=("human", "mouse"), required=True)
    for subparser in (module, gene):
        subparser.add_argument("--celltype", help="用细胞索引中的完整名称筛选，含通用候选")
    cell = commands.add_parser("cell", help="按细胞名称列出类型及大类情境模块")
    cell.add_argument("celltype", help="如 AT2、Alveolar_macrophage、T_cell")
    cell.add_argument("--include-general", action="store_true", help="同时列出通用候选")
    args = parser.parse_args()
    try:
        result = run(args)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
