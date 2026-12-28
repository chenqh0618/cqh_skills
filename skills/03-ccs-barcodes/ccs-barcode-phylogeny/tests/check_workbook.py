"""Compare an extracted offline workbook with every included TSV row."""

import csv
import gzip
import json
import math
import sys
from pathlib import Path

import openpyxl


def verify(out):
    pages = json.loads((out / "validation.json").read_text())["workbook"]
    book = openpyxl.load_workbook(out / "phylogeny.xlsx", read_only=True)
    assert book.sheetnames == ["阅读指南", *pages]
    files = {p.name.split(".")[0]: p for p in (out / "tables").glob("*.tsv*")}
    for name in pages:
        if name not in files:
            continue
        file = files[name]
        with (gzip.open if file.suffix == ".gz" else open)(file, "rt", encoding="utf-8") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader)
            for part in [
                s for s in pages if s == name or (s.startswith(name + "_") and s[len(name) + 1 :].isdigit())
            ]:
                data = book[part].iter_rows(values_only=True)
                assert list(next(data)) == header
                for i in range(pages[part]):
                    for expected, value in zip(next(reader), next(data), strict=True):
                        if isinstance(value, (float, int)):
                            assert math.isclose(value, float(expected), abs_tol=1e-12), (
                                part,
                                i,
                                value,
                                expected,
                            )
                        else:
                            assert (value or "") == expected, (part, i, value, expected)
                assert next(data, None) is None
            assert next(reader, None) is None
    book.close()
    print(out.name, len(pages), "sheets", sum(pages.values()), "data rows checked")


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        verify(Path(folder))
