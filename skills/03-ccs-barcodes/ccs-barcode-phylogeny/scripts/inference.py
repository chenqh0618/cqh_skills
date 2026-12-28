"""Bounded, auditable IQ-TREE 3 searches. An interrupted checkpoint is never a result."""

import json
import math
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

from common import METHODS, MODEL, ROUNDS, check, dump, group_js, load, now, sha
from tree_data import attach_lengths, exact_support, orient, read_tree

ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE"}
WARNING = "WARNING: bootstrap analysis did not converge"
_output_lock = Lock()


def announce(*args):
    with _output_lock:
        print(*args, flush=True)


def choose(search):
    attempts = []
    for gamma, b in ROUNDS:
        result = search(gamma, b)
        attempts.append(result)
        if result["convergence"] in ("converged", "no_internal_branch"):
            return result, attempts
        check(result["convergence"] == "not_converged", "Unknown convergence status")
    return attempts[1], attempts


def field(pattern, text):
    m = re.search(pattern, text, re.M)
    check(m, "Cannot extract IQ-TREE field", pattern)
    return m[1]


def parse_report(prefix, g, gamma):
    doc = load(prefix.with_suffix(".iqtree"))
    log = load(prefix.with_suffix(".log"))
    check(
        "Analysis results written to:" in log
        and f"Input data: {g['tips_incl_REF']} sequences with {g['length']} nucleotide sites" in doc,
        prefix,
        "Wrong input or incomplete IQ-TREE report",
    )
    rates = [
        float(field(r"^\s*" + k + r":\s*(\S+)", doc)) for k in ("A-C", "A-G", "A-T", "C-G", "C-T", "G-T")
    ]
    check(
        field(r"^Model of substitution: (\S+)", doc) == f"GTR+FO+I+G{gamma}"
        and rates == [0, 1, 0, 0, 1, 0],
        prefix,
        "Substitution model mismatch",
    )
    params = re.search(r"\+FO\{([^}]+)\}\+I\{([^}]+)\}\+G" + str(gamma) + r"\{([^}]+)\}", doc)
    check(params, prefix, "Missing fitted parameters")
    freq = [float(x) for x in params[1].split(",")]
    pinv, alpha = map(float, params.groups()[1:])
    ll = float(field(r"^Log-likelihood of the tree: (\S+)", doc))
    check(
        len(freq) == 4
        and min(freq) >= 0
        and abs(sum(freq) - 1) < 1e-5
        and 0 <= pinv <= 1
        and 0 < alpha < math.inf
        and math.isfinite(ll),
        prefix,
        "Invalid fitted parameters",
    )
    return dict(
        gamma=gamma,
        model=MODEL + str(gamma),
        logL=ll,
        pinv=pinv,
        alpha=alpha,
        **dict(zip(("pi_A", "pi_C", "pi_G", "pi_T"), freq, strict=True)),
        boundary_warning=int("Some parameters hit the boundaries" in log + doc),
        iterations=int(field(r"^Total number of iterations: (\d+)", log)),
        seconds=float(field(r"^Total wall-clock time used: (\S+)", log)),
    )


def parse_search(prefix, g, gamma, b, tips):
    result = parse_report(prefix, g, gamma)
    log = load(prefix.with_suffix(".log"))
    doc = load(prefix.with_suffix(".iqtree"))
    check(
        f"ultrafast bootstrap ({b} replicates)" in doc
        and "SH-like aLRT with 1000 replicates" in log
        and "outgroup taxon 'REF'" in doc,
        prefix,
        "Wrong root or support tests",
    )
    n = g["tips_incl_REF"]
    collapsed = int(field(r"Collapsing near-zero internal branches\.\.\.\s*(\d+) collapsed", log))
    root = orient(read_tree(load(prefix.with_suffix(".treefile"))), tips, "polytomy")
    check(sum(v.uf is not None for v in root.walk()) == n - 3 - collapsed, prefix, "Collapsed count")
    with prefix.with_suffix(".ufboot").open() as f:
        check(sum(line.rstrip().endswith(";") for line in f) == b, prefix, "Wrong bootstrap count")
    corr = re.findall(r"Bootstrap correlation coefficient of split occurrence frequencies: (\S+)", log)
    check(corr and math.isfinite(float(corr[-1])), prefix, "Missing correlation")
    status = "no_internal_branch" if n == 3 else "not_converged" if WARNING in log else "converged"
    return dict(
        result,
        ufboot=b,
        nmax=b,
        convergence=status,
        last_corr=corr[-1],
        collapsed=collapsed,
        convergence_warning=int(WARNING in log),
    )


class Runner:
    def __init__(self, out, g, cfg, signature):
        self.out = out
        self.group = g
        self.cfg = cfg
        self.signature = signature
        self.base = out / "trees" / g["id"]
        self.base.mkdir(parents=True, exist_ok=True)
        self.infile = out / g["hap"]
        check(sha(self.infile) == g["ml_input_sha256"], self.infile, "Alignment changed")
        data = group_js(out / "data" / (g["id"] + ".js"))
        self.tips = {k: len(t["members"]) for k, t in data["tips"].items()}
        check(
            len(self.tips) == g["haplotypes"] and sum(self.tips.values()) == g["cells"], g["id"], "Members"
        )
        self.reused = 0

    def stage(self, name, args, extensions, validate, dependencies=()):
        """Publish a stage atomically after checking outputs; only complete receipts are resumed."""
        folder = self.base / name
        prefix = folder / "run"
        receipt = folder / "receipt.json"
        command = [
            self.cfg["iqtree"],
            *args,
            "-o",
            "REF",
            "--seed",
            str(self.cfg["seed"]),
            "-T",
            "1",
            "--prefix",
        ]
        sig = dict(
            run=self.signature,
            alignment=self.group["ml_input_sha256"],
            command=command,
            dependencies={str(p.relative_to(self.out)): sha(p) for p in dependencies},
        )
        if receipt.is_file():
            try:
                saved = json.loads(load(receipt))
                if (
                    saved["signature"] == sig
                    and saved["result"]["prefix"] == str(prefix.relative_to(self.out))
                    and all(sha(prefix.with_suffix(x)) == saved["files"][x] for x in extensions)
                ):
                    # Derive the choice from checked logs even if a cached status was edited.
                    verified = validate(prefix)
                    check(
                        all(saved["result"][k] == v for k, v in verified.items()),
                        receipt,
                        "Stage result differs from logs",
                    )
                    self.reused += 1
                    return saved["result"]
            except (OSError, KeyError, ValueError, TypeError):
                pass
        scratch = self.out / ".work"
        scratch.mkdir(exist_ok=True)
        if folder.exists():
            announce("Isolating invalid stage", folder)
            folder.rename(Path(tempfile.mkdtemp(dir=scratch, prefix="invalid-")) / name)
        for safe in (False, True):
            work = Path(tempfile.mkdtemp(dir=scratch, prefix=self.group["id"] + "-" + name + "-"))
            tmp = work / "run"
            cmd = [*command, str(tmp.relative_to(self.out))]
            if safe:
                cmd.append("--safe")
            start = now()
            announce(start, self.group["id"], name, "--safe" if safe else "")
            with (work / "stdout.txt").open("w") as f:
                proc = subprocess.run(
                    cmd, cwd=self.out, env=os.environ | ENV, stdout=f, stderr=subprocess.STDOUT, check=False
                )
            if proc.returncode:
                msg = load(work / "stdout.txt")
                if not safe and re.search("underflow|safe likelihood", msg, re.I):
                    continue
                raise RuntimeError(f"IQ-TREE exit {proc.returncode} at {work}\n{msg[-900:]}")
            log = load(tmp.with_suffix(".log"))
            check("Date and Time:" in log and "ERROR:" not in log, work, "Incomplete IQ-TREE run")
            result = dict(
                validate(tmp),
                prefix=str(prefix.relative_to(self.out)),
                safe=int(safe),
                start=start,
                finish=now(),
            )
            files = {ext: sha(tmp.with_suffix(ext)) for ext in extensions}
            dump(
                work / "receipt.json",
                dict(signature=sig, command=cmd, environment=ENV, result=result, files=files),
            )
            # Discard only generated scratch products. Keep a failed attempt for diagnosis.
            for p in work.iterdir():
                if (
                    p.is_file()
                    and p.name != "receipt.json"
                    and p.name not in {"run" + ext for ext in extensions}
                ):
                    p.unlink()
            work.rename(folder)
            return result

    def model_args(self, gamma):
        return ["-s", self.group["hap"], "-st", "DNA", "-m", MODEL + str(gamma)]

    def search(self, gamma, b):
        args = self.model_args(gamma)
        deps = []
        if self.group["tips_incl_REF"] >= 300:

            def check_start(prefix):
                root = read_tree(load(prefix.with_suffix(".treefile")))
                ids = [v.name for v in root.walk() if not v.children]
                check(
                    len(ids) == len(self.tips) + 1
                    and set(ids) == self.tips.keys() | {"REF"}
                    and len(root.children) == 3
                    and all(len(v.children) == 2 for v in root.walk() if v is not root and v.children),
                    prefix,
                    "Expected an uncollapsed binary starting tree",
                )
                return dict(gamma=gamma)

            start = self.stage(
                f"g{gamma}_start", args + ["-n", "20"], [".treefile", ".log", ".iqtree"], check_start
            )
            tree = start["prefix"] + ".treefile"
            args.extend(["-t", tree, "--perturb", "0.2", "-nni1"])
            deps.append(self.out / tree)
        args.extend(
            [
                "--alrt",
                "1000",
                "-B",
                str(b),
                "--nmax",
                str(b),
                "--bcor",
                "0.99",
                "--polytomy",
                "--boot-trees",
            ]
        )
        return self.stage(
            f"g{gamma}_b{b}",
            args,
            [".log", ".iqtree", ".treefile", ".ufboot"],
            lambda p: parse_search(p, self.group, gamma, b, self.tips),
            deps,
        )

    def consensus(self, selected):
        boot = selected["prefix"] + ".ufboot"

        def validate(prefix):
            log = load(prefix.with_suffix(".log"))
            check(
                "Consensus tree written to" in log and "frequency <= 0.500" in log,
                prefix,
                "Bad majority threshold",
            )
            orient(read_tree(load(prefix.with_suffix(".contree"))), self.tips, "consensus50")
            return dict(ufboot=selected["ufboot"])

        receipt = self.stage(
            "consensus50",
            ["-t", boot, "-con", "-minsup", "0.5"],
            [".log", ".contree"],
            validate,
            [self.out / boot],
        )
        topology = receipt["prefix"] + ".contree"
        gamma = selected["gamma"]
        root = orient(read_tree(load(self.out / topology)), self.tips, "consensus50")

        def fit(prefix):
            result = parse_report(prefix, self.group, gamma)
            check(
                result["iterations"] == 0 and "USER TREE" in load(prefix.with_suffix(".iqtree")),
                prefix,
                "Topology search in fixed fit",
            )
            fitted = orient(read_tree(load(prefix.with_suffix(".treefile"))), self.tips, "consensus50_ml")
            attach_lengths(root, fitted)
            return result

        args = self.model_args(gamma) + ["-t", topology, "--tree-fix"]
        fitted = self.stage(
            "consensus50_ml", args, [".treefile", ".log", ".iqtree"], fit, [self.out / topology]
        )
        return root, fitted

    def infer(self):
        selected, attempts = choose(self.search)
        ml = self.out / (selected["prefix"] + ".treefile")
        boot = self.out / (selected["prefix"] + ".ufboot")
        methods = METHODS if self.cfg["method"] == "both" else (self.cfg["method"],)
        roots = {}
        fit = None
        # Only consensus needs additional IQ-TREE processes after the shared search.
        with ThreadPoolExecutor(max_workers=1) as pool:
            con = pool.submit(self.consensus, selected) if "consensus50" in methods else None
            if "polytomy" in methods:
                roots["polytomy"] = orient(read_tree(load(ml)), self.tips, "polytomy")
            if con:
                roots["consensus50"], fit = con.result()
        exact_support(boot, self.tips, selected["ufboot"], roots)
        return selected, attempts, roots, fit
