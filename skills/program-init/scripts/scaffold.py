#!/usr/bin/env python3
"""Create the program-init project skeleton in an existing directory; Python 3.11+, stdlib only."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

SCRNA = {"scrna", "scrna-seq", "snrna", "snrna-seq"}
SCRNA_ROOT = "/public/data/cqh_data/proj_sync/tools_db/scRNA"
BEGIN, END = "# BEGIN program-init managed ignores", "# END program-init managed ignores"
CONTAINERS = ["explore", "results", "_archived"]
OWNED = ["CLAUDE.md", "AGENTS.md", "mgmt", *CONTAINERS, ".project", "UNITS.md", "UNITS.html", "HYPOTHESES.md",
         ".claude/agents/reviewer.md", ".codex/agents/reviewer.toml"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def exists(path):
    return path.exists() or path.is_symlink()


def cell(value):
    return str(value).replace("|", "\\|").replace("\r", " ").replace("\n", " ")


def build(stage, skill, project, options):
    """Assemble the complete skeleton under a staging directory."""
    templates = skill / "templates"
    shutil.copytree(templates / "mgmt", stage / "mgmt")
    for name in CONTAINERS:
        (stage / name).mkdir()
        (stage / name / ".gitkeep").write_text("")
    shutil.copytree(templates / "project", stage / ".project")
    for name in ("unit", "reports", "dashboard"):
        shutil.copytree(templates / name, stage / ".project/templates" / name)
    shutil.copy2(skill / "scripts/units.py", stage / ".project/units.py")
    root_doc = (templates / "root_CLAUDE.md").read_text(encoding="utf-8")
    (stage / "CLAUDE.md").write_text(root_doc.replace("<CANONICAL_ROOT>", str(project)), encoding="utf-8")
    (stage / "AGENTS.md").symlink_to("CLAUDE.md")

    role = (templates / "agents/reviewer.md").read_text(encoding="utf-8")
    front, body = role.split("---", 2)[1:]
    fields = dict(line.split(": ", 1) for line in front.strip().splitlines())
    (stage / ".claude/agents").mkdir(parents=True)
    (stage / ".claude/agents/reviewer.md").write_text(role, encoding="utf-8")
    (stage / ".codex/agents").mkdir(parents=True)
    codex = {"name": fields["name"], "description": fields["description"], "developer_instructions": body.strip()}
    (stage / ".codex/agents/reviewer.toml").write_text(
        "\n".join(f"{key} = {json.dumps(value, ensure_ascii=False)}" for key, value in codex.items()) + "\n",
        encoding="utf-8")

    reference = options.reference_root
    if not reference and options.domain and options.domain.lower() in SCRNA:
        reference = SCRNA_ROOT
    if options.domain:
        with (stage / "mgmt/PROJECT.md").open("a", encoding="utf-8") as out:
            out.write(f"\n## 初始化选择\n\n分析领域：{cell(options.domain)}。\n")
    if options.env_mode or reference:
        with (stage / ".project/DEPENDENCIES.md").open("a", encoding="utf-8") as out:
            out.write("\n## 初始化选择\n\n")
            if options.env_mode:
                out.write(f"- 默认环境方式：`{options.env_mode}`；状态 planned（初始化未安装或验证环境）。\n")
            if reference:
                version_file = Path(reference) / "VERSION"
                version = version_file.read_text().strip() if version_file.is_file() else "unknown"
                out.write(f"- 参考代码库：`{cell(reference)}`；版本：`{cell(version)}`。\n")
                if options.domain and options.domain.lower() in SCRNA:
                    out.write(f"- scRNA 调用接口：`{cell(Path(reference) / 'docs/PROJECT_USAGE.md')}`；"
                              "模板的 OUTPUT_ROOT 指向本单元 `outputs/` 的绝对路径。\n")


def merged_ignore(skill, gitignore):
    template = (skill / "templates/root_gitignore").read_text(encoding="utf-8")
    lines = template.splitlines()
    require(lines.count(BEGIN) == 1 and lines.count(END) == 1 and lines.index(BEGIN) < lines.index(END),
            "Invalid managed section in templates/root_gitignore")
    if not gitignore.exists():
        return template
    current = gitignore.read_text(encoding="utf-8")
    if not current:
        return template

    start, stop = lines.index(BEGIN), lines.index(END) + 1
    managed = "\n".join(lines[start:stop]) + "\n"
    # Git applies the last matching pattern. Keep the ordered unit rules together.
    previous = current.splitlines(keepends=True)
    contents = current.splitlines()
    if contents.count(BEGIN) == contents.count(END) == 1 and contents.index(BEGIN) < contents.index(END):
        previous[contents.index(BEGIN):contents.index(END) + 1] = [managed]
        current = "".join(previous)
    else:
        current += "\n\n" + managed

    # Put missing general defaults before user rules so explicit exceptions still work.
    existing = set(current.splitlines())
    defaults = [rule for rule in lines[:start] + lines[stop:]
                if rule and not rule.startswith("#") and rule not in existing]
    if defaults:
        current = "# program-init defaults\n" + "\n".join(defaults) + "\n\n" + current
    return current


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", help="existing project directory")
    parser.add_argument("--domain", help="analysis domain, e.g. scrna, bulk-rna, atac")
    parser.add_argument("--env-mode", choices=["shared", "project"])
    parser.add_argument("--reference-root", help="absolute path of the reference code library")
    options = parser.parse_args()
    try:
        require(sys.version_info >= (3, 11), "Python 3.11+ is required")
        require(not options.reference_root or Path(options.reference_root).is_absolute(),
                "Reference root must be absolute")
        skill = Path(__file__).resolve().parent.parent
        project = Path(options.project).resolve()
        require(project.is_dir() and os.access(project, os.W_OK), f"Not a writable project directory: {project}")
        require(not set("\n\r`") & set(str(project)), "Project path cannot contain newlines or backticks")
        require(shutil.which("git"), "git is required")
        conflicts = [name for name in OWNED if exists(project / name)]
        require(not conflicts, "Managed paths already exist; resolve them by hand instead of overwriting: "
                + ", ".join(conflicts))
        for name in (".claude", ".claude/agents", ".codex", ".codex/agents"):
            path = project / name
            require(not exists(path) or path.is_dir() and not path.is_symlink() and os.access(path, os.W_OK),
                    f"Invalid, linked or read-only parent: {path}")
        gitignore = project / ".gitignore"
        require(not gitignore.is_symlink() and (not gitignore.exists() or gitignore.is_file()),
                "Refusing invalid or linked .gitignore")
        repo = subprocess.run(["git", "-C", str(project), "rev-parse", "--show-toplevel"],
                              capture_output=True, text=True)
        require(repo.returncode == 0 or not exists(project / ".git"), "Existing Git metadata could not be read")

        owned = list(OWNED)
        with tempfile.TemporaryDirectory(prefix=".program-init-", dir=project) as temporary:
            stage = Path(temporary)
            build(stage, skill, project, options)
            subprocess.run([sys.executable, str(stage / ".project/units.py"), "index"],
                           check=True, capture_output=True, text=True)
            (stage / ".project/units.lock").unlink()
            (stage / ".gitignore").write_text(merged_ignore(skill, gitignore), encoding="utf-8")
            if gitignore.exists():
                (stage / ".gitignore").chmod(gitignore.stat().st_mode & 0o777)
            if repo.returncode != 0:
                subprocess.run(["git", "-C", str(stage), "init", "-q"], check=True)
                owned.append(".git")
            published, parents = [], []
            try:
                for name in owned:
                    target = project / name
                    require(not exists(target), f"Destination appeared during initialization: {target}")
                    parent, created = target.parent, []
                    while not parent.exists():
                        created.append(parent)
                        parent = parent.parent
                    for parent in reversed(created):
                        parent.mkdir()
                        parents.append(parent)
                    os.rename(stage / name, target)
                    published.append(name)
                os.replace(stage / ".gitignore", gitignore)
            except Exception:
                for name in reversed(published):
                    (stage / name).parent.mkdir(parents=True, exist_ok=True)
                    os.rename(project / name, stage / name)
                for parent in reversed(parents):
                    parent.rmdir()
                raise
        # The dashboard title comes from the directory name, so rebuild once in the final location.
        subprocess.run([sys.executable, str(project / ".project/units.py"), "index"],
                       check=True, capture_output=True, text=True)
        print(f"Initialized program-init project: {project}")
        print("Created CLAUDE.md/AGENTS.md, mgmt/, explore/, results/, _archived/, .project/, generated indexes "
              "and the reviewer role.")
        print("Next: fill mgmt/PROJECT.md, mgmt/RESOURCES.md, .project/DEPENDENCIES.md and the CLAUDE.md header.")
        print("Git: existing repository preserved." if repo.returncode == 0 else "Git: initialized; no commit created.")
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        detail = getattr(error, "stderr", "") or ""
        print(f"ERROR: {error} {detail}".rstrip(), file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
