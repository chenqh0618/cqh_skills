"""Mirror the published Cubox skill. Requires Python 3.10+ and GitHub CLI."""

import hashlib
import json
from pathlib import Path
import re
import subprocess

UPSTREAM = "OLCUBO/cubox-cli"
URL = f"https://github.com/{UPSTREAM}"
DEST = Path(__file__).resolve().parents[1] / "skills/08-utilities/cubox"
FILES = {
    "SKILL.md",
    "references/card-delete.md",
    "references/card-rag-workflow.md",
    "references/deep-links.md",
}
# Review any upstream license change before accepting a new snapshot.
LICENSE_SHA256 = "a2e0e92411925981be27438dd5a75ff992a15200dc63a6bdccd88001e6d9b911"


def api(path, media="json"):
    return subprocess.check_output([
        "gh", "api", "--hostname", "github.com", f"repos/{UPSTREAM}/{path}",
        "-H", f"Accept: application/vnd.github.{media}",
    ], timeout=60)


def version(value):
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", value):
        raise ValueError("Expected a stable major.minor.patch version")
    return tuple(map(int, value.split(".")))


def skill_version(data):
    start, meta, body = data.decode().split("---\n", 2)
    if start or not body.strip() or re.findall(r"^name: (.*)$", meta, re.M) != ["cubox"]:
        raise ValueError("Invalid Cubox SKILL.md")
    (number,) = re.findall(r"^version: (.+)$", meta, re.M)
    return number


def snapshot(commit):
    tree = json.loads(api(f"git/trees/{commit}?recursive=1"))
    if tree["truncated"]:
        raise ValueError("Incomplete upstream tree")
    wanted = {"skills/cubox/" + name: name for name in FILES}
    wanted["LICENSE"] = "LICENSE"
    entries = {}
    for item in tree["tree"]:
        path = item["path"]
        if path in ("skills/cubox", "skills/cubox/references") and item["type"] == "tree":
            continue
        if path != "LICENSE" and path != "skills/cubox" and not path.startswith("skills/cubox/"):
            continue
        if (path not in wanted or item["type"] != "blob" or item["mode"] != "100644"
                or not 0 < item["size"] <= 1024 * 1024):
            raise ValueError("Unexpected Cubox file, mode or size")
        entries[wanted[path]] = item["sha"]
    if set(entries) != FILES | {"LICENSE"}:
        raise ValueError("Missing Cubox files")

    payload = {}
    for name, oid in entries.items():
        data = api(f"git/blobs/{oid}", "raw+json")
        if not data.decode().strip() or b"\0" in data:
            raise ValueError(f"Invalid text in {name}")
        payload[name] = data
    if hashlib.sha256(payload["LICENSE"]).hexdigest() != LICENSE_SHA256:
        raise ValueError("Cubox license changed, review required")
    return payload


def sync(dest):
    release = json.loads(api("releases/latest"))
    tag = release["tag_name"]
    if release["draft"] or release["prerelease"] or not tag.startswith("v"):
        raise ValueError("Expected an official stable release")
    latest = version(tag[1:])
    commit = api(f"commits/refs/tags/{tag}", "sha").decode().strip()
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("Could not resolve the release tag")

    if dest.is_symlink() or (dest / "references").is_symlink():
        raise ValueError("Refusing to write through a symlink")
    previous_skill = (0, 0, 0)
    if dest.exists():
        paths = {p.relative_to(dest).as_posix() for p in dest.rglob("*")}
        if paths != FILES | {"references", "LICENSE", "SOURCE.md"} or any(
                (dest / p).is_symlink() for p in paths):
            raise ValueError("Unexpected local Cubox layout")
        previous_skill = version(skill_version((dest / "SKILL.md").read_bytes()))
        source = (dest / "SOURCE.md").read_text()
        current = version(source.splitlines()[0].removeprefix("# Cubox v"))
        if latest < current:
            raise ValueError("Release downgrade")
        if latest == current:
            if f"[{commit}]({URL}/commit/{commit})" not in source:
                raise ValueError("Published release tag moved")
            return f"Cubox {tag} already synced at {commit}"

    files = snapshot(commit)
    number = skill_version(files["SKILL.md"])
    # A CLI release can retain an older skill version, e.g. v1.0.9 shipped 1.0.8.
    if not previous_skill <= version(number) <= latest:
        raise ValueError("Inconsistent or downgraded skill version")
    files["SOURCE.md"] = f"""# Cubox {tag}

本目录收录 [Cubox 官方仓库]({URL}) 的[正式版 {tag}]({URL}/releases/tag/{tag})。
[原始 Skill]({URL}/tree/{commit}/skills/cubox) 声明的版本为 `{number}`。
上游提交为 [{commit}]({URL}/commit/{commit})。

`SKILL.md` 与 `references/` 原样复制，随附上游的 [MIT 许可证](LICENSE)。
[同步工作流](https://github.com/chenqh0618/cqh_skills/actions/workflows/sync-cubox.yml) 每天北京时间 06:17 检查正式版，也可手动触发。
工作流只更新仓库副本。本机需单独安装和更新 `cubox-cli` 与 Skill，使用方法见 [Cubox 指南](https://help.cubox.pro/ai/agents)。
""".encode()
    (dest / "references").mkdir(parents=True, exist_ok=True)
    for name, data in files.items():
        (dest / name).write_bytes(data)
    return f"Synced Cubox {tag} (skill {number}) at {commit}"


if __name__ == "__main__":
    print(sync(DEST))
