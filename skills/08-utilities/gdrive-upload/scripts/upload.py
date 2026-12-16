# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Check or copy one local file to a verified Google Drive folder using rclone."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


def read_rclone(*args):
    return subprocess.run(["rclone", *args], check=True, text=True, stdout=subprocess.PIPE).stdout


def lookup(remote, parent, name, *, directory=False):
    flags = ["--dirs-only"] if directory else ["--hash"]
    if parent:
        flags.extend(["--drive-root-folder-id", parent])
    entries = json.loads(read_rclone("lsjson", remote + ":", "--no-modtime", *flags))
    matches = [entry for entry in entries if entry["Name"] == name]
    if len(matches) > 1:
        raise ValueError(f"Multiple Drive items named {name!r}. Resolve the ambiguity first.")
    if not matches:
        return None
    item = matches[0]
    if item.get("OrigID", item["ID"]) != item["ID"]:
        raise ValueError(f"Use the actual target instead of a shortcut: {name!r}")
    if item["IsDir"] != directory or not item["ID"]:
        raise ValueError(f"Unexpected Drive item type or missing ID: {name!r}")
    return item


def folder_id(remote, folder, expected):
    parts = folder.removesuffix("/").split("/")
    if any(part in ("", ".", "..") for part in parts) or ":" in folder:
        raise ValueError("Use a relative Drive folder path, e.g. data/project")
    if not re.fullmatch(r"[\w][\w. -]*", remote):
        raise ValueError("Expected a configured rclone remote name without a colon")
    backends = [line.strip().rsplit(": ", 1) for line in read_rclone("listremotes", "--long").splitlines()]
    if [remote, "drive"] not in backends:
        raise ValueError(f"No configured Google Drive remote named {remote!r}")
    parent = None
    for part in parts:
        entry = lookup(remote, parent, part, directory=True)
        if not entry:
            raise ValueError(f"Drive folder not found: {part!r}")
        parent = entry["ID"]
    if expected is not None and expected != parent:
        raise ValueError(f"Folder ID mismatch: resolved {parent}, expected {expected}")
    return parent


def fingerprint(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def transfer(args):
    source = args.source.expanduser()
    path = source.resolve(strict=True)
    if not path.is_file():
        raise ValueError("Expected one regular file")
    before = fingerprint(path)
    md5, sha = hashlib.md5(usedforsecurity=False), hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            md5.update(chunk)
            sha.update(chunk)
    parent = folder_id(args.remote, args.folder, args.folder_id)
    item = lookup(args.remote, parent, source.name)
    if before != fingerprint(path):
        raise ValueError("Local file changed during preflight")
    result = dict(name=source.name, remote=args.remote, folder=args.folder, folder_id=parent,
                  size=before[2], md5=md5.hexdigest(), sha256=sha.hexdigest())
    if item is None:
        if args.action == "check":
            return dict(result, status="absent")
        # Pin the write and readback to the same folder even if the path is renamed.
        subprocess.run([
            "rclone", "copyto", str(path), f"{args.remote}:{source.name}",
            "--drive-root-folder-id", parent, "--ignore-existing", "--drive-chunk-size", "16M",
            "--retries", "3", "--low-level-retries", "6", "--stats", "15s",
            "--stats-one-line", "--stats-log-level", "NOTICE",
        ], check=True)
        item = lookup(args.remote, parent, source.name)
        if not item:
            raise ValueError("No Drive file visible after copy. Run check before retrying.")
        status = "verified_after_copy"
    else:
        status = "already_identical"
    if before != fingerprint(path):
        raise ValueError("Local file changed during transfer. Check both copies.")
    hashes = {k.lower().replace("-", ""): v.lower() for k, v in (item.get("Hashes") or {}).items() if v}
    if item["Size"] != result["size"] or hashes.get("md5") != result["md5"]:
        raise ValueError(f"Size or MD5 differs or is missing for {item['ID']}. Do not overwrite.")
    if hashes.get("sha256") and hashes["sha256"] != result["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {item['ID']}. Check both copies.")
    return dict(result, status=status, file_id=item["ID"], sha256_verified=bool(hashes.get("sha256")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["check", "upload"], help="check never writes to Drive")
    parser.add_argument("source", type=Path)
    parser.add_argument("folder", help="existing folder relative to the remote root")
    parser.add_argument("--remote", default="gdrive")
    parser.add_argument("--folder-id", help="expected Google Drive folder ID")
    parser.add_argument("--output", type=Path, required=True, help="new JSON receipt path")
    args = parser.parse_args()
    try:
        if args.output.resolve() == args.source.expanduser().resolve():
            raise ValueError("Receipt and source must be different files")
        # Reserve a new receipt before any remote write. Never clobber an existing path.
        with args.output.open("x", encoding="utf-8") as out:
            try:
                result = transfer(args)
            except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
                result = {"status": "error", "error": str(error)}
            json.dump(result, out, ensure_ascii=False, indent=2)
        if result["status"] == "error":
            sys.exit(result["error"])
        print(f"{result['status']} → {args.output}")
    except (OSError, ValueError) as error:
        sys.exit(str(error))


if __name__ == "__main__":
    main()
