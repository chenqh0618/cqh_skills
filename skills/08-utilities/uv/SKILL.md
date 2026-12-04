---
name: uv
description: >-
  Checks whether the uv Python package manager is installed and installs it if
  missing. Ensures uv is on PATH. Use when another skill requires uv as a
  prerequisite.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
compatibility: "Codex 或 Claude Code。使用当前操作系统的终端。"
---

# uv

使用 `uv --version` 检查本机的 uv。若刚安装，可从 Unix 的 `~/.local/bin/uv` 或 Windows 的 `$HOME\.local\bin\uv.exe` 调用。缺少时按 [uv 安装说明](https://docs.astral.sh/uv/getting-started/installation/) 使用适合宿主平台的方式安装。

带有 PEP 723 元数据的脚本随附依赖声明。用 `uv run /absolute/path/to/skill/scripts/script.py` 执行，脚本路径从当前 skill 的 SKILL.md 位置解析。运行目录用于存放任务输入输出。
