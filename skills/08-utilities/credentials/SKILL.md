---
name: credentials
description: >-
  Instructions for handling API keys and credentials safely, verifying their
  presence, and prompting the user to add them if missing using a safe protocol.
metadata:
  publisher: chenqh0618
  upstream-publisher: google
  adaptation: Codex port of Scientific Literature 1.1.0
compatibility: "Codex 或 Claude Code。在使用相应数据库的本地环境配置凭据。"
---

# 文献服务的凭据

按调用方实际使用的服务检查环境变量。许多服务允许匿名检索，缺少可选密钥时可继续，并说明遇到的限流。需要密钥的操作（如 OpenAlex 内容下载）缺失配置时，给出该服务的注册入口。

支持的脚本从环境变量或用户的 `~/.env` 读取配置。检查是否配置只输出布尔状态。请用户在自己的终端或文本编辑器里填写密钥，用户新建的凭据文件应限本人读写。保留已有文件内容。为需要登录的模型步骤使用 `codex login`。数据源凭据与 Codex 登录分开配置。
