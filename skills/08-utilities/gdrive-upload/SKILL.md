---
name: gdrive-upload
description: 仅在用户点名 gdrive-upload 时使用。用已授权的 rclone 将一个本地文件原样上传至 Google Drive 指定目录，支持大文件分块传输、同名检查和上传后校验。
---

# Google Drive 单文件上传

仅处理用户指定的文件和目的地。示例调用为 `$gdrive-upload 把 ./counts.rds 上传到我的 Google Drive 的 data/project 下`。仅要求核对或预检时使用 `check`。

## 准备

- 使用已有的 `rclone` Google Drive 远端，默认名为 `gdrive`。用 `rclone listremotes --long` 确认类型为 `drive`。远端名称不同时传 `--remote 名称`。不读取或输出凭据。
- 有 `google-drive:google-drive` 时，用它的搜索或目录列表从用户指定的根逐级核对文件夹，按父目录和精确名称匹配，取最终文件夹 ID。单独的文件名全局搜索无法确认位置。若目录有歧义、账号不符、目录缺失或仅有快捷方式，先解决目标问题。
- 运行 [上传脚本](scripts/upload.py) 需要 uv 和 Python 3.10+，仅用标准库。脚本按照远端根下的相对路径查找已有文件夹，以 ID 固定上传位置。已取得目标 ID 时传入 `--folder-id` 交叉核对。没有连接器时，只有在已明确远端及相对目录时才省略此项。

## 运行

在用户的工作目录解析源文件路径。以下示例按用户级安装位置调用，其他安装方式用本技能目录替换。将 `folder_id` 设为实际查到的 ID。

```bash
script="$HOME/.agents/skills/gdrive-upload/scripts/upload.py"
receipt_dir=$(mktemp -d)
uv run --script "$script" upload ./counts.rds data/project \
  --folder-id "$folder_id" --output "$receipt_dir/result.json"
cat "$receipt_dir/result.json"
```

- 将 `upload` 换成 `check` 即可只读核对。两种操作都需要新的本地 JSON 路径。上传已包含预检，无需先运行一次 `check`。
- 脚本用 `rclone copyto --ignore-existing` 保留原文件名，配置 16 MiB 分块、`--retries 3 --low-level-retries 6`，每 15 秒显示进度。云端仍是单个文件。大文件可以直接走这条路径，无需先尝试有大小限制的插件上传。等待命令完成，传输过程中不要重复启动。
- 仅在同名条目唯一且大小、MD5 均一致时接受已有文件。同名不同内容、无法校验、来源变化或命令失败均停止。出现超时或上传结果不明时，先用 `check` 核对，确认缺失且原故障已解决后再重试。不要自动覆盖、改名、删除或更改分享权限。

## 核验和交付

1. 读取回执。`absent` 表示只读检查未找到文件，`already_identical` 表示内容相同、未重复上传，`verified_after_copy` 表示传输后已核对大小和 MD5。退出码非零或回执为 `error` 时报告具体问题。
2. 连接器可用时按回执的 `file_id` 直接调用 Google Drive 的 `get_file_metadata`，指定 `fields="id,name,parents,size,md5Checksum,sha256Checksum,webViewLink"`。核对文件名、父目录 ID、字节数、MD5 和可用的 SHA-256。刚上传时搜索可能滞后，避免按搜索空结果重传。
3. 报告文件位置、大小、实际完成的校验及是否跳过。回执中的 `sha256` 是本地值，仅当 `sha256_verified` 为真或连接器返回匹配的 SHA-256 时才称此项通过。任何不一致均如实报告。使用元数据返回的链接，缺失时给出路径和文件 ID，勿调用会改变访问权限的 `rclone link`。
