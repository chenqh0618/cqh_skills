"""Send one file to a fresh Notion upload ticket read from stdin. Never retry or redirect."""
import json
import secrets
import sys
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

LIMIT = 20 * 1024 * 1024


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def upload(path, ticket):
    target = urlsplit(ticket["upload_url"])
    if (target.scheme != "https" or not target.hostname or target.username or target.fragment
            or ticket["upload_method"].upper() != "POST" or ticket["upload_form_field"] != "file"):
        raise ValueError("无效上传指令")
    if path.name != ticket["filename"] or any(c in path.name for c in '\r\n"\\'):
        raise ValueError("文件名不一致或包含不安全字符")
    if not path.is_file() or not 0 < path.stat().st_size <= LIMIT:
        raise ValueError("文件为空、不可用或超过 20 MiB")
    mime = ticket["content_type"]
    if not mime or "\n" in mime or "\r" in mime:
        raise ValueError("无效文件类型")
    boundary = secrets.token_hex(24)
    with path.open("rb") as stream:
        data = stream.read(LIMIT + 1)
    if not 0 < len(data) <= LIMIT:
        raise ValueError("读取期间文件大小变化")
    prefix = (f'--{boundary}\r\nContent-Disposition: form-data; name="file"; '
              f'filename="{path.name}"\r\nContent-Type: {mime}\r\n\r\n')
    body = prefix.encode() + data + f"\r\n--{boundary}--\r\n".encode()
    req = Request(ticket["upload_url"], data=body, headers=ticket["upload_headers"], method="POST")
    req.add_header("Content-Type", "multipart/form-data; boundary=" + boundary)
    opener = build_opener(NoRedirect)
    with opener.open(req, timeout=80) as response:
        result = json.load(response)
    if (result.get("status") != "uploaded" or result.get("file_upload_id") != ticket["file_upload_id"]
            or result.get("content_length") != len(data)
            or result.get("markdown_source") != "file-upload://" + ticket["file_upload_id"]):
        raise ValueError("回执与文件不一致")
    return {k: result[k] for k in ("filename", "content_length", "markdown_source", "suggested_markdown")}


def read_ticket():
    if not sys.stdin.isatty():
        return json.loads(sys.stdin.readline())
    import termios
    old = termios.tcgetattr(sys.stdin)
    flags = old.copy()
    flags[3] &= ~(termios.ECHO | termios.ICANON)
    try:
        termios.tcsetattr(sys.stdin, termios.TCSANOW, flags)
        print("ready", flush=True)
        return json.loads(sys.stdin.readline())
    finally:
        termios.tcsetattr(sys.stdin, termios.TCSANOW, old)


def main():
    if len(sys.argv) != 2:
        sys.exit("用法 upload_file.py 本地文件，标准输入接收来自连接器的临时上传信息")
    try:
        print(json.dumps(upload(Path(sys.argv[1]), read_ticket()), ensure_ascii=False))
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
        # URLs and response messages can contain credentials.
        sys.exit(f"上传未获完整确认，先核对文件及附件状态。{type(exc).__name__}")


if __name__ == "__main__":
    main()
