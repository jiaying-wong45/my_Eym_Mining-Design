"""Settings for an authorized AutoDL instance. Credentials stay in OpenSSH."""

import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import subprocess
from tempfile import NamedTemporaryFile


DEFAULT_RUNTIME = "/root/autodl-fs/ezhit-runtime"
SSH_HOST = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*\Z")


def profile_path(root):
    return Path(os.environ.get("ENZYME_MINER_EZHIT_AUTODL_PROFILE", root / "data/tools/ezhit_autodl.local.json"))


def dedicated_key(root):
    return root / ".cci-jobs" / "ssh" / "ezhit-autodl"


def public_key(root):
    """Generate once on request and return only the public half of the keypair."""
    key = dedicated_key(root)
    public = key.with_suffix(".pub")
    key.parent.mkdir(parents=True, exist_ok=True)
    if not key.exists():
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-C", "ezhit-autodl", "-f", str(key)],
                       check=True, stdin=subprocess.DEVNULL, capture_output=True, timeout=15)
    if not public.is_file():
        recovered = subprocess.run(["ssh-keygen", "-y", "-f", str(key)], check=True,
                                   stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=15)
        public.write_text(recovered.stdout.strip() + "\n", encoding="ascii")
    return public.read_text(encoding="ascii").strip()


def parse_login(login):
    """Accept an OpenSSH alias or the login command copied from the AutoDL console."""
    arguments = shlex.split(login.strip())
    if arguments[:1] == ["ssh"]:
        arguments = arguments[1:]
    port = None
    if len(arguments) == 3 and arguments[0] == "-p" and arguments[1].isascii() and arguments[1].isdigit():
        port = int(arguments[1])
        arguments = arguments[2:]
    if len(arguments) != 1 or port is not None and not 1 <= port <= 65535:
        raise ValueError("请输入 SSH 别名，或控制台里的 ssh -p 端口 用户@主机。")
    login = arguments[0]
    user, separator, host = login.rpartition("@")
    if not SSH_HOST.fullmatch(host) or separator and not SSH_HOST.fullmatch(user):
        raise ValueError("SSH 主机名或用户名无效。")
    return {"host": host, "user": user or None, "port": port}


def linux_path(value):
    if not isinstance(value, str) or not value.startswith("/") or any(
        part == ".." for part in PurePosixPath(value).parts
    ) or any(ord(character) < 32 for character in value):
        raise ValueError("请填写服务器上有效的 Linux 绝对路径。")
    return str(PurePosixPath(value))


def validate_profile(data):
    login = parse_login(
        (f"ssh -p {data['port']} " if data.get("port") is not None else "ssh ")
        + (f"{data['user']}@" if data.get("user") else "") + data["host"]
    )
    runtime = linux_path(data.get("runtime") or DEFAULT_RUNTIME)
    return {
        **login, "runtime": runtime, "remote_root": linux_path(data.get("remote_root") or "/root/autodl-tmp/ezhit-jobs"),
        "python": linux_path(data.get("python") or f"{runtime}/runtime/bin/python"),
        "model": linux_path(data.get("model") or f"{runtime}/model"),
        "weight_cache": linux_path(data.get("weight_cache") or f"{runtime}/fp32"),
        "initialize": data.get("initialize") is True,
        "base_python": linux_path(data.get("base_python") or "/root/miniconda3/bin/python"),
    }


def read_profile(root):
    path = profile_path(root)
    if not path.is_file():
        return None
    return validate_profile(json.loads(path.read_text(encoding="utf-8")))


def save_profile(root, login, runtime=DEFAULT_RUNTIME, *, initialize=False):
    path = profile_path(root)
    data = validate_profile({**parse_login(login), "runtime": runtime, "initialize": initialize})
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(data, handle, indent=2, ensure_ascii=False)
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return data
