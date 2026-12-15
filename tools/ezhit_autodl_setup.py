"""Stage only the pinned EzHit model and runtime on an authorized AutoDL instance."""

from pathlib import Path, PurePosixPath
import shlex
import sys
from uuid import uuid4


INSTALL = """
set -euo pipefail
base=$1
python=$2
env=$(dirname -- "$(dirname -- "$python")")
mkdir -p -- "$(dirname -- "$env")"
exec 9>"$env.install.lock"
flock 9
probe='import torch, transformers, rdkit, drfp, psutil, sentencepiece; assert torch.version.cuda'
if test -f "$env/.ezhit-runtime-2.15.0-cu132" && "$python" -c "$probe"; then exit 0; fi
"$base" -c 'import sys; assert sys.version_info[:2] == (3, 12), "EzHit requires Python 3.12"'
if ! test -x "$python"; then "$base" -m venv "$env"; fi
export PIP_DISABLE_PIP_VERSION_CHECK=1
"$python" -m pip install --retries 4 --timeout 45 --index-url https://download.pytorch.org/whl/cu132 'torch==2.15.0+cu132'
"$python" -m pip install --retries 4 --timeout 45 'transformers==4.57.6' 'rdkit==2026.9.2' pandas psutil sentencepiece protobuf
# DrfpEncoder needs the installed inference packages. The wheel also declares training tools.
"$python" -m pip install --retries 4 --timeout 45 click
"$python" -m pip install --retries 4 --timeout 45 --no-deps 'drfp==0.3.7'
"$python" -c "$probe"
touch "$env/.ezhit-runtime-2.15.0-cu132"
"""


def stage_model(job, host, remote_folder, local_model, notify):
    project = Path(__file__).resolve().parents[1]
    if str(project) not in sys.path:
        sys.path.insert(0, str(project))
    from enzyme_miner.screening_assets import ASSETS

    for asset in ASSETS:
        local = local_model / asset.name
        destination = str(PurePosixPath(remote_folder, asset.name))
        file = shlex.quote(destination)
        receipt = shlex.quote(f"{asset.sha256}  {destination}\n")
        check = f"printf %s {receipt} | sha256sum --quiet -c -"
        if job.ssh(host, f"if test -s {file} && {check} 2>/dev/null; then echo ready; fi",
                   timeout=120).strip() == "ready":
            continue
        if not local.is_file() or job.digest(local) != asset.sha256:
            raise ValueError(f"本机缺少通过校验的 EzHit 文件 {asset.name}。")
        notify(f"上传缺少的 EzHit 文件 · {asset.name}")
        staged = destination + f".{uuid4().hex}.part"
        job.ssh(host, f"umask 077; mkdir -p -- {shlex.quote(str(PurePosixPath(destination).parent))}")
        job.scp(local, f"{host}:{staged}")
        checksum = shlex.quote(f"{asset.sha256}  {staged}\n")
        job.ssh(host, f"printf %s {checksum} | sha256sum --quiet -c - && mv -- {shlex.quote(staged)} {file}",
                timeout=120)


def initialize(job, spec, profile, notify):
    host = profile["host"]
    local = spec["local"]
    local_model = Path(local[local.index("--model") + 1])
    if profile["runtime"].startswith("/root/autodl-fs/"):
        job.ssh(host, "mountpoint -q /root/autodl-fs || "
                      "{ echo '请先在 AutoDL 控制台挂载该区域的文件存储，或选择实例的数据盘目录。' >&2; exit 1; }")
    notify("核验 AutoDL 模型缓存")
    stage_model(job, host, profile["model"], local_model, notify)
    notify("安装固定版本的 AutoDL GPU 环境")
    job.ssh(host, shlex.join(["bash", "-c", INSTALL, "ezhit-setup", profile["base_python"], profile["python"]]),
            timeout=1800)
