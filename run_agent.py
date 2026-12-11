"""Launch the application with its project-managed Python runtime."""

import argparse
import hashlib
import os
import platform
import subprocess
import sys
import time
import venv
from contextlib import contextmanager
from pathlib import Path

from enzyme_miner.sources import https_proxy


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "requirements.txt"
WHEELHOUSE = ROOT / "benchmark" / "table2" / "wheelhouse"
LINUX_LOCK = WHEELHOUSE / "agent-linux-cp311.lock"
VERIFY = (
    "from rdkit import Chem; from drfp import DrfpEncoder; "
    "import joblib, numpy, pydantic, pypdf, scipy, sklearn, starlette, streamlit, uvicorn"
)


@contextmanager
def installation_lock(directory):
    directory.mkdir(exist_ok=True)
    with (directory / ".install.lock").open("a+b") as handle:
        if os.name == "nt":
            import msvcrt

            if handle.tell() == 0:
                handle.write(b"\0")
                handle.flush()
            handle.seek(0)
            while True:
                try:
                    msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                except OSError as error:
                    if error.errno != 13:
                        raise
                    time.sleep(0.2)
                else:
                    break
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def managed_python():
    directory = ROOT / ".venv-agent"
    executable = directory / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    receipt = directory / ".requirements.sha256"
    use_wheelhouse = (sys.platform == "linux" and platform.machine() == "x86_64"
                      and sys.version_info[:2] == (3, 11) and LINUX_LOCK.is_file())
    lock = LINUX_LOCK.read_bytes() if use_wheelhouse else b""
    signature = hashlib.sha256(MANIFEST.read_bytes() + (ROOT / "requirements-chemistry.txt").read_bytes()
                               + lock).hexdigest()
    with installation_lock(directory):
        if not executable.is_file():
            venv.EnvBuilder(with_pip=True).create(directory)
        current = receipt.is_file() and receipt.read_text(encoding="ascii") == signature
        if current and subprocess.run([executable, "-c", VERIFY], capture_output=True).returncode == 0:
            return executable

        if subprocess.run([executable, "-m", "pip", "--version"], capture_output=True).returncode:
            subprocess.run([executable, "-m", "ensurepip"], check=True)
        env = dict(os.environ)
        if proxy := https_proxy():
            env.setdefault("HTTPS_PROXY", proxy)
        command = [executable, "-m", "pip", "--disable-pip-version-check", "install", "--no-input", "--no-cache-dir"]
        if current:
            command.append("--force-reinstall")
        if use_wheelhouse:
            command.extend(("--no-index", "--find-links", WHEELHOUSE, "--require-hashes", "-r", LINUX_LOCK))
        else:
            command.extend(("-r", MANIFEST))
        subprocess.run(command, env=env, check=True)
        subprocess.run([executable, "-m", "pip", "check"], check=True)
        subprocess.run([executable, "-c", VERIFY], check=True)
        receipt.write_text(signature, encoding="ascii")
    return executable


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("web", "api", "cli", "check", "mine", "ezhit-full", "drfp"), nargs="?", default="web")
    parser.add_argument("options", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    legacy_drfp = args.options[:1] == ["build"] or any(
        option in {"--index", "--live-uniprot"} or option.startswith("--index=") for option in args.options)
    commands = {
        "web": ["-m", "streamlit", "run", str(ROOT / "app.py"), "--server.address", "127.0.0.1"],
        "api": ["-m", "uvicorn", "enzyme_miner.api:app", "--host", "127.0.0.1", "--port", "8765"],
        "cli": ["-m", "enzyme_miner"],
        "mine": ["-m", "enzyme_miner.multichannel"],
        "ezhit-full": ["-m", "enzyme_miner.ezhit_full"],
        "drfp": ["-m", "enzyme_miner.drfp_index" if legacy_drfp else "enzyme_miner.drfp_catalogue"],
        "check": ["-m", "enzyme_miner.multichannel", "--check-runtime"],
    }
    try:
        return subprocess.run([managed_python(), *commands[args.mode], *args.options], cwd=ROOT).returncode
    except (OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Agent runtime setup failed: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
