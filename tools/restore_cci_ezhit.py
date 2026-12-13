"""Restore the pinned EzHit runtime on persistent CCI storage and validate it on CUDA."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import NamedTemporaryFile, TemporaryDirectory

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.ezhit_full_worker import exclusive, read_library
from enzyme_miner.mining_ezhit_cache import reuse_full_scores
from enzyme_miner.screening_assets import ASSETS, verify_assets
from enzyme_miner.sources import digest, write_json


ARCHIVE_DIGESTS = {
    "prott5-inputs.tar.gz": "01c687117869e955303fb438c06f8e4ea9511ccd65358642c9fbd97d43481def",
    "requirements-linux.txt": "87e23c51f214e7b0e1b6e53f921046e2c0fe5233cf0446abad0e2d91e8222a82",
    "wheelhouse/SHA256SUMS": "82e69bf070845f25a2a49119f5690ca1451df8248b06d72de3a477e7931fd33a",
}
WEB_PROGRESS = "CCI_PROGRESS_FILE"


def restore_model(archive, model):
    with tarfile.open(archive / "prott5-inputs.tar.gz", "r:gz") as bundle:
        for asset in ASSETS:
            destination = model / asset.name
            if destination.exists() or destination.is_symlink():
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            if asset.name == "prott5/pytorch_model.bin":
                destination.symlink_to(archive / "pytorch_model.bin")
                continue
            member = bundle.getmember(f"data/tools/ezhit/{asset.name}")
            if not member.isfile():
                raise ValueError(f"Unexpected archive entry type for {asset.name}")
            with bundle.extractfile(member) as source, NamedTemporaryFile(dir=destination.parent, delete=False) as target:
                temporary = Path(target.name)
                try:
                    shutil.copyfileobj(source, target)
                    target.close()
                    if digest(temporary) != asset.sha256:
                        raise ValueError(f"Invalid EzHit asset in saved archive: {asset.name}")
                    temporary.replace(destination)
                finally:
                    temporary.unlink(missing_ok=True)
    verify_assets(model)


def install_environment(archive, env_path):
    python = env_path / "bin" / "python"
    if not python.is_file():
        subprocess.run([sys.executable, "-m", "venv", "--without-pip", env_path], check=True)
    with TemporaryDirectory(dir=env_path.parent, prefix="wheelhouse-") as staging:
        print("Staging and verifying the existing Linux wheels on the CCI node", flush=True)
        wheels = Path(staging) / "wheelhouse"
        shutil.copytree(archive / "wheelhouse", wheels)
        subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=wheels, check=True)
        pip = [sys.executable, "-m", "pip", "--python", python]
        subprocess.run([*pip, "install", "--no-cache-dir", "--no-index", "--no-compile", "--find-links", wheels,
                        "-r", archive / "requirements-linux.txt"], check=True)
        subprocess.run([*pip, "check"], check=True)


def restore_environment(archive, runtime):
    python = runtime / "python"
    launcher = Path(__file__).with_name("cci_ezhit_python.sh")
    if not python.is_file() or digest(python) != digest(launcher):
        staging = python.with_suffix(".tmp")
        shutil.copyfile(launcher, staging)
        staging.chmod(0o700)
        staging.replace(python)

    receipt = runtime / "environment.sha256"
    bundle = runtime / "environment.tar.gz"
    if not (receipt.is_file() and bundle.is_file()):
        cache = Path("/tmp") / f"cci-ezhit-{sha256(os.fsencode(runtime)).hexdigest()}"
        cache.mkdir(mode=0o700, exist_ok=True)
        install_environment(archive, cache / "env")
        print("Saving the verified-offline environment archive on persistent CCI storage", flush=True)
        staging = bundle.with_suffix(".tmp")
        subprocess.run(["tar", "-I", "gzip -1", "-cf", staging, "-C", cache, "env"], check=True)
        staging.replace(bundle)
        marker = receipt.with_suffix(".tmp")
        marker.write_text(f"{digest(bundle)}  {bundle.name}\n", encoding="ascii")
        marker.replace(receipt)
        # Force the CUDA acceptance run through the same restore path a new container uses.
        with TemporaryDirectory(dir=cache, prefix="built-env-") as preserved:
            (cache / "env").rename(Path(preserved) / "env")
            subprocess.run([python, "-V"], check=True)

    subprocess.run([python, "-c", """
import drfp, pandas, psutil, rdkit, sentencepiece, torch, transformers
if torch.cuda.device_count() != 1:
    raise RuntimeError('EzHit expects exactly one CUDA GPU')
if str(torch.__version__).split('+', 1)[0] != '2.15.0' or transformers.__version__ != '4.57.6':
    raise RuntimeError('Installed packages differ from the pinned EzHit release')
a = torch.ones((128, 128), device='cuda:0')
if (a @ a)[0, 0].item() != 128.0:
    raise RuntimeError('CUDA smoke test failed')
print(f'CUDA ready: {torch.cuda.get_device_name(0)}')
"""], check=True)
    return python


def restore_and_score(args):
    if sys.version_info[:2] != (3, 12):
        raise ValueError("The existing CCI EzHit wheelhouse requires Python 3.12")
    archive, runtime = args.archive.resolve(), args.runtime.resolve()
    output = args.output.resolve()
    library, library_sha = read_library(args.library)
    query, = read_json(args.queries)
    if progress := os.environ.get(WEB_PROGRESS):
        write_json(Path(progress), {"completed": 0, "total": len(library["proteins"]),
                                    "message": "正在恢复 CCI 持久运行环境"})
    for name, expected in ARCHIVE_DIGESTS.items():
        if digest(archive / name) != expected:
            raise ValueError(f"Archived EzHit input checksum mismatch: {name}")

    runtime.mkdir(parents=True, exist_ok=True, mode=0o700)
    model, weight_cache = runtime / "model", runtime / "fp32"
    with exclusive(runtime / "restore.lock"):
        python = restore_environment(archive, runtime)
        print("Restoring the pinned EzHit model from persistent storage", flush=True)
        restore_model(archive, model)
        command = [python, "-u", "-m", "enzyme_miner.ezhit_full_worker", "--device", "cuda:0",
                   "--threads", "8", "--max-tokens", "3000", "--library", args.library,
                   "--query-file", args.queries, "--model", model, "--weight-cache", weight_cache,
                   "--dependencies", "unused", "--output", output, "--seal", "--agent-contract"]
        subprocess.run(command, check=True)

    status = read_json(output / "status.json")
    if not status["complete"] or status["pending"] or status["failed"] or status["config"]["device"] != "cuda:0":
        raise ValueError("CCI EzHit validation did not finish on CUDA with full input coverage")
    result = reuse_full_scores(library, query, output, output, {}, args.minimum,
                               expected_library_hash=library_sha, require_feature_versions=True)
    if not result["complete"] or not result["candidates"]:
        raise ValueError("CCI EzHit validation did not return verified candidates above the cutoff")
    write_json(output / "runtime_profile.json", {"python": str(python), "model": str(model),
                                                 "weight_cache": str(weight_cache)})
    write_json(output / "acceptance.json", {
        "query": query["id"], "device": status["config"]["device"], "scored": result["evaluated"],
        "failed": status["failed"], "minimum_probability": args.minimum, "library_sha256": library_sha,
        "scores_sha256": result["scores_sha256"], "runtime_storage": "CCI persistent file storage",
        "candidates": [{"accession": row["accession"], "probability": row["evidence"]["probability"]}
                       for row in result["candidates"]],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("archive", "runtime", "library", "queries", "output"):
        parser.add_argument(f"--{option}", required=True, type=Path)
    parser.add_argument("--minimum", required=True, type=float)
    restore_and_score(parser.parse_args())


if __name__ == "__main__":
    main()
