"""Publish completed CPU and CCI job results to the project's GitHub branch."""

from hashlib import file_digest
import json
import os
from pathlib import Path, PurePosixPath
import subprocess
from tempfile import TemporaryDirectory


ORIGIN = "https://github.com/jiaying-wong45/my_Eym_Mining-Design.git"
AUTHORIZED_ORIGINS = {
    ORIGIN,
    ORIGIN.removesuffix(".git"),
    "git@github.com:jiaying-wong45/my_Eym_Mining-Design.git",
}
BRANCH = "refs/heads/main"
ATTRIBUTES = b"* -text -filter !working-tree-encoding\n"


def git(repo, *args, data=None, env=None, proxy=None, allow_unset=False):
    command = ["git", "-c", f"safe.directory={repo.as_posix()}", "-c", "core.fsmonitor=false",
               "-c", "core.longpaths=true"]
    if proxy is not None:
        command.extend(("-c", f"http.proxy={proxy}"))
    try:
        result = subprocess.run([*command, *args], cwd=repo, input=data, capture_output=True, env=env, timeout=300)
    except subprocess.TimeoutExpired:
        raise OSError(f"git {args[0]} timed out") from None
    if allow_unset and result.returncode == 1:
        return None
    if result.returncode:
        raise OSError(f"git {args[0]}: {result.stderr.decode('utf-8', 'replace').strip()}")
    return result.stdout.decode("utf-8", "replace").strip()


def relative_path(raw):
    path = PurePosixPath(raw)
    if (not path.parts or path.is_absolute() or ".." in path.parts
            or any(part.startswith(".") for part in path.parts)
            or any(character in raw for character in ("\\", ":", "\n", "\r", "\t", "\0"))):
        raise ValueError(f"Invalid publication path: {raw}")
    return path


def output_files(folder, selected):
    if selected is None:
        paths = sorted(path.relative_to(folder).as_posix() for path in folder.rglob("*") if path.is_file())
        selected = [
            name for name in paths
            if not any(part.startswith(".") or part.casefold() in {"credentials", "secrets"}
                       for part in PurePosixPath(name).parts)
            and not name.casefold().endswith((".lock", "-wal", "-shm", ".tmp", ".part", ".pem", ".key"))
            and PurePosixPath(name).name.casefold() not in {"id_rsa", "id_ed25519", "authorized_keys"}
        ]
    if not selected:
        raise ValueError("There are no completed result files to publish")
    files = {}
    for name in selected:
        path = relative_path(name)
        source = folder.joinpath(*path.parts)
        if source.is_symlink() or not source.resolve().is_relative_to(folder) or not source.is_file():
            raise ValueError(f"Publication file is missing or outside the result directory: {name}")
        files[path.as_posix()] = source
    return files


def publish_results(root, target, folder, task, options, *, authorized_origins=AUTHORIZED_ORIGINS):
    source_repo = (root / "github_publish" / "my_Eym_Mining-Design").resolve()
    origin = git(source_repo, "remote", "get-url", "origin")
    if origin not in authorized_origins:
        raise ValueError("The publication checkout's origin does not match the authorized GitHub repository")
    proxy = (git(source_repo, "config", "--get", "remote.origin.proxy", allow_unset=True)
             if origin.startswith("https://") else None)
    destination = relative_path(options.get("directory", f"results/runs/{task}"))
    if len(destination.parts) < 2 or destination.parts[0] != "results":
        raise ValueError("The publication directory must be inside results/")
    target = target.resolve()
    files = output_files(target, options.get("files"))
    status_path = target / "status.json"
    if status_path.is_file():
        status = json.loads(status_path.read_text(encoding="utf-8"))
        if isinstance(status, dict) and status.get("complete") is False:
            raise ValueError("The result's status.json still marks the task incomplete")
        if isinstance(status, dict):
            for name, checksum in status.get("files_sha256", {}).items():
                path = target.joinpath(*relative_path(name).parts).resolve()
                if not path.is_relative_to(target):
                    raise ValueError(f"Integrity manifest path is outside the result directory: {name}")
                with path.open("rb") as stream:
                    if file_digest(stream, "sha256").hexdigest() != checksum:
                        raise ValueError(f"Result checksum mismatch: {name}")

    env = {**os.environ, "GIT_TERMINAL_PROMPT": "0"}
    with TemporaryDirectory(prefix="publish-", dir=folder.parent) as temp:
        clone = Path(temp) / "repo"
        clone_args = ("clone", "--quiet", "--no-checkout", "--single-branch", "--no-tags",
                      "--branch", "main", "--depth", "1", "--reference-if-able", str(source_repo), "--", origin)
        try:
            git(folder, *clone_args, str(clone), env=env, proxy=proxy)
        except OSError as error:
            if not proxy or not any(reason in str(error).casefold() for reason in (
                "connection", "timed out", "failed to connect", "could not resolve", "empty reply", "early eof",
            )):
                raise
            clone = Path(temp) / "direct"
            proxy = ""
            git(folder, *clone_args, str(clone), env=env, proxy=proxy)
        base = git(clone, "rev-parse", "HEAD")
        tree_before = git(clone, "rev-parse", "HEAD^{tree}")
        git(clone, "read-tree", base)
        entries = []
        for name, source in files.items():
            oid = git(clone, "hash-object", "-w", "--no-filters", "--", str(source))
            entries.append(f"100644 {oid}\t{destination}/{name}\0")
        attrs = git(clone, "hash-object", "-w", "--stdin", data=ATTRIBUTES)
        entries.append(f"100644 {attrs}\t{destination}/.gitattributes\0")
        git(clone, "update-index", "-z", "--index-info", data="".join(entries).encode("utf-8"))
        tree = git(clone, "write-tree")
        commit = base
        if tree != tree_before:
            name = git(source_repo, "config", "--get", "user.name")
            email = git(source_repo, "config", "--get", "user.email")
            commit = git(clone, "-c", f"user.name={name}", "-c", f"user.email={email}",
                         "commit-tree", tree, "-p", base, "-m", f"Publish verified project results {task[:12]}")
            git(clone, "push", "origin", f"{commit}:{BRANCH}", env=env, proxy=proxy)
        observed = git(clone, "ls-remote", "--exit-code", "origin", BRANCH, env=env, proxy=proxy).split()[0]
        if observed != commit:
            raise OSError("The GitHub branch moved during publication. Rerun to verify against the latest branch.")
    return {"commit": commit, "directory": destination.as_posix(),
            "url": f"{ORIGIN.removesuffix('.git')}/tree/{commit}/{destination}"}
