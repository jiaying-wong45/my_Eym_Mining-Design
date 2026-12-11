"""Restore byte-identical data omitted from the release ZIP using the original archives."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
from tempfile import NamedTemporaryFile
from zipfile import ZipFile


def restore(root):
    index = root / "TABLE2_DATA_INDEX.json"
    if not index.is_file():
        return
    entries = json.loads(index.read_text(encoding="utf-8"))["already_in_existing_zips"]
    archives = {}
    missing = set()
    with ExitStack() as stack:
        for row in entries:
            relative = PurePosixPath(row["path"])
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError(f"Unsafe data index path: {relative}")
            target = root / relative
            if not target.resolve().is_relative_to(root):
                raise ValueError(f"Data index resolves outside the project: {relative}")
            if target.exists():
                continue
            source = root / Path(row["archive"]).name
            if not source.is_file():
                missing.add(source.name)
                continue
            if source not in archives:
                archives[source] = stack.enter_context(ZipFile(source))
            target.parent.mkdir(parents=True, exist_ok=True)
            member = archives[source].getinfo(row["member"])
            with archives[source].open(member) as payload, NamedTemporaryFile(dir=target.parent, delete=False) as temp:
                checksum = sha256()
                while block := payload.read(4 * 1024 * 1024):
                    checksum.update(block)
                    temp.write(block)
            pending = Path(temp.name)
            if checksum.hexdigest() != row["sha256"]:
                pending.unlink()
                raise ValueError(f"Original archive member differs from the release index: {row['member']}")
            pending.chmod((member.external_attr >> 16) & 0o777 or 0o644)
            pending.replace(target)
    if missing:
        print("Original archives needed to restore omitted data: " + ", ".join(sorted(missing)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project_root", type=Path)
    args = parser.parse_args()
    restore(args.project_root.resolve())


if __name__ == "__main__":
    main()
