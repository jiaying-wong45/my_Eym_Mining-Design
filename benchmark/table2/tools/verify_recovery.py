"""Verify all extracted recovery-bundle files against the release inventory."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path


def verify(root):
    inventory = json.loads((root / "TABLE2_DATA_INDEX.json").read_text(encoding="utf-8"))
    groups = ("files", "embedded_original_archives", "already_in_existing_zips")
    entries = [row for group in groups for row in inventory[group]]
    seen = set()
    for index, row in enumerate(entries, 1):
        path = root / row["path"]
        if path in seen or not path.resolve().is_relative_to(root):
            raise ValueError(f"Invalid recovery path: {row['path']}")
        seen.add(path)
        if not path.is_file() or ("size" in row and path.stat().st_size != row["size"]):
            raise ValueError(f"Missing or size mismatch: {row['path']}")
        with path.open("rb") as handle:
            if file_digest(handle, "sha256").hexdigest() != row["sha256"]:
                raise ValueError(f"SHA-256 mismatch: {row['path']}")
        if index % 1000 == 0:
            print(f"Verified {index}/{len(entries)} restored files", flush=True)
    print(f"Verified {len(seen)} restored files including all embedded archives", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path.cwd())
    verify(parser.parse_args().root.resolve())
