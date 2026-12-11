"""Read and atomically write the JSON artifacts shared by Table 2 runners."""

import gzip
import json


def read(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return json.load(handle)
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, obj):
    pending = path.with_name(path.name + ".tmp")
    if path.suffix == ".gz":
        with gzip.open(pending, "wt", encoding="utf-8") as handle:
            json.dump(obj, handle)
    else:
        pending.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    pending.replace(path)
