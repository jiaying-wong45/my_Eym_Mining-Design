"""Small, verified checkpoints within one analysis workspace."""

import json
from hashlib import sha256

from .sources import digest, write_json


def input_signature(value):
    return sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


class Checkpoints:
    def __init__(self, directory):
        self.directory = directory

    def section(self, name):
        return Checkpoints(self.directory / name)

    def load(self, name, *, identity=None):
        path = self.directory / f"{name}.json"
        try:
            receipt = json.loads(path.with_suffix(".sha256.json").read_text(encoding="utf-8"))
            if receipt["identity"] == identity and digest(path) == receipt["sha256"]:
                return json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError, KeyError, TypeError):
            pass
        return None

    def save(self, name, value, *, identity=None):
        path = self.directory / f"{name}.json"
        write_json(path, value)
        write_json(path.with_suffix(".sha256.json"), {"identity": identity, "sha256": digest(path)})
        return value

    def reuse(self, name, calculate, *, identity=None):
        if (saved := self.load(name, identity=identity)) is not None:
            return saved
        return self.save(name, calculate(), identity=identity)
