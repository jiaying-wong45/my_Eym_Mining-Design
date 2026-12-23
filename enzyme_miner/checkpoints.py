"""Small, verified checkpoints within one analysis workspace."""

import json
import os
from hashlib import sha256
from pathlib import Path

from .sources import digest, write_json


def input_signature(value):
    return sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def windows_extended_path(path):
    if os.name != "nt":
        return path
    absolute = os.path.abspath(path)
    if absolute.startswith(("\\\\?\\", "\\\\.\\")):
        return Path(absolute)
    if absolute.startswith("\\\\"):
        return Path("\\\\?\\UNC\\" + absolute[2:])
    return Path("\\\\?\\" + absolute)


class Checkpoints:
    def __init__(self, directory):
        self.directory = directory

    def section(self, name):
        return Checkpoints(self.directory / name)

    def _path(self, name):
        return windows_extended_path(self.directory / f"{name}.json")

    def load(self, name, *, identity=None):
        path = self._path(name)
        try:
            receipt = json.loads(path.with_suffix(".sha256.json").read_text(encoding="utf-8"))
            if receipt["identity"] == identity and digest(path) == receipt["sha256"]:
                return json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError, KeyError, TypeError):
            pass
        return None

    def save(self, name, value, *, identity=None):
        path = self._path(name)
        write_json(path, value)
        write_json(path.with_suffix(".sha256.json"), {"identity": identity, "sha256": digest(path)})
        return value

    def reuse(self, name, calculate, *, identity=None):
        if (saved := self.load(name, identity=identity)) is not None:
            return saved
        return self.save(name, calculate(), identity=identity)
