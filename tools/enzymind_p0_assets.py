"""Stage only exact P0 inputs from the user's read-only EnzLoop split archives."""
import argparse
import io
import shutil
import tarfile
from pathlib import Path

from enzyme_miner.enzymind_p0_panels import fixed_panels
from enzyme_miner.sources import digest, write_json
from tools.enzymind_catpred_worker import CHECKPOINT_SHA, ESM_ASSETS
from tools.enzymind_ezspec_worker import FEATURE_FILES


class SplitArchive(io.RawIOBase):
    def __init__(self, paths):
        self.paths = iter(paths)
        self.current = None

    def readable(self):
        return True

    def readinto(self, buffer):
        while True:
            if self.current is None:
                path = next(self.paths, None)
                if path is None:
                    return 0
                self.current = path.open("rb")
            size = self.current.readinto(buffer)
            if size:
                return size
            self.current.close()
            self.current = None

    def close(self):
        if self.current is not None:
            self.current.close()
        super().close()


def extract(archive_dir, pattern, detect, ready):
    parts = sorted(archive_dir.glob(pattern))
    if not parts:
        raise FileNotFoundError(pattern)
    with SplitArchive(parts) as reader, tarfile.open(fileobj=reader, mode="r|gz", bufsize=1024 * 1024) as tar:
        for member in tar:
            if ready():
                break
            if not member.isfile() or (path := detect(member.name)) is None:
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            if not path.exists():
                with tar.extractfile(member) as source, path.open("wb") as output:
                    shutil.copyfileobj(source, output, length=1024 * 1024)
                print(f"Prepared {member.name}: {member.size:,} bytes", flush=True)


def catpred(archives, output):
    source = output / "CatPred-1.0.1.zip"
    checkpoint = output / "kcat-seed0-model0.pt"

    def match(name):
        if name.endswith("/source/CatPred-1.0.1.zip"):
            return source
        if "/kcat/seed0/fold_0/model_0/" in name and name.endswith("/model.pt"):
            return checkpoint
        return None

    if not (source.is_file() and checkpoint.is_file()):
        extract(archives, "*03-08_CatPred*.part*", match, lambda: source.is_file() and checkpoint.is_file())
    if not checkpoint.is_file() or digest(checkpoint) != CHECKPOINT_SHA:
        raise ValueError("The original CatPred seed0 fold0 checkpoint is unavailable or differs")


def embeddings(archives, output):
    sequences = {row["sequence_id"] for panel in fixed_panels().values() for row in panel["candidates"]}
    names = {f"seqhash_{key[:20]}.pdb.pt": key for key in sequences}
    if len(names) != len(sequences):
        raise ValueError("CatPred ESM cache name collision")
    proof = {}

    def select(name):
        if not name.startswith("cache/catpred/external_v4/072891b96d69bc4272f01b818d9a09f0477f718e9c4561301b1a0bf5c084a388/esm/proteins/"):
            return None
        leaf = Path(name).name
        if leaf not in names:
            return None
        path = output / leaf
        proof[names[leaf]] = {"archive_member": name, "path": leaf}
        return path

    extract(archives, "*04-external_v4*.part*", select, lambda: len(proof) == len(names))
    for row in proof.values():
        row["sha256"] = digest(output / row["path"])
    write_json(output / "manifest.json", proof)
    print(f"Sequence-scoped CatPred inputs: {len(proof)}/{len(names)}", flush=True)


def esm2(archives, output):
    paths = {name: output / "hub/checkpoints" / name for name in ESM_ASSETS}
    extract(archives, "*04-pretrained*.part*", lambda name: paths.get(Path(name).name),
            lambda: all(path.is_file() for path in paths.values()))
    for name, path in paths.items():
        if not path.is_file() or digest(path) != ESM_ASSETS[name]:
            raise ValueError(f"CatPred's pinned native feature resource is unavailable: {name}")


def ezspecificity(archives, output):
    weights = "source/saved_model/model/run_0/models/best-checkpoint.ckpt"
    config = "source/saved_model/model/run_0/complete-full-random-all-0-complex.yml"
    datasets = ("A00", "A03")
    files = {"Enzymes.csv", "Substrates.csv", "testing_datas.csv", "prepare.json", "high_quality_id.txt", *FEATURE_FILES}
    source_complete = False

    def select(name):
        nonlocal source_complete
        name = name.partition("/04_EZSpecificity/")[2]
        if name.startswith("training/"):
            source_complete = True
        if name in {weights, config} or (name.startswith("source/src/") and Path(name).suffix in {".py", ".yml", ".yaml", ".ipynb"}):
            return output / name
        data = name.partition("results/external_v4/")[2]
        group, _, path = data.partition("/")
        if group in datasets and (path in files or path.startswith(("Structure/complex/", "Structure/str_tmp_data/pocket/",
                                                                    "Structure/str_tmp_data/ligand/"))):
            return output / data
        return None

    extract(archives, "*03-04_EZSpecificity*.part*", select,
            lambda: bool(source_complete
                         and (output / weights).is_file() and (output / config).is_file()
                         and (output / "source/src/main_testing.py").is_file()))
    base_hash = "58fa7296882a6e32d571aad6c0549c2651edc279b36f68a8b3a87e9ac3d57937"
    if digest(output / weights) != base_hash:
        raise ValueError("The extracted EZSpecificity base checkpoint does not match Zenodo v6")
    for group in datasets:
        directory = output / group
        write_json(directory / "prepared_inputs.json", {"files": {name: digest(directory / name) for name in sorted(files)}})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument("stage", choices=("catpred", "embeddings", "esm2", "ezspecificity"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    {"catpred": catpred, "embeddings": embeddings, "esm2": esm2, "ezspecificity": ezspecificity}[args.stage](args.archives, args.output)


if __name__ == "__main__":
    main()
