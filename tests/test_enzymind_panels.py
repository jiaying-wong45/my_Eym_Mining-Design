import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from enzyme_miner.enzymind_panels import A03_GROUPS, LI_RESULTS, MODELS, _a03


class A03IdentityTests(unittest.TestCase):
    def fixture(self, root):
        folder = root / LI_RESULTS
        folder.mkdir(parents=True)
        observations = []
        binary, continuous = [], []
        for group, query in A03_GROUPS.items():
            for index in range(25):
                accession = f"A{index:03}"
                full = hashlib.sha256(accession.encode()).hexdigest()
                label = str(index % 2)
                numeric = str(index / 2)
                observations.append({
                    "workbook_column": group + 3, "assay_id": query, "accession": accession,
                    "sequence_sha256": full, "goldman_binary": label, "original_activity": numeric,
                })
                # EnzyMind's embedded number identifies an observation, rather than an assay group.
                sample = f"A03:{(index + 1) * 18 + group}:{accession}"
                identity = {"group": str(group), "sequence_hash": full[:20]}
                binary.append({
                    **dict.fromkeys(MODELS, "0.5"), **identity, "subtask": "binary_activity",
                    "sample_id": sample + ":bin", "label_binary": label,
                })
                continuous.append({
                    **identity, "subtask": "continuous_activity", "sample_id": sample + ":cont",
                    "label_continuous": numeric,
                })
        source = folder / "source_assays.csv"
        with source.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(observations[0]))
            writer.writeheader()
            writer.writerows(observations)
        receipt = {"observation_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                   "assays": {query: {"rhea": group} for group, query in A03_GROUPS.items()}}
        (folder / "input_receipt.json").write_text(json.dumps(receipt), encoding="utf-8")
        return binary, continuous

    def test_match_uses_group_accession_and_sequence(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            binary, continuous = self.fixture(root)
            panels, _ = _a03(binary[::-1], continuous[:: -1], root)
            self.assertEqual({p["query_id"]: len(p["candidates"]) for p in panels},
                             {query: 25 for query in A03_GROUPS.values()})
            self.assertEqual({c["sample_id"] for p in panels for c in p["candidates"]},
                             {r["sample_id"] for r in binary})

    def test_failed_sequence_crosswalk_is_rejected(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            binary, continuous = self.fixture(root)
            original = binary[0]["sequence_hash"]
            inverse = "0" if original.startswith("1") else "1"
            binary[0]["sequence_hash"] = continuous[0]["sequence_hash"] = inverse + original[1:]
            with self.assertRaisesRegex(ValueError, "Sequence identity mismatch"):
                _a03(binary, continuous, root)


if __name__ == "__main__":
    unittest.main()
