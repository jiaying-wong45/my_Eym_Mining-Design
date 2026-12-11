from contextlib import closing
import os
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner.mining_structure_review import CACHE_SCHEMA, directed_reaction, review_structure


class StructureReviewTests(unittest.TestCase):
    def test_exact_directed_evidence_and_coverage_control_the_decision(self):
        reaction = "CCOC(C)=O.O>>CC(=O)O.CCO"
        canonical = directed_reaction(reaction)
        ranking = {"status": "complete", "ranking": [
            {"sequence_id": "a", "accession": "A", "rank": 1},
            {"sequence_id": "b", "accession": "B", "rank": 2},
        ]}
        with TemporaryDirectory() as folder:
            path = Path(folder) / "scores.sqlite"
            with closing(sqlite3.connect(path)) as db, patch.dict(os.environ, {"ENZYME_MINER_CAGE_CACHE": str(path)}):
                db.execute(f"PRAGMA user_version = {CACHE_SCHEMA}")
                db.execute("CREATE TABLE scores (reaction TEXT, sequence_id TEXT, score REAL)")
                db.execute("INSERT INTO scores VALUES (?, 'b', 0.8)", (canonical,))
                db.commit()
                partial = review_structure(reaction, ranking)
                self.assertEqual((partial["action"], partial["scored_count"]), ("review", 1))
                self.assertEqual(partial["ranking"][0]["r7_rank"], 2)
                reverse = review_structure("CC(=O)O.CCO>>CCOC(C)=O.O", ranking)
                self.assertEqual(reverse["reason"], "no_exact_structure_scores")
                self.assertEqual(review_structure("O>>O", ranking)["reason"], "missing_directed_reaction")

                db.execute("INSERT INTO scores VALUES (?, 'a', 0.7)", (canonical,))
                db.commit()
                disagreement = review_structure(reaction, ranking)
                self.assertEqual(disagreement["action"], "compare")
                self.assertEqual(disagreement["first_choices"], {"r7": ["A"], "enzymecage": ["B"]})

                db.execute("UPDATE scores SET score = 0.9 WHERE sequence_id = 'a'")
                db.commit()
                self.assertEqual(review_structure(reaction, ranking)["action"], "corroborate")
                self.assertEqual(review_structure(reaction, {**ranking, "status": "partial"})["reason"], "incomplete_r7")
