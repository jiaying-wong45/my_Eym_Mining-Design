import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

from enzyme_miner import history


class HistoryTests(unittest.TestCase):
    def test_revised_reaction_is_shown_in_history_without_losing_original_submission(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(history, "HISTORY_DB", Path(directory) / "history.sqlite3"):
            original = "谷氨酸 → 谷氨酰胺"
            revised = "L-glutamate + ammonia + ATP -> L-glutamine + ADP + phosphate"
            run = history.save_search("one", {"request": original}, started=datetime.now(history.SHANGHAI))
            history.update_search_options(run, {"request": revised, "pending_reactions": []})
            self.assertEqual(history.list_searches("one")[0]["request"], revised)
            with history.history_connection() as connection:
                self.assertEqual(connection.execute("SELECT request FROM search_runs WHERE id = ?", (run,)).fetchone()[0],
                                 original)

    def test_prediction_checkpoint_is_replaced_only_when_result_is_saved(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(history, "HISTORY_DB", Path(directory) / "history.sqlite3"):
            options = {"request": "test reaction"}
            pending = {**options, "pending_prediction": [], "prediction_checkpoint": {"result": {}}}
            run = history.save_search("one", options, started=datetime.now(history.SHANGHAI))
            history.update_search_options(run, pending)
            self.assertEqual(history.list_searches("one")[0]["status"], "awaiting_prediction")
            with self.assertRaises(ValueError):
                history.finish_search(run, result={"invalid": float("nan")}, options=options)
            self.assertEqual(history.load_search("one", run)["options"], pending)
            result = {"combination_ranking": {"count": 1}}
            history.finish_search(run, result=result, options=options)
            self.assertEqual(history.load_search("one", run), {"options": options, "error": None, "result": result})

    def test_all_attempts_are_saved_with_their_outcome(self):
        with tempfile.TemporaryDirectory() as directory:
            database = Path(directory) / "history.sqlite3"
            with patch.object(history, "HISTORY_DB", database):
                options = {"request": "test reaction"}
                started = datetime(2026, 11, 27, tzinfo=history.SHANGHAI)
                partial = {"combination_ranking": {"count": 0}, "candidate_pool": {"a": [{}]}}
                success = {"combination_ranking": {"count": 1}, "candidate_pool": {"a": [{}]}}
                empty = {"combination_ranking": {"count": 0}, "candidate_pool": {"a": []}}
                with history.history_connection() as connection:
                    connection.execute("""
                        INSERT INTO search_runs (username, run_date, daily_number, created_at, request, options, error)
                        VALUES ('one', '2026-11-27', 1, '2026-11-27T00:00:00+08:00', 'legacy', '{}', NULL),
                               ('one', '2026-11-27', 2, '2026-11-27T00:00:00+08:00', 'legacy', '{}', 'failure')
                    """)
                interrupted = history.save_search("one", options, started=started)
                history.finish_search(interrupted, error=history.INTERRUPTED)
                history.save_search("one", options, started=started, result=empty)
                history.save_search("one", options, started=started, result=partial)
                run = history.save_search("one", options, started=started)
                self.assertEqual(history.load_search("one", run), {"options": options, "error": None, "result": None})
                history.finish_search(run, result=success)
                history.finish_search(run, error="would replace the completed result")
                history.save_search("two", options, started=started, result=success)
                records = history.list_searches("one")
                self.assertEqual([record["daily_number"] for record in records], [6, 5, 4, 3, 2, 1])
                self.assertEqual([record["status"] for record in records],
                                 ["completed", "partial", "empty", "interrupted", "failed", "unsaved"])
                self.assertEqual(history.load_search("one", records[0]["id"])["result"], success)
                self.assertEqual(history.load_search("one", records[1]["id"])["result"], partial)
                self.assertEqual(history.load_search("one", records[2]["id"])["result"], empty)
                self.assertIsNone(history.load_search("one", 1)["result"])
                self.assertEqual(history.load_search("one", 2)["error"], "failure")
                self.assertIsNone(history.load_search("two", records[0]["id"]))
                with history.history_connection() as connection:
                    self.assertEqual(connection.execute("SELECT count(*) FROM search_runs").fetchone()[0], 7)

    def test_concurrent_submissions_get_unique_daily_numbers(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(history, "HISTORY_DB", Path(directory) / "history.sqlite3"):
            started = datetime(2026, 11, 27, tzinfo=history.SHANGHAI)

            def search(index):
                run = history.save_search("same user", {"request": f"reaction {index}"}, started=started)
                history.finish_search(run, error="failure")
                return run

            with ThreadPoolExecutor(max_workers=4) as pool:
                ids = list(pool.map(search, range(8)))
            records = history.list_searches("same user")
            self.assertEqual(len(set(ids)), 8)
            self.assertEqual([record["daily_number"] for record in records], list(range(8, 0, -1)))
            self.assertTrue(all(record["status"] == "failed" for record in records))
