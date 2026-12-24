"""Persist local workbench searches and their results by username."""

import json
import os
from pathlib import Path
import sqlite3
from contextlib import closing, contextmanager
from datetime import timedelta, timezone

from .sources import ROOT

HISTORY_DB = Path(os.environ.get("ENZYME_MINER_HISTORY_DB", ROOT / "results" / "search_history.sqlite3"))
SHANGHAI = timezone(timedelta(hours=8))
INTERRUPTED = "运行中断，未保存分析结果。"


@contextmanager
def history_connection():
    HISTORY_DB.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(HISTORY_DB, timeout=10)) as connection, connection:
        connection.row_factory = sqlite3.Row
        connection.execute("""
            CREATE TABLE IF NOT EXISTS search_runs (
                id INTEGER PRIMARY KEY,
                username TEXT NOT NULL,
                run_date TEXT NOT NULL,
                daily_number INTEGER NOT NULL,
                created_at TEXT NOT NULL,
                request TEXT NOT NULL,
                options TEXT NOT NULL,
                result TEXT,
                error TEXT,
                UNIQUE (username, run_date, daily_number)
            )
        """)
        yield connection


def confirmed_compound_aliases(username, updates=None):
    with history_connection() as connection:
        connection.execute("""
            CREATE TABLE IF NOT EXISTS compound_aliases (
                username TEXT NOT NULL,
                name TEXT NOT NULL,
                chebi INTEGER NOT NULL,
                PRIMARY KEY (username, name)
            )
        """)
        if updates:
            connection.executemany("""
                INSERT INTO compound_aliases (username, name, chebi) VALUES (?, ?, ?)
                ON CONFLICT(username, name) DO UPDATE SET chebi = excluded.chebi
            """, ((username, name, number) for name, number in updates.items()))
        return dict(connection.execute("SELECT name, chebi FROM compound_aliases WHERE username = ?", (username,)))


def save_search(username, options, *, started, result=None):
    started = started.astimezone(SHANGHAI)
    day = started.date().isoformat()
    payload = None if result is None else json.dumps(result, ensure_ascii=False, allow_nan=False)
    with history_connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        cursor = connection.execute("""
            INSERT INTO search_runs (username, run_date, daily_number, created_at, request, options, result)
            SELECT ?, ?, COALESCE(MAX(daily_number), 0) + 1, ?, ?, ?, ?
            FROM search_runs WHERE username = ? AND run_date = ?
        """, (username, day, started.isoformat(timespec="seconds"), options["request"],
              json.dumps(options, ensure_ascii=False, allow_nan=False), payload, username, day))
        return cursor.lastrowid


def update_search_options(run_id, options):
    payload = json.dumps(options, ensure_ascii=False, allow_nan=False)
    with history_connection() as connection:
        connection.execute("""
            UPDATE search_runs SET options = ?
            WHERE id = ? AND result IS NULL AND error IS NULL
        """, (payload, run_id))


def finish_search(run_id, *, result=None, error=None, options=None):
    if (result is None) == (error is None):
        raise ValueError("检索结束时须保存结果或错误信息。")
    payload = None if result is None else json.dumps(result, ensure_ascii=False, allow_nan=False)
    completed_options = None if options is None else json.dumps(options, ensure_ascii=False, allow_nan=False)
    with history_connection() as connection:
        connection.execute("""
            UPDATE search_runs SET result = ?, error = ?, options = COALESCE(?, options)
            WHERE id = ? AND result IS NULL AND error IS NULL
        """, (payload, error, completed_options, run_id))


def update_saved_result(username, run_id, previous, result):
    with history_connection() as connection:
        updated = connection.execute("""
            UPDATE search_runs SET result = ? WHERE username = ? AND id = ? AND result = ? AND error IS NULL
        """, (json.dumps(result, ensure_ascii=False, allow_nan=False), username, run_id,
              json.dumps(previous, ensure_ascii=False, allow_nan=False)))
        if updated.rowcount != 1:
            raise ValueError("已保存的任务结果发生变化，请重新打开结果后重试。")


def list_searches(username):
    with history_connection() as connection:
        rows = connection.execute("""
            SELECT id, run_date, created_at, COALESCE(json_extract(options, '$.request'), request) AS request, daily_number,
                   CASE WHEN error = ? THEN 'interrupted'
                        WHEN error IS NOT NULL THEN 'failed'
                        WHEN result IS NULL AND json_type(options, '$.pending_reactions') = 'array'
                             THEN 'awaiting_reactions'
                        WHEN result IS NULL AND json_type(options, '$.pending_literature') = 'array'
                             THEN 'awaiting_literature'
                        WHEN result IS NULL AND json_type(options, '$.pending_prediction') = 'array'
                             THEN 'awaiting_prediction'
                        WHEN result IS NULL THEN 'unsaved'
                        WHEN json_extract(result, '$.multichannel.complete') = 1 THEN 'completed'
                        WHEN json_extract(result, '$.combination_ranking.count') > 0 THEN 'completed'
                        WHEN EXISTS (
                            SELECT 1 FROM json_each(search_runs.result, '$.candidate_pool')
                            WHERE json_array_length(value) > 0
                        ) THEN 'partial'
                        ELSE 'empty' END AS status
            FROM search_runs
            WHERE username = ?
            ORDER BY run_date DESC, daily_number DESC
        """, (INTERRUPTED, username))
        return [dict(row) for row in rows]


def load_search(username, run_id):
    with history_connection() as connection:
        row = connection.execute("""
            SELECT options, result, error FROM search_runs
            WHERE username = ? AND id = ?
        """, (username, run_id)).fetchone()
    if row is None:
        return None
    return {"options": json.loads(row["options"]), "error": row["error"],
            "result": None if row["result"] is None else json.loads(row["result"])}


def recent_search_ids(username, *, limit=50):
    with history_connection() as connection:
        return [row[0] for row in connection.execute("""
            SELECT id FROM search_runs WHERE username = ? ORDER BY id DESC LIMIT ?
        """, (username, limit))]


def search_status(username, run_id):
    with history_connection() as connection:
        row = connection.execute("""
            SELECT COALESCE(json_extract(options, '$.request'), request) AS request,
                   result IS NOT NULL AS complete, error
            FROM search_runs WHERE username = ? AND id = ?
        """, (username, run_id)).fetchone()
    return dict(row) if row is not None else None
