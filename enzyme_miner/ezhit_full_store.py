"""Durable, per-protein EzHit scores with validation and bounded exports."""

from hashlib import sha256
import json
import math
import sqlite3
from time import time


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def value_hash(value):
    return sha256(canonical(value).encode("utf-8")).hexdigest()


def valid_scores(record, queries, checkpoints):
    if record["scores"].keys() != set(queries):
        return False
    for score in record["scores"].values():
        if score["members"].keys() != set(checkpoints):
            return False
        if not all(math.isfinite(score[name]) for name in ("ensemble", "std", "mi")):
            return False
        if not (0 <= score["ensemble"] <= 1 and 0 <= score["std"] <= 1):
            return False
        probabilities = []
        for member in score["members"].values():
            if not math.isfinite(member["logit"]) or not 0 <= member["probability"] <= 1:
                return False
            inverse = math.exp(-abs(member["logit"]))
            sigmoid = (1 if member["logit"] >= 0 else inverse) / (1 + inverse)
            if abs(member["probability"] - sigmoid) > 1e-6:
                return False
            probabilities.append(member["probability"])
        mean = sum(probabilities) / len(checkpoints)
        spread = math.sqrt(sum((point - mean) ** 2 for point in probabilities) / (len(checkpoints) - 1))
        if abs(mean - score["ensemble"]) > 1e-6 or abs(spread - score["std"]) > 1e-6:
            return False
    return True


class ScoreStore:
    def __init__(self, path, contract, identifiers):
        self.db = sqlite3.connect(path)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.executescript("""
            CREATE TABLE IF NOT EXISTS config (digest TEXT PRIMARY KEY, json TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS scores (sequence TEXT PRIMARY KEY, digest TEXT NOT NULL, json TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS attempts (id INTEGER PRIMARY KEY, started REAL NOT NULL, json TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS failures (sequence TEXT PRIMARY KEY, reason TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS legacy (sequence TEXT NOT NULL, reaction TEXT NOT NULL,
                                               ensemble REAL NOT NULL, std REAL NOT NULL, source TEXT NOT NULL,
                                               PRIMARY KEY(sequence, reaction));
        """)
        self.identifiers = identifiers
        self.queries = tuple(q["id"] for q in contract["queries"])
        self.checkpoints = tuple(contract["checkpoints"])
        expected = value_hash(contract)
        existing = self.db.execute("SELECT digest, json FROM config").fetchall()
        if existing and existing[0][0] != expected:
            old = json.loads(existing[0][1])
            if len(existing) != 1 or value_hash(old) != existing[0][0]:
                self.db.close()
                raise ValueError("Invalid score cache contract")
            old["torch"] = old["torch"].split("+", 1)[0]
            if old != contract:
                self.db.close()
                raise ValueError("The score cache belongs to a different protein library, model, or input contract")
            with self.db:
                self.db.execute("UPDATE config SET digest=?, json=?", (expected, canonical(contract)))
        with self.db:
            self.db.execute("INSERT OR IGNORE INTO config VALUES (?, ?)", (expected, canonical(contract)))

    def close(self):
        self.db.close()

    def save(self, records):
        if any(key not in self.identifiers or record["encoded_length"] != self.identifiers[key]
               or not valid_scores(record, self.queries, self.checkpoints) for key, record in records.items()):
            raise ValueError("Refusing to checkpoint an invalid or incomplete set of model outputs")
        with self.db:
            for key, record in records.items():
                self.db.execute("INSERT OR REPLACE INTO scores VALUES (?, ?, ?)",
                                (key, value_hash(record), canonical(record)))
                self.db.execute("DELETE FROM failures WHERE sequence=?", (key,))

    def completed(self):
        good, invalid = set(), []
        for key, checksum, raw in self.db.execute("SELECT sequence, digest, json FROM scores"):
            try:
                record = json.loads(raw)
                verified = (key in self.identifiers and record["encoded_length"] == self.identifiers[key]
                            and checksum == value_hash(record) and valid_scores(record, self.queries, self.checkpoints))
            except (TypeError, ValueError, KeyError, AttributeError):
                verified = False
            if verified:
                good.add(key)
            else:
                invalid.append(key)
        with self.db:
            self.db.executemany("DELETE FROM scores WHERE sequence=?", ((key,) for key in invalid))
        return good, invalid

    def score_rows(self):
        for key, raw in self.db.execute("SELECT sequence, json FROM scores ORDER BY sequence"):
            yield key, json.loads(raw)

    def save_legacy(self, rows):
        with self.db:
            for key, query, mean, std, source in rows:
                old = self.db.execute("SELECT ensemble, std, source FROM legacy WHERE sequence=? AND reaction=?",
                                      (key, query)).fetchone()
                row = (mean, std, source)
                if old is not None and old != row:
                    raise ValueError("A previously recorded legacy score changed")
                self.db.execute("INSERT OR IGNORE INTO legacy VALUES (?, ?, ?, ?, ?)", (key, query, *row))

    def start_attempt(self, record):
        with self.db:
            return self.db.execute("INSERT INTO attempts (started, json) VALUES (?, ?)",
                                   (time(), canonical({**record, "status": "running"}))).lastrowid

    def mark_interrupted(self):
        with self.db:
            for number, payload in self.db.execute("SELECT id, json FROM attempts"):
                item = json.loads(payload)
                if item["status"] == "running":
                    self.db.execute("UPDATE attempts SET json=? WHERE id=?",
                                    (canonical({**item, "status": "interrupted"}), number))

    def finish_attempt(self, attempt, record, failure=None):
        with self.db:
            self.db.execute("UPDATE attempts SET json=? WHERE id=?", (canonical(record), attempt))
            if failure:
                self.db.execute("INSERT OR REPLACE INTO failures VALUES (?, ?)", failure)
