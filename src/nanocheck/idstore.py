"""Memory and SQLite-backed read-ID sets."""

from __future__ import annotations

import sqlite3
import tempfile
from collections.abc import Iterable, Iterator, MutableSet
from pathlib import Path


class SQLiteIdSet(MutableSet[str]):
    def __init__(self, store: SQLiteIdStore, namespace: int) -> None:
        self.store = store
        self.namespace = namespace

    def __contains__(self, value: object) -> bool:
        row = self.store.connection.execute(
            "SELECT 1 FROM ids WHERE namespace = ? AND value = ? LIMIT 1",
            (self.namespace, str(value)),
        ).fetchone()
        return row is not None

    def __iter__(self) -> Iterator[str]:
        rows = self.store.connection.execute(
            "SELECT value FROM ids WHERE namespace = ?", (self.namespace,)
        )
        return (row[0] for row in rows)

    def __len__(self) -> int:
        row = self.store.connection.execute(
            "SELECT COUNT(*) FROM ids WHERE namespace = ?", (self.namespace,)
        ).fetchone()
        return int(row[0])

    def add(self, value: str) -> None:
        self.store.connection.execute(
            "INSERT OR IGNORE INTO ids(namespace, value) VALUES (?, ?)",
            (self.namespace, value),
        )

    def update(self, values: Iterable[str]) -> None:
        self.store.connection.executemany(
            "INSERT OR IGNORE INTO ids(namespace, value) VALUES (?, ?)",
            ((self.namespace, value) for value in values),
        )

    def discard(self, value: str) -> None:
        self.store.connection.execute(
            "DELETE FROM ids WHERE namespace = ? AND value = ?",
            (self.namespace, value),
        )


class SQLiteIdStore:
    def __init__(self) -> None:
        self._directory = tempfile.TemporaryDirectory(prefix="nanocheck-")
        path = Path(self._directory.name) / "read_ids.sqlite3"
        self.connection = sqlite3.connect(path)
        self.connection.execute("PRAGMA journal_mode = OFF")
        self.connection.execute("PRAGMA synchronous = OFF")
        self.connection.execute(
            "CREATE TABLE ids (namespace INTEGER, value TEXT, "
            "PRIMARY KEY(namespace, value)) WITHOUT ROWID"
        )
        self.namespaces: dict[tuple[str, str], int] = {}

    def new_set(self, path: Path, role: str) -> SQLiteIdSet:
        key = (str(path), role)
        namespace = self.namespaces.setdefault(key, len(self.namespaces) + 1)
        return SQLiteIdSet(self, namespace)

    def union_count(self, sets: list[MutableSet[str]]) -> int:
        namespaces = [item.namespace for item in sets if isinstance(item, SQLiteIdSet)]
        if not namespaces:
            return 0
        placeholders = ",".join("?" for _ in namespaces)
        row = self.connection.execute(
            f"SELECT COUNT(DISTINCT value) FROM ids WHERE namespace IN ({placeholders})",
            namespaces,
        ).fetchone()
        return int(row[0])

    def difference(
        self, left: list[MutableSet[str]], right: list[MutableSet[str]]
    ) -> tuple[int, list[str]]:
        left_ids = [item.namespace for item in left if isinstance(item, SQLiteIdSet)]
        right_ids = [item.namespace for item in right if isinstance(item, SQLiteIdSet)]
        if not left_ids:
            return 0, []
        left_marks = ",".join("?" for _ in left_ids)
        right_marks = ",".join("?" for _ in right_ids)
        if right_ids:
            query = (
                f"SELECT DISTINCT value FROM ids WHERE namespace IN ({left_marks}) "
                f"AND value NOT IN (SELECT value FROM ids WHERE namespace IN ({right_marks}))"
            )
            parameters = left_ids + right_ids
        else:
            query = f"SELECT DISTINCT value FROM ids WHERE namespace IN ({left_marks})"
            parameters = left_ids
        count = int(
            self.connection.execute(
                f"SELECT COUNT(*) FROM ({query})", parameters
            ).fetchone()[0]
        )
        examples = [
            row[0]
            for row in self.connection.execute(
                query + " ORDER BY value LIMIT 20", parameters
            )
        ]
        return count, examples

    def close(self) -> None:
        self.connection.close()
        self._directory.cleanup()
