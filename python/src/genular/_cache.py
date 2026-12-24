"""Release-bound local SQLite HTTP response cache for Genular SDK."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import time
from pathlib import Path
from typing import Any

from .config import get_cache_dir


class ReleaseBoundCache:
    """Compact SQLite disk cache keyed on `(base_url, method, path, body_hash, release_tag)`."""

    def __init__(self, cache_dir: Path | None = None) -> None:
        self.cache_dir = cache_dir or get_cache_dir()
        self.db_path = self.cache_dir / "http_cache_v2.sqlite3"
        self._initialized = False

    def _connect(self) -> sqlite3.Connection:
        if not self._initialized:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            with sqlite3.connect(self.db_path, timeout=5.0) as conn:
                conn.execute(
                    """
                    CREATE TABLE IF NOT EXISTS responses (
                        cache_key TEXT PRIMARY KEY,
                        release_tag TEXT NOT NULL,
                        created_at REAL NOT NULL,
                        expires_at REAL NOT NULL,
                        payload_json TEXT NOT NULL
                    )
                    """
                )
                conn.execute("CREATE INDEX IF NOT EXISTS idx_responses_expires ON responses(expires_at)")
                conn.execute("CREATE INDEX IF NOT EXISTS idx_responses_release ON responses(release_tag)")
            self._initialized = True
        return sqlite3.connect(self.db_path, timeout=5.0)

    @staticmethod
    def make_key(
        *,
        base_url: str,
        method: str,
        path: str,
        params: dict[str, Any] | None,
        json_body: Any,
        release_tag: str,
        auth_scope: str = "anon",
    ) -> str:
        raw = json.dumps(
            {
                "u": base_url.rstrip("/"),
                "m": method.upper(),
                "p": path,
                "q": params or {},
                "b": json_body,
                "r": release_tag,
                "a": auth_scope,
            },
            sort_keys=True,
            separators=(",", ":"),
            default=str,
        )
        return hashlib.sha256(raw.encode("utf-8")).hexdigest()

    def get(self, cache_key: str) -> Any | None:
        try:
            now = time.time()
            with self._connect() as conn:
                row = conn.execute(
                    "SELECT payload_json, expires_at FROM responses WHERE cache_key = ?",
                    (cache_key,),
                ).fetchone()
                if not row:
                    return None
                payload_json, expires_at = row
                if float(expires_at) < now:
                    conn.execute("DELETE FROM responses WHERE cache_key = ?", (cache_key,))
                    return None
                return json.loads(payload_json)
        except Exception:
            return None

    def set(self, cache_key: str, payload: Any, *, ttl_seconds: int, release_tag: str) -> None:
        if ttl_seconds <= 0:
            return
        try:
            now = time.time()
            serialized = json.dumps(payload, separators=(",", ":"))
            with self._connect() as conn:
                conn.execute(
                    """
                    INSERT OR REPLACE INTO responses (cache_key, release_tag, created_at, expires_at, payload_json)
                    VALUES (?, ?, ?, ?, ?)
                    """,
                    (cache_key, release_tag, now, now + ttl_seconds, serialized),
                )
        except Exception:
            pass

    def clear(self) -> int:
        if not self.db_path.is_file():
            return 0
        try:
            with self._connect() as conn:
                cur = conn.execute("DELETE FROM responses")
                return int(cur.rowcount or 0)
        except Exception:
            return 0

    def stats(self) -> dict[str, Any]:
        if not self.db_path.is_file():
            return {"path": str(self.db_path), "entries": 0, "size_bytes": 0}
        try:
            with self._connect() as conn:
                count = conn.execute("SELECT COUNT(*) FROM responses").fetchone()[0]
            return {
                "path": str(self.db_path),
                "entries": int(count),
                "size_bytes": self.db_path.stat().st_size,
            }
        except Exception:
            return {"path": str(self.db_path), "entries": 0, "size_bytes": 0}
