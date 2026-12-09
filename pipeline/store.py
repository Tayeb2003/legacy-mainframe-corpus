"""Persistent JSONL store for file records and intermediate artifacts."""
import json
from pathlib import Path
from typing import Dict, List, Optional, Iterator
from .model import FileRecord, SafetyFinding, DedupCluster, ReconciliationRow


class JSONLStore:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._index: Dict[str, int] = {}  # path -> line offset
        self._load_index()

    def _load_index(self) -> None:
        if not self.path.exists():
            return
        with self.path.open("r", encoding="utf-8") as f:
            for offset, line in enumerate(f):
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                    p = rec.get("path")
                    if p:
                        self._index[p] = offset
                except json.JSONDecodeError:
                    pass

    def upsert(self, record: FileRecord) -> None:
        # Append new record; index will point to latest
        with self.path.open("a", encoding="utf-8") as f:
            f.write(record.to_jsonl() + "\n")
        self._index[record.path] = self._get_line_count() - 1

    def _get_line_count(self) -> int:
        if not self.path.exists():
            return 0
        with self.path.open("r", encoding="utf-8") as f:
            return sum(1 for _ in f)

    def get(self, path: str) -> Optional[FileRecord]:
        if path not in self._index:
            return None
        with self.path.open("r", encoding="utf-8") as f:
            for i, line in enumerate(f):
                if i == self._index[path]:
                    return FileRecord.from_jsonl(line.strip())
        return None

    def all(self) -> List[FileRecord]:
        if not self.path.exists():
            return []
        with self.path.open("r", encoding="utf-8") as f:
            return [FileRecord.from_jsonl(line.strip()) for line in f if line.strip()]

    def filter(self, pred) -> List[FileRecord]:
        return [r for r in self.all() if pred(r)]

    def count(self) -> int:
        return len(self._index)

    def clear(self) -> None:
        if self.path.exists():
            self.path.unlink()
        self._index.clear()


class SafetyStore:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def append(self, finding: SafetyFinding) -> None:
        with self.path.open("a", encoding="utf-8") as f:
            f.write(finding.to_jsonl() + "\n")

    def all(self) -> List[SafetyFinding]:
        if not self.path.exists():
            return []
        with self.path.open("r", encoding="utf-8") as f:
            return [json.loads(line.strip()) for line in f if line.strip()]


class DedupStore:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def write_clusters(self, clusters: List[DedupCluster]) -> None:
        with self.path.open("w", encoding="utf-8") as f:
            for c in clusters:
                f.write(c.to_jsonl() + "\n")

    def load_clusters(self) -> List[DedupCluster]:
        if not self.path.exists():
            return []
        with self.path.open("r", encoding="utf-8") as f:
            return [json.loads(line.strip()) for line in f if line.strip()]


class ReconciliationStore:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def append(self, row: ReconciliationRow) -> None:
        with self.path.open("a", encoding="utf-8") as f:
            f.write(row.to_jsonl() + "\n")

    def all(self) -> List[ReconciliationRow]:
        if not self.path.exists():
            return []
        with self.path.open("r", encoding="utf-8") as f:
            return [json.loads(line.strip()) for line in f if line.strip()]


class AuditStore:
    """Hash-chained audit log; never stores raw sensitive values."""
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._last_hash = self._compute_last_hash()

    def _compute_last_hash(self) -> str:
        if not self.path.exists():
            return "0" * 64
        import hashlib
        h = "0" * 64
        with self.path.open("r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                h = hashlib.sha256((h + line).encode("utf-8")).hexdigest()
        return h

    def append(self, entry: Dict) -> str:
        import hashlib
        import json
        entry["prev_hash"] = self._last_hash
        line = json.dumps(entry, sort_keys=True, separators=(",", ":"))
        self._last_hash = hashlib.sha256((self._last_hash + line).encode("utf-8")).hexdigest()
        entry["entry_hash"] = self._last_hash
        with self.path.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry, sort_keys=True, separators=(",", ":")) + "\n")
        return self._last_hash
