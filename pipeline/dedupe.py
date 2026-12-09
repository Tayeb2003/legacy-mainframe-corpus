"""Deduplication: exact SHA-256, normalized signature, near-duplicate MinHash+LSH."""
import hashlib
import json
import re
from pathlib import Path
from typing import List, Dict, Any, Optional
from .model import FileRecord, DedupCluster


class DedupStore:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def load_clusters(self) -> List[DedupCluster]:
        if not self.path.exists():
            return []
        clusters = []
        with self.path.open("r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                rec = json.loads(line)
                c = DedupCluster(
                    cluster_id=rec.get("cluster_id", ""),
                    representative_sha256=rec.get("representative_sha256", ""),
                    members=rec.get("members", []),
                    size=rec.get("size", 0),
                )
                clusters.append(c)
        return clusters

    def save_clusters(self, clusters: List[DedupCluster]) -> None:
        with self.path.open("w", encoding="utf-8") as f:
            for c in clusters:
                f.write(c.to_jsonl() + "\n")


def exact_dedupe(records: List[FileRecord]) -> List[FileRecord]:
    """Filter exact duplicates by sha256_raw, keep first seen."""
    seen = set()
    out = []
    for r in records:
        if r.sha256_raw in seen:
            r.flags.append("duplicate_exact")
        else:
            seen.add(r.sha256_raw)
            out.append(r)
    return out


def normalized_signature(text: str, lang: str) -> str:
    """Compute a normalized signature for near-dup detection."""
    lines = text.split("\n")
    cleaned = []
    for ln in lines:
        s = ln.lstrip()
        # strip COBOL comment lines starting with * in column 7 or column 1
        if s.startswith("*") or s.startswith("//*") or s.startswith("!") or s.startswith("C "):
            continue
        # strip sequence numbers in columns 1-6 (digits only)
        if re.match(r"^\s*\d{1,6}\s*$", s):
            continue
        # strip trailing whitespace
        s = s.rstrip()
        if s:
            cleaned.append(s)
    norm = "\n".join(cleaned)
    # collapse internal whitespace
    norm = re.sub(r"\s+", " ", norm)
    return hashlib.sha256(norm.encode()).hexdigest()


def normalized_dedupe(records: List[FileRecord]) -> List[FileRecord]:
    seen = {}
    out = []
    for r in records:
        text = ""
        if r.normalized_path:
            try:
                text = Path(r.normalized_path).read_text(encoding="utf-8", errors="replace")
            except OSError:
                text = ""
        if not text.strip():
            # Missing normalized content (e.g. quarantined) is not a duplicate.
            out.append(r)
            continue
        sig = normalized_signature(text, r.language)
        if sig in seen:
            r.flags.append("duplicate_normalized")
        else:
            seen[sig] = r
            out.append(r)
    return out


def near_dedupe(records: List[FileRecord], threshold: float = 0.80) -> List[DedupCluster]:
    """Near-duplicate clustering via MinHash+LSH (datasketch)."""
    try:
        import datasketch
    except ImportError:
        return []

    # Build MinHash for each record
    minhashes = {}
    for r in records:
        text = r.normalized_path or ""
        # tokenize words
        tokens = text.split()
        m = datasketch.MinHash(num_perm=128)
        for t in tokens:
            m.update(t.encode("utf-8"))
        minhashes[r.path] = m

    # LSH
    lsh = datasketch.MinHashLSH(threshold=threshold, num_perm=128)
    for path, mh in minhashes.items():
        lsh.insert(path, mh)

    clusters = []
    visited = set()
    for path, mh in minhashes.items():
        if path in visited:
            continue
        similar = lsh.query(mh)
        if not similar:
            clusters.append(DedupCluster(
                cluster_id=path,
                representative_sha256=minhashes[path].sha256_norm if hasattr(minhashes[path], 'sha256_norm') else "",
                members=[path],
                size=1,
            ))
            visited.add(path)
            continue
        # form cluster
        cluster_members = []
        for p in similar:
            visited.add(p)
            cluster_members.append(p)
        rep = cluster_members[0]
        clusters.append(DedupCluster(
            cluster_id=rep,
            representative_sha256=minhashes[rep].sha256_norm if hasattr(minhashes[rep], 'sha256_norm') else "",
            members=cluster_members,
            size=len(cluster_members),
        ))
    return clusters
