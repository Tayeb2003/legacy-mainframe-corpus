"""Packaging: deterministic JSONL, raw copies, manifests, license ledger, splits."""
import csv
import hashlib
import json
import os
import shutil
from pathlib import Path
from typing import Any, Dict, List

from . import config
from .model import FileRecord, Source


def _sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _split_for(cluster_id: str, cfg: Dict[str, Any]) -> str:
    h = int(hashlib.sha256(cluster_id.encode()).hexdigest()[:8], 16)
    p = h / 0xFFFFFFFF
    if p < cfg.get("split_test", 0.01):
        return "test"
    if p < cfg.get("split_test", 0.01) + cfg.get("split_validation", 0.01):
        return "validation"
    return "train"


def _count_by_type(records: List[FileRecord], attr: str) -> Dict[str, int]:
    out: Dict[str, int] = {}
    for r in records:
        v = getattr(r, attr, "UNKNOWN") or "UNKNOWN"
        out[v] = out.get(v, 0) + 1
    return dict(sorted(out.items()))


def _language_loc(records: List[FileRecord]) -> Dict[str, Dict[str, int]]:
    out: Dict[str, Dict[str, int]] = {}
    for r in records:
        lang = r.language or "UNKNOWN"
        bucket = out.setdefault(lang, {"files": 0, "code": 0, "comment": 0,
                                       "blank": 0, "physical": 0})
        bucket["files"] += 1
        for key in ("code", "comment", "blank", "physical"):
            bucket[key] += int(r.loc.get(key, 0))
    return dict(sorted(out.items()))


def build_package(records: List[FileRecord], sources: List[Source],
                  raw_root: Path, normalized_root: Path, dist: Path,
                  dedupe_cfg: Dict[str, Any]) -> Dict[str, Any]:
    cfg = config.Config.get()
    dist.mkdir(parents=True, exist_ok=True)
    jsonl_dir = dist / "jsonl"
    jsonl_dir.mkdir(exist_ok=True)
    manifests = dist / "manifests"
    manifests.mkdir(exist_ok=True)
    raw_out_dir = dist / "raw"
    raw_out_dir.mkdir(exist_ok=True)
    splits_dir = dist / "splits"
    splits_dir.mkdir(exist_ok=True)

    # Filter: strict-green license cleared, safety pass/redacted, not quarantined.
    included = [
        r for r in records
        if r.license_status == "cleared"
        and r.safety_status in ("pass", "redacted")
        and cfg.is_green(r.license)
    ]
    included.sort(key=lambda r: r.path)

    # Write JSONL
    with (jsonl_dir / "files.jsonl").open("w", encoding="utf-8") as f:
        for r in included:
            f.write(r.to_jsonl() + "\n")

    # Audit copies. Pass files keep original bytes; redacted files ship the
    # redacted normalized copy so no raw PII/secret value leaves the workspace.
    redacted_copies = 0
    for r in included:
        src = raw_root / r.path
        dst = raw_out_dir / r.path
        if r.safety_status == "redacted":
            norm = normalized_root / r.path
            if norm.exists():
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(norm, dst)
                redacted_copies += 1
                continue
        if src.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)

    # License ledger
    ledger_path = dist / "license_ledger.csv"
    with ledger_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "path", "source_id", "license", "obligations", "redistribution",
            "license_evidence", "sha256_raw", "sha256_norm",
        ])
        source_by_id = {s.source_id: s for s in sources}
        for r in included:
            obligations = cfg.green_licenses().get(r.license, {}).get("obligations", [])
            src = source_by_id.get(r.source_id)
            evidence = src.license_evidence if src else ""
            redistribution = src.redistribution if src else ""
            w.writerow([
                r.path, r.source_id, r.license, ";".join(obligations),
                redistribution, evidence, r.sha256_raw, r.sha256_norm,
            ])

    # Splits: deterministic by normalized content hash (post-dedupe).
    split_lines = {"train": [], "validation": [], "test": []}
    for r in included:
        cluster = r.sha256_norm or r.path
        split = _split_for(cluster, dedupe_cfg)
        split_lines[split].append(r.path)
    for name, lines in split_lines.items():
        with (splits_dir / f"{name}.txt").open("w", encoding="utf-8") as f:
            for lp in sorted(lines):
                f.write(lp + "\n")

    # Manifest
    total_code = sum(r.loc.get("code", 0) for r in included)
    manifest = {
        "generated_at_epoch": int(os.environ.get("SOURCE_DATE_EPOCH", "1704067200")),
        "tool": "legacy-corpus",
        "measurement_tool": "scc 4.1.0",
        "records": len(included),
        "code_loc": total_code,
        "total": {
            "physical": sum(r.loc.get("physical", 0) for r in included),
            "code": sum(r.loc.get("code", 0) for r in included),
            "comment": sum(r.loc.get("comment", 0) for r in included),
            "blank": sum(r.loc.get("blank", 0) for r in included),
        },
        "languages": _count_by_type(included, "language"),
        "language_loc": _language_loc(included),
        "splits": {k: len(v) for k, v in split_lines.items()},
        "audit_copies_redacted": redacted_copies,
        "files_sha256": _sha256_path(jsonl_dir / "files.jsonl"),
        "license_ledger_sha256": _sha256_path(ledger_path),
    }
    with (manifests / "manifest.json").open("w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
    return manifest


def verify_package(dist: Path, raw_root: Path = None) -> List[str]:
    """Check manifest, hashes, license ledger coverage, and green-only policy."""
    from . import config
    cfg = config.Config.get()
    errors: List[str] = []
    files_jsonl = dist / "jsonl" / "files.jsonl"
    manifest_path = dist / "manifests" / "manifest.json"
    ledger_path = dist / "license_ledger.csv"
    if not files_jsonl.exists():
        return ["missing dist/jsonl/files.jsonl"]
    if not manifest_path.exists():
        return ["missing dist/manifests/manifest.json"]

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    records = [json.loads(line) for line in files_jsonl.read_text(encoding="utf-8").splitlines() if line.strip()]
    if manifest.get("records") != len(records):
        errors.append(f"manifest record count {manifest.get('records')} != {len(records)}")
    if manifest.get("files_sha256") != _sha256_path(files_jsonl):
        errors.append("files.jsonl SHA-256 does not match manifest")

    code = sum(int(r.get("loc", {}).get("code", 0)) for r in records)
    if manifest.get("code_loc") != code:
        errors.append(f"manifest code_loc {manifest.get('code_loc')} != {code}")

    ledger_rows = []
    if not ledger_path.exists():
        errors.append("missing dist/license_ledger.csv")
    else:
        with ledger_path.open(encoding="utf-8") as f:
            ledger_rows = list(csv.DictReader(f))
        if len(ledger_rows) != len(records):
            errors.append(f"license ledger rows {len(ledger_rows)} != records {len(records)}")
        if manifest.get("license_ledger_sha256") != _sha256_path(ledger_path):
            errors.append("license_ledger.csv SHA-256 does not match manifest")
        for row in ledger_rows:
            if not cfg.is_green(row.get("license", "")):
                errors.append(f"non-green license in ledger: {row.get('path')} {row.get('license')}")

    for r in records:
        if not cfg.is_green(r.get("license", "")):
            errors.append(f"non-green license in package: {r.get('path')}")
        if r.get("safety_status") not in ("pass", "redacted"):
            errors.append(f"unsafe record in package: {r.get('path')}")
        if raw_root is not None:
            raw_path = raw_root / r.get("path", "")
            if not raw_path.exists():
                errors.append(f"missing raw audit copy: {r.get('path')}")
            else:
                expected = r.get("sha256_norm") if r.get("safety_status") == "redacted" else r.get("sha256_raw")
                if _sha256_path(raw_path) != expected:
                    errors.append(f"raw SHA-256 mismatch: {r.get('path')}")
    return errors
