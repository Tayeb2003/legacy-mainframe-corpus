"""Deterministic sample review for the packaged corpus.

This is an automated 200-file pre-review: it verifies hashes, classification,
license/safety consistency, and source presence. It is not a substitute for
human legal/security sign-off.
"""
import csv
import hashlib
import json
import random
from pathlib import Path
from typing import Dict, List

from . import config, safety

BASE = Path(__file__).parent.parent
SAMPLE_SEED = 20261207


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _expected_language(path: str) -> str:
    ext = Path(path).suffix.lower()
    if ext in (".cbl", ".cob", ".cbl", ".cpy", ".cobol"):
        return "COBOL"
    if ext in (".jcl", ".jcls"):
        return "JCL"
    if ext in (".f", ".for", ".f77", ".f90", ".f95", ".f03", ".f08", ".f18"):
        return "FORTRAN"
    return "UNKNOWN"


def _audit(record: dict, raw_root: Path, norm_root: Path) -> Dict[str, str]:
    findings: List[str] = []
    severity = "none"
    action = "none"
    path = record["path"]
    raw = raw_root / path
    norm = norm_root / path

    if not raw.exists():
        findings.append("raw_missing")
        severity = "high"
        action = "quarantine"
    else:
        if _sha256(raw) != record.get("sha256_raw"):
            findings.append("raw_sha_mismatch")
            severity = "high"
            action = "quarantine"

    if record.get("normalized_path") and not norm.exists():
        findings.append("normalized_missing")
        severity = "medium"
        action = "investigate"

    expected = _expected_language(path)
    if expected != record.get("language"):
        findings.append(f"language_mismatch:{record.get('language')}!={expected}")
        if severity == "none":
            severity = "medium"
        action = "investigate"

    cfg = config.Config.get()
    if not cfg.is_green(record.get("license", "")):
        findings.append("non_green_license")
        severity = "high"
        action = "quarantine"

    if record.get("safety_status") not in ("pass", "redacted"):
        findings.append("unsafe_record_in_package")
        severity = "high"
        action = "quarantine"

    if raw.exists():
        try:
            text = raw.read_text(encoding="utf-8", errors="replace")
        except OSError:
            text = ""
        _, scan_action, _ = safety.scan_file(path, text, record.get("sha256_raw", ""))
        if scan_action == "quarantine":
            findings.append("rescan_quarantine")
            severity = "high"
            action = "quarantine"
        elif scan_action == "redact" and record.get("safety_status") != "redacted":
            findings.append("rescan_redact_not_recorded")
            severity = "medium"
            action = "investigate"

    validation = (record.get("validation") or {}).get("status", "")
    if validation not in ("pass", "fail", "skipped_copybook", "timeout"):
        findings.append(f"validation_unexpected:{validation}")
        if severity == "none":
            severity = "low"

    if abs(int(record.get("line_count", 0)) - int((record.get("loc") or {}).get("physical", 0))) > 2:
        findings.append("physical_line_count_mismatch")
        if severity == "none":
            severity = "low"

    return {
        "findings": ";".join(findings) if findings else "ok",
        "severity": severity,
        "action": action,
    }


def run(records_path: Path, raw_root: Path, norm_root: Path,
        out_csv: Path, out_json: Path, size: int = 200) -> Dict:
    records = [json.loads(line) for line in records_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    rng = random.Random(SAMPLE_SEED)
    sample = rng.sample(records, min(size, len(records)))
    sample.sort(key=lambda r: r["path"])

    rows = []
    counts = {"none": 0, "ok": 0, "low": 0, "medium": 0, "high": 0}
    for r in sample:
        audit = _audit(r, raw_root, norm_root)
        counts["ok" if audit["severity"] == "none" else audit["severity"]] += 1
        rows.append({
            "path": r["path"],
            "source_id": r.get("source_id", ""),
            "language": r.get("language", ""),
            "dialect": r.get("dialect", ""),
            "era": r.get("era", ""),
            "license": r.get("license", ""),
            "safety_status": r.get("safety_status", ""),
            "validation_status": (r.get("validation") or {}).get("status", ""),
            "reviewer": "automated-audit-2026-12-07",
            "finding": audit["findings"],
            "severity": audit["severity"],
            "action": audit["action"],
        })

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else ["path"])
        w.writeheader()
        w.writerows(rows)

    summary = {
        "sample_size": len(sample),
        "population": len(records),
        "seed": SAMPLE_SEED,
        "reviewer": "automated-audit-2026-12-07",
        "human_signoff": "pending",
        "counts": counts,
        "findings": [r for r in rows if r["finding"] != "ok"],
    }
    out_json.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    return summary
