"""End-to-end processing orchestrator for raw source files."""
import csv
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from . import classify, config, enrich, model, normalize, safety, validate

BASE = Path(__file__).parent.parent
RAW_ROOT = BASE / "data" / "raw"
NORMALIZED_ROOT = BASE / "data" / "normalized"
WORK_ROOT = BASE / "data" / "work"


def _load_source_map() -> Dict[str, Tuple[str, str]]:
    """Return source_id -> (license, license_status) for registered sources."""
    cfg = config.Config.get()
    path = BASE / "sources" / "registry.csv"
    out: Dict[str, Tuple[str, str]] = {}
    if not path.exists():
        return out
    with path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            lic = row.get("license", "unknown")
            if cfg.is_green(lic) and row.get("license_evidence"):
                status = "cleared"
            else:
                status = "quarantined"
            out[row.get("source_id", "")] = (lic, status)
    return out


def _source_for(rel_path: str) -> str:
    parts = Path(rel_path).parts
    if len(parts) >= 2:
        return parts[0]
    return "fixtures"


def _canonicalize(text: str, language: str, fmt: str) -> str:
    """Canonicalize line endings and fixed-format sequence/area handling.

    Columns 73-80 in fixed-format mainframe source are sequence/identification
    area and are not part of the program text. They are dropped from the
    normalized copy so exact/near duplicates compare real code.
    """
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if fmt != "fixed" or language not in ("COBOL", "FORTRAN"):
        return text
    lines = []
    for line in text.split("\n"):
        line = line[:72]
        if language == "COBOL" and len(line) >= 7:
            # Blank the six-column sequence area; keep the indicator column.
            prefix = line[:6]
            if all(ch.isdigit() or ch == " " for ch in prefix):
                line = " " * 6 + line[6:]
        lines.append(line)
    return "\n".join(lines)


def _process_one(args) -> Optional[dict]:
    """Worker: read, normalize, classify, validate, enrich, and safety-scan one file."""
    raw_root_s, norm_root_s, rel_path, license_map = args
    raw_root = Path(raw_root_s)
    norm_root = Path(norm_root_s)
    path = raw_root / rel_path
    try:
        raw_bytes = path.read_bytes()
    except OSError as e:
        return {"__error__": True, "path": rel_path, "error": f"read:{e.__class__.__name__}"}

    source_id = _source_for(rel_path)
    license_spdx, license_status = license_map.get(source_id, ("unknown", "quarantined"))

    sha256_raw = hashlib.sha256(raw_bytes).hexdigest()
    analysis = normalize.analyze(raw_bytes)
    text = analysis["text"]

    # Path classification first; content fills in format/era/dialect/artifact.
    path_info = classify.classify_path(rel_path)
    content_info = classify.classify_content(rel_path, text)
    if path_info is None:
        class_info = content_info
    else:
        class_info = dict(path_info)
        for key in ("format", "dialect", "era", "artifact"):
            if not class_info.get(key) and content_info.get(key):
                class_info[key] = content_info[key]
        if class_info.get("language") in (None, "", "UNKNOWN"):
            class_info = content_info

    language = class_info.get("language", "UNKNOWN")
    if language in ("SKIP", "UNKNOWN"):
        return None

    fmt = class_info.get("format", "") or ("free" if language == "COBOL" else "free")
    text = _canonicalize(text, language, fmt)

    # Write normalized file only for retained source languages.
    norm_path = norm_root / rel_path
    norm_path.parent.mkdir(parents=True, exist_ok=True)
    norm_bytes = text.encode("utf-8")
    norm_path.write_bytes(norm_bytes)
    sha256_norm = hashlib.sha256(norm_bytes).hexdigest()

    dialect = class_info.get("dialect", "") or language
    if language in ("COBOL", "FORTRAN") and fmt:
        dialect = f"{language}-{fmt}"
    era = class_info.get("era", "")
    artifact = class_info.get("artifact", "source")

    val_cfg = config.Config.get().get_validation_config()
    validation = {"status": "skipped", "passed": None, "error_class": "", "detail": ""}
    if artifact == "copybook" and language == "COBOL":
        validation["status"] = "skipped_copybook"
    elif language == "COBOL":
        validation = validate.validate_cobol(text, val_cfg, fmt)
    elif language == "FORTRAN":
        validation = validate.validate_fortran(text, val_cfg, fmt)
    elif language == "JCL":
        validation = validate.validate_jcl(text)

    record = model.FileRecord.empty(rel_path, source_id)
    record.language = language
    record.dialect = dialect
    record.era = era
    record.era_confidence = "medium" if era else "low"
    record.artifact = artifact
    record.byte_size = len(raw_bytes)
    record.line_count = len(text.split("\n"))
    record.sha256_raw = sha256_raw
    record.sha256_norm = sha256_norm
    record.validation = validation
    record.loc = {"physical": record.line_count, "code": 0, "comment": 0, "blank": 0}
    record.license = license_spdx
    record.license_status = license_status
    record.normalized_path = str(norm_path)
    record.sha256_original = sha256_raw

    findings, safety_action, redactions = safety.scan_file(rel_path, text, sha256_raw)
    detected_licenses = safety.detect_file_licenses(text)
    incompatible = [lic for lic in detected_licenses if not config.Config.get().is_green(lic)]
    if incompatible:
        safety_action = "quarantine"
    if safety_action == "quarantine":
        record.safety_status = "quarantine"
        record.flags.append("quarantined")
        rule_ids = sorted({f.rule_id for f in findings if f.action in ("quarantine", "quarantine_delete_raw")})
        record.flags.extend(f"safety_rule:{r}" for r in rule_ids)
        if incompatible:
            record.flags.append("license_conflict:" + ",".join(sorted(incompatible)))
        # Do not retain quarantined content in the normalized tree or raw cache.
        norm_path.unlink(missing_ok=True)
        path.unlink(missing_ok=True)
        record.normalized_path = ""
    elif safety_action == "redact":
        record.safety_status = "redacted"
        record.flags.append("redacted")
        record.redactions = [
            {"line": int(line), "rules": sorted({r["rule"] for r in reds})}
            for line, reds in redactions.items()
        ]
        redacted = safety.apply_redactions(text, redactions)
        norm_path.write_text(redacted, encoding="utf-8")
        record.sha256_norm = hashlib.sha256(redacted.encode("utf-8")).hexdigest()
        if detected_licenses:
            record.license = detected_licenses[0]
    else:
        record.safety_status = "pass"
        if detected_licenses:
            record.license = detected_licenses[0]

    record = enrich.enrich_record(record, text)
    return record.to_jsonl()


def process_all(workers: int = 6) -> List[model.FileRecord]:
    RAW_ROOT.mkdir(parents=True, exist_ok=True)
    NORMALIZED_ROOT.mkdir(parents=True, exist_ok=True)
    WORK_ROOT.mkdir(parents=True, exist_ok=True)
    license_map = _load_source_map()

    rel_paths = []
    skipped_unsupported = 0
    for path in RAW_ROOT.rglob("*"):
        if path.is_file() and ".git" not in path.parts:
            rel = str(path.relative_to(RAW_ROOT))
            if Path(rel).suffix.lower() not in classify.EXTENSION_LANGUAGE:
                skipped_unsupported += 1
                continue
            rel_paths.append(rel)
    rel_paths.sort()

    tasks = [(str(RAW_ROOT), str(NORMALIZED_ROOT), rel, license_map) for rel in rel_paths]
    records: List[model.FileRecord] = []
    errors: List[dict] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(_process_one, t): t[2] for t in tasks}
        for fut in as_completed(futures):
            rel = futures[fut]
            try:
                line = fut.result()
            except Exception as e:
                errors.append({"path": rel, "error": f"worker:{e.__class__.__name__}:{e}"})
                continue
            if isinstance(line, dict) and line.get("__error__"):
                errors.append(line)
            elif line:
                records.append(model.FileRecord.from_jsonl(line))

    # Dedupe exact and normalized; sort first so representatives are deterministic.
    from . import dedupe
    records.sort(key=lambda r: r.path)
    before = len(records)
    records = dedupe.exact_dedupe(records)
    records = dedupe.normalized_dedupe(records)
    after = len(records)
    records.sort(key=lambda r: r.path)

    with (WORK_ROOT / "files.jsonl").open("w", encoding="utf-8") as f:
        for r in records:
            f.write(r.to_jsonl() + "\n")
    with (WORK_ROOT / "errors.jsonl").open("w", encoding="utf-8") as f:
        for e in errors:
            f.write(json.dumps(e) + "\n")

    # Quarantine index: reasons and hashes only, never raw values or content.
    qdir = BASE / "quarantine"
    qdir.mkdir(parents=True, exist_ok=True)
    qpath = qdir / "index.csv"
    prior = []
    if qpath.exists():
        with qpath.open("r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                if row.get("reviewer") == "automated-spdx-filter":
                    prior.append(row)
    with qpath.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quarantine_id", "source_id", "path", "sha256", "reason_code",
                    "severity", "evidence", "action", "reviewer", "date",
                    "disposition", "notes"])
        seen = set()
        for row in prior:
            qid = row.get("quarantine_id", "")
            if qid in seen:
                continue
            seen.add(qid)
            w.writerow([row.get(k, "") for k in (
                "quarantine_id", "source_id", "path", "sha256", "reason_code",
                "severity", "evidence", "action", "reviewer", "date",
                "disposition", "notes")])
        for r in records:
            if r.safety_status != "quarantine" and r.license_status == "cleared":
                continue
            reasons = [x for x in r.flags if x.startswith(("safety_rule:", "license_conflict:"))]
            reason = ";".join(reasons) or "quarantined"
            qid = hashlib.sha256(r.path.encode("utf-8")).hexdigest()[:16]
            if qid in seen:
                continue
            seen.add(qid)
            w.writerow([
                qid, r.source_id, r.path, r.sha256_raw, reason, "high",
                "automated scan; raw value not retained", "excluded",
                "automated-safety-scan", "2026-12-07", "raw_deleted",
                "normalized and raw copies removed",
            ])

    with (WORK_ROOT / "stats.json").open("w", encoding="utf-8") as f:
        json.dump({
            "raw_files_seen": len(rel_paths) + skipped_unsupported,
            "skipped_unsupported_extension": skipped_unsupported,
            "source_candidates": len(rel_paths),
            "records_before_dedupe": before,
            "records_after_dedupe": after,
            "duplicates_removed": before - after,
            "errors": len(errors),
        }, f, indent=2, sort_keys=True)
    return records


if __name__ == "__main__":
    import sys
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    records = process_all(workers=workers)
    print(f"Processed {len(records)} files.")
    by_lang: Dict[str, int] = {}
    for r in records:
        by_lang[r.language] = by_lang.get(r.language, 0) + 1
    print(by_lang)
