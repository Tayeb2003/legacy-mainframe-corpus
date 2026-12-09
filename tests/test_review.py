"""Tests for the automated sample review."""
import hashlib
import json

from pipeline import review
from pipeline.model import FileRecord


def _record(tmp_path, path, text, language="COBOL"):
    raw = tmp_path / "raw" / path
    raw.parent.mkdir(parents=True, exist_ok=True)
    raw.write_text(text, encoding="utf-8")
    norm = tmp_path / "norm" / path
    norm.parent.mkdir(parents=True, exist_ok=True)
    norm.write_text(text, encoding="utf-8")
    rec = FileRecord.empty(path, "fixtures")
    rec.language = language
    rec.license = "MIT"
    rec.license_status = "cleared"
    rec.safety_status = "pass"
    rec.sha256_raw = hashlib.sha256(raw.read_bytes()).hexdigest()
    rec.sha256_norm = hashlib.sha256(norm.read_bytes()).hexdigest()
    rec.normalized_path = str(norm)
    rec.line_count = len(text.splitlines())
    rec.loc = {"physical": rec.line_count, "code": rec.line_count, "comment": 0, "blank": 0}
    rec.validation = {"status": "pass", "error_class": "", "detail": ""}
    return rec


def test_review_clean_sample(tmp_path):
    rec = _record(tmp_path, "a.cbl", "IDENTIFICATION DIVISION.\nPROCEDURE DIVISION.\n")
    manifest = tmp_path / "files.jsonl"
    manifest.write_text(rec.to_jsonl() + "\n", encoding="utf-8")
    summary = review.run(
        manifest, tmp_path / "raw", tmp_path / "norm",
        tmp_path / "sample.csv", tmp_path / "summary.json", size=10,
    )
    assert summary["sample_size"] == 1
    assert summary["counts"]["ok"] == 1
    assert summary["findings"] == []


def test_review_detects_hash_mismatch(tmp_path):
    rec = _record(tmp_path, "a.cbl", "IDENTIFICATION DIVISION.\n")
    rec.sha256_raw = "0" * 64
    manifest = tmp_path / "files.jsonl"
    manifest.write_text(rec.to_jsonl() + "\n", encoding="utf-8")
    summary = review.run(
        manifest, tmp_path / "raw", tmp_path / "norm",
        tmp_path / "sample.csv", tmp_path / "summary.json", size=10,
    )
    assert summary["counts"]["high"] == 1
    assert any("raw_sha_mismatch" in f["finding"] for f in summary["findings"])
