"""Smoke tests for package construction and verification."""
import hashlib

from pipeline import package
from pipeline.model import FileRecord


def test_build_and_verify_package(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "a.cbl").write_text("IDENTIFICATION DIVISION.\n", encoding="utf-8")
    rec = FileRecord.empty("a.cbl", "fixtures")
    rec.language = "COBOL"
    rec.license = "MIT"
    rec.license_status = "cleared"
    rec.safety_status = "pass"
    rec.loc = {"physical": 1, "code": 1, "comment": 0, "blank": 0}
    rec.sha256_raw = hashlib.sha256((raw / "a.cbl").read_bytes()).hexdigest()
    rec.sha256_norm = hashlib.sha256((raw / "a.cbl").read_bytes()).hexdigest()
    dist = tmp_path / "dist"
    manifest = package.build_package(
        [rec], [], raw, tmp_path / "norm", dist,
        {"split_test": 0.01, "split_validation": 0.01},
    )
    assert manifest["records"] == 1
    assert manifest["code_loc"] == 1
    assert (dist / "jsonl" / "files.jsonl").exists()
    assert (dist / "license_ledger.csv").exists()
    assert package.verify_package(dist, raw_root=dist / "raw") == []

    # Tampering with an audit copy must fail verification.
    (dist / "raw" / "a.cbl").write_text("tampered\n", encoding="utf-8")
    errors = package.verify_package(dist, raw_root=dist / "raw")
    assert any("SHA-256 mismatch" in e for e in errors)


def test_non_green_license_is_excluded(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "a.cbl").write_text("IDENTIFICATION DIVISION.\n", encoding="utf-8")
    rec = FileRecord.empty("a.cbl", "s")
    rec.language = "COBOL"
    rec.license = "GPL-3.0-only"
    rec.license_status = "cleared"
    rec.safety_status = "pass"
    dist = tmp_path / "dist"
    manifest = package.build_package([rec], [], raw, tmp_path / "n", dist, {})
    assert manifest["records"] == 0
