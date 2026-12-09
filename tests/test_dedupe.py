"""Tests for deduplication."""
import hashlib

from pipeline import dedupe, model


def _rec(path, text):
    r = model.FileRecord.empty(path, "s")
    r.normalized_path = text
    r.language = "COBOL"
    r.sha256_raw = hashlib.sha256(text.encode()).hexdigest()
    return r


def test_exact_dedupe():
    a = _rec("a.cbl", "IDENTIFICATION DIVISION.")
    b = _rec("b.cbl", "IDENTIFICATION DIVISION.")
    b.sha256_raw = a.sha256_raw
    out = dedupe.exact_dedupe([a, b])
    assert len(out) == 1
    assert "duplicate_exact" in b.flags


def test_normalized_dedupe(tmp_path):
    a = _rec("a.cbl", "")
    b = _rec("b.cbl", "")
    a.normalized_path = str(tmp_path / "a.cbl")
    b.normalized_path = str(tmp_path / "b.cbl")
    (tmp_path / "a.cbl").write_text(
        "IDENTIFICATION DIVISION.  PROGRAM-ID. X.", encoding="utf-8"
    )
    (tmp_path / "b.cbl").write_text(
        "IDENTIFICATION DIVISION. PROGRAM-ID. X.", encoding="utf-8"
    )
    out = dedupe.normalized_dedupe([a, b])
    assert len(out) == 1
    assert "duplicate_normalized" in b.flags
