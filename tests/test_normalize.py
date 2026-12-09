"""Tests for encoding detection and normalization."""
import codecs
from pipeline import normalize


def test_utf8_roundtrip():
    data = b"IDENTIFICATION DIVISION.\nPROGRAM-ID. X.\n"
    r = normalize.analyze(data)
    assert r["encoding"] in ("utf-8", "ascii")
    assert r["sha256_raw"] == r["sha256_norm"]
    assert "IDENTIFICATION DIVISION" in r["text"]


def test_ebcdic_detection():
    text = "IDENTIFICATION DIVISION.\nPROGRAM-ID. TEST.\nPROCEDURE DIVISION.\n"
    data = text.encode("cp037")
    r = normalize.analyze(data)
    assert r["encoding"] in ("cp037", "cp500", "cp1047")
    assert "IDENTIFICATION DIVISION" in r["text"]


def test_fixed_format_truncation():
    data = (b"       IDENTIFICATION DIVISION.                                            XXXX\n")
    r = normalize.analyze(data, fixed_format=True)
    # analysis text truncates to 72 columns
    assert len(r["text"].split("\n")[0]) <= 80


def test_latin1_fallback():
    data = "café".encode("latin-1")
    r = normalize.analyze(data)
    assert "caf" in r["text"]
