"""Tests for classification and enrichment."""
from pipeline import classify, enrich, model


def test_classify_cobol_extension():
    info = classify.classify_path("prog.cbl")
    assert info["language"] == "COBOL"
    assert info["artifact"] == "program"


def test_classify_jcl_extension():
    info = classify.classify_path("job.jcl")
    assert info["language"] == "JCL"


def test_classify_fortran_extension():
    info = classify.classify_path("mod.f90")
    assert info["language"] == "FORTRAN"
    assert info["format"] == "free"


def test_classify_fixed_fortran():
    info = classify.classify_path("mod.f")
    assert info["format"] == "fixed"


def test_classify_copybook():
    info = classify.classify_path("record.cpy")
    assert info["language"] == "COBOL"
    assert info["artifact"] == "copybook"


def test_classify_content_cobol():
    text = "IDENTIFICATION DIVISION.\nPROGRAM-ID. X.\nPROCEDURE DIVISION.\n"
    info = classify.classify_content("unknown.txt", text)
    assert info["language"] == "COBOL"


def test_classify_content_detects_free_format():
    text = (
        "       IDENTIFICATION DIVISION.\n"
        "       PROGRAM-ID. X.\n"
    )
    info = classify.classify_content("unknown.txt", text)
    assert info["language"] == "COBOL"
    assert info["format"] == "fixed"


def test_readme_is_not_fortran():
    text = "# README\n\nThis project contains examples and documentation.\n"
    info = classify.classify_content("README.md", text)
    assert info["language"] == "UNKNOWN"


def test_enrich_dependencies():
    rec = model.FileRecord.empty("x.cbl", "s")
    rec.language = "COBOL"
    text = "       COPY ACCOUNT-REC.\n       CALL 'SUBPGM'.\n"
    out = enrich.enrich_record(rec, text)
    assert "ACCOUNT-REC" in out.dependencies
    assert "SUBPGM" in out.dependencies


def test_region_signals_do_not_fire_on_common_words():
    rec = model.FileRecord.empty("x.cbl", "s")
    rec.language = "COBOL"
    text = "       DISPLAY 'la de en con para'.\n"
    out = enrich.enrich_record(rec, text)
    assert "es" not in out.region_signals
    assert "fr" not in out.region_signals
