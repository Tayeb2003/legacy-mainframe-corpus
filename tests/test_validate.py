"""Tests for validation helpers."""
from pipeline import validate


def test_jcl_pass():
    text = "//JOB1 JOB (ACCT),'X'\n//STEP1 EXEC PGM=IEFBR14\n"
    r = validate.validate_jcl(text)
    assert r["status"] == "pass"


def test_jcl_job_without_exec_fails():
    text = "//JOB1 JOB (ACCT),'X'\n//* nothing here\n"
    r = validate.validate_jcl(text)
    assert r["status"] == "fail"


def test_cobol_free_format_fixture():
    text = (
        "IDENTIFICATION DIVISION.\n"
        "PROGRAM-ID. X.\n"
        "PROCEDURE DIVISION.\n"
        "    DISPLAY 'HELLO'.\n"
        "    STOP RUN.\n"
    )
    r = validate.validate_cobol(text, {"timeout_seconds": 20}, fmt="free")
    assert r["status"] in ("pass", "tooling_missing")


def test_error_class_missing_module():
    assert validate._error_class("Fatal Error: Cannot open module file 'x.mod'") == "missing_module"
