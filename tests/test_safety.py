"""Tests for safety scanning."""
from pipeline import safety


def test_secret_quarantine():
    findings, action, redactions = safety.scan_file(
        "job.jcl", "//SYSIN DD *\n//PASSWORD = S3CRETVALUE\n", "abc"
    )
    assert action in ("quarantine", "redact")
    assert findings


def test_cobol_field_reference_not_secret():
    findings, action, redactions = safety.scan_file(
        "prog.cbl", "       MOVE WS-USER-PWD TO PWD\n", "abc"
    )
    assert action == "pass"


def test_email_redaction():
    findings, action, redactions = safety.scan_file(
        "prog.cbl", "* AUTHOR. jane.doe@example.com\n", "abc"
    )
    assert action in ("redact", "quarantine")
    assert findings


def test_clean_file():
    findings, action, redactions = safety.scan_file(
        "prog.cbl", "IDENTIFICATION DIVISION.\nPROGRAM-ID. X.\n", "abc"
    )
    assert action == "pass"


def test_export_control():
    findings, action, redactions = safety.scan_file(
        "x.f90", "! ITAR controlled missile guidance\n", "abc"
    )
    assert action == "quarantine"


def test_scientific_decimal_not_payment_card():
    text = "X = 26.553841269634976*RH + 2913.499196899548*h6\n"
    findings, action, redactions = safety.scan_file("x.f90", text, "abc")
    assert action == "pass"


def test_separated_payment_card_is_quarantined():
    findings, action, redactions = safety.scan_file(
        "x.f90", 'CARD = "4111 1111 1111 1111"\n', "abc"
    )
    assert action == "quarantine"


def test_internal_api_comment_not_confidential_marking():
    text = "!! The current state of the particle. For internal use only.\n"
    findings, action, redactions = safety.scan_file("x.f90", text, "abc")
    assert action == "pass"


def test_proprietary_marking_is_quarantined():
    findings, action, redactions = safety.scan_file(
        "x.f90", "! Proprietary and confidential. Do not distribute.\n", "abc"
    )
    assert action == "quarantine"
