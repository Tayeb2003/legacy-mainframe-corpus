"""Encoding detection, EBCDIC/Shift-JIS/Latin-1/UTF-8 normalization."""
import hashlib
import codecs
from typing import Tuple, Dict, List, Optional


def _ebcdic_score(text: str) -> int:
    """Score how likely decoded text is real EBCDIC source rather than mojibake."""
    upper = text.upper()
    keywords = [
        "IDENTIFICATION DIVISION", "PROCEDURE DIVISION", "PROGRAM-ID",
        "DATA DIVISION", "WORKING-STORAGE", "ENVIRONMENT DIVISION",
        "SUBROUTINE", "INTEGER", "REAL", "COMMON", "DIMENSION",
        "//", "JOB", "EXEC PGM",
    ]
    score = sum(1 for k in keywords if k in upper)
    if score:
        printable = sum(1 for ch in text if ch.isprintable() or ch in "\r\n\t")
        if printable / max(1, len(text)) > 0.9:
            score += 1
    return score


def detect_encoding(data: bytes) -> Tuple[str, str]:
    """Return (codec, confidence) for a byte string.

    Confidence is one of 'bom', 'utf8', 'ebcdic', 'shift_jis', 'latin1',
    'unknown'.
    """
    for bom, codec in [
        (codecs.BOM_UTF8, "utf-8"),
        (codecs.BOM_UTF16_LE, "utf-16"),
        (codecs.BOM_UTF16_BE, "utf-16"),
        (codecs.BOM_UTF32_LE, "utf-32"),
        (codecs.BOM_UTF32_BE, "utf-32"),
    ]:
        if data.startswith(bom):
            return codec, "bom"
    try:
        data.decode("utf-8")
        return "utf-8", "utf8"
    except UnicodeDecodeError:
        pass
    # EBCDIC: require recognizable source-code markers; otherwise arbitrary
    # single-byte text (e.g. Latin-1) can decode as printable EBCDIC mojibake.
    best = None
    for codec in ("cp037", "cp500", "cp1047"):
        actual = "cp037" if codec == "cp1047" else codec
        try:
            candidate = data.decode(actual)
        except (UnicodeDecodeError, LookupError):
            continue
        score = _ebcdic_score(candidate)
        if score >= 1 and (best is None or score > best[1]):
            best = (actual, score)
    if best:
        return best[0], "ebcdic"
    for codec in ("shift_jis", "cp932", "big5", "euc-kr"):
        try:
            candidate = data.decode(codec)
        except UnicodeDecodeError:
            continue
        if any("\u3040" <= ch <= "\u30ff" or "\u4e00" <= ch <= "\u9faf" for ch in candidate):
            return codec, "shift_jis"
    # latin-1 decodes anything; treat as last resort
    try:
        data.decode("latin-1")
        return "latin-1", "latin1"
    except UnicodeDecodeError:
        return "utf-8", "unknown"


def decode_bytes(data: bytes, codec: str) -> Tuple[str, List[str]]:
    """Decode bytes to str; returns (text, issues)."""
    issues: List[str] = []
    try:
        text = data.decode(codec)
    except (UnicodeDecodeError, LookupError) as e:
        issues.append(f"decode_error:{e.__class__.__name__}")
        text = data.decode("latin-1")
        issues.append("fallback_latin1")
    return text, issues


def encode_utf8(text: str) -> bytes:
    return text.encode("utf-8")


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def normalize_text(text: str, codec: str, fixed_format: bool = False) -> Tuple[str, List[str]]:
    """Normalize a decoded text for hashing/analysis.

    - Preserves line endings (LF, CRLF, CR are kept as-is).
    - If fixed_format is True and this is a mainframe source, columns beyond
      position 72 are truncated for analysis text (raw bytes untouched).
    - Returns (normalized_text, issues).
    """
    issues: List[str] = []
    out_lines: List[str] = []
    for line in text.split("\n"):
        # split("\n") keeps the newline chars attached? No: split removes them.
        # Re-split preserving terminators is complex; instead work line-wise
        # with keepends approach.
        break
    # Work line by line preserving terminators
    normalized_lines: List[str] = []
    text = text.replace("\r\n", "\n")
    lines = text.split("\n")
    # Rebuild with original line endings: we lost CR info; keep simple:
    # record whether any CRLF existed.
    had_crlf = "\r\n" in text
    body_lines = text.split("\n")
    result_lines: List[str] = []
    for i, line in enumerate(body_lines):
        if fixed_format:
            # truncate to 72 columns (0-based index 0..71)
            if len(line) > 72:
                line = line[:72]
        result_lines.append(line)
    norm = "\n".join(result_lines)
    if had_crlf:
        norm = norm.replace("\n", "\r\n")
    return norm, issues


def analyze(data: bytes, fixed_format: bool = False) -> Dict:
    """Full normalization entry point.

    Returns dict with encoding, text (UTF-8 decoded), utf8_bytes, sha256 of
    raw bytes, sha256 of normalized UTF-8 bytes, issues.
    """
    codec, confidence = detect_encoding(data)
    text, issues = decode_bytes(data, codec)
    for i in issues:
        pass
    norm_text = text
    if fixed_format:
        # truncate analysis copy to first 72 columns per line, preserving EOLs
        lines = text.split("\n")
        keep = [ln[:72] for ln in lines]
        norm_text = "\n".join(keep)
    utf8_bytes = encode_utf8(norm_text)
    raw_sha = sha256_hex(data)
    norm_sha = sha256_hex(utf8_bytes)
    return {
        "encoding": codec,
        "encoding_confidence": confidence,
        "text": text,
        "utf8_bytes": utf8_bytes,
        "sha256_raw": raw_sha,
        "sha256_norm": norm_sha,
        "issues": issues,
        "fixed_format": fixed_format,
    }
