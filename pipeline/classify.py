"""Language, dialect, era, format, and artifact classification."""
import os
import re
from typing import Dict, List, Optional, Tuple

EXTENSION_LANGUAGE = {
    ".cob": "COBOL",
    ".cbl": "COBOL",
    ".cpy": "COBOL",
    ".cobol": "COBOL",
    ".ccp": "COBOL",
    ".jcl": "JCL",
    ".jcls": "JCL",
    ".f": "FORTRAN",
    ".for": "FORTRAN",
    ".f77": "FORTRAN",
    ".f90": "FORTRAN",
    ".f95": "FORTRAN",
    ".f03": "FORTRAN",
    ".f08": "FORTRAN",
    ".f18": "FORTRAN",
}

# Files that are source templates or generated and not measured as raw source.
SKIP_EXTENSIONS = {".fypp", ".inc", ".h", ".hpp", ".c", ".cc", ".cpp", ".py"}

FIXED_EXTENSIONS = {".f", ".for", ".f77"}

COBOL_DIALECT_PATTERNS = [
    (r"\bCOBOL-68\b", "COBOL-68"),
    (r"\bCOBOL-74\b", "COBOL-74"),
    (r"\bCOBOL-85\b", "COBOL-85"),
    (r"\bEnterprise COBOL\b", "IBM-Enterprise"),
]

FORTRAN_ERA_PATTERNS = [
    (r"\bFORTRAN\s*66\b", "FORTRAN-66"),
    (r"\bFORTRAN\s*77\b", "FORTRAN-77"),
    (r"\bFORTRAN\s*90\b", "FORTRAN-90"),
    (r"\bFORTRAN\s*95\b", "FORTRAN-95"),
    (r"\bFORTRAN\s*2003\b", "FORTRAN-2003"),
    (r"\bFORTRAN\s*2008\b", "FORTRAN-2008"),
    (r"\bFORTRAN\s*2018\b", "FORTRAN-2018"),
]

JCL_JOBCLASS_PATTERNS = [
    (r"JOBCLASS=JES2", "JES2"),
    (r"JOBCLASS=JES3", "JES3"),
]

JCL_PROC_PATTERNS = [
    (r"\bEXEC\s+P\s+(\S+)", "PROC-step"),
    (r"\bEXEC\s+(\S+)", "EXEC-step"),
]

FORTRAN_CODE_PATTERNS = [
    r"^\s*(?:program|subroutine|function|module|contains|implicit\s+none|"
    r"integer|real|double\s+precision|complex|logical|character|common|"
    r"dimension|parameter|data|save|external|use|interface|type\s*::)\b",
    r"^\s*(?:end\s+(?:program|subroutine|function|module|do|if)\b|return\b|"
    r"call\s+\w+|allocate\s*\(|deallocate\s*\()",
    r"^\s*[Cc*!]\s",
]


def _first(patterns, text):
    for pat, label in patterns:
        if re.search(pat, text):
            return label
    return None


def _artifact_hint(path: str, lang: str) -> str:
    name = path.lower()
    ext = os.path.splitext(name)[1]
    if lang == "COBOL":
        if ext == ".cpy" or "copybook" in name or "/copy/" in name:
            return "copybook"
        return "program"
    if lang == "JCL":
        return "jcl-proc" if "proc" in name else "jcl"
    if lang == "FORTRAN":
        if "include" in name or ext in (".inc", ".h"):
            return "include"
        if "/test" in name or "test_" in name:
            return "test"
        return "source"
    return "source"


def detect_cobol_format(text: str) -> str:
    """Return 'fixed' or 'free' for COBOL source.

    Fixed-format source has a six-column sequence area, a one-column indicator,
    and Area A/B code starting in column 8. Free-format source puts divisions
    and verbs near column 1 and uses ``*>`` comments.
    """
    lines = text.splitlines()
    code_lines = [ln for ln in lines if ln.strip()]
    if not code_lines:
        return "free"
    fixed = 0
    free = 0
    for ln in code_lines:
        if re.match(r"^[ ]{6}[*/\-]", ln) or re.match(r"^[ ]{0,6}\*", ln):
            fixed += 1
            continue
        if re.match(r"^[ ]{7}\S", ln):
            fixed += 1
        elif re.match(r"^\S", ln) or re.match(r"^[ ]{1,4}\S", ln):
            free += 1
    return "fixed" if fixed > free else "free"


def detect_fortran_format(path: str, text: str) -> str:
    ext = os.path.splitext(path.lower())[1]
    if ext in FIXED_EXTENSIONS:
        return "fixed"
    if ext in (".f90", ".f95", ".f03", ".f08", ".f18"):
        return "free"
    if re.search(r"^[Cc*]\s", text, re.M):
        return "fixed"
    return "free"


def detect_cobol_era(text: str, fmt: str) -> Tuple[str, str]:
    explicit = _first(COBOL_DIALECT_PATTERNS, text)
    if explicit:
        return explicit, "high"
    upper = text.upper()
    if "IDENTIFICATION DIVISION" not in upper:
        return "", "low"
    # Evidence-based heuristics only. Modern constructs imply later standards.
    if re.search(r"\bEND-(?:IF|PERFORM|EVALUATE)\b", upper) or re.search(
        r"\bEVALUATE\b", upper
    ):
        return "COBOL-85+", "medium"
    if re.search(r"\bINPUT-OUTPUT\s+SECTION\b", upper) or re.search(
        r"\bFILE\s+CONTROL\b", upper
    ):
        return "COBOL-74+", "low"
    return "COBOL-68+", "low"


def classify_path(path: str) -> Optional[Dict]:
    """Classify by file extension when known."""
    _, ext = os.path.splitext(path)
    ext = ext.lower()
    if ext in SKIP_EXTENSIONS:
        return {
            "language": "SKIP",
            "dialect": "",
            "era": "",
            "artifact": "template",
            "format": "",
        }
    lang = EXTENSION_LANGUAGE.get(ext)
    if not lang:
        return None
    if lang == "COBOL":
        dialect = _first(COBOL_DIALECT_PATTERNS, "")
        return {
            "language": lang,
            "dialect": dialect or "COBOL",
            "era": "",
            "artifact": _artifact_hint(path, lang),
            "format": "",
        }
    if lang == "JCL":
        jc = _first(JCL_JOBCLASS_PATTERNS, "")
        return {
            "language": lang,
            "dialect": jc or "JCL",
            "era": "",
            "artifact": _artifact_hint(path, lang),
            "format": "",
        }
    if lang == "FORTRAN":
        era = _first(FORTRAN_ERA_PATTERNS, "")
        fmt = detect_fortran_format(path, "")
        return {
            "language": lang,
            "dialect": "FORTRAN",
            "era": era or "",
            "artifact": _artifact_hint(path, lang),
            "format": fmt,
        }
    return None


def _looks_like_fortran(text: str) -> bool:
    hits = 0
    for pat in FORTRAN_CODE_PATTERNS:
        if re.search(pat, text, re.M | re.I):
            hits += 1
    return hits >= 2


def classify_content(path: str, text: str) -> Dict:
    """Content-based classification when the extension is unknown.

    Returns language UNKNOWN unless there is real source evidence; this keeps
    READMEs, data files, and documentation out of the measured corpus.
    """
    upper = text.upper()
    info = {
        "language": "UNKNOWN",
        "dialect": "",
        "era": "",
        "artifact": "unknown",
        "format": "",
        "confidence": "low",
    }
    has_cob = bool(re.search(r"\bIDENTIFICATION DIVISION\b", upper))
    has_procedure = bool(re.search(r"\bPROCEDURE DIVISION\b", upper))
    has_program_id = bool(re.search(r"\bPROGRAM-ID\b", upper))
    if has_cob and (has_procedure or has_program_id):
        fmt = detect_cobol_format(text)
        era, conf = detect_cobol_era(text, fmt)
        info.update(
            language="COBOL",
            dialect="COBOL",
            era=era,
            artifact=_artifact_hint(path, "COBOL"),
            format=fmt,
            confidence="medium",
        )
        return info

    jcl_lines = len(re.findall(r"^\s*//", text, re.M))
    if jcl_lines >= 2 and re.search(r"^\s*//\S+\s+(?:JOB|EXEC|DD|PROC)\b", text, re.M | re.I):
        jc = _first(JCL_JOBCLASS_PATTERNS, text.upper())
        info.update(
            language="JCL",
            dialect=jc or "JCL",
            era="JCL",
            artifact=_artifact_hint(path, "JCL"),
            format="jcl",
            confidence="medium",
        )
        return info

    if _looks_like_fortran(text):
        fmt = detect_fortran_format(path, text)
        era = _first(FORTRAN_ERA_PATTERNS, upper)
        info.update(
            language="FORTRAN",
            dialect="FORTRAN",
            era=era or "",
            artifact=_artifact_hint(path, "FORTRAN"),
            format=fmt,
            confidence="low",
        )
    return info


def detect_era_from_content(path: str, text: str, lang: str) -> Tuple[str, str, List[str]]:
    """Return (era, confidence, evidence)."""
    upper = text.upper()
    if lang == "COBOL":
        era, conf = detect_cobol_era(text, detect_cobol_format(text))
        if era:
            return era, conf, [f"standard marker: {era}"]
    elif lang == "FORTRAN":
        m = _first(FORTRAN_ERA_PATTERNS, upper)
        if m:
            return m, "high", [m]
        if re.search(r"\bINTEGER\s*\*?\d+\b", upper) or re.search(r"\bREAL\s*\*?\d+\b", upper):
            return "FORTRAN-77", "medium", ["fixed-form size specifiers"]
    elif lang == "JCL":
        if "JOBCLASS=JES2" in upper:
            return "JCL-JES2", "medium", ["JOBCLASS=JES2"]
        if "JOBCLASS=JES3" in upper:
            return "JCL-JES3", "medium", ["JOBCLASS=JES3"]
    return "", "low", []
