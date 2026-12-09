"""Validation stage: syntax checks for COBOL, Fortran, JCL."""
import os
import re
import subprocess
import tempfile
from typing import Dict


def _run(cmd, text: str, timeout: int, suffix: str) -> Dict:
    result = {"status": "tooling_missing", "passed": None, "error_class": "", "detail": ""}
    fd, path = tempfile.mkstemp(suffix=suffix)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(text)
        cmd = cmd + [path]
        try:
            r = subprocess.run(cmd, capture_output=True, timeout=timeout)
        except FileNotFoundError:
            result["status"] = "tooling_missing"
            result["error_class"] = "compiler_not_found"
            return result
        except subprocess.TimeoutExpired:
            result["status"] = "timeout"
            result["error_class"] = "timeout"
            return result
        passed = r.returncode == 0
        err = r.stderr.decode("utf-8", errors="replace")
        result["passed"] = passed
        result["status"] = "pass" if passed else "fail"
        result["error_class"] = _error_class(err)
        result["detail"] = err[:800]
        return result
    finally:
        try:
            os.unlink(path)
        except OSError:
            pass


def validate_cobol(text: str, config: Dict, fmt: str = "fixed") -> Dict:
    """Run ``cobc -fsyntax-only`` in the detected source format."""
    cobc = config.get("cobc_cmd", "cobc")
    mode = "-free" if fmt == "free" else "-fixed"
    return _run([cobc, "-fsyntax-only", mode], text,
                config.get("timeout_seconds", 20), ".cbl")


def validate_fortran(text: str, config: Dict, fmt: str = "free") -> Dict:
    """Run ``gfortran -fsyntax-only`` in the detected source form."""
    gfortran = config.get("gfortran_cmd", "gfortran")
    if fmt == "fixed":
        mode = ["-ffixed-form", "-ffixed-line-length-0"]
        suffix = ".f"
    else:
        mode = ["-ffree-form", "-ffree-line-length-none"]
        suffix = ".f90"
    return _run([gfortran, "-fsyntax-only", "-cpp"] + mode, text,
                config.get("timeout_seconds", 20), suffix)


def validate_jcl(text: str) -> Dict:
    """Heuristic JCL validation: every JOB must have EXEC steps."""
    jobs = re.findall(r"^//\s*(\S+)\s+JOB\b", text, re.M)
    execs = re.findall(r"^//\s*\S+\s+EXEC\b", text, re.M)
    status = "pass" if execs or not jobs else "fail"
    return {
        "status": status,
        "passed": status == "pass",
        "error_class": "" if status == "pass" else "no_exec_step",
        "detail": f"jobs={len(jobs)} exec_steps={len(execs)}",
    }


def _error_class(err: str) -> str:
    low = err.lower()
    if "cannot open module file" in low or "module file" in low:
        return "missing_module"
    if "copybook" in low or "copy " in low or "copybook not found" in low:
        return "missing_copybook"
    if "exec cics" in low or "cics" in low:
        return "preprocessor_needed"
    if "unclassifiable statement" in low or "syntax error" in low:
        return "syntax"
    if "no such file" in low or "file not found" in low:
        return "missing_dependency"
    if "procedure division" in low:
        return "no_procedure_division"
    return "unknown"
