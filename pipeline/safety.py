"""Safety scanning: PII, secrets, export-control, license conflicts."""
import re
import hashlib
from pathlib import Path
from typing import List, Dict, Any, Tuple
from .config import load_safety_config
from .model import SafetyFinding


class SafetyScanner:
    def __init__(self):
        cfg = load_safety_config()
        self.rules = cfg.get("rules", [])
        self.binary_cfg = cfg.get("binary", {})

    def scan_file(self, path: str, text: str, sha256_raw: str) -> Tuple[List[SafetyFinding], str, Dict[str, Any]]:
        """Return (findings, action, redactions). Action: 'pass', 'redact', 'quarantine'."""
        findings: List[SafetyFinding] = []
        redactions: Dict[str, List[Dict]] = {}
        quarantine = False
        for rule in self.rules:
            rule_id = rule.get("id", "")
            pattern = rule.get("pattern", "")
            action = rule.get("action", "flag")
            severity = rule.get("severity", "medium")
            category = rule.get("category", "")
            validator = rule.get("validator")
            allow = rule.get("allow", [])
            try:
                for m in re.finditer(pattern, text):
                    match_text = m.group(0)
                    if match_text in allow:
                        continue
                    if validator == "luhn" and not self._luhn_check(match_text):
                        continue
                    line_no = text[:m.start()].count("\n") + 1
                    col = m.start() - text.rfind("\n", 0, m.start())
                    match_hash = hashlib.sha256(match_text.encode()).hexdigest()[:16]
                    finding = SafetyFinding(
                        rule_id=rule_id,
                        category=category,
                        severity=severity,
                        action=action,
                        match=match_text,
                        match_hash=match_hash,
                        file_path=path,
                        line=line_no,
                        column=col,
                    )
                    findings.append(finding)
                    if action == "redact":
                        redactions.setdefault(str(line_no), []).append({
                            "start": m.start(),
                            "end": m.end(),
                            "replacement": "<REDACTED>",
                            "rule": rule_id,
                        })
                    elif action in ("quarantine", "quarantine_delete_raw"):
                        quarantine = True
            except re.error:
                pass
        # binary checks
        if self.binary_cfg.get("nul_bytes") == "quarantine":
            if b"\x00" in text.encode("utf-8", errors="ignore"):
                quarantine = True
                findings.append(SafetyFinding(
                    rule_id="BIN001", category="binary", severity="high",
                    action="quarantine", match="", match_hash="",
                    file_path=path, line=0, column=0,
                ))
        action = "quarantine" if quarantine else ("redact" if redactions else "pass")
        return findings, action, redactions

    def _luhn_check(self, s: str) -> bool:
        digits = [int(c) for c in s if c.isdigit()]
        if not digits:
            return False
        total = 0
        for i, d in enumerate(reversed(digits)):
            if i % 2 == 1:
                d *= 2
                if d > 9:
                    d -= 9
            total += d
        return total % 10 == 0


_SCANNER = None


def scan_file(path: str, text: str, sha256_raw: str) -> Tuple[List[SafetyFinding], str, Dict[str, Any]]:
    global _SCANNER
    if _SCANNER is None:
        _SCANNER = SafetyScanner()
    return _SCANNER.scan_file(path, text, sha256_raw)


def apply_redactions(text: str, redactions: Dict[str, List[Dict]]) -> str:
    """Apply redactions line by line."""
    lines = text.split("\n")
    for line_str, reds in redactions.items():
        try:
            idx = int(line_str) - 1
            if 0 <= idx < len(lines):
                line = lines[idx]
                for r in sorted(reds, key=lambda x: x["start"], reverse=True):
                    s, e = r["start"], r["end"]
                    if s <= len(line):
                        lines[idx] = line[:s] + r["replacement"] + line[e:]
        except (ValueError, IndexError):
            pass
    return "\n".join(lines)


_LICENSE_CFG = None

# Deliberately strong markers only: standard license grant language, not a
# stray mention of another project's name.
LICENSE_MARKERS = {
    "MIT": r"permission is hereby granted, free of charge",
    "BSD-2-Clause": r"redistribution and use in source and binary forms",
    "BSD-3-Clause": r"neither the name of .* nor the names of its contributors",
    "Apache-2.0": r"licensed under the apache license, version 2\.0",
    "ISC": r"permission to use, copy, modify, and/or distribute this software",
    "Zlib": r"this software is provided 'as-is'",
    "GPL-2.0-only": r"gnu general public license.*version 2",
    "GPL-3.0-only": r"gnu general public license.*version 3",
    "LGPL-2.1-only": r"gnu lesser general public license.*version 2\.1",
    "LGPL-3.0-only": r"gnu lesser general public license.*version 3",
    "AGPL-3.0-only": r"gnu affero general public license",
    "MPL-2.0": r"mozilla public license,? version 2\.0",
    "EPL-2.0": r"eclipse public license.*version 2\.0",
}


def detect_file_licenses(text: str) -> List[str]:
    """Return strong license markers found in a file header/body."""
    found = []
    for spdx, pattern in LICENSE_MARKERS.items():
        if re.search(pattern, text[:20000], re.IGNORECASE):
            found.append(spdx)
    return found


def check_license_conflict(repo_license: str, file_header: str) -> Dict[str, Any]:
    """Compare repo-level license with file-level header markers."""
    detected = detect_file_licenses(file_header)
    conflict = False
    if repo_license and detected and repo_license not in detected:
        conflict = True
    return {"conflict": conflict, "repo_license": repo_license, "file_licenses": detected}

