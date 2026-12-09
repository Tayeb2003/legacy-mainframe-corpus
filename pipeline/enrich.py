"""Enrichment: era evidence, region signals, domain keywords, dependencies."""
import re
from typing import List, Tuple
from .model import FileRecord


CURRENCY_PATTERNS = [
    (r"\$\s*\d", "currency:USD"),
    (r"£\s*\d", "currency:GBP"),
    (r"¥\s*\d", "currency:JPY"),
    (r"€\s*\d", "currency:EUR"),
    (r"\b(CNY|CAD|AUD|CHF|INR)\b", "currency:other"),
]

DATE_PATTERNS = [
    (r"\b\d{2}/\d{2}/\d{4}\b", "date:MM/DD/YYYY"),
    (r"\b\d{4}-\d{2}-\d{2}\b", "date:YYYY-MM-DD"),
    (r"\b\d{2}-[A-Z]{3}-\d{2}\b", "date:DD-MON-YY"),
    (r"\b\d{8}\b", "date:YYYYMMDD"),
]

INDUSTRY_KEYWORDS = {
    "banking": ["SWIFT", "ISO 8583", "BIC", "IBAN", "ACCOUNT", "TRANSACTION", "LEDGER", "CLEARING"],
    "insurance": ["POLICY", "PREMIUM", "CLAIMS", "UNDERWRIT", "REINSUR"],
    "payroll": ["PAYROLL", "SALARY", "TAX", "WAGE", "OVERTIME", "DEDUCTION"],
    "scientific": ["MATRIX", "EIGEN", "SOLVER", "LINEAR", "INTEGRAT", "DIFFERENTIAL", "MONTE CARLO", "FFT", "LAPACK"],
    "defense": ["MISSILE", "RADAR", "TARGET", "GUIDANCE", "TRAJECTORY", "BALLISTIC"],
    "telecom": ["SMS", "CDR", "SIGNALING", "SWITCH", "ROUTING", "PROTOCOL"],
    "retail": ["INVENTORY", "SKU", "POS", "RETAIL", "MERCHANT", "TRANSACTION"],
    "government": ["CIVIL", "TAX", "CENSUS", "STATISTICS", "REVENUE", "PENSION"],
}

def extract_dependencies(text: str, lang: str) -> List[str]:
    deps: List[str] = []
    if lang == "COBOL":
        deps += re.findall(r"COPY\s+([A-Za-z0-9_-]+)", text, re.I)
        deps += re.findall(r"INCLUDE\s+([A-Za-z0-9_-]+)", text, re.I)
        deps += re.findall(r"CALL\s+['\"]?([A-Za-z0-9_-]+)['\"]?", text, re.I)
    elif lang == "FORTRAN":
        deps += re.findall(r"INCLUDE\s+['\"]([^'\"]+)['\"]", text, re.I)
        deps += re.findall(r"USE\s+(\w+)", text, re.I)
        deps += re.findall(r"MODULE\s+(\w+)", text, re.I)
    elif lang == "JCL":
        deps += re.findall(r"EXEC\s+(?:P\s+)?(\S+)", text, re.I)
        deps += re.findall(r"//\s*(\S+)\s+DD\s+", text, re.I)
    return list(set(deps))


def extract_region_signals(text: str) -> Tuple[List[str], List[str]]:
    region = []
    domain = []
    lower = text.lower()
    for pat, tag in CURRENCY_PATTERNS:
        if re.search(pat, text):
            region.append(tag)
    for pat, tag in DATE_PATTERNS:
        if re.search(pat, text):
            region.append(tag)
    # Comment-language guessing was removed: single common words (de, la, e)
    # match nearly every Latin-script file and produce false region labels.
    if re.search(r"[\u3040-\u30ff\u4e00-\u9faf]", text):
        region.append("CJK")
    # industry signals
    for ind, keywords in INDUSTRY_KEYWORDS.items():
        for kw in keywords:
            if kw.lower() in lower:
                domain.append(ind)
                break
    return list(set(region)), list(set(domain))


def enrich_record(record: FileRecord, text: str) -> FileRecord:
    deps = extract_dependencies(text, record.language)
    region, domain = extract_region_signals(text)
    era, conf, evidence = detect_era_from_content(record.path, text, record.language)
    record.dependencies = deps
    record.region_signals = region
    record.domain_signals = domain
    record.era_evidence = evidence
    if era and not record.era:
        record.era = era
        record.era_confidence = conf
    return record


def detect_era_from_content(path: str, text: str, lang: str) -> Tuple[str, str, List[str]]:
    lower = text
    evidence = []
    if lang == "COBOL":
        if re.search(r"\bCOBOL-68\b", lower):
            return "COBOL-68", "high", ["COBOL-68 marker"]
        elif re.search(r"\bCOBOL-74\b", lower):
            return "COBOL-74", "high", ["COBOL-74 marker"]
        elif re.search(r"\bCOBOL-85\b", lower):
            return "COBOL-85", "high", ["COBOL-85 marker"]
        elif re.search(r"\bIDENTIFICATION DIVISION\b", lower) and "INPUT-OUTPUT SECTION" not in lower:
            return "COBOL-68", "medium", ["no INPUT-OUTPUT SECTION"]
    elif lang == "FORTRAN":
        for pat, label in FORTRAN_ERA_PATTERNS:
            if re.search(pat, lower):
                return label, "high", [label]
        if re.search(r"\bINTEGER\s*\*?\d+\b", lower) or re.search(r"\bREAL\s*\*?\d+\b", lower):
            return "FORTRAN-77", "medium", ["fixed-form size specifiers"]
    elif lang == "JCL":
        if "JOBCLASS=JES2" in lower:
            return "JCL-JES2", "medium", ["JOBCLASS=JES2"]
        elif "JOBCLASS=JES3" in lower:
            return "JCL-JES3", "medium", ["JOBCLASS=JES3"]
        return "JCL-1970s", "low", ["no JES marker"]
    return "", "low", []


FORTRAN_ERA_PATTERNS = [
    (r"\bFORTRAN\s*66\b", "FORTRAN-66"),
    (r"\bFORTRAN\s*77\b", "FORTRAN-77"),
    (r"\bFORTRAN\s*90\b", "FORTRAN-90"),
    (r"\bFORTRAN\s*95\b", "FORTRAN-95"),
    (r"\bFORTRAN\s*2003\b", "FORTRAN-2003"),
    (r"\bFORTRAN\s*2008\b", "FORTRAN-2008"),
    (r"\bFORTRAN\s*2018\b", "FORTRAN-2018"),
]
