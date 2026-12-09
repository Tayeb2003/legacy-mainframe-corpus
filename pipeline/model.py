"""Data models for the pipeline."""
from dataclasses import dataclass, field, asdict
from typing import List, Dict, Any, Optional
import json


@dataclass
class Source:
    source_id: str
    url: str
    access_method: str
    license: str
    license_evidence: str
    estimated_loc: int
    measured_loc: int
    languages: List[str]
    era: str
    region: List[str]
    redistribution: str
    last_checked: str
    risk_rating: str
    status: str
    access: Dict[str, Any] = field(default_factory=dict)

    @staticmethod
    def from_row(row: Dict[str, str]) -> "Source":
        def parse_int(v: str) -> int:
            try:
                return int(v)
            except (ValueError, TypeError):
                return 0
        def parse_list(v: str) -> List[str]:
            return [x.strip() for x in v.split(";") if x.strip()] if v else []
        return Source(
            source_id=row.get("source_id", ""),
            url=row.get("url", ""),
            access_method=row.get("access_method", ""),
            license=row.get("license", ""),
            license_evidence=row.get("license_evidence", ""),
            estimated_loc=parse_int(row.get("estimated_loc", "0")),
            measured_loc=parse_int(row.get("measured_loc", "0")),
            languages=parse_list(row.get("languages", "")),
            era=row.get("era", ""),
            region=parse_list(row.get("region", "")),
            redistribution=row.get("redistribution", ""),
            last_checked=row.get("last_checked", ""),
            risk_rating=row.get("risk_rating", ""),
            status=row.get("status", ""),
            access={},
        )

    def to_row(self) -> Dict[str, str]:
        def join(lst: List[str]) -> str:
            return ";".join(lst) if lst else ""
        return {
            "source_id": self.source_id,
            "url": self.url,
            "access_method": self.access_method,
            "license": self.license,
            "license_evidence": self.license_evidence,
            "estimated_loc": str(self.estimated_loc),
            "measured_loc": str(self.measured_loc),
            "languages": join(self.languages),
            "era": self.era,
            "region": join(self.region),
            "redistribution": self.redistribution,
            "last_checked": self.last_checked,
            "risk_rating": self.risk_rating,
            "status": self.status,
        }


@dataclass
class FileRecord:
    path: str
    source_id: str
    language: str
    dialect: str
    era: str
    era_confidence: str
    artifact: str
    byte_size: int
    line_count: int
    sha256_raw: str
    sha256_norm: str
    validation: Dict[str, Any]
    loc: Dict[str, int]
    license: str
    license_status: str
    safety_status: str
    redactions: List[Dict[str, Any]]
    flags: List[str]
    dependencies: List[str]
    era_evidence: List[str]
    region_signals: List[str]
    domain_signals: List[str]
    normalized_path: str
    sha256_original: str

    @staticmethod
    def empty(path: str, source_id: str) -> "FileRecord":
        return FileRecord(
            path=path,
            source_id=source_id,
            language="UNKNOWN",
            dialect="",
            era="",
            era_confidence="low",
            artifact="",
            byte_size=0,
            line_count=0,
            sha256_raw="",
            sha256_norm="",
            validation={"status": "pending", "error_class": ""},
            loc={"physical": 0, "code": 0, "comment": 0, "blank": 0},
            license="unknown",
            license_status="pending",
            safety_status="pending",
            redactions=[],
            flags=[],
            dependencies=[],
            era_evidence=[],
            region_signals=[],
            domain_signals=[],
            normalized_path="",
            sha256_original="",
        )

    def to_jsonl(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))

    @staticmethod
    def from_jsonl(line: str) -> "FileRecord":
        d = json.loads(line)
        return FileRecord(**d)


@dataclass
class SafetyFinding:
    rule_id: str
    category: str
    severity: str
    action: str
    match: str
    match_hash: str
    file_path: str
    line: int
    column: int

    def to_jsonl(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))


@dataclass
class DedupCluster:
    cluster_id: str
    representative_sha256: str
    members: List[str]  # sha256_norm of members
    size: int

    def to_jsonl(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))


@dataclass
class LocResult:
    language: str
    files: int
    physical: int
    code: int
    comment: int
    blank: int
    complexity: float

    def to_jsonl(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))


@dataclass
class ReconciliationRow:
    stage: str
    files: int
    physical_lines: int
    code_loc: int
    comment_loc: int
    blank_loc: int
    bytes: int
    reason_removed: str

    def to_jsonl(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))
