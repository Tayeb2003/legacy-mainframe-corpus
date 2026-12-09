"""Source registry loading and validation."""
import csv
from pathlib import Path
from typing import List, Dict, Any
from .model import Source


REQUIRED_COLUMNS = [
    "source_id", "url", "access_method", "license", "license_evidence",
    "estimated_loc", "measured_loc", "languages", "era", "region",
    "redistribution", "last_checked", "risk_rating", "status",
]


def load_registry(path: Path) -> List[Source]:
    if not path.exists():
        raise FileNotFoundError(f"Registry not found: {path}")
    sources = []
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("Registry CSV has no header")
        missing = [c for c in REQUIRED_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"Registry missing required columns: {missing}")
        for row in reader:
            sources.append(Source.from_row(row))
    return sources


def validate_registry(sources: List[Source]) -> List[str]:
    errors = []
    seen_ids = set()
    for s in sources:
        if not s.source_id:
            errors.append("Empty source_id")
        if s.source_id in seen_ids:
            errors.append(f"Duplicate source_id: {s.source_id}")
        seen_ids.add(s.source_id)
        if not s.url:
            errors.append(f"{s.source_id}: Empty URL")
        if s.license not in ("unknown", "") and not s.license_evidence:
            errors.append(f"{s.source_id}: License {s.license} has no evidence")
        if s.risk_rating not in ("low", "med", "high", ""):
            errors.append(f"{s.source_id}: Invalid risk_rating {s.risk_rating}")
        if s.status not in ("planned", "approved", "fetched", "processed", "quarantined", ""):
            errors.append(f"{s.source_id}: Invalid status {s.status}")
    return errors


def write_registry(sources: List[Source], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=REQUIRED_COLUMNS)
        writer.writeheader()
        for s in sources:
            writer.writerow(s.to_row())


def add_source(sources: List[Source], new: Source) -> List[Source]:
    # Replace if exists, else append
    out = [s for s in sources if s.source_id != new.source_id]
    out.append(new)
    return out


def get_source(sources: List[Source], source_id: str) -> Source | None:
    for s in sources:
        if s.source_id == source_id:
            return s
    return None


def update_source(sources: List[Source], source_id: str, **kwargs) -> bool:
    for s in sources:
        if s.source_id == source_id:
            for k, v in kwargs.items():
                if hasattr(s, k):
                    setattr(s, k, v)
            return True
    return False
