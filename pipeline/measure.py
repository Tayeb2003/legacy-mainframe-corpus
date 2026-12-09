"""Measurement stage: run scc per normalized file and update record LOC."""
import json
import subprocess
from pathlib import Path
from typing import Dict, List

from .model import FileRecord


def _measure_one(path: Path) -> Dict:
    """Run scc --format json on a single file. Returns dict with code/comment/blank/physical."""
    try:
        r = subprocess.run(
            ["scc", "--format", "json", str(path)],
            capture_output=True, text=True, timeout=60,
        )
        if r.returncode != 0:
            return {}
        data = json.loads(r.stdout)
        if isinstance(data, dict):
            data = [data]
        for entry in data:
            if isinstance(entry, dict) and entry.get("Count", 0) >= 1:
                return {
                    "physical": int(entry.get("Lines", 0)),
                    "code": int(entry.get("Code", 0)),
                    "comment": int(entry.get("Comment", 0)),
                    "blank": int(entry.get("Blank", 0)),
                }
        # fallback: first entry
        if data and isinstance(data[0], dict):
            e = data[0]
            return {
                "physical": int(e.get("Lines", 0)),
                "code": int(e.get("Code", 0)),
                "comment": int(e.get("Comment", 0)),
                "blank": int(e.get("Blank", 0)),
            }
    except Exception:
        pass
    return {}


def measure_all(work_manifest: Path, normalized_root: Path) -> Dict:
    """Read work manifest, measure each file, write updated records back."""
    records: List[FileRecord] = []
    with work_manifest.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                records.append(FileRecord.from_jsonl(line))

    totals = {"physical": 0, "code": 0, "comment": 0, "blank": 0}
    for r in records:
        norm_path = Path(r.normalized_path)
        if not norm_path.exists():
            continue
        m = _measure_one(norm_path)
        if m:
            r.loc = m
            for k in totals:
                totals[k] += m.get(k, 0)

    # rewrite work manifest
    with work_manifest.open("w", encoding="utf-8") as f:
        for r in records:
            f.write(r.to_jsonl() + "\n")

    return {"totals": totals, "records": len(records)}


if __name__ == "__main__":
    base = Path(__file__).parent.parent
    work = base / "data" / "work" / "files.jsonl"
    norm_root = base / "data" / "normalized"
    result = measure_all(work, norm_root)
    print(json.dumps(result, indent=2))
