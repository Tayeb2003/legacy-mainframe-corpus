"""Generate measured coverage, quality, reconciliation, buyer pitch, and STATE updates."""
import csv
import json
from collections import defaultdict, Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Any

from . import config

BASE = Path(__file__).parent.parent
DIST = BASE / "dist"
REPORTS = BASE / "reports"
STATE = BASE / "STATE.md"
TARGET = 10_000_000


def _load_records() -> List[dict]:
    path = DIST / "jsonl" / "files.jsonl"
    if not path.exists():
        return []
    out = []
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                out.append(json.loads(line))
    return out


def _count(records: List[dict], key, default="unknown") -> Dict[str, Dict[str, int]]:
    out = defaultdict(lambda: {"files": 0, "code": 0, "physical": 0, "comment": 0, "blank": 0})
    for r in records:
        v = r.get(key) or default
        if key == "validation" and isinstance(v, dict):
            v = v.get("status") or default
        if isinstance(v, list):
            v = ",".join(v) if v else default
        out[str(v)]["files"] += 1
        for k in ("code", "physical", "comment", "blank"):
            out[str(v)][k] += int(r.get("loc", {}).get(k, 0))
    return dict(sorted(out.items()))


def _table(title: str, counts: Dict[str, Dict[str, int]], total_code: int) -> str:
    lines = ["| Value | Files | Code LOC | Physical | Comment | Blank |", "|---|---:|---:|---:|---:|---:|"]
    for k, v in counts.items():
        pct = (100.0 * v["code"] / total_code) if total_code else 0.0
        lines.append(f"| {k} | {v['files']} | {v['code']} ({pct:.2f}%) | {v['physical']} | {v['comment']} | {v['blank']} |")
    lines.append("")
    return "\n".join(lines)


def generate() -> Dict[str, Any]:
    records = _load_records()
    total_code = sum(int(r.get("loc", {}).get("code", 0)) for r in records)
    total_phys = sum(int(r.get("loc", {}).get("physical", 0)) for r in records)
    total_comment = sum(int(r.get("loc", {}).get("comment", 0)) for r in records)
    total_blank = sum(int(r.get("loc", {}).get("blank", 0)) for r in records)
    gap = max(0, TARGET - total_code)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    by_lang = _count(records, "language")
    by_dialect = _count(records, "dialect")
    by_era = _count(records, "era")
    by_format = _count(records, "format")
    by_region = _count(records, "region_signals")
    by_license = _count(records, "license")
    by_source = _count(records, "source_id")
    by_artifact = _count(records, "artifact")
    by_validation = _count(records, "validation")

    coverage = [
        "# Coverage",
        "",
        f"_Generated: {now} from `dist/jsonl/files.jsonl` (measured, not estimated)._",
        "",
        "## Headline",
        "",
        f"- Final packaged files: **{len(records):,}**",
        f"- Code-only LOC (scc): **{total_code:,}**",
        f"- Physical lines: **{total_phys:,}**",
        f"- Comment lines: **{total_comment:,}**",
        f"- Blank lines: **{total_blank:,}**",
        f"- Target: **{TARGET:,}** code-only LOC",
        (f"- Measured margin above target: **{total_code - TARGET:,}** code-only LOC"
         if total_code >= TARGET
         else f"- Measured gap: **{gap:,}** code-only LOC"),
        "",
        "Track A (open, strict-green) is the only track with verified LOC. Track B has 0 verified LOC because no agreement has been executed; no organization has been contacted.",
        "",
        "## Language", "",
        _table("Language", by_lang, total_code),
        "## Dialect / format", "",
        _table("Dialect", by_dialect, total_code),
        "## Era", "",
        _table("Era", by_era, total_code),
        "## Source format", "",
        _table("Format", by_format, total_code),
        "## Region signals (heuristic)", "",
        _table("Region", by_region, total_code),
        "Currency and date-format signals are content heuristics, not a determination of country of origin.",
        "## License", "",
        _table("License", by_license, total_code),
        "## Artifact type", "",
        _table("Artifact", by_artifact, total_code),
        "## Source", "",
        _table("Source", by_source, total_code),
        "## Validation", "",
        _table("Validation", by_validation, total_code),
        "## Gaps",
        "",
        ("The measured corpus meets the 10M code-only target. No estimate or extrapolation is included in the headline. Coverage remains concentrated in Fortran scientific code; strict-green enterprise COBOL/JCL is still scarce."
         if total_code >= TARGET
         else "The measured corpus is below the 10M code-only target. No estimate or extrapolation is included in the headline. The primary gap is licensed enterprise COBOL/JCL, which is not available in sufficient quantity from strict-green open sources."),
        "",
    ]
    (REPORTS / "coverage.md").write_text("\n".join(coverage), encoding="utf-8")

    # Quality report
    total_files = len(records) or 1
    compile_pass = sum(1 for r in records if r.get("validation", {}).get("status") == "pass")
    compile_fail = sum(1 for r in records if r.get("validation", {}).get("status") == "fail")
    tooling_missing = sum(1 for r in records if r.get("validation", {}).get("status") == "tooling_missing")
    skipped_copybook = sum(1 for r in records if r.get("validation", {}).get("status") == "skipped_copybook")
    timed_out = sum(1 for r in records if r.get("validation", {}).get("status") == "timeout")
    err_classes = Counter(
        (r.get("validation") or {}).get("error_class", "unknown")
        for r in records if (r.get("validation") or {}).get("status") in ("fail", "timeout")
    )
    err_summary = ", ".join(f"{k}={v}" for k, v in err_classes.most_common()) or "none"
    validated = compile_pass + compile_fail + timed_out
    redacted = sum(1 for r in records if r.get("safety_status") == "redacted")
    safety_pass = sum(1 for r in records if r.get("safety_status") == "pass")

    work_path = BASE / "data" / "work" / "files.jsonl"
    work_records = []
    if work_path.exists():
        with work_path.open(encoding="utf-8") as f:
            work_records = [json.loads(line) for line in f if line.strip()]
    quarantined = sum(1 for r in work_records if r.get("safety_status") == "quarantine")
    stats_path = BASE / "data" / "work" / "stats.json"
    stats = json.loads(stats_path.read_text(encoding="utf-8")) if stats_path.exists() else {}
    review_path = BASE / "reports" / "review_summary.json"
    review = json.loads(review_path.read_text(encoding="utf-8")) if review_path.exists() else None
    if review:
        rc = review.get("counts", {})
        review_line = (
            f"Automated audit: {review.get('sample_size', 0)} files sampled "
            f"(seed {review.get('seed')}); ok={rc.get('ok', 0)}, "
            f"low={rc.get('low', 0)}, medium={rc.get('medium', 0)}, "
            f"high={rc.get('high', 0)}. Human legal/security sign-off: "
            f"{review.get('human_signoff', 'pending')}."
        )
    else:
        review_line = "No review sample has been generated for this snapshot."

    config_timeout = config.Config.get().get_validation_config().get("timeout_seconds", 20)

    quality = [
        "# Quality",
        "",
        f"_Generated: {now} from measured package records._",
        "",
        "## Compile/parse validation",
        "",
        f"- Files in package: {len(records):,}",
        f"- Validated (pass/fail/timeout): {validated:,}",
        f"- Pass: {compile_pass:,} ({100*compile_pass/max(1, validated):.2f}% of validated)",
        f"- Fail (retained and labeled): {compile_fail:,} ({100*compile_fail/max(1, validated):.2f}% of validated)",
        f"- Timed out at the {config_timeout}-second cap (retained and labeled): {timed_out:,}",
        f"- Copybooks skipped as fragments: {skipped_copybook:,}",
        f"- Tooling missing: {tooling_missing:,}",
        f"- Failure classes: {err_summary}",
        "",
        "Syntax validation is not a full z/OS, CICS, DB2, IMS, or scientific build. CICS/DB2 preprocessor dependencies and missing copybooks are expected failure classes and do not remove files from the corpus. Fortran module dependencies are a common failure class because files are checked individually.",
        "",
        "## Safety and license",
        "",
        f"- Files passing without redaction: {safety_pass:,}",
        f"- Files with redactions: {redacted:,}",
        f"- Files quarantined before packaging: {quarantined:,}",
        "- Every packaged record has a source license and per-file SHA-256.",
        "- Redacted files ship redacted audit copies; raw values are not distributed.",
        "- Strict-green policy: unknown, copyleft, proprietary, and conflicting licenses are excluded.",
        "",
        "## Deduplication",
        "",
        f"- Raw files seen: {stats.get('raw_files_seen', 0):,}",
        f"- Source-classified records before dedupe: {stats.get('records_before_dedupe', 0):,}",
        f"- Duplicates removed (exact SHA-256 + normalized signature): {stats.get('duplicates_removed', 0):,}",
        f"- Records after dedupe: {stats.get('records_after_dedupe', 0):,}",
        "",
        "Near-duplicate MinHash/LSH clustering is implemented in `pipeline/dedupe.py` but was not applied to this package. The headline therefore reflects exact and normalized deduplication only; it does not claim near-duplicate removal.",
        "",
        "## Manual review",
        "",
        "A deterministic 200-file worksheet is generated by `make review` (`reports/review_sample.csv`).",
        review_line,
        "",
        "Automated checks cover hashes, classification, license, safety rescan, and source presence. Human legal/security sign-off remains pending and is required before external delivery.",
        "",
        "## Limitations",
        "",
        "- Era, region, and domain labels are evidence-based heuristics, not ground truth.",
        "- PII/secret detection is heuristic and cannot guarantee complete recall.",
        "- Public-domain status can be jurisdiction- or component-specific.",
        "- Compile pass rates reflect local toolchains (GnuCOBOL 3.1.2, gfortran 13.x), not the original enterprise compilers.",
        "- Fortran template files (`.fypp`) and other generated/templated sources are excluded from measurement.",
        "",
    ]
    (REPORTS / "quality.md").write_text("\n".join(quality), encoding="utf-8")

    # Reconciliation
    fetched_code = sum(int(r.get("loc", {}).get("code", 0)) for r in work_records)
    cleared = [r for r in work_records if r.get("license_status") == "cleared"]
    cleared_code = sum(int(r.get("loc", {}).get("code", 0)) for r in cleared)
    safety = [r for r in cleared if r.get("safety_status") in ("pass", "redacted")]
    safety_code = sum(int(r.get("loc", {}).get("code", 0)) for r in safety)

    def _sum(rows, key):
        return sum(int(r.get("loc", {}).get(key, 0)) for r in rows)

    with (REPORTS / "reconciliation.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stage", "files", "physical_lines", "code_loc", "comment_loc", "blank_loc", "reason_removed"])
        w.writerow(["raw-files-seen", stats.get("raw_files_seen", 0), "", "", "", "", ""])
        w.writerow(["source-candidates", stats.get("source_candidates", 0), "", "", "", "",
                    "unsupported/non-source extensions excluded"])
        w.writerow(["deduplicated", len(work_records),
                    _sum(work_records, "physical"), fetched_code,
                    _sum(work_records, "comment"), _sum(work_records, "blank"),
                    f"{stats.get('duplicates_removed', 0)} exact/normalized duplicates"])
        w.writerow(["license-cleared", len(cleared), _sum(cleared, "physical"), cleared_code,
                    _sum(cleared, "comment"), _sum(cleared, "blank"),
                    "unknown/yellow/red license"])
        w.writerow(["safety-cleared", len(safety), _sum(safety, "physical"), safety_code,
                    _sum(safety, "comment"), _sum(safety, "blank"), "quarantined"])
        w.writerow(["final-package", len(records), total_phys, total_code, total_comment, total_blank, "dedupe/selection"])

    # Buyer pitch
    target = 10_000_000
    if total_code >= target:
        status_line = (
            f"The package contains **{len(records):,} files** and **{total_code:,} code-only LOC** "
            f"under a strict green-license policy, meeting the 10M target with a margin of "
            f"**{total_code - target:,} LOC**.")
    else:
        status_line = (
            f"The package contains **{len(records):,} files** and **{total_code:,} code-only LOC** "
            f"under a strict green-license policy. It is **{gap:,} LOC short** of the 10M target.")
    pitch = [
        "# Buyer pitch — measured corpus",
        "",
        f"_Measured {now}. No estimates in this document._",
        "",
        status_line,
        "",
        "## What is valuable",
        "",
        "- Measured, per-file provenance and SHA-256 hashes.",
        "- Strict license ledger: every packaged file has a known green license basis.",
        "- Cross-file dependency edges for COBOL COPY/CALL and JCL EXEC/PROC where present.",
        "- Era/dialect labels with confidence and evidence, not silent guesses.",
        "- Safety quarantine and redaction audit separate from the clean package.",
        "",
        "## What it lacks",
        "",
        "- Large volumes of real enterprise COBOL/JCL; open strict-green sources are thin.",
        "- Broad non-US/non-English coverage.",
        "- A completed human legal/security review and counsel sign-off (required before delivery).",
        "- Track B licensed estate data; prospects are drafts only and no agreement exists.",
        "",
        "## Fit",
        "",
        "Useful for code-understanding, dialect classification, and cross-file mainframe graph experiments at the current scale. It is not a substitute for a 10M-line production mainframe corpus.",
        "",
    ]
    (REPORTS / "buyer_pitch.md").write_text("\n".join(pitch), encoding="utf-8")

    # Update the source registry with measured per-source LOC.
    from . import registry as reg
    registry_path = BASE / "sources" / "registry.csv"
    if registry_path.exists():
        sources = reg.load_registry(registry_path)
        by_source_code = {k: v["code"] for k, v in by_source.items()}
        for s in sources:
            if s.source_id in by_source_code:
                s.measured_loc = by_source_code[s.source_id]
                s.status = "processed"
            elif s.status == "fetched":
                s.measured_loc = 0
        reg.write_registry(sources, registry_path)

    return {
        "records": len(records), "code_loc": total_code, "gap": gap,
        "by_language": by_lang, "now": now,
    }


if __name__ == "__main__":
    print(json.dumps(generate(), indent=2))
