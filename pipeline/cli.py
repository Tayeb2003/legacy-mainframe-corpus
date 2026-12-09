"""Command-line interface for the legacy corpus pipeline."""
import argparse
import csv
import hashlib
import json
import logging
import subprocess
import sys
from pathlib import Path

from . import config, model, registry
from . import package as pkg

LOG = logging.getLogger("legacy_corpus")


def _setup_logging() -> None:
    """Configure structured logging to stderr once per process."""
    if LOG.handlers:
        return
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(
        logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s"))
    LOG.addHandler(handler)
    LOG.setLevel(logging.INFO)


def _cmd_doctor():
    """Print tool versions and environment readiness."""
    out = ["=" * 60, "Pipeline bootstrap — tool check", "=" * 60]
    # scc
    try:
        r = subprocess.run(["scc", "--version"], capture_output=True, text=True, timeout=30)
        out.append(f"scc: {r.stdout.strip()}")
    except Exception as e:
        out.append(f"scc: not installed ({e})")
    # gfortran
    try:
        r = subprocess.run(["gfortran", "--version"], capture_output=True, text=True, timeout=30)
        out.append(f"gfortran: {r.stdout.splitlines()[0]}")
    except Exception:
        out.append("gfortran: not found")
    # cloc
    try:
        r = subprocess.run(["cloc", "--version"], capture_output=True, text=True, timeout=30)
        out.append(f"cloc: {r.stdout.strip().splitlines()[0]}")
    except Exception:
        out.append("cloc: not found")
    # Python
    out.append(f"Python: {sys.version.split()[0]}")
    # gcc
    try:
        r = subprocess.run(["gcc", "--version"], capture_output=True, text=True, timeout=30)
        out.append(f"gcc: {r.stdout.splitlines()[0]}")
    except Exception:
        out.append("gcc: not found")
    out.append("=" * 60)
    print("\n".join(out))


def _cmd_registry_check():
    src = Path(__file__).parent.parent / "sources" / "registry.csv"
    sources = []
    if not src.exists():
        print(f"Registry not found: {src}")
        return
    with src.open(encoding="utf-8") as f:
        import csv
        reader = csv.DictReader(f)
        for row in reader:
            sources.append(model.Source.from_row(row))
    errors = registry.validate_registry(sources)
    status = "PASS" if not errors else "FAIL"
    print(f"Registry validation: {status} ({len(sources)} sources)")
    for err in errors:
        print(f"  - {err}")


def _cmd_discover():
    src = Path(__file__).parent.parent / "sources" / "registry.csv"
    if not src.exists():
        print(f"Registry not found: {src}")
        return
    with src.open(encoding="utf-8") as f:
        import csv
        reader = csv.DictReader(f)
        for row in reader:
            s = model.Source.from_row(row)
            print(f"  {s.source_id}: {s.url[:50]:<55} license={s.license} est_loc={s.estimated_loc} status={s.status}")


def _cmd_plan_fetch(args=None):
    cfg = config.load_pipeline_config()
    fetch = cfg.get("fetch", {})
    wave = getattr(args, "wave", 1)
    print(f"Plan fetch configuration (wave {wave})")
    print(f"  max_bytes_without_approval: {fetch.get('max_bytes_without_approval', 'N/A')}")
    print(f"  max_requests_without_approval: {fetch.get('max_requests_without_approval', 'N/A')}")
    print("  A wave over 1 GB or 10,000 requests requires explicit approval.")


def _wave_path(base: Path, wave: int) -> Path:
    return base / "config" / ("waves.yaml" if wave == 1 else f"waves{wave}.yaml")


def _cmd_fetch(args):
    from . import fetch as fetcher
    base = Path(__file__).parent.parent
    wave = _wave_path(base, getattr(args, "wave", 1))
    if not wave.exists():
        print(f"Wave file not found: {wave}")
        return
    results = fetcher.fetch_wave(
        wave,
        raw_root=base / "data" / "raw",
        cache_root=base / "data" / "cache",
        limit_bytes=900_000_000,
    )
    total = sum(r["bytes"] for r in results)
    for r in results:
        rev = r.get("commit") or r.get("sha256", "")
        print(f"{r['source_id']}: commit={rev[:12]} bytes={r['bytes']} files={r['files_extracted']}")
    print(f"Total bytes: {total}")


def _cmd_ingest(args):
    _cmd_fetch(args)


def _cmd_process(args):
    """Run full processing pipeline on data/raw."""
    from . import process as processor
    records = processor.process_all(workers=getattr(args, "workers", 8))
    stats_path = Path(__file__).parent.parent / "data" / "work" / "stats.json"
    stats = json.loads(stats_path.read_text()) if stats_path.exists() else {}
    print(f"Processed {len(records)} files. Stats: {json.dumps(stats, sort_keys=True)}")


def _cmd_package():
    from . import package as pkg
    base = Path(__file__).parent.parent
    records_file = base / "data" / "work" / "files.jsonl"
    if not records_file.exists():
        print("No work manifest found. Run process first.")
        return
    records = [
        model.FileRecord.from_jsonl(line)
        for line in records_file.read_text(encoding="utf-8").splitlines() if line.strip()
    ]
    sources = registry.load_registry(base / "sources" / "registry.csv")
    manifest = pkg.build_package(
        records,
        sources,
        raw_root=base / "data" / "raw",
        normalized_root=base / "data" / "normalized",
        dist=base / "dist",
        dedupe_cfg=config.Config.get().get_dedupe_config(),
    )
    print(f"Package written to {base / 'dist'}. Records included: "
          f"{manifest['records']}. Code LOC: {manifest['code_loc']}.")


def _count_by_type(records, attr):
    out = {}
    for r in records:
        v = getattr(r, attr, "UNKNOWN") or "UNKNOWN"
        out[v] = out.get(v, 0) + 1
    return dict(sorted(out.items()))


def _cmd_verify():
    from pathlib import Path
    dist = Path(__file__).parent.parent / "dist"
    errors = pkg.verify_package(dist, raw_root=dist / "raw")
    if errors:
        print("Verification errors:")
        for e in errors:
            print(f"  - {e}")
    else:
        print("Package verification passed.")


def _cmd_verify_fetch():
    """Verify cached tarball hashes and raw extraction for every fetch evidence file."""
    base = Path(__file__).parent.parent
    evidence_root = base / "sources" / "evidence"
    cache_root = base / "data" / "cache"
    errors = []
    checked = 0
    for meta_path in sorted(evidence_root.glob("*/fetch.json")):
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        sid = meta.get("source_id", meta_path.parent.name)
        raw_dir = base / "data" / "raw" / sid
        if not raw_dir.exists():
            errors.append(f"{sid}: missing extracted raw directory")
            continue
        if meta.get("access") == "git-clone":
            # Git-clone sources don't have a cached tarball; tree_sha is recorded.
            if not meta.get("tree_sha"):
                errors.append(f"{sid}: git-clone source missing tree_sha in fetch evidence")
            checked += 1
            continue
        if meta.get("access") == "archive":
            cache_file = meta.get("cache_file")
            tarball = cache_root / cache_file if cache_file else None
            if tarball is None or not tarball.exists():
                errors.append(f"{sid}: missing cached archive")
            else:
                h = hashlib.sha256(tarball.read_bytes()).hexdigest()
                if h != meta.get("sha256"):
                    errors.append(f"{sid}: cached archive SHA-256 mismatch")
            checked += 1
            continue
        tarball = cache_root / f"{sid}-{meta['commit'][:12]}.tar.gz"
        if not tarball.exists():
            errors.append(f"{sid}: missing cached tarball")
        else:
            h = hashlib.sha256(tarball.read_bytes()).hexdigest()
            if h != meta.get("sha256"):
                errors.append(f"{sid}: cached tarball SHA-256 mismatch")
        checked += 1
    if errors:
        print("Fetch verification errors:")
        for e in errors:
            print(f"  - {e}")
    else:
        print(f"Fetch verification passed ({checked} sources).")


def _cmd_measure():
    from . import measure
    base = Path(__file__).parent.parent
    result = measure.measure_all(
        base / "data" / "work" / "files.jsonl",
        base / "data" / "normalized",
    )
    out = base / "reports" / "measurements" / "loc.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


def _cmd_review():
    """Generate and audit a deterministic 200-file review sample."""
    from . import review
    base = Path(__file__).parent.parent
    files = base / "dist" / "jsonl" / "files.jsonl"
    if not files.exists():
        print("No packaged files to sample.")
        return
    summary = review.run(
        files,
        raw_root=base / "data" / "raw",
        norm_root=base / "data" / "normalized",
        out_csv=base / "reports" / "review_sample.csv",
        out_json=base / "reports" / "review_summary.json",
        size=200,
    )
    print(f"Review sample: {summary['sample_size']} of {summary['population']} files; "
          f"ok={summary['counts']['ok']} low={summary['counts']['low']} "
          f"medium={summary['counts']['medium']} high={summary['counts']['high']}; "
          f"human sign-off pending")


def _cmd_trackb():
    base = Path(__file__).parent.parent
    path = base / "prospects" / "track_b.csv"
    if not path.exists():
        print("Track B file missing.")
        return
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    non_draft = [r for r in rows if r.get("status") != "draft"]
    contacted = [r for r in rows if r.get("status") in ("contacted", "sent", "meeting")]
    print(f"Track B prospects: {len(rows)}; non-draft: {len(non_draft)}; contacts: {len(contacted)}; verified LOC: 0")
    if contacted:
        print("ERROR: contact status is not permitted in draft-only mode")


def _cmd_report():
    from . import report
    result = report.generate()
    print(json.dumps(result, indent=2))


def main():
    _setup_logging()
    parser = argparse.ArgumentParser(prog="legacy-corpus", description="Legacy Corpus Pipeline CLI")
    sub = parser.add_subparsers(dest="command")

    p_doctor = sub.add_parser("doctor", help="Tool version & environment check")
    p_doctor.set_defaults(func=_cmd_doctor)

    p_registry = sub.add_parser("registry-check", help="Validate sources/registry.csv")
    p_registry.set_defaults(func=_cmd_registry_check)

    p_discover = sub.add_parser("discover", help="Show registered sources")
    p_discover.set_defaults(func=_cmd_discover)

    p_fetch = sub.add_parser("plan-fetch", help="Preview fetch plan")
    p_fetch.add_argument("--wave", type=int, default=1)
    p_fetch.set_defaults(func=_cmd_plan_fetch)

    p_fetch2 = sub.add_parser("fetch", help="Fetch green sources from config/waves.yaml")
    p_fetch2.add_argument("--wave", type=int, default=1)
    p_fetch2.set_defaults(func=_cmd_fetch)

    p_ingest = sub.add_parser("ingest", help="Fetch files from registered sources")
    p_ingest.add_argument("--wave", type=int, default=1)
    p_ingest.set_defaults(func=_cmd_ingest)

    p_process = sub.add_parser("process", help="Full processing pipeline")
    p_process.add_argument("--workers", type=int, default=8)
    p_process.set_defaults(func=_cmd_process)

    p_package = sub.add_parser("package", help="Build dist/jsonl, manifest, raw copies, splits, license ledger")
    p_package.set_defaults(func=_cmd_package)

    p_verify = sub.add_parser("verify", help="Verify package integrity")
    p_verify.set_defaults(func=_cmd_verify)

    p_verify_fetch = sub.add_parser("verify-fetch", help="Verify cached fetch hashes and evidence")
    p_verify_fetch.set_defaults(func=_cmd_verify_fetch)

    p_measure = sub.add_parser("measure", help="Measure LOC with pinned scc")
    p_measure.set_defaults(func=_cmd_measure)

    p_review = sub.add_parser("review", help="Generate and audit deterministic 200-file review sample")
    p_review.set_defaults(func=_cmd_review)

    p_report = sub.add_parser("report", help="Generate measured reports")
    p_report.set_defaults(func=_cmd_report)

    p_trackb = sub.add_parser("trackb-check", help="Check Track B draft prospects")
    p_trackb.set_defaults(func=_cmd_trackb)

    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        sys.exit(2)
    LOG.info("running command: %s", args.command)
    if args.command in ("fetch", "ingest", "process", "plan-fetch"):
        args.func(args)
    else:
        args.func()


if __name__ == "__main__":
    main()
