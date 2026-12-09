"""Registry-gated, cached, checksummed source fetching."""
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests

from . import config, registry
from .model import Source


class FetchError(Exception):
    pass


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def resolve_github_commit(repo: str, branch: str) -> str:
    """Resolve a branch to a commit SHA using git ls-remote (public, no auth)."""
    if repo.startswith(("http://", "https://")):
        url = repo if repo.endswith(".git") else f"{repo}.git"
    else:
        url = f"https://github.com/{repo}.git"
    r = subprocess.run(
        ["git", "ls-remote", url, f"refs/heads/{branch}"],
        capture_output=True, text=True, timeout=60,
    )
    if r.returncode != 0:
        raise FetchError(f"git ls-remote failed for {url}: {r.stderr.strip()[:300]}")
    line = r.stdout.strip().splitlines()
    if not line:
        raise FetchError(f"branch {branch} not found in {url}")
    return line[0].split()[0]


def download(url: str, dest: Path, max_bytes: int, user_agent: str,
             expected_sha256: Optional[str] = None) -> Dict:
    """Streaming download with size limit and SHA-256. No auth, no cookies."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expected_sha256:
        h = _sha256_file(dest)
        if h == expected_sha256:
            return {"path": str(dest), "sha256": h, "bytes": dest.stat().st_size, "cached": True}
    headers = {"User-Agent": user_agent}
    with requests.get(url, headers=headers, stream=True, timeout=60, allow_redirects=True) as r:
        r.raise_for_status()
        total = 0
        tmp = dest.with_suffix(dest.suffix + ".part")
        h = hashlib.sha256()
        with tmp.open("wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if not chunk:
                    continue
                total += len(chunk)
                if total > max_bytes:
                    tmp.unlink(missing_ok=True)
                    raise FetchError(f"download exceeds limit {max_bytes} bytes: {url}")
                f.write(chunk)
                h.update(chunk)
        sha = h.hexdigest()
        if expected_sha256 and sha != expected_sha256:
            tmp.unlink(missing_ok=True)
            raise FetchError(f"SHA-256 mismatch for {url}")
        tmp.replace(dest)
        return {"path": str(dest), "sha256": sha, "bytes": total, "cached": False}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _safe_extract(tar_path: Path, dest: Path, strip_top: bool = True) -> int:
    """Extract safely: no absolute paths, no traversal, no symlinks; optional strip top dir."""
    dest.mkdir(parents=True, exist_ok=True)
    count = 0
    with tarfile.open(tar_path, "r:gz") as tf:
        for member in tf.getmembers():
            if member.issym() or member.islnk():
                continue
            parts = Path(member.name).parts
            if not parts or parts[0] in (".", ".."):
                continue
            if len(parts) == 1:
                # Skip the archive's top-level directory itself; files are
                # extracted with that component stripped.
                continue
            rel_parts = parts[1:] if strip_top and len(parts) > 1 else parts
            if not rel_parts:
                continue
            rel = Path(*rel_parts)
            if rel.is_absolute() or ".." in rel.parts:
                continue
            target = dest / rel
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            if not member.isfile():
                continue
            if member.size > 50_000_000:
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            src = tf.extractfile(member)
            if src is None:
                continue
            with src, target.open("wb") as out:
                shutil.copyfileobj(src, out)
            count += 1
    return count


def fetch_github(repo: str, branch: str, source_id: str, raw_root: Path,
                 cache_root: Path, max_bytes: int, user_agent: str) -> Dict:
    commit = resolve_github_commit(repo, branch)
    url = f"https://codeload.github.com/{repo}/tar.gz/{commit}"
    tarball = cache_root / f"{source_id}-{commit[:12]}.tar.gz"
    dl = download(url, tarball, max_bytes, user_agent)
    dest = raw_root / source_id
    if dest.exists():
        shutil.rmtree(dest)
    n = _safe_extract(tarball, dest, strip_top=True)
    meta = {
        "source_id": source_id,
        "repo": repo,
        "branch": branch,
        "access": "github-archive",
        "commit": commit,
        "url": url,
        "sha256": dl["sha256"],
        "bytes": dl["bytes"],
        "files_extracted": n,
        "retrieved_at": _now(),
    }
    ev = Path(__file__).parent.parent / "sources" / "evidence" / source_id
    ev.mkdir(parents=True, exist_ok=True)
    (ev / "fetch.json").write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")
    return meta


def fetch_git(repo: str, branch: str, source_id: str, raw_root: Path,
              cache_root: Path, max_bytes: int, user_agent: str) -> Dict:
    """Shallow clone for repositories that suppress auto-generated archives."""
    commit = resolve_github_commit(repo, branch)
    dest = raw_root / source_id
    tmp = raw_root / f".{source_id}.clone"
    if tmp.exists():
        shutil.rmtree(tmp)
    if dest.exists():
        shutil.rmtree(dest)
    if repo.startswith(("http://", "https://")):
        url = repo if repo.endswith(".git") else f"{repo}.git"
    else:
        url = f"https://github.com/{repo}.git"
    r = subprocess.run(
        ["git", "clone", "--depth", "1", "--branch", branch, "--single-branch",
         "--no-tags", url, str(tmp)],
        capture_output=True, text=True, timeout=900,
    )
    if r.returncode != 0:
        raise FetchError(f"git clone failed for {url}: {r.stderr.strip()[:300]}")
    tree = subprocess.run(
        ["git", "-C", str(tmp), "rev-parse", "HEAD^{tree}"],
        capture_output=True, text=True, timeout=60,
    ).stdout.strip()
    # Drop VCS metadata; only the working tree is retained.
    shutil.rmtree(tmp / ".git", ignore_errors=True)
    total = 0
    count = 0
    for p in tmp.rglob("*"):
        if p.is_file():
            total += p.stat().st_size
            count += 1
    if total > max_bytes:
        shutil.rmtree(tmp, ignore_errors=True)
        raise FetchError(f"git checkout exceeds limit {max_bytes} bytes: {url}")
    tmp.rename(dest)
    meta = {
        "source_id": source_id,
        "repo": repo,
        "branch": branch,
        "access": "git-clone",
        "commit": commit,
        "tree_sha": tree,
        "url": url,
        "bytes": total,
        "files_extracted": count,
        "retrieved_at": _now(),
    }
    ev = Path(__file__).parent.parent / "sources" / "evidence" / source_id
    ev.mkdir(parents=True, exist_ok=True)
    (ev / "fetch.json").write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")
    return meta


def _apply_spdx_filter(dest: Path, allowed: List[str], source_id: str,
                       base: Path) -> Dict:
    """Retain only code files with an explicit green SPDX header.

    Non-code files are dropped from the raw corpus; license metadata is kept.
    Every dropped code file is appended to quarantine/index.csv.
    """
    allow = set(allowed)
    code_exts = {
        ".f", ".for", ".ftn", ".f90", ".f95", ".f03", ".f08",
        ".inc", ".h", ".c", ".cc", ".cpp", ".cxx", ".hpp", ".hxx",
    }
    kept = []
    excluded = []
    non_code = 0
    for p in sorted(dest.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(dest)
        if rel.parts and rel.parts[0] == "LICENSES":
            kept.append((str(rel), "license-metadata", p))
            continue
        if rel.name == "REUSE.toml":
            kept.append((str(rel), "license-metadata", p))
            continue
        if p.suffix.lower() not in code_exts:
            p.unlink()
            non_code += 1
            continue
        head = p.read_bytes()[:8192].decode("utf-8", "replace")
        m = re.search(r"SPDX-License-Identifier:\s*([^\s*]+)", head)
        lic = m.group(1) if m else "NONE"
        if lic in allow:
            kept.append((str(rel), lic, p))
        else:
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            excluded.append((str(rel), lic, sha))
            p.unlink()
    # Prune empty directories left behind by removed files.
    for d in sorted((x for x in dest.rglob("*") if x.is_dir()),
                    key=lambda x: len(x.parts), reverse=True):
        try:
            d.rmdir()
        except OSError:
            pass

    ev = base / "sources" / "evidence" / source_id
    ev.mkdir(parents=True, exist_ok=True)
    with (ev / "spdx-kept.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["path", "license", "sha256", "bytes"])
        for rel, lic, p in kept:
            data = p.read_bytes()
            w.writerow([rel, lic, hashlib.sha256(data).hexdigest(), len(data)])

    by_license: Dict[str, int] = {}
    for rel, lic, p in excluded:
        by_license[lic] = by_license.get(lic, 0) + 1
    stats = {
        "allowed": sorted(allow),
        "kept_code_files": sum(1 for _, l, _ in kept if l != "license-metadata"),
        "kept_license_metadata": sum(1 for _, l, _ in kept if l == "license-metadata"),
        "excluded_by_license": by_license,
        "non_code_files_removed": non_code,
        "excluded_files": [rel for rel, _, _ in excluded],
    }
    (ev / "spdx-filter.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    qpath = base / "quarantine" / "index.csv"
    qpath.parent.mkdir(parents=True, exist_ok=True)
    new = not qpath.exists()
    with qpath.open("a", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["quarantine_id", "source_id", "path", "sha256",
                        "reason_code", "severity", "evidence", "action",
                        "reviewer", "date", "disposition", "notes"])
        for rel, lic, sha in excluded:
            w.writerow([
                f"q-{source_id}-{hashlib.sha256(rel.encode()).hexdigest()[:12]}",
                source_id, rel, sha,
                "license_not_green", "medium",
                f"sources/evidence/{source_id}/spdx-filter.json",
                "excluded_at_fetch", "automated-spdx-filter", _now(),
                "excluded", f"SPDX-License-Identifier: {lic}",
            ])
    return stats


def fetch_archive(url: str, source_id: str, raw_root: Path,
                  cache_root: Path, max_bytes: int, user_agent: str,
                  spdx_filter: Optional[List[str]] = None) -> Dict:
    """Download and safely extract a public archive from a non-GitHub URL."""
    name = url.rstrip("/").split("/")[-1] or f"{source_id}.tar.gz"
    digest = hashlib.sha256(url.encode("utf-8")).hexdigest()[:12]
    tarball = cache_root / f"{source_id}-{digest}-{name}"
    dl = download(url, tarball, max_bytes, user_agent)
    dest = raw_root / source_id
    if dest.exists():
        shutil.rmtree(dest)
    n = _safe_extract(tarball, dest, strip_top=True)
    meta = {
        "source_id": source_id,
        "access": "archive",
        "url": url,
        "sha256": dl["sha256"],
        "bytes": dl["bytes"],
        "files_extracted": n,
        "retrieved_at": _now(),
        "cache_file": tarball.name,
    }
    if spdx_filter:
        stats = _apply_spdx_filter(
            dest, spdx_filter, source_id, Path(__file__).parent.parent)
        meta["spdx_filter"] = stats
        meta["files_retained"] = stats["kept_code_files"] + stats["kept_license_metadata"]
    ev = Path(__file__).parent.parent / "sources" / "evidence" / source_id
    ev.mkdir(parents=True, exist_ok=True)
    (ev / "fetch.json").write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")
    return meta


def load_registry(path: Optional[Path] = None) -> List[Source]:
    path = path or (Path(__file__).parent.parent / "sources" / "registry.csv")
    return registry.load_registry(path)


def fetch_wave(wave_file: Path, raw_root: Path, cache_root: Path,
               limit_bytes: int = 900_000_000) -> List[Dict]:
    """Fetch sources from a wave YAML, enforcing strict-green and a byte budget."""
    cfg = config.Config.get()
    import yaml
    with wave_file.open(encoding="utf-8") as f:
        wave = yaml.safe_load(f)
    sources = {s.source_id: s for s in load_registry()}
    user_agent = cfg.get_fetch_config().get("user_agent", "legacy-corpus")
    total = 0
    results = []
    for item in wave.get("sources", []):
        sid = item["source_id"]
        src = sources.get(sid)
        if not src:
            raise FetchError(f"source {sid} is not in sources/registry.csv")
        if not cfg.is_green(src.license):
            raise FetchError(f"source {sid} license {src.license} is not strict-green")
        if src.status not in ("planned", "approved"):
            raise FetchError(f"source {sid} status {src.status} is not fetchable")
        access = item.get("access")
        if access == "github":
            fetch_fn = fetch_github
        elif access == "git":
            fetch_fn = fetch_git
        elif access == "archive":
            fetch_fn = fetch_archive
        else:
            raise FetchError(f"source {sid} unsupported access {access}")
        remaining = limit_bytes - total
        if remaining <= 0:
            raise FetchError(f"byte budget exhausted before {sid}")
        cap = min(remaining, item.get("max_bytes", remaining))
        if access == "archive":
            meta = fetch_fn(
                url=item["url"], source_id=sid,
                raw_root=raw_root, cache_root=cache_root,
                max_bytes=cap, user_agent=user_agent,
                spdx_filter=item.get("spdx_filter"),
            )
        else:
            meta = fetch_fn(
                repo=item["repo"], branch=item["branch"], source_id=sid,
                raw_root=raw_root, cache_root=cache_root,
                max_bytes=cap, user_agent=user_agent,
            )
        total += meta["bytes"]
        results.append(meta)
    return results
