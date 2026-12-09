"""Tests for per-file SPDX license filtering of mixed-license archives."""
import csv
import json

from pipeline.fetch import _apply_spdx_filter


def test_spdx_filter_keeps_only_green_code(tmp_path):
    dest = tmp_path / "raw" / "mixed"
    dest.mkdir(parents=True)
    (dest / "LICENSES").mkdir()
    (dest / "LICENSES" / "BSD-3-Clause.txt").write_text("license text")
    (dest / "REUSE.toml").write_text('version = 1\n')
    (dest / "green.f90").write_text(
        "! SPDX-License-Identifier: BSD-3-Clause\nprogram ok\nend\n")
    (dest / "apache.F90").write_text(
        "! SPDX-License-Identifier: Apache-2.0\nprogram ok2\nend\n")
    (dest / "copyleft.f90").write_text(
        "! SPDX-License-Identifier: GPL-3.0-only\nprogram bad\nend\n")
    (dest / "unknown.f90").write_text("program bad2\nend\n")
    (dest / "README.md").write_text("docs")

    stats = _apply_spdx_filter(
        dest, ["BSD-3-Clause", "Apache-2.0", "MIT"], "mixed", tmp_path)

    assert stats["kept_code_files"] == 2
    assert stats["excluded_by_license"] == {"GPL-3.0-only": 1, "NONE": 1}
    assert sorted(p.name for p in dest.rglob("*.f90")) == ["green.f90"]
    assert (dest / "apache.F90").exists()
    assert (dest / "LICENSES" / "BSD-3-Clause.txt").exists()
    assert not (dest / "README.md").exists()

    manifest = (tmp_path / "sources" / "evidence" / "mixed" / "spdx-kept.csv")
    with manifest.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert {r["license"] for r in rows} == {
        "BSD-3-Clause", "Apache-2.0", "license-metadata"}

    filter_log = json.loads(
        (tmp_path / "sources" / "evidence" / "mixed" / "spdx-filter.json").read_text())
    assert filter_log["excluded_files"] == ["copyleft.f90", "unknown.f90"]

    with (tmp_path / "quarantine" / "index.csv").open(encoding="utf-8", newline="") as f:
        quarantine = list(csv.DictReader(f))
    assert {r["path"] for r in quarantine} == {"copyleft.f90", "unknown.f90"}
