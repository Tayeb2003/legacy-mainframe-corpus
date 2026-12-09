# Changelog

## [Unreleased]

### Added
- GitHub Actions CI workflow (`.github/workflows/ci.yml`) running
  `make test`, `make registry-check`, `make verify-fetch`, and `make verify`
- `CONTRIBUTING.md` contribution guidelines
- `CHANGELOG.md` release tracking

## [v0.1.0] - 2026-12-09

### Added
- Initial release of the COBOL/JCL/Fortran legacy corpus
- 35,243 packaged source files (FORTRAN 35,009 / COBOL 179 / JCL 55)
- 12,154,280 measured code-only LOC (scc 4.1.0), 2,154,280 LOC above the
  10M target
- Physical lines: 20,119,367; comment lines: 5,832,185; blank lines: 2,132,902
- Strict green-license policy (MIT, BSD-2/3-Clause, Apache-2.0, ISC, Zlib,
  CC0-1.0, public-domain variants)
- Per-file SPDX filtering for mixed-license repositories (ICON)
- Exact + normalized deduplication (1,046 duplicates removed from
  36,290 source-classified records)
- Safety scanning: 31,559 pass, 3,684 redacted, 1 quarantined (raw deleted)
- Per-file SHA-256 license ledger (`dist/license_ledger.csv`)
- Pipeline modules: fetch, normalize, classify, enrich, measure, package,
  report, review, verify, safety, dedupe
- 37 tests covering normalize, classify, validate, enrich, safety, dedupe,
  registry, package, review, and SPDX filtering
- Fetch evidence for 63 verified sources within the approved 3 GB /
  10,000 request bulk budget (2.188 GB used)
- Track B draft prospects (28, 0 contacted, 0 agreements, 0 verified LOC)
- `STATE.md`, `DATACARD.md`, `reports/coverage.md`,
  `reports/quality.md`, `reports/buyer_pitch.md`
