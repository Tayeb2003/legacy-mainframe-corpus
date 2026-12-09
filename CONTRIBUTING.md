# Contributing to legacy-mainframe-corpus

Thank you for contributing! This repository packages a measured COBOL/JCL/Fortran
legacy code corpus under a strict green-license policy.

## How we work

- All pipeline changes go through pull requests.
- Every PR must pass `make test`, `make registry-check`, `make verify-fetch`, and
  `make verify` before merge.
- Commit messages should describe *what* changed and *why*, not just dump files.
- Avoid giant mixed commits: ship small, focused commits with their tests.

## Project layout

| Path | Purpose |
|---|---|
| `pipeline/` | Fetch, normalize, measure, package, report, verify stages |
| `sources/registry.csv` | Registered sources with license, evidence, measured LOC |
| `sources/evidence/*/` | Per-source fetch evidence (SHA-256, bytes, commit/archive refs) |
| `config/waves*.yaml` | Fetch definitions per wave |
| `config/licenses.yaml` | Strict green license policy |
| `quarantine/` | Hash-logged excluded files (never raw content) |
| `prospects/track_b.csv` | Draft Track B prospects (0 verified LOC, no contact) |
| `reports/` | Measured coverage, quality, buyer pitch, reconciliation |
| `dist/` | Final packaged corpus (measured, not estimated) |
| `tests/` | Test suite for pipeline stages |

## License policy

Strict green only: public domain/CC0/Unlicense, MIT, BSD-2/3-Clause,
Apache-2.0, ISC, Zlib. Unknown, copyleft, proprietary, and conflicting
licenses are quarantined. Mixed-license repositories may be admitted only via
per-file SPDX filtering, with exclusions hash-logged in quarantine.

## Testing

Run the full suite locally:

```bash
make test
```

Individual targets: `make registry-check`, `make verify-fetch`,
`make verify`, `make trackb`.

## Releasing

Releases are tagged with semver (e.g. `v0.1.0`). Each release should include
updated `STATE.md`, `DATACARD.md`, and `reports/coverage.md` reflecting the
new measured totals.
