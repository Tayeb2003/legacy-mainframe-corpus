# STATE

_Last updated: 2026-12-08 (final measured package)._

## Current phase

P4 — final measured package delivered. The 10M code-only LOC target is met.
All fetched strict-green sources are processed; Track B remains draft-only.

## Verified running totals

All values below are measured totals, not estimates.

| Track | Cleared unique code-only LOC | Packaged files | Status |
|---|---:|---:|---|
| Track A (open) | 12,154,280 | 35,243 | Measured, license-cleared, safety-cleared |
| Track B (licensed) | 0 | 0 | Draft prospects only; no contact or agreements |
| **Total** | **12,154,280** | **35,243** | **10,000,000 LOC target met; margin 2,154,280** |

Supporting line counts for the headline package:

- Physical lines: 20,119,367
- Comment lines: 5,832,185
- Blank lines: 2,132,902

## Policy decisions

- Repository: `/home/tayeb`; unrelated home-directory files are ignored by Git.
- License posture: strict green only (`config/licenses.yaml`).
- Mixed-license exception: ICON is fetched with per-file SPDX filtering; only
  green SPDX files are retained and exclusions are hash-logged in quarantine.
- Toolchain: pinned local tools plus a reproducible Dockerfile.
- Fetching: registry-gated, cached, rate-limited, checksummed; bulk approval
  required above 1 GB or 10,000 requests.
- Track B: draft-only; no prospect contact without written authorization.

## Source summary

| Source | Code LOC | License | Status |
|---|---:|---|---|
| e3sm | 1,204,100 | BSD-3-Clause | processed |
| wrf | 1,163,180 | LicenseRef-PublicDomain | processed |
| lisf | 870,737 | Apache-2.0 | processed |
| lapack | 587,154 | BSD-3-Clause | processed |
| icon-green | 575,901 | BSD-3-Clause | processed |
| openifs | 575,443 | Apache-2.0 | processed |
| geoschem | 445,545 | MIT | processed |
| esmf | 427,685 | BSD-3-Clause | processed |
| openfast | 397,299 | Apache-2.0 | processed |
| cmaq | 344,941 | MIT | processed |

- Registered sources: 67
- Processed sources with measured LOC: 62
- Raw files seen: 125,628
- Source-classified records before dedupe: 36,290
- Duplicates removed (exact SHA-256 + normalized signature): 1,046
- Records after dedupe: 35,244; packaged: 35,243 (1 safety quarantine)

## Fetch budget

Bulk approval: `sources/approvals/bulk-wave5-9.json` (3,000,000,000 bytes /
10,000 requests). Measured usage in `sources/approvals/bulk-wave5-9-usage.json`:

- Downloaded archive bytes: 2,187,817,750 (2.188 GB of 3 GB)
- Approximate requests: 126 of 10,000
- Verified fetch evidence files: 63

## Verification evidence

- `make doctor`: scc 4.1.0, gfortran 13.3.0, cloc 1.98, GnuCOBOL 3.1.2
- `make test`: 37 passing tests (normalize, classify, validate, enrich, safety,
  dedupe, registry, package, review, SPDX filtering)
- `make registry-check`: PASS (67 sources)
- `make verify-fetch`: all cached archives match fetch evidence SHA-256
- `make verify`: manifest integrity, SHA-256 hashes, green-only policy, audit copies
- `make trackb`: 28 prospects, 0 contacted, 0 agreements, 0 verified LOC
- Automated 200-file review: 200 ok, 0 findings; human sign-off pending
- Compile/parse validation: 35,144 validated; 11,573 pass, 23,571 fail-labeled,
  0 timeouts, 99 copybook fragments skipped

## License mix (measured package)

| License | Code LOC | Share |
|---|---:|---:|
| Apache-2.0 | 4,339,352 | 35.70% |
| BSD-3-Clause | 4,302,380 | 35.40% |
| LicenseRef-PublicDomain | 1,484,764 | 12.22% |
| MIT | 1,402,306 | 11.54% |
| CC0-1.0 | 299,950 | 2.47% |
| BSD-2-Clause | 165,982 | 1.37% |
| LicenseRef-USGov-PD | 159,546 | 1.31% |

## Open questions

- Legal counsel review of the license evidence pack is required before external
  delivery.
- Human sign-off on the 200-file review worksheet is still pending.
- Near-duplicate MinHash/LSH clustering is implemented but not applied; the
  headline reflects exact and normalized deduplication only.

## Milestone log

- 2026-12-07: Initialized repository policies and state; measured LOC = 0.
- 2026-12-07: Wave 1 fetch + process (7 sources, 28.5 MB).
- 2026-12-07: Wave 2 fetch + process (4 sources, 306 MB cumulative).
- 2026-12-07: Measured package at 3,210,366 code LOC (gap 6,789,634).
- 2026-12-08: Waves 3–27 fetched strict-green scientific, legacy, and
  government sources within the approved 3 GB / 10,000 request budget.
- 2026-12-08: ICON mixed repository filtered per SPDX; 1,058 code files kept,
  1 non-green file and 1,750 non-code files excluded and logged.
- 2026-12-08: Final measured package: 35,243 files, 12,154,280 code LOC;
  target met with a 2,154,280 LOC margin.
- 2026-12-08: All tests, registry, fetch-evidence, package, and Track B checks
  pass; 200-file automated review clean; human sign-off pending.

## Next actions

1. Legal counsel review of the license evidence pack.
2. Human 200-file manual review sign-off.
3. Optional: apply near-duplicate clustering and report a conservative secondary
   headline; do not replace the measured exact-dedupe headline.
4. Track B outreach only with written authorization; 0 verified LOC until
   agreements are executed.
