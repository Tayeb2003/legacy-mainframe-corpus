# Datacard — Legacy COBOL/JCL/Fortran Corpus

_Status: measured package, 2026-12-08. All numeric fields populated from `reports/measurements/` and `dist/manifests/manifest.json`._

## Summary

This dataset contains COBOL, JCL, and Fortran source code collected from public,
license-cleared sources (Track A). Separately drafted, uncontacted licensing
prospects (Track B) contribute no files or LOC until a written agreement exists.

## Provenance and collection

Every packaged record includes its source ID, canonical URL, pinned commit or
archive SHA-256, original path, retrieval timestamp, raw and normalized SHA-256,
and processing status. Fetching is restricted to registered sources, honors
robots.txt and documented rate limits, uses no credentials or private access,
and records request/checksum evidence.

## Licensing basis

Strict green policy: public domain/CC0/Unlicense, MIT, BSD-2-Clause,
BSD-3-Clause, Apache-2.0, ISC, and Zlib. Repository metadata alone is not treated
as proof; license files and file-level headers are inspected. Unknown,
proprietary, copyleft, or conflicting licenses are quarantined. The
machine-readable `dist/license_ledger.csv` records the basis and obligations for
each packaged file. This collection policy is not legal advice; counsel should
review the evidence pack before commercial delivery.

## Measurement

Headline LOC is code-only as measured by scc 4.1.0 after license clearance,
safety quarantine, and exact/normalized deduplication. Physical, comment,
and blank lines are reported separately. Near-duplicate MinHash/LSH clustering
is implemented but not applied to this snapshot, so the headline does not claim
near-duplicate removal. Synthetic, generated, templated, and ASCII-art artifacts
are labeled or excluded from the headline. Track A and Track B are reported
separately. No estimate is presented as a measured count.

**Measured totals (Track A):**
- Files: 35,243
- Code-only LOC: 12,154,280
- Physical lines: 20,119,367
- Comment lines: 5,832,185
- Blank lines: 2,132,902
- Target: 10,000,000 code-only LOC
- Measured margin above target: 2,154,280 code-only LOC

**By language:**
| Language | Files | Code LOC | % of code |
|---|---:|---:|---:|
| COBOL | 179 | 41,876 | 0.34% |
| FORTRAN | 35,009 | 12,110,608 | 99.64% |
| JCL | 55 | 1,796 | 0.01% |

**By source (top 5):**
| Source | Code LOC | License |
|---|---:|---|
| e3sm | 1,204,100 | BSD-3-Clause |
| wrf | 1,163,180 | LicenseRef-PublicDomain |
| lisf | 870,737 | Apache-2.0 |
| lapack | 587,154 | BSD-3-Clause |
| icon-green | 575,901 | BSD-3-Clause |

At package time, 67 sources were registered, 62 had measured LOC, and 1,046
exact/normalized duplicates were removed from 36,290 source-classified records.
One file was quarantined for safety, leaving 35,243 packaged files.

## Safety, privacy, and secrets

All files are screened for PII, credentials, private keys, export-control
indicators, classified/proprietary markings, and license conflicts. Secrets and
high-risk personal data cause quarantine; low-risk comment PII may be redacted.
Audit records contain hashes, categories, and locations, never secret or PII
values. Classified/export-controlled raw content is not retained in the package.
Screening is heuristic and cannot guarantee complete detection.

- Files passing without redaction: 31,559
- Files with redactions: 3,684
- Files quarantined before packaging: 1
- ICON mixed-repo files excluded at fetch for non-green SPDX: 1 (hash-logged;
  not counted in package or quarantine package totals)

## Known biases and limitations

- Open COBOL/JCL is scarce; Fortran scientific code is expected to dominate.
- Public legacy code over-represents US/EU and IBM-flavored environments.
- Compile validation is syntax-oriented, not a full z/OS, CICS, DB2, IMS, or
  scientific build; failures are labeled and retained, not discarded.
- Era, region, and domain labels are evidence-based estimates with confidence,
  not ground truth.
- Near-duplicate clustering is implemented but not applied to this snapshot;
  exact and normalized duplicates are removed. The headline therefore
  over-counts closely variant files relative to a near-deduped count.
- Public-domain status may be jurisdiction-specific, and government releases can
  contain contractor or third-party components. File-level review is required.
- The corpus does not represent proprietary banking, insurance, or production
  enterprise estates unless a Track B agreement is executed.

## Takedown / opt-out

Rights holders may request review or removal through the repository operator's
published takedown contact. Requests are recorded in `sources/takedowns.csv`
with the affected source URL, hashes, date, and disposition. Verified removals
are excluded from subsequent packages; a minimal hash-only audit record is
retained to prevent re-ingestion. No contact or takedown request has been made
or received at bootstrap.

## Intended use

Training and evaluation of code-understanding models, legacy modernization
research, and cross-file mainframe dependency analysis. Not intended for
re-identification, credential recovery, export-controlled development, or
misrepresenting synthetic/sample code as production enterprise code.