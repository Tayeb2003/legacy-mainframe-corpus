# Legacy Corpus

A reproducible, license-gated acquisition pipeline for COBOL, JCL, and Fortran.
It is designed for commercial AI-training data review: every packaged file has
provenance, a license basis, safety status, content hashes, and measured LOC.

[![CI](https://github.com/Tayeb2003/legacy-mainframe-corpus/actions/workflows/ci.yml/badge.svg)](https://github.com/Tayeb2003/legacy-mainframe-corpus/actions/workflows/ci.yml)

**License policy:** strict green only. See `config/licenses.yaml`. Unknown,
copyleft, proprietary, or conflicting licenses are quarantined, not silently
included. This is a risk-control policy, not legal advice.

**Honesty rule:** only tool-measured counts are reported. Estimates are planning
metadata and never contribute to the headline LOC figure or the 10M target.

## Measured headline (Track A)

| Metric | Value |
|---|---:|
| Packaged files | 35,243 |
| Code-only LOC (scc 4.1.0) | 12,154,280 |
| Physical lines | 20,119,367 |
| Comment lines | 5,832,185 |
| Blank lines | 2,132,902 |
| Target met? | Yes (+2,154,280 LOC margin) |

**Language split:** FORTRAN 35,009 files / 12,110,608 LOC · COBOL 179 files /
41,876 LOC · JCL 55 files / 1,796 LOC.

**License mix:** Apache-2.0, BSD-2/3-Clause, MIT, CC0-1.0, public-domain
variants; ICON admitted via per-file SPDX filtering only.

**Quality:** 37 passing tests · 200-file automated review clean (human sign-off
pending) · 1,046 duplicates removed · 31,559 files pass safety / 3,684 redacted
/ 1 quarantined (raw deleted).

See `STATE.md` and `DATACARD.md` for full details.

## Quick start

```bash
make bootstrap       # local venv + pinned scc; compilers via apt (see doctor)
make doctor          # exact tool versions and environment checks
make test            # fixture and unit tests
make registry-check  # validate source registry
make plan-fetch WAVE=1
make fetch WAVE=1    # network; refuses unregistered or non-green sources
make process         # normalize/classify/validate/enrich/safety/dedupe
make measure         # scc code/comment/blank/physical LOC
make package
make report
make review          # deterministic 200-file automated pre-review
make verify
```

`make all` runs the pipeline using the existing cache. `make reproduce` reruns
from a clean worktree with deterministic settings. Bulk fetches over 1 GB or
10,000 requests require an approval file under `sources/approvals/`.

## Layout

- `pipeline/`: tested, resumable stages.
- `sources/registry.csv`: source inventory and license evidence.
- `sources/evidence/`: license/robots/ToS evidence snapshots and hashes.
- `prospects/`: Track B drafts only; no contact is performed.
- `quarantine/`: exclusion index and reason records; no high-risk raw content.
- `reports/`: measured coverage, quality, reconciliation, and command evidence.
- `dist/`: generated JSONL and audit copies (redacted where required; not committed).
- `data/raw/`: fetched source trees; `data/work/` holds the processed manifest.

## Measurement

`scc` 4.1.0 is the headline LOC tool. Physical, code, comment, and blank lines
are reported separately. Headline LOC is code-only, license-cleared,
safety-cleared, and deduplicated; synthetic/generated/ASCII-art artifacts are
reported separately. Track A and Track B totals are never combined.

See `STATE.md` for current phase and measured running totals.
