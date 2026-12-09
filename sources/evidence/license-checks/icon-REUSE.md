# ICON file-level license evidence (REUSE)

Source: `https://gitlab.dkrz.de/icon/icon-model`
Release: `release-2026.10-public`
Archive: `https://gitlab.dkrz.de/icon/icon-model/-/archive/release-2026.10-public/icon-model-release-2026.10-public.tar.gz`
Retrieved: 2026-12-08

The ICON repository is mixed-license. It publishes REUSE metadata in
`REUSE.toml` and a `LICENSES/` directory, and each source file carries an
explicit `SPDX-License-Identifier` header.

The corpus does **not** ingest the repository as a whole. `pipeline/fetch.py`
retains only files whose header names one of the strict-green licenses below;
files with any other or missing identifier are deleted at fetch time and logged
in `quarantine/index.csv` and `sources/evidence/icon-green/spdx-filter.json`.

Observed headers in Fortran/include files at this release:

| SPDX identifier | files | disposition |
|---|---:|---|
| BSD-3-Clause | 967 | retained |
| Apache-2.0 | 17 | retained |
| MIT | 1 | retained |
| LicenseRef-ACM | 1 | excluded |

License texts retained under `sources/evidence/license-checks/icon-LICENSES/`.
The primary registry license is BSD-3-Clause; the retained subset is
BSD-3-Clause/Apache-2.0/MIT and each retained file is individually evidenced in
`sources/evidence/icon-green/spdx-kept.csv`.
