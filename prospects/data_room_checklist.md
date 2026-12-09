# Track B data-room readiness checklist

Use this checklist before accepting any licensed estate. No item may be waived
without written counsel approval. All documents go to the access-controlled
vault, not this public repository.

## 1. Ownership and rights

- [ ] Counterparty confirms it owns or controls all contributed code.
- [ ] Contractor-authored code is identified, with assignment or sublicensable
      rights documented.
- [ ] Third-party, open-source, and vendor components are scheduled by file or
      component, with licenses.
- [ ] Written grant covers commercial use, ML training, derivative works,
      redistribution to AI data partners/labs, and sublicensing.
- [ ] Grant survives bankruptcy, merger, or assignment, or has escrow.
- [ ] No exclusivity or field-of-use restriction that blocks the intended sale.

## 2. Security and export control

- [ ] Export-control classification completed (ITAR/EAR/other).
- [ ] No USML/ECCN-controlled, classified, or restricted content.
- [ ] Distribution statements and handling caveats reviewed.
- [ ] No credentials, keys, tokens, or connection strings.
- [ ] Malware and binary-blob scan completed.
- [ ] Data transfer uses encrypted, access-controlled channel.

## 3. Privacy

- [ ] PII inventory by file and category.
- [ ] Data minimization: production data, customer records, and test data with
      real people removed or irreversibly de-identified.
- [ ] Legal basis for any residual personal data documented.
- [ ] Redaction method and audit log reviewed.
- [ ] Retention and deletion schedule agreed.

## 4. Provenance and chain of custody

- [ ] File inventory with SHA-256 and byte sizes.
- [ ] Source system, extraction date, and custodian recorded.
- [ ] Version/commit identifiers for each component.
- [ ] Chain-of-custody log from extraction to delivery.
- [ ] No files added after inventory without a new signed manifest.

## 5. Technical quality

- [ ] Language and dialect inventory (COBOL, JCL, Fortran, other).
- [ ] Build/compile metadata and copybook/PROC dependencies.
- [ ] Duplicate and vendored-code report.
- [ ] Test/spec artifacts identified separately.
- [ ] Samples provided for quality review before full transfer.

## 6. Agreement and delivery

- [ ] Executed agreement and term sheet on file.
- [ ] Representations, warranties, indemnities, and limitation of liability.
- [ ] Audit and takedown process.
- [ ] Delivery format, sharding, and checksum acceptance criteria.
- [ ] Deletion/return obligations after termination.
- [ ] Counsel sign-off recorded.
