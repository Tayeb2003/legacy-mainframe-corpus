"""Tests for registry validation."""
from pipeline import registry
from pipeline.model import Source


def _source(**kwargs):
    defaults = dict(
        source_id="x", url="https://example.com", access_method="git",
        license="MIT", license_evidence="LICENSE", estimated_loc=0,
        measured_loc=0, languages=["FORTRAN"], era="2020s", region=["US"],
        redistribution="permissive", last_checked="2026-12-07",
        risk_rating="low", status="planned",
    )
    defaults.update(kwargs)
    return Source(**defaults)


def test_valid_registry():
    errors = registry.validate_registry([_source()])
    assert errors == []


def test_duplicate_id():
    errors = registry.validate_registry([_source(), _source()])
    assert any("Duplicate" in e for e in errors)


def test_license_without_evidence():
    errors = registry.validate_registry([_source(license="MIT", license_evidence="")])
    assert any("no evidence" in e for e in errors)
