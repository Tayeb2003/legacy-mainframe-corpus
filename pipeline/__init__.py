"""Legacy Corpus Pipeline — COBOL, JCL, Fortran acquisition and packaging."""
from . import (
    classify,
    config,
    dedupe,
    enrich,
    loc,
    model,
    normalize,
    package,
    process,
    registry,
    safety,
    store,
    validate,
)

__version__ = "0.1.0"
__all__ = [
    "model", "config", "registry", "store", "normalize", "classify",
    "validate", "dedupe", "enrich", "safety", "package", "loc", "process",
]
