"""Configuration loading for the pipeline."""
from pathlib import Path
import yaml
from typing import Dict, Any, List, Optional


DEFAULT_CONFIG_DIR = Path(__file__).parent.parent / "config"


def load_yaml(path: Path) -> Dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def load_pipeline_config() -> Dict[str, Any]:
    return load_yaml(DEFAULT_CONFIG_DIR / "pipeline.yaml")


def load_license_config() -> Dict[str, Any]:
    return load_yaml(DEFAULT_CONFIG_DIR / "licenses.yaml")


def load_safety_config() -> Dict[str, Any]:
    return load_yaml(DEFAULT_CONFIG_DIR / "safety_rules.yaml")


def load_export_config() -> Dict[str, Any]:
    return load_yaml(DEFAULT_CONFIG_DIR / "export_lexicon.yaml")


class Config:
    _instance: Optional["Config"] = None

    def __init__(self):
        self.pipeline = load_pipeline_config()
        self.licenses = load_license_config()
        self.safety = load_safety_config()
        self.export = load_export_config()

    @classmethod
    def get(cls) -> "Config":
        if cls._instance is None:
            cls._instance = Config()
        return cls._instance

    def green_licenses(self) -> Dict[str, Dict[str, Any]]:
        return self.licenses.get("green", {})

    def yellow_licenses(self) -> List[str]:
        return self.licenses.get("yellow", [])

    def red_licenses(self) -> List[str]:
        return self.licenses.get("red", [])

    def is_green(self, spdx: str) -> bool:
        return spdx in self.green_licenses()

    def is_yellow(self, spdx: str) -> bool:
        return spdx in self.yellow_licenses()

    def is_red(self, spdx: str) -> bool:
        return spdx in self.red_licenses()

    def get_fetch_config(self) -> Dict[str, Any]:
        return self.pipeline.get("fetch", {})

    def get_loc_config(self) -> Dict[str, Any]:
        return self.pipeline.get("loc", {})

    def get_dedupe_config(self) -> Dict[str, Any]:
        return self.pipeline.get("dedupe", {})

    def get_validation_config(self) -> Dict[str, Any]:
        return self.pipeline.get("validation", {})

    def get_review_config(self) -> Dict[str, Any]:
        return self.pipeline.get("review", {})

    def get_seed(self) -> int:
        return self.pipeline.get("seed", 20261207)
