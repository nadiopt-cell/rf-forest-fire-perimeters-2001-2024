"""Processing, validation and figure-generation utilities for the
Multi-Tier Dated Forest Fire Perimeter Dataset (European Russia and the Urals, 2001-2024).
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

__version__ = "5.0.0"

REPO_ROOT = Path(__file__).resolve().parents[1]


def load_config() -> ModuleType:
    """Load ``config.py`` from the repository root, falling back to ``config.example.py``."""
    config_py = REPO_ROOT / "config.py"
    path = config_py if config_py.exists() else REPO_ROOT / "config.example.py"
    spec = importlib.util.spec_from_file_location("config", path)
    if spec is None or spec.loader is None:  # pragma: no cover - defensive
        raise ImportError(f"Cannot load configuration from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module