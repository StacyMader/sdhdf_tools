"""Aggregate config schema shared by the CLI, YAML files, and direct
library/notebook use -- the same dataclasses back all three, so nothing
about the gridder's parameter set is CLI- or YAML-specific.
"""

from __future__ import annotations

from dataclasses import dataclass, field, is_dataclass
from pathlib import Path
from typing import Any

import yaml

from sdhdf_grid.grid.cube_writer import OutputConfig, SpectralConfig
from sdhdf_grid.grid.gridder import GridderConfig
from sdhdf_grid.grid.wcs_setup import WCSConfig


@dataclass
class SelectionConfig:
    beams: str | list[str] = "all"
    bands: str | list[str] = "all"


@dataclass
class GridConfig:
    wcs: WCSConfig = field(default_factory=WCSConfig)
    grid: GridderConfig = field(default_factory=GridderConfig)
    spectral: SpectralConfig = field(default_factory=SpectralConfig)
    output: OutputConfig = field(default_factory=OutputConfig)
    selection: SelectionConfig = field(default_factory=SelectionConfig)


def _update_dataclass(instance: Any, values: dict) -> Any:
    for key, val in values.items():
        if not hasattr(instance, key):
            msg = f"Unknown config key {key!r} for {type(instance).__name__}"
            raise ValueError(msg)
        current = getattr(instance, key)
        if is_dataclass(current) and isinstance(val, dict):
            _update_dataclass(current, val)
        else:
            setattr(instance, key, val)
    return instance


def load_config(path: str | Path | None) -> GridConfig:
    """Load a `GridConfig` from a YAML file, falling back to defaults for
    anything unset. `path=None` returns pure defaults."""
    cfg = GridConfig()
    if path is None:
        return cfg

    with Path(path).open() as f:
        raw = yaml.safe_load(f) or {}

    # Map the flatter YAML section names onto the dataclass field names.
    # "kernel" and "statistic" are separate YAML sections for readability but
    # both live on GridderConfig (the "grid" field) -- merged in order below.
    section_map = {
        "wcs": "wcs",
        "kernel": "grid",
        "statistic": "grid",
        "spectral": "spectral",
        "output": "output",
        "selection": "selection",
    }
    for yaml_key, field_name in section_map.items():
        if yaml_key in raw:
            _update_dataclass(getattr(cfg, field_name), raw[yaml_key])

    return cfg
