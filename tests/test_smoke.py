"""Smoke tests: the package imports, the config loads, the layout exists.

These are structural checks only. They deliberately assert nothing scientific,
because nothing scientific has been implemented yet.
"""

from __future__ import annotations

import importlib

import pytest

from disk_fourier import __all__ as MODULE_NAMES
from disk_fourier import config as config_module

REQUIRED_SECTIONS = (
    "paths",
    "sdss",
    "sample",
    "preprocessing",
    "geometry",
    "fourier",
    "validation",
    "stats",
)

REQUIRED_DIRS = (
    "src/disk_fourier",
    "scripts",
    "scripts/figures",
    "tests",
    "notebooks",
    "config",
    "docs",
    "logs",
    "poster",
    "paper",
    "data/external",
    "data/raw",
    "data/interim",
    "data/processed",
    "results/tables",
    "results/figures",
    "results/validation",
)

REQUIRED_FILES = (
    "README.md",
    "pyproject.toml",
    "requirements.txt",
    "requirements-lock.txt",
    ".gitignore",
    "config/config.yaml",
    "data/README.md",
    "docs/literature.md",
    "docs/research_log.md",
    "docs/decisions.md",
    "docs/analysis_plan.md",
    "docs/methods.md",
)


@pytest.mark.parametrize("name", MODULE_NAMES)
def test_every_module_imports(name: str) -> None:
    module = importlib.import_module(f"disk_fourier.{name}")
    assert module.__doc__, f"disk_fourier.{name} has no docstring"


def test_third_party_stack_imports() -> None:
    for name in (
        "numpy",
        "scipy",
        "pandas",
        "pyarrow",
        "astropy",
        "astroquery",
        "photutils",
        "skimage",
        "sklearn",
        "statsmodels",
        "matplotlib",
        "yaml",
        "tqdm",
        "requests",
    ):
        importlib.import_module(name)


def test_config_loads_with_every_required_section() -> None:
    cfg = config_module.load_config()
    for section in REQUIRED_SECTIONS:
        assert section in cfg, f"config/config.yaml is missing section {section!r}"


def test_config_hash_is_short_and_stable() -> None:
    first = config_module.config_hash()
    second = config_module.config_hash()
    assert first == second
    assert len(first) == 12
    assert all(char in "0123456789abcdef" for char in first)
    assert config_module.load_config().hash == first


def test_dotted_get_returns_a_decided_value() -> None:
    cfg = config_module.load_config()
    assert cfg.get("sdss.pixel_scale_arcsec") == pytest.approx(0.396)
    assert cfg.get("sdss.data_release") == 17
    assert cfg.get("geometry.exp_rad_to_h") == pytest.approx(1.678)


def test_get_refuses_to_return_a_placeholder() -> None:
    """An undecided parameter must never leak silently into a result."""
    cfg = config_module.load_config()
    placeholders = cfg.placeholders()
    assert placeholders, "expected some PLACEHOLDER values at this stage"
    with pytest.raises(config_module.PlaceholderError):
        cfg.get(placeholders[0])


def test_get_raises_on_unknown_key_but_honours_a_default() -> None:
    cfg = config_module.load_config()
    with pytest.raises(KeyError):
        cfg.get("sdss.not_a_real_key")
    assert cfg.get("sdss.not_a_real_key", default=None) is None


@pytest.mark.parametrize("relative", REQUIRED_DIRS)
def test_required_directory_exists(relative: str) -> None:
    assert (config_module.PROJECT_ROOT / relative).is_dir()


@pytest.mark.parametrize("relative", REQUIRED_FILES)
def test_required_file_exists(relative: str) -> None:
    assert (config_module.PROJECT_ROOT / relative).is_file()


@pytest.mark.parametrize("key", ["data_raw", "data_processed", "results_tables", "logs"])
def test_configured_paths_resolve_to_existing_directories(key: str) -> None:
    assert config_module.load_config().path_for(key).is_dir()
