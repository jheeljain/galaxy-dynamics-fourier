"""Load config/config.yaml and expose a short, stable hash of its contents.

Every number that is not a physical constant lives in config/config.yaml, and
every derived data product records the hash returned by :func:`config_hash`, so
a table can always be traced back to the exact parameters that produced it.

The hash is taken over the raw bytes of the file with newlines normalised to
"\\n", so it is stable across Windows/Unix checkouts but changes whenever any
value or comment changes. That is deliberate: a comment change is a provenance
change worth noticing.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import yaml

__all__ = [
    "PROJECT_ROOT",
    "DEFAULT_CONFIG_PATH",
    "Config",
    "load_config",
    "config_hash",
    "resolve_path",
]

# src/disk_fourier/config.py -> src/disk_fourier -> src -> repository root
PROJECT_ROOT: Path = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH: Path = PROJECT_ROOT / "config" / "config.yaml"

#: Marker for values that are not decided yet. Reading one is a bug, not a
#: default, so :meth:`Config.get` refuses to return it silently.
PLACEHOLDER = "PLACEHOLDER"

_HASH_LENGTH = 12

#: Sentinel distinguishing "no default given" from an explicit ``default=None``.
_MISSING = object()


class PlaceholderError(KeyError):
    """Raised when a config value is still PLACEHOLDER."""


def _normalise(raw: bytes) -> bytes:
    """Normalise line endings so the hash does not depend on the checkout."""
    return raw.replace(b"\r\n", b"\n").replace(b"\r", b"\n")


def config_hash(path: str | Path = DEFAULT_CONFIG_PATH, length: int = _HASH_LENGTH) -> str:
    """Return the first ``length`` hex characters of the SHA-256 of the file.

    Stamped onto every derived product together with ``git describe``.
    """
    raw = Path(path).read_bytes()
    return hashlib.sha256(_normalise(raw)).hexdigest()[:length]


class Config:
    """A loaded configuration: the parsed mapping plus its provenance."""

    def __init__(self, data: dict[str, Any], path: Path, sha: str) -> None:
        self.data = data
        self.path = path
        self.hash = sha

    # -- access ----------------------------------------------------------
    def get(self, dotted_key: str, default: Any = _MISSING) -> Any:
        """Return the value at ``"section.sub.key"``.

        Raises :class:`PlaceholderError` if the value is still PLACEHOLDER, so
        an undecided parameter can never leak into a result. Pass ``default``
        to tolerate a missing key; a PLACEHOLDER still raises.
        """
        node: Any = self.data
        for part in dotted_key.split("."):
            if not isinstance(node, dict) or part not in node:
                if default is not _MISSING:
                    return default
                raise KeyError(f"{dotted_key!r} is not in {self.path}")
            node = node[part]
        if node == PLACEHOLDER:
            raise PlaceholderError(
                f"{dotted_key!r} is still {PLACEHOLDER} in {self.path.name}; "
                "the comment beside it names the prompt that decides it"
            )
        return node

    def __getitem__(self, key: str) -> Any:
        return self.data[key]

    def __contains__(self, key: str) -> bool:
        return key in self.data

    def placeholders(self) -> list[str]:
        """Every dotted key whose value is still PLACEHOLDER, sorted."""
        found: list[str] = []

        def walk(node: Any, prefix: str) -> None:
            if isinstance(node, dict):
                for key, value in node.items():
                    walk(value, f"{prefix}.{key}" if prefix else str(key))
            elif node == PLACEHOLDER:
                found.append(prefix)

        walk(self.data, "")
        return sorted(found)

    def path_for(self, key: str) -> Path:
        """Resolve a ``paths.*`` entry to an absolute path."""
        return resolve_path(self.get(f"paths.{key}"))

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"Config(path={self.path.name!r}, hash={self.hash!r}, sections={sorted(self.data)})"


def load_config(path: str | Path = DEFAULT_CONFIG_PATH) -> Config:
    """Load the YAML configuration and return a :class:`Config`."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"config file not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"{path} did not parse to a mapping")
    return Config(data=data, path=path, sha=config_hash(path))


def resolve_path(relative: str | Path) -> Path:
    """Resolve a repository-relative path against the project root."""
    candidate = Path(relative)
    return candidate if candidate.is_absolute() else (PROJECT_ROOT / candidate)
