"""App configuration: where data lives and how the server and job queue run.

Precedence, for every setting: explicit argument (CLI flag) > environment
variable > default. Nothing else in the app hard-codes a path or a port.

==============================  ===========================  ==================
Setting                         Environment variable         Default
==============================  ===========================  ==================
``data_dir``                    ``CELLMETPRO_DATA_DIR``      ``~/.cellmetpro``
``host``                        ``CELLMETPRO_HOST``          ``127.0.0.1``
``port``                        ``CELLMETPRO_PORT``          ``8000``
``max_concurrent_jobs``         ``CELLMETPRO_MAX_JOBS``      ``1``
==============================  ===========================  ==================

One job at a time by default: a COMPASS job already uses every performance
core (see ``benchmarks/BENCHMARK_RESULTS.md``).
"""

from __future__ import annotations

import os
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

ENV_DATA_DIR = "CELLMETPRO_DATA_DIR"
ENV_HOST = "CELLMETPRO_HOST"
ENV_PORT = "CELLMETPRO_PORT"
ENV_MAX_JOBS = "CELLMETPRO_MAX_JOBS"

DEFAULT_DATA_DIR = Path("~/.cellmetpro")
DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8000
DEFAULT_MAX_CONCURRENT_JOBS = 1

DB_FILENAME = "cellmetpro.db"


class ConfigError(ValueError):
    """Invalid configuration value (from a flag or the environment)."""


@dataclass(frozen=True)
class AppConfig:
    """Resolved app settings. Build with :func:`load_config`."""

    data_dir: Path
    host: str
    port: int
    max_concurrent_jobs: int

    @property
    def db_path(self) -> Path:
        """SQLite database file."""
        return self.data_dir / DB_FILENAME

    @property
    def db_url(self) -> str:
        """SQLAlchemy URL of the database."""
        return f"sqlite:///{self.db_path}"

    @property
    def projects_dir(self) -> Path:
        """Root of per-project outputs (``<projects_dir>/<project_id>/outputs``)."""
        return self.data_dir / "projects"

    @property
    def logs_dir(self) -> Path:
        """App and per-job log files."""
        return self.data_dir / "logs"

    def ensure_dirs(self) -> None:
        """Create the data directory tree if missing."""
        for directory in (self.data_dir, self.projects_dir, self.logs_dir):
            directory.mkdir(parents=True, exist_ok=True)


def _parse_int(name: str, raw: str) -> int:
    try:
        return int(raw)
    except ValueError:
        raise ConfigError(f"{name} must be an integer, got {raw!r}") from None


def load_config(
    data_dir: Path | str | None = None,
    host: str | None = None,
    port: int | None = None,
    max_concurrent_jobs: int | None = None,
    env: Mapping[str, str] | None = None,
) -> AppConfig:
    """Resolve settings from arguments, then environment, then defaults.

    Parameters
    ----------
    data_dir, host, port, max_concurrent_jobs
        Explicit values (e.g. CLI flags); ``None`` means "not given".
    env : Mapping, optional
        Environment to read (default ``os.environ``); injectable for tests.

    Raises
    ------
    ConfigError
        If a value is malformed or out of range.
    """
    env = os.environ if env is None else env

    if data_dir is None:
        data_dir = env.get(ENV_DATA_DIR) or DEFAULT_DATA_DIR
    if host is None:
        host = env.get(ENV_HOST) or DEFAULT_HOST
    if port is None:
        raw = env.get(ENV_PORT)
        port = _parse_int(ENV_PORT, raw) if raw else DEFAULT_PORT
    if max_concurrent_jobs is None:
        raw = env.get(ENV_MAX_JOBS)
        max_concurrent_jobs = (
            _parse_int(ENV_MAX_JOBS, raw) if raw else DEFAULT_MAX_CONCURRENT_JOBS
        )

    if not 0 < port < 65536:
        raise ConfigError(f"Invalid port: {port}")
    if max_concurrent_jobs < 1:
        raise ConfigError(
            f"max_concurrent_jobs must be at least 1, got {max_concurrent_jobs}"
        )
    if not host.strip():
        raise ConfigError("host must not be empty")

    return AppConfig(
        data_dir=Path(data_dir).expanduser().resolve(),
        host=host.strip(),
        port=port,
        max_concurrent_jobs=max_concurrent_jobs,
    )
