"""Start the CellMetPro app server (``cellmetpro app``).

Roadmap 0.4 scope: validate options, prepare the data directory, serve the
Shiny app. Single-instance locking, free-port selection and opening the
browser only once the server answers come with roadmap step 2.1; the
precedence of CLI flags over environment variables comes with step 1.1.
"""

from __future__ import annotations

import ipaddress
import logging
from pathlib import Path

logger = logging.getLogger(__name__)

DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8000
DEFAULT_DATA_DIR = Path.home() / ".cellmetpro"

#: Modules the ``[app]`` extra provides; checked before importing the UI.
REQUIRED_MODULES = ("shiny", "shinywidgets", "sqlalchemy", "alembic", "pydantic")


def missing_app_dependencies() -> list[str]:
    """Names of ``[app]`` extra modules that are not installed."""
    import importlib.util

    return [name for name in REQUIRED_MODULES if importlib.util.find_spec(name) is None]


def is_loopback(host: str) -> bool:
    """True for addresses only reachable from this machine."""
    if host == "localhost":
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:  # a hostname other than localhost
        return False


def serve(
    host: str = DEFAULT_HOST,
    port: int = DEFAULT_PORT,
    data_dir: Path | None = None,
    open_browser: bool = True,
) -> None:
    """Serve the app until interrupted.

    Parameters
    ----------
    host : str
        Interface to bind. Anything but loopback exposes the app, which has
        no authentication and can browse the filesystem, to the network.
    port : int
        TCP port.
    data_dir : Path, optional
        Where projects, the database and logs live (default ``~/.cellmetpro``).
    open_browser : bool
        Open the default browser on the app.
    """
    if not 0 < port < 65536:
        raise ValueError(f"Invalid port: {port}")
    if not is_loopback(host):
        logger.warning(
            f"Binding to {host}: the app has no authentication and its file "
            f"browser exposes this machine's files to anyone who can reach it."
        )

    data_dir = (data_dir or DEFAULT_DATA_DIR).expanduser().resolve()
    data_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Data directory: {data_dir}")

    from shiny import run_app

    from cellmetpro.app.ui.app import create_app

    logger.info(f"Serving CellMetPro on http://{host}:{port}")
    run_app(create_app(data_dir), host=host, port=port, launch_browser=open_browser)
