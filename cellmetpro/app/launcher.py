"""Start the CellMetPro app server (``cellmetpro app``).

Settings come from :func:`cellmetpro.app.engine.config.load_config` (flags >
environment > defaults). Single-instance locking, free-port selection and
opening the browser only once the server answers come with roadmap step 2.1.
"""

from __future__ import annotations

import ipaddress
import logging

from cellmetpro.app.engine.config import AppConfig

logger = logging.getLogger(__name__)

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


def serve(config: AppConfig, open_browser: bool = True) -> None:
    """Prepare the data directory and database, then serve until interrupted.

    Parameters
    ----------
    config : AppConfig
        Resolved settings. A host other than loopback exposes the app, which
        has no authentication and can browse the filesystem, to the network.
    open_browser : bool
        Open the default browser on the app.
    """
    if not is_loopback(config.host):
        logger.warning(
            f"Binding to {config.host}: the app has no authentication and its "
            f"file browser exposes this machine's files to anyone who can reach it."
        )

    from cellmetpro.app.engine.db import init_db

    config.ensure_dirs()
    init_db(config)
    logger.info(f"Data directory: {config.data_dir}")

    from shiny import run_app

    if run_app is None:  # shiny's in-browser (Pyodide) build has no server
        raise RuntimeError("This Shiny build cannot run a server")

    from cellmetpro.app.ui.app import create_app

    logger.info(f"Serving CellMetPro on http://{config.host}:{config.port}")
    run_app(
        create_app(config),
        host=config.host,
        port=config.port,
        launch_browser=open_browser,
    )
