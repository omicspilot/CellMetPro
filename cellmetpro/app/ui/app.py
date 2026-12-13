"""Shiny app assembly.

Placeholder page until the UI modules (roadmap phase 2) exist.
"""

from __future__ import annotations

from pathlib import Path

from shiny import App, Inputs, Outputs, Session, ui


def create_app(data_dir: Path) -> App:
    """Build the Shiny app for a data directory."""
    from cellmetpro import __version__

    page = ui.page_fluid(
        ui.h2("CellMetPro"),
        ui.p(f"Version {__version__}"),
        ui.p(f"Data directory: {data_dir}"),
        ui.p("The app is under construction."),
        title="CellMetPro",
    )

    def server(input: Inputs, output: Outputs, session: Session) -> None:
        pass

    return App(page, server)
