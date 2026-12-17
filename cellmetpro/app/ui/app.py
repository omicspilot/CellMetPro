"""Shiny app assembly.

Placeholder page until the UI modules (roadmap phase 2) exist.
"""

from __future__ import annotations

from shiny import App, Inputs, Outputs, Session, ui

from cellmetpro.app.engine.config import AppConfig


def create_app(config: AppConfig) -> App:
    """Build the Shiny app for a resolved configuration."""
    from cellmetpro import __version__

    page = ui.page_fluid(
        ui.h2("CellMetPro"),
        ui.p(f"Version {__version__}"),
        ui.p(f"Data directory: {config.data_dir}"),
        ui.p("The app is under construction."),
        title="CellMetPro",
    )

    def server(input: Inputs, output: Outputs, session: Session) -> None:
        pass

    return App(page, server)
