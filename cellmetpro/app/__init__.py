"""CellMetPro graphical app (``cellmetpro app``), installed with ``cellmetpro[app]``.

Layering, enforced by import-linter (``[tool.importlinter]`` in pyproject):

- ``cellmetpro.app.ui``: Shiny client; calls the engine, never runs analyses.
- ``cellmetpro.app.engine``: projects, files, jobs; pure Python, no Shiny.
- the library (``cellmetpro.core``, ``analysis``, ...) never imports ``app``.

This module must stay import-light: nothing heavy is imported here.
"""
