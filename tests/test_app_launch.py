"""Tests for `cellmetpro app` and the launcher (roadmap 0.4); no server started."""

from __future__ import annotations

import logging
from pathlib import Path

import pytest

from cellmetpro.app import launcher
from cellmetpro.cli import create_parser, main


class TestAppParser:
    def test_defaults(self):
        args = create_parser().parse_args(["app"])
        assert (args.host, args.port, args.data_dir) == ("127.0.0.1", 8000, None)
        assert args.open_browser is True

    def test_flags(self):
        args = create_parser().parse_args(
            ["app", "--host", "0.0.0.0", "--port", "9000", "--data-dir", "/d"]
        )
        assert (args.host, args.port, args.data_dir) == ("0.0.0.0", 9000, Path("/d"))
        assert create_parser().parse_args(["app", "--no-browser"]).open_browser is False
        assert (
            create_parser().parse_args(["app", "--open-browser"]).open_browser is True
        )

    def test_browser_flags_exclusive(self):
        with pytest.raises(SystemExit):
            create_parser().parse_args(["app", "--open-browser", "--no-browser"])


class TestAppCommand:
    def test_missing_extra_gives_install_hint(self, monkeypatch, caplog):
        monkeypatch.setattr(launcher, "missing_app_dependencies", lambda: ["shiny"])
        with caplog.at_level(logging.ERROR):
            assert main(["app"]) == 1
        assert "cellmetpro[app]" in caplog.text

    def test_passes_options_to_serve(self, monkeypatch, tmp_path):
        calls = {}
        monkeypatch.setattr(launcher, "missing_app_dependencies", lambda: [])
        monkeypatch.setattr(launcher, "serve", lambda **kw: calls.update(kw))
        code = main(
            ["app", "--port", "8123", "--data-dir", str(tmp_path), "--no-browser"]
        )
        assert code == 0
        assert calls == {
            "host": "127.0.0.1",
            "port": 8123,
            "data_dir": tmp_path,
            "open_browser": False,
        }

    def test_invalid_port_exit_code(self, monkeypatch):
        monkeypatch.setattr(launcher, "missing_app_dependencies", lambda: [])
        assert main(["app", "--port", "0"]) == 1


class TestServe:
    @pytest.fixture
    def fake_run_app(self, monkeypatch):
        pytest.importorskip("shiny")
        import shiny

        calls = {}
        monkeypatch.setattr(shiny, "run_app", lambda app, **kw: calls.update(kw))
        return calls

    def test_creates_data_dir_and_runs(self, fake_run_app, tmp_path):
        data_dir = tmp_path / "nested" / "data"
        launcher.serve(port=8001, data_dir=data_dir, open_browser=False)
        assert data_dir.is_dir()
        assert fake_run_app == {
            "host": "127.0.0.1",
            "port": 8001,
            "launch_browser": False,
        }

    def test_non_loopback_warns(self, fake_run_app, tmp_path, caplog):
        with caplog.at_level(logging.WARNING):
            launcher.serve(host="0.0.0.0", data_dir=tmp_path, open_browser=False)
        assert "no authentication" in caplog.text

    @pytest.mark.parametrize(
        "host, expected",
        [
            ("127.0.0.1", True),
            ("localhost", True),
            ("::1", True),
            ("0.0.0.0", False),
            ("192.168.1.10", False),
            ("myserver", False),
        ],
    )
    def test_is_loopback(self, host, expected):
        assert launcher.is_loopback(host) is expected


def test_create_app(tmp_path):
    pytest.importorskip("shiny")
    from shiny import App

    from cellmetpro.app.ui.app import create_app

    assert isinstance(create_app(tmp_path), App)


def test_library_import_does_not_load_app():
    """`import cellmetpro` and the CLI must not pull in Shiny or the app."""
    import subprocess
    import sys

    code = (
        "import sys, cellmetpro, cellmetpro.cli, cellmetpro.core; "
        "bad = [m for m in sys.modules if m.startswith(('shiny', 'cellmetpro.app'))]; "
        "print(bad); sys.exit(1 if bad else 0)"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stdout + result.stderr
