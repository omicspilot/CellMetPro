"""App configuration: flag > environment > default (roadmap 1.1)."""

from __future__ import annotations

from pathlib import Path

import pytest

from cellmetpro.app.engine.config import (
    DB_FILENAME,
    DEFAULT_HOST,
    DEFAULT_MAX_CONCURRENT_JOBS,
    DEFAULT_PORT,
    ConfigError,
    load_config,
)


def test_defaults():
    config = load_config(env={})
    assert config.data_dir == (Path.home() / ".cellmetpro").resolve()
    assert (config.host, config.port, config.max_concurrent_jobs) == (
        DEFAULT_HOST,
        DEFAULT_PORT,
        DEFAULT_MAX_CONCURRENT_JOBS,
    )


def test_environment_overrides_defaults(tmp_path):
    env = {
        "CELLMETPRO_DATA_DIR": str(tmp_path),
        "CELLMETPRO_HOST": "0.0.0.0",
        "CELLMETPRO_PORT": "9001",
        "CELLMETPRO_MAX_JOBS": "3",
    }
    config = load_config(env=env)
    assert (config.data_dir, config.host, config.port, config.max_concurrent_jobs) == (
        tmp_path.resolve(),
        "0.0.0.0",
        9001,
        3,
    )


def test_arguments_override_environment(tmp_path):
    env = {"CELLMETPRO_PORT": "9001", "CELLMETPRO_DATA_DIR": "/elsewhere"}
    config = load_config(data_dir=tmp_path, port=8002, env=env)
    assert config.port == 8002
    assert config.data_dir == tmp_path.resolve()


def test_empty_environment_values_fall_back_to_defaults():
    config = load_config(env={"CELLMETPRO_PORT": "", "CELLMETPRO_HOST": ""})
    assert (config.host, config.port) == (DEFAULT_HOST, DEFAULT_PORT)


def test_data_dir_is_expanded_and_absolute():
    config = load_config(data_dir="~/somewhere/../cmp", env={})
    assert config.data_dir.is_absolute()
    assert "~" not in str(config.data_dir) and ".." not in config.data_dir.parts


@pytest.mark.parametrize(
    "kwargs, env",
    [
        ({"port": 0}, {}),
        ({"port": 70000}, {}),
        ({}, {"CELLMETPRO_PORT": "eighty"}),
        ({"max_concurrent_jobs": 0}, {}),
        ({}, {"CELLMETPRO_MAX_JOBS": "-1"}),
        ({"host": "  "}, {}),
    ],
)
def test_invalid_values_raise(kwargs, env):
    with pytest.raises(ConfigError):
        load_config(env=env, **kwargs)


def test_derived_paths_and_ensure_dirs(tmp_path):
    config = load_config(data_dir=tmp_path / "d", env={})
    assert config.db_path == tmp_path.resolve() / "d" / DB_FILENAME
    assert config.db_url == f"sqlite:///{config.db_path}"
    config.ensure_dirs()
    assert config.projects_dir.is_dir() and config.logs_dir.is_dir()


def test_config_is_immutable(tmp_path):
    config = load_config(data_dir=tmp_path, env={})
    with pytest.raises(AttributeError):
        config.port = 1  # type: ignore[misc]
