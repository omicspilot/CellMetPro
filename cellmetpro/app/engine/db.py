"""Database access: SQLite in WAL mode, synchronous SQLAlchemy 2, Alembic.

WAL (write-ahead logging) lets the job runner subprocess write progress while
the UI reads, without readers blocking the writer. Foreign keys are off by
default in SQLite and are switched on per connection, so deletes cascade.

The schema is created and upgraded only through Alembic migrations
(:func:`init_db`), never with ``Base.metadata.create_all``: a database
created by an older app version must be upgraded in place, not recreated.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from sqlalchemy import Engine, create_engine, event
from sqlalchemy.orm import Session, sessionmaker

from cellmetpro.app.engine.config import AppConfig

logger = logging.getLogger(__name__)

MIGRATIONS_DIR = Path(__file__).parent / "migrations"
BUSY_TIMEOUT_MS = 5000  # wait for a concurrent writer instead of failing


def _set_sqlite_pragmas(dbapi_connection: Any, connection_record: Any) -> None:
    cursor = dbapi_connection.cursor()
    try:
        cursor.execute("PRAGMA journal_mode=WAL")
        cursor.execute("PRAGMA synchronous=NORMAL")  # safe with WAL, faster
        cursor.execute("PRAGMA foreign_keys=ON")
        cursor.execute(f"PRAGMA busy_timeout={BUSY_TIMEOUT_MS}")
    finally:
        cursor.close()


def create_db_engine(db_url: str) -> Engine:
    """Engine with the SQLite pragmas applied to every new connection."""
    engine = create_engine(db_url, future=True)
    if engine.dialect.name == "sqlite":
        event.listen(engine, "connect", _set_sqlite_pragmas)
    return engine


def make_session_factory(engine: Engine) -> sessionmaker[Session]:
    """Sessions that keep loaded attributes after commit (no surprise reloads)."""
    return sessionmaker(engine, expire_on_commit=False)


@contextmanager
def session_scope(factory: sessionmaker[Session]) -> Iterator[Session]:
    """Transaction: commit on success, roll back on any exception."""
    session = factory()
    try:
        yield session
        session.commit()
    except BaseException:
        session.rollback()
        raise
    finally:
        session.close()


def alembic_config(db_url: str) -> Any:
    """Alembic configuration pointing at the packaged migrations."""
    from alembic.config import Config

    cfg = Config()
    cfg.set_main_option("script_location", str(MIGRATIONS_DIR))
    cfg.set_main_option("sqlalchemy.url", db_url)
    return cfg


def upgrade_db(db_url: str, revision: str = "head") -> None:
    """Apply migrations up to ``revision``."""
    from alembic import command

    command.upgrade(alembic_config(db_url), revision)


def current_revision(engine: Engine) -> str | None:
    """Migration revision the database is at (None if never migrated)."""
    from alembic.runtime.migration import MigrationContext

    with engine.connect() as connection:
        rev: str | None = MigrationContext.configure(connection).get_current_revision()
        return rev


def init_db(config: AppConfig) -> Engine:
    """Create the data directories, migrate the database to the latest schema.

    Returns
    -------
    Engine
        Engine for ``config.db_url``.
    """
    config.ensure_dirs()
    upgrade_db(config.db_url)
    engine = create_db_engine(config.db_url)
    logger.info(f"Database ready at {config.db_path} ({current_revision(engine)})")
    return engine
