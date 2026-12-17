"""Database layer and models (roadmap 1.2, 1.3)."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone

import pytest
from sqlalchemy import select, text
from sqlalchemy.exc import StatementError

from cellmetpro.app.engine.config import load_config
from cellmetpro.app.engine.db import (
    current_revision,
    init_db,
    make_session_factory,
    session_scope,
)
from cellmetpro.app.engine.models import (
    AnalysisType,
    File,
    FileStatus,
    FileType,
    Job,
    JobStatus,
    Project,
)


@pytest.fixture
def config(tmp_path):
    return load_config(data_dir=tmp_path / "data", env={})


@pytest.fixture
def engine(config):
    engine = init_db(config)
    yield engine
    engine.dispose()


@pytest.fixture
def sessions(engine):
    return make_session_factory(engine)


def add_project_with_children(sessions) -> tuple[str, str, str]:
    with session_scope(sessions) as s:
        project = Project(name="p1")
        job = Job(project=project, analysis_type=AnalysisType.COMPASS)
        s.add_all([project, job])
        s.flush()
        file = File(
            project=project,
            filename="x.h5ad",
            path="/data/x.h5ad",
            size_bytes=10,
            file_type=FileType.COMPASS_RESULT,
            job=job,
        )
        s.add(file)
        s.flush()
        return project.id, job.id, file.id


class TestInitDb:
    def test_creates_database_at_latest_revision(self, config, engine):
        assert config.db_path.is_file()
        assert current_revision(engine) == "0001"

    def test_idempotent(self, config, engine):
        init_db(config).dispose()  # second start on an existing database
        assert current_revision(engine) == "0001"

    def test_sqlite_pragmas(self, engine):
        with engine.connect() as c:
            assert c.exec_driver_sql("PRAGMA journal_mode").scalar() == "wal"
            assert c.exec_driver_sql("PRAGMA foreign_keys").scalar() == 1

    def test_models_match_migrations(self, engine):
        """A model change without a migration fails here."""
        from alembic.autogenerate import compare_metadata
        from alembic.migration import MigrationContext

        from cellmetpro.app.engine.models import Base

        with engine.connect() as c:
            assert compare_metadata(MigrationContext.configure(c), Base.metadata) == []


class TestSessionScope:
    def test_commits(self, sessions):
        with session_scope(sessions) as s:
            s.add(Project(name="kept"))
        with session_scope(sessions) as s:
            assert s.scalar(select(Project.name)) == "kept"

    def test_rolls_back_on_error(self, sessions):
        with pytest.raises(RuntimeError):
            with session_scope(sessions) as s:
                s.add(Project(name="lost"))
                s.flush()
                raise RuntimeError
        with session_scope(sessions) as s:
            assert s.scalar(select(Project)) is None


class TestModels:
    def test_defaults(self, sessions):
        with session_scope(sessions) as s:
            job = Job(project=Project(name="p"))
            s.add(job)
            s.flush()
            assert len(job.id) == 32
            assert job.status is JobStatus.PENDING
            assert job.analysis_type is AnalysisType.UNSPECIFIED
            assert job.params == {} and job.progress_done == 0

    def test_ids_assigned_at_construction(self):
        project = Project(name="p")
        assert project.id is not None and len(project.id) == 32
        assert Project(name="q", id="fixed").id == "fixed"
        assert Project(name="r").id != project.id

    def test_enums_stored_as_values(self, sessions, engine):
        add_project_with_children(sessions)
        with engine.connect() as c:
            row = c.execute(text("SELECT file_type, status FROM files")).one()
        assert tuple(row) == ("compass_result", "available")
        with session_scope(sessions) as s:
            file = s.scalar(select(File))
            assert file.file_type is FileType.COMPASS_RESULT
            assert file.status is FileStatus.AVAILABLE

    def test_invalid_enum_string_rejected(self, sessions):
        with pytest.raises(StatementError):
            with session_scope(sessions) as s:
                job = Job(project=Project(name="p"))
                s.add(job)
                s.flush()
                job.status = "exploded"  # type: ignore[assignment]
                s.flush()

    def test_timestamps_are_aware_utc(self, sessions):
        with session_scope(sessions) as s:
            project = Project(name="p")
            s.add(project)
            pid = project.id
        with session_scope(sessions) as s:
            created = s.get(Project, pid).created_at
        assert created.tzinfo is timezone.utc
        assert abs(datetime.now(timezone.utc) - created) < timedelta(minutes=1)

    def test_other_timezones_normalised(self, sessions):
        cet = timezone(timedelta(hours=1))
        with session_scope(sessions) as s:
            project = Project(name="p", deleted_at=datetime(2026, 1, 1, 13, tzinfo=cet))
            s.add(project)
            pid = project.id
        with session_scope(sessions) as s:
            assert s.get(Project, pid).deleted_at == datetime(
                2026, 1, 1, 12, tzinfo=timezone.utc
            )

    def test_naive_datetime_rejected(self, sessions):
        with pytest.raises(StatementError, match="Naive datetime"):
            with session_scope(sessions) as s:
                s.add(Project(name="p", deleted_at=datetime(2026, 1, 1)))

    def test_project_delete_cascades(self, sessions, engine):
        project_id, _, _ = add_project_with_children(sessions)
        with session_scope(sessions) as s:
            s.delete(s.get(Project, project_id))
        with engine.connect() as c:
            for table in ("projects", "jobs", "files"):
                assert c.execute(text(f"SELECT count(*) FROM {table}")).scalar() == 0

    def test_database_level_cascade(self, sessions, engine):
        """Foreign keys are enforced by SQLite itself, not only by the ORM."""
        add_project_with_children(sessions)
        with engine.begin() as c:
            c.execute(text("DELETE FROM projects"))
        with engine.connect() as c:
            assert c.execute(text("SELECT count(*) FROM files")).scalar() == 0

    def test_deleting_job_keeps_its_files(self, sessions, engine):
        _, job_id, file_id = add_project_with_children(sessions)
        with engine.begin() as c:
            c.execute(text("DELETE FROM jobs WHERE id = :id"), {"id": job_id})
        with session_scope(sessions) as s:
            file = s.get(File, file_id)
            assert file is not None and file.job_id is None

    def test_job_status_and_progress_helpers(self):
        assert JobStatus.CANCELLED.is_final and not JobStatus.RUNNING.is_final
        job = Job(status=JobStatus.RUNNING, progress_done=3, progress_total=12)
        assert job.progress_fraction == 0.25
        assert Job(status=JobStatus.COMPLETE, progress_total=0).progress_fraction == 1
        assert Job(status=JobStatus.PENDING, progress_total=0).progress_fraction == 0

    def test_project_trash_and_output_flags(self, sessions):
        _, _, file_id = add_project_with_children(sessions)
        with session_scope(sessions) as s:
            file = s.get(File, file_id)
            assert file.is_output
            assert not file.project.in_trash
