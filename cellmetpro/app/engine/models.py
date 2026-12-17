"""Database models: projects, registered files and analysis jobs.

Ported from ``cellmetpro-ui`` (``cellmetpro_server/models.py``) and adapted:

- synchronous SQLAlchemy 2 (single user: no reason for async)
- enums stored as their string values (no database-level enum, so adding a
  member needs no migration)
- timestamps always timezone-aware UTC, also on SQLite (which drops tz info)
- ``Job`` gains ``params``, ``cellmetpro_version``, ``pid``, start / finish
  times, a ``cancelled`` status, and progress as ``step`` + ``done`` / ``total``
  (the library's progress protocol, :mod:`cellmetpro.core.progress`)

Any change here needs a new Alembic migration
(``cellmetpro/app/engine/migrations/versions``).
"""

from __future__ import annotations

import uuid
from datetime import datetime, timezone
from enum import Enum
from typing import Any

from sqlalchemy import JSON, DateTime, ForeignKey, Integer, MetaData, String, event
from sqlalchemy import Enum as SAEnum
from sqlalchemy.engine import Dialect
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, relationship
from sqlalchemy.types import TypeDecorator


def utcnow() -> datetime:
    """Current time, timezone-aware UTC."""
    return datetime.now(timezone.utc)


def new_id() -> str:
    """Random identifier for a row (UUID4, hex)."""
    return uuid.uuid4().hex


class UTCDateTime(TypeDecorator[datetime]):
    """Store UTC, always return aware UTC datetimes.

    SQLite has no timezone type: ``DateTime(timezone=True)`` comes back naive,
    and comparing naive with aware datetimes raises. Values are normalised to
    UTC on the way in and tagged UTC on the way out.
    """

    impl = DateTime
    cache_ok = True

    def process_bind_param(
        self, value: datetime | None, dialect: Dialect
    ) -> datetime | None:
        if value is None:
            return None
        if value.tzinfo is None:
            raise ValueError("Naive datetime: use timezone-aware UTC (utcnow())")
        return value.astimezone(timezone.utc).replace(tzinfo=None)

    def process_result_value(
        self, value: datetime | None, dialect: Dialect
    ) -> datetime | None:
        return None if value is None else value.replace(tzinfo=timezone.utc)


# -- enums ----------------------------------------------------------------


class FileType(str, Enum):
    """What a registered file contains."""

    # Inputs: data the user brings in
    RAW_COUNTS = "raw_counts"
    FILTERED_COUNTS = "filtered_counts"
    PREPROCESSED = "preprocessed"
    GENE_LIST = "gene_list"
    METADATA = "metadata"
    METABOLIC_MODEL = "metabolic_model"
    GENE_MAP = "gene_map"

    # Outputs: data a job produces
    COMPASS_RESULT = "compass_result"
    DIFFERENTIAL_RESULT = "differential_result"
    CLUSTERING_RESULT = "clustering_result"
    TRAJECTORY_RESULT = "trajectory_result"
    PATHWAY_ENRICHMENT_RESULT = "pathway_enrichment_result"
    PERTURBATION_RESULT = "perturbation_result"
    BATCH_CORRECTION_RESULT = "batch_correction_result"
    VISUALIZATION = "visualization"
    REPORT = "report"

    UNSPECIFIED = "unspecified"


class FileStatus(str, Enum):
    """Whether a registered file is usable (re-checked when a project opens)."""

    AVAILABLE = "available"
    MISSING = "missing"
    CORRUPTED = "corrupted"
    PROCESSING = "processing"


class AnalysisType(str, Enum):
    """Kind of analysis a job runs."""

    COMPASS = "compass"
    DIFFERENTIAL = "differential"
    CLUSTERING = "clustering"
    PATHWAY_ENRICHMENT = "pathway_enrichment"
    TRAJECTORY = "trajectory"
    PERTURBATION = "perturbation"
    BATCH_CORRECTION = "batch_correction"
    VISUALIZATION = "visualization"
    REPORT = "report"
    UNSPECIFIED = "unspecified"


class JobStatus(str, Enum):
    """Job lifecycle: pending → running → complete | failed | cancelled."""

    PENDING = "pending"
    RUNNING = "running"
    COMPLETE = "complete"
    FAILED = "failed"
    CANCELLED = "cancelled"

    @property
    def is_final(self) -> bool:
        """True once the job can no longer change state."""
        return self in FINAL_JOB_STATUSES


FINAL_JOB_STATUSES = frozenset(
    {JobStatus.COMPLETE, JobStatus.FAILED, JobStatus.CANCELLED}
)


def _enum_column(enum: type[Enum]) -> SAEnum:
    """String column holding enum *values* (``"raw_counts"``, not the name)."""
    return SAEnum(
        enum,
        native_enum=False,
        create_constraint=False,  # new members need no migration
        length=40,
        values_callable=lambda members: [m.value for m in members],
        validate_strings=True,
    )


# -- models ---------------------------------------------------------------

# Deterministic constraint names: Alembic needs them to alter SQLite tables
NAMING_CONVENTION = {
    "ix": "ix_%(column_0_label)s",
    "uq": "uq_%(table_name)s_%(column_0_name)s",
    "ck": "ck_%(table_name)s_%(constraint_name)s",
    "fk": "fk_%(table_name)s_%(column_0_name)s_%(referred_table_name)s",
    "pk": "pk_%(table_name)s",
}


class Base(DeclarativeBase):
    metadata = MetaData(naming_convention=NAMING_CONVENTION)


@event.listens_for(Base, "init", propagate=True)
def _assign_id(target: Base, args: tuple[Any, ...], kwargs: dict[str, Any]) -> None:
    """Give new rows their id at construction, not at flush.

    Services need ids before saving, e.g. to build a job's output directory.
    """
    if "id" not in kwargs and hasattr(type(target), "id"):
        kwargs["id"] = new_id()


class Project(Base):
    """A user's analysis project. Soft-deleted to the trash via ``deleted_at``."""

    __tablename__ = "projects"

    id: Mapped[str] = mapped_column(String(32), primary_key=True, default=new_id)
    name: Mapped[str] = mapped_column(String(200))
    description: Mapped[str | None] = mapped_column(String, nullable=True)
    workspace_path: Mapped[str | None] = mapped_column(String, nullable=True)
    created_at: Mapped[datetime] = mapped_column(UTCDateTime, default=utcnow)
    updated_at: Mapped[datetime] = mapped_column(
        UTCDateTime, default=utcnow, onupdate=utcnow
    )
    deleted_at: Mapped[datetime | None] = mapped_column(UTCDateTime, nullable=True)

    files: Mapped[list[File]] = relationship(
        back_populates="project", cascade="all, delete-orphan"
    )
    jobs: Mapped[list[Job]] = relationship(
        back_populates="project", cascade="all, delete-orphan"
    )

    @property
    def in_trash(self) -> bool:
        return self.deleted_at is not None


class File(Base):
    """A file registered by path (inputs) or produced by a job (``job_id`` set).

    Registered inputs are never modified or deleted by the app.
    """

    __tablename__ = "files"

    id: Mapped[str] = mapped_column(String(32), primary_key=True, default=new_id)
    project_id: Mapped[str] = mapped_column(
        ForeignKey("projects.id", ondelete="CASCADE"), index=True
    )
    filename: Mapped[str] = mapped_column(String)
    path: Mapped[str] = mapped_column(String)  # absolute, resolved
    size_bytes: Mapped[int] = mapped_column(Integer)
    file_type: Mapped[FileType] = mapped_column(
        _enum_column(FileType), default=FileType.UNSPECIFIED
    )
    status: Mapped[FileStatus] = mapped_column(
        _enum_column(FileStatus), default=FileStatus.AVAILABLE
    )
    job_id: Mapped[str | None] = mapped_column(
        ForeignKey("jobs.id", ondelete="SET NULL"), nullable=True, index=True
    )
    created_at: Mapped[datetime] = mapped_column(UTCDateTime, default=utcnow)

    project: Mapped[Project] = relationship(back_populates="files")
    job: Mapped[Job | None] = relationship(back_populates="outputs")

    @property
    def is_output(self) -> bool:
        """Produced by a job (and so owned by the app), not a user input."""
        return self.job_id is not None


class Job(Base):
    """One analysis run, executed in its own subprocess."""

    __tablename__ = "jobs"

    id: Mapped[str] = mapped_column(String(32), primary_key=True, default=new_id)
    project_id: Mapped[str] = mapped_column(
        ForeignKey("projects.id", ondelete="CASCADE"), index=True
    )
    analysis_type: Mapped[AnalysisType] = mapped_column(
        _enum_column(AnalysisType), default=AnalysisType.UNSPECIFIED
    )
    status: Mapped[JobStatus] = mapped_column(
        _enum_column(JobStatus), default=JobStatus.PENDING, index=True
    )
    params: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    results_meta: Mapped[dict[str, Any] | None] = mapped_column(JSON, nullable=True)

    # Progress, as reported by the library (ProgressEvent)
    step: Mapped[str] = mapped_column(String(64), default="")
    progress_done: Mapped[int] = mapped_column(Integer, default=0)
    progress_total: Mapped[int] = mapped_column(Integer, default=0)
    message: Mapped[str] = mapped_column(String, default="")

    # Provenance and process tracking
    cellmetpro_version: Mapped[str] = mapped_column(String(32), default="")
    pid: Mapped[int | None] = mapped_column(Integer, nullable=True)

    created_at: Mapped[datetime] = mapped_column(UTCDateTime, default=utcnow)
    updated_at: Mapped[datetime] = mapped_column(
        UTCDateTime, default=utcnow, onupdate=utcnow
    )
    started_at: Mapped[datetime | None] = mapped_column(UTCDateTime, nullable=True)
    finished_at: Mapped[datetime | None] = mapped_column(UTCDateTime, nullable=True)

    project: Mapped[Project] = relationship(back_populates="jobs")
    outputs: Mapped[list[File]] = relationship(back_populates="job")

    @property
    def progress_fraction(self) -> float:
        """Completed fraction of the current step, in [0, 1]."""
        if self.progress_total <= 0:
            return 1.0 if self.status == JobStatus.COMPLETE else 0.0
        return min(1.0, self.progress_done / self.progress_total)
