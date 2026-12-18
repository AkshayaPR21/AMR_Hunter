import logging
from contextlib import contextmanager

from sqlalchemy import create_engine
from sqlalchemy.exc import SQLAlchemyError
from sqlalchemy.orm import sessionmaker

from app.core.config import REF_DB_URL, RESULT_DB_URL

log = logging.getLogger(__name__)


def make_engine(url: str):
    if url.startswith("sqlite"):
        return create_engine(url, connect_args={"check_same_thread": False})
    return create_engine(url, pool_size=5, max_overflow=10, pool_pre_ping=True)


ref_engine = make_engine(REF_DB_URL)
result_engine = make_engine(RESULT_DB_URL)
RefSession = sessionmaker(ref_engine, expire_on_commit=False)
ResultSession = sessionmaker(result_engine, expire_on_commit=False)


@contextmanager
def session_scope(factory):
    """One transaction: commit on success, roll back and log on failure."""
    s = factory()
    try:
        yield s
        s.commit()
    except SQLAlchemyError:
        s.rollback()
        log.exception("Database error, transaction rolled back")
        raise
    finally:
        s.close()
