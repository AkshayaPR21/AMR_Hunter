import gzip
import uuid
from pathlib import Path

from app.core.config import UPLOAD_DIR

CHUNK = 1024 * 1024


class FileTooLarge(ValueError):
    pass


def _copy_limited(src, dst, max_bytes: int) -> None:
    total = 0
    while chunk := src.read(CHUNK):
        total += len(chunk)
        if total > max_bytes:
            raise FileTooLarge(f"File exceeds the {max_bytes // (1024 * 1024)} MB limit")
        dst.write(chunk)


def save_upload(fileobj, max_bytes: int) -> Path:
    """Stream an upload to disk, unpack .gz by content (not extension), return the FASTA path."""
    raw = UPLOAD_DIR / f"{uuid.uuid4().hex}.upload"
    final = raw.with_suffix(".fasta")
    try:
        with open(raw, "wb") as out:
            _copy_limited(fileobj, out, max_bytes)
        with open(raw, "rb") as f:
            is_gz = f.read(2) == b"\x1f\x8b"
        if is_gz:
            with gzip.open(raw, "rb") as src, open(final, "wb") as out:
                _copy_limited(src, out, max_bytes)
            raw.unlink()
        else:
            raw.rename(final)
        if final.stat().st_size == 0:
            raise ValueError("File is empty")
        return final
    except Exception:
        raw.unlink(missing_ok=True)
        final.unlink(missing_ok=True)
        raise