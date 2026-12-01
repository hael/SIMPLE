"""Serve the original MRC files of SIMPLE jobs as NICE downloads.

The Mol* viewer gets a compact display copy built by ``compress_volume.py``;
a download is always the file the SIMPLE job wrote, copied byte for byte. A
file that changes while it is read is never delivered as complete.
"""

# global imports
import os
import re
import zipfile
from contextlib import closing

# django imports
from django.http        import StreamingHttpResponse
from django.utils.cache import patch_cache_control
from django.utils.http  import content_disposition_header

# local imports
from .compress_volume   import volume_cache_version
from .helpers           import print_error


VOLUME_ZIP_MAX_FILES        = 256
VOLUME_DOWNLOAD_CHUNK_BYTES = 1 << 20

_UNSAFE_NAME_CHARACTERS = re.compile(r"[^A-Za-z0-9._-]+")


class VolumeChangedError(RuntimeError):
    """Raised when a volume changes on disk while it is being read."""


class _ZipChunkSink:
    """Unseekable write target that hands the ZIP writer's output back in pieces."""

    def __init__(self):
        self._chunks = []

    def write(self, data):
        self._chunks.append(bytes(data))
        return len(data)

    def flush(self):
        pass

    def pop(self):
        """Return and forget everything written since the last call."""
        data = b"".join(self._chunks)
        self._chunks = []
        return data


# ------------------------------------------------------------------
# Reading
# ------------------------------------------------------------------

def _file_snapshot(path):
    """Return the file's (version, size), raising OSError when it changes while looked at."""
    version = volume_cache_version(path)
    size = os.path.getsize(path)
    if version is None or volume_cache_version(path) != version:
        raise OSError(f"volume is changing: {path}")
    return version, size


def _iter_file_chunks(path, version, size):
    """Yield the file's first ``size`` bytes, holding back the last chunk until the file is known unchanged.

    Raises VolumeChangedError, without yielding the last chunk, when the file's
    version is no longer ``version`` or the file is shorter than ``size``.
    """
    with open(path, "rb") as source:
        pending = source.read(min(VOLUME_DOWNLOAD_CHUNK_BYTES, size))
        remaining = size - len(pending)
        while remaining > 0:
            block = source.read(min(VOLUME_DOWNLOAD_CHUNK_BYTES, remaining))
            if not block:
                break
            remaining -= len(block)
            yield pending
            pending = block
        if remaining > 0 or volume_cache_version(path) != version:
            print_error(f"volume changed while it was read: {path}")
            raise VolumeChangedError(path)
        if pending:
            yield pending


# ------------------------------------------------------------------
# Names
# ------------------------------------------------------------------

def _common_folder(paths):
    """Return the folder all paths share."""
    return os.path.commonpath([os.path.dirname(path) for path in paths])


def _safe_name_part(text):
    """Return text reduced to letters, digits, '.', '_' and '-', without leading or trailing separators."""
    return _UNSAFE_NAME_CHARACTERS.sub("_", text or "").strip("._-")


def zip_member_names(paths):
    """Return each path relative to the folder all paths share, with forward slashes."""
    if not paths:
        return []
    root = _common_folder(paths)
    return [os.path.relpath(path, root).replace(os.sep, "/") for path in paths]


def zip_archive_name(paths, label=""):
    """Return '<common folder>[_<label>]_volumes.zip', or 'volumes.zip' when no part is left."""
    folder = os.path.basename(_common_folder(paths)) if paths else ""
    parts = [part for part in (_safe_name_part(folder), _safe_name_part(label)) if part]
    return "_".join(parts + ["volumes"]) + ".zip"


# ------------------------------------------------------------------
# Archive
# ------------------------------------------------------------------

def iter_volume_zip(paths):
    """Yield a stored ZIP of the files at ``paths`` in pieces, members named by zip_member_names.

    A file that changes while it is read stops the archive before its central
    directory, so a cut-short archive cannot be opened.
    """
    sink = _ZipChunkSink()
    with zipfile.ZipFile(sink, mode="w", compression=zipfile.ZIP_STORED, allowZip64=True) as archive:
        for path, name in zip(paths, zip_member_names(paths)):
            version, size = _file_snapshot(path)
            info = zipfile.ZipInfo.from_file(path, name, strict_timestamps=False)
            info.compress_type = zipfile.ZIP_STORED
            with archive.open(info, mode="w", force_zip64=True) as member, \
                    closing(_iter_file_chunks(path, version, size)) as blocks:
                for block in blocks:
                    member.write(block)
                    data = sink.pop()
                    if data:
                        yield data
    data = sink.pop()
    if data:
        yield data


# ------------------------------------------------------------------
# Responses
# ------------------------------------------------------------------

def _mark_as_download(response, filename):
    """Set the attachment, sniffing and caching headers shared by both downloads."""
    response["Content-Disposition"] = content_disposition_header(True, filename)
    response["X-Content-Type-Options"] = "nosniff"
    patch_cache_control(response, private=True, no_store=True)
    return response


def volume_download_response(path):
    """Stream the original file at ``path`` as an attachment named after it."""
    version, size = _file_snapshot(path)
    response = StreamingHttpResponse(
        _iter_file_chunks(path, version, size),
        content_type="application/octet-stream",
    )
    # A body cut short by a changed file then fails in the browser instead of being saved.
    response["Content-Length"] = str(size)
    return _mark_as_download(response, os.path.basename(path))


def volume_zip_response(paths, label=""):
    """Stream the original files at ``paths`` as one stored ZIP attachment."""
    response = StreamingHttpResponse(iter_volume_zip(paths), content_type="application/zip")
    return _mark_as_download(response, zip_archive_name(paths, label))
