"""Unit tests for needs_sync comparison logic (no network)."""

from rdrive.compare import needs_sync
from rdrive.util import DEFAULT_MTIME_TOLERANCE_SECONDS


def test_missing_destination():
    source = {"size": 100, "mtime": 1000.0}
    assert needs_sync(source, None) == (True, "destination does not exist")


def test_size_differs():
    source = {"size": 100, "mtime": 1000.0}
    dest = {"size": 99, "mtime": 1000.0}
    needed, reason = needs_sync(source, dest)
    assert needed is True
    assert "size differs" in reason


def test_up_to_date_same_size_and_mtime():
    source = {"size": 100, "mtime": 1000.0}
    dest = {"size": 100, "mtime": 1000.0}
    assert needs_sync(source, dest) == (False, "up to date")


def test_source_newer():
    source = {"size": 100, "mtime": 2000.0}
    dest = {"size": 100, "mtime": 1000.0}
    assert needs_sync(source, dest) == (True, "source is newer")


def test_mtime_within_tolerance():
    source = {"size": 100, "mtime": 1000.0 + DEFAULT_MTIME_TOLERANCE_SECONDS}
    dest = {"size": 100, "mtime": 1000.0}
    # source mtime == dest + tolerance → not strictly greater → up to date
    assert needs_sync(source, dest) == (False, "up to date")

    source2 = {"size": 100, "mtime": 1000.0 + DEFAULT_MTIME_TOLERANCE_SECONDS + 0.1}
    needed, reason = needs_sync(source2, dest)
    assert needed is True
    assert reason == "source is newer"


def test_checksum_match():
    source = {"size": 100, "mtime": 2000.0}
    dest = {"size": 100, "mtime": 1000.0}
    needed, reason = needs_sync(
        source,
        dest,
        compare_checksum=True,
        source_checksum="abc",
        dest_checksum="abc",
    )
    assert needed is False
    assert reason == "checksum match"


def test_checksum_differs():
    source = {"size": 100, "mtime": 1000.0}
    dest = {"size": 100, "mtime": 1000.0}
    needed, reason = needs_sync(
        source,
        dest,
        compare_checksum=True,
        source_checksum="abc",
        dest_checksum="xyz",
    )
    assert needed is True
    assert reason == "checksum differs"


def test_checksum_requested_without_values():
    source = {"size": 100, "mtime": 1000.0}
    dest = {"size": 100, "mtime": 1000.0}
    needed, reason = needs_sync(source, dest, compare_checksum=True)
    assert needed is True
    assert reason == "checksum comparison requested"
