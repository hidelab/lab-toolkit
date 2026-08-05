"""File comparison helpers for incremental sync."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from rdrive.util import DEFAULT_MTIME_TOLERANCE_SECONDS, SMB_AVAILABLE

if SMB_AVAILABLE:
    from smbclient import open_file


def get_local_file_info(local_path: Path) -> Optional[Dict[str, Any]]:
    """Return size/mtime/is_dir for a local path, or None on error."""
    try:
        st = local_path.stat()
        return {
            "size": st.st_size,
            "mtime": st.st_mtime,
            "is_dir": local_path.is_dir(),
        }
    except Exception:
        return None


def compute_local_checksum(
    local_path: Path,
    algorithm: str = "md5",
    chunk_size: int = 1024 * 1024,
) -> str:
    """Compute a checksum for a local file."""
    digest = hashlib.new(algorithm)
    with open(local_path, "rb") as local_file:
        while True:
            chunk = local_file.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def compute_smb_checksum(
    smb_path: str,
    algorithm: str = "md5",
    chunk_size: int = 1024 * 1024,
) -> str:
    """Compute a checksum for a remote SMB file."""
    if not SMB_AVAILABLE:
        raise RuntimeError("smbclient library not available")

    digest = hashlib.new(algorithm)
    with open_file(smb_path, mode="rb") as remote_file:
        while True:
            chunk = remote_file.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def needs_sync(
    source_info: Dict[str, Any],
    dest_info: Optional[Dict[str, Any]],
    check_size: bool = True,
    check_mtime: bool = True,
    mtime_tolerance: float = DEFAULT_MTIME_TOLERANCE_SECONDS,
    compare_checksum: bool = False,
    source_checksum: Optional[str] = None,
    dest_checksum: Optional[str] = None,
) -> Tuple[bool, str]:
    """
    Determine whether a file needs to be synced.

    Returns (needs_sync, reason).
    """
    if dest_info is None:
        return True, "destination does not exist"

    if check_size and source_info["size"] != dest_info["size"]:
        return True, f"size differs ({source_info['size']} vs {dest_info['size']})"

    if compare_checksum:
        if source_checksum is None or dest_checksum is None:
            return True, "checksum comparison requested"
        if source_checksum != dest_checksum:
            return True, "checksum differs"
        return False, "checksum match"

    if check_mtime and source_info["mtime"] > (dest_info["mtime"] + mtime_tolerance):
        return True, "source is newer"

    return False, "up to date"
