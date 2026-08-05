"""SMB connection, paths, listing, transfers, and remote index."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdrive.config import should_exclude
from rdrive.util import PARTIAL_SUFFIX, SMB_AVAILABLE, format_size

if SMB_AVAILABLE:
    from smbclient import mkdir, open_file, register_session, remove, rename, stat
    from smbclient import scandir as smb_scandir
else:
    mkdir = open_file = register_session = remove = rename = stat = smb_scandir = None


def connect_smb(
    server: str,
    username: str,
    password: str,
    logger: Optional[logging.Logger] = None,
) -> bool:
    """Establish an SMB session with the server."""
    if not SMB_AVAILABLE:
        if logger:
            logger.error("smbclient library not available")
        return False

    try:
        register_session(server, username=username, password=password)
        if logger:
            logger.info(f"Successfully connected to {server}")
        return True
    except Exception as e:
        if logger:
            logger.error(f"Failed to connect to {server}: {e}")
        return False


def build_smb_path(server: str, share: str, path: str = "") -> str:
    """Build a UNC-style SMB path."""
    path = path.replace("/", "\\").strip("\\")
    if path:
        return f"\\\\{server}\\{share}\\{path}"
    return f"\\\\{server}\\{share}"


def normalize_smb_relative_path(path: str) -> str:
    """Normalize a relative SMB path (slashes, strip '.', empty segments)."""
    normalized = path.replace("/", "\\").strip("\\")
    if not normalized or normalized == ".":
        return ""
    parts = [part for part in normalized.split("\\") if part and part != "."]
    return "\\".join(parts)


def join_smb_relative_path(base: str, *parts: str) -> str:
    """Join SMB-relative path components."""
    components: List[str] = []
    base_normalized = normalize_smb_relative_path(base)
    if base_normalized:
        components.append(base_normalized)
    for part in parts:
        normalized = normalize_smb_relative_path(str(part))
        if normalized:
            components.append(normalized)
    return "\\".join(components)


def normalize_local_path(path: str) -> Path:
    """Expand and resolve a local filesystem path."""
    return Path(path).expanduser().resolve()


def get_smb_file_info(smb_path: str) -> Optional[Dict[str, Any]]:
    """Return size/mtime/is_dir for an SMB path, or None on error."""
    if not SMB_AVAILABLE:
        return None
    try:
        st = stat(smb_path)
        return {
            "size": st.st_size,
            "mtime": st.st_mtime,
            "is_dir": st.st_file_attributes & 0x10 != 0,
        }
    except Exception:
        return None


def list_smb_directory(
    smb_path: str,
    recursive: bool = False,
    max_depth: int = -1,
    exclude_patterns: Optional[List[str]] = None,
    current_depth: int = 0,
) -> List[Dict[str, Any]]:
    """List contents of an SMB directory."""
    if exclude_patterns is None:
        exclude_patterns = []

    results: List[Dict[str, Any]] = []

    try:
        for entry in smb_scandir(smb_path):
            if should_exclude(entry.name, exclude_patterns):
                continue

            try:
                st = entry.stat()
                is_dir = entry.is_dir()
                item = {
                    "name": entry.name,
                    "path": entry.path,
                    "size": st.st_size if not is_dir else 0,
                    "is_dir": is_dir,
                    "mtime": st.st_mtime,
                }
                results.append(item)

                if is_dir and recursive:
                    if max_depth == -1 or current_depth < max_depth:
                        results.extend(
                            list_smb_directory(
                                entry.path,
                                recursive=True,
                                max_depth=max_depth,
                                exclude_patterns=exclude_patterns,
                                current_depth=current_depth + 1,
                            )
                        )
            except Exception as e:
                results.append(
                    {
                        "name": entry.name,
                        "path": entry.path,
                        "size": 0,
                        "is_dir": False,
                        "mtime": 0,
                        "error": str(e),
                    }
                )
    except Exception as e:
        raise RuntimeError(f"Failed to list directory {smb_path}: {e}") from e

    return results


def relative_path_from_remote_item(
    item_path: str, remote_root: str
) -> Optional[str]:
    """Extract a normalized relative path from a full SMB item path."""
    normalized_item = item_path.replace("/", "\\")
    normalized_root = normalize_smb_relative_path(remote_root)

    marker = f"\\{normalized_root}\\".lower() if normalized_root else None
    lower_item = normalized_item.lower()

    if marker and marker in lower_item:
        start = lower_item.index(marker) + len(marker)
        relative = normalized_item[start:]
    elif normalized_root:
        if lower_item.endswith(f"\\{normalized_root.lower()}"):
            return None
        relative = normalized_item.split("\\")[-1]
    else:
        parts = [part for part in normalized_item.split("\\") if part]
        if len(parts) < 3:
            return None
        relative = "\\".join(parts[3:])

    return normalize_smb_relative_path(relative)


def build_remote_index(
    remote_base: str,
    remote_root: str,
    exclude_patterns: Optional[List[str]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Build an in-memory index of remote files for fast sync comparisons."""
    if exclude_patterns is None:
        exclude_patterns = []

    remote_root = normalize_smb_relative_path(remote_root)
    index: Dict[str, Dict[str, Any]] = {}

    items = list_smb_directory(
        remote_base, recursive=True, exclude_patterns=exclude_patterns
    )

    for item in items:
        if item.get("is_dir", False):
            continue

        relative = relative_path_from_remote_item(item["path"], remote_root)
        if relative is None:
            continue

        index[relative] = {
            "size": item["size"],
            "mtime": item["mtime"],
            "is_dir": False,
            "path": item["path"],
        }

    return index


def _log_transfer_progress(
    logger,
    label: str,
    bytes_done: int,
    total_bytes: int,
    progress_interval_bytes: int,
    last_logged: int,
) -> int:
    """Log transfer progress at coarse intervals for large files."""
    if total_bytes <= 0:
        return last_logged

    if bytes_done >= total_bytes:
        logger.info(
            f"  {label}: {format_size(bytes_done)} / {format_size(total_bytes)} (100%)"
        )
        return total_bytes

    if bytes_done - last_logged >= progress_interval_bytes:
        percent = (bytes_done / total_bytes) * 100
        logger.info(
            f"  {label}: {format_size(bytes_done)} / {format_size(total_bytes)} "
            f"({percent:.1f}%)"
        )
        return bytes_done

    return last_logged


def copy_local_to_remote(
    local_path: Path,
    smb_path: str,
    logger,
    chunk_size: int = 1024 * 1024,
    progress_interval_bytes: int = 100 * 1024 * 1024,
    atomic: bool = True,
) -> Tuple[bool, int]:
    """Copy a local file to SMB, optionally via an atomic rename."""
    partial_path = f"{smb_path}{PARTIAL_SUFFIX}"

    try:
        file_size = local_path.stat().st_size
        bytes_transferred = 0
        last_logged = 0
        destination = partial_path if atomic else smb_path

        with open(local_path, "rb") as local_file:
            with open_file(destination, mode="wb") as remote_file:
                while True:
                    chunk = local_file.read(chunk_size)
                    if not chunk:
                        break
                    remote_file.write(chunk)
                    bytes_transferred += len(chunk)
                    last_logged = _log_transfer_progress(
                        logger,
                        local_path.name,
                        bytes_transferred,
                        file_size,
                        progress_interval_bytes,
                        last_logged,
                    )

        if atomic:
            rename(partial_path, smb_path)

        logger.debug(f"  Copied {format_size(bytes_transferred)}: {local_path.name}")
        return True, bytes_transferred

    except Exception as e:
        logger.error(f"  Failed to copy {local_path}: {e}")
        if atomic:
            try:
                remove(partial_path)
            except Exception:
                pass
        return False, 0


def copy_remote_to_local(
    smb_path: str,
    local_path: Path,
    logger,
    chunk_size: int = 1024 * 1024,
    progress_interval_bytes: int = 100 * 1024 * 1024,
    atomic: bool = True,
) -> Tuple[bool, int]:
    """Copy a file from SMB to the local filesystem."""
    partial_path = local_path.with_name(local_path.name + PARTIAL_SUFFIX)

    try:
        local_path.parent.mkdir(parents=True, exist_ok=True)
        bytes_transferred = 0
        last_logged = 0
        destination = partial_path if atomic else local_path

        remote_size = get_smb_file_info(smb_path)
        total_bytes = remote_size["size"] if remote_size else 0

        with open_file(smb_path, mode="rb") as remote_file:
            with open(destination, "wb") as local_file:
                while True:
                    chunk = remote_file.read(chunk_size)
                    if not chunk:
                        break
                    local_file.write(chunk)
                    bytes_transferred += len(chunk)
                    last_logged = _log_transfer_progress(
                        logger,
                        local_path.name,
                        bytes_transferred,
                        total_bytes,
                        progress_interval_bytes,
                        last_logged,
                    )

        if atomic:
            partial_path.replace(local_path)

        logger.debug(
            f"  Downloaded {format_size(bytes_transferred)}: {local_path.name}"
        )
        return True, bytes_transferred

    except Exception as e:
        logger.error(f"  Failed to download to {local_path}: {e}")
        if atomic and partial_path.exists():
            try:
                partial_path.unlink()
            except Exception:
                pass
        return False, 0


def ensure_smb_directory(smb_path: str, logger) -> Tuple[bool, bool]:
    """
    Ensure an SMB directory exists.

    Returns (success, created).
    """
    try:
        info = get_smb_file_info(smb_path)
        if info and info["is_dir"]:
            return True, False

        mkdir(smb_path)
        logger.debug(f"  Created remote directory: {smb_path}")
        return True, True

    except Exception as e:
        try:
            parent = "\\".join(smb_path.rstrip("\\").split("\\")[:-1])
            if parent and parent != smb_path:
                parent_ok, _ = ensure_smb_directory(parent, logger)
                if parent_ok:
                    mkdir(smb_path)
                    logger.debug(f"  Created remote directory: {smb_path}")
                    return True, True
        except Exception:
            pass

        logger.error(f"  Failed to create directory {smb_path}: {e}")
        return False, False
