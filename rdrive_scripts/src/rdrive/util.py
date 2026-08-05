"""Logging, formatting, and environment checks."""

from __future__ import annotations

import logging
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Optional

DEFAULT_SERVER = "resfile.bidmc.harvard.edu"
DEFAULT_DOMAIN = "ITS.caregroup.org"
DEFAULT_LOG_DIR = "./logs"
DEFAULT_EXCLUDE_PATTERNS = [".DS_Store", "Thumbs.db", "*.tmp", "~*", ".~lock.*"]
DEFAULT_MTIME_TOLERANCE_SECONDS = 2
PARTIAL_SUFFIX = ".rdrive_partial"

try:
    import smbclient  # noqa: F401
    SMB_AVAILABLE = True
except ImportError:
    SMB_AVAILABLE = False


def check_environment() -> bool:
    """Verify smbclient is available; warn if conda env name differs."""
    required_env = os.environ.get("RDRIVE_CONDA_ENV", "hidelab_share")
    current_env = os.environ.get("CONDA_DEFAULT_ENV", "")

    if not SMB_AVAILABLE:
        print("=" * 70)
        print("ERROR: smbclient library not found!")
        print("=" * 70)
        print(f"Please activate the conda environment with smbclient installed:")
        print(f"    conda activate {required_env}")
        print()
        print("Or install this package in your current environment:")
        print("    pip install -e .")
        print("=" * 70)
        return False

    if current_env and current_env != required_env:
        print("=" * 70)
        print(f"WARNING: Expected conda environment '{required_env}'")
        print(f"         Currently running in '{current_env}'")
        print("=" * 70)
        print("If you encounter issues, try:")
        print(f"    conda activate {required_env}")
        print()
        print("Or set RDRIVE_CONDA_ENV to your environment name:")
        print(f"    export RDRIVE_CONDA_ENV={current_env}")
        print("=" * 70)

    return True


def setup_logging(
    log_dir: Optional[str] = None,
    log_prefix: str = "rdrive",
    console_level: int = logging.INFO,
    file_level: int = logging.DEBUG,
) -> logging.Logger:
    """Set up logging with console and timestamped file handlers."""
    if not log_dir:
        log_dir = os.environ.get("RDRIVE_LOG_DIR", DEFAULT_LOG_DIR)

    log_path = Path(log_dir)
    log_path.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_file = log_path / f"{log_prefix}_{timestamp}.log"

    logger = logging.getLogger("rdrive")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(console_level)
    console_handler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(console_handler)

    file_handler = logging.FileHandler(log_file, encoding="utf-8")
    file_handler.setLevel(file_level)
    file_handler.setFormatter(
        logging.Formatter(
            "%(asctime)s | %(levelname)-8s | %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logger.addHandler(file_handler)

    logger.info(f"Log file: {log_file}")
    return logger


def format_size(size_bytes: int) -> str:
    """Format byte size to a human-readable string."""
    value = float(size_bytes)
    for unit in ["B", "KB", "MB", "GB", "TB"]:
        if abs(value) < 1024.0:
            return f"{value:.1f} {unit}"
        value /= 1024.0
    return f"{value:.1f} PB"


def format_duration(seconds: float) -> str:
    """Format duration in seconds to a human-readable string."""
    if seconds < 60:
        return f"{seconds:.1f}s"
    if seconds < 3600:
        minutes = int(seconds // 60)
        secs = seconds % 60
        return f"{minutes}m {secs:.0f}s"
    hours = int(seconds // 3600)
    minutes = int((seconds % 3600) // 60)
    return f"{hours}h {minutes}m"
