"""Credentials, exclude patterns, and sync job config loading."""

from __future__ import annotations

import csv
import fnmatch
import getpass
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdrive.util import (
    DEFAULT_DOMAIN,
    DEFAULT_EXCLUDE_PATTERNS,
    DEFAULT_LOG_DIR,
    DEFAULT_MTIME_TOLERANCE_SECONDS,
    DEFAULT_SERVER,
)


def get_credentials(
    username: Optional[str] = None,
    password: Optional[str] = None,
    interactive: bool = True,
    domain: str = DEFAULT_DOMAIN,
) -> Tuple[str, str]:
    """
    Get credentials from arguments, environment, or interactive prompt.

    Priority: args > RDRIVE_USER/RDRIVE_PASS > interactive prompt.
    """
    if not username:
        username = os.environ.get("RDRIVE_USER")

    if not username and interactive:
        username = input("Username: ").strip()

    if not username:
        raise ValueError(
            "Username not provided. Use --user, set RDRIVE_USER, "
            "or use --interactive mode."
        )

    if "@" not in username:
        username = f"{username}@{domain}"

    if not password:
        password = os.environ.get("RDRIVE_PASS")

    if not password and interactive:
        password = getpass.getpass("Password: ")

    if not password:
        raise ValueError(
            "Password not provided. Set RDRIVE_PASS or use --interactive mode."
        )

    return username, password


def should_exclude(filename: str, exclude_patterns: List[str]) -> bool:
    """Return True if filename matches any exclude glob pattern."""
    for pattern in exclude_patterns:
        if fnmatch.fnmatch(filename, pattern):
            return True
    return False


def get_exclude_patterns(config_patterns: Optional[List[str]] = None) -> List[str]:
    """Resolve exclude patterns from config, env, or defaults."""
    if config_patterns:
        return config_patterns

    env_patterns = os.environ.get("RDRIVE_EXCLUDE_PATTERNS", "")
    if env_patterns:
        return [p.strip() for p in env_patterns.split(",") if p.strip()]

    return list(DEFAULT_EXCLUDE_PATTERNS)


def get_sync_settings(settings: Dict[str, Any], job: Dict[str, Any]) -> Dict[str, Any]:
    """Resolve sync-related settings from global config and job overrides."""
    return {
        "mtime_tolerance": float(
            job.get(
                "mtime_tolerance_seconds",
                settings.get(
                    "mtime_tolerance_seconds", DEFAULT_MTIME_TOLERANCE_SECONDS
                ),
            )
        ),
        "compare_checksum": bool(
            job.get("compare_checksum", settings.get("compare_checksum", False))
        ),
        "checksum_algorithm": job.get(
            "checksum_algorithm", settings.get("checksum_algorithm", "md5")
        ),
        "progress_interval_bytes": int(
            job.get(
                "progress_interval_bytes",
                settings.get("progress_interval_bytes", 100 * 1024 * 1024),
            )
        ),
        "chunk_size": int(
            job.get("chunk_size", settings.get("chunk_size", 1024 * 1024))
        ),
    }


def load_json_config(config_path: str) -> Dict[str, Any]:
    """Load configuration from a JSON file."""
    with open(config_path, "r", encoding="utf-8") as f:
        return json.load(f)


def load_csv_config(config_path: str) -> Dict[str, Any]:
    """Load configuration from a CSV file into the JSON-equivalent shape."""
    jobs = []

    with open(config_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            jobs.append(
                {
                    "name": row.get("name", "Unnamed Job"),
                    "enabled": row.get("enabled", "true").lower() == "true",
                    "direction": row.get("direction", "local_to_remote"),
                    "source": row.get("source", ""),
                    "destination": row.get("destination", ""),
                    "delete_extra": row.get("delete_extra", "false").lower()
                    == "true",
                }
            )

    return {
        "settings": {
            "server": os.environ.get("RDRIVE_SERVER", DEFAULT_SERVER),
            "base_share": os.environ.get("RDRIVE_BASE_SHARE", "research2"),
            "log_dir": os.environ.get("RDRIVE_LOG_DIR", DEFAULT_LOG_DIR),
            "exclude_patterns": get_exclude_patterns(),
        },
        "jobs": jobs,
    }


def load_config(config_path: str) -> Dict[str, Any]:
    """Load configuration from JSON or CSV based on file extension."""
    path = Path(config_path)

    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {config_path}")

    if path.suffix.lower() == ".csv":
        return load_csv_config(config_path)
    return load_json_config(config_path)


def build_ad_hoc_config(
    source: str,
    dest: str,
    direction: str = "local_to_remote",
    delete_extra: bool = False,
    log_dir: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a one-off sync configuration from CLI source/destination."""
    settings = {
        "server": os.environ.get("RDRIVE_SERVER", DEFAULT_SERVER),
        "base_share": os.environ.get("RDRIVE_BASE_SHARE", "research2"),
        "log_dir": log_dir or os.environ.get("RDRIVE_LOG_DIR", DEFAULT_LOG_DIR),
        "exclude_patterns": get_exclude_patterns(),
    }

    job = {
        "name": "Ad-hoc Sync",
        "enabled": True,
        "direction": direction or "local_to_remote",
        "source": source,
        "destination": dest,
        "delete_extra": delete_extra,
    }

    return {"settings": settings, "jobs": [job]}
