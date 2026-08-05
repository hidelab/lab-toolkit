"""Synchronize files between local disk and Research Drive."""

from __future__ import annotations

import logging
import os
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from rdrive.compare import (
    compute_local_checksum,
    compute_smb_checksum,
    get_local_file_info,
    needs_sync,
)
from rdrive.config import (
    build_ad_hoc_config,
    get_credentials,
    get_exclude_patterns,
    get_sync_settings,
    load_config,
    should_exclude,
)
from rdrive.smb import (
    build_remote_index,
    build_smb_path,
    connect_smb,
    copy_local_to_remote,
    copy_remote_to_local,
    ensure_smb_directory,
    get_smb_file_info,
    join_smb_relative_path,
    list_smb_directory,
    normalize_local_path,
    normalize_smb_relative_path,
    relative_path_from_remote_item,
)
from rdrive.util import (
    DEFAULT_SERVER,
    PARTIAL_SUFFIX,
    SMB_AVAILABLE,
    check_environment,
    format_duration,
    format_size,
    setup_logging,
)

if SMB_AVAILABLE:
    from smbclient import remove


class SyncStats:
    """Track synchronization statistics."""

    def __init__(self) -> None:
        self.files_transferred = 0
        self.files_skipped = 0
        self.files_failed = 0
        self.files_would_transfer = 0
        self.files_deleted = 0
        self.files_would_delete = 0
        self.dirs_created = 0
        self.bytes_transferred = 0
        self.start_time: Optional[datetime] = None
        self.end_time: Optional[datetime] = None

    def start(self) -> None:
        self.start_time = datetime.now()

    def stop(self) -> None:
        self.end_time = datetime.now()

    @property
    def duration(self) -> float:
        if self.start_time and self.end_time:
            return (self.end_time - self.start_time).total_seconds()
        return 0.0

    def summary(self) -> str:
        parts = [
            f"Transferred: {self.files_transferred}",
            f"Skipped: {self.files_skipped}",
            f"Failed: {self.files_failed}",
        ]
        if self.files_would_transfer:
            parts.append(f"Would transfer: {self.files_would_transfer}")
        if self.files_deleted:
            parts.append(f"Deleted: {self.files_deleted}")
        if self.files_would_delete:
            parts.append(f"Would delete: {self.files_would_delete}")
        parts.extend(
            [
                f"Dirs created: {self.dirs_created}",
                f"Data: {format_size(self.bytes_transferred)}",
                f"Duration: {format_duration(self.duration)}",
            ]
        )
        return ", ".join(parts)


def _evaluate_sync_need(
    source_info: Dict[str, Any],
    dest_info: Optional[Dict[str, Any]],
    sync_settings: Dict[str, Any],
    source_local_path: Optional[Path] = None,
    source_smb_path: Optional[str] = None,
    dest_local_path: Optional[Path] = None,
    dest_smb_path: Optional[str] = None,
) -> Tuple[bool, str]:
    """Apply sync settings, including optional checksum verification."""
    compare_checksum = sync_settings["compare_checksum"]
    algorithm = sync_settings["checksum_algorithm"]

    if (
        compare_checksum
        and dest_info is not None
        and source_info["size"] == dest_info["size"]
    ):
        if source_local_path is not None and dest_smb_path is not None:
            source_checksum = compute_local_checksum(
                source_local_path, algorithm=algorithm
            )
            dest_checksum = compute_smb_checksum(dest_smb_path, algorithm=algorithm)
        elif source_smb_path is not None and dest_local_path is not None:
            source_checksum = compute_smb_checksum(
                source_smb_path, algorithm=algorithm
            )
            dest_checksum = compute_local_checksum(
                dest_local_path, algorithm=algorithm
            )
        else:
            return True, "checksum comparison requested"

        return needs_sync(
            source_info,
            dest_info,
            compare_checksum=True,
            source_checksum=source_checksum,
            dest_checksum=dest_checksum,
        )

    return needs_sync(
        source_info,
        dest_info,
        mtime_tolerance=sync_settings["mtime_tolerance"],
    )


def delete_extra_remote_files(
    remote_index: Dict[str, Dict[str, Any]],
    kept_relative_paths: Set[str],
    dry_run: bool,
    logger,
    stats: SyncStats,
) -> None:
    """Delete remote files that are not present in the source set."""
    extras = sorted(
        path
        for path in remote_index
        if path not in kept_relative_paths and not path.endswith(PARTIAL_SUFFIX)
    )

    for relative in extras:
        remote_file = remote_index[relative]["path"]
        if dry_run:
            logger.info(f"  [DRY RUN] Would delete remote file: {relative}")
            stats.files_would_delete += 1
            continue

        try:
            remove(remote_file)
            logger.info(f"  Deleted remote file: {relative}")
            stats.files_deleted += 1
        except Exception as e:
            logger.error(f"  Failed to delete remote file {relative}: {e}")
            stats.files_failed += 1


def delete_extra_local_files(
    local_dest: Path,
    kept_relative_paths: Set[str],
    dry_run: bool,
    logger,
    stats: SyncStats,
) -> None:
    """Delete local files that are not present in the remote source set."""
    if not local_dest.exists():
        return

    extras: List[Path] = []
    for root, _, files in os.walk(local_dest):
        root_path = Path(root)
        for file_name in files:
            if file_name.endswith(PARTIAL_SUFFIX):
                continue
            local_file = root_path / file_name
            relative = normalize_smb_relative_path(
                str(local_file.relative_to(local_dest))
            )
            if relative not in kept_relative_paths:
                extras.append(local_file)

    for local_file in sorted(extras, key=lambda p: len(p.parts), reverse=True):
        relative = normalize_smb_relative_path(
            str(local_file.relative_to(local_dest))
        )
        if dry_run:
            logger.info(f"  [DRY RUN] Would delete local file: {relative}")
            stats.files_would_delete += 1
            continue

        try:
            local_file.unlink()
            logger.info(f"  Deleted local file: {relative}")
            stats.files_deleted += 1
        except Exception as e:
            logger.error(f"  Failed to delete local file {relative}: {e}")
            stats.files_failed += 1


def sync_local_to_remote(
    local_source: Path,
    remote_dest: str,
    server: str,
    share: str,
    exclude_patterns: List[str],
    delete_extra: bool,
    dry_run: bool,
    logger,
    sync_settings: Dict[str, Any],
) -> SyncStats:
    """Sync files from a local directory to a remote SMB share."""
    stats = SyncStats()
    stats.start()

    remote_dest = normalize_smb_relative_path(remote_dest)
    remote_base = build_smb_path(server, share, remote_dest)

    logger.info(f"  Source: {local_source}")
    logger.info(f"  Destination: {remote_base}")
    logger.info("  Direction: LOCAL → REMOTE")
    if dry_run:
        logger.info("  Mode: DRY RUN (no changes will be made)")
    if sync_settings["compare_checksum"]:
        logger.info(
            f"  Checksum comparison: enabled ({sync_settings['checksum_algorithm']})"
        )

    if not local_source.exists():
        logger.error(f"  Source directory does not exist: {local_source}")
        stats.stop()
        return stats

    logger.info("  Building remote file index...")
    try:
        remote_index = build_remote_index(remote_base, remote_dest, exclude_patterns)
    except Exception as e:
        logger.warning(
            f"  Remote index unavailable ({e}); continuing with per-file checks"
        )
        remote_index = {}

    logger.info(f"  Remote index contains {len(remote_index)} file(s)")

    if not dry_run:
        created, was_created = ensure_smb_directory(remote_base, logger)
        if not created:
            logger.error("  Failed to create remote directory")
            stats.stop()
            return stats
        if was_created:
            stats.dirs_created += 1

    kept_relative_paths: Set[str] = set()

    for root, dirs, files in os.walk(local_source):
        root_path = Path(root)
        relative_dir = normalize_smb_relative_path(
            str(root_path.relative_to(local_source))
        )

        dirs[:] = [d for d in dirs if not should_exclude(d, exclude_patterns)]

        for dir_name in dirs:
            remote_dir_relative = join_smb_relative_path(
                remote_dest, relative_dir, dir_name
            )
            remote_dir = build_smb_path(server, share, remote_dir_relative)
            if dry_run:
                logger.info(
                    f"  [DRY RUN] Would create directory: {remote_dir_relative}"
                )
            else:
                created, was_created = ensure_smb_directory(remote_dir, logger)
                if created and was_created:
                    stats.dirs_created += 1

        for file_name in files:
            if should_exclude(file_name, exclude_patterns):
                logger.debug(f"  Skipping excluded: {file_name}")
                continue

            local_file = root_path / file_name
            relative_file = join_smb_relative_path(relative_dir, file_name)
            remote_file = build_smb_path(
                server,
                share,
                join_smb_relative_path(remote_dest, relative_file),
            )
            kept_relative_paths.add(relative_file)

            local_info = get_local_file_info(local_file)
            if local_info is None:
                logger.warning(f"  Cannot read local file: {local_file}")
                stats.files_failed += 1
                continue

            remote_info = remote_index.get(relative_file)
            if remote_info is None and not remote_index:
                remote_info = get_smb_file_info(remote_file)

            should_xfer, reason = _evaluate_sync_need(
                local_info,
                remote_info,
                sync_settings,
                source_local_path=local_file,
                dest_smb_path=remote_file,
            )

            if not should_xfer:
                logger.debug(f"  Skipping (up to date): {relative_file}")
                stats.files_skipped += 1
                continue

            logger.info(f"  Syncing: {relative_file} ({reason})")

            if dry_run:
                logger.info(f"  [DRY RUN] Would copy: {local_file} → {remote_file}")
                stats.files_would_transfer += 1
            else:
                success, bytes_copied = copy_local_to_remote(
                    local_file,
                    remote_file,
                    logger,
                    chunk_size=sync_settings["chunk_size"],
                    progress_interval_bytes=sync_settings["progress_interval_bytes"],
                )
                if success:
                    stats.files_transferred += 1
                    stats.bytes_transferred += bytes_copied
                else:
                    stats.files_failed += 1

    if delete_extra:
        logger.info("  Checking for extra remote files to delete...")
        delete_extra_remote_files(
            remote_index, kept_relative_paths, dry_run, logger, stats
        )

    stats.stop()
    return stats


def sync_remote_to_local(
    remote_source: str,
    local_dest: Path,
    server: str,
    share: str,
    exclude_patterns: List[str],
    delete_extra: bool,
    dry_run: bool,
    logger,
    sync_settings: Dict[str, Any],
) -> SyncStats:
    """Sync files from a remote SMB share to a local directory."""
    stats = SyncStats()
    stats.start()

    remote_source = normalize_smb_relative_path(remote_source)
    remote_base = build_smb_path(server, share, remote_source)

    logger.info(f"  Source: {remote_base}")
    logger.info(f"  Destination: {local_dest}")
    logger.info("  Direction: REMOTE → LOCAL")
    if dry_run:
        logger.info("  Mode: DRY RUN (no changes will be made)")

    if not dry_run:
        local_dest.mkdir(parents=True, exist_ok=True)

    try:
        remote_items = list_smb_directory(
            remote_base, recursive=True, exclude_patterns=exclude_patterns
        )
    except Exception as e:
        logger.error(f"  Failed to list remote directory: {e}")
        stats.stop()
        return stats

    kept_relative_paths: Set[str] = set()

    for item in remote_items:
        if item.get("is_dir", False):
            continue

        relative = normalize_smb_relative_path(
            relative_path_from_remote_item(item["path"], remote_source)
            or item["name"]
        )
        if not relative:
            continue

        kept_relative_paths.add(relative)
        local_path = local_dest / relative.replace("\\", os.sep)

        remote_info = {
            "size": item["size"],
            "mtime": item["mtime"],
            "is_dir": False,
        }
        local_info = get_local_file_info(local_path)

        should_xfer, reason = _evaluate_sync_need(
            remote_info,
            local_info,
            sync_settings,
            source_smb_path=item["path"],
            dest_local_path=local_path if local_info else None,
        )

        if not should_xfer:
            logger.debug(f"  Skipping (up to date): {relative}")
            stats.files_skipped += 1
            continue

        logger.info(f"  Syncing: {relative} ({reason})")

        if dry_run:
            logger.info(
                f"  [DRY RUN] Would download: {item['path']} → {local_path}"
            )
            stats.files_would_transfer += 1
        else:
            local_path.parent.mkdir(parents=True, exist_ok=True)
            success, bytes_copied = copy_remote_to_local(
                item["path"],
                local_path,
                logger,
                chunk_size=sync_settings["chunk_size"],
                progress_interval_bytes=sync_settings["progress_interval_bytes"],
            )
            if success:
                stats.files_transferred += 1
                stats.bytes_transferred += bytes_copied
            else:
                stats.files_failed += 1

    if delete_extra:
        logger.info("  Checking for extra local files to delete...")
        delete_extra_local_files(
            local_dest, kept_relative_paths, dry_run, logger, stats
        )

    stats.stop()
    return stats


def process_sync_job(
    job: Dict[str, Any],
    settings: Dict[str, Any],
    dry_run: bool,
    logger,
) -> SyncStats:
    """Process a single sync job."""
    job_name = job.get("name", "Unnamed Job")
    enabled = job.get("enabled", True)
    direction = job.get("direction", "local_to_remote")
    source = job.get("source", "")
    destination = job.get("destination", "")
    delete_extra = job.get("delete_extra", False)

    logger.info("-" * 60)
    logger.info(f"Job: {job_name}")

    if not enabled:
        logger.info("  Status: DISABLED (skipping)")
        return SyncStats()

    if not source or not destination:
        logger.error("  Error: Source or destination not specified")
        return SyncStats()

    server = settings.get("server", DEFAULT_SERVER)
    base_share = settings.get("base_share", "research2")
    exclude_patterns = get_exclude_patterns(
        job.get("exclude_patterns") or settings.get("exclude_patterns")
    )
    sync_settings = get_sync_settings(settings, job)

    if direction == "local_to_remote":
        return sync_local_to_remote(
            local_source=normalize_local_path(source),
            remote_dest=destination,
            server=server,
            share=base_share,
            exclude_patterns=exclude_patterns,
            delete_extra=delete_extra,
            dry_run=dry_run,
            logger=logger,
            sync_settings=sync_settings,
        )

    if direction == "remote_to_local":
        return sync_remote_to_local(
            remote_source=source,
            local_dest=normalize_local_path(destination),
            server=server,
            share=base_share,
            exclude_patterns=exclude_patterns,
            delete_extra=delete_extra,
            dry_run=dry_run,
            logger=logger,
            sync_settings=sync_settings,
        )

    logger.error(f"  Unknown direction: {direction}")
    logger.error("  Valid options: 'local_to_remote' or 'remote_to_local'")
    return SyncStats()


def run_sync(
    config: Optional[str] = None,
    source: Optional[str] = None,
    dest: Optional[str] = None,
    direction: Optional[str] = None,
    delete_extra: bool = False,
    user: Optional[str] = None,
    interactive: bool = False,
    dry_run: bool = False,
    job: Optional[str] = None,
    log_dir: Optional[str] = None,
    quiet: bool = False,
    verbose: bool = False,
) -> int:
    """Run the sync command. Returns process exit code."""
    if not check_environment():
        return 1

    if quiet:
        console_level = logging.WARNING
    elif verbose:
        console_level = logging.DEBUG
    else:
        console_level = logging.INFO

    logger = setup_logging(
        log_dir=log_dir or os.environ.get("RDRIVE_LOG_DIR", "./logs"),
        log_prefix="rdrive_sync",
        console_level=console_level,
    )

    logger.info("=" * 70)
    logger.info("RDrive File Synchronization")
    logger.info("=" * 70)

    if config:
        logger.info(f"Config file: {config}")
        try:
            cfg = load_config(config)
        except FileNotFoundError:
            logger.error(f"Config file not found: {config}")
            return 1
        except Exception as e:
            logger.error(f"Failed to load config: {e}")
            return 1
    else:
        logger.info("Mode: ad-hoc sync")
        logger.info(f"Source: {source}")
        logger.info(f"Destination: {dest}")
        cfg = build_ad_hoc_config(
            source=source or "",
            dest=dest or "",
            direction=direction or "local_to_remote",
            delete_extra=delete_extra,
            log_dir=log_dir,
        )

    logger.info(f"Dry run: {dry_run}")
    logger.info("-" * 70)

    settings = cfg.get("settings", {})
    jobs = cfg.get("jobs", [])

    if not jobs:
        logger.error("No sync jobs defined")
        return 1

    logger.info(f"Loaded {len(jobs)} sync job(s)")

    try:
        interactive_mode = interactive or (user is not None)
        if not user and not os.environ.get("RDRIVE_USER"):
            interactive_mode = True

        username, password = get_credentials(
            username=user, interactive=interactive_mode
        )
        logger.debug(f"Using username: {username}")
    except ValueError as e:
        logger.error(f"Credential error: {e}")
        return 1

    server = settings.get("server", DEFAULT_SERVER)
    logger.info(f"Connecting to {server}...")

    if not connect_smb(server, username, password, logger):
        logger.error("Failed to connect to server")
        return 1

    total_stats = SyncStats()
    total_stats.start()
    job_results = []

    for job_cfg in jobs:
        job_name = job_cfg.get("name", "Unnamed Job")
        if job and job_name != job:
            logger.debug(
                f"Skipping job '{job_name}' (not matching --job filter)"
            )
            continue

        job_stats = process_sync_job(job_cfg, settings, dry_run, logger)
        job_results.append((job_name, job_stats))

        total_stats.files_transferred += job_stats.files_transferred
        total_stats.files_skipped += job_stats.files_skipped
        total_stats.files_failed += job_stats.files_failed
        total_stats.files_would_transfer += job_stats.files_would_transfer
        total_stats.files_deleted += job_stats.files_deleted
        total_stats.files_would_delete += job_stats.files_would_delete
        total_stats.dirs_created += job_stats.dirs_created
        total_stats.bytes_transferred += job_stats.bytes_transferred

    total_stats.stop()

    logger.info("=" * 70)
    logger.info("SYNC SUMMARY")
    logger.info("=" * 70)

    for job_name, job_stats in job_results:
        logger.info(f"  {job_name}: {job_stats.summary()}")

    logger.info("-" * 70)
    logger.info(f"TOTAL: {total_stats.summary()}")
    logger.info("=" * 70)

    if total_stats.files_failed > 0:
        logger.warning(f"Completed with {total_stats.files_failed} error(s)")
        return 1

    logger.info("Sync completed successfully!")
    return 0
