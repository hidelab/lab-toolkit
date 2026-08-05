"""List files on Research Drive."""

from __future__ import annotations

import logging
import os
from datetime import datetime
from typing import List, Optional

from rdrive.config import get_credentials, get_exclude_patterns
from rdrive.smb import build_smb_path, connect_smb, list_smb_directory
from rdrive.util import (
    DEFAULT_SERVER,
    check_environment,
    format_duration,
    format_size,
    setup_logging,
)


def print_file_listing(items: List[dict], logger, show_size: bool = True) -> None:
    """Print a formatted non-recursive file listing."""
    dirs = [i for i in items if i.get("is_dir", False)]
    files = [i for i in items if not i.get("is_dir", False)]

    dirs.sort(key=lambda x: x["name"].lower())
    files.sort(key=lambda x: x["name"].lower())

    for item in dirs:
        if "error" in item:
            logger.info(f"  [DIR]  {item['name']} (error: {item['error']})")
        else:
            logger.info(f"  [DIR]  {item['name']}/")

    for item in files:
        if "error" in item:
            logger.info(f"  [FILE] {item['name']} (error: {item['error']})")
        elif show_size:
            logger.info(f"  [FILE] {item['name']} ({format_size(item['size'])})")
        else:
            logger.info(f"  [FILE] {item['name']}")


def write_listing_to_file(items: List[dict], output_path: str, share_path: str) -> None:
    """Write a tab-separated listing to a text file."""
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("# RDrive File Listing\n")
        f.write(f"# Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"# Share: {share_path}\n")
        f.write(f"# Total items: {len(items)}\n")
        f.write("#" + "=" * 70 + "\n\n")

        for item in sorted(items, key=lambda x: x["path"].lower()):
            item_type = "DIR " if item.get("is_dir", False) else "FILE"
            size_str = (
                format_size(item["size"]) if not item.get("is_dir", False) else ""
            )
            f.write(f"{item_type}\t{item['path']}\t{size_str}\n")


def run_list(
    share: str,
    server: Optional[str] = None,
    user: Optional[str] = None,
    interactive: bool = False,
    recursive: bool = False,
    depth: int = -1,
    exclude: Optional[List[str]] = None,
    output: Optional[str] = None,
    log_dir: Optional[str] = None,
    quiet: bool = False,
    verbose: bool = False,
) -> int:
    """Run the list (connect) command. Returns process exit code."""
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
        log_prefix="rdrive_list",
        console_level=console_level,
    )

    server = server or os.environ.get("RDRIVE_SERVER", DEFAULT_SERVER)

    logger.info("=" * 70)
    logger.info("RDrive Connection and File Listing")
    logger.info("=" * 70)
    logger.info(f"Server: {server}")
    logger.info(f"Share: {share}")
    logger.info(f"Recursive: {recursive}")
    if recursive and depth >= 0:
        logger.info(f"Max depth: {depth}")
    logger.info("-" * 70)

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

    logger.info(f"Connecting to {server}...")
    start_time = datetime.now()

    if not connect_smb(server, username, password, logger):
        logger.error("Failed to connect to server")
        return 1

    share_parts = share.replace("/", "\\").strip("\\").split("\\", 1)
    share_name = share_parts[0]
    sub_path = share_parts[1] if len(share_parts) > 1 else ""

    smb_path = build_smb_path(server, share_name, sub_path)
    logger.info(f"Listing: {smb_path}")
    logger.info("-" * 70)

    exclude_patterns = get_exclude_patterns(exclude)
    if exclude_patterns:
        logger.debug(f"Exclude patterns: {exclude_patterns}")

    try:
        items = list_smb_directory(
            smb_path,
            recursive=recursive,
            max_depth=depth,
            exclude_patterns=exclude_patterns,
        )
    except Exception as e:
        logger.error(f"Failed to list directory: {e}")
        return 1

    total_files = sum(1 for i in items if not i.get("is_dir", False))
    total_dirs = sum(1 for i in items if i.get("is_dir", False))
    total_size = sum(i.get("size", 0) for i in items if not i.get("is_dir", False))
    errors = sum(1 for i in items if "error" in i)

    if not recursive:
        print_file_listing(items, logger)
    else:
        for item in sorted(items, key=lambda x: x["path"].lower()):
            item_type = "[DIR] " if item.get("is_dir", False) else "[FILE]"
            if "error" in item:
                logger.info(
                    f"  {item_type} {item['path']} (error: {item['error']})"
                )
            elif item.get("is_dir", False):
                logger.info(f"  {item_type} {item['path']}/")
            else:
                logger.info(
                    f"  {item_type} {item['path']} ({format_size(item['size'])})"
                )

    duration = (datetime.now() - start_time).total_seconds()

    logger.info("-" * 70)
    logger.info("Summary:")
    logger.info(f"  Directories: {total_dirs}")
    logger.info(f"  Files: {total_files}")
    logger.info(f"  Total size: {format_size(total_size)}")
    if errors > 0:
        logger.warning(f"  Errors: {errors}")
    logger.info(f"  Duration: {format_duration(duration)}")
    logger.info("=" * 70)

    if output:
        try:
            write_listing_to_file(items, output, smb_path)
            logger.info(f"File listing written to: {output}")
        except Exception as e:
            logger.error(f"Failed to write output file: {e}")

    logger.info("Connection test completed successfully!")
    return 0
