"""Unified CLI: ``rdrive list`` and ``rdrive sync``."""

from __future__ import annotations

import argparse
import os
import sys

from rdrive import __version__
from rdrive.connect import run_list
from rdrive.sync import run_sync
from rdrive.util import DEFAULT_SERVER


def _add_shared_args(parser: argparse.ArgumentParser) -> None:
    """Add credentials and output flags shared by subcommands."""
    cred = parser.add_argument_group("Credentials")
    cred.add_argument(
        "--user",
        "-u",
        help="Username (without @domain, or full user@domain)",
    )
    cred.add_argument(
        "--interactive",
        "-i",
        action="store_true",
        help="Prompt for missing credentials",
    )

    output = parser.add_argument_group("Output")
    output.add_argument(
        "--log-dir",
        default=os.environ.get("RDRIVE_LOG_DIR", "./logs"),
        help="Directory for log files (default: ./logs)",
    )
    output.add_argument(
        "--quiet",
        "-q",
        action="store_true",
        help="Suppress console output (still writes to log)",
    )
    output.add_argument(
        "--verbose",
        "-v",
        action="store_true",
        help="Show detailed output including skipped files",
    )


def build_parser() -> argparse.ArgumentParser:
    """Build the top-level argparse parser with list/sync subcommands."""
    parser = argparse.ArgumentParser(
        prog="rdrive",
        description="List and sync files on BIDMC Research Drive (SMB)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  rdrive list --user USER --share "research2/Hidelab" --recursive
  rdrive sync --config config/examples/backup_raw.json --user USER --dry-run
  rdrive sync --source /data/work/HideLab/data_repo/raw \\
      --dest Hidelab/data_repo/raw --user USER
        """,
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- list ---
    list_parser = subparsers.add_parser(
        "list",
        help="Connect and list files on Research Drive",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_shared_args(list_parser)
    list_parser.add_argument(
        "--server",
        "-s",
        default=os.environ.get("RDRIVE_SERVER", DEFAULT_SERVER),
        help=f"SMB server hostname (default: {DEFAULT_SERVER})",
    )
    list_parser.add_argument(
        "--share",
        default="research2",
        help='Share name and path (e.g. "research2/Hidelab")',
    )
    list_parser.add_argument(
        "--recursive",
        "-r",
        action="store_true",
        help="List files recursively",
    )
    list_parser.add_argument(
        "--depth",
        "-d",
        type=int,
        default=-1,
        help="Maximum recursion depth (-1 = unlimited)",
    )
    list_parser.add_argument(
        "--exclude",
        nargs="*",
        help='Patterns to exclude (e.g. "*.tmp" ".DS_Store")',
    )
    list_parser.add_argument(
        "--output",
        "-o",
        help="Write file listing to the specified file",
    )

    # --- sync ---
    sync_parser = subparsers.add_parser(
        "sync",
        help="Synchronize files between local disk and Research Drive",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_shared_args(sync_parser)
    sync_parser.add_argument(
        "--config",
        "-c",
        help="Path to sync configuration file (JSON or CSV)",
    )
    sync_parser.add_argument(
        "--source",
        help="Source path for ad-hoc sync",
    )
    sync_parser.add_argument(
        "--dest",
        help="Destination path for ad-hoc sync",
    )
    sync_parser.add_argument(
        "--direction",
        choices=["local_to_remote", "remote_to_local"],
        help="Sync direction for ad-hoc sync (default: local_to_remote)",
    )
    sync_parser.add_argument(
        "--delete-extra",
        action="store_true",
        help="Delete destination files not present in the source",
    )
    sync_parser.add_argument(
        "--dry-run",
        "-n",
        action="store_true",
        help="Preview changes without making them",
    )
    sync_parser.add_argument(
        "--job",
        help="Run only the specified job (by name)",
    )

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "list":
        return run_list(
            share=args.share,
            server=args.server,
            user=args.user,
            interactive=args.interactive,
            recursive=args.recursive,
            depth=args.depth,
            exclude=args.exclude,
            output=args.output,
            log_dir=args.log_dir,
            quiet=args.quiet,
            verbose=args.verbose,
        )

    if args.command == "sync":
        if not args.config and not (args.source and args.dest):
            sync_parser = None
            for action in parser._subparsers._group_actions:
                if action.dest == "command":
                    sync_parser = action.choices.get("sync")
                    break
            if sync_parser:
                sync_parser.error("Provide --config or both --source and --dest")
            parser.error("Provide --config or both --source and --dest")

        return run_sync(
            config=args.config,
            source=args.source,
            dest=args.dest,
            direction=args.direction,
            delete_extra=args.delete_extra,
            user=args.user,
            interactive=args.interactive,
            dry_run=args.dry_run,
            job=args.job,
            log_dir=args.log_dir,
            quiet=args.quiet,
            verbose=args.verbose,
        )

    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
