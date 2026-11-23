#!/usr/bin/env python3
"""
Write / update pipeline provenance JSON next to h5ad deliverables.

Usage (from pipelines/common.sh):
  python lib/provenance.py init --dataset ID --out-dir DIR [--run-id RID]
  python lib/provenance.py stage --prov PATH --name NAME --argv JSON --cwd DIR \\
      --exit CODE --seconds SEC
  python lib/provenance.py input --prov PATH --path FILE --role ROLE
  python lib/provenance.py output --prov PATH --path FILE [--n-obs N] [--n-vars N]
  python lib/provenance.py set --prov PATH --key KEY --value VALUE
  python lib/provenance.py finish --prov PATH [--caveats TEXT]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git_info(repo: Path) -> Dict[str, Any]:
    info: Dict[str, Any] = {"commit": None, "dirty": None, "root": str(repo)}
    try:
        commit = subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        dirty = subprocess.call(
            ["git", "-C", str(repo), "diff", "--quiet"],
            stderr=subprocess.DEVNULL,
        )
        info["commit"] = commit
        info["dirty"] = dirty != 0
    except (subprocess.CalledProcessError, FileNotFoundError, OSError):
        pass
    return info


def _pkg_versions() -> Dict[str, Optional[str]]:
    out: Dict[str, Optional[str]] = {}
    for name in ("anndata", "pandas", "numpy", "scanpy", "scipy", "h5py"):
        try:
            mod = __import__(name)
            out[name] = getattr(mod, "__version__", None)
        except Exception:
            out[name] = None
    return out


def _file_fingerprint(path: Path) -> Dict[str, Any]:
    path = path.resolve()
    info: Dict[str, Any] = {
        "path": str(path),
        "exists": path.is_file() or path.is_dir(),
    }
    if path.is_file():
        info["size_bytes"] = path.stat().st_size
        # md5 only for files <= 512 MiB
        if path.stat().st_size <= 512 * 1024 * 1024:
            h = hashlib.md5()
            with open(path, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            info["md5"] = h.hexdigest()
        else:
            info["md5"] = None
            info["mtime"] = path.stat().st_mtime
    elif path.is_dir():
        info["type"] = "directory"
    return info


def load_prov(path: Path) -> Dict[str, Any]:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def save_prov(path: Path, data: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, sort_keys=False)
        fh.write("\n")
    tmp.replace(path)
    latest = path.parent / "latest.json"
    try:
        if latest.exists() or latest.is_symlink():
            latest.unlink()
        latest.symlink_to(path.name)
    except OSError:
        # Windows / some network FS: fall back to copy
        with open(latest, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=2)
            fh.write("\n")


def cmd_init(args: argparse.Namespace) -> int:
    out_dir = Path(args.out_dir).resolve()
    prov_dir = out_dir / "provenance"
    run_id = args.run_id or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    sc_root = Path(__file__).resolve().parent.parent
    data: Dict[str, Any] = {
        "dataset_id": args.dataset,
        "run_id": run_id,
        "started_at": _utc_now(),
        "finished_at": None,
        "host": platform.node(),
        "user": os.environ.get("USER") or os.environ.get("USERNAME"),
        "conda_env": os.environ.get("CONDA_DEFAULT_ENV"),
        "python": sys.version.split()[0],
        "packages": _pkg_versions(),
        "git": _git_info(sc_root),
        "stages": [],
        "inputs": [],
        "outputs": [],
        "joins": {},
        "caveats": [],
        "archive_note": (
            "/data/work/HideLab/data_repo/external/_h5ad_test "
            "(frozen pilot; do not overwrite)"
        ),
    }
    path = prov_dir / f"{run_id}.json"
    save_prov(path, data)
    print(str(path))
    return 0


def cmd_stage(args: argparse.Namespace) -> int:
    path = Path(args.prov)
    data = load_prov(path)
    argv: Any
    try:
        argv = json.loads(args.argv)
    except json.JSONDecodeError:
        argv = args.argv
    data["stages"].append(
        {
            "name": args.name,
            "argv": argv,
            "cwd": args.cwd,
            "exit_code": int(args.exit),
            "seconds": float(args.seconds),
            "finished_at": _utc_now(),
        }
    )
    save_prov(path, data)
    return 0


def cmd_input(args: argparse.Namespace) -> int:
    path = Path(args.prov)
    data = load_prov(path)
    entry = _file_fingerprint(Path(args.path))
    entry["role"] = args.role
    data["inputs"].append(entry)
    save_prov(path, data)
    return 0


def cmd_output(args: argparse.Namespace) -> int:
    path = Path(args.prov)
    data = load_prov(path)
    entry = _file_fingerprint(Path(args.path))
    if args.n_obs is not None:
        entry["n_obs"] = int(args.n_obs)
    if args.n_vars is not None:
        entry["n_vars"] = int(args.n_vars)
    data["outputs"].append(entry)
    save_prov(path, data)
    return 0


def cmd_set(args: argparse.Namespace) -> int:
    path = Path(args.prov)
    data = load_prov(path)
    key = args.key
    try:
        value: Any = json.loads(args.value)
    except json.JSONDecodeError:
        value = args.value
    # dotted keys for nested dicts, e.g. joins.keys
    parts = key.split(".")
    cur: Any = data
    for p in parts[:-1]:
        if p not in cur or not isinstance(cur[p], dict):
            cur[p] = {}
        cur = cur[p]
    cur[parts[-1]] = value
    save_prov(path, data)
    return 0


def cmd_finish(args: argparse.Namespace) -> int:
    path = Path(args.prov)
    data = load_prov(path)
    data["finished_at"] = _utc_now()
    if args.caveats:
        if isinstance(data.get("caveats"), list):
            data["caveats"].append(args.caveats)
        else:
            data["caveats"] = [args.caveats]
    save_prov(path, data)
    print(str(path))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    i = sub.add_parser("init")
    i.add_argument("--dataset", required=True)
    i.add_argument("--out-dir", required=True)
    i.add_argument("--run-id", default=None)
    i.set_defaults(func=cmd_init)

    s = sub.add_parser("stage")
    s.add_argument("--prov", required=True)
    s.add_argument("--name", required=True)
    s.add_argument("--argv", required=True, help="JSON array or string")
    s.add_argument("--cwd", default=".")
    s.add_argument("--exit", required=True)
    s.add_argument("--seconds", required=True)
    s.set_defaults(func=cmd_stage)

    inp = sub.add_parser("input")
    inp.add_argument("--prov", required=True)
    inp.add_argument("--path", required=True)
    inp.add_argument("--role", required=True, choices=("download", "custom", "staging", "other"))
    inp.set_defaults(func=cmd_input)

    out = sub.add_parser("output")
    out.add_argument("--prov", required=True)
    out.add_argument("--path", required=True)
    out.add_argument("--n-obs", type=int, default=None)
    out.add_argument("--n-vars", type=int, default=None)
    out.set_defaults(func=cmd_output)

    st = sub.add_parser("set")
    st.add_argument("--prov", required=True)
    st.add_argument("--key", required=True)
    st.add_argument("--value", required=True)
    st.set_defaults(func=cmd_set)

    f = sub.add_parser("finish")
    f.add_argument("--prov", required=True)
    f.add_argument("--caveats", default=None)
    f.set_defaults(func=cmd_finish)

    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
