# RDrive Scripts

Part of [`lab-toolkit`](../). Installable Python package for listing and syncing
files on BIDMC Research Drive (SMB) **without sudo or a network mount**.

## Quick start

```bash
cd lab-toolkit/rdrive_scripts

# Create conda env and install the package (editable)
conda env create -f environment.yml
conda activate hidelab_share

# Or with an existing env:
# conda create -n hidelab_share python=3.10 -y
# conda activate hidelab_share
# pip install -e .

# List a share
rdrive list --user YOUR_USERNAME --share "research2/Hidelab" --recursive

# Backup (dry-run first)
rdrive sync --config config/examples/backup_raw.json --user YOUR_USERNAME --dry-run
rdrive sync --config config/examples/backup_raw.json --user YOUR_USERNAME
```

On cluster nodes where you prefer a wrapper that activates conda for you:

```bash
./bin/rdrive.sh list --user YOUR_USERNAME --share "research2/Hidelab"
./bin/rdrive.sh sync --config config/examples/backup_raw.json --user YOUR_USERNAME --dry-run
```

## Commands

### `rdrive list` — see what is on Research Drive

```bash
rdrive list --user USER --share "research2/Hidelab"
rdrive list --user USER --share "research2/Hidelab" --recursive --depth 2
rdrive list --user USER --share "research2/Hidelab/data_repo/raw" --recursive -o listing.txt
```

| Option | Description |
|--------|-------------|
| `--share` | Share + subpath (e.g. `research2/Hidelab`) |
| `--server` / `-s` | SMB host (default: `resfile.bidmc.harvard.edu`) |
| `--recursive` / `-r` | Recurse into subdirectories |
| `--depth` / `-d` | Max recursion depth (`-1` = unlimited) |
| `--exclude` | Glob patterns to skip |
| `--output` / `-o` | Write listing to a file |
| `--user` / `-u`, `--interactive` / `-i` | Credentials |
| `--log-dir`, `--quiet` / `-q`, `--verbose` / `-v` | Logging |

### `rdrive sync` — incremental backup / download

```bash
# Config-based
rdrive sync --config config/examples/backup_raw.json --user USER --dry-run

# Ad-hoc upload
rdrive sync --source /data/work/HideLab/data_repo/raw \
    --dest Hidelab/data_repo/raw --user USER --dry-run

# Download
rdrive sync --source Hidelab/SharedResults/2024 \
    --dest /home/user/results --direction remote_to_local --user USER

# One job from a multi-job config
rdrive sync --config config/examples/sync_jobs.json --user USER --job "Upload Project Data"
```

| Option | Description |
|--------|-------------|
| `--config` / `-c` | JSON or CSV job file |
| `--source`, `--dest` | Ad-hoc paths (both required if no `--config`) |
| `--direction` | `local_to_remote` (default) or `remote_to_local` |
| `--delete-extra` | Mirror mode: delete destination files not in source |
| `--dry-run` / `-n` | Preview only |
| `--job` | Run a single named job |
| `--user` / `-u`, `--interactive` / `-i` | Credentials |
| `--log-dir`, `--quiet` / `-q`, `--verbose` / `-v` | Logging |

**Incremental behavior:** files are skipped when size matches and source is not newer
than destination (within `mtime_tolerance_seconds`, default 2s). Optional
`compare_checksum: true` in config compares hashes when sizes match.

**`delete_extra`:** like `rsync --delete`. Keep `false` for additive backups so
Research Drive retains history when local files are removed.

## Installation details

### Portable conda env

[`environment.yml`](environment.yml) creates `hidelab_share` with Python 3.10 and
installs this package editable (`pip install -e .`).

```bash
conda env create -f environment.yml
conda activate hidelab_share
```

Update later:

```bash
conda activate hidelab_share
pip install -e .
```

### Pip only

```bash
pip install -e .
# or
pip install -r requirements.txt && pip install -e .
```

### Custom env name

```bash
export RDRIVE_CONDA_ENV=my_env
./bin/rdrive.sh list --user USER --share "research2/Hidelab"
```

## Configuration

Example jobs live under [`config/examples/`](config/examples/):

| File | Purpose |
|------|---------|
| `backup_raw.json` | Backup `/data/work/HideLab/data_repo/raw` → `Hidelab/data_repo/raw` |
| `sync_jobs.json` | Multi-job JSON template |
| `sync_jobs.csv` | CSV template (global settings from env vars) |

Remote paths in sync configs are **relative to `base_share`** (default `research2`).
List paths use the full `share/subpath` form (e.g. `research2/Hidelab`).

Copy and edit examples; do not commit credentials. Optional env template:
[`config/example.env`](config/example.env).

### Credentials

```bash
# Interactive (recommended on shared systems)
rdrive sync --config config/examples/backup_raw.json --interactive

# Username on CLI; prompt for password
rdrive sync --config config/examples/backup_raw.json --user YOUR_USERNAME

# Automation
export RDRIVE_USER=your_username
export RDRIVE_PASS=your_password
rdrive sync --config config/examples/backup_raw.json
```

Username may be bare (`sgupta15`) or full (`sgupta15@bidmc.harvard.edu`). Bare
names get `@ITS.caregroup.org` appended.

### Environment variables

| Variable | Default |
|----------|---------|
| `RDRIVE_USER` / `RDRIVE_PASS` | — |
| `RDRIVE_SERVER` | `resfile.bidmc.harvard.edu` |
| `RDRIVE_BASE_SHARE` | `research2` |
| `RDRIVE_CONDA_ENV` | `hidelab_share` |
| `RDRIVE_LOG_DIR` | `./logs` |
| `RDRIVE_EXCLUDE_PATTERNS` | `.DS_Store,Thumbs.db,...` |

## Compatibility shims

Old entry points still work and forward to the unified CLI:

```bash
./rdrive_connect.sh ...   # → rdrive list ...
./rdrive_sync.sh ...      # → rdrive sync ...
./bin/rdrive_connect.sh
./bin/rdrive_sync.sh
```

Prefer `rdrive` or `./bin/rdrive.sh` going forward.

## Layout

```
lab-toolkit/
└── rdrive_scripts/
    ├── pyproject.toml
    ├── environment.yml
    ├── requirements.txt
    ├── bin/
    │   ├── rdrive.sh              # conda + rdrive
    │   ├── rdrive_connect.sh      # shim → list
    │   └── rdrive_sync.sh         # shim → sync
    ├── config/
    │   ├── example.env
    │   ├── rdrive_defaults.sh
    │   └── examples/
    ├── src/rdrive/                # Python package
    ├── tests/
    ├── logs/
    └── README.md
```

## Development

```bash
conda activate hidelab_share
pip install -e ".[dev]"
pytest
```

## Troubleshooting

**`smbclient library not found`** — activate `hidelab_share` and `pip install -e .`.

**`STATUS_ACCESS_DENIED`** — server auth succeeded but the folder ACL denies your
account. Different folders under `research2` (e.g. `Hidelab` vs
`Hidelab_Data_Backup`) can have different permissions. Contact Research Computing
with the full UNC path you tried.

**Connection failed** — check network to `resfile.bidmc.harvard.edu`, username/
password, and share spelling.

**Sync re-uploads the same files** — increase `mtime_tolerance_seconds` or enable
`compare_checksum`.

## License

Internal use only — BIDMC Research Computing
