#!/bin/bash
# Compatibility shim: rdrive_sync.sh → rdrive sync
# Prefer: ./bin/rdrive.sh sync ...   or   rdrive sync ...
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec "${SCRIPT_DIR}/rdrive.sh" sync "$@"
