#!/bin/bash
# Compatibility shim: rdrive_connect.sh → rdrive list
# Prefer: ./bin/rdrive.sh list ...   or   rdrive list ...
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec "${SCRIPT_DIR}/rdrive.sh" list "$@"
