#!/bin/bash
# Compatibility shim — prefer: ./bin/rdrive.sh sync ...
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec "${SCRIPT_DIR}/bin/rdrive.sh" sync "$@"
