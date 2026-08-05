#!/bin/bash
# =============================================================================
# rdrive.sh - Conda wrapper for the unified rdrive CLI
# =============================================================================
# Activates the hidelab_share conda environment (or RDRIVE_CONDA_ENV), then
# runs: rdrive "$@"  (or python -m rdrive if the console script is missing)
#
# Usage:
#   ./bin/rdrive.sh list --user USER --share "research2/Hidelab"
#   ./bin/rdrive.sh sync --config config/examples/backup_raw.json --user USER --dry-run
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

if [[ -f "${REPO_ROOT}/config/rdrive_defaults.sh" ]]; then
    # shellcheck source=/dev/null
    source "${REPO_ROOT}/config/rdrive_defaults.sh"
fi

CONDA_ENV="${RDRIVE_CONDA_ENV:-hidelab_share}"

activate_conda() {
    if command -v conda &> /dev/null; then
        CONDA_BASE="$(conda info --base 2>/dev/null)"
    elif [[ -d "${HOME}/miniconda3" ]]; then
        CONDA_BASE="${HOME}/miniconda3"
    elif [[ -d "${HOME}/anaconda3" ]]; then
        CONDA_BASE="${HOME}/anaconda3"
    elif [[ -d "/opt/conda" ]]; then
        CONDA_BASE="/opt/conda"
    else
        echo "ERROR: Could not find conda installation."
        echo "Please ensure conda is installed and in your PATH."
        exit 1
    fi

    if [[ -f "${CONDA_BASE}/etc/profile.d/conda.sh" ]]; then
        # shellcheck source=/dev/null
        source "${CONDA_BASE}/etc/profile.d/conda.sh"
    else
        echo "ERROR: Could not find conda.sh at ${CONDA_BASE}/etc/profile.d/conda.sh"
        exit 1
    fi

    if ! conda env list | grep -qE "^${CONDA_ENV}[[:space:]]"; then
        echo "ERROR: Conda environment '${CONDA_ENV}' not found."
        echo ""
        echo "Create it with:"
        echo "  cd ${REPO_ROOT}"
        echo "  conda env create -f environment.yml"
        echo "  # or:"
        echo "  conda create -n ${CONDA_ENV} python=3.10 -y"
        echo "  conda activate ${CONDA_ENV}"
        echo "  pip install -e ."
        exit 1
    fi

    conda activate "${CONDA_ENV}"
}

if [[ $# -eq 0 ]]; then
    echo "RDrive CLI (conda wrapper)"
    echo "=========================="
    echo ""
    echo "Usage:"
    echo "  $0 list  --user USER --share \"research2/Hidelab\""
    echo "  $0 sync  --config config/examples/backup_raw.json --user USER --dry-run"
    echo "  $0 --help"
    echo ""
    echo "Environment: ${CONDA_ENV}"
    echo "Repo: ${REPO_ROOT}"
    exit 0
fi

activate_conda

cd "${REPO_ROOT}"

if command -v rdrive &> /dev/null; then
    exec rdrive "$@"
else
    exec python -m rdrive "$@"
fi
