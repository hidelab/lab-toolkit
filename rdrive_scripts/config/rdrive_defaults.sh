#!/bin/bash
# =============================================================================
# rdrive_defaults.sh - Shared defaults for RDrive shell wrappers
# =============================================================================
# Sourced by bin/rdrive.sh. Override by exporting variables before running.
# =============================================================================

export RDRIVE_CONDA_ENV="${RDRIVE_CONDA_ENV:-hidelab_share}"
export RDRIVE_SERVER="${RDRIVE_SERVER:-resfile.bidmc.harvard.edu}"
export RDRIVE_BASE_SHARE="${RDRIVE_BASE_SHARE:-research2}"
export RDRIVE_LOG_DIR="${RDRIVE_LOG_DIR:-./logs}"
export RDRIVE_EXCLUDE_PATTERNS="${RDRIVE_EXCLUDE_PATTERNS:-.DS_Store,Thumbs.db,*.tmp,~*,.~lock.*}"
