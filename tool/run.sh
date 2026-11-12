#!/usr/bin/env bash
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export OMP_NUM_THREADS="${3:-1}"
export OPENBLAS_NUM_THREADS="${3:-1}"
export MKL_NUM_THREADS="${3:-1}"
export NUMEXPR_NUM_THREADS="${3:-1}"
export PYTHONDONTWRITEBYTECODE=1

exec python3 "$here/codonbreeze.py" "$@"
