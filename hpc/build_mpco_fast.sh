#!/bin/bash
# =============================================================================
# Build & install Level-3 Rust accelerator `mpco_fast` (PyO3 + memmap2 + rayon)
# plus Polars (Rust) for OpenSeesPy-MP on Srce HPC clusters (Supek & Padobran).
#
# Usage (from repository root OpenSees-Master):
#   bash hpc/build_mpco_fast.sh
#
# Optional environment variables:
#   VENV_DIR   Target Python venv (default: $HOME/venvs/opensees-mp)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
VENV_DIR="${VENV_DIR:-$HOME/venvs/opensees-mp}"

if [[ -f "${VENV_DIR}/bin/activate" ]]; then
  # shellcheck disable=SC1091
  source "${VENV_DIR}/bin/activate"
fi

# 1. Ensure Rust toolchain is installed in $HOME/.cargo (user-space, no root needed)
if ! command -v cargo >/dev/null 2>&1; then
  if [[ -f "$HOME/.cargo/env" ]]; then
    # shellcheck disable=SC1091
    source "$HOME/.cargo/env"
  fi
fi
if ! command -v cargo >/dev/null 2>&1; then
  echo "[mpco_fast] Installing Rust toolchain into \$HOME/.cargo via rustup..."
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
  # shellcheck disable=SC1091
  source "$HOME/.cargo/env"
fi

echo "[mpco_fast] Rust:   $(rustc --version)"
echo "[mpco_fast] Python: $(which python3) ($(python3 --version))"

# 2. Install maturin + polars + opensees-stko[fast]
python3 -m pip install --upgrade maturin polars
python3 -m pip install --no-deps -e "${REPO_ROOT}/python_tools"

# 3. Build & install Level-3 Rust extension with native CPU tuning (--no-deps preserves venv numpy)
export RUSTFLAGS="${RUSTFLAGS:--C target-cpu=native}"
python3 -m pip install --no-deps --no-build-isolation --force-reinstall "${REPO_ROOT}/python_tools/mpco_fast"

# 4. Smoke verification
python3 -c "
import polars as pl, mpco_fast
from opensees_stko import HAS_RUST_BACKEND, mpco_fast_info
print('HAS_RUST_BACKEND:', HAS_RUST_BACKEND)
print('mpco_fast_info  :', mpco_fast_info())
print('polars          :', pl.__version__)
"
echo "[mpco_fast] Done!"
