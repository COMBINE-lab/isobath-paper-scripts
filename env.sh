# Source this before running the benchmark scripts.
# Override TXP_ROOT and ISOBATH_BIN for your environment as needed.
export TXP_ROOT="${TXP_ROOT:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}"
export ISOBATH_BIN="${ISOBATH_BIN:-isobath}"
export UV_CACHE_DIR="$TXP_ROOT/cache/uv"
export XDG_CACHE_HOME="$TXP_ROOT/cache/xdg"
export TMPDIR="$TXP_ROOT/cache/tmp"
export CARGO_TARGET_DIR="$TXP_ROOT/cache/cargo-target"
export MAMBA_ROOT_PREFIX="$TXP_ROOT/cache/mamba"
export R_LIBS_USER="$TXP_ROOT/env/renv"
export PATH="$TXP_ROOT/env/bin:$TXP_ROOT/env/mm/lr/bin:$PATH"
mkdir -p "$TMPDIR"
