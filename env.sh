# Source this before any work. Keeps every cache off the (full) home directory.
export TXP_ROOT=/scratch1/txp-discovery-recomb2027
export UV_CACHE_DIR=$TXP_ROOT/cache/uv
export XDG_CACHE_HOME=$TXP_ROOT/cache/xdg
export TMPDIR=$TXP_ROOT/cache/tmp
export CARGO_TARGET_DIR=$TXP_ROOT/cache/cargo-target
export MAMBA_ROOT_PREFIX=$TXP_ROOT/cache/mamba
export R_LIBS_USER=$TXP_ROOT/env/renv
export PATH=$TXP_ROOT/env/bin:$TXP_ROOT/env/mm/lr/bin:$PATH
