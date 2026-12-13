# Optional. Source this to put a project-local toolchain (conda/mamba environment in env/lam) on PATH.
export GRASP="${GRASP:-${${(%):-%x}:A:h}}"
export PATH="$GRASP/env/lam/bin:$PATH"
export MAMBA_ROOT_PREFIX="$GRASP/toolchain/mamba"
export CONDA_PKGS_DIRS="$GRASP/toolchain/mamba/pkgs"
