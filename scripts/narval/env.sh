#!/bin/bash
# One line to source before any work on Narval (login node or inside a SLURM job):
#     source scripts/narval/env.sh
#
# Loads the cluster modules, activates the project venv, points PYTHONPATH at the
# scipy-stack module so pandas/scipy/sympy are visible inside the venv, loads your
# personal paths, and sets Hugging Face to fully-offline mode.
#
# Must be *sourced*, not executed, so the activated venv and exported variables stay
# in your current shell.

if [ -z "${PROJ:-}" ] && [ -f "config/paths.env" ]; then
    PROJ="$(pwd)"
fi

# --- cluster modules ---------------------------------------------------------
module load StdEnv/2023 gcc python/3.11 scipy-stack opencv/4.12.0 openslide/4.0.0

# --- your paths (config/paths.env is gitignored -- see config/paths.example.env) ---
PATHS_ENV="${PROJ:-$(pwd)}/config/paths.env"
if [ -f "$PATHS_ENV" ]; then
    # shellcheck disable=SC1090
    source "$PATHS_ENV"
else
    echo "env.sh: $PATHS_ENV not found." >&2
    echo "         Run: cp config/paths.example.env config/paths.env   then edit PROJ, and source this again." >&2
    return 1 2>/dev/null || exit 1
fi

# --- project venv -------------------------------------------------------------
# Default: the shared venv built by setup_env.sh. If you already have a working
# venv elsewhere (e.g. an older personal copy), export VENV_DIR before sourcing
# this file, or add VENV_DIR="..." to your own config/paths.env.
: "${VENV_DIR:=$PROJ/venvs/survpath}"
export VENV_DIR
if [ -f "$VENV_DIR/bin/activate" ]; then
    # shellcheck disable=SC1091
    source "$VENV_DIR/bin/activate"
else
    echo "env.sh: no venv at $VENV_DIR." >&2
    echo "         Run scripts/narval/setup_env.sh first (see its header for VENV_DIR)." >&2
    return 1 2>/dev/null || exit 1
fi

# scipy-stack ships pandas/scipy/sympy as a module, not as venv packages. The venv
# was built with --no-download, so it won't see them unless we add the module's
# site-packages to PYTHONPATH ourselves.
#
# IMPORTANT: the venv's own site-packages must come FIRST in PYTHONPATH, ahead of the
# scipy-stack module's. Both ship a numpy, and scipy-stack's is a different major
# version -- if it's found first, it silently shadows the venv's numpy and breaks any
# package with a compiled extension built against the venv's numpy (e.g. scikit-survival
# raises "numpy.dtype size changed, may indicate binary incompatibility"). Putting the
# venv first makes every package that exists in both resolve to the venv's copy, and
# only packages missing from the venv entirely (pandas, scipy, sympy) fall through to
# scipy-stack's.
PY_TAG=$(python3 -c 'import sys; print(f"python{sys.version_info[0]}.{sys.version_info[1]}")')
VENV_SITE="$VENV_DIR/lib/$PY_TAG/site-packages"
SCIPY_STACK_SITE=$(python3 -c "import sympy, sys; print([p for p in sys.path if 'scipy-stack' in p][0])" 2>/dev/null)
if [ -n "$SCIPY_STACK_SITE" ]; then
    export PYTHONPATH="$VENV_SITE:$SCIPY_STACK_SITE${PYTHONPATH:+:$PYTHONPATH}"
else
    echo "env.sh: warning: could not locate the scipy-stack site-packages directory; pandas/scipy/sympy may be unavailable." >&2
fi

# --- Hugging Face: fully offline, weights already cached in $HF_HOME ----------
export HF_HUB_OFFLINE=1

echo "env.sh: ready. PROJ=$PROJ  VENV_DIR=$VENV_DIR  SLURM_ACCOUNT=$SLURM_ACCOUNT"
