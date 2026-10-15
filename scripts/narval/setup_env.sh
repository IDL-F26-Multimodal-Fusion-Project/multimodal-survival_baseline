#!/bin/bash
# One-time environment setup on Narval. Run on a LOGIN node (compute nodes have no
# internet), from the repo root:
#     bash scripts/narval/setup_env.sh
#
# Builds a venv at $VENV_DIR (default: $PROJ/venvs/survpath, where PROJ comes from
# config/paths.env -- copy config/paths.example.env there first if you haven't).
# After this finishes, every job and every interactive session should start with:
#     source scripts/narval/env.sh
#
# This script only installs into the venv. It does NOT touch anyone else's venv, does
# not need sudo, and does not download slides/features/weights (that's download_all.sh
# and wsi_pipeline/download_slides.sh).
#
# Why pandas/scipy/sympy/opencv are NOT pip-installed here: Narval already ships them
# as the `scipy-stack` and `opencv` modules. env.sh adds the scipy-stack module's
# site-packages to PYTHONPATH so the venv sees them. Installing a second copy via pip
# risks a version that silently conflicts with the one `main.py` actually runs under
# in a SLURM job. If you add a package later, prefer the module system first and only
# pip-install what's missing from it.
set -euo pipefail

PROJ="${PROJ:-$(pwd)}"
if [ -f "$PROJ/config/paths.env" ]; then
    # shellcheck disable=SC1091
    source "$PROJ/config/paths.env"
fi
VENV_DIR="${VENV_DIR:-$PROJ/venvs/survpath}"

module load StdEnv/2023 gcc python/3.11 scipy-stack opencv/4.12.0 openslide/4.0.0

if [ ! -d "$VENV_DIR" ]; then
    virtualenv --no-download "$VENV_DIR"
fi
# shellcheck disable=SC1091
source "$VENV_DIR/bin/activate"
pip install --no-index --upgrade pip

# Alliance wheelhouse first; fall back to PyPI only for what it doesn't carry.
for pkg in torch torchvision scikit-learn scikit-survival transformers einops \
           x-transformers nystrom-attention openslide-python timm huggingface_hub; do
    pip install --no-index "$pkg" || pip install "$pkg"
done

python -c "
import torch, sksurv, transformers, x_transformers, nystrom_attention, openslide, timm, huggingface_hub
print('torch', torch.__version__, '| built with CUDA', torch.version.cuda)
print('timm', timm.__version__, '| openslide', openslide.__version__)
"
echo "Environment ready at $VENV_DIR"
echo "Next: source scripts/narval/env.sh   (every time, before running anything)"
