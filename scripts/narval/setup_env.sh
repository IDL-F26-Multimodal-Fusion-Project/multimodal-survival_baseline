#!/bin/bash
# One-time environment setup on Narval. Run on a LOGIN node (compute nodes have no internet):
#     bash scripts/narval/setup_env.sh
# Creates a persistent venv at $ENV_DIR (default ~/envs/survpath).
set -euo pipefail

ENV_DIR="${ENV_DIR:-$HOME/envs/survpath}"

module load StdEnv/2023 python/3.11 scipy-stack

if [ ! -d "$ENV_DIR" ]; then
    virtualenv --no-download "$ENV_DIR"
fi
source "$ENV_DIR/bin/activate"
pip install --no-index --upgrade pip

# Prefer Alliance prebuilt wheels (CUDA-enabled torch); fall back to PyPI if a package isn't in the wheelhouse.
for pkg in torch scikit-learn scikit-survival transformers einops x-transformers nystrom-attention; do
    pip install --no-index "$pkg" || pip install "$pkg"
done

python -c "import torch, sksurv, transformers, x_transformers, nystrom_attention; print('torch', torch.__version__, '| built with CUDA', torch.version.cuda)"
echo "Environment ready at $ENV_DIR"
