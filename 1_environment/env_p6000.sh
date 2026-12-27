#!/usr/bin/env bash
# CD3-VHH environment entry for the current Pro 6000 (8-GPU) platform.
# Uses the existing rfd4_py312 conda environment and RFD4-Proteina checkout;
# does not modify any other environment.

CD3_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export CD3_ROOT
export CD3_ENV_DIR="$CD3_ROOT/1_environment"

export RFD4_PROJECT_ROOT="/data1/lxg/RFD4-Proteina"
export PROJECT_ROOT="$RFD4_PROJECT_ROOT"
export PATH="/data1/lxg/miniconda3/envs/rfd4_py312/bin:$PATH"

export DATA_PATH="$RFD4_PROJECT_ROOT/data_path"
export HF_HOME="${HF_HOME:-/home/ubuntu/.cache/huggingface}"
export HF_ENDPOINT="${HF_ENDPOINT:-https://hf-mirror.com}"
# Model bundle is already cached locally; keep generation independent of network.
export HF_HUB_OFFLINE="${HF_HUB_OFFLINE:-1}"

export CCD_MIRROR_PATH="${CCD_MIRROR_PATH:-}"
export PDB_MIRROR_PATH="${PDB_MIRROR_PATH:-}"

export CUDA_VISIBLE_DEVICES="0,1,2,3,4,5,6,7"
export CUDA_DEVICE_ORDER="PCI_BUS_ID"
unset CUDA_HOME CUDA_PATH CUDA_TOOLKIT_ROOT_DIR

export CLUSTER="${CLUSTER:-local}"
export PYTHONUNBUFFERED=1
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-8}"

export CD3_MSA_CACHE="$CD3_ENV_DIR/msa_cache"
export CD3_CACHE_DIR="$CD3_ENV_DIR/cache"
export TORCH_COMPILE_CACHE_BLOB="$CD3_CACHE_DIR/torch_compile/blob"
export TRITON_CACHE_DIR="$CD3_CACHE_DIR/triton"
mkdir -p "$CD3_CACHE_DIR" "$CD3_MSA_CACHE" 2>/dev/null || true
export RFD4_ENV_FILE="$CD3_ENV_DIR/env_p6000.sh"
