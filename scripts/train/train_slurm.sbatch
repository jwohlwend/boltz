#!/bin/bash
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail

fail() {
    printf 'train_slurm.sbatch: %s\n' "$1" >&2
    exit 2
}

[[ $# -eq 3 ]] || fail "Expected PYTHON RUN_DIR SNAPSHOT_YAML."
python=$1
run_dir=$2
config=$3

[[ $python = /* && -x $python ]] || fail "Python must be an absolute executable path."
[[ $run_dir = /* && -d $run_dir ]] || fail "Run directory must be an existing absolute path."
[[ $config = /* && -f $config ]] || fail "Config snapshot must be an existing absolute path."
[[ -f scripts/train/train.py ]] || fail "The working directory must be the Boltz repository root."

nodes=${SLURM_JOB_NUM_NODES:-}
tasks=${SLURM_NTASKS:-}
[[ -n ${SLURM_JOB_ID:-} && $nodes =~ ^[1-9][0-9]*$ && $tasks =~ ^[1-9][0-9]*$ ]] ||
    fail "A Slurm allocation with an explicit node and task count is required."
(( tasks % nodes == 0 )) || fail "The task count must be divisible by the node count."
gpus_per_node=$((tasks / nodes))
if [[ -n ${SLURM_GPUS_ON_NODE:-} && $SLURM_GPUS_ON_NODE != "$gpus_per_node" ]]; then
    fail "Expected $gpus_per_node GPUs per node for one task per GPU."
fi

export BOLTZ_SLURM_RUN_DIR="$run_dir"
export PYTHONPATH="$PWD/src:$PWD${PYTHONPATH:+:$PYTHONPATH}"

exec srun \
    --nodes="$nodes" \
    --ntasks="$tasks" \
    --ntasks-per-node="$gpus_per_node" \
    --gpus-per-node="$gpus_per_node" \
    --gpu-bind=none \
    --kill-on-bad-exit=1 \
    --export=ALL \
    "$python" -u scripts/train/train.py "$config"
