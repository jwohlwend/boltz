Please see our [training instructions](../../docs/training.md).

## Submit training with Slurm

Run the submitter with the Python environment you use for training.

```text
python scripts/train/submit_slurm.py [sbatch flags...] -- CONFIG [key=value ...]
```

Set `trainer.num_nodes` and `trainer.devices` to positive integers in the YAML or with
overrides. `trainer.devices` is the number of GPUs per node. Slurm launches one rank per GPU.
Use flags before `--` for your account, partition, or resource overrides. The defaults are
8 CPUs per task, 32G of memory per node, and 2 hours.

With a configured training YAML, this command requests two nodes with four GPUs each.

```bash
python scripts/train/submit_slurm.py \
  --account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" \
  -- scripts/train/configs/structure.yaml trainer.num_nodes=2 trainer.devices=4
```

Submission reserves the managed run directory and snapshots the resolved configuration.
The job uses that snapshot when it starts. Slurm writes `slurm-<job ID>.out` and
`slurm-<job ID>.err` inside the run directory. A queued or canceled job can have a reserved
directory before training writes its logs.

To resume, pass `resume=/path/to/checkpoints/last.ckpt` after the config path. A checkpoint
from a managed run reuses that run directory.
