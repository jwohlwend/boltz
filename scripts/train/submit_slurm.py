"""Reserve a training run and submit it to Slurm."""

import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from omegaconf import OmegaConf

if __package__:
    from .run_layout import REPO_ROOT, TRAINING_OUT, allocate_run_dir, load_training_config
else:
    from run_layout import REPO_ROOT, TRAINING_OUT, allocate_run_dir, load_training_config

USAGE = "python scripts/train/submit_slurm.py [sbatch options...] -- CONFIG [key=value ...]"
SHAPE_OPTIONS = {
    "--nodes",
    "--ntasks",
    "--ntasks-per-node",
    "--ntasks-per-gpu",
    "--gpus",
    "--gpus-per-node",
    "--gpus-per-task",
    "--gpus-per-socket",
}


def main(argv: list[str]) -> int:
    """Submit the merged config with a matching one-rank-per-GPU allocation."""
    if argv in (["-h"], ["--help"]):
        print(USAGE)
        return 0
    if "--" not in argv or argv[-1] == "--":
        print(USAGE, file=sys.stderr)
        return 2

    separator = argv.index("--")
    slurm_args = argv[:separator]
    config_arg, *overrides = argv[separator + 1:]
    for arg in slurm_args:
        option = arg.split("=", 1)[0]
        if option in SHAPE_OPTIONS or arg.startswith(("-N", "-n", "-G")):
            print("Set node and GPU counts in trainer.num_nodes and trainer.devices.", file=sys.stderr)
            return 2
        if option == "--array" or arg.startswith("-a"):
            print("Submit each training run as a separate job.", file=sys.stderr)
            return 2

    config_path = Path(config_arg).absolute()
    os.chdir(REPO_ROOT)
    config = load_training_config(config_path, overrides)
    trainer = config.get("trainer") or {}
    nodes = trainer.get("num_nodes")
    devices = trainer.get("devices")
    if any(type(count) is not int or count < 1 for count in (nodes, devices)):
        print("trainer.num_nodes and trainer.devices must be positive integers.", file=sys.stderr)
        return 2

    run_dir = allocate_run_dir(config_path, config.get("resume"), TRAINING_OUT)
    config.output = str(run_dir)
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d_%H-%M-%S-%fZ")
    snapshot = run_dir / f"slurm_{timestamp}.yaml"
    with snapshot.open("x", encoding="utf-8") as file:
        OmegaConf.save(config, file, resolve=True)

    log_prefix = str(run_dir).replace("%", "%%")
    batch_script = Path(__file__).with_name("train_slurm.sbatch").resolve()
    command = [
        "sbatch",
        f"--job-name=boltz-{config_path.stem}",
        *slurm_args,
        f"--nodes={nodes}",
        f"--ntasks={nodes * devices}",
        f"--ntasks-per-node={devices}",
        f"--gpus-per-node={devices}",
        f"--chdir={REPO_ROOT}",
        f"--output={log_prefix}/slurm-%j.out",
        f"--error={log_prefix}/slurm-%j.err",
        "--open-mode=append",
        str(batch_script),
        sys.executable,
        str(run_dir),
        str(snapshot),
    ]
    print(f"Training run directory {run_dir}", file=sys.stderr, flush=True)
    return subprocess.run(command, check=False).returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
