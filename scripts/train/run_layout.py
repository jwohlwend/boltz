"""Resolve training configs and allocate their artifact directories."""

import secrets
from datetime import datetime, timezone
from pathlib import Path

from omegaconf import DictConfig, ListConfig, OmegaConf

REPO_ROOT = Path(__file__).resolve().parents[2]
TRAINING_OUT = REPO_ROOT / "training_out"
ADJECTIVES = ("calm", "clever", "gentle", "lively", "quiet", "steady", "swift", "vivid")
ANIMALS = ("badger", "falcon", "fox", "hare", "lynx", "otter", "raven", "stoat")


def load_training_config(path: Path, overrides: list[str]) -> DictConfig:
    """Merge the training options used for submission and execution."""
    config = OmegaConf.merge(OmegaConf.load(path), OmegaConf.from_dotlist(overrides))
    config.pop("wandb", None)  # Accept older configs without enabling W&B.
    resume = config.get("resume")
    if resume:
        config.resume = resume  # Resolve before replacing the legacy output key.

    if config.get("debug"):
        if config.get("trainer") is None:
            config.trainer = {}
        devices = config.trainer.get("devices", 1)
        if isinstance(devices, int):
            config.trainer.devices = 1
        elif isinstance(devices, (list, ListConfig)):
            config.trainer.devices = [devices[0]]
        config.data.num_workers = 0

    return config


def allocate_run_dir(config_path: Path, resume: str | None, training_out: Path) -> Path:
    """Reuse a managed resume directory or reserve a new run directory."""
    if resume:
        for parent in Path(resume).resolve().parents:
            if parent.parent.parent == training_out and (parent / "run.yaml").is_file():
                return parent

    config_dir = training_out / config_path.stem
    config_dir.mkdir(parents=True, exist_ok=True)
    while True:
        timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d_%H-%M-%SZ")
        name = f"{secrets.choice(ADJECTIVES)}_{secrets.choice(ANIMALS)}_{timestamp}"
        run_dir = config_dir / name
        try:
            run_dir.mkdir()
        except FileExistsError:
            continue
        return run_dir
