"""Read protein conformations from a GROMACS trajectory."""

import os
import pickle
from dataclasses import replace
from pathlib import Path

import numpy as np

from boltz.data import const
from boltz.data.types import Input


class ProteinTrajectory:
    """Expose a bonded protein's XTC frames as individual Boltz inputs."""

    def __init__(self, path: Path, ccd_path: Path) -> None:
        try:
            from MDAnalysis import Universe
            from MDAnalysis.coordinates.memory import MemoryReader
            from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        except ImportError as error:
            msg = "Install boltz[trajectory] to load GROMACS trajectories."
            raise ImportError(msg) from error

        from boltz.data.parse.schema import parse_boltz_schema

        self.path = path
        topology = path.with_suffix(".tpr")
        universe = Universe(str(topology), to_guess=())
        protein = universe.select_atoms("protein")
        if not len(protein) or len(protein.fragments) != 1:
            msg = f"{topology} must contain one bonded protein."
            raise ValueError(msg)

        atom_indices = []
        sequence = []
        for residue in protein.residues:
            residue_name = residue.resname
            names = dict(zip(residue.atoms.names, residue.atoms.indices, strict=True))
            if "OC1" in names:
                names.setdefault("O", names["OC1"])
            try:
                sequence.append(const.prot_token_to_letter[residue_name])
                atom_indices.extend(
                    names[name] for name in const.ref_atoms[residue_name]
                )
            except KeyError as error:
                msg = (
                    f"{topology}: residue {residue.resid} {residue_name} "
                    f"has an unsupported type or is missing {error.args[0]}."
                )
                raise ValueError(msg) from error

        self._protein_indices = protein.indices
        self._atom_indices = np.searchsorted(self._protein_indices, atom_indices)
        universe.load_new(
            np.zeros((len(universe.atoms), 3), dtype=np.float32), format=MemoryReader
        )
        self._protein = protein

        with ccd_path.open("rb") as file:
            ccd = pickle.load(file)  # noqa: S301
        chain = {"id": "A", "sequence": "".join(sequence), "msa": -1}
        self._target = parse_boltz_schema(
            path.stem, {"sequences": [{"protein": chain}]}, ccd
        )
        self.record = self._target.record

        # XTCFile indexes in memory. The high-level reader can write a sidecar.
        with XTCFile(str(path)) as reader:
            if reader.n_atoms != len(universe.atoms):
                msg = f"{path} and {topology} have different atom counts."
                raise ValueError(msg)
            self._offsets = reader.offsets
        self._reader = None
        self._reader_pid = None

    def __getstate__(self) -> dict:
        """Share the index with spawned workers without sharing a file offset."""
        return {**self.__dict__, "_reader": None, "_reader_pid": None}

    def __len__(self) -> int:
        """Return the number of stored frames."""
        return len(self._offsets)

    def load(self, frame_index: int) -> Input:
        """Return one frame's heavy-atom coordinates in ångströms."""
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        from MDAnalysis.lib.mdamath import make_whole, triclinic_box

        if not 0 <= frame_index < len(self):
            msg = f"Frame index {frame_index} is out of range for {self.path}."
            raise IndexError(msg)
        pid = os.getpid()
        if self._reader_pid != pid:
            # A forked worker must seek on its own open file.
            if self._reader is not None:
                self._reader.close()
                self._reader = None
            reader = XTCFile(str(self.path), mode="r")
            reader.set_offsets(self._offsets)
            self._reader = reader
            self._reader_pid = pid
        self._reader.seek(frame_index)
        frame = self._reader.read()

        positions = frame.x[self._protein_indices] * 10
        if np.any(frame.box):
            self._protein.positions = positions
            self._protein.dimensions = triclinic_box(*(frame.box * 10))
            positions = make_whole(self._protein, inplace=False)

        atoms = self._target.structure.atoms.copy()
        atoms["coords"] = positions[self._atom_indices]
        return Input(
            structure=replace(self._target.structure, atoms=atoms),
            msa={},
            record=self.record,
            residue_constraints=self._target.residue_constraints,
        )
