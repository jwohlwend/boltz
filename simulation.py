"""OpenMM dynamics driven only by learned protein scores, in physical units.

Each packed replica has its own Nose-Hoover thermostat. Thermal COM velocities
are retained (60 kinetic degrees of freedom per 20-bead replica); positions are
recentered only at saved frames as a translation gauge. There is no solvent,
constraint, pressure coupling, shared thermostat, or global COM remover.
"""

from datetime import datetime, timezone
import fcntl
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import tempfile
from time import perf_counter

import numpy as np
import openmm as mm
from openmm import unit
import torch

from score_inference import BatchedScoreEvaluator
from utils import (aggregate_tica_dtw_costs, aggregate_tica_path_costs, jsd_base2,
                   load_tica, tica_dtw_costs, tica_histogram, tica_path_costs, tica_transform)


GAS_CONSTANT_KJ_MOL_K = 0.00831446261815324
ROOT = Path(__file__).resolve().parent


def _utc():
    return datetime.now(timezone.utc).isoformat()


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _atomic_bytes(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f'.{path.name}-', delete=False) as stream:
        temporary = Path(stream.name)
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        os.replace(temporary, path)
        descriptor = os.open(path.parent, os.O_DIRECTORY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    finally:
        temporary.unlink(missing_ok=True)


def _write_json(path, value):
    _atomic_bytes(path, (json.dumps(value, sort_keys=True, allow_nan=False, indent=2) + '\n').encode())


def _write_array(path, value):
    stream = io.BytesIO()
    np.save(stream, value, allow_pickle=False)
    _atomic_bytes(path, stream.getvalue())


def _read_json(path):
    return json.loads(Path(path).read_text())


def _seed(base, *parts):
    digest = hashlib.sha256(json.dumps([int(base), *parts], sort_keys=True).encode()).digest()
    return int.from_bytes(digest[:8], 'big') % 2147483646 + 1


def _model_hash(model):
    digest = hashlib.sha256()
    for name, tensor in sorted(model.state_dict().items()):
        tensor = tensor.detach().contiguous().cpu()
        digest.update(name.encode())
        digest.update(str((tensor.dtype, tuple(tensor.shape))).encode())
        digest.update(tensor.numpy().tobytes())
    return digest.hexdigest()


def _ensure_json(path, values):
    if Path(path).exists():
        if _read_json(path) != values:
            raise ValueError(f'Existing immutable inputs differ: {path}')
    else:
        _write_json(path, values)


def _failure_kind(error):
    """Keep unstable forces distinct from configuration, provenance and I/O failures."""
    cause = error
    while cause is not None:
        if isinstance(cause, FloatingPointError):
            return 'numerical'
        cause = cause.__cause__ or cause.__context__
    if isinstance(error, mm.OpenMMException) and re.search(r'\bnan\b|\bnon[- ]?finite\b|\binfin(?:ite|ity)\b', str(error), re.I):
        return 'numerical'
    return 'infrastructure'


def simulate(model, initial_coordinates_angstrom, masses_da, *, steps, dt_ps=0.002,
             save_interval_ps=None, save_every=None, temperature_k=320.0,
             collision_frequency_per_ps=10.0, seed=84000, velocity_seeds=None,
             platform='CPU', device_index='0', threads=1, output_dir=None,
             checkpoint_every_steps=5000, resume=True, retry_failed=False, reuse_failed=False, cuda_graph=True):
    """Integrate independent replicas, committing arrays and native checkpoints.

    Coordinates are [replica, atoms, 3] in angstroms; returned trajectories are
    [replica, saved time, atoms, 3]. The native saved grid does not gain a final
    endpoint: exact50ns with150ps saves ends at49.95ns, then integrates50ps.
    Resumption requires identical model, code, inputs, platform and GPU mapping.
    """
    initial = np.asarray(initial_coordinates_angstrom, dtype=np.float64)
    masses = np.asarray(masses_da, dtype=np.float64)
    atoms = model.n_atoms
    if (initial.ndim != 3 or initial.shape[1:] != (atoms, 3) or not len(initial)
            or not np.isfinite(initial).all() or masses.shape != (atoms,)
            or not np.isfinite(masses).all() or np.any(masses <= 0)):
        raise ValueError('Expected finite [replica,atoms,3] angstrom coordinates and one positive mass per atom')
    for name, value in (('steps', steps), ('threads', threads), ('checkpoint_every_steps', checkpoint_every_steps)):
        if not isinstance(value, int) or value < 1:
            raise ValueError(f'{name} must be a positive integer')
    if not all(math.isfinite(float(v)) and v > 0 for v in (dt_ps, temperature_k, collision_frequency_per_ps)):
        raise ValueError('Positive finite timestep, temperature and thermostat frequency required')
    if save_every is None:
        interval = float(150.0 if save_interval_ps is None else save_interval_ps)
        save_every = int(round(interval / dt_ps))
        if save_every < 1 or not math.isclose(save_every * dt_ps, interval, abs_tol=1e-9):
            raise ValueError('Save interval must be an integer number of MD steps')
    if not isinstance(save_every, int) or save_every < 1:
        raise ValueError('save_every must be a positive integer')
    initial = initial - initial.mean(axis=1, keepdims=True)
    count = len(initial)
    velocity_seeds = list(velocity_seeds) if velocity_seeds is not None else [_seed(seed, 'velocity', i) for i in range(count)]
    if len(velocity_seeds) != count or any(type(s) is not int or not 0 < s < 2**31 for s in velocity_seeds):
        raise ValueError('One positive31-bit velocity seed is required per replica')
    save_steps = np.arange(0, steps + 1, save_every, dtype=np.int64)
    times_ps = save_steps * dt_ps
    temporary = tempfile.TemporaryDirectory(prefix='ggf-openmm-') if output_dir is None else None
    destination = Path(temporary.name if temporary else output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    model_tensor = next(model.parameters(), None)
    if model_tensor is None:
        model_tensor = next(model.buffers(), torch.zeros(()))
    model_device, dtype = model_tensor.device, model_tensor.dtype
    potential_available = callable(getattr(model, 'energy_and_score', None))
    identity = {
        'schema': 1, 'model_class': type(model).__name__, 'model_state_sha256': _model_hash(model),
        'force_eval_time': getattr(model, 'eval_time', None),
        'initial_sha256': hashlib.sha256(initial.tobytes()).hexdigest(), 'masses_da': masses.tolist(),
        'replicas': count, 'steps': steps, 'dt_ps': float(dt_ps), 'save_every': save_every,
        'temperature_k': float(temperature_k), 'collision_frequency_per_ps': float(collision_frequency_per_ps),
        'velocity_seeds': velocity_seeds, 'openmm_version': mm.__version__, 'platform': str(platform),
        'device_index': str(device_index), 'cuda_visible_devices': os.environ.get('CUDA_VISIBLE_DEVICES', ''),
        'model_device': str(model_device), 'model_dtype': str(dtype), 'threads': threads,
        'simulation_source_sha256': _sha(__file__), 'model_source_sha256': _sha(ROOT / 'model.py'),
        'network_source_sha256': _sha(ROOT / 'utils.py'),
        'inference_source_sha256': _sha(ROOT / 'score_inference.py'), 'cuda_graph_requested': bool(cuda_graph),
        'thermostat': f'Independent native Nose-Hoover chain per replica;{3 * atoms} thermal degrees of freedom',
        'com': 'Thermal COM velocities retained; positions centered at saves; no shared COM removal',
        'potential_energy_available': potential_available, 'precision': 'mixed' if str(platform) == 'CUDA' else 'double',
        'force_units': 'kJ/mol/nm', 'score_units': '1/angstrom', 'force_conversion': '10*R*T*score',
    }
    started = perf_counter()
    context = integrator = system = force = None
    was_training = model.training
    force_calls = 0
    integration_seconds = 0.0
    progress = None
    score_evaluator = None
    with (destination / 'run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f'Another worker owns {destination}') from error
        _ensure_json(destination / 'identity.json', identity)
        progress_file = destination / 'progress.json'
        if progress_file.exists():
            if not resume:
                raise ValueError(f'Output already contains a rollout: {destination}')
            progress = _read_json(progress_file)
            coordinates = np.load(destination / 'coordinates.npy', mmap_mode='r+', allow_pickle=False)
            np.testing.assert_array_equal(np.load(destination / 'time_ps.npy'), times_ps)
            if coordinates.shape != (count, len(save_steps), atoms, 3):
                raise ValueError('Saved rollout array shape differs from current inputs')
            saved_step, saved_frames = int(progress['step']), int(progress['frame_count'])
            if (not 0 <= saved_step <= steps or saved_frames != int(np.searchsorted(save_steps, saved_step, side='right'))
                    or not np.isfinite(coordinates[:, :saved_frames]).all()
                    or not math.isclose(progress['time_ps'], saved_step * dt_ps, rel_tol=0, abs_tol=1e-8)):
                raise ValueError('Committed integration step, time and finite saved prefix disagree')
            checkpoint = progress.get('checkpoint_file')
            if checkpoint is not None:
                if (progress.get('native_step') != saved_step
                        or not math.isclose(progress['native_time_ps'], saved_step * dt_ps, rel_tol=0, abs_tol=1e-4)
                        or _sha(destination / checkpoint) != progress['checkpoint_sha256']):
                    raise ValueError('Checkpoint checksum differs from the committed progress')
            elif (progress['status'] != 'failed' or saved_step != 0 or saved_frames != 1
                  or progress.get('generation') != 0):
                raise ValueError('Only an initialization failure may lack a native checkpoint')
            cached_failure = (progress['status'] == 'failed' and progress.get('failure_kind') == 'numerical'
                              and reuse_failed and not retry_failed)
            if progress['status'] == 'failed' and not retry_failed and not cached_failure:
                raise RuntimeError(f"Previous rollout failed; explicit retry required: {progress.get('error')}")
            if progress['status'] == 'completed':
                if (progress['step'] != steps or progress['frame_count'] != len(save_steps)
                        or not math.isclose(progress['time_ps'], steps * dt_ps, rel_tol=0, abs_tol=1e-8)
                        or not np.isfinite(coordinates).all()
                        or _sha(destination / progress['checkpoint_file']) != progress['checkpoint_sha256']):
                    raise ValueError('Completed rollout data/checkpoint do not match its committed metadata')
                result = {'coordinates': np.asarray(coordinates).copy() if temporary else coordinates,
                          'time_ps': times_ps, 'save_steps': save_steps, 'complete': np.ones(count, dtype=bool),
                          'metadata': progress, 'output_dir': str(destination)}
                if temporary:
                    temporary.cleanup()
                return result
            if cached_failure:
                result = {'coordinates': np.asarray(coordinates).copy() if temporary else coordinates,
                          'time_ps': times_ps, 'save_steps': save_steps, 'complete': np.zeros(count, dtype=bool),
                          'metadata': progress, 'output_dir': str(destination)}
                if temporary:
                    temporary.cleanup()
                return result
            force_calls = int(progress.get('force_calls', 0))
            integration_seconds = float(progress.get('integration_seconds', 0))
            coordinates[:, progress['frame_count']:] = np.nan
        else:
            coordinates = np.lib.format.open_memmap(destination / 'coordinates.npy', mode='w+', dtype=np.float32,
                                                   shape=(count, len(save_steps), atoms, 3))
            coordinates[:] = np.nan
            coordinates[:, 0] = initial
            _write_array(destination / 'time_ps.npy', times_ps)
        step = int(progress['step']) if progress else 0
        frame_count = int(progress['frame_count']) if progress else 1
        generation = int(progress['generation']) if progress else 0
        if progress:
            if step > steps or frame_count != int(np.searchsorted(save_steps, step, side='right')):
                raise ValueError('Committed integration step and saved frame count disagree')
            if not np.isfinite(coordinates[:, :frame_count]).all():
                raise ValueError('Committed coordinates contain nonfinite values')

        @torch.no_grad()
        def compute_force(state):
            nonlocal force_calls
            force_calls += 1
            positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer).reshape(count, atoms, 3)
            if not np.isfinite(positions).all():
                raise FloatingPointError('Nonfinite coordinates supplied to the learned force')
            centered = positions - positions.mean(axis=1, keepdims=True)
            energies, scores = score_evaluator(centered * 10)
            energy = float(energies.sum()) * GAS_CONSTANT_KJ_MOL_K * temperature_k if energies is not None else 0.0
            if scores.shape != centered.shape:
                raise ValueError('Wrongly shaped learned score')
            if not np.isfinite(scores).all() or not math.isfinite(energy):
                raise FloatingPointError('Nonfinite learned score/energy')
            forces = np.ascontiguousarray(10 * GAS_CONSTANT_KJ_MOL_K * temperature_k * scores).reshape(-1, 3)
            return energy, forces

        def commit(status, error=None):
            nonlocal progress, generation
            native_time = context.getState().getTime().value_in_unit(unit.picosecond)
            if context.getStepCount() != step or not math.isclose(native_time, step * dt_ps, rel_tol=0, abs_tol=1e-4):
                raise RuntimeError('The native integrator clock/step disagrees with the planned integration')
            if status == 'completed':
                final_positions = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                if not np.isfinite(final_positions).all():
                    raise FloatingPointError('The final integrated state is nonfinite')
            generation += 1
            coordinates.flush()
            with (destination / 'coordinates.npy').open('rb') as stream:
                os.fsync(stream.fileno())
            checkpoint = f'checkpoints/checkpoint_{generation:08d}.chk'
            _atomic_bytes(destination / checkpoint, context.createCheckpoint())
            progress = {
                'status': status, 'pid': os.getpid(), 'updated_utc': _utc(), 'step': step,
                'time_ps': step * dt_ps, 'total_steps': steps, 'frame_count': frame_count,
                'native_time_ps': native_time, 'native_step': context.getStepCount(),
                'frames_expected': len(save_steps), 'generation': generation,
                'checkpoint_file': checkpoint, 'checkpoint_sha256': _sha(destination / checkpoint),
                'force_calls': force_calls, 'integration_seconds': integration_seconds,
                'elapsed_seconds': perf_counter() - started, 'error': error,
                'failure_kind': None,
                'potential_energy_available': potential_available,
                'force_evaluation_mode': score_evaluator.mode,
                'cuda_graph_capture_error': score_evaluator.capture_error,
                'compilation_error': score_evaluator.compilation_error,
                'compilation_seconds': score_evaluator.compilation_seconds,
            }
            _write_json(progress_file, progress)
            for old in sorted((destination / 'checkpoints').glob('checkpoint_*.chk'))[:-2]:
                old.unlink()

        try:
            model.eval()
            score_evaluator = BatchedScoreEvaluator(model, initial, cuda_graph=cuda_graph)
            system = mm.System()
            for mass in np.tile(masses, count):
                system.addParticle(float(mass))
            if not hasattr(mm, 'PythonForce'):
                raise RuntimeError('This OpenMM installation needs PythonForce support')
            force = mm.PythonForce(compute_force)
            system.addForce(force)
            integrator = mm.NoseHooverIntegrator(float(dt_ps) * unit.picosecond)
            for index in range(count):
                integrator.addSubsystemThermostat(
                    list(range(index * atoms, (index + 1) * atoms)), [], temperature_k * unit.kelvin,
                    collision_frequency_per_ps / unit.picosecond, temperature_k * unit.kelvin,
                    collision_frequency_per_ps / unit.picosecond)
            properties = {'Threads': str(threads)} if str(platform) == 'CPU' else {}
            if str(platform) == 'CUDA':
                properties.update(DeviceIndex=str(device_index), Precision='mixed', UseBlockingSync='false')
            context = mm.Context(system, integrator, mm.Platform.getPlatformByName(str(platform)), properties)
            if progress and progress.get('checkpoint_file') is not None:
                if progress.get('force_evaluation_mode') != score_evaluator.mode:
                    raise ValueError('Force evaluation mode differs from the committed native checkpoint')
                checkpoint_path = destination / progress['checkpoint_file']
                if _sha(checkpoint_path) != progress['checkpoint_sha256']:
                    raise ValueError('Checkpoint checksum differs from the committed progress')
                context.loadCheckpoint(checkpoint_path.read_bytes())
                native_time = context.getState().getTime().value_in_unit(unit.picosecond)
                if context.getStepCount() != step or not math.isclose(native_time, step * dt_ps, rel_tol=0, abs_tol=1e-4):
                    raise ValueError('Native checkpoint clock differs from the committed step')
                progress = {**progress, 'status': 'running', 'pid': os.getpid(), 'updated_utc': _utc(),
                            'error': None, 'failure_kind': None}
                _write_json(progress_file, progress)
            else:
                context.setPositions(initial.reshape(-1, 3) / 10)
                velocities = np.stack([np.random.default_rng(s).standard_normal((atoms, 3)) for s in velocity_seeds])
                velocities *= np.sqrt(GAS_CONSTANT_KJ_MOL_K * temperature_k / masses)[None, :, None]
                context.setVelocities(velocities.reshape(-1, 3))
                commit('running')
            last_commit = step
            while step < steps:
                next_save = int(save_steps[frame_count]) if frame_count < len(save_steps) else steps
                target = min(steps, next_save, last_commit + checkpoint_every_steps)
                before = perf_counter()
                integrator.step(target - step)
                integration_seconds += perf_counter() - before
                step = target
                if frame_count < len(save_steps) and step == int(save_steps[frame_count]):
                    positions = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                    positions = positions.reshape(count, atoms, 3)
                    if not np.isfinite(positions).all():
                        raise FloatingPointError('OpenMM produced nonfinite coordinates')
                    positions = positions - positions.mean(axis=1, keepdims=True)
                    coordinates[:, frame_count] = positions * 10
                    # A translation gauge change, with unchanged velocities and internal geometry.
                    context.setPositions(positions.reshape(-1, 3))
                    frame_count += 1
                if step == steps or step - last_commit >= checkpoint_every_steps:
                    commit('completed' if step == steps else 'running')
                    last_commit = step
        except Exception as error:
            kind = _failure_kind(error)
            initialization_failure = progress is None
            if progress is None:
                # An evaluator or initial force may fail before any native checkpoint exists.
                progress = {'step': 0, 'time_ps': 0., 'total_steps': steps, 'frame_count': 1,
                            'native_time_ps': None, 'native_step': None, 'frames_expected': len(save_steps),
                            'generation': 0, 'checkpoint_file': None, 'checkpoint_sha256': None,
                            'force_calls': force_calls, 'integration_seconds': integration_seconds,
                            'elapsed_seconds': perf_counter() - started,
                            'potential_energy_available': potential_available,
                            'force_evaluation_mode': getattr(score_evaluator, 'mode', None),
                            'cuda_graph_capture_error': getattr(score_evaluator, 'capture_error', None),
                            'compilation_error': getattr(score_evaluator, 'compilation_error', None),
                            'compilation_seconds': getattr(score_evaluator, 'compilation_seconds', 0.)}
            # Keep the last durable native checkpoint and its matching committed prefix.
            progress = {**progress, 'status': 'failed', 'failure_kind': kind, 'pid': os.getpid(),
                        'error': f'{type(error).__name__}: {error}', 'updated_utc': _utc()}
            coordinates[:, progress['frame_count']:] = np.nan
            coordinates.flush()
            with (destination / 'coordinates.npy').open('rb') as stream:
                os.fsync(stream.fileno())
            _write_json(progress_file, progress)
            if initialization_failure and kind == 'infrastructure':
                raise
        finally:
            context = integrator = system = force = None
            if score_evaluator is not None:
                score_evaluator.close()
            model.train(was_training)
        complete = np.isfinite(coordinates).all(axis=(1, 2, 3))
        if progress['status'] != 'completed':
            complete[:] = False
        result = {'coordinates': np.asarray(coordinates).copy() if temporary else coordinates,
                  'time_ps': times_ps, 'save_steps': save_steps, 'complete': complete,
                  'metadata': progress, 'output_dir': str(destination)}
        if temporary:
            temporary.cleanup()
        return result


def tica_coordinates(coordinates, reference):
    """Select the original 20 Cα observables without fitting a new TICA basis."""
    values = np.asarray(coordinates)
    indices = reference.get('ca_indices')
    if indices is None:
        if values.shape[-2:] != (20, 3):
            raise ValueError('All-atom coordinates require their explicit C-alpha index map')
        return values
    indices = np.asarray(indices, dtype=int)
    if indices.shape != (20,) or len(set(indices)) != 20 or indices.min() < 0 or indices.max() >= values.shape[-2]:
        raise ValueError('Invalid C-alpha observable index map')
    return values[..., indices, :]


def all_atom_geometry_report(coordinates, reference, settings=None):
    """Check full protein geometry before any Cα/TICA projection.

    Bond targets come from the topology, and angles/chirality from a training-only
    template. Broad fixed tolerances detect broken geometry, rather than imposing
    new forces or constraints on the learned dynamics. Every saved frame is tested.
    """
    values = np.asarray(coordinates)
    if values.shape[-2:] == (20, 3) and not reference.get('all_atom_geometry'):
        return {'applicable': False, 'passed': True}
    geometry = reference.get('all_atom_geometry')
    if geometry is None and reference.get('all_atom_metadata_file'):
        with np.load(reference['all_atom_metadata_file'], allow_pickle=False) as archive:
            geometry = {name: archive[name] for name in archive.files}
    if geometry is None:
        raise ValueError('All-atom geometry metadata is required before TICA evaluation')
    template = np.asarray(geometry['prior_template_angstrom'], dtype=np.float64)
    atoms = len(template)
    if values.ndim < 2 or values.shape[-2:] != (atoms, 3):
        raise ValueError('Geometry coordinates must end in [protein atoms,3]')
    bonds = np.asarray(geometry['bonds'], dtype=int)
    lengths = np.asarray(geometry['bond_lengths'], dtype=float)
    angles = np.asarray(geometry['angles'], dtype=int)
    angle_reference = np.asarray(geometry['angle_reference'], dtype=float)
    if (bonds.ndim != 2 or bonds.shape[1] != 2 or lengths.shape != (len(bonds),)
            or angles.ndim != 2 or angles.shape[1] != 3 or angle_reference.shape != (len(angles),)
            or np.any(lengths <= 0)):
        raise ValueError('Invalid training/topology geometry metadata')
    thresholds = {'bond_relative_error': .20, 'angle_deviation_degrees': 35.,
                  'minimum_nonbonded_vdw_ratio': .45, 'peptide_planarity_degrees': 35.,
                  'aromatic_planarity_angstrom': .25}
    thresholds['peptide_planarity_degrees'] = float(geometry.get('peptide_planarity_tolerance_degrees', 35.))
    thresholds.update((settings or {}).get('geometry_thresholds', {}))
    if set(thresholds) != {'bond_relative_error', 'angle_deviation_degrees', 'minimum_nonbonded_vdw_ratio',
                          'peptide_planarity_degrees', 'aromatic_planarity_angstrom'}:
        raise ValueError('Unknown all-atom geometry threshold')
    if any(not math.isfinite(float(value)) or float(value) <= 0 for value in thresholds.values()):
        raise ValueError('All-atom geometry thresholds must be finite and positive')
    names = np.asarray(geometry['atom_names']).astype(str)
    residues = np.asarray(geometry['atom_residue_indices'], dtype=int)
    elements = np.asarray(geometry['elements']).astype(str)
    if names.shape != (atoms,) or residues.shape != (atoms,) or elements.shape != (atoms,):
        raise ValueError('All-atom atom names, residues and elements must match coordinates')
    neighbors = [set() for _ in range(atoms)]
    for a, b in bonds:
        neighbors[a].add(b)
        neighbors[b].add(a)
    pairs = np.column_stack(np.triu_indices(atoms, k=1))
    pairs = np.asarray([(a, b) for a, b in pairs
                        if b not in neighbors[a] and not neighbors[a].intersection(neighbors[b])], dtype=int)
    radii = {'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
    if any(element not in radii for element in elements):
        raise ValueError('No geometry clash radius for an element in the protein')
    atom_radii = np.array([radii[element] for element in elements])
    pair_radii = atom_radii[pairs[:, 0]] + atom_radii[pairs[:, 1]]
    groups = {int(residue): {name: int(i) for i, name in enumerate(names) if residues[i] == residue}
              for residue in np.unique(residues)}
    chiral = np.array([[group['CA'], group['N'], group['C'], group['CB']]
                       for group in groups.values() if all(name in group for name in ('CA', 'N', 'C', 'CB'))], dtype=int)
    peptide = np.array([[groups[r]['CA'], groups[r]['C'], groups[r + 1]['N'], groups[r + 1]['CA']]
                        for r in sorted(groups) if r + 1 in groups], dtype=int)
    aromatic = []
    for group in groups.values():
        for ring in (('CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2'),
                     ('CG', 'CD1', 'NE1', 'CE2', 'CD2'),
                     ('CD2', 'CE2', 'CZ2', 'CH2', 'CZ3', 'CE3')):
            if all(name in group for name in ring):
                aromatic.append(np.array([group[name] for name in ring], dtype=int))

    def chirality(x):
        points = x[:, chiral]
        return np.einsum('bci,bci->bc', np.cross(points[:, :, 1] - points[:, :, 0],
                                               points[:, :, 2] - points[:, :, 0]),
                         points[:, :, 3] - points[:, :, 0])

    chiral_sign = np.sign(chirality(template[None])) if len(chiral) else None
    flat = values.reshape(-1, atoms, 3)
    valid = np.isfinite(flat).all(axis=(1, 2))
    failures = {name: 0 for name in ('nonfinite', 'bond', 'angle', 'chirality', 'clash', 'peptide_planarity', 'aromatic_planarity')}
    failures['nonfinite'] = int((~valid).sum())
    extrema = {'max_bond_relative_error': 0., 'max_angle_deviation_degrees': 0.,
               'minimum_nonbonded_vdw_ratio': None, 'max_peptide_planarity_degrees': 0.,
               'max_aromatic_planarity_angstrom': 0.}
    for begin in range(0, len(flat), 32):
        rows = np.flatnonzero(valid[begin:begin + 32]) + begin
        if not len(rows):
            continue
        x = np.asarray(flat[rows], dtype=np.float64)
        bond_error = np.abs(np.linalg.norm(x[:, bonds[:, 0]] - x[:, bonds[:, 1]], axis=-1) / lengths - 1).max(axis=1)
        left, right = x[:, angles[:, 0]] - x[:, angles[:, 1]], x[:, angles[:, 2]] - x[:, angles[:, 1]]
        denom = np.linalg.norm(left, axis=-1) * np.linalg.norm(right, axis=-1)
        angle = np.arccos(np.clip(np.einsum('bai,bai->ba', left, right) / np.maximum(denom, 1e-30), -1, 1))
        angle_error = np.rad2deg(np.abs(angle - angle_reference)).max(axis=1)
        clash = (np.linalg.norm(x[:, pairs[:, 0]] - x[:, pairs[:, 1]], axis=-1) / pair_radii).min(axis=1)
        bad = {'bond': bond_error > thresholds['bond_relative_error'],
               'angle': angle_error > thresholds['angle_deviation_degrees'],
               'chirality': (np.any(chirality(x) * chiral_sign <= 0, axis=1) if len(chiral) else np.zeros(len(x), bool)),
               'clash': clash < thresholds['minimum_nonbonded_vdw_ratio']}
        peptide_error = np.zeros(len(x))
        if len(peptide):
            p = x[:, peptide]
            axis = p[:, :, 2] - p[:, :, 1]
            axis /= np.maximum(np.linalg.norm(axis, axis=-1, keepdims=True), 1e-30)
            a, b = p[:, :, 0] - p[:, :, 1], p[:, :, 3] - p[:, :, 2]
            a -= np.einsum('bpi,bpi->bp', a, axis)[..., None] * axis
            b -= np.einsum('bpi,bpi->bp', b, axis)[..., None] * axis
            omega = np.abs(np.arctan2(np.einsum('bpi,bpi->bp', np.cross(axis, a), b),
                                     np.einsum('bpi,bpi->bp', a, b)))
            peptide_error = np.rad2deg(np.minimum(omega, np.pi - omega)).max(axis=1)
        aromatic_error = np.zeros(len(x))
        for ring in aromatic:
            ring_coords = x[:, ring] - x[:, ring].mean(axis=1, keepdims=True)
            normal = np.linalg.svd(ring_coords, full_matrices=False)[2][:, -1]
            aromatic_error = np.maximum(aromatic_error, np.abs(np.einsum('bai,bi->ba', ring_coords, normal)).max(axis=1))
        bad.update(peptide_planarity=peptide_error > thresholds['peptide_planarity_degrees'],
                   aromatic_planarity=aromatic_error > thresholds['aromatic_planarity_angstrom'])
        for name, mask in bad.items():
            failures[name] += int(mask.sum())
            valid[rows[mask]] = False
        extrema['max_bond_relative_error'] = max(extrema['max_bond_relative_error'], float(bond_error.max()))
        extrema['max_angle_deviation_degrees'] = max(extrema['max_angle_deviation_degrees'], float(angle_error.max()))
        extrema['minimum_nonbonded_vdw_ratio'] = (float(clash.min()) if extrema['minimum_nonbonded_vdw_ratio'] is None
                                                 else min(extrema['minimum_nonbonded_vdw_ratio'], float(clash.min())))
        extrema['max_peptide_planarity_degrees'] = max(extrema['max_peptide_planarity_degrees'], float(peptide_error.max()))
        extrema['max_aromatic_planarity_angstrom'] = max(extrema['max_aromatic_planarity_angstrom'], float(aromatic_error.max()))
    report = {'applicable': True, 'passed': bool(valid.all()), 'frames': len(flat),
              'valid_frames': int(valid.sum()), 'invalid_frames': int((~valid).sum()),
              'atoms': atoms, 'bond_count': len(bonds), 'angle_count': len(angles),
              'calibration_training_frame_count': int(geometry.get('geometry_training_frame_count', 0)),
              'reference_metadata_sha256': (_sha(reference['all_atom_metadata_file'])
                                            if reference.get('all_atom_metadata_file') else None),
              'thresholds': thresholds, 'failed_frames_by_check': failures, **extrema,
              'reference': 'Topology bond lengths and training-only template angles/chirality; no validation fitting',
              'clash_exclusions': 'Covalent graph distance <=2; severe overlap threshold uses atomic vdW radii',
              'sampling': 'Every saved frame; no geometry repair or trajectory filtering'}
    if values.ndim == 4:
        report['replica_valid'] = valid.reshape(values.shape[:2]).all(axis=1).tolist()
    return report


def _prefix_path_costs(paths, complete, time_ps, episode, tica_model):
    """Compare only native snapshots at the same reference-MD timestamps."""
    times = np.asarray(time_ps, dtype=np.float64)
    reference_times = np.asarray(episode['times_us'], dtype=np.float64)
    reference_times = (reference_times - reference_times[0]) * 1e6
    if (reference_times.shape != (len(episode['coordinates']),)
            or not np.isfinite(reference_times).all() or np.any(np.diff(reference_times) <= 0)):
        raise ValueError('Reference timestamps must match the finite, increasing MD frames')
    matches = np.argwhere(np.isclose(times[:, None], reference_times[None, :], rtol=0, atol=1e-5))
    simulated_indices, reference_indices = matches.T
    if (len(set(simulated_indices)) != len(matches) or len(set(reference_indices)) != len(matches)
            or not len(matches) or times[simulated_indices[0]] != 0):
        raise ValueError('Native simulation and reference timestamps must have unique matches from zero')
    shared_times = times[simulated_indices]
    metadata = {'id': episode['id'], 'shared_time_ps': shared_times.tolist(),
                'simulation_frame_indices': simulated_indices.tolist(),
                'reference_frame_indices': reference_indices.tolist(),
                'simulation_saved_points': len(times), 'reference_saved_points': len(reference_times)}
    if len(shared_times) == 1:
        missing = {'per_replica_costs': [None] * len(paths), 'mean_cost': None, 'oracle_cost': None,
                   'attempted': len(paths), 'complete': int(complete.sum()), 'failed': int((~complete).sum()),
                   'eligible': False, 'exclude_t0': True, 'reason': 'No shared positive-time MD snapshot',
                   'units': 'dimensionless TICA units'}
        return ({**metadata, **missing, 'scored_time_points': 0},
                {**metadata, **missing, 'simulated_scored_points': 0, 'reference_scored_points': 0})
    selected = paths[:, simulated_indices]
    projected = tica_transform(selected.reshape(-1, 20, 3), tica_model).reshape(len(paths), len(shared_times), 2)
    # A failed integration remains failed even if its committed prefix was finite.
    projected[~complete] = np.nan
    target = tica_transform(episode['coordinates'][reference_indices], tica_model)
    return ({**metadata, **tica_path_costs(projected, target, shared_times)},
            {**metadata, **tica_dtw_costs(projected, target)})


def _evaluation_weight_metadata(model, settings):
    metadata = dict(getattr(model, 'checkpoint_weight_metadata', {'weights': 'raw'}))
    requested = settings.get('weights', 'raw')
    if requested not in ('raw', 'ema') or metadata.get('weights') != requested:
        raise ValueError('The loaded model weights differ from the requested evaluation weights')
    return {**metadata, 'model_state_sha256': _model_hash(model)}


def run_validation(model, config, reference, output_dir, step, *, prior_only=False):
    """Run separate equilibrium priors and matched-time held-out MD prefixes.

    Periodic paths default to 10 ns with native 150 ps saves. The independent
    prior phase retains its 200 ps duration and 0.8 ps saves for equilibrium JSD.
    A final checkpoint can request only that prior phase before its 50 ns study.
    """
    model_weights = _evaluation_weight_metadata(model, config)
    started = perf_counter()
    output = Path(output_dir) / 'validation' / f'step_{int(step):09d}'
    output.mkdir(parents=True, exist_ok=True)
    prior_count = int(config.get('prior_replicas', 64))
    per_episode = int(config.get('replicas_per_episode', 2))
    if prior_count < 1 or per_episode < 1:
        raise ValueError('Validation requires positive prior and per-start replica counts')
    episodes = reference['episodes']
    if not episodes:
        raise ValueError('Validation requires held-out MD episodes')
    source_geometry = all_atom_geometry_report(
        reference.get('coordinates', np.concatenate([episode['coordinates'] for episode in episodes])), reference, config)
    if not source_geometry['passed']:
        raise ValueError('Held-out all-atom geometry failed the topology/training-template checks')
    if source_geometry['applicable']:
        _write_json(output / 'geometry_reference.json', source_geometry)
    burn = float(config.get('burn_in_fraction', .5))
    if not 0 <= burn < 1:
        raise ValueError('burn_in_fraction must be in[0,1)')
    tensor = next(model.parameters())
    seed = int(config.get('seed', 84000))
    generator = torch.Generator(device=tensor.device).manual_seed(seed)
    with torch.no_grad():
        prior = model.sample_prior(prior_count, generator=generator).detach().cpu().numpy()
    dt_ps = float(config.get('dt_ps', .002))
    common = dict(
        dt_ps=dt_ps, temperature_k=float(config.get('temperature_k', 320)),
        collision_frequency_per_ps=float(config.get('coupling_frequency_per_ps', 10)), seed=seed,
        platform=config.get('openmm_platform', config.get('platform', 'CPU')),
        device_index=str(config.get('openmm_device_index', '0')),
        threads=int(config.get('openmm_threads', config.get('threads', 1))),
        checkpoint_every_steps=int(config.get('checkpoint_every_steps', 5000)),
        resume=bool(config.get('resume', True)), retry_failed=bool(config.get('retry_failed', False)),
        reuse_failed=True,
        cuda_graph=bool(config.get('cuda_graph', True)))
    prior_result = simulate(
        model, prior, reference['masses_da'], steps=int(config.get('prior_steps', config.get('steps', 100000))),
        save_every=int(config.get('prior_save_every', config.get('save_every', 400))),
        velocity_seeds=[_seed(seed, 'velocity', i) for i in range(prior_count)],
        output_dir=output / 'prior_rollout', **common)
    prior_paths, prior_complete = prior_result['coordinates'], prior_result['complete']
    retained = prior_paths[:, prior_result['time_ps'] >= prior_result['time_ps'][-1] * burn]
    prior_geometry = all_atom_geometry_report(retained, reference, config)
    if prior_geometry['applicable']:
        _write_json(output / 'geometry_prior.json', prior_geometry)
    samples = retained.reshape(-1, model.n_atoms, 3)
    histogram = (tica_histogram(tica_coordinates(samples, reference), reference['tica_model'])
                 if prior_geometry['passed'] else None)
    reference_histogram = reference['reference_histogram']
    prior_valid = bool(prior_complete.all()) and prior_geometry['passed']
    result = None
    path_geometry = {'applicable': source_geometry['applicable'], 'passed': True}
    w1 = dtw = None
    if not prior_only:
        duration_ps = float(config.get('duration_ns', 10)) * 1000
        path_steps = int(config.get('path_steps', round(duration_ps / dt_ps)))
        if 'path_steps' not in config and not math.isclose(path_steps * dt_ps, duration_ps, rel_tol=0, abs_tol=1e-8):
            raise ValueError('Validation duration must be an integer number of native MD steps')
        initial = np.concatenate([np.repeat(item['coordinates'][None, 0], per_episode, axis=0) for item in episodes])
        result = simulate(
            model, initial, reference['masses_da'], steps=path_steps,
            save_interval_ps=float(config.get('save_interval_ps', 150)),
            velocity_seeds=[_seed(seed, 'velocity', prior_count + i) for i in range(len(initial))],
            output_dir=output / 'rollout', **common)
        path_geometry = all_atom_geometry_report(result['coordinates'], reference, config)
        if path_geometry['applicable']:
            _write_json(output / 'geometry_paths.json', path_geometry)
        if path_geometry['passed']:
            records, dtw_records = [], []
            for index, episode in enumerate(episodes):
                selected = slice(index * per_episode, (index + 1) * per_episode)
                observed_episode = {**episode, 'coordinates': tica_coordinates(episode['coordinates'], reference)}
                path_cost, dtw_cost = _prefix_path_costs(tica_coordinates(result['coordinates'][selected], reference),
                                                       result['complete'][selected], result['time_ps'],
                                                       observed_episode, reference['tica_model'])
                records.append(path_cost)
                dtw_records.append(dtw_cost)
            w1, dtw = aggregate_tica_path_costs(records), aggregate_tica_dtw_costs(dtw_records)
    path_count = len(result['coordinates']) if result is not None else 0
    path_failures = int((~result['complete']).sum()) if result is not None else 0
    numerical_complete = bool(prior_complete.all()) and not path_failures
    geometry_complete = prior_geometry['passed'] and path_geometry['passed']
    prior_geometry_failed = ~np.asarray(prior_geometry.get('replica_valid', np.ones(prior_count, dtype=bool)))
    path_geometry_failed = ~np.asarray(path_geometry.get('replica_valid', np.ones(path_count, dtype=bool)))
    failed_prior = int((~prior_complete | prior_geometry_failed).sum())
    failed_paths = int((~result['complete'] | path_geometry_failed).sum()) if result is not None else 0
    errors = {name: phase['metadata']['error'] for name, phase in (('prior', prior_result), ('paths', result))
              if phase is not None and phase['metadata']['error'] is not None}
    failed_phases = [phase['metadata'] for phase in (prior_result, result)
                     if phase is not None and phase['metadata']['error'] is not None]
    failure_kind = ('numerical' if all(phase.get('failure_kind') == 'numerical' for phase in failed_phases)
                    else 'infrastructure') if failed_phases else None
    if not geometry_complete and failure_kind is None:
        failure_kind = 'geometry'
    metrics = {
        'model_weights': model_weights,
        'step': int(step), 'prior_only': bool(prior_only), 'complete': prior_valid and not failed_paths,
        'numerically_complete': numerical_complete, 'geometry_complete': geometry_complete,
        'geometry': {'reference': source_geometry, 'prior': prior_geometry, 'paths': path_geometry},
        'tica_evaluated': {'prior': histogram is not None, 'paths': w1 is not None},
        'failure_kind': failure_kind,
        'attempted_replicas': prior_count + path_count,
        'failed_replicas': failed_prior + failed_paths, 'prior_replicas': prior_count,
        'failed_prior_replicas': failed_prior,
        'path_replicas': path_count, 'replicas_per_episode': per_episode, 'failed_path_replicas': failed_paths,
        'jsd': jsd_base2(histogram, reference_histogram) if prior_valid else None,
        'generated_overflow_fraction': float(histogram[-1] / histogram.sum()) if histogram is not None else None,
        'reference_overflow_fraction': float(reference_histogram[-1] / reference_histogram.sum()),
        'mean_w1': w1['mean_cost'] if w1 else None, 'oracle_w1': w1['oracle_cost'] if w1 else None,
        'mean_tica_dtw': dtw['mean_cost'] if dtw else None, 'oracle_tica_dtw': dtw['oracle_cost'] if dtw else None,
        'w1': w1, 'tica_dtw': dtw, 'dtw': dtw,
        'reference_comparison': 'Exact shared native timestamps from the corresponding MD prefix; no resampling; initialization excluded',
        'path_duration_ns': path_steps * dt_ps / 1000 if result else None,
        'path_saved_time_ps': [float(result['time_ps'][0]), float(result['time_ps'][-1])] if result else None,
        'scored_positive_times': (w1['starts'][0]['scored_time_points']
                                  if w1 and len({record['scored_time_points'] for record in w1['starts']}) == 1 else None),
        'simulation_duration_ps': float(result['metadata']['time_ps']) if result else None,
        'prior_duration_ps': float(prior_result['metadata']['time_ps']),
        'prior_saved_time_ps': [float(prior_result['time_ps'][0]), float(prior_result['time_ps'][-1])],
        'dt_ps': dt_ps, 'temperature_k': float(config.get('temperature_k', 320)),
        'force_calls': prior_result['metadata']['force_calls'] + (result['metadata']['force_calls'] if result else 0),
        'potential_energy_available': prior_result['metadata']['potential_energy_available'],
        'runtime_seconds': perf_counter() - started, 'error': errors or None,
        'phases': {'prior': prior_result['metadata'], 'paths': result['metadata'] if result else None},
        'tica_file': str(reference['tica_file']), 'prior_trajectory_path': str(output / 'prior_rollout' / 'coordinates.npy'),
        'tica_sha256': _sha(reference['tica_file']),
        'trajectory_path': str(output / 'rollout' / 'coordinates.npy') if result else None,
    }
    _write_json(output / 'metrics.json', metrics)
    return metrics


def final_jobs(reference, *, seed=84000, replicas=10):
    """The same ordered starts and per-job velocity seeds for both learned models."""
    return [{'id': f"{episode['id']}/replica_{replica:02d}", 'episode_id': episode['id'],
             'episode_index': index, 'replica': replica,
             'seed': _seed(seed, episode['id'], replica)}
            for index, episode in enumerate(reference['episodes']) for replica in range(replicas)]


def _save_reference(path, reference):
    path = Path(path)
    values = {'masses_da': np.asarray(reference['masses_da']), 'tica_file': np.array(str(reference['tica_file'])),
              'tica_sha256': np.array(_sha(reference['tica_file'])),
              'ids': np.array([item['id'] for item in reference['episodes']])}
    if reference.get('all_atom_metadata_file'):
        values.update(all_atom_metadata_file=np.array(str(reference['all_atom_metadata_file'])),
                      all_atom_metadata_sha256=np.array(_sha(reference['all_atom_metadata_file'])),
                      ca_indices=np.asarray(reference['ca_indices'], dtype=int))
    for item in reference['episodes']:
        actual_times = (np.asarray(item['times_us']) - item['times_us'][0]) * 1e6
        np.testing.assert_allclose(actual_times, np.arange(len(item['coordinates'])) * 150, rtol=0, atol=1e-5)
        values[f"{item['id']}_coordinates"] = np.asarray(item['coordinates'])
        values[f"{item['id']}_time_ps"] = np.arange(len(item['coordinates']), dtype=np.float64) * 150
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            if set(saved.files) != set(values) or any(not np.array_equal(saved[key], value) for key, value in values.items()):
                raise ValueError('Saved frozen references differ')
    else:
        stream = io.BytesIO()
        np.savez_compressed(stream, **values)
        _atomic_bytes(path, stream.getvalue())


def load_evaluation_reference(pack_dir):
    with np.load(Path(pack_dir) / 'reference.npz', allow_pickle=False) as archive:
        tica_file = str(archive['tica_file'].item())
        if _sha(tica_file) != str(archive['tica_sha256'].item()):
            raise ValueError('The frozen TICA file has changed')
        episodes = [{'id': str(sid), 'coordinates': archive[f'{sid}_coordinates'].copy(),
                     'times_us': archive[f'{sid}_time_ps'].copy() / 1e6} for sid in archive['ids']]
        reference = {'episodes': episodes, 'masses_da': archive['masses_da'].copy(),
                     'tica_file': tica_file, 'tica_model': load_tica(tica_file)}
        if 'all_atom_metadata_file' in archive:
            metadata_file = str(archive['all_atom_metadata_file'].item())
            if _sha(metadata_file) != str(archive['all_atom_metadata_sha256'].item()):
                raise ValueError('The all-atom topology/training geometry metadata has changed')
            reference.update(all_atom_metadata_file=metadata_file, ca_indices=archive['ca_indices'].copy())
        return reference


def run_final_evaluation(model, config, reference, output_dir, *, job_indices=None):
    """Run one independently resumable pack, usually25of50jobs on one GPU."""
    settings = config.get('evaluation', config)
    if float(settings.get('duration_ns', 50)) != 50 or int(settings.get('replicas_per_start', 10)) != 10:
        raise ValueError('Final comparison requires ten exact50ns replicas per validation start')
    if (float(settings.get('dt_ps', .002)) != .002
            or float(settings.get('save_interval_ps', 150)) != 150):
        raise ValueError('Final comparison uses the agreed2fs timestep and150ps native saved grid')
    if len(reference['episodes']) != 5 or any(len(e['coordinates']) != 334 for e in reference['episodes']):
        raise ValueError('Final comparison requires the five334-frame validation clips')
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    source_geometry = all_atom_geometry_report(
        np.concatenate([episode['coordinates'] for episode in reference['episodes']]), reference, settings)
    if not source_geometry['passed']:
        raise ValueError('Held-out all-atom geometry failed before final dynamics')
    if source_geometry['applicable']:
        _write_json(output / 'geometry_reference.json', source_geometry)
    model_weights = _evaluation_weight_metadata(model, settings)
    _ensure_json(output / 'model_weights.json', model_weights)
    jobs = final_jobs(reference, seed=int(settings.get('seed', 84000)))
    indices = list(range(50)) if job_indices is None else [int(i) for i in job_indices]
    if not indices or len(set(indices)) != len(indices) or min(indices) < 0 or max(indices) >= len(jobs):
        raise ValueError('Choose a nonempty unique subset of the50planned job indices')
    selected = [jobs[i] for i in indices]
    _ensure_json(output / 'jobs.json', {'planned_jobs': jobs, 'selected_indices': indices, 'jobs': selected})
    _save_reference(output / 'reference.npz', reference)
    initial = np.stack([reference['episodes'][j['episode_index']]['coordinates'][0] for j in selected])
    result = simulate(
        model, initial, reference['masses_da'], steps=25_000_000, dt_ps=.002, save_interval_ps=150,
        temperature_k=float(settings.get('temperature_k', 320)),
        collision_frequency_per_ps=float(settings.get('coupling_frequency_per_ps', 10)),
        velocity_seeds=[j['seed'] for j in selected], platform=settings.get('platform', 'CPU'),
        device_index=str(settings.get('openmm_device_index', '0')), threads=int(settings.get('openmm_threads', 1)),
        output_dir=output / 'rollout', checkpoint_every_steps=int(settings.get('checkpoint_every_steps', 5000)),
        resume=bool(settings.get('resume', True)), retry_failed=bool(settings.get('retry_failed', False)),
        cuda_graph=bool(settings.get('cuda_graph', True)))
    geometry = all_atom_geometry_report(result['coordinates'], reference, settings)
    if geometry['applicable']:
        _write_json(output / 'geometry.json', geometry)
    numerical_complete = bool(result['complete'].all())
    if numerical_complete and geometry['passed']:
        observed = tica_coordinates(result['coordinates'], reference)
        paths = tica_transform(observed.reshape(-1, 20, 3), reference['tica_model']).reshape(len(selected), 334, 2)
        _write_array(output / 'tica.npy', paths)
        _write_json(output / 'tica_meta.json', {'tica_sha256': _sha(reference['tica_file']),
                                              'coordinates_sha256': _sha(output / 'rollout' / 'coordinates.npy'),
                                              'jobs': [j['id'] for j in selected]})
    metadata = result['metadata']
    if numerical_complete and not geometry['passed']:
        metadata = {**metadata, 'failure_kind': 'geometry',
                    'error': 'All-atom geometry failed; TICA projection and scores were withheld'}
    return {'complete': numerical_complete and geometry['passed'], 'numerically_complete': numerical_complete,
            'geometry_complete': geometry['passed'], 'geometry': geometry,
            'jobs': selected, 'metadata': metadata, 'output_dir': str(output), 'model_weights': model_weights}


def collect_final_metrics(pack_dirs, reference=None, output_dir=None):
    """Collect all50jobs; optionally export baseline-compatible files for videos."""
    packs = [Path(path) for path in pack_dirs]
    reference = load_evaluation_reference(packs[0]) if reference is None else reference
    records, jobs_by_id = {}, {}
    shared_identity = planned_identity = shared_weights = None
    for pack in packs:
        _save_reference(pack / 'reference.npz', reference)
        identity = _read_json(pack / 'rollout' / 'identity.json')
        weights_file = pack / 'model_weights.json'
        model_weights = (_read_json(weights_file) if weights_file.exists() else
                         {'weights': 'raw', 'model_state_sha256': identity['model_state_sha256']})
        if model_weights.get('model_state_sha256') != identity['model_state_sha256']:
            raise ValueError('Pack weight selection differs from its native model state')
        if shared_weights is not None and shared_weights != model_weights:
            raise ValueError('Packs contain different checkpoint weight selections')
        shared_weights = model_weights
        common = {key: identity[key] for key in (
            'model_class', 'model_state_sha256', 'force_eval_time', 'masses_da', 'steps', 'dt_ps', 'save_every',
            'temperature_k', 'collision_frequency_per_ps', 'simulation_source_sha256', 'model_source_sha256',
            'network_source_sha256', 'inference_source_sha256', 'thermostat', 'com')}
        if shared_identity is not None and shared_identity != common:
            raise ValueError('Packs contain different learned models or physical settings')
        shared_identity = common
        metadata = _read_json(pack / 'jobs.json')
        if planned_identity is not None and metadata['planned_jobs'] != planned_identity:
            raise ValueError('Packs do not describe the same50-job plan')
        planned_identity = metadata['planned_jobs']
        if metadata['jobs'] != [planned_identity[index] for index in metadata['selected_indices']]:
            raise ValueError('Pack selected indices do not match its declared jobs')
        if identity['velocity_seeds'] != [job['seed'] for job in metadata['jobs']]:
            raise ValueError('Native velocity seeds differ from the declared replica seeds')
        progress = _read_json(pack / 'rollout' / 'progress.json')
        if progress['status'] != 'completed' or progress['step'] != 25_000_000:
            raise ValueError(f'Pack is not complete: {pack}')
        if _sha(pack / 'rollout' / progress['checkpoint_file']) != progress['checkpoint_sha256']:
            raise ValueError('A completed pack checkpoint has changed')
        coords = np.load(pack / 'rollout' / 'coordinates.npy', allow_pickle=False)
        times = np.load(pack / 'rollout' / 'time_ps.npy', allow_pickle=False)
        np.testing.assert_array_equal(times, np.arange(334) * 150)
        atoms = len(reference['masses_da'])
        if coords.shape != (len(metadata['jobs']), 334, atoms, 3) or not np.isfinite(coords).all():
            raise ValueError('A completed pack contains invalid coordinates')
        geometry = all_atom_geometry_report(coords, reference)
        if not geometry['passed']:
            raise ValueError('All-atom geometry failed before final TICA metric collection')
        observed = tica_coordinates(coords, reference)
        projected = tica_transform(observed.reshape(-1, 20, 3), reference['tica_model']).reshape(len(coords), 334, 2)
        for index, job in enumerate(metadata['jobs']):
            if job['id'] in jobs_by_id:
                raise ValueError(f"Duplicate replica: {job['id']}")
            expected_start = np.array(reference['episodes'][job['episode_index']]['coordinates'][0], dtype=np.float64, copy=True)
            expected_start -= expected_start.mean(axis=0, keepdims=True)
            np.testing.assert_allclose(coords[index, 0], expected_start, rtol=0, atol=1e-5)
            jobs_by_id[job['id']] = {**job, 'coordinates': observed[index], 'all_atom_coordinates': coords[index],
                                     'tica': projected[index], 'pack': str(pack),
                                     'checkpoint_sha256': progress['checkpoint_sha256']}
    planned = _read_json(packs[0] / 'jobs.json')['planned_jobs']
    if set(jobs_by_id) != {j['id'] for j in planned} or len(planned) != 50:
        raise ValueError('All50distinct planned jobs are required for final metrics')
    w1_records, dtw_records = [], []
    for episode in reference['episodes']:
        sid = episode['id']
        rows = [jobs_by_id[j['id']] for j in planned if j['episode_id'] == sid]
        target = tica_transform(tica_coordinates(episode['coordinates'], reference), reference['tica_model'])
        paths = np.stack([row['tica'] for row in rows])
        w1_records.append({'id': sid, **tica_path_costs(paths, target, times)})
        dtw_records.append({'id': sid, **tica_dtw_costs(paths, target)})
        records[sid] = {'replicas': len(rows), 'mean_w1': w1_records[-1]['mean_cost'],
                        'oracle_w1': w1_records[-1]['oracle_cost'], 'mean_tica_dtw': dtw_records[-1]['mean_cost'],
                        'oracle_tica_dtw': dtw_records[-1]['oracle_cost']}
    w1, dtw = aggregate_tica_path_costs(w1_records), aggregate_tica_dtw_costs(dtw_records)
    result = {'status': 'completed', 'completed': 50, 'failed': 0, 'starts': records,
              'model_weights': shared_weights,
              'mean_w1': w1['mean_cost'], 'oracle_w1': w1['oracle_cost'],
              'mean_tica_dtw': dtw['mean_cost'], 'oracle_tica_dtw': dtw['oracle_cost'],
              'w1': w1, 'tica_dtw': dtw, 'tica_file': str(reference['tica_file']),
              'tica_sha256': _sha(reference['tica_file']), 'duration_ns': 50, 'saved_time_ps': [0, 49950],
              'scored_positive_times': 333, 'updated_utc': _utc()}
    if reference.get('all_atom_metadata_file'):
        result.update(all_atom_geometry_passed=True, protein_atoms=len(reference['masses_da']),
                      archive_representation='C-alpha observables; raw all-atom trajectories retained separately')
    if output_dir is not None:
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        manifest_jobs = []
        for job in planned:
            row = jobs_by_id[job['id']]
            directory = output / 'jobs' / job['id']
            directory.mkdir(parents=True, exist_ok=True)
            _write_array(directory / 'coordinates.npy', row['coordinates'])
            if reference.get('all_atom_metadata_file'):
                _write_array(directory / 'all_atom_coordinates.npy', row['all_atom_coordinates'])
            _write_array(directory / 'time_ps.npy', times)
            _write_array(directory / 'tica.npy', row['tica'])
            _write_json(directory / 'progress.json', {'status': 'completed', 'step': 25_000_000, 'total_steps': 25_000_000,
                                                     'time_ps': 50000, 'frame_count': 334, 'seed': job['seed'],
                                                     'checkpoint_sha256': row['checkpoint_sha256'], 'pack': row['pack'],
                                                     'archive_only': True, 'checkpoint_scope': 'Shared native pack checkpoint'})
            manifest_jobs.append({**job, 'directory': f"jobs/{job['id']}", 'total_steps': 25_000_000,
                                  'duration_ps': 50000, 'frames': 334})
        starts = []
        for episode in reference['episodes']:
            sid = episode['id']
            stream = io.BytesIO()
            extra = ({'reference_all_atom_angstrom': episode['coordinates'], 'ca_indices': reference['ca_indices']}
                     if reference.get('all_atom_metadata_file') else {})
            np.savez_compressed(stream, reference_ca_angstrom=tica_coordinates(episode['coordinates'], reference),
                                reference_times_ps=times, **extra)
            _atomic_bytes(output / 'inputs' / f'{sid}.npz', stream.getvalue())
            starts.append({'id': sid, 'input_file': f'inputs/{sid}.npz', 'frames': 334})
        _write_json(output / 'manifest.json', {'starts': starts, 'jobs': manifest_jobs, 'replicas_per_start': 10,
                                             'dt_ps': .002, 'save_interval_ps': 150, 'total_simulated_ns': 2500})
        _write_json(output / 'metrics.json', result)
    return result


def baseline_tica_dtw(baseline_dir, output_file=None):
    """Add the new DTW comparison without changing completed baseline artifacts."""
    baseline = Path(baseline_dir)
    manifest = _read_json(baseline / 'manifest.json')
    tica_file = ROOT / 'data/tica/trp_cage/frozen_tica.npz'
    basis = load_tica(tica_file)
    records = []
    for start in manifest['starts']:
        with np.load(baseline / start['input_file'], allow_pickle=False) as archive:
            target = tica_transform(archive['reference_ca_angstrom'], basis)
        jobs = [j for j in manifest['jobs'] if j['episode_id'] == start['id']]
        paths = []
        for job in jobs:
            directory = baseline / job['directory']
            state = _read_json(directory / 'progress.json')
            if state['status'] != 'completed':
                raise ValueError('The baseline DTW report requires all completed runs')
            paths.append(tica_transform(np.load(directory / 'coordinates.npy', allow_pickle=False), basis))
        if len(paths) != 10:
            raise ValueError('Expected ten baseline replicas per start')
        records.append({'id': start['id'], **tica_dtw_costs(np.stack(paths), target)})
    result = aggregate_tica_dtw_costs(records)
    result.update(tica_file=str(tica_file), tica_sha256=_sha(tica_file), source=str(baseline), updated_utc=_utc())
    if output_file is not None:
        _write_json(output_file, result)
    return result
