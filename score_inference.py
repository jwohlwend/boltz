"""Fixed-shape learned-score evaluation for OpenMM force callbacks."""

import numpy as np
import torch
from time import perf_counter


class BatchedScoreEvaluator:
    """Return dimensionless energies and physical Å scores, optionally captured.

    A CUDA graph replays the same forward/input-gradient operations at new
    coordinates. Parameters must stay fixed for the evaluator's lifetime.
    """

    def __init__(self, model, initial_coordinates, *, cuda_graph=True, compile_model=True):
        if model.training:
            raise ValueError('Put the model in evaluation mode before MD')
        parameter = next(model.parameters())
        self.model = model
        self.device, self.dtype = parameter.device, parameter.dtype
        self.inputs = torch.as_tensor(initial_coordinates, device=self.device,
                                      dtype=self.dtype).clone()
        if self.inputs.ndim != 3 or self.inputs.shape[1:] != (model.n_atoms, 3):
            raise ValueError('Expected initial coordinates [replicas, atoms, 3] in Å')
        self.has_energy = hasattr(model, 'energy_and_score')
        self.graph = None
        self.capture_error = None
        self.compilation_error = None
        self.compilation_seconds = 0.0
        self.compiled = None
        self.chunk_evaluator = None
        # Keep the dense all-atom graph within a small fixed memory budget,
        # including when a prior diagnostic contains 64 simultaneous replicas.
        chunk_size = int(getattr(model, 'inference_batch_size', 4 if model.n_atoms > 20 else len(self.inputs)))
        if chunk_size < 1:
            raise ValueError('inference_batch_size must be positive')
        if len(self.inputs) > chunk_size:
            self.chunk_evaluator = BatchedScoreEvaluator(
                model, initial_coordinates[:chunk_size], cuda_graph=cuda_graph, compile_model=False)
            self.mode = 'chunked_' + self.chunk_evaluator.mode
            self.capture_error = self.chunk_evaluator.capture_error
            self.compilation_error = self.chunk_evaluator.compilation_error
            self.compilation_seconds = self.chunk_evaluator.compilation_seconds
            return
        compile_model = compile_model and model.n_atoms <= 20
        if compile_model and cuda_graph and self.device.type == 'cuda':
            started = perf_counter()
            try:
                candidate = torch.compile(self._functional_predict, fullgraph=True,
                                          mode='max-autotune-no-cudagraphs')
                with torch.no_grad():
                    candidate(self.inputs)
                torch.cuda.synchronize(self.device)
                self.compiled = candidate
            except Exception as error:
                # Compilation is an optimization; the original FP32 kernel remains valid.
                self.compilation_error = f'{type(error).__name__}: {error}'
            self.compilation_seconds = perf_counter() - started
        self.outputs = self._predict()
        if cuda_graph and self.device.type == 'cuda':
            try:
                stream = torch.cuda.Stream(device=self.device)
                stream.wait_stream(torch.cuda.current_stream(self.device))
                with torch.cuda.stream(stream):
                    for _ in range(3):
                        self.outputs = self._predict()
                torch.cuda.current_stream(self.device).wait_stream(stream)
                graph = torch.cuda.CUDAGraph()
                with torch.cuda.graph(graph, stream=stream):
                    self.outputs = self._predict()
                torch.cuda.synchronize(self.device)
                self.graph = graph
            except RuntimeError as error:
                self.capture_error = str(error)
                self.outputs = self._predict()
        self.mode = ('compiled_' if self.compiled is not None else '') + (
            'cuda_graph' if self.graph is not None else 'eager')

    def _functional_predict(self, position):
        if self.has_energy:
            def value_and_aux(x):
                energy = self.model.energy(x)
                return energy.sum(), energy
            gradient, (_, energy) = torch.func.grad_and_value(
                value_and_aux, has_aux=True)(position)
            score = -gradient
        else:
            score = self.model(position)
            energy = score.new_zeros(len(score))
        return torch.cat((energy[:, None], score.flatten(1)), dim=1)

    def _predict(self):
        with torch.no_grad():
            if self.compiled is not None:
                return self.compiled(self.inputs)
            if self.has_energy:
                energy, score = self.model.energy_and_score(self.inputs, create_graph=False)
            else:
                score = self.model(self.inputs)
                energy = score.new_zeros(len(score))
            # One device-to-host copy for both energy and force data.
            return torch.cat((energy[:, None], score.flatten(1)), dim=1)

    def __call__(self, coordinates_angstrom):
        values = np.asarray(coordinates_angstrom)
        if values.shape != tuple(self.inputs.shape) or not np.isfinite(values).all():
            raise ValueError('Expected finite MD coordinates with the fixed replica shape')
        if self.chunk_evaluator is not None:
            width = len(self.chunk_evaluator.inputs)
            energies, scores = [], []
            for begin in range(0, len(values), width):
                batch = values[begin:begin + width]
                count = len(batch)
                if count < width:
                    batch = np.concatenate((batch, np.repeat(batch[-1:], width - count, axis=0)))
                energy, score = self.chunk_evaluator(batch)
                if energy is not None:
                    energies.append(energy[:count])
                scores.append(score[:count])
            return (np.concatenate(energies) if energies else None), np.concatenate(scores)
        self.inputs.copy_(torch.as_tensor(values, dtype=self.dtype, device=self.device))
        if self.graph is None:
            self.outputs = self._predict()
        else:
            self.graph.replay()
        result = self.outputs.detach().cpu().numpy().astype(np.float64)
        if not np.isfinite(result).all():
            raise FloatingPointError('The learned energy/score became nonfinite')
        energy = result[:, 0] if self.has_energy else None
        return energy, result[:, 1:].reshape(values.shape)

    def close(self):
        """Release captured buffers and the compiled bound-method reference cycle."""
        if self.chunk_evaluator is not None:
            self.chunk_evaluator.close()
            self.chunk_evaluator = None
        self.graph = self.outputs = self.compiled = None
