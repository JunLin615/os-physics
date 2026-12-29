"""Compare displacement arrays for a mass-normalized mode cluster."""
import numpy as np

from . import solve as run_model
from .correlate import _channel_noise, _label, _project, _vector


def _history(hz, windows_s, damping_ratio):
    """Window averages of ring-down from unit initial position or velocity/omega."""
    times = np.asarray(windows_s, float)
    if (times.ndim != 2 or times.shape[1] != 2 or not len(times)
            or not np.isfinite(times).all() or times.min() < 0
            or np.any(times[:, 0] >= times[:, 1]) or np.any(times[1:, 0] < times[:-1, 1])):
        raise ValueError("windows_s needs ordered nonoverlapping nonnegative intervals")
    if type(damping_ratio) not in (float, int) or not 0 <= damping_ratio < 1:
        raise ValueError("provide a common damping_ratio in [0, 1)")
    beta = np.sqrt(1-damping_ratio**2)
    pole = 2*np.pi*hz*(-damping_ratio+1j*beta)
    start, stop = times[:, :1], times[:, 1:]
    duration = stop-start
    z = pole*duration
    integral = np.exp(pole*start)*np.expm1(z)/z
    if damping_ratio == 0:
        cycles = duration*hz
        integral[(cycles > 0) & (cycles == np.rint(cycles))] = 0.
    velocity = integral.imag/beta
    return np.stack((integral.real+damping_ratio*velocity, velocity), axis=-1)


def solve(*, model, channels, layouts, target, cluster_Hz, rank_rtol, tolerance_m,
          noise_m2, source, frame, ringdown=None):
    """Quantify training noise and unresolved-mode leakage without fitting observed shapes."""
    if model["kind"] != "solid_modes" or _label(frame) != model["frame"]:
        raise ValueError("use solid_modes and transform sensors to its frame")
    _label(source)
    _label(model["metadata"]["source"])
    if not isinstance(layouts, dict) or not layouts:
        raise ValueError("provide named layouts")
    _vector([cluster_Hz, rank_rtol, tolerance_m], 3, "limits")
    if cluster_Hz < 0 or tolerance_m < 0 or not 0 < rank_rtol < 1:
        raise ValueError("use nonnegative tolerances and rank_rtol in (0,1)")
    result = run_model(model)
    hz = np.array(result["frequency_Hz"])
    if (not isinstance(target, list) or not target or
            any(type(i) is not int or not 0 <= i < len(hz) for i in target)
            or len(set(target)) != len(target)):
        raise ValueError("choose distinct zero-based target mode indices")
    other = np.setdiff1d(np.arange(len(hz)), target)
    if np.any(abs(hz[target, None]-hz[other]) <= cluster_Hz):
        raise ValueError("include the whole returned frequency cluster")
    projected, offsets = _project(model, channels, np.array(result["mode_shapes"]),
                                  tolerance_m, result.get("mid_edges"))
    time = np.ones((1, len(hz), 1))
    if ringdown is not None:
        time = _history(hz, **ringdown)
    width = time.shape[-1]
    columns = width*len(target)
    rows = {}
    for name, sensors in layouts.items():
        _label(name)
        if (not isinstance(sensors, list) or not sensors or len(set(sensors)) != len(sensors)
                or not set(sensors).issubset(channels)):
            raise ValueError("each layout needs distinct known sensors")
        ids = [list(channels).index(s) for s in sensors]
        lower, _ = _channel_noise(noise_m2, channels, ids)
        observed = np.linalg.solve(lower, projected[:, ids].T)
        design = observed[None, :, :, None] * time[:, None]
        design = design.reshape(len(time)*len(ids), len(hz), width)
        train = design[:, target].reshape(len(design), columns)
        u, gains, vt = np.linalg.svd(train, full_matrices=False)
        rank = int(np.sum(gains > gains[0]*rank_rtol))
        row = dict(channels=sensors, rank=rank, nullity=columns-rank,
                   whitened_singular_values=gains.tolist(), noise_rms_m_sqrt_kg=None,
                   worst_noise_std_m_sqrt_kg=None, leakage_gain=None)
        if rank == columns:
            # Whitened unit covariance -> mode coefficient SDs 1/s in principal axes.
            row["noise_rms_m_sqrt_kg"] = float(np.linalg.norm(1/gains))
            row["worst_noise_std_m_sqrt_kg"] = float(1/gains[-1])
            leakage = (vt.T/gains) @ (u.T @ design[:, other].reshape(len(design), -1))
            row["leakage_gain"] = float(np.linalg.norm(leakage, ord=2)) if other.size else 0.
            row["per_mode_leakage_gain"] = [
                float(np.linalg.norm(leakage[:, i:i+width], ord=2))
                for i in range(0, leakage.shape[1], width)]
        rows[name] = row
    return dict(source=source, model_source=model["metadata"]["source"], frame=frame,
                frequency_Hz=hz.tolist(), target=target, other=other.tolist(), offsets_m=offsets,
                coordinates=["position", "velocity_over_omega"][:width], ringdown=ringdown,
                upper_neighbor_returned=max(target) < len(hz)-1, layouts=rows)
