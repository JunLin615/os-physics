"""Compare instantaneous displacement arrays for a mass-normalized mode cluster."""
import numpy as np

from . import solve as run_model
from .correlate import _channel_noise, _label, _project, _vector


def solve(*, model, channels, layouts, target, cluster_Hz, rank_rtol, tolerance_m,
          noise_m2, source, frame):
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
    rows = {}
    for name, sensors in layouts.items():
        _label(name)
        if (not isinstance(sensors, list) or not sensors or len(set(sensors)) != len(sensors)
                or not set(sensors).issubset(channels)):
            raise ValueError("each layout needs distinct known sensors")
        ids = [list(channels).index(s) for s in sensors]
        lower, _ = _channel_noise(noise_m2, channels, ids)
        observed = np.linalg.solve(lower, projected[:, ids].T)
        u, gains, vt = np.linalg.svd(observed[:, target], full_matrices=False)
        rank = int(np.sum(gains > gains[0]*rank_rtol))
        row = dict(channels=sensors, rank=rank, nullity=len(target)-rank,
                   whitened_singular_values=gains.tolist(), noise_rms_m_sqrt_kg=None,
                   worst_noise_std_m_sqrt_kg=None, leakage_gain=None)
        if rank == len(target):
            # Whitened unit covariance -> mode coefficient SDs 1/s in principal axes.
            row["noise_rms_m_sqrt_kg"] = float(np.linalg.norm(1/gains))
            row["worst_noise_std_m_sqrt_kg"] = float(1/gains[-1])
            leakage = (vt.T/gains) @ (u.T @ observed[:, other])
            row["leakage_gain"] = float(np.linalg.norm(leakage, ord=2)) if other.size else 0.
            row["per_mode_leakage_gain"] = np.linalg.norm(leakage, axis=0).tolist()
        rows[name] = row
    return dict(source=source, model_source=model["metadata"]["source"], frame=frame,
                frequency_Hz=hz.tolist(), target=target, other=other.tolist(), offsets_m=offsets,
                upper_neighbor_returned=max(target) < len(hz)-1, layouts=rows)
