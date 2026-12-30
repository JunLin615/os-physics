"""Active area and normal velocity of the two evolving shoe contacts."""
import numpy as np

from os_physics import _stop_integrals
from .fixture_mass_power import endpoint, integrate, paired, paired_edge
from .fixture_transfer import SIZE


def ranges(basis, controls, error):
    """Enclose all time coefficients, preserving the spatial Bernstein basis."""
    data = basis @ controls
    return np.stack((data.min(axis=-1)-error[:, None],
                     data.max(axis=-1)+error[:, None])).reshape(2, -1, 3, 3)


def intersection(first, second, depth):
    return _stop_integrals.intersection(first, second, depth, SIZE[0]*SIZE[1]/10)


def areas(position, velocity, depth):
    return _stop_integrals.areas(position, velocity, depth, SIZE[0]*SIZE[1]/10)


def exposure(history, gate, traces, velocities, basis, blocks, gain, depth):
    """Mean active and advancing area plus a velocity range over the gate."""
    output = {}
    for name in ("baseline", "damped"):
        output[name] = dict(mean_active_m2=np.zeros(2), mean_advancing_m2=np.zeros(2),
                            velocity_m_s=np.array([np.inf, -np.inf]), speed_error_m_s=0.,
                            integrated=np.zeros((2, 2)))
    count = 0
    mean = np.zeros((2, 2))
    for record, u, du, v, dv in zip(history, *traces, *velocities, strict=True):
        start, end, _, _, (p, e, q, z) = record
        overlap = min(gate[1], end)-max(gate[0], start)
        if overlap <= 0:
            continue
        count += 1
        weight = overlap/(gate[1]-gate[0])
        edge = (basis, blocks, u, du, gain*p, gain*q)
        edge_fraction = (gate[1]-start)/(end-start)
        if count == 1:
            first = paired_edge(*edge, (gate[0]-start)/(end-start), depth)
        for row, motion, speed, displacement_error, velocity_error in (
                (output["baseline"], u, v, p, e),
                (output["damped"], u+du, v+dv, p+q, e+z)):
            position = blocks+ranges(basis, motion, gain*displacement_error)
            velocity = ranges(basis, speed, gain*velocity_error)
            active, advancing = areas(position, velocity, depth)
            row["integrated"] += overlap*integrate(position, velocity, depth)[2:]
            if count == 1:
                row["first"] = endpoint(basis, blocks, motion, gain*displacement_error,
                                        (gate[0]-start)/(end-start), depth)
            row["edge"] = (motion, gain*displacement_error, (gate[1]-start)/(end-start))
            if row is output["baseline"]:
                mean += weight*paired(position, ranges(basis, du, gain*q), depth)
            row["mean_active_m2"] += weight*active
            row["mean_advancing_m2"] += weight*advancing
            lo, hi = row["velocity_m_s"]
            row["velocity_m_s"] = np.array([min(lo, velocity[0].min()), max(hi, velocity[1].max())])
            row["speed_error_m_s"] = max(row["speed_error_m_s"], max(gain)*velocity_error)
    if count == 0:
        raise ValueError("empty exposure")
    for row in output.values():
        difference = endpoint(basis, blocks, *row.pop("edge"), depth)-row.pop("first")[:, ::-1]
        integrated = row.pop("integrated")
        row["force_change_N"], row["stored_change_J"] = difference
        row["integrated_rate_N"], row["integrated_power_J"] = integrated
        for key, value in row.items():
            if isinstance(value, np.ndarray):
                row[key] = value.tolist()
    difference = paired_edge(*edge, edge_fraction, depth)-first[:, ::-1]
    return dict(output, pieces=count,
                damped_minus_baseline=dict(mean_compression_N=mean[0].tolist(),
                                           mean_stored_J=mean[1].tolist(),
                                           force_change_N=difference[0].tolist(),
                                           stored_change_J=difference[1].tolist()))
