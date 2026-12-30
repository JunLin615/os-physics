"""Check synchronized piecewise clock errors against all-mode filtered dynamics."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh, expm

from os_physics.solid_modes import _system
from .base_critical import direct, support


def filtered_modes(structure, times, drive, samples, mass_per_s, weights, tau_s, *, return_eighth=False):
    """Propagate each oscillator, sensor and affine forcing together from rest."""
    times, drive, weights, samples = map(
        lambda x: np.asarray(x, float), (times, drive, weights, samples))
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or drive.shape != (len(times), 3) or not np.isfinite(drive).all()
            or weights.shape != (3*len(structure["nodes_m"]),) or not np.isfinite(weights).all()
            or samples.ndim != 1 or not np.all((samples >= times[0]) & (samples <= times[-1]))
            or not np.all(np.diff(times) > 0) or not 0 < tau_s < np.inf
            or not 0 <= mass_per_s < np.inf):
        raise ValueError("check samples, drive times, sensor lag and damping")
    free, k, m, mass, _ = _system(**structure)
    square, modes = eigh(k, m)
    if square[0] <= 0:
        raise ValueError("check clamping")
    projection = weights[free] @ modes
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    force = -drive @ (mass[free] @ rigid).T @ modes
    return _propagate(square, projection, force, times, samples, mass_per_s, tau_s, return_eighth)


def _propagate(square, projection, force, times, samples, mass_per_s, tau_s, return_eighth, *,
               integrate=False):
    # States q, q', filtered q, generalized force and force rate.
    # The optional last state integrates filtered displacement.
    size = 6 if integrate else 5
    output = 5 if integrate else 2
    operator = np.zeros((len(square), size, size))
    if integrate:
        operator[:, 5, 2] = 1.
    operator[:, 0, 1] = operator[:, 1, 3] = operator[:, 3, 4] = 1.
    operator[:, 1, 0] = -square
    operator[:, 1, 1] = -mass_per_s
    operator[:, 2, 0] = 1/tau_s
    operator[:, 2, 2] = -1/tau_s
    state = np.zeros((len(square), size))
    grid, inverse = np.unique(samples, return_inverse=True)
    result = np.zeros(grid.shape + np.shape(projection)[:-1])
    bounds = []
    for i, (start, end) in enumerate(zip(times, times[1:])):
        state[:, 3] = force[i]
        state[:, 4] = (force[i+1]-force[i])/(end-start)
        if return_eighth:
            # Affine drive vanishes after two differentiations. The eighth
            # derivative then obeys a homogeneous oscillator on this ramp.
            high = state
            # The eighth derivative of the integral is the seventh of the lag.
            for _ in range(7 if integrate else 8):
                high = np.einsum("ijk,ik->ij", operator, high)
            energy = np.hypot(high[:, 0], high[:, 1]/np.sqrt(square))
            # Stable first-order lag stays in the hull of its initial
            # value and the input. Apply this also to its derivatives.
            bounds.append(abs(projection) @ np.maximum(energy, abs(high[:, 2])))
        for index in np.flatnonzero((grid > start) & (grid <= end)):
            row = expm(operator*(grid[index]-start))[:, output]
            result[index] = projection @ np.sum(row*state, axis=1)
        state = np.einsum("ijk,ik->ij", expm(operator*(end-start)), state)
    if return_eighth:
        return result[inverse], np.array(bounds)
    return result[inverse]


def compare(divisions=(1, 2, 3), offset_s=-.00055026, ppm=2000., mass_per_s=216.83874299135):
    """Read the same chord at two instants under endpoint-synchronized rate changes."""
    if (len(divisions) < 2 or any(type(n) is not int or n < 1 for n in divisions)
            or any(a >= b for a, b in zip(divisions, divisions[1:]))
            or not np.isfinite(offset_s) or not 0 <= ppm < 1e6):
        raise ValueError("use increasing positive mesh counts, finite offset and monotone clocks")
    nominal = np.array([.0065, .0145])
    cuts = np.array([0., .006, .018, .03])
    rates = np.array([[0., 0., 0.], [0., 0., 0.], [1., -1., .5], [-1., 1., -.5]])*ppm
    shifts = np.array([0., offset_s, offset_s, offset_s])
    arms = np.clip(nominal[:, None], cuts[:-1], cuts[1:])-cuts[:-1]
    samples = nominal + shifts[:, None] + 1e-6*rates @ arms.T
    if not np.all((samples >= cuts[0]) & (samples <= cuts[-1])):
        raise ValueError("clock shifts a sample outside the history")
    rows = []
    for n in divisions:
        structure, weights, times, drive, tau = support(n)
        grid, inverse = np.unique(samples.ravel(), return_inverse=True)
        args = structure, times, drive, grid, mass_per_s, weights, tau
        modes = filtered_modes(*args)[inverse].reshape(samples.shape)
        ode = direct(*args)[1][inverse].reshape(samples.shape)
        readings = modes[:, 0]-modes[:, 1]
        rows.append(dict(divisions=n, tetrahedra=len(structure["tetrahedra"]),
                         modes_rad=modes.tolist(), dop853_rad=ode.tolist(),
                         difference_rad=readings.tolist(),
                         dop853_minus_modes_rad=(ode-modes).tolist(),
                         offset_change_rad=float(readings[1]-readings[0]),
                         drift_change_rad=(readings[2:]-readings[1]).tolist()))
    fine = np.array(rows[-1]["difference_rad"])
    for row in rows:
        mesh = row["difference_rad"]-fine
        row["mesh_change_rad"] = mesh.tolist()
        row["mesh_drift_interaction_rad"] = (mesh[2:]-mesh[1]).tolist()
    return dict(mass_per_s=mass_per_s, tau_s=tau, nominal_s=nominal.tolist(),
                cuts_s=cuts.tolist(), offsets_s=shifts.tolist(), rates_ppm=rates.tolist(),
                samples_s=samples.tolist(), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--offset-s", type=float, default=-.00055026)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
