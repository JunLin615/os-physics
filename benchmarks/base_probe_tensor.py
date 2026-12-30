"""Check the calibrated tip displacement windows using tensor-product Q2 bricks."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.sensor_log import acceleration_drive
from .base_matrix import tensor
from .base_factor import _mean
from .base_hex import footprint
from .base_probe_mesh import case
from .base_sync import _propagate


def basis(n, coordinate):
    """Evaluate a quadratic line mesh on the 100 mm tip face."""
    if not 0 <= coordinate <= .1:
        raise ValueError("tip probe outside support")
    location = coordinate*10*n
    cell = min(n-1, int(location))
    t = 2*(location-cell)-1
    weights = np.zeros(2*n+1)
    weights[2*cell:2*cell+3] = (t*(t-1)/2, 1-t*t, t*(t+1)/2)
    return weights


def study(n, *, transverse=None, patch_m=None):
    data = case([2, 1, 1], "")
    probe = data["relative_probes"]["side"]
    x, y, z = probe["point_m"]
    if x != .2 or probe["readout"]["initial_m"] != 0:
        raise ValueError("require the zero-state tip probe")
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    times, base = np.array(drive["times_s"]), np.array(drive["support_m_s2"])
    mass, stiffness, load, _, _ = tensor(n, transverse=transverse)
    ny, nz = (n, n) if transverse is None else transverse
    square, modes = eigh(stiffness.astype(float), mass.astype(float))
    if square[0] <= 0:
        raise ValueError("check clamping")
    # Tensor ordering is component, x, y, z. The clamped x nodes are removed.
    weights = np.zeros((4*n, 2*ny+1, 2*nz+1))
    force = -base @ load.astype(float).T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    windows = np.array(probe["windows_s"])
    def indicated(wy, wz):
        weights[-1] = np.outer(wy, wz)
        projection = np.kron(probe["axis"], weights.ravel()) @ modes
        area = _propagate(square, projection, force, times, windows.ravel(), decay,
                          probe["readout"]["tau_s"], False, integrate=True)
        return (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]

    means = indicated(basis(ny, y), basis(nz, z))
    result = dict(cells=[2*n, ny, nz], point_m=probe["point_m"], windows_s=probe["windows_s"],
                  count=len(square), first_Hz=float(np.sqrt(square[0])/(2*np.pi)),
                  predicted_m=means.tolist(), face_weight_sum=float(weights.sum()))
    if patch_m is not None:
        dy, dz = np.asarray(patch_m)/2
        patch = footprint([y-dy, y+dy, z-dz, z+dz], allow_partial=True)
        a, b, c, d = patch["active_m"]
        local = indicated(_mean(ny, a, b), _mean(nz, c, d))
        result["patch"] = dict(**patch, predicted_m=local.tolist(),
                               minus_point_m=(local-means).tolist())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", nargs="+", type=int, default=[1, 2])
    parser.add_argument("--axes", action="store_true")
    parser.add_argument("--patch-m", nargs=2, type=float)
    args = parser.parse_args()
    meshes = ((1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2), (2, 2, 2)) if args.axes else (
        (n, n, n) for n in args.divisions)
    for nx, ny, nz in meshes:
        row = study(nx, transverse=(ny, nz), patch_m=args.patch_m)
        print(json.dumps(row, allow_nan=False), flush=True)
