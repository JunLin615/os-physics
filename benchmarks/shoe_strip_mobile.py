"""Moving bath on the heated face of a laterally insulated half-space."""
import json
import math

import numpy as np

from os_physics.contact_heat import _positive
from .shoe_strip_balance import stroke
from .shoe_strip_pulse import pulse
from .shoe_strip_window import _kernel


def _basis(q, yz):
    # Orthonormal with respect to normalized face area.
    return (
        np.cos(yz[:, :1]*q[:, 0])*np.cos(yz[:, 1:]*q[:, 1])*np.sqrt(2.)**(q > 0).sum(axis=1))


def _bath(q, yz, faces, p, order, slope):
    t, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((t+1)/2, (t+1)/2)
    N = np.column_stack((1-u.ravel(), (u*(1-v)).ravel(), (u*v).ravel()))
    weights = (u*np.outer(w, w)/4).ravel()
    B = np.zeros((len(q), len(q)))
    for face in faces:
        det = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        for cut in _positive(p[face]):
            shape = N @ cut
            sample = _basis(q, shape @ yz[face])
            local = slope*weights*np.maximum(shape @ p[face], 0.)
            B += (det*abs(np.linalg.det(cut))/.01**2)*((sample.T*local) @ sample)
    return B


def _advance(q, power, baths, width_m):
    # Constant net flux in each bin. Compute exact bin-average
    # temperature for this ansatz via second differences of the primitive.
    bins = len(power)
    dt = .001/bins
    h, primitive = _kernel(np.linalg.norm(q, axis=1), np.arange(bins+1)*dt)
    kernel = np.diff(primitive, n=2, axis=1)/(10*dt)
    local = primitive[:, 1]/(10*dt)
    net = np.zeros_like(power)
    mean = np.zeros_like(power)
    for j, B in enumerate(baths):
        prior = (kernel[:, :j].T*net[:j][::-1]).sum(axis=0)
        net[j] = np.linalg.solve(np.eye(len(q))+B*local, power[j]-B @ prior)
        mean[j] = prior+local*net[j]
    window = np.sinc(q[:, 0]*width_m/math.pi)*(q[:, 1] == 0)
    window[1:] *= math.sqrt(2)
    final = (np.diff(h, axis=1).T*net[::-1]).sum(axis=0)/10
    return dict(end_K=float(window @ final), exposure_K=float(window @ mean.mean(axis=0)),
                bath_J=float((power[:, 0]-net[:, 0]).sum()*.01**2*dt))


def _setup(bins, level, ny, nz, order, slope, width_m):
    if (any(type(v) is not int or v < 0 for v in (level, ny, nz))
            or any(type(v) is not int or v < 1 for v in (bins, order))
            or not 0 <= slope < math.inf or not 0 < width_m <= .01):
        raise ValueError("check bins, levels, quadrature, slope and strip width")
    rows = stroke([0., -.04e-6, .12e-6], 1, 1, entry=True, ramp=True,
                  rock_rad=[-2e-5, 2e-5, -2e-5])
    q = np.indices((ny+1, nz+1)).reshape(2, -1).T*math.pi/.01
    energy = np.zeros((bins, len(q)))

    def sample(yz, heat):
        energy[:] += np.outer(heat, _basis(q, yz[None])[0])

    pulse(rows, bins, level, sample=sample)
    p = np.linspace(rows[-2]["signed_Pa"], rows[-1]["signed_Pa"], bins+1)
    yz, faces = np.array(rows[0]["yz_m"]), np.array(rows[0]["local_faces"])
    power = energy*(bins/.001/.01**2)
    meta = dict(bins=bins, level=level, ny=ny, nz=nz, order=order, slope_W_KN=slope,
                width_m=width_m, pair_exceeded=any(r["pair_exceeded"] for r in rows),
                energy_J=float(energy[:, 0].sum()))
    return meta, q, yz, faces, p, power


def compare(bins=4, level=1, ny=16, nz=4, order=16, slope=.01, width_m=.001):
    meta, q, yz, faces, p, power = _setup(bins, level, ny, nz, order, slope, width_m)
    baths = [_bath(q, yz, faces, mid, order, slope) for mid in (p[1:]+p[:-1])/2]
    return dict(meta,
                conductance_W_K=[float(B[0, 0]*.01**2) for B in baths],
                binned=_advance(q, power, baths, width_m),
                uniform=_advance(q, np.broadcast_to(power.mean(axis=0), power.shape),
                                 baths, width_m))


if __name__ == "__main__":
    for n, y, z, k in ((4, 16, 4, 16), (8, 16, 4, 16), (8, 16, 4, 32),
                       (8, 32, 4, 32), (8, 32, 8, 32)):
        print(json.dumps(compare(n, 1, y, z, k), allow_nan=False))
