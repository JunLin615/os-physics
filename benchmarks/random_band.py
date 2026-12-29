"""Independent six-coordinate spring example and covariance quadrature."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigvalsh

from os_physics import solve


def reference(low, high):
    # Unit right tetrahedron. Coordinates z0 z1 z2 x3 y3 z3.
    # Integrated axial and shear stiffnesses are 240 and 80 kN/m.
    strain = np.array([[-1, 0, 0, 0, 0, 1], [-1, 1, 0, 1, 0, 0], [-1, 0, 1, 0, 1, 0]])
    k = strain.T @ np.diag([240000, 80000, 80000]) @ strain
    m = np.eye(6)*20
    z = [0, 1, 2, 5]
    m[np.ix_(z, z)] = 10*(1+np.eye(4))
    bed = np.diag([500000]*3+[0]*3)
    modes = np.sqrt(eigvalsh(k+bed, m))/(2*np.pi)

    def integrand(f):
        iw = 2j*np.pi*f
        base = np.zeros((6, 2), complex)
        base[[0, 2], 0] = 1e-7
        base[1] = np.array([-.8j, .6])*1e-7*np.exp(-iw*.003)
        u = np.linalg.solve(k*(1+.0002*iw)+bed+iw**2*m, bed @ base)
        a = np.expm1(iw*.005)/(iw*.005)
        angle = a*(u[0]-np.exp(iw*np.array([0, .012]))[:, None]*u[1])
        return (angle @ angle.conj().T).real*1e12  # square microradians

    points = modes[(modes > low) & (modes < high)]
    cov, err, info = quad_vec(integrand, low, high, points=points,
                              epsrel=1e-9, full_output=True)
    if not info.success:
        raise RuntimeError(info.message)
    return dict(natural_Hz=modes.tolist(), covariance_urad2=cov.tolist(),
                rms_urad=np.sqrt(cov.diagonal()).tolist(), quadrature_estimate_urad2=err)


def model(subdivisions):
    case = json.loads((Path(__file__).resolve().parents[1]/"examples/support_random.json").read_text())
    case["cross_spectrum"]["subdivisions"] = subdivisions
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--subdivisions", type=int, default=256)
    parser.add_argument("--emit", action="store_true")
    options = parser.parse_args()
    case = model(options.subdivisions)
    if options.emit:
        print(json.dumps(case))
    else:
        target = reference(8, 16)
        print(json.dumps(dict(band_Hz=[8, 16], **target)))
        for level in solve(case)["quadrature"]:
            diff = np.array(level["linear_covariance_rad2"])*1e12-target["covariance_urad2"]
            print(json.dumps(dict(samples=level["samples"], max_step_Hz=level["max_step_Hz"],
                                  rms_urad=(np.array(level["linear_rms_rad"])*1e6).tolist(),
                                  covariance_error_urad2=diff.tolist())))
        for band in ([4, 16], [8, 32], [4, 32]):
            print(json.dumps(dict(band_Hz=band, **reference(*band))))
