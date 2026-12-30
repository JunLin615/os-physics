"""Re-equilibrate a synthetic two-ray coated gauge with live optical calls."""
import argparse
import json

import mpmath as mp
import numpy as np
from scipy.optimize import root

from os_physics.feedback import iterate
from .feedback_gauge import inputs


def power(ray, stack, delta, dn, dk, expansion=None):
    """Characteristic matrix on tangential E,H. Vacuum incidence, real exit."""
    with mp.workdps(45):
        s = mp.sin(mp.radians(ray["angle_deg"]))
        def admittance(n):
            z = mp.sqrt(n*n-s*s)
            return z if ray["polarization"] == "s" else n*n/z
        a, b = admittance(1), admittance(mp.mpf(stack["substrate_n"]))
        M = mp.eye(2)
        slopes = [0.]*len(dn) if expansion is None else expansion
        for layer, x, y, alpha in zip(stack["layers"], dn, dk, slopes, strict=True):
            n = mp.mpc(*layer["n"])+mp.mpf(delta)*mp.mpc(x, y)
            z, q = mp.sqrt(n*n-s*s), admittance(n)
            thickness = layer["thickness_nm"]*(1+mp.mpf(delta)*alpha)
            phase = 2*mp.pi*z*thickness/ray["wavelength_nm"]
            c, d = mp.cos(phase), -1j*mp.sin(phase)
            M = M*mp.matrix([[c, d/q], [q*d, c]])
        E, H = M*mp.matrix([1, b])
        r, t = (a*E-H)/(a*E+H), 2*a/(a*E+H)
        R, T = abs(r)**2, b/a*abs(t)**2
        return np.array([float(f*ray["power_W"]) for f in (R, T, 1-R-T)])


def setup(angle, layers):
    if layers not in (1, 2) or not 0 <= angle < 90:
        raise ValueError("choose one or two layers and incidence in [0, 90)")
    case, beam, law = inputs()
    for ray in beam["rays"]:
        ray["angle_deg"] = angle
    if layers == 2:
        beam["stack"]["layers"].insert(0, dict(n=[1.42, .015], thickness_nm=105))
        law["dn_per_K"].insert(0, -2e-4)
        law["dk_per_K"].insert(0, .0001)
    return case, beam, law


def reference(beam, law):
    def residual(d):
        q0, q1 = [power(r, beam["stack"], t, law["dn_per_K"], law["dk_per_K"],
                        law.get("thickness_expansion_per_K"))[2]
                  for r, t in zip(beam["rays"], d, strict=True)]
        # Each axis of this right tetrahedron conducts k L / 6 = 1/60 W/K.
        return d-60*np.array([q0+q1, q0+2*q1])
    sol = root(residual, np.zeros(2), tol=1e-11)
    if not sol.success or max(abs(sol.fun)) > 1e-9:
        raise RuntimeError("independent temperature root unresolved")
    if not all(law["range_K"][0] <= t <= law["range_K"][1] for t in 300+sol.x):
        raise ValueError("independent root outside material range")
    return 300+sol.x


def compare(angle, layers, optical, *, expand=False):
    case, beam, law = setup(angle, layers)
    if expand:
        law["thickness_expansion_per_K"] = [3e-5, 1e-5][-layers:]
    data = iterate(case, beam, optical, **law)
    T = np.asarray(data["surface"]["temperature_K"])
    independent = reference(beam, law)
    errors = []
    for ray, t, calc in zip(beam["rays"], data["optical_temperature_K"],
                            data["calculations"], strict=True):
        watts = power(ray, beam["stack"], t-300, law["dn_per_K"], law["dk_per_K"],
                      law.get("thickness_expansion_per_K"))
        band = calc["result"]["bands"][ray["band"]]
        errors.append(watts-[band[k+"_W"] for k in ("reflected", "transmitted", "absorbed")])
    return dict(angle_deg=angle, layers=layers, expand=expand, trace=data["trace"], temperature_K=T.tolist(),
                nodal_K=data["assembly"]["temperature_K"], displacement_m=data["surface"]["displacement_m"],
                independent_K=independent.tolist(), max_difference_K=float(max(abs(T-independent))),
                independent_minus_live_RTA_W=np.array(errors).tolist())


if __name__ == "__main__":
    from os_photonics import solve
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", type=float, nargs="+", default=[0., 45., 70.])
    parser.add_argument("--expand", action="store_true")
    args = parser.parse_args()
    for angle in args.angles:
        for layers in (1, 2):
            try:
                row = compare(angle, layers, solve, expand=args.expand)
            except (RuntimeError, ValueError) as exc:
                row = dict(angle_deg=angle, layers=layers, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False), flush=True)
