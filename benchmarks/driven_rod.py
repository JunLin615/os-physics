"""Two-end harmonic drive versus the continuum longitudinal wave, SI."""
import argparse
import json

import numpy as np

from os_physics import solve


E, RHO, AREA, B = 1e6, 1000., .01, .0002
LEFT, RIGHT = 1e-6, .5e-6j


def rod(n):
    grid = solve(dict(kind="mesh", shape=[n, 1, 1], size_m=[1., .1, .1], frame="lab"))
    x = np.array(grid["nodes_m"])[:, 0]
    fixed = [i for i in range(3*len(x)) if i % 3 or x[i//3] in (0, 1)]
    u = np.array([0 if i % 3 else LEFT if x[i//3] == 0 else RIGHT for i in fixed])
    freqs = [8., np.sqrt(E/RHO)/2]
    structure = dict(frame="lab", nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                     material_ids=[0]*len(grid["tetrahedra"]), fixed=fixed,
                     materials=[dict(E_Pa=E, nu=0., rho_kg_m3=RHO)])
    return dict(kind="support_drive", metadata=dict(source="synthetic rod"), structure=structure,
                observe=list(range(len(x))), drive_Hz=freqs, stiffness_s=B,
                prescribed_real_m=[u.real.tolist()]*2, prescribed_imag_m=[u.imag.tolist()]*2)


def compare(n):
    case = rod(n)
    x = np.array(case["structure"]["nodes_m"])[:, 0]
    result = solve(case)
    fixed = np.array(result["fixed"])
    rows = []
    for sample in result["samples"]:
        w = 2*np.pi*sample["frequency_Hz"]
        modulus = E*(1+1j*w*B)
        k = w*np.sqrt(RHO/modulus)
        ref = (LEFT*np.sin(k*(1-x)) + RIGHT*np.sin(k*x))/np.sin(k)
        force = AREA*modulus*k/np.sin(k)*np.array(
            [LEFT*np.cos(k)-RIGHT, RIGHT*np.cos(k)-LEFT])
        power = .5*np.vdot(force, 1j*w*np.array([LEFT, RIGHT])).real
        u = (np.array(sample["displacement_real_m"])[:, 0]
             + 1j*np.array(sample["displacement_imag_m"])[:, 0])
        reactions = np.array(sample["reaction_real_N"]) + 1j*np.array(sample["reaction_imag_N"])
        ends = [reactions[(fixed % 3 == 0) & (x[fixed//3] == side)].sum() for side in (0, 1)]
        rows.append(dict(n=n, drive_Hz=sample["frequency_Hz"],
                         max_error_m=float(max(abs(u-ref))),
                         end_error_N=float(max(abs(ends-force))),
                         reference_W=float(power), input_W=sample["input_W"],
                         relative_power_error=float(abs(sample["input_W"]/power-1)),
                         imbalance_W=sample["imbalance_W"]))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(rod(args.emit)))
    else:
        for n in (4, 8, 16, 32, 64):
            for row in compare(n):
                print(json.dumps(row, allow_nan=False))
