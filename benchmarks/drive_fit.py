"""Synthetic compliant rod, independent longitudinal-wave observations in SI."""
import argparse
import json

import numpy as np

if __package__:
    from .driven_rod import rod, AREA, E, RHO, LEFT, RIGHT, B
else:
    from driven_rod import rod, AREA, E, RHO, LEFT, RIGHT, B

STIFFNESS = 2e4
DELAY = .003


def reference(hz, x):
    w = 2*np.pi*hz
    ea = AREA*E*(1+1j*w*B)
    k = w*np.sqrt(RHO*AREA/ea)
    # u = a cos(kx) + c sin(kx), -EA u'(0) = K (L - a).
    right = RIGHT*np.exp(-1j*w*DELAY)
    a = (right*ea*k + STIFFNESS*LEFT*np.sin(k))/(ea*k*np.cos(k)+STIFFNESS*np.sin(k))
    c = STIFFNESS*(a-LEFT)/(ea*k)
    return a*np.cos(k*x) + c*np.sin(k*x)


def study(n=8, single=False):
    if n < 2 or n % 2:
        raise ValueError("need even n >= 2 to observe midspan")
    model = rod(n)
    x = np.array(model["structure"]["nodes_m"])[:, 0]
    ends = [(3*np.flatnonzero(x == side)).tolist() for side in (0, 1)]
    # The diagonal vertices belong to both triangles of the end face.
    model.update(observe=[0, n//2],
                 springs=[dict(dofs=ends[0], weights=[1/3, 1/6, 1/6, 1/3],
                               stiffness_N_m=STIFFNESS)],
                 delays=[dict(dofs=ends[1], delay_s=DELAY)])
    experiments = []
    for held, freqs in [(False, [7.] if single else [4., 9.]), (True, [11., 13.])]:
        run = dict(model, drive_Hz=freqs)
        for field in ("prescribed_real_m", "prescribed_imag_m"):
            run[field] = [row.copy() for row in model[field][:len(freqs)]]
        rows = []
        for i, hz in enumerate(freqs):
            for j, pos in enumerate([0., .5]):
                if single and not held and j == 0:
                    continue
                value = reference(hz, pos)
                for part in ("real", "imag"):
                    rows.append(dict(path=f"samples/{i}/displacement_{part}_m/{j}/0",
                                     value=float(getattr(value, part)), sigma=1e-9))
        experiments.append(dict(name="check" if held else "fit", model=run, holdout=held,
                                bindings={"springs/0/stiffness_N_m": "spring",
                                          "stiffness_s": "damping", "delays/0/delay_s": "lag"},
                                observations=rows))
    return dict(source="Synthetic continuum rod without noise, assumed independent 1 nm scales",
                initial=dict(spring=18000., damping=.00025, lag=.0025),
                experiments=experiments, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--segments", type=int, default=8)
    parser.add_argument("--single", action="store_true")
    args = parser.parse_args()
    print(json.dumps(study(args.segments, args.single), allow_nan=False))
