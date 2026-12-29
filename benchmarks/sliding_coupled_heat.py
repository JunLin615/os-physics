"""Synthetic clamp: continuous heat deposition versus interval means."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve


def case(n):
    data = json.loads((Path(__file__).parents[1]/"examples/sliding_coupled.json").read_text())
    t = np.linspace(0., 3., 3*n+1)
    for name in ("a_m", "b_m", "closure_m"):
        data[name] = np.array([np.interp(t, data["times_s"], y)
                               for y in np.array(data[name]).T]).T.tolist()
    data["times_s"] = t.tolist()
    return data


def reference(rtol):
    # Solve in K above 300. All capacities = .01 J/K. Contact G = .01 W/K.
    # No heating or temperature differences during the first second.
    rise = np.zeros(4)
    snapshots = []
    for start, stop in ((1, 1+4/9), (1+4/9, 1+2/3), (1+2/3, 2), (2, 3)):
        def rhs(t, y):
            # At 3 mm/s, the 4/3 N elastic increment takes 4/9 s.
            # Sliding then generates (1/3 N)(3 mm/s) until the clamp lifts.
            # During release the slip rate is 4/3 mm/s, F=(3-t)/3 N.
            if start >= 2:
                power = (3-t)*.004/9
            else:
                power = 0. if start == 1 else .001
            x_mm = min(1+3*(t-1), 4.)
            weights = np.maximum(0., 1-np.abs(np.array([0., 3., 6.])-x_mm)/3)
            flow = .01*weights*(y[0]-y[1:])
            return np.r_[.3*power-flow.sum(), .7*power*weights+flow]/.01

        ode = solve_ivp(rhs, (start, stop), rise, method="DOP853", rtol=rtol, atol=rtol*1e-3)
        if not ode.success:
            raise RuntimeError(ode.message)
        rise = ode.y[:, -1]
        if stop in (2, 3):
            snapshots.append(rise)
    return np.array(snapshots)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, help="emit case with this many steps per second")
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit <= 0:
            parser.error("positive step count required")
        print(json.dumps(case(args.emit)))
    else:
        ref = reference(1e-12)
        np.testing.assert_allclose(.01*ref.sum(axis=1), [.005/9, .007/9], atol=1e-15, rtol=0)
        print("reference mK [A, B0, B1, B2] at 2 and 3 s", ref*1000)
        print("max reference change K", np.max(abs(reference(1e-8)-ref)))
        print("steps/s  B2-B0 error at 2s (mK)  max snapshot error (mK)  balance (J)")
        for n in (1, 3, 9, 27, 81, 243):
            result = solve(case(n))
            rise = np.array(result["thermal"]["history_K"])[[2*n, 3*n]]-300
            error = 1000*(rise-ref)
            print(n, error[0, 3]-error[0, 1], np.max(abs(error)), result["energy"]["total"]["imbalance_J"])
