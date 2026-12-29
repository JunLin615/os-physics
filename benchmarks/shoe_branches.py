"""Implicit roots of a synthetic coupon beside a warmer unilateral shoe."""
import json

import numpy as np

from os_physics import solve
if __package__:
    from .stop_bath import case
else:
    from stop_bath import case


def model(steps, initial_Pa, *, divisions=1):
    data = case()["model"]
    data["parts"]["bar"]["shape"] = [divisions]*3
    data["order"] = 1
    data["anchors"]["right"]["stop"].update(normal=[1, 0, 0], gap_m=2e-6, clip_P1=True)
    data["thermal"]["fixed_K"]["right"] = 300.
    request = solve(data)["case"]
    n = len(request["structure"]["nodes_m"])
    request.update(times_s=np.linspace(0., 1., steps+1).tolist(), initial_K=[300.]*n,
                   fixed_K={}, isothermal_groups=[list(range(n))], capacity_J_m3K=[1e6],
                   stop_feedback=dict(stop=0, source="synthetic warm shoe", initial_Pa=initial_Pa,
                                      bath_K=320., background_W_m2K=0., slope_W_m2K_Pa=.01,
                                      relaxation=1., max_iterations=100, reversible_tolerance_W=1e-10))
    return request


def roots(dt):
    # End force a*(rise-5) when engaged. Axial compressive stress = -F/area.
    a = .4e-6/(1/5e8+1/3.5e8)
    b = np.polynomial.Polynomial([5., -1.])
    c = np.polynomial.Polynomial([.2*dt+.4e-6*300, -.01*dt+.2e-6])
    residual = a*b*c+np.polynomial.Polynomial([0., 2.])
    return [(0., 0.)]+[(float(t.real), float(a*(t.real-5)/1e-4)) for t in residual.roots()
                        if t.imag == 0 and 5 < t.real <= 20]


def compare(steps):
    branches = roots(1/steps)
    trials = []
    for _, pressure in branches+[(None, 2e6), (None, 15e6)]:
        try:
            fields = solve(model(steps, pressure))
            rows = [r["stop_feedback"] for r in fields["intervals"]]
            trials.append(dict(initial_Pa=pressure, first_K=fields["history_K"][1][0],
                               final_K=fields["temperature_K"][0],
                               iterations=[len(r["trace_Pa"]) for r in rows]))
        except RuntimeError as exc:
            trials.append(dict(initial_Pa=pressure, unresolved=str(exc)))
    return dict(steps=steps, first_roots_K=[300+t for t, _ in branches], trials=trials)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    if args.restart:
        print(json.dumps(dict(model=model(1, 0.), initial_Pa=[0., 15e6],
                              restart=dict(depth=2, spread_K=1e-6, spread_N=1e-4))))
        raise SystemExit
    if args.emit:
        print(json.dumps(dict(model=model(1, 0.), initial_Pa=[0., 2e6])))
        raise SystemExit
    for n in (1, 2, 4):
        print(json.dumps(compare(n)))
