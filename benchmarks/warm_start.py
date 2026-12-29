"""Synthetic relaxation of a half sine with one insulated end."""
import json
import sys
import numpy as np
from named_pulse import coupon
from os_physics import solve


def cooling(n, steps):
    model = coupon(1, 1)
    for part in model["parts"].values():
        part["shape"] = [n, 2, 2]
    thermal = model["thermal"]
    del thermal["conductivity_law"]
    x = np.linspace(0, .02, 129)
    field = dict(frame="bench", axes_m=dict(x=x.tolist()),
                 values_K=(300+10*np.sin(np.pi*x/.04)).tolist())
    thermal.update(initial_K=field, conductivity_W_mK=dict(A=10, B=10),
                   capacity_J_m3K=dict(A=1e6, B=1e6), power_scale=[0]*steps,
                   times_s=np.linspace(0, 10, steps+1).tolist(), pose_indices=[0, steps])
    return model


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(json.dumps(cooling(4, 32)))
    else:
        exact = 300+10*np.exp(-1e-5*(np.pi/.04)**2*10)
        for n, steps in [(1, 32), (4, 32), (8, 32), (8, 128)]:
            fields = solve(cooling(n, steps))["fields"]
            tip = fields["thermometers"]["offset"]["history_K"][-1]
            initial_J = np.dot(fields["capacity_J_K"], np.array(fields["history_K"][0])-300)
            print(json.dumps(dict(n=n, steps=steps, error_K=tip-exact,
                                  initial_error_J=initial_J-40/np.pi)))
