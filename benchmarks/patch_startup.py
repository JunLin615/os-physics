"""Graded P2 support driven by a finite pulse with torsion and translation."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .graded_modes import case
else:
    from graded_modes import case


def startup(count):
    model = case()
    del model["audit_modes"]
    translation, twist = model.pop("cross_spectrum")["inputs"]
    t = np.linspace(0., 1/512, count+1)

    def pulse(x):
        return np.where((x >= 0) & (x <= 1), np.sin(2*np.pi*x), 0.)

    base = np.outer(pulse(t*1024), translation["pattern"])
    base += .5*np.outer(pulse((t-1/8192)*1024), twist["pattern"])
    model["transient"] = dict(times_s=t.tolist(), support_m_s2=base.tolist())
    model["exposure"]["windows_s"] = [[.001, .0012]*2]
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(startup(64)))
    else:
        for count in (32, 64, 128):
            history = solve(startup(count))["history"]
            print(json.dumps(dict(steps=count, exposure=history["exposures"][0],
                                  work_J=history["work_J"][-1],
                                  max_imbalance_J=max(map(abs, history["imbalance_J"])))))
