"""Synthetic piecewise linear pulse on the sparse sweep cantilever."""
import json
import numpy as np
from sparse_sweep import cantilever
from os_physics.base_response import sparse_history


def pulse(increments):
    case = cantilever()
    del case["drive_Hz"]
    t = np.linspace(0, 1/256, 4*increments+1)
    base = np.zeros((len(t), 3))
    base[:,2] = np.maximum(0., 1 - np.abs(1024*t - 1))
    return dict(case, times_s=t.tolist(), base_m_s2=base.tolist())


if __name__ == "__main__":
    for n in [8, 16, 32]:
        r = sparse_history(**pulse(n))
        print(json.dumps(dict(dt_s=r["times_s"][1], free=r["free_dofs"],
                              factors=r["step_factorizations"], residual_N=max(r["max_residual_N"]),
                              imbalance_J=max(map(abs, r["imbalance_J"])),
                              peak_m=float(np.max(np.abs(np.array(r["relative_m"])[:,0,2]))))))
