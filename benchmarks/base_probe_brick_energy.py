"""Propagate Q2 assembly discrepancies to the fixed-patch displacement."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .base_probe_brick import audit
from .base_probe_sparse_patch import acceleration_drive, assemble, case


def estimate(n):
    row = audit(n)
    M, K, load, read = assemble(n)
    if (M-M.T).nnz or (K-K.T).nnz:
        raise ArithmeticError("symmetric assembled operators required")
    data = case([2, 1, 1], "")
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    times = np.array(drive["times_s"])
    a = np.array(drive["support_m_s2"])
    alpha, beta = data["mass_per_s"], data["stiffness_s"]
    if np.any(a[0]) or min(alpha, beta) < 0:
        raise ValueError("zero initial acceleration and passive damping required")
    duration = times[-1]-times[0]
    norm = np.linalg.norm
    # For symmetric errors the maximum absolute row sum bounds the 2-norm.
    dm = row["mass_kg"]["row_norm"]
    dk = row["stiffness_N_m"]["row_norm"]
    df = np.sqrt(load.size)*row["load_kg"]["max_abs"]
    dr = np.sqrt(len(read))*row["readout"]["max_abs"]
    # The smallest eigenvalue of the 1D unit mass stencil exceeds 2/30.
    floor = 1200*(.1/(15*n))**3
    if floor <= dm:
        raise ArithmeticError("mass positivity unresolved")
    # For a prescribed rigid acceleration, the free force dual norm
    # is at most sqrt(total mass) times acceleration by Cauchy-Schwarz.
    magnitude = norm(a, axis=1)
    pulse = .5*np.diff(times) @ (magnitude[1:]+magnitude[:-1])
    variation = norm(np.diff(a, axis=0), axis=1).sum()
    v = np.sqrt(2.4/floor)*pulse
    acc = np.sqrt(2.4/floor)*variation
    x = duration*v
    scale = 1/np.sqrt(floor-dm)
    compliance = np.sqrt(read @ splu(K).solve(read))
    factor = scale*compliance
    terms = dict(load_m=factor*df*pulse, readout_m=dr*x,
                 mass_m=factor*dm*duration*(acc+alpha*v),
                 stiffness_m=factor*dk*duration*(x/2+beta*v))
    total = sum(terms.values())
    if not np.isfinite(total):
        raise ArithmeticError("nonfinite assembly estimate")
    return dict(n=n, entries=row, total_m=float(total), terms=terms)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[1, 2, 3, 4])
    for n in p.parse_args().n:
        print(json.dumps(estimate(n), allow_nan=False))
