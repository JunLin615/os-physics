"""Continuous in time, piecewise constant heat on an imported linear solid."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import exprel

from . import assembly, _conductivity, _sparse


def _advance(rate, state, forcing, dt):
    """Modal endpoint and time mean including slow and stationary modes."""
    h = rate*dt
    first = exprel(-h)
    # (1 - first)/h, using the local series near the removable singularity.
    second = np.empty_like(h)
    small = abs(h) < .001
    u = h[small]
    second[small] = .5-u*(1/6-u*(1/24-u*(1/120-u/720)))
    second[~small] = (1-first[~small])/h[~small]
    return np.exp(-h)*state + first*(dt*forcing), first*state + second*(dt*forcing)


def compare(case):
    """Called after assembly validation for uniform start and constant thermostat."""
    s = case["structure"]
    x = np.asarray(s["nodes_m"])
    ids = np.asarray(s["tetrahedra"])
    materials = s["material_ids"]
    times = case["times_s"]
    cv = case["capacity_J_m3K"]
    k = _conductivity.field(case["conductivity_W_mK"], len(cv))
    H, _, lumped = assembly._conduction(x, ids, materials, k, times, cv)
    free = np.ones(len(x), bool)
    free[list(map(int, case["fixed_K"]))] = False
    if not free.any():
        raise ValueError("thermal comparison requires free nodes")
    volume = abs(np.linalg.det(x[ids[:, 1:]]-x[ids[:, :1]]))/6
    blocks = (volume*np.asarray(cv)[materials])[:, None, None]*(1+np.eye(4))/20
    consistent = _sparse.matrix(ids, blocks, len(x))
    loads = np.zeros((len(times)-1, len(x)))
    for source in case["additional_sources"].values():
        loads += np.outer(source["power_scale"], source["integrated_surface"]["nodal_power_W"])
    stiffness = H[free][:, free].toarray()

    def history(capacity):
        rate, modes = eigh(stiffness, capacity)
        state = np.zeros(len(rate))
        base = np.full(len(x), case["reference_K"], float)
        end = [base.tolist()]
        means = []
        for dt, load in zip(np.diff(times), loads):
            state, average = _advance(rate, state, modes.T @ load[free], dt)
            for coeff, records in ((state, end), (average, means)):
                row = base.copy()
                row[free] += modes @ coeff
                if not np.isfinite(row).all() or min(row) <= 0:
                    raise ValueError("nonphysical modal temperature, check mesh and forcing")
                records.append(row.tolist())
        return dict(history_K=end, interval_mean_K=means, rate_per_s=rate.tolist())

    return dict(lumped=history(np.diag(lumped[free])),
                consistent=history(consistent[free][:, free].toarray()))
