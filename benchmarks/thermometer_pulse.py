"""Hold out a switched heat pulse and separate mesh, time and fit errors."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics import assembly, solve, identify

if __package__:
    from .thermometry import SAVED, fit_case, BATH, K
else:
    from thermometry import SAVED, fit_case, BATH, K


LENGTH = 40e-9
CAPACITY = 2e6
ON = 1e-9


def continuum(packet, times, modes=4096):
    """Mixed Dirichlet/Neumann slab series for the two uniform half layers."""
    lower, upper = packet["result"]["volume"]["density_W_m3"]
    j = np.arange(modes)
    beta = (j+.5)*np.pi/LENGTH
    integral = (lower + (upper-lower)*np.cos(beta*LENGTH/2))/beta
    amplitude = 2/LENGTH * integral * (-1.)**j / (K*beta**2)
    decay = K*beta**2/CAPACITY
    return np.array([BATH + amplitude @ (-np.expm1(-decay*min(t, ON))
                                         * np.exp(-decay*max(t-ON, 0))) for t in times])


def semidiscrete(case, report, times):
    """Exact evolution of the same lumped P1 model using all generalized modes."""
    s = case["structure"]
    x = np.array(s["nodes_m"])
    matrix, _, capacity = assembly._conduction(
        x, np.array(s["tetrahedra"]), s["material_ids"], np.array([K]), times, [CAPACITY])
    free = np.array([str(i) not in case["fixed_K"] for i in range(len(x))])
    rates, modes = eigh(matrix[free][:, free].toarray(), np.diag(capacity[free]))
    sensor = report["thermometers"]["corner"]
    weights = np.zeros(len(x))
    weights[sensor["indices"]] = sensor["weights"]
    source = np.asarray(report["projection"]["nodal_power_W"])
    response = (weights[free] @ modes) * (modes.T @ source[free]) / rates
    return np.array([BATH + response @ (-np.expm1(-rates*min(t, ON))
                                        * np.exp(-rates*max(t-ON, 0))) for t in times])


def pulse(packet, layers, steps):
    if steps <= 0:
        raise ValueError("positive steps per phase required")
    case = fit_case(packet, layers)["experiments"][1]["model"]
    sizes = np.linspace(0., ON, steps+1)
    case.update(times_s=np.r_[sizes, ON+sizes[1:]].tolist(),
                power_scale=[1.]*steps+[0.]*steps,
                initial_K=[BATH]*len(case["structure"]["nodes_m"]),
                capacity_J_m3K=[CAPACITY])
    return case


def compare(packet, layers, steps):
    study = fit_case(packet, layers)
    # Fit only the original steady corner. Neither pulse endpoint enters the fit.
    study["experiments"].pop()
    estimate = identify.solve(**study)["estimates"][0]
    case = pulse(packet, layers, steps)
    report = solve(case)
    times = [ON, 2*ON]
    exact = continuum(packet, times)
    spatial = semidiscrete(case, report, times)

    def readings(r):
        return np.array(r["thermometers"]["corner"]["history_K"])[[steps, 2*steps]]

    discrete = readings(report)
    fitted = readings(solve(dict(case, conductivity_W_mK=[estimate])))
    return dict(layers=layers, steps_per_phase=steps, estimate_W_mK=estimate,
                reference_K=exact.tolist(), mesh_K=(spatial-exact).tolist(),
                time_K=(discrete-spatial).tolist(), fit_K=(fitted-discrete).tolist(),
                total_K=(fitted-exact).tolist(), max_imbalance_J=max(
                    abs(row["imbalance_J"]) for row in report["intervals"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=2, metavar=("LAYERS", "STEPS"))
    args = parser.parse_args()
    packet = json.loads(SAVED.read_text().splitlines()[0])
    if args.emit:
        print(json.dumps(pulse(packet, *args.emit)))
    else:
        for layers, steps in [(3, 16), (3, 64), (6, 64), (12, 64)]:
            print(json.dumps(compare(packet, layers, steps)))
