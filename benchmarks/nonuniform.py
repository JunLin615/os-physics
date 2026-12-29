"""Synthetic insulated plate with a nonuniform heater. SI units throughout."""
import json
import math
import numpy as np
from os_physics import solve

LENGTHS = (0.020, 0.010, 0.002)
K, CAPACITY, SOURCE = 8., 2e6, 1e7
END_S = 2.


def cell_mode(n):
    """Exact cell averages of cos(pi*x/Lx)*cos(pi*y/Ly), x varying fastest."""
    def average(count):
        return np.cos(np.pi * (np.arange(count) + .5) / count) * np.sinc(.5 / count)
    return np.outer(average(n), average(2*n)).ravel()


def heater(n, steps, integrator="backward_euler"):
    nx, ny = 2*n, n
    return dict(kind="thermal", metadata={"source": "synthetic cosine heater"},
                grid=dict(shape=[nx, ny, 1], frame="plate",
                          spacing_m=[LENGTHS[0]/nx, LENGTHS[1]/ny, LENGTHS[2]],
                          k_W_mK=K, capacity_J_m3K=CAPACITY,
                          generation_W_m3=(SOURCE * (1 + .8 * cell_mode(n))).tolist()),
                initial_K=[300.] * (nx*ny), times_s=np.linspace(0, END_S, steps+1).tolist(),
                integrator=integrator)


def reference(n, discrete=False):
    """Exact-in-time continuum or discrete solution, independent of solver matrices."""
    wave_numbers = [math.pi / length for length in LENGTHS[:2]]
    if discrete:
        h = LENGTHS[1] / n
        wave_numbers = [2 * math.sin(w*h/2) / h for w in wave_numbers]
    rate = K / CAPACITY * sum(w*w for w in wave_numbers)
    response = -math.expm1(-rate * END_S) / rate
    return 300 + SOURCE / CAPACITY * (END_S + .8 * response * cell_mode(n))


def measure(n, steps, integrator="backward_euler"):
    result = solve(heater(n, steps, integrator))
    temperature = np.array(result["temperature_K"])
    continuum, discrete = reference(n), reference(n, discrete=True)
    return dict(ny=n, dt_s=END_S/steps, integrator=integrator,
                space_max_K=float(np.max(abs(discrete - continuum))),
                time_max_K=float(np.max(abs(temperature - discrete))),
                combined_max_K=float(np.max(abs(temperature - continuum))),
                stored_J=sum(row["stored_J"] for row in result["intervals"]),
                residual_W=result["residual_W"])


if __name__ == "__main__":
    for n in (4, 8, 16):
        print(json.dumps(measure(n, 1, "exponential")))
    for steps in (4, 8, 16, 32, 64, 128):
        print(json.dumps(measure(8, steps)))
