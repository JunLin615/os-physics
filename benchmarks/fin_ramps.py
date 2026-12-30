"""Timing and thermal loading contrasts for continuous thermometer drift."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.fin_switch import fit
from os_physics import solve
from os_physics.fin_switch import ramp_response, window_response


def integrate(f, windows, knots, settings, amplitude):
    """Independent real ODE and exposure integral with a periodic initial state."""
    omega = 2j*np.pi*f
    gains, times = zip(*settings)
    events = sorted(set(knots + [t for window in windows for t in window]))
    start = events[0]
    value = (amplitude*np.exp(omega*start)*gains[0]/(1+omega*times[0])).real
    area = {start: 0.}

    def rhs(t, state):
        drive = (amplitude*np.exp(omega*t)).real
        gain = np.interp(t, knots, gains)
        tau = np.interp(t, knots, times)
        return [(gain*drive-state[0])/tau, state[0]]

    for end in events[1:]:
        sol = solve_ivp(rhs, (start, end), [value, 0.], method="DOP853",
                        rtol=1e-12, atol=1e-14)
        if not sol.success:
            raise ArithmeticError(sol.message)
        value, increment = sol.y[:, -1]
        area[end] = area[start] + increment
        start = end
    return np.array([(area[b]-area[a])/(b-a) for a,b in windows])


def compare():
    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    frequencies = [run["frequency_Hz"] for run in model["runs"]]
    thermal = {}
    for name in ("loaded", "static_lead", "no_lead"):
        rod = deepcopy(model["loaded_cover"]["rod"])
        if name != "loaded":
            rod["probes"][0]["lead_capacity_J_K"] = 0.
        if name == "no_lead":
            rod["probes"][0]["lead_W_K"] = 0.
        result = solve(dict(rod, kind="fin_impedance", frequency_Hz=frequencies))
        thermal[name] = (np.array(result["real_K_W"]) + 1j*np.array(result["imag_K_W"]))[:, 2:, 0]

    reports = []
    counts = (8, 32, 128, 512)
    for i, run in enumerate(model["runs"]):
        f = frequencies[i]
        centres = [sum(run["span"][k][:2])/2 for k in (0, 2)]
        knots = [t+offset for t in centres for offset in (-2., 2.)]
        d = .75*(i+1)/2
        target, mask, window_log = [], [], []
        models = {f"ramp_{n}": [] for n in counts}
        models.update({key: [] for key in ("early", "late", "step", "static_lead", "no_lead")})
        for key, j in (("span", 1), ("bead", 0)):
            port = thermal["loaded"][i, j]
            rate, delay = (1., 0.) if j else (1.00002, .12)
            windows = [(a*rate-delay, b*rate-delay) for a,b,*_ in run[key]]
            settings = [(1.02+.04*u, 1.2+.6*u) if j else (1., .3-.2*u)
                        for u in (0., d, d, -d)]
            target.extend(integrate(f, windows, knots, settings, .0005*port))
            for count in counts:
                response = np.array(ramp_response(f, windows, knots, settings, count))
                models[f"ramp_{count}"].extend(port*response)
            for name in ("static_lead", "no_lead"):
                models[name].extend(thermal[name][i, j]*response)
            for name, delta in (("early", -.5), ("late", .5)):
                moved = [t+delta for t in knots]
                models[name].extend(port*np.array(ramp_response(f, windows, moved, settings, counts[-1])))
            models["step"].extend(port*np.array(window_response(
                f, windows, centres, [settings[0], settings[1], settings[-1]])))
            mask.extend([j]*len(windows))
            window_log.extend(windows)
        fits = {}
        for name, response in models.items():
            z = np.array(response)
            fits[name] = fit(z, np.array(target), np.array(mask))
            for channel, j in (("span", 1), ("bead", 0)):
                errors = np.abs(np.array(target)-.0005*z.real)
                fits[name][channel+"_max_uK"] = float(1e6*max(errors[np.array(mask)==j]))
        reports.append(dict(frequency_Hz=f, knots_s=knots, span_then_bead_s=window_log,
                            target_ac_K=target, fits=fits))
    return reports


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
