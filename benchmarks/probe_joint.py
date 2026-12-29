"""Synthetic coupon pulses. Generate observations independently of thermal.solve."""
import argparse
import json

from scipy.integrate import solve_ivp
from os_physics.identify import solve


def reference(coupon, power, duration, coast, leak, bath):
    state = [300., 300.]
    readings = []
    for watts, seconds in ((power, duration), (0., coast)):
        def rhs(t, y):
            flux = .2*(y[0]-y[1])
            return [(watts-flux)/coupon, (flux-leak*(y[1]-bath))/.4]

        run = solve_ivp(rhs, (0, seconds), state, method="DOP853", rtol=1e-12, atol=1e-12)
        if not run.success:
            raise RuntimeError(run.message)
        state = run.y[:, -1]
        readings.append(float(state[1]))
    return readings


def study(leak=.01, fit_leak=True):
    bindings = {"capacity_J_K/1": "C", "links/0/2": "G"}
    initial = dict(C=.3, G=.15)
    if fit_leak:
        bindings["convection/0/1"] = "lead"
        initial["lead"] = .005
    experiments = []
    for label, coupon, watts, pulse, coast, bath in [
            ("light", 2., 2.6, 10., 4., 300.),
            ("heavy", 4., 2.6, 10., 4., 300.),
            ("cold lead", 3., 4., 7., 8., 295.)]:
        values = reference(coupon, watts, pulse, coast, leak, bath)
        model = dict(kind="thermal", capacity_J_K=[coupon, .3], links=[[0, 1, .15]],
                     convection=[[1, .005, bath]] if fit_leak else [],
                     initial_K=[300., 300.], power_W=[0., 0.], times_s=[0., pulse, pulse+coast],
                     extra_power_W=[[watts, 0.], [0., 0.]], integrator="exponential")
        experiments.append(dict(name=label, model=model, bindings=bindings.copy(),
                                holdout=label == "cold lead", observations=[
                                    dict(path=f"history_K/{i}/1", value=v, sigma=.02)
                                    for i, v in enumerate(values, 1)]))
    return dict(source=f"Synthetic DOP853, lead {leak} W/K, assumed independent 20 mK, no draws",
                initial=initial, experiments=experiments)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(study()))
    else:
        for case in [study(0., False), study(.01, False), study()]:
            result = solve(**case)
            print(json.dumps(dict(parameters=result["parameters"], estimates=result["estimates"],
                                  std=result["std"], chi_square=result["chi_square"],
                                  holdout_K=[r["error"] for r in result["holdout"]])))
