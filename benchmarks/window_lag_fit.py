"""Calibrate against one ramp and hold out a faster reversed ramp."""
import argparse
import json
import math

from os_physics import solve
if __package__:
    from .named_pulse import coupon
else:
    from named_pulse import coupon


def response(t, tau):
    # Ramp response primitive, in seconds squared, at unit slope.
    return .5*t*t-tau*t+tau*tau*(1-math.exp(-t/tau))


def study(fraction=0.):
    if not 0 <= fraction <= 1:
        raise ValueError("slow fraction must lie in [0, 1]")
    experiments = []
    for held, slope, duration in [(False, 1., 10.), (True, -4., 2.)]:
        data = coupon(1, 1)
        thermal = data["thermal"]
        thermal.update(times_s=[0., duration/2, duration], power_scale=[0., 0.])
        thermal["thermometers"]["offset"]["readout"] = dict(
            source="synthetic single-pole fit", tau_s=1., windows_s=[[duration/2, duration]])
        model = solve(data)["case"]
        model["fixed_K"] = {str(i): [300+slope*t for t in model["times_s"]]
                            for i in range(len(model["structure"]["nodes_m"]))}

        def mean(tau):
            return 300+slope*(response(duration, tau)-response(duration/2, tau))/(duration/2)

        value = (1-fraction)*mean(2.)+fraction*mean(8.)
        experiments.append(dict(name="cool" if held else "warm", holdout=held, model=model,
            bindings={"thermometers/offset/readout/tau_s": "lag"},
            observations=[dict(path="thermometers/offset/readout/windows/0/mean_K",
                               value=value, sigma=.02)]))
    return dict(source=f"synthetic parallel 2 and 8 s probes, slow fraction {fraction}",
                initial=dict(lag=1.), experiments=experiments)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fraction", type=float, default=0.)
    print(json.dumps(study(parser.parse_args().fraction)))
