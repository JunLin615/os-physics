"""Compare passive thermometers on a pulsed bonded coupon."""
import json
import sys

from os_physics import solve
if __package__:
    from .named_pulse import coupon
else:
    from named_pulse import coupon


def model(n=2, steps=16):
    data = coupon(n, steps)
    sensors = data["thermal"]["thermometers"]
    for name, tau in (("ideal", 0.), ("fast", .25), ("slow", 2.)):
        sensors[name] = dict(sensors["offset"], readout=dict(
            source="synthetic first-order indicator", tau_s=tau,
            windows_s=[[9.5, 10.], [10., 10.5], [9.75, 10.25]]))
    return data


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(json.dumps(model()))
    else:
        for n, steps in [(2, 16), (2, 32), (3, 32)]:
            result = solve(model(n, steps))["fields"]["thermometers"]
            for name in ("ideal", "fast", "slow"):
                print(n, steps, name, [row["mean_K"] for row in result[name]["readout"]["windows"]])
