"""Independent two-state ODE for a calibration pulse with a known switch time."""
import argparse
import json

from scipy.integrate import solve_ivp

from .panel_ramp_clock import request as ramp


def request(off_s=.0155, rise_s=.002, initial=(.4, .1)):
    case = ramp(preload=True)
    options = case["options"]
    options.update(pulse_s=off_s, initial_fractions=initial, rise_s=rise_s)
    data = case["record"]
    # Generate at the fixed physical cutoff, even when testing another cutoff.
    end = .0155
    def slope(t, state):
        source = float(t < end) if not rise_s else max(0., min(1., t/rise_s, 1+(end-t)/rise_s))
        x, y, _ = state
        return [(source-x)/.0025, (source-y)/.0045, .75*x+.25*y]

    result = solve_ivp(slope, (0., .022), [*initial, 0.], dense_output=True,
                       rtol=2e-12, atol=1e-15, max_step=.0001)
    if not result.success:
        raise ArithmeticError(result.message)

    def integral(t):
        return result.sol(t)[2] if t > 0 else t*(.75*initial[0]+.25*initial[1])

    def observe(start, width):
        if width:
            return (integral(start+width)-integral(start))/width
        x, y, _ = result.sol(max(start, 0.))
        return .75*x+.25*y

    data["samples_K"] = [float(300+observe(t, h)) for (t, _), (h, _) in data["windows_s"]]
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--off-s", type=float, default=.0155)
    parser.add_argument("--rise-s", type=float, default=.002)
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
