"""Time convergence of the synthetic temperature-controlled release."""
import argparse
import json
from pathlib import Path

from scipy.integrate import quad

from os_physics import solve


def case(n):
    data = json.loads((Path(__file__).parents[1]/"examples/sliding_feedback.json").read_text())
    data["times_s"] = [i/n for i in range(n+1)]
    data["a_m"] = [[.001*(1+t)] for t in data["times_s"]]
    for name in ("closure_m", "b_m"):
        data[name] = data[name][:1]*(n+1)
    return data


def reference():
    # Before slip, temperature rise theta = t (K) and F = 1000*t N.
    onset = 2/1004
    # F = 2-4 theta N during slip. Plastic speed is .001 + 4e-6 theta'.
    # Invert the energy ODE and integrate time to theta = .5 K.
    def inverse_rate(theta):
        force = 2-4*theta
        return (.01-4e-6*force)/(.01+.001*force)

    opening = onset+quad(inverse_rate, onset, .5, epsabs=1e-14, epsrel=1e-13)[0]
    # Integrate shear work independently. No shear energy remains at release.
    heat = .5*onset**2 + .001*quad(lambda y: (2-4*y)*inverse_rate(y), onset, .5,
                                  epsabs=1e-14, epsrel=1e-13)[0]
    if abs(.01*opening+heat-.005) > 1e-14:
        raise ArithmeticError("reference does not close")
    return opening, heat


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, help="emit a JSON case with this many steps per second")
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit <= 0:
            parser.error("positive step count required")
        print(json.dumps(case(args.emit)))
    else:
        exact, heat = reference()
        print("opening_s", exact, "heat_J", heat)
        print("steps/s iterations closure_residual_m opening_error_us heat_error_uJ")
        for n in (1, 2, 4, 8, 16, 32, 64, 128):
            fb = solve(case(n))["thermal_feedback"]
            if fb["status"] != "converged":
                raise ArithmeticError(f"feedback unresolved at {n} steps/s")
            opening = sum(row["contact_fraction"][0] for row in fb["replay"]["history"])/n
            errors = fb["max_abs_residual_m"]
            loss = fb["replay"]["energy"]["total"]["dissipation_J"]
            print(n, len(errors), errors[-1], (opening-exact)*1e6, (loss-heat)*1e6)
