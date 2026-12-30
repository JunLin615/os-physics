"""Stress a pressure iteration at a known repelling implicit root."""
import argparse
import json

from mpmath import mp

from benchmarks.shoe_branches import model
from os_physics import solve


def branches(duration=1.):
    """Constant-pressure 2 J/K coupon without reversible heat, exact decimal inputs."""
    ctx = mp.clone()
    ctx.dps = 80
    stiffness = ctx.mpf(".0000004")/(1/ctx.mpf("5e8")+1/ctx.mpf("3.5e8"))
    h = ctx.mpf(".01")*duration
    # (F+5a)(2+hF) = 20ahF. Only F>0 belongs to this branch.
    b = 2-15*h*stiffness
    disc = b*b-40*h*stiffness
    rows = [dict(temperature_K=300., force_N=0., derivative=0.)]
    if disc >= 0 and b < 0:
        for sign in (-1, 1):
            force = (-b+sign*ctx.sqrt(disc))/(2*h)
            rise = 20*h*force/(2+h*force)
            derivative = 40*stiffness*h/(2+h*force)**2
            rows.append(dict(temperature_K=float(300+rise), force_N=float(force),
                             pressure_Pa=float(10000*force), derivative=float(derivative)))
    return rows


def request(tolerance, offset=0., steps=1):
    # The same seed from the one-second middle solution, even under refinement.
    data = model(steps, branches()[1]["pressure_Pa"]+offset)
    feedback = data["stop_feedback"]
    del feedback["reversible_tolerance_W"]
    feedback.update(tolerance_Pa=tolerance, max_iterations=80)
    return data


def trial(tolerance, offset=0., steps=1):
    data = request(tolerance, offset, steps)
    out = dict(tolerance_Pa=tolerance, offset_Pa=offset, steps=steps)
    try:
        result = solve(data)
    except (RuntimeError, ArithmeticError, ValueError) as exc:
        return dict(out, unresolved=str(exc))
    row = result["intervals"][0]
    feedback = row["stop_feedback"]
    trace = feedback["trace_Pa"]
    temp = result["history_K"][1][0]
    f = feedback["compression_N"]
    # Reconstruct the heat balance with the updated force, independently
    # of the pressure used to generate the trial temperature.
    error = 2*(temp-300)-.01*f*(320-temp)/steps
    options = branches(1./steps)
    return dict(out, first_K=temp, final_K=result["temperature_K"][0],
                distances_K=[abs(temp-r["temperature_K"]) for r in options],
                compression_N=f, updated_residual_J=error,
                first_mismatch_Pa=trace[0], final_mismatch_Pa=trace[-1],
                iterations=len(trace), history_Pa=trace)


def study():
    rows = [trial(tol) for tol in (.01, 3e-8, 1e-8)]
    rows.extend(trial(.01, offset) for offset in (-.01, .01))
    rows.append(trial(.01, steps=2))
    return dict(one_step=branches(), half_step=branches(.5), trials=rows)


def screen():
    pressure = branches()[1]["pressure_Pa"]
    return dict(model=request(.01), initial_Pa=[pressure, pressure-.01, pressure+.01],
                tolerances_Pa=[.01, 3e-8, 1e-8])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--screen", action="store_true")
    group.add_argument("--emit", type=float, metavar="TOLERANCE_PA")
    args = parser.parse_args()
    data = screen() if args.screen else study() if args.emit is None else request(args.emit)
    print(json.dumps(data, allow_nan=False))
