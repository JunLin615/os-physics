"""Two nonnegative boundary pulses matching both endpoint sensors but not exposure."""
import argparse
import json
import math

from os_physics import solve


def case(index, height=1., modes=1024, position_m=.0005):
    if index not in (1, 3) or not 0 < height < math.inf:
        raise ValueError("choose early or late pulse and positive height")
    a = [300.]*5
    a[index] += height
    return dict(kind="fin", times_s=[0., .05, .1, .15, .2], boundary_K=a,
                length_m=.02, position_m=position_m, diffusivity_m2_s=4e-6,
                loss_per_s=.04, initial_K=300., ambient_K=300.,
                thermometer=dict(initial_K=300., lag_s=.02, modes=modes),
                metadata=dict(source="synthetic unresolved boundary pulse"))


def readings(model):
    result = solve(model)["thermometer"]
    endpoint = result["indicated_K"][-1]-300
    mean = math.fsum(x-300 for x in result["interval_mean_K"])/4
    a, b = result["radius_K"][-1], math.fsum(result["interval_radius_K"])/4
    return dict(end_K=[endpoint-a, endpoint+a], mean_K=[mean-b, mean+b])


def quadrature(index, d):
    """Independent half-line image integral for the unit triangular pulse."""
    from scipy.integrate import quad
    end, lag, step, alpha, gamma = .2, .02, .05, 4e-6, .04
    if index not in (1, 3) or not 0 < d < .02:
        raise ValueError("check hidden-pulse geometry")
    origin = (index-1)*step

    def ramp(t, mean):
        if t <= 0:
            return 0.
        z = t/lag
        if z < .01:
            order = 3 if mean else 2
            value = math.fsum((-1)**i*z**(order+i)/math.factorial(order+i) for i in range(8))
            return value*(lag**2/end if mean else lag)
        level = t+lag*math.expm1(-z)
        return (.5*t*t-lag*level)/end if mean else level

    def integrand(age, mean):
        k = d*math.exp(-d*d/(4*alpha*age)-gamma*age)/math.sqrt(4*math.pi*alpha*age**3)
        t = end-age-origin
        return k*(ramp(t, mean)-2*ramp(t-step, mean)+ramp(t-2*step, mean))/step

    result = {}
    for mean, key in ((False, "end_K"), (True, "mean_K")):
        v, err = quad(integrand, 0., end-origin, args=(mean,), epsabs=1e-40, epsrel=1e-10,
                      points=[end-origin-step, end-origin-2*step])
        result[key] = v
        result[key+"_estimated_error"] = err
    # Absolute bound on all omitted images for a unit input and positive filter.
    result["image_tail_K"] = sum(math.exp(-x*x/(4*alpha*end))/
                                (-math.expm1(-.02*(x+.02)/(alpha*end)))
                                for x in (.04-d, .04+d))
    return result


def study(modes=1024, position_m=.0005):
    unit = [readings(case(i, 1., modes, position_m)) for i in (1, 3)]
    out = dict(position_m=position_m, modes=modes, unit=unit)
    if min(row["end_K"][0] for row in unit) <= 0:
        return dict(out, unresolved="positive endpoint gain not resolved")
    # A common target strictly below both guaranteed unit responses.
    target = .9*min(row["end_K"][0] for row in unit)
    rows = []
    for row in unit:
        a, b = row["end_K"]
        lo, hi = target/b, target/a
        products = [x*y for x in (lo, hi) for y in row["mean_K"]]
        rows.append(dict(height_K=[lo, hi], nominal_height_K=target/((a+b)/2),
                         mean_K=[min(products), max(products)]))
    early, late = [row["mean_K"] for row in rows]
    return dict(out, target_rise_K=target, matches=rows,
                early_minus_late_K=[early[0]-late[1], early[1]-late[0]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=1024)
    parser.add_argument("--position-m", type=float, default=.0005)
    parser.add_argument("--quadrature", action="store_true")
    parser.add_argument("--emit", choices=["early", "late"])
    args = parser.parse_args()
    result = study(args.modes, args.position_m)
    if args.quadrature:
        result["independent"] = [quadrature(i, args.position_m) for i in (1, 3)]
    if args.emit:
        if "matches" not in result:
            parser.error(result["unresolved"])
        j = int(args.emit == "late")
        result = case(1+2*j, result["matches"][j]["nominal_height_K"], args.modes, args.position_m)
    print(json.dumps(result, allow_nan=False))
