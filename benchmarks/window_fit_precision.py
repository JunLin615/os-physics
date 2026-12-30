"""Nonstationary GLS on synthetic shear ringdown with removable sensor zeros."""
import argparse
import json

from mpmath import mp
import numpy as np

from benchmarks.sensor_reconstruction import study as sensor
from os_physics.modal_design import solve


def reference(data, digits):
    """Independent two-state damped oscillator and joint intercept fit."""
    ctx = mp.clone()
    ctx.dps = digits
    omega = ctx.sqrt(4000)
    damping = ctx.mpf(data["ringdown"]["damping_ratio"])
    beta = ctx.sqrt(1-damping**2)
    pole = omega*(-damping+ctx.j*beta)
    design = []
    for a, b in data["ringdown"]["windows_s"]:
        z = (ctx.exp(pole*b)-ctx.exp(pole*a))/(pole*(ctx.mpf(b)-a))
        design.append([z.real+damping*z.imag/beta, z.imag/beta, 1])
    x = ctx.matrix(design)
    y = ctx.matrix([data["readings_m"][axis] for axis in ("x", "y")]).T
    precision = ctx.matrix(data["window_correlation"])**-1
    scale = ctx.mpf(data["noise_m2"]["covariance"][0][0])
    cov = (x.T*precision*x)**-1
    fit = cov*x.T*precision*y
    residual = y-x*fit
    cost = residual.T*precision*residual
    motion = x[:, :2]*fit[:2, :]
    variance = x[:, :2]*cov[:2, :2]*x[:, :2].T
    return dict(sum_m=[float((a+b)/ctx.sqrt(2)) for a, b in motion.tolist()],
                std_m=[float(ctx.sqrt(scale*variance[i, i])) for i in range(x.rows)],
                residual_squared=float((cost[0, 0]+cost[1, 1])/scale))


def study(bits=35, offset_m=0., digits=60):
    if type(bits) is not int or not 8 <= bits <= 53 or not np.isfinite(offset_m):
        raise ValueError("choose 8 to 53 bits and a finite offset")
    if type(digits) is not int or digits < 40:
        raise ValueError("use at least 40 reference digits")
    data = sensor()
    ticks = np.arange(len(data["ringdown"]["windows_s"]))**2
    corr = 1.-2.**-bits*abs(ticks[:, None]-ticks)
    data.update(window_correlation=corr.tolist(), fit_baseline="constant")
    readings = data["readings_m"]
    readings["x"] = (np.asarray(readings["x"])+offset_m).tolist()
    ref = reference(data, digits)
    fit = solve(**data)["layouts"]["pair"]["fit"]
    hold = fit["channels"]["sum"]
    return dict(bits=bits, offset_m=offset_m, digits=digits,
                condition_1=float(np.linalg.cond(corr, 1)),
                max_sum_difference_m=float(max(abs(np.subtract(hold["predicted_m"], ref["sum_m"])))),
                max_std_difference_m=float(max(abs(np.subtract(hold["prediction_std_m"], ref["std_m"])))),
                residual_squared=fit["whitened_residual_squared"], reference=ref)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, nargs="+", default=[20, 35, 50, 53])
    parser.add_argument("--offset-m", type=float, default=0.)
    parser.add_argument("--digits", type=int, default=60)
    args = parser.parse_args()
    print(json.dumps([study(b, args.offset_m, args.digits) for b in args.bits], allow_nan=False))
