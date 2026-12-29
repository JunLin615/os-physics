"""Independent uncertainty on the additional 310 K bath only."""
import argparse
import json
from math import hypot, sqrt

from .probe_designs import plan
from .probe_joint import reference
from os_physics.identify import solve


def budget(bath_std_K):
    if not 0 <= bath_std_K < float("inf"):
        raise ValueError("use finite nonnegative bath uncertainty")
    data = plan()
    result = solve(**data)
    cov = result["forecast_covariance"]
    warm = next(d for d in data["designs"] if d["name"] == "warm bath")
    row, = warm["rows"]
    i = row["index"]
    # For constant coefficients the response is affine in bath temperature.
    def reading(bath):
        return reference(2., 2.6, 10., 4., .01, bath)[1]

    gain = (reading(311.)-reading(309.))/2
    rival = result["designs"]["long coast"]["forecast_covariance"][-1][-1]
    # Solve posterior variance = rival by scalar covariance conditioning.
    extra = cov[-1][i]**2/(cov[-1][-1]-rival)-cov[i][i]-row["sigma"]**2
    crossover = sqrt(extra)/abs(gain)
    row["sigma"] = hypot(row["sigma"], gain*bath_std_K)
    updated = solve(**data)
    predicted = updated["designs"]["warm bath"]["forecast_covariance"][-1][-1]
    return data, dict(bath_std_K=bath_std_K, gain=gain, crossover_K=crossover,
                      warm_std_K=sqrt(predicted), coast_std_K=sqrt(rival))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bath-std-K", type=float, default=.5)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case, summary = budget(args.bath_std_K)
    print(json.dumps(case if args.emit else summary, allow_nan=False))
