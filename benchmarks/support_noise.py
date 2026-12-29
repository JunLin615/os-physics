"""Generate a reproducible synthetic thermometry study with correlated errors."""
import argparse
import json
from pathlib import Path

import numpy as np


def generate(seed=514):
    case = json.loads((Path(__file__).resolve().parents[1]/"studies/support_heat.json").read_text())
    case["source"] = (f"Synthetic heat balance with PCG64 seed {seed}, 0.05 K per sensor, "
                      "within-run correlation 0.8, independent runs")
    rng = np.random.Generator(np.random.PCG64(seed))
    for run in case["experiments"]:
        row, = run["observations"]
        common, x, y = rng.standard_normal(3)
        run["correlation"] = [[1, .8], [.8, 1]]
        run["observations"] = [
            dict(row, value=float(row["value"] + row["sigma"]*(np.sqrt(.8)*common+np.sqrt(.2)*z)))
            for z in (x, y)]
    return case


def compare(count):
    """Paired comparison across independent synthetic trials."""
    from os_physics.identify import solve

    rows = []
    for seed in range(514, 514 + count):
        case = generate(seed)
        fit = solve(**case)
        for run in case["experiments"]:
            del run["correlation"]
        naive = solve(**case)
        rows.append([fit["estimates"], fit["std"], naive["std"],
                     [fit["holdout_chi_square"], naive["holdout_chi_square"]]])
    estimates, sd, naive_sd, scores = np.array(rows).transpose(1, 0, 2)
    return dict(synthetic_trials=count, first_seed=514,
                empirical_std_W_K=estimates.std(axis=0, ddof=1).tolist(),
                mean_std_W_K=sd.mean(axis=0).tolist(),
                mean_independent_std_W_K=naive_sd.mean(axis=0).tolist(),
                mean_holdout_chi_square=float(scores[:, 0].mean()),
                mean_independent_holdout_chi_square=float(scores[:, 1].mean()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int)
    args = parser.parse_args()
    if args.trials is not None and args.trials < 2:
        parser.error("use at least two trials to estimate scatter")
    print(json.dumps(compare(args.trials) if args.trials else generate(), indent=2))
