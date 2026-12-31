"""Three public repeated rod trials, equal weight per training run."""
import json
from pathlib import Path

import numpy as np

from os_physics.holdout import by_source
from .fin_holdout import modes, network


def study():
    data = json.loads(Path(__file__).with_suffix(".json").read_text())
    trials = data["trials"]
    records = {key:dict(inputs=row["times_s"],observed=np.array(row["excess_K"])[:,:3])
               for key,row in trials.items()}
    result = by_source(records,modes,[1.,100.,15.],unit="K")
    for key,fold in result["folds"].items():
        row = trials[key]
        direct = network(row["times_s"],fold["parameters"])
        fold["solver_difference_K"] = float(abs(direct[:,:3]-fold["predicted"]).max())
        fold["six_rmse_K"] = np.sqrt(np.mean((direct-row["excess_K"])**2,axis=0)).tolist()
    return dict(result,source=data["source"],parameters=["power_W","h_W_m2K","k_W_mK"])


if __name__ == "__main__":
    print(json.dumps(study(),allow_nan=False))
