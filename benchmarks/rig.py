"""Conditional thermal replay of public hydraulic rig cycles, UCI 447."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import json
import sys

import numpy as np
from scipy.optimize import nnls

ARCHIVE = "24128aad2ee45eea7e6b63ebbd9992cdf25d0483a2cebefbfc13bc69079af1f2"


def records(path):
    if sha256(Path(path).read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("check UCI hydraulic ZIP revision")
    with ZipFile(path) as archive:
        channels = [np.loadtxt(archive.open(f"TS{i}.txt"), max_rows=200) for i in range(1,5)]
    return np.stack(channels, axis=-1)+273.15


def predict(training, boundary, initial):
    """Predict 59 future TS2 samples per cycle. No test TS2 history input."""
    y = training[:, :, 1]
    x = training[:, 1:, :][:, :, [0,2,3]]-y[:, 1:, None]
    rates, _ = nnls(x.reshape(-1,3), np.diff(y,axis=1).ravel())
    values = [initial]
    for step in boundary.transpose(1,0,2):
        values.append((values[-1]+step @ rates)/(1+rates.sum()))
    return rates, np.array(values[1:]).T


def study(data):
    if data.shape != (200,60,4) or not np.isfinite(data).all():
        raise ValueError("expect 200 complete 60 s cycles with four thermometers")
    test = data[100:]
    initial = test[:, 0, 1]
    rates, predicted = predict(data[:100], test[:, 1:, :][:, :, [0,2,3]], initial)
    observed = test[:, 1:, 1]

    def score(values):
        error = values-observed
        return dict(rmse_K=float(np.sqrt(np.mean(error**2))), bias_K=float(error.mean()),
                    worst_absolute_K=float(np.max(abs(error))))

    return dict(samples=observed.size, rates_per_s=rates.tolist(),
                model=score(predicted), persistence=score(initial[:, None]))


def excerpt():
    """Load the offline 200-cycle raw temperature excerpt in kelvin."""
    root = Path(__file__).parent/"data/rig"
    return np.stack([np.loadtxt(root/f"TS{i}.txt") for i in range(1,5)], axis=-1)+273.15


if __name__ == "__main__":
    print(json.dumps(study(records(sys.argv[1]) if len(sys.argv)>1 else excerpt()), allow_nan=False, indent=2))
