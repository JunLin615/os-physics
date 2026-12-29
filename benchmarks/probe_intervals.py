"""Emit one shared-offset reading pair per training time and a holdout."""
import json
import numpy as np

if __package__:
    from .auxiliary_probe import reference
    from .probe_coverage import library
else:
    from auxiliary_probe import reference
    from probe_coverage import library


def example():
    models, means = library()
    training = reference(3., .12)+np.array([[.25], [-.10]])
    target = np.diff(reference(3., .12, coast=10.)[-1]).item()
    return dict(training_K=training.tolist(), library_K=models.tolist(),
                future_difference_K=means.tolist(), sigma_K=.02,
                measured_difference_K=target)


if __name__ == "__main__":
    print(json.dumps(example()))
