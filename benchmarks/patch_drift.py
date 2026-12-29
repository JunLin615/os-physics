"""Synthetic drift with zero clock offset at both observation endpoints."""
import json

if __package__:
    from .bridge_projection import case
else:
    from bridge_projection import case


def study():
    data = case()
    row = data["sensors"]["high"]
    for t, step in zip(row["times_s"], row["displacement_m"]):
        for vector in step:
            vector[1] += (t-.5)*4e-9
    clock = [[.5, .5], [.75, .875], [1., 1.]]
    return dict(array=data, scenarios=dict(nominal={}, drift=dict(
        sensors=dict(high=dict(clock_pairs_s=clock)))))


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
