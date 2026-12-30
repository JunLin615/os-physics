"""Synthetic shared pulse through exchanged thermal rates."""
import json

from os_physics import solve


def case(leak=0):
    segments = [dict(duration_s=1, conductance_W_K=[[a, 0], [0, b]],
                     offsets_s=[.5], impulses_J=[[1, 1]], support_s=[[0, 1]],
                     max_rate_per_s=[2]) for a, b in ((1+leak, 2), (2, 1))]
    terms = [dict(weights=[1, 0]), dict(weights=[0, -1])]
    if leak:
        terms[0]["rates_per_s"] = [1, 2]
    return dict(kind="thermal_pulses", capacity_J_K=[[1, 0], [0, 1]], initial_rise_K=[0, 0],
                segments=segments, mode_references=dict(difference=dict(terms=terms, window_gains=[1, -1])))


if __name__ == "__main__":
    print(json.dumps([solve(case(k))["mode_references"] for k in (0, 2**-15)], allow_nan=False))


def partial(*, coupled=False):
    h = 2**-15
    data = case(0 if coupled else h)
    spec = data["mode_references"]["difference"]
    spec["windows_s"] = [[.125, .625], [.375, .875]]
    if coupled:
        spec["terms"] = [dict(weights=[1, 0], rates_per_s=[1, 2]),
                         dict(weights=[0, 1], rates_per_s=[2, 1])]
        for s in data["segments"]:
            K = s["conductance_W_K"]
            K[0][0] += h
            K[1][1] += h
            K[0][1] = K[1][0] = -h
    return data


def consistent():
    """Off-diagonal capacity and a longer second segment, same two pulses."""
    data = partial(coupled=True)
    data["capacity_J_K"] = [[1, 2**-15], [2**-15, 1]]
    data["segments"][1]["duration_s"] = 1.5
    data["mode_references"]["difference"]["windows_s"][1] = [.375, 1.25]
    return data
