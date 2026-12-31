"""Resolve normal changes inside a projected overlap on a trial path."""
import numpy as np

from ._pulse_area import _pieces, TRIANGLE_RULE
from .surface_contact import _interfaces


def normals(structure, patches):
    ids, _, direction, *_ = _interfaces(np.asarray(structure["nodes_m"]),
                                        structure["tetrahedra"], patches, True, structure["frame"])
    return [direction[np.flatnonzero(ids == i)[0]] for i in range(len(patches))]


def probe(path, normal, offset, window, resolution):
    """Find loaded/unloaded witnesses on the same clipped rule as Area.map."""
    start, control, end = path
    patch = dict(faces=[[0,1,2]], other=[[3,4,5]])

    def loaded(u):
        x = (1-u)**2*start + 2*u*(1-u)*control + u**2*end
        for _, _, _, n, _, left, right in _pieces(x, [patch], [normal]):
            gap = TRIANGLE_RULE @ (left @ x[:3] - right @ x[3:]) @ n + offset
            if np.min(gap) < 0:
                return True
        return False

    lo, hi = window
    samples = np.linspace(lo, hi, 17).tolist()
    states = [loaded(u) for u in samples]
    switches = []
    for a, b, before, after in zip(samples, samples[1:], states, states[1:]):
        if before == after:
            continue
        while b-a > resolution:
            mid = (a+b)/2
            if not a < mid < b:
                raise ValueError("normal sweep time unresolved")
            if loaded(mid) == before:
                a = mid
            else:
                b = mid
        switches.append(dict(bracket=[a,b], loaded=after))
    # Retain the original sample spacing as an explicit detection limit.
    return dict(first_loaded=states[0], max_unsampled_fraction=(hi-lo)/16, switches=switches)


def restrict(candidates, patches, directions, start, end, step, resolution):
    control = end-.5*step
    limit = 1.
    for row in candidates:
        i,j,k = row["pair"]
        law = patches[i]
        ids = [*law["faces"][j], *law["other"][k]]
        path = [x[ids] for x in (start, control, end)]
        offset = law.get("gap_m", 0.) - law.get("preload_Pa", 0.)/law["kn_Pa_m"]
        row["closure"] = report = probe(path, directions[i], offset, row["window"], resolution)
        changes = report["switches"]
        if len(changes) >= 2:
            # Witness a hidden excursion, then re-solve the shorter step.
            a, b = changes[0]["bracket"][1], changes[1]["bracket"][0]
            if (a+b)/2 > resolution:
                limit = min(limit, (a+b)/2)
    return limit
