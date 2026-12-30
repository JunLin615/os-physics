"""Joint transformed mean and gap ranges for a guided crosshead."""
from itertools import product
import math

import numpy as np

from .axial_bank import Crosshead, _positive, _vector
from .axial_bank_cycle import _capacity


def _ranges(H, force, means, gaps, error, initial, stretch, beta, ceiling, pose=None):
    """Corner enclosures of all viable contact sets. Use consistent length units."""
    n = len(force)
    possible = []
    for mask in product((False, True), repeat=n):
        active = np.array(mask)
        ref = force*active
        scale = stretch*np.exp(beta*ref)
        slack = H@ref+stretch*initial+gaps-means*scale
        limits = []
        for slopes in product((0., 1.), repeat=sum(mask)):
            # For each row choose active force or inactive slack.
            # delta = -inv(Haa-D) g_a, g includes the mean error.
            change = np.zeros((n, n))
            if any(mask):
                D = np.diag(slopes*beta[active]*stretch*ceiling)
                change[np.ix_(active, active)] = -np.linalg.inv(H[np.ix_(active, active)]-D)
            rows = np.where(active[:, None], change, np.eye(n)+H@change)
            origin = ref
            if pose is not None:
                rows = np.vstack((rows, pose@change))
                origin = np.r_[ref, pose@ref]
            value = origin+slack@rows.T
            spread = error*np.linalg.norm(rows*scale, axis=1)
            limits.append([value.min(axis=0)-spread, value.max(axis=0)+spread])
        low = np.min(np.array(limits)[:, 0], axis=0)
        high = np.max(np.array(limits)[:, 1], axis=0)
        if not np.isfinite([low, high]).all():
            raise ArithmeticError("nonfinite branch enclosure")
        if np.any(high[:n] < 0):
            continue
        pair = np.column_stack((np.maximum(low[:n], 0.), high[:n]))
        motion = np.column_stack((low[n:], high[n:]))
        force_pair = pair*active[:, None]
        if pose is not None:
            # Intersect with independent nonnegative load intervals. This
            # can help when a candidate branch is only partly admissible.
            pos, neg = np.maximum(0., pose), np.minimum(0., pose)
            separate = pos@force_pair+neg@force_pair[:, ::-1]
            motion[:, 0] = np.maximum(motion[:, 0], separate[:, 0])
            motion[:, 1] = np.minimum(motion[:, 1], separate[:, 1])
            if np.any(motion[:, 0] > motion[:, 1]):
                continue
        possible.append((list(mask), force_pair, pair*(~active[:, None]), motion))
    if not possible:
        raise ArithmeticError("no contact set consistent with temperature bounds")
    return possible


def _report(sets, length_key):
    def record(mask, force, slack, motion):
        result = {"compression_N": force.tolist(), length_key: slack.tolist()}
        if mask is not None:
            result["active"] = mask
        if len(motion):
            result.update(translation_m=motion[0].tolist(), rotation_rad=motion[1].tolist(),
                          head_travel_m=motion[2:].tolist())
        return result

    def hull(pairs):
        bounds = np.array(pairs)
        return np.column_stack((bounds[:, :, 0].min(axis=0), bounds[:, :, 1].max(axis=0)))

    _, forces, slacks, motions = zip(*sets)
    result = record(None, hull(forces), hull(slacks), hull(motions))
    result["sets"] = [record(*entry) for entry in sets]
    return result


def solve(*, source, offset_m, area_m2, support_N_m, torsion_Nm_rad, length_m,
          E_Pa, alpha_per_K, capacity_J_m3K, stiffness_N_m3, initial_K, vertices,
          mean_error_K, branch_ceiling_K, corner_limit=6561):
    """Bound static equilibrium over the convex hull of paired U means and gaps."""
    area = _vector(area_m2, "area_m2")
    n = len(area)
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the temperature and geometry evidence")
    if (min(area) <= 0 or not all(map(_positive, (length_m, E_Pa, alpha_per_K,
            capacity_J_m3K, stiffness_N_m3, initial_K, branch_ceiling_K)))
            or type(mean_error_K) not in (float, int) or not 0 <= mean_error_K < math.inf):
        raise ValueError("positive material and geometry, nonnegative mean error required")
    if type(corner_limit) is not int or corner_limit < 3**n:
        raise ValueError("corner_limit must allow three choices per rod")
    if not isinstance(vertices, list) or not vertices or any(
            not isinstance(v, dict) or v.keys() != {"mean_U_K", "gap_m"} for v in vertices):
        raise ValueError("give paired mean_U_K and gap_m vertices")
    means, gaps = (np.stack([_vector(v[key], key) for v in vertices])
                   for key in ("mean_U_K", "gap_m"))
    if (means.shape[1] != n or gaps.shape[1] != n
            or gaps.min() < 0 or means.min() <= mean_error_K):
        raise ValueError("positive absolute transformed means and nonnegative gaps for all rods required")
    k = area/(1/stiffness_N_m3+length_m/E_Pa)
    head = Crosshead(offset_m, k.tolist(), support_N_m, torsion_Nm_rad)
    stretch = length_m*alpha_per_K
    beta = alpha_per_K/capacity_J_m3K/area
    box = _capacity(k, gaps.min(axis=0), stretch, beta, initial_K,
                    means.max(axis=0)+mean_error_K, branch_ceiling_K)
    out = dict(source=source, branch=box, corners=3**n, resolved_branch=box["sufficient"])
    if not out["resolved_branch"]:
        return out
    # A feasible reference for the expansion secants. No iterative
    # equilibrium convergence is needed for the subsequent enclosure.
    force = head.balance(stretch*(means.mean(axis=0)-initial_K)-gaps.mean(axis=0))
    force = np.minimum(force, box["force_cap_N"])
    shift = np.ones(n)/support_N_m
    tilt = head.x/torsion_Nm_rad
    pose = np.vstack((shift, tilt, shift+np.outer(head.x, tilt)))
    sets = _ranges(head.H, force, means, gaps, mean_error_K, initial_K,
                   stretch, beta, branch_ceiling_K, pose)
    return dict(out, **_report(sets, "clearance_m"))
