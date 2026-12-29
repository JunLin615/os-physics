"""Outer temperature bounds for a heated coupon with two loaded probes."""
import numpy as np
from scipy.stats import poisson


def _pair(value, positive=False):
    pair = np.asarray(value, float)
    if (pair.shape != (2,) or not np.isfinite(pair).all() or pair[0] < 0
            or pair[0] > pair[1] or (positive and pair[0] == 0)):
        raise ValueError("expected ordered nonnegative bounds and positive capacities")
    return pair


def _advance(state, c, a, duration_s, power_W, contact_W_K, lead_W_K, link_W_K):
    if not (0 < duration_s < np.inf and 0 <= power_W < np.inf):
        raise ValueError("positive duration and nonnegative heating required")
    g, h, k = map(_pair, (contact_W_K, lead_W_K, link_W_K))
    # Uniformize all admissible generators at the same rate. A jump is
    # order preserving. Minimize/maximize each row separately at corners.
    rate = max((g[1]+k[1])/2, (g[1]+h[1])/c[0], k[1]/a[0])
    if rate == 0:
        state = state.copy()
        state[:, 0] += duration_s*power_W/2
        return state
    mu = rate*duration_s
    if not 0 < mu <= 500:
        raise ValueError("split stage to keep Poisson mean in (0, 500]")
    count = int(poisson.isf(1e-14, mu))+1
    weights = poisson.pmf(np.arange(count+1), mu)
    total = weights[0]*state
    increment = power_W/(2*rate)
    initial_max = max(state[1])

    def jump(x, upper):
        coupon, primary, aux = x
        choose = max if upper else min
        q = power_W+choose(g*(primary-coupon))+choose(k*(aux-coupon))
        p = choose(g*(coupon-primary))+choose(-h*primary)
        b = choose(k*(coupon-aux))
        return (coupon+q/(2*rate), primary+choose(p/c)/rate,
                aux+choose(b/a)/rate)

    for weight in weights[1:]:
        state = np.array([jump(state[0], False), jump(state[1], True)])
        total += weight*state
    # Omitted terms are nonnegative. After j jumps the maximum rise
    # is at most initial_max + j*increment.
    total[1] += initial_max*poisson.sf(count, mu)+increment*mu*poisson.sf(count-1, mu)
    return total


def probe_bounds(capacity_J_K, auxiliary_J_K, stages):
    """Return (stages, lower/upper, coupon/primary/auxiliary) temperatures in K.

    Capacities are positive [min,max] pairs, constant but unknown. Each
    stage supplies duration_s, power_W and nonnegative [min,max] pairs for
    contact_W_K (primary), lead_W_K (primary to bath), link_W_K (auxiliary).
    Conductances can vary inside stages. Coupon 2 J/K, bath and start 300 K.
    Exact-arithmetic outer bounds only, without floating point guarantees.
    """
    c, a = _pair(capacity_J_K, True), _pair(auxiliary_J_K, True)
    state = np.zeros((2, 3))
    rows = []
    for stage in stages:
        state = _advance(state, c, a, **stage)
        if not np.isfinite(state).all():
            raise ArithmeticError("nonfinite probe temperatures")
        rows.append(300.+state)
    if not rows:
        raise ValueError("at least one stage required")
    return np.array(rows)
