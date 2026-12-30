"""Check the six central-clock aperture crossings from full tip displacement fields."""
from fractions import Fraction as Q
import json

from mpmath import mp
import numpy as np
from scipy.linalg import eigh

from .base_probe_cubic import assemble
from .base_probe_gate_holdout import request
from .base_probe_ritz_integrals import analytic
from .base_probe_ritz_time import reference


def face(ctx, space):
    """Form an end-face field before evaluating any point or rectangle."""
    data = request(False)
    probe = data["relative_probes"]["side"]
    if space == "Q3":
        mass, stiffness, load = assemble(2, 3)
        transverse = 7
    elif space == "Ritz":
        mass, stiffness, load = (np.asarray(a, float) for a in analytic(4)[:3])
        transverse = 5
    else:
        raise ValueError("use Q3 n=2 or Ritz p=4")
    square, modes = eigh(stiffness, mass)
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    # A drives −y,+z, and B has exactly the opposite excitation.
    acceleration = np.asarray(data["base_m_s2"])*[0., -1., 1.]
    force = -acceleration @ load.T @ modes
    samples = [str(Q(t)+Q(1, 100000)) for t in probe["windows_s"][4]]
    values = []
    for j in range(len(square)):
        single = slice(j, j+1)
        value, = reference(square[single], np.ones(1), force[:, single], data["times_s"],
                           probe["readout"]["tau_s"], samples, ctx.dps,
                           decay=decay[single])
        values.append(ctx.mpf(value))
    # Last x node on Q3. Each clamped axial Legendre function equals 2 at the tip.
    basis = modes.reshape(3, -1, transverse, transverse, len(square))
    field = ctx.matrix(transverse)
    for i in range(transverse):
        for j in range(transverse):
            for axis, direction in enumerate(probe["axis"]):
                if direction:
                    rows = basis[axis, :, i, j]
                    end = [rows[-1]] if space == "Q3" else rows
                    factor = 1 if space == "Q3" else 2
                    field[i, j] += factor*ctx.mpf(direction)*ctx.fsum(ctx.fdot(r, values) for r in end)
    return field


def weights(ctx, space, center, width):
    """Point or interval by Simpson integration on cubic cells or Legendre primitives."""
    center, width = ctx.mpf(center), ctx.mpf(width)
    lo, hi = center-width/2, center+width/2
    if not 0 <= lo <= hi <= 100:
        raise ValueError("aperture outside tip")
    if space == "Ritz":
        def primitive(j, x):
            return (ctx.legendre(j+1, x)-ctx.legendre(j-1, x))/(2*j+1)
        if width:
            a, b = lo/50-1, hi/50-1
            return ctx.matrix([1]+[(primitive(j, b)-primitive(j, a))/(b-a) for j in range(1, 5)])
        return ctx.matrix([ctx.legendre(j, center/50-1) for j in range(5)])
    result = ctx.matrix(7, 1)
    for cell in (0, 1):
        a, b = max(lo, 50*cell), min(hi, 50*(cell+1))
        if width and a < b:
            rule = [(a, 1), ((a+b)/2, 4), (b, 1)]
            scale = (b-a)/(6*width)
        elif not width and cell == int(center >= 50):
            rule = [(center, 1)]
            scale = 1
        else:
            continue
        for x, weight in rule:
            u = 3*ctx.mpf(x)/50-3*cell
            for i in range(4):
                result[3*cell+i] += scale*weight*ctx.fprod(
                    (u-j)/(i-j) for j in range(4) if j != i)
    return result


def study(space):
    ctx = mp.clone()
    ctx.dps = 60
    field = face(ctx, space)
    rows = {w: weights(ctx, space, 89, w).T * field for w in (0, 4)}

    def signal(z):
        def value(w):
            return ctx.fsum((rows[w]*weights(ctx, space, c+z, w))[0] for c in (54, 58))
        return (value(4)-value(0))*10**12

    cuts = [-12, -10, -8, -6, -4, -2, 12]
    ends = [signal(ctx.mpf(z)) for z in cuts]
    roots = []
    for a, b, left, right in zip(cuts[:-1], cuts[1:], ends[:-1], ends[1:], strict=True):
        if left*right < 0:
            low, high = ctx.mpf(a), ctx.mpf(b)
            for _ in range(45):
                middle = (low+high)/2
                if signal(middle)*left > 0:
                    low = middle
                else:
                    high = middle
            roots.append([float(low), float(high)])
    return dict(space=space, z_mm=cuts, signal_pm=list(map(float, ends)), brackets_mm=roots)


if __name__ == "__main__":
    for name in ("Q3", "Ritz"):
        print(json.dumps(study(name), allow_nan=False), flush=True)
