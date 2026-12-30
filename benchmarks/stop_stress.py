"""Statically admissible shear corrections for the synthetic guide coupon."""
import argparse
from functools import reduce
import json

import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import solve_triangular

from benchmarks.stop_ritz import L, W, E, K, responses, basis


def tensor(*args):
    return reduce(np.kron, args)


def _line(x, h, p):
    """Boundary-adapted values, slopes and integrals to the right endpoint."""
    coeff = np.eye(p+1)
    for j in range(2, p+1):
        coeff[j-2, j] = -1.
    coeff[:, 1] = 0.
    coeff[:2, 1] = .5
    v = legendre.legvander(x, p+1)
    primitive = legendre.legint(coeff)
    result = (v[:, :-1] @ coeff, 2/h*(v[:, :-2] @ legendre.legder(coeff)),
              h/2*(primitive.sum(axis=0)-v @ primitive))
    return result


def _shears(x, p):
    """Columns in order xx, yy, zz, xy, xz, yz. Each is self-equilibrated."""
    a, da, ia = _line(x, L, p)
    b, db, ib = _line(x, W, p)
    c, dc, ic = b, db, ib
    # Every shear vanishes on the free boundaries that constrain it.
    # Integrate the negative divergence along each diagonal direction.
    def block(items):
        exemplar = next(iter(items.values()))
        return np.stack([items.get(i, np.zeros_like(exemplar)) for i in range(6)])

    # xy and yz must give zero net divergence integrated over y.
    # First take independent zero-y-mean modes.
    # P_j - P_{j-2} has zero mean for j >= 3.
    yield block({3: tensor(a[:, 1:], b[:, 3:], c),
                 0: tensor(ia[:, 1:], db[:, 3:], c),
                 1: tensor(da[:, 1:], ib[:, 3:], c)})
    yield block({5: tensor(a, b[:, 3:], c[:, 2:]),
                 1: tensor(a, ib[:, 3:], dc[:, 2:]),
                 2: tensor(a, db[:, 3:], ic[:, 2:])})
    yield block({4: tensor(a[:, 2:], b, c[:, 2:]),
                 0: tensor(ia[:, 2:], b, dc[:, 2:]),
                 2: tensor(da[:, 2:], b, ic[:, 2:])})
    # Nonzero mean from a common stream function. Its mixed derivatives
    # cancel in y equilibrium, so no yy correction is necessary.
    yield block({3: tensor(a[:, 1:], b[:, 2:3], dc[:, 2:]),
                 5: -tensor(da[:, 1:], b[:, 2:3], c[:, 2:]),
                 0: tensor(ia[:, 1:], db[:, 2:3], dc[:, 2:]),
                 2: -tensor(da[:, 1:], db[:, 2:3], ic[:, 2:])})


def space(p):
    x, w = legendre.leggauss(p+2)
    weights = tensor(w, w, w)*L*W**2/8
    scale = np.sqrt(np.outer([1, 1, 1, 2, 2, 2], weights)/E)
    modes = np.concatenate(list(_shears(x, p)), axis=2)
    stress = (modes*scale[:, :, None]).reshape(scale.size, -1)
    stress /= np.linalg.norm(stress, axis=0)
    q, r = np.linalg.qr(stress, mode="reduced")

    def remainder(values):
        # Use the actual admissible basis, even if QR loses orthogonality.
        coefficients = solve_triangular(r, q.T @ values)
        return values-stress @ coefficients
    return x, scale, remainder


def elastic(x, p, u):
    phi, grad = basis(x, p)
    grad_u = [tensor(*(2/h*grad if i == j else phi for j, h in enumerate((L, W, W)))) @ u.T
              for i in range(3)]
    return E*np.stack([grad_u[i][:, i] for i in range(3)]+[
        .5*(grad_u[i][:, j]+grad_u[j][:, i]) for i, j in ((0, 1), (0, 2), (1, 2))])


def trials(p, skew_nm, load_N, times, order=24, gap_nm=0.):
    coeff, ids = responses(p, skew_nm, volume=True)
    x, w = legendre.leggauss(order)
    phi = basis(x, p)[0]
    trace = tensor(phi, phi)
    y, z = np.meshgrid((x+1)/2, (x+1)/2, indexing='ij')
    traction = 4*load_N/W**2*(y*z).ravel()
    weighted = trace.T*(tensor(w, w)*W**2/4)
    rhs = weighted @ traction
    pressure = np.zeros((len(traction), len(times)))
    rising = (1.5-gap_nm)*1.e-9-24.e-9*times**2+.8*skew_nm*1.e-9*(z.reshape(-1, 1)-.5)
    for _ in range(40):
        actions = rhs[:, None]-.6*(weighted @ pressure)
        end = coeff[ids, :1]+coeff[ids, 1:] @ actions
        pressure = K*np.maximum(0., rising+.6*(trace @ end))
    actions[:, -1] = rhs  # detached trial on both tails
    u = coeff[:, :1]+coeff[:, 1:] @ actions
    return u.T.reshape(len(times), 3, -1), u[ids].T


def _cells(x, count):
    """Gauss-grid polynomial to pixel means. Its weighted adjoint projects back."""
    v = legendre.legvander(x, len(x)-1)
    primitive = legendre.legint(np.linalg.inv(v))
    limits = np.linspace(-1., 1., count+1)
    matrix = legendre.legvander(limits, len(x)) @ primitive
    return np.diff(matrix, axis=0)*count/2


def _snapshot(p, x, scale, remainder, pixels, skew, load, time, u, end, gap_nm=0.):
    # d is a polynomial, but the trial pressure is constant in each
    # pixel. Retain the projection tail of this discontinuous load.
    w = legendre.leggauss(len(x))[1]/2
    area = np.outer(w, w)*W**2
    phi = basis(x, p)[0]
    d = ((1.5-gap_nm)*1.e-9-24.e-9*time**2+.4*skew*1.e-9*x[None, :]
         +.6*phi @ end.reshape(p+1, p+1) @ phi.T)
    a = _cells(x, pixels)
    back = a.T/(pixels*w[:, None])
    mean = a @ d @ a.T
    pressure = K*np.maximum(0., mean)
    projection = back @ pressure @ back.T
    tail = W**2*np.mean(pressure**2)-np.sum(area*projection**2)
    traction = load/W**2*np.outer(1+x, 1+x)
    stress = elastic(x, p, u)
    stress[0] -= np.tile((traction-.6*projection).ravel(), len(x))
    residual = (scale*stress).ravel()
    defect = remainder(residual)
    compliance = defect @ defect+.6**2*L/E*max(0., tail)
    variance = max(0., np.sum(area*d**2)-W**2*np.mean(mean**2))
    corrected = projection+.5*K*(d-back @ mean @ back.T)
    load_map = area*corrected
    moments = np.array([load_map.sum(), .5*W*np.sum(load_map*x[:, None]), .5*W*np.sum(load_map*x)])
    inv = np.linalg.inv(legendre.legvander(x, len(x)-1))
    coeff = inv @ d @ inv.T
    upper = coeff[0, 0]+abs(coeff).sum()-abs(coeff[0, 0])
    return mean, moments, compliance, variance, upper


def study(degree=5, pixels=64, panels=64, skew_nm=-.25, load_N=.5, gap_nm=0.):
    """Continuum weak-form comparison. Excludes arithmetic error."""
    if degree < 3 or pixels < 1 or panels < 1:
        raise ValueError("need degree >= 3 and positive pixel and panel counts")
    x, scale, remainder = space(degree)
    times = np.linspace(0., .5, panels+1)
    u, end = trials(degree, skew_nm, load_N, times, gap_nm=gap_nm)
    rows = [_snapshot(degree, x, scale, remainder, pixels, skew_nm, load_N, t, v, a, gap_nm)
            for t, v, a in zip(times, u, end)]
    d, moments, bulk, variance, upper = map(np.array, zip(*rows))
    opening = -upper[-1]
    if opening <= 0:
        raise ValueError("trial does not prove a positive tail clearance")
    # On the tails trial pressure is zero and trial slack at least
    # opening. Integrate the bound over both tails of the 10 s ramp.
    tails = 9.*bulk[-1]/(4*opening)
    # s runs linearly in squared time after the crest. Average the
    # endpoint bounds with mean s. Integrate both halves together.
    beta = 1/(2*np.arange(panels)+1)
    m = .5-beta/6
    def blend(values):
        return (1-m)*values[:-1]+m*values[1:]
    switch = W**2*np.mean(np.maximum(0., -d[:-1]*d[1:]), axis=(1, 2))
    square = K*blend(bulk)/4+K**2*(blend(variance)/4+(1/6-beta**2/30)*switch)
    values = np.array([blend(col).mean() for col in moments.T])
    radius = np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    low = values-radius-tails*np.array([0., W/2, W/2])
    high = values+radius+tails*np.array([1., W/2, W/2])
    low[0] = max(0., low[0])
    offset = None
    if low[0] > 0.:
        ratios = np.stack([low[1:], high[1:]], axis=1)[:, :, None]/np.array([low[0], high[0]])
        offset = np.column_stack([ratios.min(axis=(1, 2)), ratios.max(axis=(1, 2))]).tolist()
    return dict(degree=degree, pixels=pixels, panels=panels, skew_nm=skew_nm, load_N=load_N, gap_nm=gap_nm,
                impulse_N_s=[float(low[0]), float(high[0])], offset_m=offset,
                centered_moment_N_m_s=np.column_stack([low[1:], high[1:]]).tolist(),
                tail_clearance_m=float(opening), tail_impulse_upper_N_s=float(tails),
                max_bulk_J=float(max(bulk)), max_variance_m4=float(max(variance)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=5)
    parser.add_argument("--pixels", type=int, default=64)
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--skew-nm", type=float, default=-.25)
    parser.add_argument("--gap-nm", type=float, default=0., help="change from nominal gap")
    parser.add_argument("--load-N", type=float, default=.5)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
