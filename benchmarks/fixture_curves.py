"""Split the Q2 shoe at quadratic roots in each transverse slice."""
import json

import numpy as np
from scipy import sparse as sp



def _roots(coeff):
    tol = 8*np.finfo(float).eps*np.max(abs(coeff))
    coeff = np.polynomial.polynomial.polytrim(coeff, tol)
    if len(coeff) == 3:
        c, b, a = coeff
        disc = b*b-4*a*c
        if disc <= 0:
            return [] if disc < 0 else [t for t in [-b/(2*a)] if -1 < t < 1]
        q = -.5*(b+np.copysign(np.sqrt(disc), b))
        return sorted(t for t in (q/a, c/q) if -1 < t < 1)
    return sorted(t.real for t in np.polynomial.polynomial.polyroots(coeff)
                  if t.imag == 0 and -1 < t.real < 1)


def _shape(s):
    return np.stack([s*(s-1)/2, 1-s*s, s*(s+1)/2], axis=-1)


def patch(values, order, *, half_face=None):
    """Reference square [-1,1]^2. Return Q2 rows and active weights."""
    transform = np.array([[0., 1., 0.], [-.5, 0., .5], [.5, -1., .5]])
    c, b, a = (transform @ values @ transform.T).T
    # Topology can change at tangency or where a root exits the square.
    cuts = sorted({-1., 1., *_roots(c+b+a), *_roots(c-b+a),
                   *_roots(np.convolve(b, b)-4*np.convolve(a, c))})
    if half_face is not None:
        if half_face not in ("lower", "upper"):
            raise ValueError("expected lower or upper triangle")
        # A root can cross the diagonal at y=x.
        diagonal = np.polynomial.polynomial.polyadd(
            np.r_[c, 0., 0.], np.r_[0., b, 0.]+np.r_[0., 0., a])
        cuts = sorted(set(cuts).union(_roots(diagonal)))
    outer, weights = np.polynomial.legendre.leggauss(order)
    inner, wi = np.polynomial.legendre.leggauss(4)
    rows, areas = [], []
    for left, right in zip(cuts, cuts[1:]):
        half = (right-left)/2
        for x, wx in zip(left+half*(1+outer), half*weights):
            coeff = np.array([1., x, x*x]) @ np.column_stack((c, b, a))
            lo = x if half_face == "upper" else -1.
            hi = x if half_face == "lower" else 1.
            bounds = [lo, *(r for r in _roots(coeff) if lo < r < hi), hi]
            for lo, hi in zip(bounds, bounds[1:]):
                mid = (hi+lo)/2
                if np.polynomial.polynomial.polyval(mid, coeff) <= 0:
                    continue
                y = mid+inner*(hi-lo)/2
                rows.extend(np.einsum("i,kj->kij", _shape(x), _shape(y)).reshape(4, 9))
                areas.extend(wx*wi*(hi-lo)/2)
    return np.array(rows).reshape(-1, 9), np.array(areas)


def rule(values, plane, order):
    grid = np.arange(len(values)).reshape(2*plane+1, 4*plane+1)
    indices, rows, areas = [], [], []
    for i in range(plane):
        for j in range(2*plane):
            ids = grid[2*i:2*i+3, 2*j:2*j+3]
            local, weights = patch(values[ids], order)
            indices.extend(np.tile(ids.ravel(), len(weights)))
            rows.extend(local.ravel())
            areas.extend(weights)
    B = sp.csr_matrix((rows, indices, 9*np.arange(len(areas)+1)),
                      shape=(len(areas), len(values)))
    return B, np.asarray(areas)*.002*.008/(8*plane**2)


def compare(plane, layers, orders=(6, 12, 20)):
    from .fixture_hex import Fixture
    fixture = Fixture(plane, layers, 12)
    trials = []
    for order in (None, *orders):
        try:
            r = fixture.solve(17.21, curve_order=order)
            trials.append(dict(order=order, tilt_nrad=r["tilt_rad"]*1e9,
                               force_mN=r["compression_N"]*1e3, balance_W=r["balance_W"],
                               mismatch_nm=r["mismatch_nm"], net_N=r["net_N"]))
        except ArithmeticError as exc:
            trials.append(dict(order=order, unresolved=str(exc)))
    return dict(plane=plane, layers=layers, trials=trials)


if __name__ == "__main__":
    for p in (1, 2, 3):
        print(json.dumps(compare(p, 4)), flush=True)
