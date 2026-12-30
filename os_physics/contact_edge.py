"""Integrate contact spring storage crossing the boundary of a moving chart."""
import numpy as np

from . import overlap
from .contact_partner import crossings


def _boundary(ids):
    edges = {}
    for face in ids:
        for a, b in zip(face, np.roll(face, -1)):
            if (b, a) in edges:
                del edges[b, a]
            else:
                edges[a, b] = None
    return np.array(list(edges), dtype=int)


def _section(a, b, va, vb, fa, edges, ref):
    # Edge velocity is per normalized time. The inward component times
    # current edge length is the rate at which shoe points leave.
    tri, inverse, area = overlap._surface(a[:, 1:], fa, 1)
    rates = np.zeros((2, 3))
    for e in edges:
        y = b[e, 1:]
        for i, f in enumerate(fa):
            N = overlap._shape(tri[i], inverse[i], y)
            flow = overlap._cross(y[1]-y[0], vb[e, 1:]-N @ va[f, 1:])*ref[i]/area[i]
            gap = N @ a[f, 0]-b[e, 0]
            fields = np.column_stack([N, flow, gap])
            # Split every affine sign along the edge, then integrate
            # |flow|, |flow| I(gap>0) and |flow| gap_+² exactly.
            slope = fields[1]-fields[0]
            change = slope != 0.
            cuts = np.unique(np.clip(np.r_[0., 1., -fields[0, change]/slope[change]], 0., 1.))
            for l, r in zip(cuts, cuts[1:]):
                mid, half = (l+r)/2, (r-l)/2
                if (fields[0, :3]+mid*slope[:3]).min() < 0.:
                    continue
                for t in (mid-half/np.sqrt(3), mid+half/np.sqrt(3)):
                    rate, d = fields[0, 3:]+t*slope[3:]
                    rates[int(rate < 0.)] += half*abs(rate)*np.array([1., d > 0., max(d, 0.)**2])
    return rates


def storage(reference_yz_m, shoe_faces, shoe_xyz_m, platen_faces, platen_xyz_m,
            kn_Pa_m, kt_Pa_m, mu, order=4):
    """Two affine endpoints in xyz, linear springs per reference shoe area.

    Both projected charts must stay injective and positively oriented.
    Count repeated exits and entries separately. Shear uses only the
    Coulomb bound on the covered side. No conversion to heat is assumed.
    """
    a, b = np.asarray(shoe_xyz_m, float), np.asarray(platen_xyz_m, float)
    if (a.ndim != 3 or b.ndim != 3 or len(a) != 2 or len(b) != 2
            or not 0. < kn_Pa_m < np.inf or not 0. < kt_Pa_m < np.inf
            or not 0. <= mu < np.inf or type(order) is not int or order < 1):
        raise ValueError("two states, positive stiffnesses and order, nonnegative friction required")
    _, fa = overlap._mesh(a[0], shoe_faces)
    _, fb = overlap._mesh(b[0], platen_faces)
    ref = overlap._surface(overlap._array(reference_yz_m, (a.shape[1], 2), "reference_yz_m"),
                           fa, 1)[2]
    edges = _boundary(fb)
    cuts = {0., 1.}
    for x, f, points in ((a, fa, b), (b, fb, a)):
        for p in points.transpose(1, 0, 2):
            cuts.update(s["end_s"] for s in crossings(x, f, p, 1.))
    va, vb = a[1]-a[0], b[1]-b[0]
    xi, w = np.polynomial.legendre.leggauss(order)
    totals = np.zeros((2, 3))
    knots = sorted(cuts)
    for l, r in zip(knots, knots[1:]):
        half = (r-l)/2
        for t, weight in zip((l+r)/2+half*xi, w):
            totals += half*weight*_section(a[0]+t*va, b[0]+t*vb, va, vb, fa, edges, ref)
    return {k: dict(area_m2=float(area), loaded_m2=float(loaded),
                    normal_J=float(.5*kn_Pa_m*square),
                    shear_cap_J=float(.5*(mu*kn_Pa_m)**2/kt_Pa_m*square))
            for k, (area, loaded, square) in zip(("exit", "entry"), totals)}
