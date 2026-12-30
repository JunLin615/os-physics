"""Screen missed peaks of a symmetric damped discretization by interval residuals."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_band import fixture_patch


def envelope(field, drive, frequencies, alpha, beta, *, tolerance, budget, beta_edges=None):
    """Assume positive mass and nonnegative bulk stiffness on free DOFs.

    Linear displacement interpolation yields a cubic force residual.
    Reciprocity squares the residual in the collocated readout error.
    The resulting estimates assume exact arithmetic on symmetric matrices.
    """
    grid, p = np.asarray(frequencies, float), np.asarray(drive, float)
    if (grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all()
            or grid[0] <= 0 or not (np.diff(grid) > 0).all()
            or type(budget) is not int or budget < 0 or not 0 <= tolerance < np.inf
            or p.shape != (field["mass_free"].shape[0],) or not np.isfinite(p).all()
            or not np.any(p) or not 0 < alpha < np.inf or not 0 <= beta < np.inf):
        raise ValueError("check band, drive, positive mass damping and refinement settings")

    if beta_edges is not None:
        edges = np.asarray(beta_edges, float)
        if (edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all()
                or edges[0] < 0 or not (np.diff(edges) > 0).all()):
            raise ValueError("give increasing finite nonnegative bulk damping edges")

    def symmetric(key):
        a = field[key]
        return (a+a.T)*.5

    k, m = symmetric("tangent_free"), symmetric("mass_free")
    bulk = symmetric("bulk_free")
    c = alpha*m+beta*bulk
    samples, vectors, cells = {}, {}, {}

    def pencil(a, b, damping):
        # Middle quadratic Bernstein control of D on [a,b].
        return k-a*b*m+.5j*(a+b)*damping

    def energy(r, drag):
        z = drag.solve(r.real)+1j*drag.solve(r.imag)
        norm2 = np.vdot(r, z).real
        if not 0 <= norm2 < np.inf:
            raise ArithmeticError("check positive damping or conditioning")
        return norm2

    def sample(f):
        w = 2*np.pi*f
        d = pencil(w, w, c)
        q = splu(d.tocsc()).solve(p)
        r = p-d @ q
        h = q @ (p+r)
        error = energy(r, drag)/w
        if not np.isfinite([h, error]).all():
            raise ArithmeticError("nonfinite sample")
        samples[f] = dict(frequency_Hz=f, magnitude_m_N=abs(p @ q),
                          corrected_m_N=abs(h), error_m_N=error, lower_m_N=max(0., abs(h)-error))
        vectors[f] = q, r

    def upper(lo, hi, damping, factor, states):
        a, b = 2*np.pi*lo, 2*np.pi*hi
        x, r0 = states[lo]
        y, r3 = states[hi]
        middle = pencil(a, b, damping)
        r1 = p-(pencil(a, a, damping) @ y+2*(middle @ x))/3
        r2 = p-(2*(middle @ y)+pencil(b, b, damping) @ x)/3
        residual = [r0, r1, r2, r3]
        # H = X^T(p+r) + r^T D^{-1} r. Expand the first term in
        # degree four, then use convexity for |.| and r* C^{-1} r.
        values = np.zeros(5, complex)
        errors = np.zeros(5)
        for j, r in enumerate(residual):
            cost = energy(r, factor)/a
            for i, q in enumerate((x, y)):
                weight = (4-j if i == 0 else j+1)/4
                values[j+i] += weight*(q @ (p+r))
                errors[j+i] += weight*cost
        limit = np.max(abs(values)+errors)
        if not np.isfinite(limit):
            raise ArithmeticError("nonfinite envelope")
        return limit

    def drift(edge, best_frequency):
        # Keep the interpolant and the supporting direction fixed across
        # every beta. Corrected compliance is affine, energy is convex.
        damping = alpha*m+edge*bulk
        factor = splu(damping.tocsc())
        states = {}
        for f, (q, _) in vectors.items():
            w = 2*np.pi*f
            states[f] = q, p-pencil(w, w, damping) @ q
        q, r = states[best_frequency]
        h = p @ q
        direction = h.conjugate()/abs(h) if h else 1.
        lower = (direction*(q @ (p+r))).real-energy(r, factor)/(2*np.pi*best_frequency)
        if not np.isfinite(lower):
            raise ArithmeticError("nonfinite projected compliance")
        return {cell: upper(*cell, damping, factor, states)-lower for cell in cells}

    out = dict(alpha_per_s=alpha, beta_s=beta, tolerance_m_N=tolerance, budget=budget)
    try:
        drag = splu(c.tocsc())
        for f in grid:
            sample(f)
        for lo, hi in zip(grid, grid[1:]):
            cells[lo, hi] = upper(lo, hi, c, drag, vectors)
        for n in range(budget+1):
            best = max(samples.values(), key=lambda row: row["lower_m_N"])
            low = best["lower_m_N"]
            lo, hi = max(cells, key=cells.get)
            high = cells[lo, hi]
            if high < low:
                raise ArithmeticError("inverted amplitude interval")
            if high-low <= tolerance or n == budget:
                break
            mid = (lo+hi)/2
            if not lo < mid < hi:
                raise ArithmeticError("frequency resolution exhausted")
            sample(mid)
            cells[lo, mid] = upper(lo, mid, c, drag, vectors)
            cells[mid, hi] = upper(mid, hi, c, drag, vectors)
            del cells[lo, hi]
    except (ArithmeticError, RuntimeError) as exc:
        return dict(out, samples=list(samples.values()), unresolved=str(exc))

    possible = [dict(interval_Hz=[a, b], upper_m_N=v)
                for (a, b), v in sorted(cells.items()) if v >= low]
    if high-low > tolerance:
        out["unresolved"] = "amplitude gap exceeds tolerance"
    if beta_edges is not None:
        out["drift"] = []
        try:
            left = drift(edges[0], best["frequency_Hz"])
            for a, b in zip(edges, edges[1:]):
                right = drift(b, best["frequency_Hz"])
                # Strictly negative margins at both edges exclude this
                # frequency cell throughout the intervening damping slab.
                keep = [list(cell) for cell in sorted(cells)
                        if max(left[cell], right[cell]) >= 0]
                if not keep:
                    raise ArithmeticError("all frequency cells excluded")
                out["drift"].append(dict(beta_s=[a, b], possible_intervals_Hz=keep))
                left = right
        except (ArithmeticError, RuntimeError) as exc:
            out["drift_unresolved"] = str(exc)
    return dict(out, samples=[samples[f] for f in sorted(samples)], best=best,
                possible_maxima=possible, amplitude_m_N=[low, high])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--factor", type=int, choices=[1, 2], default=1)
    parser.add_argument("--budget", type=int, default=32)
    parser.add_argument("--tolerance", type=float, default=1.e-9, help="absolute gap (m/N)")
    parser.add_argument("--scale", type=float, default=1.)
    parser.add_argument("--scale-edges", type=float, nargs="+")
    args = parser.parse_args()
    edges = None if args.scale_edges is None else np.asarray(args.scale_edges)*1.02558e-6
    data, field, drive = fixture_patch(args.factor)
    if field is not None:
        data.update(envelope(field, drive, np.linspace(18000., 22000., 9),
                             635.18, args.scale*1.02558e-6,
                             tolerance=args.tolerance, budget=args.budget, beta_edges=edges))
    print(json.dumps(data, allow_nan=False))
