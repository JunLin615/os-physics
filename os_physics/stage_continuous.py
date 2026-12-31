"""Continuous reference and event-time derivatives for reduced translational stages."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import brentq

from . import project
from .stage_stack import _numbers


def solve(*, mass_kg, stiffness_N_m, damping_Ns_m, times_s, force_N, normals,
          gaps_m, stops_N_m, scan_s, direction, initial_m=None, initial_m_s=None):
    """Advance the nominal state and a fixed-clock variation between stop roots."""
    n, m, count = len(mass_kg), len(gaps_m), len(times_s)
    times = _numbers(times_s, (count,), "times_s")
    if (not n or not m or count < 2 or times[0] != 0 or min(np.diff(times)) <= 0
            or not 0 < scan_s < np.inf):
        raise ValueError("give coordinates, stops and an increasing clock from zero with positive scan_s")
    G = _numbers(normals, (m,n), "normals")
    if np.any(np.linalg.norm(G, axis=1) == 0):
        raise ValueError("nonzero stop rows required")
    seeds = dict(direction)

    def pair(key, value, shape):
        return (_numbers(value, shape, key),
                _numbers(seeds.pop(key, np.zeros(shape)), shape, key))

    M, dM = pair("mass_kg", mass_kg, (n,n))
    K, dK = pair("stiffness_N_m", stiffness_N_m, (n,n))
    C, dC = pair("damping_Ns_m", damping_Ns_m, (n,n))
    F, dF = pair("force_N", force_N, (count-1,n))
    gap, dg = pair("gaps_m", gaps_m, (m,))
    k, dk = pair("stops_N_m", stops_N_m, (m,))
    q, dq = pair("initial_m", np.zeros(n) if initial_m is None else initial_m, (n,))
    v, dv = pair("initial_m_s", np.zeros(n) if initial_m_s is None else initial_m_s, (n,))
    if seeds or not direction:
        raise ValueError("give a nonempty direction on mechanical data with fixed clock and normals")
    if (not np.array_equal(M,M.T) or not np.array_equal(dM,dM.T)
            or min(np.linalg.eigvalsh(M)) <= 0 or min(k) <= 0):
        raise ValueError("require symmetric positive definite mass and positive stop stiffness")

    y, dy = np.r_[q,v,1.], np.r_[dq,dv,0.]
    depth = G@q-gap
    if np.any(depth == 0):
        raise ValueError("start away from stop events")
    closed = depth > 0
    events, samples = [], []

    def generator(index):
        # On a fixed branch M a = F - K q - C v - G' diag(k) (G q - gap).
        w, dw = k*closed, dk*closed
        A = np.zeros((2*n+1,2*n+1))
        D = np.zeros_like(A)
        A[:n,n:2*n] = np.eye(n)
        block = A[n:2*n]
        block[:] = np.linalg.solve(M, np.c_[
            -K-G.T@(w[:,None]*G), -C, F[index]+G.T@(w*gap)])
        D[n:2*n] = np.linalg.solve(M, np.c_[
            -dK-G.T@(dw[:,None]*G), -dC, dF[index]+G.T@(dw*gap+w*dg)]-dM@block)
        return A,D

    for i, end in enumerate(times[1:]):
        t = times[i]
        while t < end:
            A,D = generator(i)

            def gaps(h):
                return G@(expm(A*h)@y)[:n]-gap

            left, hit = 0., None
            while left < end-t:
                right = min(end-t, left+scan_s)
                if not left < right:
                    raise ValueError("scan clock unresolved")
                candidate = gaps(right)
                changed = np.flatnonzero(np.where(closed, candidate <= 0, candidate >= 0))
                if len(changed):
                    roots = sorted((brentq(lambda a: gaps(a)[j], left, right,
                                            xtol=np.finfo(float).tiny), int(j)) for j in changed)
                    h, hit = roots[0]
                    if (not t < t+h < end or len(roots) > 1 and
                            roots[1][0]-h <= 16*np.spacing(t+h)):
                        raise ValueError("unresolved or coincident event, refine the scan and command clock")
                    break
                left = right
            else:
                h = end-t

            # Scale velocity by the interval so displacement and velocity
            # blocks have comparable size in the exponential derivative.
            scale = np.ones(2*n+1)
            scale[n:2*n] = h
            ratio = scale[:,None]/scale[None,:]
            L = expm_frechet(A*h*ratio, D*h*ratio, compute_expm=False)
            P = expm(A*h)
            y, dy = P@y, P@dy+(L@(scale*y))/scale
            t = end if hit is None else t+h
            if hit is not None:
                speed = G[hit]@y[n:2*n]
                if (speed if not closed[hit] else -speed) <= 0:
                    raise ValueError("unresolved tangency or multiple crossings in one scan")
                shift = (dg[hit]-G[hit]@dy[:n])/speed
                closed[hit] = ~closed[hit]
                # Penalty force is zero at contact. The vector field is
                # continuous, so only the moving-root state adds f * dt.
                moving = dy+(A@y)*shift
                events.append(dict(time_s=float(t), stop=hit, closing=bool(closed[hit]),
                                   shift_s=float(shift), speed_m_s=float(speed),
                                   moving_delta_m=moving[:n].tolist(),
                                   moving_delta_m_s=moving[n:2*n].tolist()))
        samples.append(dict(time_s=float(end), q_m=y[:n].tolist(), v_m_s=y[n:2*n].tolist(),
                            delta_m=dy[:n].tolist(), delta_m_s=dy[n:2*n].tolist()))
    return dict(events=events, samples=samples, scan_s=scan_s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
