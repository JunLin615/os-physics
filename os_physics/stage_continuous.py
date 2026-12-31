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
          gaps_m, stops_N_m, scan_s, direction, initial_m=None, initial_m_s=None,
          restitution=None, controller=None, audit_s=None, max_events=1000):
    """Advance the nominal state and a fixed-clock variation between stop roots."""
    n, m, count = len(mass_kg), len(gaps_m), len(times_s)
    times = _numbers(times_s, (count,), "times_s")
    if (not n or count < 2 or times[0] != 0 or min(np.diff(times)) <= 0
            or not 0 < scan_s < np.inf):
        raise ValueError("give coordinates and an increasing clock from zero with positive scan_s")
    G = _numbers(normals, (m,n), "normals") if m else _numbers(normals, (0,), "normals").reshape(0,n)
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
    if restitution is not None:
        e, de = pair("restitution", restitution, (m,))
        if np.any((e <= 0) | (e > 1)):
            raise ValueError("isolated rebounds require 0 < restitution <= 1")
    if type(max_events) is not int or max_events < 1:
        raise ValueError("positive integer max_events required")
    if audit_s is not None and not 0 < audit_s <= scan_s:
        raise ValueError("positive audit_s no larger than scan_s required")
    if controller is not None:
        if set(controller) != {"gain_N_m", "gain_Ns_m", "queue_N"} or not len(controller["queue_N"]):
            raise ValueError("give two gains and a nonempty post-sample force queue")
        kp, dkp = pair("gain_N_m", controller["gain_N_m"], (n,n))
        kd, dkd = pair("gain_Ns_m", controller["gain_Ns_m"], (n,n))
        queue, dqueue = pair("queue_N", controller["queue_N"], (len(controller["queue_N"]),n))
    if seeds or not direction:
        raise ValueError("give a nonempty direction on mechanical data with fixed clock and normals")
    if (not np.array_equal(M,M.T) or not np.array_equal(dM,dM.T)
            or min(np.linalg.eigvalsh(M)) <= 0 or np.any(k < 0) or restitution is None and np.any(k == 0)):
        raise ValueError("require symmetric positive definite mass and positive penalty stiffness")

    y, dy = np.r_[q,v,1.], np.r_[dq,dv,0.]
    depth = G@q-gap
    if np.any(depth == 0):
        raise ValueError("start away from stop events")
    closed = depth > 0
    if restitution is not None and np.any(closed):
        raise ValueError("start rigid stops open")
    events, samples, uncertain = [], [], []
    probes = 0

    def generator(index):
        # On a fixed branch M a = F - K q - C v - G' diag(k) (G q - gap).
        w, dw = k*closed, dk*closed
        A = np.zeros((2*n+1,2*n+1))
        D = np.zeros_like(A)
        A[:n,n:2*n] = np.eye(n)
        block = A[n:2*n]
        block[:] = np.linalg.solve(M, np.c_[
            -K-G.T@(w[:,None]*G), -C, F[index]+held+G.T@(w*gap)])
        D[n:2*n] = np.linalg.solve(M, np.c_[
            -dK-G.T@(dw[:,None]*G), -dC, dF[index]+dheld+G.T@(dw*gap+w*dg)]-dM@block)
        return A,D

    for i, end in enumerate(times[1:]):
        t = times[i]
        held, dheld = (queue[0], dqueue[0]) if controller is not None else (0.,0.)
        while t < end:
            A,D = generator(i)

            def gaps(h):
                return G@(expm(A*h)@y)[:n]-gap

            def ambiguous(a,b):
                # On this trial branch, |y''(a+s)| <= exp(|A| h) |A² y(a)|.
                # A face is safe when speed keeps sign or depth cannot reach zero.
                nonlocal probes
                probes += 1
                h = b-a
                x = expm(A*a)@y
                vel = abs(G@x[n:2*n])
                with np.errstate(over="ignore", invalid="ignore"):
                    bound = abs(G)@(expm(abs(A)*h)@abs(A@(A@x)))[:n]
                depth = abs(G@x[:n]-gap)
                safe = (vel > h*bound) | (depth > h*(vel+.5*h*bound))
                return np.flatnonzero(~safe).tolist()

            left, hit = 0., None
            while m and left < end-t:
                right = min(end-t, left+scan_s)
                if not left < right:
                    raise ValueError("scan clock unresolved")
                if audit_s is not None:
                    while bad := ambiguous(left,right):
                        mid = (left+right)/2
                        if right-left <= audit_s or probes >= 10000 or not left < mid < right:
                            uncertain.append(dict(window_s=[float(t+left),float(t+right)],stops=bad))
                            break
                        right = mid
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
                if len(events) >= max_events:
                    raise ValueError("event budget exceeded, check for accumulating rebounds")
                moving = dy+(A@y)*shift
                event = dict(time_s=float(t), stop=hit, closing=bool(not closed[hit]),
                             shift_s=float(shift), speed_m_s=float(speed),
                             moving_delta_m=moving[:n].tolist(),
                             moving_delta_m_s=moving[n:2*n].tolist())
                if restitution is None:
                    closed[hit] = ~closed[hit]
                else:
                    # Differentiate the reset at the moving time, then
                    # pull it back to the fixed clock with the outgoing field.
                    g = G[hit]
                    u = np.linalg.solve(M,g)
                    du = np.linalg.solve(M,-dM@u)
                    ds = g@moving[n:2*n]
                    p = (1+e[hit])*speed/(g@u)
                    dp = ((1+e[hit])*ds+de[hit]*speed-p*(g@du))/(g@u)
                    y[n:2*n] -= p*u
                    moving[n:2*n] -= dp*u+p*du
                    dy = moving-(A@y)*shift
                    event.update(impulse_N_s=float(p), delta_impulse_N_s=float(dp),
                                 loss_J=float(.5*(1-e[hit])*p*speed),
                                 delta_loss_J=float(.5*((1-e[hit])*(dp*speed+p*ds)-de[hit]*p*speed)),
                                 outgoing_m_s=float(g@y[n:2*n]),
                                 outgoing_moving_delta_m_s=moving[n:2*n].tolist())
                events.append(event)
        samples.append(dict(time_s=float(end), q_m=y[:n].tolist(), v_m_s=y[n:2*n].tolist(),
                            delta_m=dy[:n].tolist(), delta_m_s=dy[n:2*n].tolist()))
        if controller is not None:
            q, v = y[:n], y[n:2*n]
            command = -kp@q-kd@v
            delta = -kp@dy[:n]-kd@dy[n:2*n]-dkp@q-dkd@v
            queue = np.vstack((queue[1:],command))
            dqueue = np.vstack((dqueue[1:],delta))
            samples[-1].update(queue_N=queue.tolist(), delta_queue_N=dqueue.tolist(),
                               held_N=held.tolist(), delta_held_N=dheld.tolist())
    return dict(events=events, samples=samples, scan_s=scan_s,
                audit_s=audit_s, audit_probes=probes, uncertain_windows=uncertain)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    print(json.dumps(solve(**project.loads(parser.parse_args().job.read_text())), allow_nan=False))
