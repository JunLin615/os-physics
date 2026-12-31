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
        if np.any((e < 0) | (e > 1)) or np.any(e == 0) and (m != 1 or de[0]):
            raise ValueError("use positive restitution up to one or one fixed zero coefficient")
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

    plastic = restitution is not None and m == 1 and e[0] == 0
    depth_row = np.c_[G, np.zeros_like(G), -gap]
    depth_delta = np.zeros_like(depth_row)
    depth_delta[:,-1] = -dg
    if plastic:
        normal = G[0]
        u = np.linalg.solve(M,normal)
        du = np.linalg.solve(M,-dM@u)
        mobility = normal@u

    def generator(index):
        # On a fixed branch M a = F - K q - C v - G' diag(k) (G q - gap).
        w, dw = (k*closed, dk*closed) if restitution is None else (np.zeros(m),np.zeros(m))
        A = np.zeros((2*n+1,2*n+1))
        D = np.zeros_like(A)
        A[:n,n:2*n] = np.eye(n)
        block = A[n:2*n]
        block[:] = np.linalg.solve(M, np.c_[
            -K-G.T@(w[:,None]*G), -C, F[index]+held+G.T@(w*gap)])
        D[n:2*n] = np.linalg.solve(M, np.c_[
            -dK-G.T@(dw[:,None]*G), -dC, dF[index]+dheld+G.T@(dw*gap+w*dg)]-dM@block)
        if plastic and closed[0]:
            # Enforce zero normal acceleration. The release guard is the
            # signed reaction, including its explicit parameter variation.
            H = G@block/mobility
            dH = (G@D[n:2*n]-(normal@du)*H)/mobility
            block -= u[:,None]*H
            D[n:2*n] -= du[:,None]*H+u[:,None]*dH
            return A,D,H,dH
        return A,D,depth_row,depth_delta

    for i, end in enumerate(times[1:]):
        t = times[i]
        held, dheld = (queue[0], dqueue[0]) if controller is not None else (0.,0.)
        while t < end:
            A,D,H,dH = generator(i)
            if plastic and closed[0] and (H@y)[0] <= 0:
                if (H@y)[0] == 0 or len(events) >= max_events:
                    raise ValueError("indeterminate reaction or event budget exceeded")
                closed[0] = False
                events.append(dict(time_s=float(t), stop=0, closing=False, shift_s=0.,
                                   release="command"))
                A,D,H,dH = generator(i)

            def gaps(h):
                return H@(expm(A*h)@y)

            def ambiguous(a,b):
                # On this trial branch, |y''(a+s)| <= exp(|A| h) |A² y(a)|.
                # A face is safe when speed keeps sign or depth cannot reach zero.
                nonlocal probes
                probes += 1
                h = b-a
                x = expm(A*a)@y
                vel = abs(H@(A@x))
                with np.errstate(over="ignore", invalid="ignore"):
                    bound = abs(H)@(expm(abs(A)*h)@abs(A@(A@x)))
                depth = abs(H@x)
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
                    group = [j for root,j in roots if root-h <= 16*np.spacing(t+h)]
                    if not t < t+h < end or len(group) > 1 and restitution is None:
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
                if plastic and closed[0]:
                    rate = H[0]@(A@y)
                    if rate >= 0 or len(events) >= max_events:
                        raise ValueError("unresolved release or event budget exceeded")
                    shift = -(dH[0]@y+H[0]@dy)/rate
                    events.append(dict(time_s=float(t),stop=0,closing=False,release="reaction",
                                       shift_s=float(shift),rate_N_s=float(rate)))
                    # The free and constrained fields agree at zero reaction.
                    closed[0] = False
                    continue
                speed = G[hit]@y[n:2*n]
                if (speed if not closed[hit] else -speed) <= 0:
                    raise ValueError("unresolved tangency or multiple crossings in one scan")
                shift = (dg[hit]-G[hit]@dy[:n])/speed
                if len(events)+len(group) > max_events:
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
                    rows = G[group]
                    speeds = rows@y[n:2*n]
                    if np.any(speeds <= 0):
                        raise ValueError("need transverse closing normals")
                    shifts = (dg[group]-rows@dy[:n])/speeds
                    if len(group) > 1 and np.max(abs(shifts-shift)) > 64*np.spacing(max(abs(shift),abs(t))):
                        raise ValueError("direction splits simultaneous impact times")
                    U = np.linalg.solve(M,rows.T)
                    dU = np.linalg.solve(M,-dM@U)
                    W = rows@U
                    if np.linalg.matrix_rank(W) < len(group):
                        raise ValueError("impact normals must be independent")
                    ds = rows@moving[n:2*n]
                    p = np.linalg.solve(W,(1+e[group])*speeds)
                    if min(p) <= 0:
                        raise ValueError("simultaneous impact requires strictly compressive impulses")
                    dp = np.linalg.solve(W,(1+e[group])*ds+de[group]*speeds-rows@dU@p)
                    y[n:2*n] -= U@p
                    moving[n:2*n] -= U@dp+dU@p
                    outgoing = A
                    if plastic:
                        closed[0] = True
                        constrained,_,reaction,_ = generator(i)
                        value = (reaction@y)[0]
                        if value == 0:
                            raise ValueError("indeterminate reaction after capture")
                        closed[0] = bool(value > 0)
                        event["captured"] = bool(closed[0])
                        if closed[0]:
                            outgoing = constrained
                    dy = moving-(outgoing@y)*shift
                    for j,stop in enumerate(group):
                        loss = .5*(1-e[stop])*p[j]*speeds[j]
                        change = .5*((1-e[stop])*(dp[j]*speeds[j]+p[j]*ds[j])
                                     -de[stop]*p[j]*speeds[j])
                        events.append(dict(event,stop=stop,speed_m_s=float(speeds[j]),
                            impulse_N_s=float(p[j]), delta_impulse_N_s=float(dp[j]),
                            loss_J=float(loss), delta_loss_J=float(change),
                            outgoing_m_s=float(G[stop]@y[n:2*n]),
                            outgoing_moving_delta_m_s=moving[n:2*n].tolist()))
                    continue
                events.append(event)
        samples.append(dict(time_s=float(end), q_m=y[:n].tolist(), v_m_s=y[n:2*n].tolist(),
                            delta_m=dy[:n].tolist(), delta_m_s=dy[n:2*n].tolist()))
        if plastic:
            samples[-1].update(captured=bool(closed[0]),
                reaction_N=float(H[0]@y) if closed[0] else 0.,
                delta_reaction_N=float(dH[0]@y+H[0]@dy) if closed[0] else 0.)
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
