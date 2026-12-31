"""Continuous reference and event-time derivatives for reduced translational stages."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import brentq, nnls

from . import project
from .stage_stack import _numbers


def _compressive(W, rhs):
    """Strict active set for W p >= rhs, p >= 0, p · (W p - rhs) = 0."""
    if np.linalg.matrix_rank(W) < len(rhs):
        raise ValueError("contact normals must be independent")
    full = np.linalg.solve(W, rhs)
    if np.all(full > 0):
        return np.ones(len(rhs), bool), full
    # Solve the convex quadratic via a triangular least-squares factor,
    # then re-solve the selected equations without a regularization.
    L = np.linalg.cholesky(W)
    use = nnls(L.T, np.linalg.solve(L, rhs))[0] > 0
    p = np.zeros_like(rhs)
    p[use] = np.linalg.solve(W[np.ix_(use,use)], rhs[use])
    if np.any(p[use] <= 0) or np.any((W@p-rhs)[~use] <= 0):
        raise ValueError("indeterminate reaction or impulse branch")
    return use, p


def solve(*, mass_kg, stiffness_N_m, damping_Ns_m, times_s, force_N, normals,
          gaps_m, stops_N_m, scan_s, direction, initial_m=None, initial_m_s=None,
          restitution=None, controller=None, audit_s=None, max_events=1000, initial_captured=None):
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
        if np.any((e < 0) | (e > 1)) or np.any(de[e == 0]):
            raise ValueError("use restitution in [0,1] with fixed zero coefficients")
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
    plastic = restitution is not None and np.any(e == 0)
    seated = np.zeros(m, bool)
    if initial_captured is not None:
        seated = np.asarray(initial_captured)
        if (not plastic or seated.shape != (m,) or seated.dtype != bool
                or np.any(e[seated]) or np.any(depth[seated])
                or np.any(G[seated]@v) or np.any((G@dq-dg)[seated]) or np.any(G[seated]@dv)):
            raise ValueError("initial_captured needs plastic stops with seated state and tangent direction")
    if np.any((depth == 0) & ~seated):
        raise ValueError("start away from stop events")
    closed = depth > 0
    if restitution is not None and np.any(closed):
        raise ValueError("start rigid stops open or seated")
    closed |= seated
    events, samples, uncertain = [], [], []
    probes = 0

    depth_row = np.c_[G, np.zeros_like(G), -gap]
    depth_delta = np.zeros_like(depth_row)
    depth_delta[:,-1] = -dg
    def generator(index, *, select=False):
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
        if not plastic or not closed.any():
            return A,D,depth_row,depth_delta
        # At a discontinuity, allow a subset to lift off. Between roots
        # retain the signed reaction even beyond zero for root finding.
        H, dH = depth_row.copy(), depth_delta.copy()
        rows = G[closed]
        U = np.linalg.solve(M, rows.T)
        if select:
            use, _ = _compressive(rows@U, rows@block@y)
            closed[closed] = use
            if not use.any():
                return A,D,H,dH
            rows, U = rows[use], U[:,use]
        dU = np.linalg.solve(M, -dM@U)
        W = rows@U
        H[closed] = np.linalg.solve(W, rows@block)
        dH[closed] = np.linalg.solve(W, rows@(D[n:2*n]-dU@H[closed]))
        block -= U@H[closed]
        D[n:2*n] -= dU@H[closed]+U@dH[closed]
        return A,D,H,dH

    def releases(previous, cause, shift):
        for j in np.flatnonzero(previous & ~closed):
            if len(events) >= max_events:
                raise ValueError("event budget exceeded")
            events.append(dict(time_s=float(t), stop=int(j), closing=False,
                               shift_s=float(shift), release=cause))

    for i, end in enumerate(times[1:]):
        t = times[i]
        held, dheld = (queue[0], dqueue[0]) if controller is not None else (0.,0.)
        while t < end:
            previous = closed.copy()
            A,D,H,dH = generator(i, select=t == times[i])
            releases(previous, "command", 0.)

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
                if plastic and closed[group].any():
                    if not closed[group].all():
                        raise ValueError("simultaneous reaction release and impact unresolved")
                    rates = H[group]@(A@y)
                    if np.any(rates >= 0) or len(events)+len(group) > max_events:
                        raise ValueError("unresolved release or event budget exceeded")
                    shifts = -(dH[group]@y+H[group]@dy)/rates
                    if np.max(abs(shifts-shifts[0])) > 64*np.spacing(max(abs(shifts[0]),abs(t))):
                        raise ValueError("direction splits simultaneous release times")
                    for j,shift,rate in zip(group,shifts,rates):
                        events.append(dict(time_s=float(t),stop=j,closing=False,release="reaction",
                                           shift_s=float(shift),rate_N_s=float(rate)))
                    closed[group] = False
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
                    # A new impulse may load an already seated face or
                    # separate it. Include its zero approach speed in the solve.
                    previous = closed.copy()
                    old = np.flatnonzero(closed)
                    joint = np.r_[group,old]
                    rows = G[joint]
                    U = np.linalg.solve(M,rows.T)
                    dU = np.linalg.solve(M,-dM@U)
                    W = rows@U
                    ds = rows@moving[n:2*n]
                    ds[len(group):] = 0
                    speeds = np.r_[speeds,np.zeros(len(old))]
                    # An exactly disconnected seated block stays in place
                    # with zero impulse. Require first-order decoupling too.
                    coupled = np.arange(len(joint)) < len(group)
                    adjacency = (W != 0) | (rows@dU != 0)
                    while np.any((more := adjacency@coupled) & ~coupled):
                        coupled |= more
                    use = np.ones(len(joint), bool)
                    p = np.zeros(len(joint))
                    use[coupled], p[coupled] = _compressive(
                        W[np.ix_(coupled,coupled)], ((1+e[joint])*speeds)[coupled])
                    if not use[:len(group)].all():
                        raise ValueError("simultaneous impact requires strictly compressive impulses")
                    dp = np.zeros_like(p)
                    rhs = (1+e[joint])*ds+de[joint]*speeds-rows@dU@p
                    dp[use] = np.linalg.solve(W[np.ix_(use,use)],rhs[use])
                    y[n:2*n] -= U@p
                    moving[n:2*n] -= U@dp+dU@p
                    outgoing = A
                    if plastic:
                        closed[joint] = use & (e[joint] == 0)
                        outgoing = generator(i,select=True)[0]
                        releases(previous,"impact",shift)
                        if len(events)+len(group) > max_events:
                            raise ValueError("event budget exceeded")
                        if len(old):
                            event["support_impulses"] = [
                                dict(stop=int(stop), impulse_N_s=float(p[j]),
                                     delta_impulse_N_s=float(dp[j]))
                                for j,stop in enumerate(old,len(group))]
                    dy = moving-(outgoing@y)*shift
                    for j,stop in enumerate(group):
                        if j:
                            event.pop("support_impulses",None)
                        if plastic:
                            event["captured"] = bool(closed[stop])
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
            def report(x):
                return x[0].item() if m == 1 else x.tolist()
            samples[-1].update(captured=report(closed),
                reaction_N=report(np.where(closed,H@y,0.)),
                delta_reaction_N=report(np.where(closed,dH@y+H@dy,0.)))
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


def branches(job, epsilon):
    """Replay both sides of a simultaneous event without assuming a common derivative."""
    if not 0 < epsilon < np.inf:
        raise ValueError("positive finite epsilon required")
    case = deepcopy(job)
    direction = case.pop("direction")
    if not direction:
        raise ValueError("nonempty direction required")
    case["direction"] = {key: np.zeros_like(value,dtype=float) for key,value in direction.items()}
    nominal = solve(**case)
    output = dict(epsilon=epsilon, nominal=nominal)
    for side,step in [("forward",epsilon),("backward",-epsilon)]:
        varied = deepcopy(case)
        for key,value in direction.items():
            container = varied["controller"] if key in {"gain_N_m","gain_Ns_m","queue_N"} else varied
            base = container.get(key)
            if base is None:
                base = np.zeros(len(case["mass_kg"]))
            container[key] = np.asarray(base)+step*_numbers(value,np.shape(base),key)
        result = solve(**varied)
        secants = []
        for row,ref in zip(result["samples"],nominal["samples"],strict=True):
            secants.append({k: ((np.asarray(row[k])-ref[k])/step).tolist()
                            for k in ("q_m","v_m_s","reaction_N","held_N","queue_N") if k in row})
        output[side] = dict(replay=result, secants=secants)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("--branches",type=float)
    args = parser.parse_args()
    job = project.loads(args.job.read_text())
    result = solve(**job) if args.branches is None else branches(job,args.branches)
    print(json.dumps(result, allow_nan=False))
