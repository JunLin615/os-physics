"""Characteristic liquid paths over a monotone stroke with implicit finite walls."""
from math import expm1

import numpy as np


def prepare(columns, segments, walls, capacities, h, cv, dt, dv, feeds, full, filled, clock, islands=(), moving=()):
    """Integrate parcels including their travel before spilling and after entering."""
    n = len(segments)
    bounds = np.cumsum([0.]+[s["volume_m3"] for s in segments])
    rate = [a*s["wall_m2"]/(cv*s["volume_m3"]) for a,s in zip(h,segments)]
    nodes, weights = np.polynomial.legendre.leggauss(8)
    # Last coefficient is the constant in an affine function of final walls.
    heat = np.zeros((n,n+1))
    exposure = np.zeros(n)
    parcels = [[],[]]
    ports = np.zeros((2,n+1))
    def paths():
        for i,col in enumerate(columns):
            if full and i!=int(dv[0]<0):
                continue
            d = dv[i]
            if full and i:
                col = columns[0][::-1]
            if d>0:
                ports[i,-1] = d*feeds[i]
                col = [(d,feeds[i])]+col
            yield i,col,d,-max(d,0.),lambda f:clock(i,f),None
        for island,path in zip(islands,moving):
            from scipy.optimize import brentq
            d = path(dt)
            def when(f):
                if f == 0 or f == 1:
                    return f*dt
                return brentq(lambda t:path(t)/d-f,0.,dt)
            yield 0,island[1],d,island[0],when,island

    detached = []
    for i,col,d,start,when,island in paths():
        points = bounds[-1]-bounds[::-1] if i else bounds
        cuts = np.unique(np.r_[points,points-d])
        for vol,temp in col:
            stop = start+vol
            edges = [start,*cuts[(cuts>start)&(cuts<stop)],stop]
            start = stop
            for lo,hi in zip(edges,edges[1:]):
                mid = .5*(lo+hi)
                mean = np.zeros(n+1)
                for node,weight in zip(nodes,weights):
                    x = mid+node*.5*(hi-lo)
                    expr = np.zeros(n+1)
                    expr[-1] = temp
                    for k in (range(n) if d>=0 else reversed(range(n))):
                        j = n-1-k if i else k
                        a,b = points[k:k+2]
                        if d:
                            first,last = sorted(((a-x)/d,(b-x)/d))
                            if first>=1 or last<=0:
                                continue
                            elapsed = when(min(last,1.))-when(max(first,0.))
                        elif a<=x<b:
                            elapsed = dt
                        else:
                            continue
                        delta = -expr.copy()
                        delta[j] += 1
                        delta *= -expm1(-rate[j]*elapsed)
                        expr += delta
                        heat[j] += .5*(hi-lo)*weight*cv*delta
                        exposure[j] += .5*(hi-lo)*weight*elapsed
                    mean += .5*weight*expr
                if island is not None:
                    detached.append((island[1], float(hi-lo), mean))
                elif 0<=mid+d<points[-1]:
                    parcels[i].append((float(hi-lo),mean))
                else:
                    ports[1-i if full else i] -= (hi-lo)*mean
    # Both faces of an isolated horizontal slug see the same pressure.
    stationary = []
    for start, part in ([] if moving else islands):
        x = start
        for v, temp in part:
            for j, (a, b) in enumerate(zip(bounds, bounds[1:])):
                width = float(min(b, x+v)-max(a, x))
                if width <= 0:
                    continue
                delta = np.zeros(n+1)
                delta[j], delta[-1] = 1., -temp
                delta *= -expm1(-rate[j]*dt)
                heat[j] += width*cv*delta
                exposure[j] += width*dt
                stationary.append((part, width, temp, delta))
            x += v
    lhs = np.diag(capacities)+heat[:,:n]
    rhs = np.multiply(capacities,walls)-heat[:,-1]

    def finish(solution):
        if not np.all(np.isfinite(solution)&(solution>0)):
            raise ValueError("unresolved wet walls")
        walls[:] = solution.tolist()
        coeff = np.r_[solution,1.]
        for _, part in islands:
            part.clear()
        for island,path in zip(islands,moving):
            island[0] += path(dt)
        for part,width,expr in detached:
            part.append([width, float(expr@coeff)])
        for part, width, temp, delta in stationary:
            part.append([width, float(temp+delta@coeff)])
        liquid = [[(v,float(expr@coeff)) for v,expr in col] for col in parcels]
        if filled:
            liquid = [liquid[0]+liquid[1][::-1],[]]
        return liquid,(ports@coeff).tolist(),(heat@coeff).tolist(),exposure.tolist()

    return lhs, rhs, finish


def _couple(graph, state, command, dt, liner, rhs):
    from scipy.sparse import block_diag, diags, coo_matrix
    from scipy.sparse.linalg import spsolve

    old = np.asarray(state["temperature_K"])
    cap = np.asarray(graph["capacity_J_K"])
    power = np.asarray(graph["power_W"][command])
    if (old.ndim!=1 or cap.shape!=old.shape or power.shape!=old.shape
            or not np.all((cap>0)&(old>0))):
        raise ValueError("check solid heat capacities, temperatures and loads")
    matrix = block_diag((diags(cap),liner),format="csr")
    i,j,g = np.asarray(graph["links"]).T
    if (np.any(g<=0) or np.any(i!=i.astype(int)) or np.any(j!=j.astype(int))):
        raise ValueError("check solid node indices and conductances")
    laplace = coo_matrix((np.r_[g,g,-g,-g],(np.r_[i,j,i,j],np.r_[i,j,j,i])),
                         shape=matrix.shape).tocsr()
    result = spsolve(matrix+dt*laplace,np.r_[cap*old+dt*power,rhs])
    if not np.all(np.isfinite(result)&(result>0)):
        raise ValueError("unresolved solid temperature")
    new = result[:len(old)]
    stored = float(cap@(new-old))
    source = float(power.sum()*dt)
    transfer = (-dt*(laplace@result)[len(old):]).tolist()
    state.update(temperature_K=new.tolist(),stored_J=stored,input_J=source,
                 to_liner_J=transfer,imbalance_J=source-stored-sum(transfer))
    return result[len(old):]
