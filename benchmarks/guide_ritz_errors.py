"""A uniform axial coupon and a passive near-grazing pixel array."""
from dataclasses import replace
from fractions import Fraction as Q
import json

import numpy as np
import scipy
from scipy.linalg import cho_factor, cho_solve

from os_physics._guide_ritz import Model, elasticity, responses, basis
from os_physics._guide_stress import _cells, snapshot, space
from os_physics.elastic_roundoff import decompose, split_upper_solve
from os_physics.guide_face import face, probe as exact_probe, probe_changes, probe_budget


def _grams(h, order=3):
    # Hierarchical endpoint and bubble shapes in the physical fraction x/h.
    shapes = [[1,-1],[0,1],[0,-6,6],[0,10,-30,20]]
    if order == 4:
        shapes.append([0,-14,84,-140,70])
    elif order != 3:
        raise ValueError("cubic or quartic reference required")
    gradient = [[j*v for j,v in enumerate(a) if j] for a in shapes]

    def entry(a,b):
        return sum(Q(u*v,i+j+1) for i,u in enumerate(a) for j,v in enumerate(b))

    def gram(i,j):
        f,g = [(shapes,gradient)[k] for k in (i,j)]
        return np.array([[entry(a,b)*h**(1-i-j) for b in g] for a in f])
    return [[gram(i,j) for j in (0,1)] for i in (0,1)]


def reference(L,W,E,order=3):
    """Cubic or quartic Ritz matrix for zero Poisson ratio and its uniform end load per N."""
    gram = [_grams(h,order) for h in (L,W,W)]
    def integral(i,j):
        a,b,c = [g[int(k==i)][int(k==j)] for k,g in enumerate(gram)]
        return np.kron(a,np.kron(b,c))
    products = [[integral(i,j) for j in range(3)] for i in range(3)]
    laplacian = sum(products[k][k] for k in range(3))
    matrix = np.block([[products[j][i]+(laplacian if i==j else 0) for j in range(3)]
                       for i in range(3)])*(E/2)
    mean = np.array([Q(1,2),Q(1,2),Q(-1),Q(0)]+[Q()]*(order-3))
    return matrix,np.outer(mean,mean).ravel()


def probe(W,K,means):
    out = exact_probe(W,K,means)
    return dict(active=len(out["active"]),force_N=float(out["force_N"]),
                moment_N_m=list(map(float,out["moment_N_m"])),
                center_m=list(map(float,out["center_m"])) if out["force_N"] else None)


def refinement(factor, matrix, rhs, initial, observe, *, accumulate=False, steps=3):
    """Rational residual and binary correction with a fixed Cholesky preconditioner."""
    state = np.array([Q(v) for v in initial], dtype=object)
    history = []
    for i in range(steps+1):
        residual = rhs - matrix @ state
        history.append(dict(residual_N=float(max(map(abs,residual))), **observe(state)))
        if i == steps:
            break
        correction = cho_solve(factor, np.asarray(residual,dtype=float))
        state += np.array([Q(v) for v in correction],dtype=object)
        if not accumulate:
            state = np.array([Q(float(v)) for v in state],dtype=object)
    return history


def compare_solves(factor, stored, f, exact, b, bank, end, width, stiffness, gap, n):
    """Keep geometry and factor fixed. Change the RHS layout and residual target."""
    h = np.triu(stored)+np.triu(stored,1).T
    h = np.vectorize(Q,otypes=[object])(h)
    force = np.array([Q(v) for v in f],dtype=object)

    def read(state):
        trace = state[end].reshape(4,4)
        result = {}
        for name, shift in (("tangent",0),("tilt",Q(1,2**80))):
            means = face(width,stiffness,n,trace,nx=1,ny=0,free_m=-gap,
                         axial_shift_m=[shift,0])[0]
            result[name] = probe(width,stiffness,means)
        return result

    direct = cho_solve(factor, f)
    return dict(bank=refinement(factor,h,force,bank,read,steps=0)[0],
                binary=refinement(factor,h,force,direct,read),
                accumulated=refinement(factor,h,force,direct,read,accumulate=True),
                reference=refinement(factor,exact,b,direct,read,accumulate=True))


def check(*, refine=False, budget=False):
    # Choose exactly representable geometry, uniform extension and gap.
    L,W,E,F,K = Q(1,64),Q(1,128),Q(2**36),Q(1,2),Q(2**42)
    gap = F*L/(E*W**2)
    n = 16
    model = Model(float(L),float(W),float(E),float(K),1.,0.,0.,0.,0.)
    exact,pressure = reference(L,W,E)
    matrix,(ix,iy,iz) = elasticity(3,model)
    fixed = np.r_[ix[0].ravel(),iy[1].ravel(),iz[:,:,0].ravel()]
    free = np.setdiff1d(np.arange(len(matrix)),fixed)
    cols,ids = responses(3,0.,model,volume=True)
    x,w = np.polynomial.legendre.leggauss(4)
    shapes = basis(x,3)[0]
    mean = shapes.T @ (w/2)
    loads = float(F)*np.outer(mean,mean).ravel()
    displacement = cols[:,1:] @ loads
    b = np.full(len(matrix),Q(0),dtype=object)
    b[ids] = F*pressure
    applied = np.zeros(len(matrix))
    applied[ids] = loads
    ideal = np.full(len(matrix),Q(0),dtype=object)
    ideal[ix[1,:2,:2]] = gap
    if not np.array_equal((exact @ ideal)[free],b[free]):
        raise ArithmeticError("uniform extension failed reference equilibrium")
    reduced = np.ix_(free,free)
    error = decompose(exact[reduced],b[free],matrix[reduced],applied[free],displacement[free])
    # Reproduce the same RHS layout, including the zero drive column.
    rhs = np.zeros((len(matrix),len(ids)+1))
    rhs[ids,np.arange(1,len(ids)+1)] = 1.
    factor = cho_factor(matrix[reduced], lower=False)
    if not np.array_equal(cho_solve(factor,rhs[free]),cols[free]):
        raise ArithmeticError("response columns changed on refactorization")
    split = split_upper_solve(exact[reduced],matrix[reduced],factor[0],
                              cols[free,1:],loads,applied[free],displacement[free])
    for key, terms in split.items():
        if tuple(map(sum,zip(*terms.values()))) != error[key]["solve"]:
            raise ArithmeticError("upper factor terms do not reconstruct solve error")
    points,scale,remainder = space(3,model)
    result = {}
    if refine:
        result["refinement"] = compare_solves(factor,matrix[reduced],applied[free],
                                              exact[reduced],b[free],displacement[free],
                                              np.searchsorted(free,ids),W,K,gap,n)
    for label,shift in (("tangent",Q(0)),("tilt",Q(1,2**80))):
        current = ideal.copy()
        rows = {}
        stages = []
        def measure():
            end = current[ids].reshape(4,4)
            means,_,_ = face(W,K,n,end,nx=1,ny=0,free_m=-gap,axial_shift_m=[shift,0])
            stages.append(np.array(means, dtype=object))
            return probe(W,K,means)
        rows["exact"] = measure()
        for term,values in error["displacement_terms_m"].items():
            if term == "solve":
                detail = {}
                trial = current.copy()
                for key, increment in split["displacement_terms_m"].items():
                    trial[free] += increment
                    means = face(W,K,n,trial[ids].reshape(4,4),nx=1,ny=0,
                                 free_m=-gap,axial_shift_m=[shift,0])[0]
                    detail[key] = probe(W,K,means)
                rows["solve_stages"] = detail
            current[free] += values
            rows[term] = measure()
        if not np.array_equal(current[free],list(map(Q,displacement[free]))):
            raise ArithmeticError("failed to reconstruct computed trace")
        # Reproduce the original integration before removing translation.
        phi = basis(points,3)[0]
        avg = _cells(points,n)
        d = phi @ displacement[ids].reshape(4,4) @ phi.T-float(gap)
        d += float(shift)*points[:,None]/2
        grid = avg @ d @ avg.T
        rows["original"] = probe(W,K,grid)
        state = replace(model,gy=float(shift/(L*W)))
        updated = snapshot(3,points,scale,remainder,n,0.,float(F),0.,
                           displacement.reshape(3,-1),displacement[ids],float(gap),state)
        rows["face"] = probe(W,K,updated[0])
        stages.append(np.array([[Q(float(x)) for x in row] for row in updated[0]]))
        names = [*error["displacement_terms_m"], "integration"]
        changes = dict(zip(names, np.diff(stages, axis=0), strict=True))
        audit = probe_changes(W, K, stages[0], changes)
        if not np.array_equal(stages[0] + sum(changes.values()), stages[-1]):
            raise ArithmeticError("signed mean mismatch")
        if audit["final"] != exact_probe(W, K, updated[0]):
            raise ArithmeticError("failed to reconstruct integrated pixels")
        parts = list(audit["contributions"].values())
        start, finish = audit["initial"], audit["final"]
        if sum(v["entered"]-v["left"] for v in parts) != len(finish["active"])-len(start["active"]):
            raise ArithmeticError("active count mismatch")
        for key in ("force_N", "moment_N_m", "center_m"):
            if start[key] is None or finish[key] is None:
                continue
            if not np.array_equal(np.sum([v[key] for v in parts], axis=0),
                                  np.subtract(finish[key], start[key])):
                raise ArithmeticError(f"{key} mismatch")
        rows["contributions"] = audit["contributions"]
        if budget:
            terms = {k:v for k,v in changes.items() if k != "solve"}
            for key,increment in split["displacement_terms_m"].items():
                trace = np.array(increment)[np.searchsorted(free,ids)].reshape(4,4)
                terms[key] = face(W,K,n,trace,nx=1,ny=0)[0]
            report = probe_budget(W,K,stages[-1],terms)
            if (not np.array_equal(stages[-1]-report["error_m"],stages[0])
                    or report["corrected"] != start):
                raise ArithmeticError("pixel budget does not recover the ideal trace")
            report["peak_m"] = {k:max(map(abs,np.asarray(v).flat)) for k,v in terms.items()}
            rows["budget"] = report
        result[label] = rows
    return dict(numpy=np.__version__,scipy=scipy.__version__,
                asymmetry_N_m=float(abs(matrix[reduced]-matrix[reduced].T).max()),
                solve_peak_N={k:float(max(map(abs,v))) for k,v in split["force_terms_N"].items()},
                **result)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", action="store_true")
    parser.add_argument("--refine", action="store_true")
    print(json.dumps(check(**vars(parser.parse_args())),allow_nan=False,default=float))
