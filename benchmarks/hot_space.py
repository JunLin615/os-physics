"""Axial diffusion versus a lumped thermal shoe with the same stop law."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded

from os_physics import solve

if __package__:
    from .hot_transient import model
else:
    from hot_transient import model


def assembly(n, steps, rise=12., duration=10.):
    data = model(rise,duration,steps)
    data["parts"]["bar"]["shape"][0] = n
    thermal = data["thermal"]
    # Compile geometry on a steady reference state without taking transient steps.
    data["thermal"] = {k:thermal[k] for k in ("absorption","reference_K","observe","fixed_K",
                                               "conductivity_W_mK")}
    case = solve(data)["case"]
    x = np.array(case["structure"]["nodes_m"])[:,0]
    groups = [np.flatnonzero(x==s).tolist() for s in np.unique(x)[1:]]
    case.update(times_s=thermal["times_s"],capacity_J_m3K=[1e6],
                initial_K=(310+(rise-10)*x/.02).tolist(),isothermal_groups=groups,
                stop_feedback=dict(thermal["stop_feedback"],stop=0,interior_N=[1,100]))
    return case


def force(v):
    mean = (5.+v[:-1].sum()+.5*v[-1])/len(v)
    return max(0.,.24e-6*mean-2.6e-6)/(1/5e8+.36/3.5e8)


def reference(n, rise=12., duration=10., steps=None):
    # Half control volumes at the two ends. Thermal capacity totals 2 J/K.
    v = np.linspace(10.,rise,n+1)[1:]
    g = .05*n
    capacity = np.full(n,2./n)
    capacity[-1] *= .5
    if steps is None:
        def derivative(t,y):
            flux = -g*np.diff(np.r_[10.,y])
            return (flux-np.r_[flux[1:],.001*force(y)*(y[-1]-30)])/capacity
        sol = solve_ivp(derivative,(0,duration),v,method="BDF",rtol=1e-10,atol=1e-11)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return force(sol.y[:,-1])
    # Eliminate the tridiagonal rod first. Mean rise and load are affine
    # in the unknown boundary influx Q. The closed branch then gives a quadratic.
    mass = capacity*steps/duration
    matrix = np.full((3,n),-g)
    matrix[1] = mass+2*g
    matrix[1,-1] -= g
    unit = np.zeros(n)
    unit[-1] = 1
    response = solve_banded((1,1),matrix,unit)
    sensitivity = .24e-6*response.dot(capacity)/2/(1/5e8+.36/3.5e8)
    for _ in range(steps):
        rhs = mass*v
        rhs[0] += g*10
        base = solve_banded((1,1),matrix,rhs)
        intercept = (.12e-6*(capacity@base+10/n)-2.6e-6)/(1/5e8+.36/3.5e8)
        d = 30-base[-1]
        roots = np.roots([.001*sensitivity*response[-1],
                          1+.001*(intercept*response[-1]-sensitivity*d),-.001*intercept*d])
        flows = [q.real for q in roots if abs(q.imag)<1e-10 and intercept+sensitivity*q.real>0]
        if intercept<=0:
            flows.append(0.)
        if len(flows)!=1:
            raise ArithmeticError("ambiguous thermal step; refine time")
        v = base+response*flows[0]
    return force(v)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int,nargs=2,metavar=("CELLS","STEPS"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(assembly(*args.emit)))
    else:
        for n in (1,2,4,8,16,32,64):
            print(json.dumps(dict(cells=n,continuous_N=reference(n),
                                  step16_N=reference(n,steps=16),step64_N=reference(n,steps=64))))
