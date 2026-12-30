"""Area and three-point bow on the same synthetic supported tetrahedra."""
import argparse
import json

import numpy as np

from os_physics import solve
from .bath_bow import model


def area_bow(case,out):
    """Integrate the quadratic sensor by a 3x3 Duffy rule on each triangle."""
    xyz = np.array(case["nodes_m"])/.001
    u = np.asarray(out["displacement_m"])[:,2]/.001
    mids = {tuple(sorted(e)):v[2]/.001 for e,v in
            zip(out.get("mid_edges",[]),out.get("mid_displacement_m",[]),strict=True)}
    x,w = np.polynomial.legendre.leggauss(3)
    x,w = (x+1)/2,w/2
    a,b = np.meshgrid(x,x)
    bary = np.stack([a,(1-a)*b,(1-a)*(1-b)],axis=-1)
    total = 0.
    for face in case["foundations"][1]["faces"]:
        coords = xyz[face,:2]
        jac = abs(np.linalg.det(coords[1:]-coords[0]))
        xi = 2*(bary @ coords[:,0])-1
        value = bary @ u[face]
        if case["order"]==2:
            value = (bary*(2*bary-1)) @ u[face]
            for i in range(3):
                edge = tuple(sorted((face[i],face[i-1])))
                value += 4*bary[:,:,i]*bary[:,:,i-1]*mids[edge]
        total += jac*(w @ ((1-a)*(3*xi**2-1)*value) @ w)
    return float(-15*total)


def compare(n,layers,order,shear,mirror):
    case = model(n,layers,order,shear,mirror)
    out = solve(case)
    ids = [case["nodes_m"].index([x,.0005,.001]) for x in (0.,.0005,.001)]
    left,middle,right = np.asarray(out["displacement_m"])[ids,2]
    return dict(order=order,mirror=mirror,bow_rad=area_bow(case,out),
                point_rad=float((2*middle-left-right)/.0005))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",type=int,default=4)
    parser.add_argument("--layers",type=int,default=4)
    parser.add_argument("--shear",type=float,default=2.e15)
    args = parser.parse_args()
    for order in (1,2):
        for mirror in (False,True):
            print(json.dumps(compare(args.n,args.layers,order,args.shear,mirror)))
