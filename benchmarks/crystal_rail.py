"""Manufactured restraint with misaligned elastic, expansion and conduction axes."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from . import skew_conduction as skew
else:
    import skew_conduction as skew

STRESS = -1.4e6  # Pa per kelvin of Kirchhoff potential


def model(n, order=2):
    c = skew.model(n, order, True)
    R = np.array([[1,2,2],[2,1,-2],[-2,2,-1]])/3
    E = np.array([120.,64.,45.])*1e9
    G = np.array([24.,17.,30.])*1e9
    nu = np.array([.21,.17,.09])
    # Target stress STRESS e_y tensor e_y, expressed in the crystal frame.
    y = R[:,1]
    a,b,d = STRESS*y**2/E
    # Independently apply the three uniaxial compliances and shear laws.
    normal = [a-nu[0]*E[1]/E[0]*b-nu[2]*d,
              b-nu[0]*a-nu[1]*E[2]/E[1]*d,
              d-nu[1]*b-nu[2]*E[0]/E[2]*a]
    shear = STRESS*y*np.roll(y,-1)/(2*G)
    elastic = np.diag(normal)
    for i in range(3):
        j = (i+1)%3
        elastic[i,j] = elastic[j,i] = shear[i]
    free = np.diag([0.,0.,skew.ALPHA])-R.T @ elastic @ R
    alpha,Q = np.linalg.eigh(free)
    if np.linalg.det(Q) < 0:
        Q[:,0] *= -1
    c["structure"]["materials"] = [dict(
        elasticity=dict(axes=R.tolist(),E_Pa=E.tolist(),G_Pa=G.tolist(),nu=nu.tolist()),
        principal_expansion=dict(axes=Q.T.tolist(),alpha_per_K=alpha.tolist()),
        alpha_law=dict(slope_per_K2=(.02*alpha).tolist(),range_delta_K=[-10,60]))]
    c["structure"]["traction_jump_count"] = 1
    c["flux_jump_count"] = 1
    c["structure"]["force_sections"] = {
        side:dict(origin_m=[0,skew.L/2,0], normal=[0,1,-skew.SHEAR],side=side,tolerance_m=1e-14)
        for side in ("minus","plus")}
    c["heat_sections"] = c["structure"]["force_sections"]
    return c


def compare(n,order):
    c = model(n,order)
    r = solve(c)
    field = r["structure"]
    rail = skew.rail_audit(c["structure"],field,scale=STRESS)
    left,right = c["observe"][0],c["observe"][n]
    u = np.asarray(field["displacement_m"])
    return dict(n=n,order=order,rail=rail,
                slope_ppm=1e6*(u[right,2]-u[left,2])/skew.L,
                jump_MPa=field["traction_jumps"]["rms_Pa"]/1e6,
                jump_W_m2=r["flux_jumps"]["rms_W_m2"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(model(args.emit)))
    else:
        for n in (2,4,6):
            for order in (1,2):
                print(json.dumps(compare(n,order)))
