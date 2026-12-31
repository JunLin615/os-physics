"""Approximate relative motion of independently rotating rigid skin pairs."""
from math import pi

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.spatial.transform import Rotation


def curves(order, point, normal, node, receivers, ids, a, b, before, after, laws):
    """Interpolate smooth search margins in the receiver's initial frame."""
    z = cheb.chebpts1(order+1)
    t = (z[:,None]+1)/2
    # Discrete orthogonality at the Chebyshev nodes of the first kind.
    fit = cheb.chebvander(z,order).T * (2/(order+1))
    fit[0] *= .5

    def sweep(i):
        rot = Rotation.from_matrix(after[i] @ before[i].T).as_rotvec()
        if np.linalg.norm(rot)>=pi-1e-12:
            raise ValueError("split ambiguous half-turn at an intermediate rotation")
        return Rotation.from_rotvec(t*rot)

    source = sweep(node)
    xyz = source.apply(before[node] @ point)
    facing = source.apply(before[node] @ normal)
    result = {}
    for name,law in laws.items():
        skin = receivers[name]
        reach = law["search_m"]
        for j,n in enumerate(skin["n"]):
            i = ids[skin["rows"][j,0]]
            start,stop = a[node]-a[i],b[node]-b[i]
            back = sweep(i).inv()
            d = back.apply(xyz+start+t*(stop-start))-skin["tri"][j,0]
            gap = d @ n
            u,v = (d @ skin["dual"][j]).T
            # In-triangle projection and normal distance imply the broad
            # phase box in every frame, up to the barycentric tolerance.
            samples = np.column_stack((gap,-back.apply(facing) @ n,
                1+1e-12-u-v,u+1e-12,v+1e-12,reach-gap,reach+gap))
            rows = (fit @ samples).T
            # Constant signals need no companion eigenproblem.
            same = (samples==samples[0]).all(axis=0)
            rows[same,1:] = 0.
            rows[same,0] = samples[0,same]
            checks = rows[1:]
            if not np.any(checks[:,0]+abs(checks[:,1:]).sum(axis=1)<0):
                result[name,j] = rows[0],checks
    return result
