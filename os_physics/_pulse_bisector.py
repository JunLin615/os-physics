"""Candidate windows for quadratic triangles with a moving projection."""
import numpy as np
from numpy.polynomial import chebyshev as cheb


def windows(start, control, end, *, topology=None):
    """Partition trial time at projected vertex/edge coincidences."""
    # Use x in [-1,1] so u=(x+1)/2 is the fraction of the trial.
    def geometry(x):
        u = (x[:, None, None, None]+1)/2
        pos = (1-u)**2*start + 2*u*(1-u)*control + u**2*end
        edge = np.roll(pos, -1, axis=2)-pos
        normal = np.cross(edge[:,:,0], edge[:,:,1])
        ray = pos[:,::-1,None,:,:]-pos[:,:,:,None,:]
        return np.cross(edge[:,:,:,None,:], ray), normal

    # The projected incidence is p/|A| + q/|B| = 0 up to winding,
    # where p, q are the two triple products using the raw normals.
    # Degree 8 in each, hence at most 24 after clearing radicals.
    nodes = cheb.chebpts1(25)
    cross, normal = geometry(nodes)
    p, q = np.einsum("nfijk,nmk->mnfij", cross, normal)
    a, b = np.sum(normal**2,axis=-1).T[:,:,None,None,None]
    left, right = p*p*b, q*q*a
    roots = [-1.,1.]
    for values, degree in ((p,8), (q,8), (left-right,24)):
        flat = values.reshape(len(nodes),-1)
        coeff = cheb.chebfit(nodes, flat, degree)
        for index, series in enumerate(coeff.T):
            magnitude = abs(flat[:,index]).max()
            if not magnitude:
                continue
            if degree == 24:
                # For parallel normals the squared equation vanishes
                # identically. Individual triple roots still partition it.
                scale = (left+right).reshape(len(nodes),-1)[:,index].max()
                if magnitude < 1e-13*scale:
                    continue
            for z in cheb.chebroots(cheb.chebtrim(series/magnitude, 1e-13)):
                if abs(z.imag) <= 1e-7 and -1 < z.real < 1:
                    roots.append(float(z.real))
    cuts = np.unique(roots)
    cross, normal = geometry((cuts[:-1]+cuts[1:])/2)
    length = np.linalg.norm(normal,axis=2)
    if np.any(length == 0):
        raise ValueError("degenerate swept face, shorten the trial")
    unit = normal/length[:,:,None]
    # Point each bisector towards the corresponding face normal, so
    # cross(edge, ray) dot bisector is positive on its interior side.
    sign = np.where(np.sum(unit[:,0]*unit[:,1],axis=1) < 0, -1., 1.)
    bisector = unit + sign[:,None,None]*unit[:,::-1]
    tests = np.einsum("nfijk,nfk->nfij",cross,bisector)
    support = tests.max(axis=-1)
    overlap = np.all(support > 0,axis=(1,2))
    if topology is not None:
        # A change in a projected edge-side test can change the clipped
        # polygon while the pair remains in contact. Suppress extraneous
        # radical roots where no sign actually changes.
        changes = np.any((tests[:-1] > 0) != (tests[1:] > 0), axis=(1,2,3))
        hit = changes & overlap[:-1] & overlap[1:]
        topology.extend(((cuts[1:-1][hit]+1)/2).tolist())
    spans = []
    for lo, hi, inside in zip(cuts[:-1],cuts[1:],overlap):
        if inside:
            lo, hi = float((lo+1)/2), float((hi+1)/2)
            if spans and lo == spans[-1][1]:
                spans[-1] = (spans[-1][0], hi)
            else:
                spans.append((lo, hi))
    return spans
