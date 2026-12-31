"""Integrate affine facet envelopes in source barycentric coordinates."""
import numpy as np


def _split(poly, values):
    """Positive and negative convex pieces. Assign exact ties to the first."""
    heights = poly @ values
    if min(heights)>=0:
        return poly,None
    if max(heights)<=0:
        return None,poly
    pos,neg = [],[]
    for i,h in enumerate(heights):
        g = heights[i-1]
        if g<0<h or g>0>h:
            x = poly[i-1]+g/(g-h)*(poly[i]-poly[i-1])
            pos.append(x)
            neg.append(x)
        if h>=0:
            pos.append(poly[i])
        if h<=0:
            neg.append(poly[i])
    return np.asarray(pos),np.asarray(neg)


def _insert(regions, footprint, gap):
    # Subtract the portion covered by a strictly lower admissible plane.
    for poly,old in regions:
        if old is not None:
            keep,poly = _split(poly,gap-old)
            if keep is not None:
                yield keep,old
            if poly is None:
                continue
        for edge in footprint:
            poly,rest = _split(poly,edge)
            if rest is not None:
                yield rest,old
            if poly is None:
                break
        if poly is not None:
            yield poly,gap


def _regions(tri,normal,skins,options):
    regions = [(np.eye(3),None)]
    for target in sorted(options):
        law = options[target]
        reach = law["search_m"]
        skin = skins[target]
        candidates = ((skin["lo"]<=tri.max(axis=0)+reach).all(axis=1)
                      & (skin["hi"]>=tri.min(axis=0)-reach).all(axis=1)
                      & (skin["n"] @ normal<0))
        for j in np.flatnonzero(candidates):
            delta = tri-skin["tri"][j,0]
            gap = delta @ skin["n"][j]
            uv = delta @ skin["dual"][j]
            edges = [1-uv.sum(axis=1), *uv.T, reach+gap, reach-gap]
            if any(max(edge)<0 for edge in edges):
                continue
            regions = list(_insert(regions,edges,gap))
    for poly,gap in regions:
        if gap is None:
            yield poly
        else:
            for part in _split(poly,gap):
                if part is not None:
                    yield part


def quadrature(tri,normal,skins,options):
    # Degree-three positive rule via a collapsed square, including the
    # Jacobian (1-u). Handles linear pressure, temperature and test shapes.
    u,wu = np.polynomial.legendre.leggauss(3)
    v,wv = np.polynomial.legendre.leggauss(2)
    total = 0.
    for poly in _regions(tri,normal,skins,options):
        for i in range(1,len(poly)-1):
            piece = poly[[0,i,i+1]]
            ratio = abs(float(np.linalg.det(piece)))
            if not ratio:
                continue
            total += ratio
            for a,w in zip((u+1)/2,wu):
                for b,z in zip((v+1)/2,wv):
                    yield np.array([a,(1-a)*b,(1-a)*(1-b)]) @ piece, ratio*w*z*(1-a)/2
    if not np.isclose(total,1.,atol=0.,rtol=1e-10):
        raise ValueError("unresolved contact envelope coverage")
