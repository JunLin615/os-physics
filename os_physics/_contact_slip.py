"""Cut the carried Coulomb cone in the material panel's coordinates."""
import numpy as np

from ._contact_envelope import FIT, _split
from .follower_friction import _transport


def cutter(sides, state, skins):
    from .follower_contact import _nearest

    prior = {tuple(k):v for k,v in state["anchors"]}
    angles = np.arange(sides)*(2*np.pi/sides)
    circle = np.column_stack((np.cos(angles),np.sin(angles)))
    areas = {"inner_stick_m2":0., "outer_stick_m2":0.}

    def divide(source, face, options, parent, start, polygon):
        left = skins[source]
        rows = [prior.get((source,face,6*parent+k)) for k in range(6)]
        old = rows[0]
        # remap checks that a parent has one consistent history.
        if not old or not old["active"] or not all(rows):
            yield polygon
            return
        tri = start @ left["tri"][face]
        hit = _nearest(polygon.mean(axis=0) @ tri,left["n"][face],skins,options)
        if not hit or hit[0][3]>=0 or hit[0][1]!=old["target"]:
            yield polygon
            return
        _,name,j,_,_ = hit[0]
        pair = options[name]
        law = pair.get("friction")
        right = skins[name]
        if not law or right["material"][old["face"]]!=right["material"][j]:
            yield polygon
            return
        # Project the same six-site history as remap. Current projection
        # drops out after removal of the target-normal chord component.
        n = right["n"][j]
        gap = (tri-right["tri"][j,0]) @ n
        limit = -gap*(pair["kn_Pa_m"]*law["mu"]/law["kt_Pa_m"])
        trial = tri + FIT @ np.array([
            _transport(right,row,j)-row["shape"] @ right["tri"][row["face"]]
            for row in rows])
        trial -= (trial @ n)[:,None]*n
        vectors = polygon @ trial
        lengths = np.linalg.norm(vectors,axis=1)
        scale = left["area"][face]*abs(np.linalg.det(start))

        def area(p):
            return scale*sum(abs(np.linalg.det(p[[0,k,k+1]])) for k in range(1,len(p)-1))

        if np.all(lengths <= polygon @ limit):
            size = area(polygon)
            for key in areas:
                areas[key] += float(size)
            yield polygon
            return

        # Orient one supporting line along the largest vertex extension.
        # Parallel and reversing chords are then exact for even side counts.
        u = vectors[lengths.argmax()]
        if not lengths.max():
            yield polygon
            return
        u = u/lengths.max()
        projections = circle @ np.stack((u,np.cross(n,u))) @ trial.T
        inner = outer = polygon
        for column in projections:
            if inner is not None:
                inner,_ = _split(inner,np.cos(np.pi/sides)*limit-column)
            outer,slip = _split(outer,limit-column)
            if slip is not None:
                yield slip
            if outer is None:
                return
        if inner is not None:
            areas["inner_stick_m2"] += float(area(inner))
        areas["outer_stick_m2"] += float(area(outer))
        yield outer

    return divide,areas
