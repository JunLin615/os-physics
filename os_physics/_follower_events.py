"""Moving follower skin footprints and sampled nonlinear pulse events."""

import numpy as np

from ._contact_envelope import _split
from .follower_contact import _lanes, _search, _skin


def _insert(regions, edges, metric, key):
    """Overlay an affine distance on its footprint. Keep earlier ties."""
    for poly, old, label in regions:
        if old is not None:
            keep, poly = _split(poly, metric-old)
            if keep is not None:
                yield keep, old, label
            if poly is None:
                continue
        for edge in edges:
            poly, rest = _split(poly, edge)
            if rest is not None:
                yield rest, old, label
            if poly is None:
                break
        if poly is not None:
            yield poly, metric, key


def _planes(skins, source, face, options):
    tri = skins[source]["tri"][face]
    normal = skins[source]["n"][face]
    for target, law in sorted(options.items()):
        surface = skins[target]
        reach = law["search_m"]
        eligible = ((surface["lo"] <= tri.max(axis=0)+reach).all(axis=1)
                    & (surface["hi"] >= tri.min(axis=0)-reach).all(axis=1)
                    & (surface["n"] @ normal < 0))
        for j in np.flatnonzero(eligible):
            delta = tri-surface["tri"][j,0]
            gap = delta @ surface["n"][j]
            uv = delta @ surface["dual"][j]
            edges = [1-uv.sum(axis=1), *uv.T, reach+gap, reach-gap]
            if any(max(edge)<0 for edge in edges):
                continue
            # Split before competition so both distance rules are affine.
            if min(gap) <= 0:
                metric = gap if law.get("competition")=="minimum_gap" else -gap
                yield [*edges,-gap], metric, (target,int(j),True)
            if max(gap) > 0:
                yield [*edges,gap], gap, (target,int(j),False)


def _overlay(poly, planes):
    regions = [(poly,None,None)]
    for args in planes:
        regions = list(_insert(regions,*args))
    return regions


def _fraction(poly):
    return sum(abs(float(np.linalg.det(poly[[0,i,i+1]]))) for i in range(1,len(poly)-1))


def coverage(projection, start, end):
    """Compare identities at the same material coordinates, including holes."""
    a,b = ({k:_skin(np.asarray(v),x,np.ones(len(x))) for k,v in projection["skins"].items()}
           for x in (start,end))
    rules = _search(a, projection["pairs"], allow_friction=True)
    rows = []
    for src, options in rules.items():
        for lane,(weight,subset) in enumerate(_lanes(options)):
            for face,area in enumerate(a[src]["area"]):
                old = _overlay(np.eye(3), _planes(a,src,face,subset))
                planes = list(_planes(b,src,face,subset))
                total = change = partner = covered = closed = 0.
                for poly,_,before in old:
                    for piece,_,after in _overlay(poly,planes):
                        fraction = _fraction(piece)
                        total += fraction
                        if before != after:
                            change += fraction
                        if (before and before[:2]) != (after and after[:2]):
                            partner += fraction
                        if after:
                            covered += fraction
                            if after[2]:
                                closed += fraction
                if abs(total-1.) > 1e-9:
                    raise ValueError("unresolved follower coverage")
                size = float(b[src]["area"][face]*weight)
                rows.append(dict(source=src, face=face, lane=lane, area_m2=size,
                                 covered_m2=size*covered, closed_m2=size*closed,
                                 changed_fraction=min(change,1.), partner_fraction=min(partner,1.),
                                 changed_entry_m2=float(weight*area*change)))
    return dict(faces=rows, peak_fraction=max(row["changed_fraction"] for row in rows))


def advance(case, segment, tolerance, samples, limit):
    """Resolve independent prefix solves. Never commit a discarded trial."""
    from .solid_pulse import solve
    stops = case.get("stops")
    if (not isinstance(stops,dict) or stops.get("search")!="follower"
            or type(samples) is not int or samples<1
            or type(limit) not in (int,float) or not 0<limit<=1):
        raise ValueError("use follower search, positive integer follower_samples and 0 < coverage_fraction <= 1")
    state = (case.get("restart") or {}).get("state",case.get("initial") or {})
    ref = np.asarray(case["structure"]["nodes_m"]) + case["preload"]["displacement_m"]
    duration = segment["dt_s"]
    count = 0

    def trial(dt):
        nonlocal count
        count += 1
        result = solve(**case,segments=[dict(segment,dt_s=dt)])
        row = result["steps"][0]
        c = row["stops"]
        origin = ref + state.get("relative_m",0.) + row["projection_m"]
        audit = coverage(case["preload"]["projection"],origin,ref+row["relative_m"])
        c["coverage"] = audit
        old = state.get("sliding", [False]*len(c["area_m2"]))
        sliding = result["restart"]["state"]["sliding"]
        changed = [i for i,(a,b) in enumerate(zip(old,sliding)) if a != b]
        c["slip_changes"] = changed
        c["changed"] = sorted(set(c["changed"]).union(changed))
        return result, bool(c["changed"]), audit["peak_fraction"] > limit

    left = 0.
    for i in range(1,samples+1):
        right = duration*(i/samples)
        candidate, event, excessive = trial(right)
        if event or excessive:
            break
        left, accepted = right, candidate
    while right-left > tolerance:
        mid = left+(right-left)/2
        if not left < mid < right:
            raise ValueError("follower event time unresolved")
        candidate_mid, hit, large = trial(mid)
        if hit or large:
            right,candidate,event,excessive = mid,candidate_mid,hit,large
        else:
            left,accepted = mid,candidate_mid
    if excessive:
        if not left:
            raise ValueError("follower coverage unresolved, reduce tolerance_s or relax coverage_fraction")
        right,candidate,event = left,accepted,False
    candidate["steps"][0]["stops"]["coverage"].update(limited=excessive,trials=count)
    return dict(result=candidate,advanced_s=right,bracket_s=[left,right] if event else None,
                remaining=dict(segment,dt_s=duration-right) if right<duration else None)
