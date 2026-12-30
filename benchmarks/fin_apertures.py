"""Pair symmetric axial receiver densities using the squared offset as coordinate."""

from fractions import Fraction as F

from .fin_causal import C, M, RHO


def _number(value):
    if type(value) not in (int,float):
        raise ValueError("supply finite numeric sensor parameters")
    return F(str(value))


def _density(rows):
    if not isinstance(rows,list) or not rows:
        raise ValueError("need [radius_mm, weight] rows starting at the centre")
    previous = F(0)
    total = F(0)
    changes = {}
    last = F(0)
    for pair in rows:
        if not isinstance(pair,list) or len(pair)!=2:
            raise ValueError("give a positive outer radius and nonnegative density per bin")
        end, weight = map(_number,pair)
        if not previous < end or end >= 5 or weight < 0:
            raise ValueError("order radii below 5 mm and use nonnegative weights")
        changes[previous] = weight-last
        total += (end-previous)*weight
        previous,last = end,weight
    if total == 0:
        raise ValueError("empty sensor response")
    changes[previous] = -last
    return {x:y/total for x,y in changes.items()}


def distance(near, far):
    """Integral of 2x times the absolute difference of the radial CDFs in mm²."""
    a,b = _density(near),_density(far)
    edges = sorted(a.keys()|b.keys())
    cdf = slope = result = F(0)
    for x,y in zip(edges,edges[1:]):
        slope += a.get(x,0)-b.get(x,0)
        end = cdf+slope*(y-x)
        cuts = [x,y]
        if cdf*end < 0:
            cuts.insert(1,x-cdf/slope)
        for u,v in zip(cuts,cuts[1:]):
            result += abs((cdf-slope*x)*(v*v-u*u)+2*slope*(v**3-u**3)/3)
        cdf = end
    return result


def allowance(apertures, k_min, high_loss, k_reference=15.):
    """Worst local curvature charged before far calibration and filtering."""
    keys = {"near","far"}
    budgets = {"local_speed_K_s","local_excess_K"}
    if not isinstance(apertures,dict) or set(apertures) not in (keys,keys|budgets):
        raise ValueError("give near and far profiles and optional local speed and excess bounds")
    cost = distance(apertures["near"],apertures["far"])
    curvature = None
    if cost or budgets <= apertures.keys():
        if not budgets <= apertures.keys():
            raise ValueError("unequal sensor profiles need local speed and excess bounds")
        speed, rise = map(_number,(apertures["local_speed_K_s"],apertures["local_excess_K"]))
        if min(speed,rise)<0 or not (k_min>0 and high_loss>0 and k_reference>0):
            raise ValueError("check local bounds and material ranges")
        curvature = float((float(speed)*RHO*C+float(rise)*M*M*high_loss*k_reference)/k_min)
    return dict(distance_mm2=str(cost), curvature_K_m2=curvature,
                near_units_K=float(cost)*(curvature or 0.)*.5e-6)


def from_near(apertures, runs, options, reference_rate):
    """Use a lower bound on near material excess instead of local far rates."""
    signed = "far_bins" in apertures
    if set(apertures) != {"near","far_bins" if signed else "far","minimum_near_K"}:
        raise ValueError("give near and far profiles and a lower bound on near excess")
    near = apertures["near"]
    if signed:
        profile = centred_profile(near,apertures["far_bins"])
        b = F(profile["combined_radius_mm"])
    else:
        far = apertures["far"]
        profile = dict(distance_mm2=str(distance(near,far)))
        b = max(_number(near[-1][0]),_number(far[-1][0]))
    a = _number(near[-1][0])
    profile["combined_radius_mm"] = float(b)
    if a+b >= 5+F(profile.get("shift_mm",0)):
        raise ValueError("combined far span must be downstream of the entire near span")
    lower = _number(apertures["minimum_near_K"])
    if lower > 0:
        raise ValueError("use a nonpositive lower bound in near units")
    speed = options["slew"]+reference_rate
    bounds = []
    for t, data, _ in runs:
        # One missing near sample leaves a good one within one maximum
        # gap, even at an endpoint. The common sample error adds one e.
        bound = (max(data)+.5+options["near_K"]+reference_rate*t[-1]
                 +speed*(max(t[1:]-t[:-1])+options["lag_s"])-2*float(lower))
        if not bound >= 0:
            raise ValueError("near amplitude bound must be nonnegative")
        bounds.append(float(bound))
    return dict(profile, near_radius_mm=float(a), amplitude_K=bounds)


def spatial_price(spatial, distance_m):
    """Transfer of the near absolute mean into an error in far averaging."""
    from math import pi
    a,b = spatial["near_radius_mm"],float(F(spatial["combined_radius_mm"]))
    if "shift_mm" in spatial:
        shift = float(F(spatial["shift_mm"]))
        d = max(5.+shift,distance_m*1000)
        reflected = pi**2/(3*(2*(142-a)-(9+shift+a+b))**2)
        return 2.63*sum(float(F(area))*(1/(d-a+float(F(x)))**2+reflected)
                        for x,area in spatial["curvature_bins_mm_mm2"])
    d = max(5.,distance_m*1000)
    direct = 1/((d-a)**2-b*b)
    # Both reflected sequences start at distance >= 2(142-a)-(9+a+b).
    reflected = pi**2/(3*(2*(142-a)-(9+a+b))**2)
    return 2.63*.5*float(F(spatial["distance_mm2"]))*(direct+reflected)


def centred_profile(near, far):
    """Symmetric near bins versus signed [left_mm, right_mm, sensitivity] far bins."""
    if not isinstance(far,list) or not far:
        raise ValueError("give far bins from upstream to downstream")
    bins = []
    for row in far:
        if not isinstance(row,list) or len(row)!=3:
            raise ValueError("expected [left_mm, right_mm, sensitivity]")
        l,r,h = map(_number,row)
        if not -5 < l < r < 5 or h < 0 or (bins and l<bins[-1][1]):
            raise ValueError("use ordered disjoint bins within ±5 mm and nonnegative sensitivity")
        bins.append((l,r,h))
    mass = sum((r-l)*h for l,r,h in bins)
    if not mass:
        raise ValueError("zero far response")
    shift = sum((r*r-l*l)*h for l,r,h in bins)/(2*mass)
    changes = {}
    def add(x,value):
        changes[x] = changes.get(x,0)+value
    for l,r,h in bins:
        add(l-shift,h/mass)
        add(r-shift,-h/mass)
    for x,h in _density(near).items():
        add(x,-h/2)
        add(-x,h/2)
    edges = sorted(changes)
    # Integral of signed density twice. Each piece is quadratic.
    # Bound the absolute integral by the Bernstein coefficient hull,
    # subdividing where cancellation can occur.
    pieces = []
    p = v = g = F(0)
    for left,right in zip(edges,edges[1:]):
        g += changes[left]
        w = (right-left)/8
        for i in range(8):
            mid = p+v*w/2
            end = p+v*w+g*w*w/2
            area = (abs(p)+abs(mid)+abs(end))*w/3
            if area:
                pieces.append([str(left+i*w),str(area)])
            p,v = end,v+g*w
    assert p == v == 0
    return dict(shift_mm=str(shift), combined_radius_mm=str(max(map(abs,edges))),
                curvature_bins_mm_mm2=pieces)
