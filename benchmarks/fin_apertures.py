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
