"""Endpoint shear energy on the upper material, including unseen return paths."""
from math import exp, expm1, fsum

import numpy as np

from ._halfplane import clip
from .contact_chart import _subtract
from .layer_contact import _center, _rectangles, _spin
from .overlap import _cross


def _area(poly):
    return float(abs(_cross(poly[1:-1]-poly[0], poly[2:]-poly[0]).sum())/2)


def _controls(result, seat, upper, stiffness):
    """Piecewise constant median cells, just as in sample_anchors."""
    mask = np.asarray(result["patch_index"]) == seat
    if not mask.any():
        return
    samples = np.array(result["sample_m"])[mask, :2]
    local = (samples-_center(upper)) @ _spin(-upper.get("yaw", 0.))
    groups = local.reshape(-1, 3, 2)
    centers = groups.mean(axis=1)
    triangles = 2*groups-centers[:, None]
    row = result["history"][0]
    shear = np.array(row["shear_Pa"])[mask, :2]
    density = np.sum(shear**2, axis=1)/(2*stiffness)
    for k in np.flatnonzero(np.array(row["pressure_Pa"])[mask] > 0):
        i, j = divmod(k, 3)
        tri = triangles[i]
        yield np.array([tri[j], (tri[j]+tri[(j+1)%3])/2, centers[i],
                        (tri[j]+tri[j-1])/2]), float(density[k])


def _bounds(lower, upper):
    """Place the lower footprint (outer boundary then holes) on upper material."""
    for _, lo, hi in _rectangles(lower):
        xy = np.array([lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]])
        world = _center(lower)+(xy-_center(lower)) @ _spin(lower.get("yaw", 0.))
        yield (world-_center(upper)) @ _spin(-upper.get("yaw", 0.))


def _away(poly, bounds):
    yield from _subtract(poly, bounds[0])
    # Interior holes are disjoint from one another and from the exterior.
    for hole in bounds[1:]:
        part = poly
        for i, start in enumerate(hole):
            dx, dy = hole[(i+1)%4]-start
            part = clip(part, dy*start[0]-dx*start[1], -dy, dx)
            if len(part) < 3:
                break
        else:
            yield np.array(part)


def _energy(cells):
    return fsum(_area(p)*density for p, density in cells)


class Domain:
    """Track each old control cell until next geometric coverage, even if open."""

    def __init__(self, result, seat, upper, stiffness, time):
        self.seat = seat
        self.stiffness = stiffness
        self.time = time
        self.covered = list(_controls(result, seat, upper, stiffness))
        self.away = []
        self.loss = 0.

    def advance(self, result, lower, upper, time, rate, report):
        bounds = list(_bounds(lower, upper))
        exponent = -2.*(time-self.time)*rate
        decay = exp(exponent)

        def outside(cells):
            return [(piece, density) for poly, density in cells
                    for piece in _away(poly, bounds) if _area(piece) > 0.]

        departing = outside(self.covered)
        remaining = outside(self.away)
        prior = _energy(self.away)
        leaving = _energy(departing)
        returned = (prior-_energy(remaining))*decay
        # Returning cells also relax through this interval. Retained contact
        # has no such decay. Avoid cancellation for small positive rates.
        loss = -(prior+leaving)*expm1(exponent)
        self.loss += loss
        self.time = time
        self.away = [(p, d*decay) for p, d in remaining+departing]
        self.covered = list(_controls(result, self.seat, upper, self.stiffness))
        stored = _energy(self.covered)
        outside_energy = _energy(self.away)
        report["domain"] = dict(
            away_m2=fsum(_area(p) for p, _ in self.away),
            departing_J=leaving, prior_away_J=prior, away_J=outside_energy,
            returned_J=returned, sampling_error_J=report["reentry_stored_J"]-returned,
            relaxation_J=loss, cumulative_relaxation_J=self.loss,
            covered_J=stored, stored_J=stored+outside_energy,
            balance_error_J=prior+leaving-loss-returned-outside_energy)


def update(domains, step, names, footprints, rate):
    summary, = step["summary"]
    time = summary["time_s"]
    for j, (lower, upper) in enumerate(zip(names, names[1:])):
        report = summary["friction_history"][j]
        if j == len(domains):
            stiffness = step["case"]["patches"][j]["kt_Pa_m"]
            domains.append(Domain(step["result"], j, footprints[upper], stiffness, time))
            # The first accepted endpoint initializes storage without any prior work.
            value = _energy(domains[j].covered)
            report["domain"] = dict(away_m2=0., departing_J=0., prior_away_J=0., away_J=0.,
                returned_J=0., sampling_error_J=0., relaxation_J=0., cumulative_relaxation_J=0.,
                covered_J=value, stored_J=value, balance_error_J=0.)
        else:
            domains[j].advance(step["result"], footprints[lower], footprints[upper],
                               time, rate, report)
