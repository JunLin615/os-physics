"""Endpoint shear energy on the upper material, including unseen return paths."""
from math import exp, expm1, fsum

import numpy as np

from ._halfplane import clip
from .contact_chart import _subtract
from .layer_contact import _center, _rectangles, _spin
from .overlap import _cross


def _area(poly):
    return float(abs(_cross(poly[1:-1]-poly[0], poly[2:]-poly[0]).sum())/2)


def _controls(result, seat, upper, lower, stiffness):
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
    local_shear = shear @ _spin(-lower.get("yaw", 0.))
    for k in np.flatnonzero(np.array(row["pressure_Pa"])[mask] > 0):
        i, j = divmod(k, 3)
        tri = triangles[i]
        yield np.array([tri[j], (tri[j]+tri[(j+1)%3])/2, centers[i],
                        (tri[j]+tri[j-1])/2]), float(density[k]), local_shear[k]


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
    return fsum(_area(p)*density for p, density, _ in cells)


class Domain:
    """Track each old control cell until next geometric coverage, even if open."""

    def __init__(self, result, seat, upper, lower, stiffness, time):
        self.seat = seat
        self.stiffness = stiffness
        self.time = time
        self.covered = list(_controls(result, seat, upper, lower, stiffness))
        self.away = []
        self.loss = 0.

    def snapshot(self):
        return dict(cumulative_relaxation_J=self.loss, kt_Pa_m=self.stiffness,
                    regions=[dict(polygon_m=p.tolist(), shear_Pa=s.tolist())
                             for p, _, s in self.away])

    def restore(self, snapshot):
        if snapshot["kt_Pa_m"] != self.stiffness:
            raise ValueError("restart tangential stiffness changed")
        self.loss = float(snapshot["cumulative_relaxation_J"])
        if not 0 <= self.loss < np.inf:
            raise ValueError("invalid cumulative relaxation")
        for region in snapshot["regions"]:
            p = np.asarray(region["polygon_m"], float)
            s = np.asarray(region["shear_Pa"], float)
            if (p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or s.shape != (2,)
                    or not np.isfinite(p).all() or not np.isfinite(s).all()):
                raise ValueError("invalid off-seat memory")
            self.away.append((p, float(s @ s)/(2*self.stiffness), s))

    def advance(self, result, lower, upper, time, rate, report):
        bounds = list(_bounds(lower, upper))
        exponent = -2.*(time-self.time)*rate
        decay = exp(exponent)

        def outside(cells):
            return [(piece, density, shear) for poly, density, shear in cells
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
        self.away = [(p, d*decay, shear*exp(exponent/2)) for p, d, shear in remaining+departing]
        self.covered = list(_controls(result, self.seat, upper, lower, self.stiffness))
        stored = _energy(self.covered)
        outside_energy = _energy(self.away)
        report["domain"] = dict(
            away_m2=fsum(_area(p) for p, _, _ in self.away),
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
            domains.append(Domain(step["result"], j, footprints[upper], footprints[lower], stiffness, time))
            # The first accepted endpoint initializes storage without any prior work.
            value = _energy(domains[j].covered)
            report["domain"] = dict(away_m2=0., departing_J=0., prior_away_J=0., away_J=0.,
                returned_J=0., sampling_error_J=0., relaxation_J=0., cumulative_relaxation_J=0.,
                covered_J=value, stored_J=value, balance_error_J=0.)
        else:
            domains[j].advance(step["result"], footprints[lower], footprints[upper],
                               time, rate, report)

    if "wear_bindings" in step:
        step["wear_bindings"]["off_seat"] = [domain.snapshot() for domain in domains]


def sample_saved(xy, upper, lower, seat, bindings, turns):
    """Sample only the unseen portion of a restart, in upper material coordinates."""
    from .contact_chart import sample_anchors

    footprints = bindings["footprints"]
    if not turns:
        spec = footprints[upper]
        xy = (xy-_center(spec)) @ _spin(-spec.get("yaw", 0.))
    triangles, shear = [], []
    for region in bindings["off_seat"][seat]["regions"]:
        p = np.asarray(region["polygon_m"])
        for i in range(2, len(p)):
            triangles.append(p[[0, i-1, i]])
            shear.append(region["shear_Pa"])
    values, source = sample_anchors(xy, triangles, np.asarray(shear), np.ones(len(shear), bool))
    angle = (turns or footprints)[lower].get("yaw", 0.)
    return values @ _spin(angle), source >= 0
