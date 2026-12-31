"""Beer absorption and consistent P1 heat loads on deformed tetrahedra."""
import math
import numpy as np


def _profile(law):
    if (not isinstance(law, dict) or not isinstance(law.get("source"), str)
            or not law["source"].strip() or set(law)-{"temperature_K"} != {"source", "absorption_per_m"}):
        raise ValueError("give bulk source and absorption_per_m")
    knots = None
    if "temperature_K" in law:
        knots = np.asarray(law["temperature_K"], float)
        if (knots.ndim != 1 or len(knots) < 2 or not np.isfinite(knots).all()
                or min(knots) <= 0 or min(np.diff(knots)) <= 0):
            raise ValueError("give increasing positive temperature_K")
    values = np.asarray(law["absorption_per_m"])
    if values.dtype.kind not in "iuf" or not np.isfinite(values).all():
        raise ValueError("finite absorption_per_m required")
    values = values.astype(float)
    if knots is None:
        values = values[None]
    n = 1 if knots is None else len(knots)
    if values.shape == (n,):
        values = values[:, None, None]*np.eye(3)
    if (values.shape != (n, 3, 3) or not np.array_equal(values, values.transpose(0, 2, 1))
            or np.any(np.linalg.eigvalsh(values) < 0)):
        raise ValueError("use nonnegative scalar or positive semidefinite symmetric absorption_per_m")
    return knots, values


def _attenuate(a, b, length):
    """Optical depth and normalized centroid for a linear coefficient."""
    tau = (a+b)*length/2
    if a == b:
        mean = (.5-tau/12+tau**3/720 if tau < .001 else
                1/tau-(1/math.expm1(tau) if tau < 700 else 0.))
    else:
        from scipy.integrate import quad
        # Limit integration to 60 optical depths even on opaque paths.
        upper = 1.
        if tau > 60:
            c = 60/length
            upper = 2*c/(a+math.sqrt(a*a+2*(b-a)*c))

        def moment(x):
            mu = (1-x)*a+x*b
            return x*length*mu*math.exp(-length*x*(a+mu)/2)

        mean = quad(moment, 0., upper, epsabs=0., epsrel=1e-10)[0]/(-math.expm1(-tau)) if tau else .5
    return tau, mean


def _retardance(loss, phase, basis, field, distance):
    """Joint amplitude and heat propagation, including noncommuting axes."""
    from scipy.linalg import expm

    raw = np.asarray(field)
    mixed = raw.ndim == 3
    c = basis.T @ (raw[..., 0]+1j*raw[..., 1])
    if mixed:
        c = c @ basis
        c /= c.trace().real
        density = c
    else:
        c /= np.linalg.norm(c)
        density = np.outer(c, c.conj())
    depth = distance*(basis.T @ loss @ basis)
    delay = distance*(basis.T @ phase @ basis)
    generator = 1j*delay - .5*depth
    transfer = expm(generator)
    propagated = transfer @ c
    if mixed:
        propagated = propagated @ transfer.conj().T
        propagated = (propagated + propagated.conj().T)/2
        out = basis @ propagated @ basis.T
        norm = out.trace().real
    else:
        out = basis @ propagated
        norm = np.linalg.norm(out)
    if norm > 0:
        out /= norm
        field[:] = np.stack((out.real, out.imag), axis=-1).tolist()

    lost, mean = 0., .5
    if depth.any():
        # Along normalized distance u integrate C'=G C+C G†, Q'=tr(depth C),
        # H'=Q. Then Q(1)-H(1) is the first moment of deposited heat.
        system = np.zeros((6, 6), complex)
        system[:4, :4] = np.kron(generator, np.eye(2)) + np.kron(np.eye(2), generator.conj())
        system[4, :4] = depth.T.ravel()
        system[5, 4] = 1.
        total, integral = (expm(system)[4:, :4] @ density.ravel()).real
        lost = float(np.clip(total, 0., 1.))
        if lost:
            mean = float(np.clip(1-integral/lost, 0., 1.))
    survival = float(norm if mixed else norm**2) if depth.any() else 1.
    return survival, lost, mean, dict(transverse_axes=basis.T.tolist(),
                                      phase_matrix_rad=delay.tolist(),
                                      optical_depth_matrix=depth.tolist(),
                                      heat_centroid_fraction=mean if lost else None)


def _dichroism(tensor, direction, field, distance, phase=None):
    """Diagonalize the co-rotated power loss on the transverse electric plane."""
    d = np.asarray(direction)
    u = np.cross(d, np.eye(3)[np.argmin(abs(d))])
    u /= np.linalg.norm(u)
    basis = np.column_stack((u, np.cross(d, u)))
    if phase is not None:
        return _retardance(tensor, phase, basis, field, distance)
    mu, vectors = np.linalg.eigh(basis.T @ tensor @ basis)
    mu = np.maximum(mu, 0.)
    axes = basis @ vectors
    raw = np.asarray(field)
    mixed = raw.ndim == 3
    c = axes.T @ (raw[..., 0]+1j*raw[..., 1])
    if mixed:
        c = c @ axes
    weights = np.maximum(0., np.diag(c).real) if mixed else abs(c)**2
    weights /= weights.sum()
    depth = mu*distance
    gains = np.exp(-depth/2)
    out = axes @ (gains[:, None]*c*gains) @ axes.T if mixed else axes @ (gains*c)
    norm = np.trace(out).real if mixed else np.linalg.norm(out)
    if norm > 0:
        out /= norm
        field[:] = np.stack((out.real, out.imag), axis=-1).tolist()
    lost = weights*(-np.expm1(-depth))
    moments = [_attenuate(x, x, distance)[1] for x in mu]
    mean = float(lost @ moments/lost.sum()) if lost.sum() else .5
    return float(weights @ np.exp(-depth)), float(lost.sum()), mean, dict(
        transverse_axes=axes.T.tolist(), eigen_loss_per_m=mu.tolist(),
        incident_fractions=weights.tolist(), optical_depths=depth.tolist())


class Bulk:
    def __init__(self, laws, volume, frame):
        if not isinstance(volume, dict) or volume.get("frame") != frame:
            raise ValueError("supply the deformed volume in the scene frame")
        nodes = np.asarray(volume["nodes_m"], float)
        cells = np.asarray(volume["tetrahedra"])
        names = volume["cell_bodies"]
        if (nodes.ndim != 2 or nodes.shape[1] != 3 or not np.isfinite(nodes).all()
                or cells.shape != (len(names), 4) or cells.dtype.kind not in "iu"
                or np.any(cells < 0) or np.any(cells >= len(nodes))):
            raise ValueError("use finite xyz points and four node indices per named cell")
        if not isinstance(laws, dict) or not laws or not laws.keys() <= set(names):
            raise ValueError("give bulk absorption for named bodies")
        self.profiles = {}
        electric, phases = {}, {}
        for name, law in laws.items():
            if isinstance(law, dict) and "electric_phase_rad_per_m" in law:
                law = dict(law)
                phase = np.asarray(law.pop("electric_phase_rad_per_m"))
                if (phase.shape != (3, 3) or phase.dtype.kind not in "iuf"
                        or not np.isfinite(phase).all() or not np.array_equal(phase, phase.T)):
                    raise ValueError("use a real symmetric electric_phase_rad_per_m matrix")
                phases[name] = phase.astype(float)
                law.setdefault("electric_loss_per_m", np.zeros((3, 3)))
            if isinstance(law, dict) and set(law) == {"source", "electric_loss_per_m"}:
                values = np.asarray(law["electric_loss_per_m"])
                if values.shape != (3, 3):
                    raise ValueError("use a constant electric_loss_per_m matrix")
                electric[name] = _profile(dict(source=law["source"], absorption_per_m=values))[1][0]
            else:
                self.profiles[name] = _profile(law)
        if any(knots is not None for knots, _ in self.profiles.values()):
            self.temp = np.asarray(volume.get("temperature_K"), float)
            if self.temp.shape != (len(nodes),) or not np.isfinite(self.temp).all() or min(self.temp) <= 0:
                raise ValueError("supply positive nodal temperature_K for bulk tables")
        self.original = [k for k, name in enumerate(names) if name in laws]
        self.bodies = [names[k] for k in self.original]
        self.cells = cells[self.original]
        x = nodes[self.cells]
        self.base = x[:, 0]
        try:
            inv = np.linalg.inv((x[:, 1:]-x[:, :1]).transpose(0, 2, 1))
        except np.linalg.LinAlgError as exc:
            raise ValueError("degenerate deformed bulk tetrahedron") from exc
        self.grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
        self.electric, self.phases = {}, {}
        if electric:
            reference = np.asarray(volume.get("reference_nodes_m"), float)
            if reference.shape != nodes.shape or not np.isfinite(reference).all():
                raise ValueError("provide reference_nodes_m for co-rotating electric loss")
            for k, body in enumerate(self.bodies):
                if body not in electric:
                    continue
                ref = reference[self.cells[k]]
                try:
                    gradient = np.linalg.solve(ref[1:]-ref[0], x[k, 1:]-x[k, 0]).T
                except np.linalg.LinAlgError as exc:
                    raise ValueError("degenerate reference tetrahedron") from exc
                u, _, vt = np.linalg.svd(gradient)
                rotation = u @ vt
                if np.linalg.det(rotation) <= 0:
                    raise ValueError("inverted electric loss cell")
                self.electric[k] = rotation @ electric[body] @ rotation.T
                if body in phases:
                    self.phases[k] = rotation @ phases[body] @ rotation.T
        self.power = np.zeros(len(nodes))
        self.segments = []
        self.legs = 0

    def propagate(self, origin, direction, length, watts, ray, route, tolerance_m, field=None):
        self.legs += 1
        # Clip the launch interval against all four barycentric half spaces.
        at = (self.grad @ (origin-self.base)[..., None])[..., 0]
        at[:, 0] += 1.
        rate = self.grad @ direction
        parallel = abs(rate) <= 1e-14*np.linalg.norm(self.grad, axis=2)
        cross = np.divide(-at, rate, out=np.zeros_like(rate), where=~parallel)
        lo = np.maximum(0., np.where((rate > 0) & ~parallel, cross, -np.inf).max(axis=1))
        hi = np.minimum(length, np.where((rate < 0) & ~parallel, cross, np.inf).min(axis=1))
        valid = (hi > lo) & ~np.any(parallel & (at < -1e-12), axis=1)
        end = 0.
        previous = None
        for k in sorted(np.flatnonzero(valid), key=lo.__getitem__):
            start = max(end, float(lo[k]))
            body = self.bodies[k]
            if min(end, hi[k])-lo[k] > tolerance_m:
                # Along a shared face/edge both cells have identical P1 restriction.
                if k in self.electric and previous in self.electric and not np.allclose(
                        self.electric[k], self.electric[previous], atol=1e-12, rtol=1e-12):
                    raise ValueError("ambiguous electric loss along shared face")
                if k in self.phases and previous in self.phases and not np.allclose(
                        self.phases[k], self.phases[previous], atol=1e-12, rtol=1e-12):
                    raise ValueError("ambiguous electric phase along shared face")
                shared = set(self.cells[k]) & set(self.cells[previous])
                middle = at[k]+rate[k]*(lo[k]+min(end, hi[k]))/2
                if body != self.bodies[previous] or any(
                        w > 1e-10 and node not in shared for w, node in zip(middle, self.cells[k])):
                    raise ValueError("overlapping absorbing tetrahedra on ray")
            if hi[k] <= start:
                continue
            end = float(hi[k])
            previous = k
            distance = end-start
            if k in self.electric:
                if field is None:
                    raise ValueError("electric loss requires jones_xyz or coherency_xyz")
                survival, loss, mean, info = _dichroism(
                    self.electric[k], direction, field, distance, self.phases.get(k))
                p1 = np.maximum(0., at[k]+rate[k]*(start+distance*mean))
                self.power[self.cells[k]] += watts*loss*p1/p1.sum()
                self.segments.append(dict(ray=ray, route=route, body=body, cell=self.original[k],
                                          start_m=start, length_m=distance, incident_W=watts,
                                          absorbed_W=watts*loss, **info))
                watts *= survival
                continue
            knots, tensors = self.profiles[body]
            mu = np.maximum(0., direction @ tensors @ direction)
            cuts = np.array([0., 1.])
            temperatures = None
            if knots is not None:
                weights = np.maximum(0., at[k]+np.array([[start], [end]])*rate[k])
                t0, t1 = (weights/weights.sum(axis=1, keepdims=True)) @ self.temp[self.cells[k]]
                if min(t0, t1) < knots[0] or max(t0, t1) > knots[-1]:
                    raise ValueError("bulk ray temperature outside temperature_K table")
                if t0 != t1:
                    f = (knots-t0)/(t1-t0)
                    cuts = np.r_[0., np.sort(f[(f > 0) & (f < 1)]), 1.]
                temperatures = (1-cuts)*t0+cuts*t1
                mu = np.interp(temperatures, knots, mu)
            else:
                mu = np.repeat(mu, 2)
            for j, (left, right) in enumerate(zip(cuts, cuts[1:])):
                size = distance*(right-left)
                offset = start+distance*left
                tau, mean = _attenuate(mu[j], mu[j+1], size)
                lost = watts*(-math.expm1(-tau))
                p1 = np.maximum(0., at[k]+rate[k]*(offset+size*mean))
                self.power[self.cells[k]] += lost*p1/p1.sum()
                segment = dict(ray=ray, route=route, body=body, cell=self.original[k],
                               start_m=float(offset), length_m=float(size), incident_W=watts,
                               absorbed_W=lost, absorption_per_m=mu[j:j+2].tolist(),
                               optical_depth=float(tau))
                if temperatures is not None:
                    segment["temperature_K"] = temperatures[j:j+2].tolist()
                self.segments.append(segment)
                watts *= math.exp(-tau)
        return watts

    def audit(self):
        return dict(bulk_absorbed_W=float(self.power.sum()), bulk_nodal_W=self.power.tolist(),
                    bulk_segments=self.segments, bulk_cell_tests=self.legs*len(self.cells))
