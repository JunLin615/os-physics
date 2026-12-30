"""One-dimensional material coordinates on a translating rigid platen."""
import numpy as np


class Rail:
    def __init__(self, positions, normals, direction, origin, nodes, thermal=None):
        self.axis = np.asarray(direction, float)
        origin = np.asarray(origin, float)
        self.nodes = np.asarray(nodes, float)
        if (self.axis.shape != (3,) or origin.shape != (3,) or
                not np.isfinite([self.axis, origin]).all() or
                abs(np.linalg.norm(self.axis)-1) > 1e-12 or
                np.max(abs(normals @ self.axis)) > 1e-12 or
                np.max(abs(normals-normals[0])) > 1e-12):
            raise ValueError("rail needs a unit tangent direction, xyz origin and parallel normals")
        if (self.nodes.ndim != 1 or len(self.nodes) < 2 or
                not np.isfinite(self.nodes).all() or np.any(np.diff(self.nodes) <= 0)):
            raise ValueError("rail nodes must strictly increase")
        self.normal = normals[0]
        self.initial = (positions-origin) @ self.axis
        self.previous = self.initial
        self.rod = None if thermal is None else _Rod(self.nodes, **thermal)
        self.segment(self.previous)

    def segment(self, x):
        margin = 0. if self.rod is None else self.rod.half_width
        if x.min() < self.nodes[0]+margin or x.max() > self.nodes[-1]-margin:
            raise ValueError("contact outside rail, extend nodes or shorten stroke")
        return np.clip(np.searchsorted(self.nodes, x, side="right")-1, 0, len(self.nodes)-2)

    def advance(self, shift, rotation, forces, slip, work, ramp, dt=None, fraction=None):
        travel = shift @ self.axis
        residual = shift-travel*self.axis
        if ramp is not None:
            residual -= (shift @ self.normal)*self.normal
        if np.any(rotation) or np.linalg.norm(residual) > 1e-12*np.linalg.norm(shift):
            raise ValueError("rail needs axial translation, normal motion only after first step with linear slip_rule")
        x = self.initial-travel
        ids = self.segment(x)
        reactions = np.zeros((len(self.nodes), 3))
        heat = np.zeros_like(self.nodes)
        crossings = abs(ids-self.segment(self.previous))
        if self.rod is not None:
            if fraction is None:
                raise ValueError("rail thermal needs transient friction_heat_to_faces")
            self.rod.diffuse(dt)
        for j, i in enumerate(ids):
            a, b = self.nodes[i:i+2]
            reactions[i:i+2] -= np.array([b-x[j], x[j]-a])[:, None]/(b-a)*forces[j]
            if work[j] == 0:
                continue
            end = x[j]
            lag = 0.
            if ramp is not None:
                # Travel and plastic slip differ during a pressure ramp.
                # Parameter t runs from yield onset to the end of sliding.
                duration, p0, p1, entry, exit_time = ramp
                lag = 1.-exit_time[j]
                active = duration[j]*(exit_time[j]-entry[j])
                end += lag*(self.previous[j]-x[j])
                start = end+active*(self.previous[j]-x[j])
                first = p1[j]+duration[j]*(p0[j]-p1[j])
                last = p1[j]
            else:
                start = x[j]-np.sign(x[j]-self.previous[j])*slip[j]
                first = last = 1.
            if self.rod is not None:
                distance = abs(x[j]-self.previous[j])
                if ramp is None:
                    active = slip[j]/max(distance, slip[j])
                self.rod.deposit(start, end, first, last, dt*active, fraction*work[j], dt*lag)
            if start == end:
                # At fixed travel a shrinking friction cap releases energy
                # at the current material coordinate.
                k = self.segment(np.array([end]))[0]
                left, right = self.nodes[k:k+2]
                heat[k:k+2] += work[j]*np.array([right-end, end-left])/(right-left)
                continue
            # Split at every knot. Linear pressure times a linear hat is
            # quadratic on each subinterval, so two Gauss points suffice.
            lo, hi = sorted((start, end))
            knots = self.nodes[(self.nodes > lo) & (self.nodes < hi)]
            t = np.sort(np.r_[0., (knots-start)/(end-start), 1.])
            half = np.diff(t)/2
            for sign in (-1, 1):
                u = t[:-1]+half*(1+sign/np.sqrt(3))
                position = (1-u)*start+u*end
                k = self.segment(position)
                f = (position-self.nodes[k])/(self.nodes[k+1]-self.nodes[k])
                energy = work[j]*half*((1-u)*first+u*last)/(.5*(first+last))
                np.add.at(heat, k, energy*(1-f))
                np.add.at(heat, k+1, energy*f)
        self.previous = x
        result = dict(position_m=x.tolist(), segment=ids.tolist(), crossings=crossings.tolist(),
                      reaction_N=reactions.tolist(), slip_work_J=heat.tolist())
        if self.rod is not None:
            result.update(self.rod.read())
        return result


class _Rod:
    """Insulated uniform rod. Cosine coefficients represent temperature rise."""
    def __init__(self, nodes, initial_K, area_m2, capacity_J_m3K, conductivity_W_mK, modes,
                 source_width_m=0.):
        for v in (initial_K, area_m2, capacity_J_m3K, conductivity_W_mK):
            if type(v) not in (float, int) or not np.isfinite(v) or v <= 0:
                raise ValueError("rail thermal properties must be positive finite scalars")
        if type(modes) is not int or modes < 1:
            raise ValueError("rail modes must be a positive integer")
        if (type(source_width_m) not in (float, int) or not np.isfinite(source_width_m)
                or source_width_m < 0):
            raise ValueError("source_width_m needs a nonnegative finite length")
        self.half_width = .5*source_width_m
        self.initial = initial_K
        self.left = nodes[0]
        length = nodes[-1]-self.left
        self.capacity = length*capacity_J_m3K*area_m2
        self.k = np.arange(modes+1)*np.pi/length
        # Average the cosine over a centered, uniform, fully covered heat source.
        self.shape = np.sinc(self.k*self.half_width/np.pi)
        self.rate = conductivity_W_mK/capacity_J_m3K*self.k**2
        self.basis = np.cos(np.outer(nodes-self.left, self.k))
        self.rise = np.zeros_like(self.k)

    def diffuse(self, dt):
        self.rise *= np.exp(-self.rate*dt)

    def deposit(self, start, end, first, last, seconds, joules, lag=0.):
        # u = fraction of active interval before its end. Integrate
        # exp(z*u) times pressure last+(first-last)*u, 0 <= u <= 1.
        z = -self.rate*seconds + 1j*self.k*(start-end)
        small = abs(z) < 1e-4
        w = z[small]
        a, b = np.empty_like(z), np.empty_like(z)
        a[small] = 1+w*(1/2+w*(1/6+w/24))
        b[small] = 1/2+w*(1/3+w*(1/8+w/30))
        w = z[~small]
        a[~small] = np.expm1(w)/w
        b[~small] = (np.exp(w)-a[~small])/w
        integral = (last*a+(first-last)*b)/(.5*(first+last))
        wave = self.shape*np.exp(1j*self.k*(end-self.left)-self.rate*lag)
        self.rise[1:] += 2*joules/self.capacity*(wave[1:]*integral[1:]).real
        self.rise[0] += joules/self.capacity

    def read(self):
        return dict(temperature_K=(self.initial+self.basis @ self.rise).tolist(),
                    mean_K=float(self.initial+self.rise[0]),
                    stored_J=float(self.capacity*self.rise[0]))
