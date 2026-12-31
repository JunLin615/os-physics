"""Cell-centred thermal tracks swept by one or two brake slip coordinates."""

import numpy as np
from scipy.special import ndtr

from .stage_stack import _numbers, _spec
from .hot_modes import _law


class Track:
    def __init__(self, spec, labels, pairs, shares):
        _spec(spec, {"axes", "shape", "size_m", "centre_m", "sigma_m", "fraction",
                     "initial_K", "capacity_J_m3K", "conductivity_W_mK"},
              {"friction_factor", "to_stage_W_m2K", "elastic", "field_K", "plastic_m"}, "brake track")
        axes = spec["axes"]
        if not isinstance(axes, dict) or not 1 <= len(axes) <= 2 or axes.keys() - set(labels):
            raise ValueError("map brake names to local track axes")
        self.names = sorted(axes)
        self.indices = [labels.index(key) for key in self.names]
        device = set(self.indices)
        if (len(device) == 2 and device not in [set(p) for p in pairs]
                or any(device.intersection(p) and device != set(p) for p in pairs)):
            raise ValueError("a track needs an independent brake or a complete pair")
        self.axes = _numbers([axes[key] for key in self.names], (len(axes), 2), "track axes")
        if not np.allclose(self.axes @ self.axes.T, np.eye(len(axes)), rtol=0, atol=1e-10):
            raise ValueError("provide orthonormal track axes")
        self.share = float(_numbers(spec["fraction"], (), "fraction"))
        for key in self.names:
            token = "brakes", key
            shares[token] = shares.get(token, 0.) + self.share
            if self.share < 0 or shares[token] > 1:
                raise ValueError("total brake heat fraction must not exceed one")

        self.shape = tuple(spec["shape"])
        if len(self.shape) != 3 or any(type(v) is not int or v < 1 for v in self.shape):
            raise ValueError("provide three positive integer track counts")
        extent = _numbers(spec["size_m"], (3,), "track size_m")
        self.start = _numbers(spec["centre_m"], (2,), "track centre_m")
        self.sigma = _numbers(spec["sigma_m"], (2,), "track sigma_m")
        self.initial = float(_numbers(spec["initial_K"], (), "track initial_K"))
        # Stored heat is relative to the starting field. Thermal strain
        # retains the scalar stress-free reference even for a hot restart.
        self.field = (_numbers(spec["field_K"], self.shape, "track field_K")
                      if "field_K" in spec else self.initial)
        if np.min(self.field) <= 0:
            raise ValueError("give positive track field_K")
        link = float(_numbers(spec.get("to_stage_W_m2K", 0.), (), "to_stage_W_m2K"))
        capacity = float(_numbers(spec["capacity_J_m3K"], (), "track capacity_J_m3K"))
        if min(*extent, *self.sigma, self.initial, capacity) <= 0 or link < 0:
            raise ValueError("check track size, capacity, temperature and conductance")
        self.edges = [np.linspace(0., extent[i], self.shape[i]+1) for i in range(2)]
        h = extent / self.shape
        self.elastic = None
        if "elastic" in spec:
            from ._track_elastic import TrackElastic
            self.elastic = TrackElastic(spec["elastic"], self.shape, h)
        self.volume = np.prod(h)
        self.g = self.volume / h**2
        self.capacity = self.volume * capacity
        self.link = link * h[0]*h[1]
        self.k = spec["conductivity_W_mK"]
        self.factor = spec.get("friction_factor", 1.)
        _law(self.k, self.initial)
        # Signed slip offsets (2), net heat to stage (1), then cell energies.
        self.width = self.energy_end = 3 + int(np.prod(self.shape))
        self.plastic = self.elastic is not None and self.elastic.plastic
        if "plastic_m" in spec and not self.plastic:
            raise ValueError("plastic_m requires a plastic track")
        if self.plastic:
            shape = (*self.shape[:2], 2)
            self.initial_plastic = _numbers(spec.get("plastic_m", np.zeros(shape)), shape, "plastic_m")
            count = int(np.prod(self.shape[:2]))
            self.anchor = slice(self.width,self.width+2*count)
            self.heating = slice(self.width+2*count,self.width+3*count)
            self.width += 3*count

    def bind(self, stage, point, directions, centres, travel_axis):
        # Track +z is the direction into the parent. Local xy follows the
        # declared material slip axes; complete a single line by a 90° turn.
        if travel_axis[2] or directions[:, 2].any():
            raise ValueError("coupled track requires horizontal travel and brakes")
        self.stage, self.point, self.centres, self.axis = stage, point, centres, travel_axis
        plane = directions[:, :2]
        axes = self.axes
        if len(plane) == 1:
            def complete(a):
                x, y = a[0]
                return np.array([[x, y], [-y, x]])
            axes, plane = complete(axes), complete(plane)
        self.rotation = axes.T @ plane
        self.cells = np.array(np.meshgrid(*[(e[1:]+e[:-1])/2 for e in self.edges],
                                           indexing="ij")).reshape(2,-1).T

    def port(self, state, x, q, dq):
        from .stage_stack import _point
        i = self.stage
        offsets = (self.cells-self.start-state[:2]) @ self.rotation
        points = self.point + np.column_stack((offsets, np.zeros(len(offsets))))
        traces = np.array([_point(self.centres, i, p) for p in points])
        if i:
            traces -= np.array([_point(self.centres, i-1, p+x[i]*self.axis) for p in points])
        J = traces[:,2]
        S = (self.rotation @ traces[:,:2]).reshape(-1,len(q))
        data = self.contact(state, self.elastic.approach + J @ q,
                            S @ q if self.elastic.mu is not None else None)
        face = data[-1]["elastic"]
        loads = self.elastic.area*np.asarray(face["pressure_Pa"]).ravel()
        force = -J.T @ loads
        face.update(generalized_N_Nm=force.reshape(-1, 6).tolist(),
                    work_W=float(force @ dq))
        self.normal_trace = J
        self.lateral_tangent = 0.
        if self.elastic.tangential is not None:
            # Local springs resist carriage errors relative to nominal travel.
            # Normal opening releases cells. The port work includes this
            # conservative response but does not duplicate frictional heat.
            if self.elastic.mu is not None:
                shear = -self.shear
                self.combined_trace = np.vstack((J,S))
            else:
                springs = (self.footprint[:,None]*self.elastic.tangential*(loads>0)[:,None]).ravel()
                trace = self.elastic.condensed(springs, self.elastic.lateral, S)
                self.lateral_tangent = S.T @ trace
                shear = -trace @ q
            lateral = S.T @ shear
            if self.elastic.mu is None:
                face["tangential_J"] = float(-.5*lateral @ q)
            force += lateral
            face.update(tangential_generalized_N_Nm=lateral.reshape(-1,6).tolist(),
                        tangential_N=shear.reshape(*self.shape[:2],2).tolist(),
                        tangential_work_W=float(lateral @ dq))
        return data, force

    def tangent(self, data):
        if self.elastic.mu is not None:
            J = self.combined_trace
            return J.T @ self.elastic.condensed(self.rates_N_m,self.elastic.xyz,J)
        active = np.asarray(data[-1]["elastic"]["pressure_Pa"]).ravel()>0
        spring = self.elastic.spring*self.footprint*active
        J = self.normal_trace
        return J.T @ self.elastic.condensed(spring,self.elastic.compliance,J)+self.lateral_tangent

    def contact(self, state, approach=None, shear=None):
        centre = self.start + state[:2]
        fractions = []
        for z, edges, sigma in zip(centre, self.edges, self.sigma):
            if not 0 <= z <= edges[-1]:
                raise ValueError("brake centre left track, check slip and geometry")
            fractions.append(np.diff(ndtr((edges - z)/sigma)))
        weights = np.outer(*fractions)
        covered = weights.sum()
        if covered <= 0:
            raise ValueError("unresolved track footprint")
        weights /= covered
        T = self.field + state[3:self.energy_end].reshape(self.shape)/self.capacity
        if np.min(T) <= 0:
            raise ValueError("invalid brake track temperature")
        extra = {}
        if self.elastic is not None:
            self.footprint = weights.ravel()
            if shear is None:
                weights, extra["elastic"] = self.elastic.solve(T-self.initial, weights, approach)
            else:
                if self.plastic:
                    shear = shear-state[self.anchor]
                port, self.shear, self.rates_N_m = self.elastic.coupled(
                    T-self.initial, self.footprint, approach, shear)
                weights, extra["elastic"] = port
                if self.plastic:
                    self._flow(state, shear, extra["elastic"])
        surface = float(np.sum(weights*T[:, :, 0]))
        factor = float(_law(self.factor, surface))
        if factor <= 0:
            raise ValueError("require positive track friction_factor")
        return T, weights, surface, factor, centre, float(covered), extra

    def _flow(self, state, distortion, face):
        """Associative overstress flow in the two material track axes."""
        law = self.elastic
        cap = law.mu*law.area*np.asarray(face["pressure_Pa"]).ravel()
        load = self.shear.reshape(-1,2)
        force = np.linalg.norm(load,axis=1)
        # Per-cell viscosity follows the footprint, just like stiffness.
        drag = law.eta*self.footprint
        excess = np.maximum(force-law.yield_ratio*cap,0.)
        speed = np.divide(excess,drag,out=np.zeros_like(excess),where=drag>0)
        direction = np.divide(load,force[:,None],out=np.zeros_like(load),where=force[:,None]>0)
        velocity = direction*speed[:,None]
        local = force*speed
        # Primitive of min(k*r, cap) at frozen normal force and footprint.
        residual = distortion.reshape(-1,2)-np.asarray(face["loaded_xy_m"]).reshape(-1,2)
        radius = np.linalg.norm(residual,axis=1)
        stiffness = self.footprint*law.tangential[0]
        knee = np.divide(cap,stiffness,out=np.zeros_like(cap),where=stiffness>0)
        elastic = np.minimum(knee,radius)
        energy = .5*stiffness*elastic**2 + cap*(radius-elastic)
        shape = self.shape[:2]
        face.update(plastic_m=state[self.anchor].reshape(*shape,2).tolist(),
                    plastic_m_s=velocity.reshape(*shape,2).tolist(),
                    cell_loss_W=local.reshape(shape).tolist(),
                    cell_loss_J=state[self.heating].reshape(shape).tolist(),
                    plastic_W=float(local.sum()),plastic_J=float(state[self.heating].sum()),
                    flexure_J=float(energy.sum()))

    def rates(self, state, stage_K, info, report=False, data=None):
        T, weights, surface, factor, centre, covered, extra = self.contact(state) if data is None else data
        if isinstance(self.k, dict):
            if T.min() < self.k["K"][0] or T.max() > self.k["K"][-1]:
                raise ValueError("track temperature beyond conductivity table")
            k = np.interp(T, self.k["K"], self.k["values"])
        else:
            k = np.full_like(T, self.k)
        speed = np.array([info[key]["slip_m_s"] for key in self.names]) @ self.axes
        absorbed = self.share * sum(info[key]["loss_W"] for key in self.names)
        flow = self.link*(T[:, :, -1] - stage_K)
        power = np.zeros_like(T)
        power[:, :, 0] += absorbed*weights
        history = []
        if self.plastic:
            face = extra["elastic"]
            power[:,:,0] += face["cell_loss_W"]
            history = np.r_[np.ravel(face["plastic_m_s"]),np.ravel(face["cell_loss_W"])]
            absorbed += face["plastic_W"]
        power[:, :, -1] -= flow
        for i, scale in enumerate(self.g):
            if self.shape[i] == 1:
                continue
            lower, upper = np.moveaxis(k, i, 0)[:-1], np.moveaxis(k, i, 0)[1:]
            conductance = np.divide(2*scale*lower*upper, lower+upper,
                                    out=np.zeros_like(lower), where=lower+upper > 0)
            incoming = conductance*np.diff(np.moveaxis(T, i, 0), axis=0)
            rows = np.moveaxis(power, i, 0)
            rows[:-1] += incoming
            rows[1:] -= incoming
        net = float(absorbed - flow.sum())
        if not report:
            return np.r_[speed, flow.sum(), power.ravel(), history], net
        stored = float(state[3:self.energy_end].sum())
        work = self.share*sum(info[key]["loss_J"] for key in self.names)
        if self.plastic:
            work += face["plastic_J"]
        return dict(**extra, temperature_K=T.tolist(), centre_m=centre.tolist(), covered=covered,
                    weights=weights.tolist(), contact_K=surface, friction_factor=factor,
                    stored_J=stored, absorbed_W=absorbed, to_stage_W=float(flow.sum()),
                    to_stage_J=float(state[2]), absorbed_J=work,
                    residual_J=float(stored + state[2] - work))
