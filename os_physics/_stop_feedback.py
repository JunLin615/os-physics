"""Fully implicit scalar contact conductance in a linear transient thermal solve."""
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags

from . import solid


class Feedback:
    def __init__(self, structure, reference_K, x, patch, count, *, source, stop,
                 bath_K, background_W_m2K, slope_W_m2K_N, bracket_N, tolerance_N=1e-7, interior_N=None):
        from .assembly import _bath
        stops = structure.get("stops",[])
        if (not isinstance(source,str) or not source.strip()
                or type(stop) is not int or not 0<=stop<len(stops) or "gap_m" not in stops[stop]):
            raise ValueError("give source and unilateral stop for feedback")
        if (not isinstance(bracket_N,list) or len(bracket_N)!=2
                or any(type(v) not in (float,int) or not np.isfinite(v)
                       for v in [*bracket_N,background_W_m2K,slope_W_m2K_N,tolerance_N])
                or not 0<=bracket_N[0]<bracket_N[1] or tolerance_N<=0
                or min(background_W_m2K,slope_W_m2K_N)<0):
            raise ValueError("check feedback bracket, tolerance and nonnegative coefficients")
        lo,hi = bracket_N
        if interior_N is not None and (not isinstance(interior_N,list) or not interior_N
                or any(type(v) not in (float,int) or not lo<v<hi for v in interior_N)
                or sorted(set(interior_N))!=interior_N):
            raise ValueError("interior_N needs strictly increasing loads inside bracket_N")
        self.grid = [lo,*(interior_N or ()),hi]
        self.structure,self.reference,self.index = structure,reference_K,stop
        self.source,self.tol = source,tolerance_N
        self.base,self.slope = background_W_m2K,slope_W_m2K_N
        self.B,self.area_weights,self.bath,_ = _bath(x,patch,count,stops[stop]["faces"],1.,bath_K)

    def advance(self,i,T,H,A,free,cap,dt,applied,factor):
        bath = self.bath[i]
        lhs = A + diags(cap[free]/dt)
        rhs = (applied-H@T)[free]
        reduced = self.B[free][:,free]
        cooling = (self.B @ (T-bath))[free]
        trace = []

        def trial(force):
            h = self.base+self.slope*force
            temp = T.copy()
            if free.any():
                direct = factor(lhs+h*reduced,"check contact heat capacity and time step")
                temp[free] += direct(rhs-h*cooling)
            state = solid.solve(**self.structure,delta_K=temp-self.reference)
            actual = -state["stop_resultants"][self.index]["normal_force_N"]
            trace.append(dict(trial_N=force,mismatch_N=actual-force))
            return temp,h,actual

        cache = {}
        def residual(force):
            if force not in cache:
                cache[force] = trial(force)[2]-force
            return cache[force]

        errors = [residual(force) for force in self.grid]
        candidates = []
        for j,(force,value) in enumerate(zip(self.grid,errors)):
            if value==0.:
                candidates.append((force,force))
            elif j and errors[j-1]!=0 and (value>0)!=(errors[j-1]>0):
                candidates.append((self.grid[j-1],force))
        if not candidates:
            raise ValueError(f"stop feedback interval {i}: no sign change, mismatches {errors} N")
        if len(candidates)>1:
            raise ValueError(f"stop feedback interval {i}: multiple roots in {candidates} N; refine time steps")
        lo,hi = candidates[0]
        root = lo if lo==hi else brentq(residual,lo,hi,xtol=.01*self.tol)
        temp,h,force = trial(root)
        if abs(force-root)>self.tol:
            raise RuntimeError(f"unresolved stop feedback at interval {i}")
        T[:] = temp
        loss = h*(self.B @ (T-bath))
        return loss,dict(source=self.source,stop=self.index,compression_N=force,h_W_m2K=h,
                         mismatch_N=force-root,bath_K=float(bath),heat_J=float(dt*loss.sum()),
                         mean_temperature_K=float(np.average(T,weights=self.area_weights)),trace=trace)


class IterationLimit(RuntimeError):
    """Unresolved local stop interval. No state from this step was accepted."""


class LocalFeedback:
    """Resolve pressure at the same quadrature points as the mechanical stop."""
    def __init__(self,structure,reference_K,x,patch,count,*,source,stop,bath_K,
                 background_W_m2K,slope_W_m2K_Pa,initial_Pa=0.,relaxation=.5,
                 tolerance_Pa=.01,max_iterations=80,reversible_tolerance_W=None,
                 first_trial_K=None, contact_tolerance_W=None):
        from .assembly import _bath
        from ._stops import _integration
        from scipy.sparse import coo_matrix
        stops = structure.get("stops",[])
        if (not isinstance(source,str) or not source.strip()
                or type(stop) is not int or not 0<=stop<len(stops) or "gap_m" not in stops[stop]):
            raise ValueError("give source and unilateral stop for local feedback")
        if (any(type(v) not in (float,int) or not np.isfinite(v)
                for v in (background_W_m2K,slope_W_m2K_Pa,initial_Pa,relaxation,tolerance_Pa))
                or min(initial_Pa,background_W_m2K,slope_W_m2K_Pa)<0 or tolerance_Pa<=0
                or not 0<relaxation<=1 or type(max_iterations) is not int or max_iterations<1):
            raise ValueError("check local feedback coefficients and iteration settings")
        self.structure,self.reference,self.index = structure,reference_K,stop
        self.source,self.tol,self.limit = source,tolerance_Pa,max_iterations
        self.base,self.slope = background_W_m2K,slope_W_m2K_Pa
        self.stop,self.x = stops[stop],x
        faces = self.stop["faces"]
        _,_,self.bath,_ = _bath(x,patch,count,faces,1.,bath_K)
        depth = self.stop.get("subdivisions",0)
        if type(depth) is not int or not 0<=depth<=5:
            raise ValueError("check stop subdivisions")
        shape,w = map(np.array,zip(*_integration(depth)))
        ids = np.repeat(np.sort(faces,axis=1),len(w),axis=0)
        a,b,c = x[faces].transpose(1,0,2)
        self.weights = np.outer(np.linalg.norm(np.cross(b-a,c-a),axis=1)/2,w).ravel()
        values = np.tile(shape,(len(faces),1))
        self.L = coo_matrix((values.ravel(),(np.repeat(np.arange(len(ids)),3),ids.ravel())),
                            shape=(len(ids),len(x))).tocsr()
        self.pressure = np.full(len(ids),initial_Pa,dtype=float)
        self.clip = self.stop.get("clip_P1")
        if self.clip:
            self.ids = np.unique(faces)
            self.pressure = np.full(len(x), initial_Pa, dtype=float)
            n = np.asarray(self.stop["normal"])
            self.direction = n/np.linalg.norm(n)
        self.relaxation = relaxation
        self.normal = None
        self.first_trial = None
        if first_trial_K is not None:
            trial = np.asarray(first_trial_K, float)
            if (not self.clip or initial_Pa != 0. or trial.shape != (len(x),)
                    or not np.isfinite(trial).all() or np.any(trial <= 0)):
                raise ValueError("first_trial_K needs positive nodal temperatures, clip_P1 and zero initial_Pa")
            self.first_trial = trial
        self.contact_tol = contact_tolerance_W
        if self.contact_tol is not None and (type(self.contact_tol) not in (float, int)
                                             or not 0 < self.contact_tol < np.inf):
            raise ValueError("contact_tolerance_W must be positive and finite")
        self.heat_tol = reversible_tolerance_W
        if self.heat_tol is not None:
            if (type(self.heat_tol) not in (float, int) or not 0 < self.heat_tol < np.inf
                    or structure.get("order", 1) != 1):
                raise ValueError("reversible_tolerance_W requires positive tolerance and P1 mechanics")
            self.cells = np.asarray(structure["tetrahedra"])
            expansions, scales, compliance = [], [], []
            for mat in structure["materials"]:
                if "alpha_law" in mat or "stiffness_law" in mat:
                    raise ValueError("reversible heat requires constant expansion and elasticity")
                alpha, _ = solid._expansion(dict(mat))
                D = solid._constitutive(mat.get("E_Pa"), mat.get("nu"), mat.get("elasticity"))
                compliance.append(np.linalg.inv(D))
                expansions.append(alpha)
                scales.append(alpha @ D @ alpha)
            self.compliance = np.asarray(compliance)
            self.alpha = np.asarray(expansions)[structure["material_ids"]]
            self.scales = np.asarray(scales)

    def initialize_heat(self, initial, capacity):
        self.capacity = np.asarray(capacity)
        self.check_capacity(initial)
        state = solid.solve(**self.structure, delta_K=initial-self.reference)
        self.previous_stress = np.asarray(state["stress_Pa"])
        self.previous_temperature = initial.copy()
        self.volume = np.asarray(state["volume_m3"])

        if self.structure.get("energy_audit"):
            self.previous_energy = self.energy(state, initial)

    def energy(self, state, temp):
        """Centroid elastic energy consistent with the reversible source."""
        ids = self.structure["material_ids"]
        stress = np.asarray(state["stress_Pa"])
        elastic = .5*np.einsum("ij,ijk,ik->i", stress, self.compliance[ids], stress)
        t = temp[self.cells]
        heat = self.capacity[ids, None]*(t-self.reference)
        entropy = self.capacity[ids, None]*np.log(t/self.reference)
        coupling = np.einsum("ij,ij->i", self.alpha, stress)
        audit = state["elastic_energy"]
        springs = audit["stop_J"]+audit["foundation_J"]
        stored = self.volume @ elastic+springs
        free = stored+self.volume @ (heat-t*entropy).mean(axis=1)
        internal = stored+self.volume @ (heat.mean(axis=1)+t.mean(axis=1)*coupling)
        return dict(helmholtz_J=float(free), internal_J=float(internal),
                    entropy_J_K=float(self.volume @ (entropy.mean(axis=1)+coupling)),
                    applied_J=audit["virtual_work_J"]["applied"])

    def check_capacity(self, temp):
        limit = self.scales[self.structure["material_ids"]]*temp[self.cells].max(axis=1)
        if not np.all(self.capacity[self.structure["material_ids"]] > limit):
            raise ValueError("nonpositive constant-strain heat capacity")

    def reversible_power(self, state, temp, dt):
        self.check_capacity(temp)
        midpoint = .5*(self.previous_temperature+temp)
        change = np.asarray(state["stress_Pa"])-self.previous_stress
        # Centroid stress and temperature, consistent with P1 thermal strain.
        rate = self.volume*np.einsum("ij,ij->i", self.alpha, change)/dt
        cell = midpoint[self.cells].mean(axis=1)*rate
        return np.bincount(self.cells.ravel(), np.repeat(cell/4, 4), minlength=len(temp))

    def advance(self,i,T,H,A,free,cap,dt,applied,factor):
        from ._stops import _samples
        bath = self.bath[i]
        lhs = A + diags(cap[free]/dt)
        rhs = (applied-H@T)[free]
        L = self.L[:,free]
        change = self.L @ (T-bath)
        trace = []
        power = np.zeros_like(T)
        heat_trace = []
        contact_trace = []
        seeded = i == 0 and self.first_trial is not None
        if seeded:
            # Guess the first endpoint only. Keep the true initial temperature
            # and stress in the storage, reversible work and energy ledgers.
            guess = solid.solve(**self.structure, delta_K=self.first_trial-self.reference)
            travel = np.asarray(guess["displacement_m"]) @ self.direction
            self.pressure = self.stop["stiffness_N_m3"]*(travel-self.stop["gap_m"])
            if self.heat_tol is not None:
                power = self.reversible_power(guess, self.first_trial, dt)
        for _ in range(self.limit):
            if self.clip:
                from .contact_heat import operator
                B = operator(self.x, self.stop["faces"], self.pressure, self.slope, self.base)
                reduced = B[free][:, free]
                cooling = (B @ (T-bath))[free]
            else:
                conductance = self.weights*(self.base+self.slope*self.pressure)
                reduced = L.T @ diags(conductance) @ L
                cooling = L.T @ (conductance*change)
            temp = T.copy()
            if free.any():
                direct = factor(lhs+reduced,"check local stop time step")
                temp[free] += direct(rhs-power[free]-cooling)
            state = solid.solve(**self.structure,delta_K=temp-self.reference)
            if self.clip:
                travel = np.asarray(state["displacement_m"]) @ self.direction
                actual = self.stop["stiffness_N_m3"]*(travel-self.stop["gap_m"])
                error = float(np.max(abs(actual[self.ids]-self.pressure[self.ids])))
            else:
                if self.normal is None:
                    self.normal,_,_,_ = _samples([self.stop],self.x,self.structure["tetrahedra"],
                                                 state.get("mid_edges"),state["dofs"])
                u = np.asarray(state["displacement_m"]+state.get("mid_displacement_m",[])).ravel()
                actual = self.stop["stiffness_N_m3"]*np.maximum(0.,self.normal@u-self.stop["gap_m"])
                error = float(np.max(abs(actual-self.pressure)))
            trace.append(error)
            extra = {}
            if self.heat_tol is not None:
                target = self.reversible_power(state, temp, dt)
                heat_trace.append(float(np.linalg.norm(target-power, 1)))
            if self.contact_tol is not None:
                # Re-evaluate the pressure-dependent part at the same trial
                # temperature. Include constrained nodes (thermostat loads).
                if self.clip:
                    def patch(p):
                        return operator(self.x, self.stop["faces"], p, self.slope)
                    mismatch = (patch(actual)-patch(self.pressure)) @ (temp-bath)
                else:
                    dh = self.slope*(actual-self.pressure)
                    mismatch = self.L.T @ (self.weights*dh*(self.L @ (temp-bath)))
                contact_trace.append(float(np.linalg.norm(mismatch, 1)))
                extra.update(contact_trace_W=contact_trace,
                             contact_mismatch_W=contact_trace[-1])
            if (error<=self.tol and (not heat_trace or heat_trace[-1]<=self.heat_tol)
                    and (not contact_trace or contact_trace[-1]<=self.contact_tol)):
                if heat_trace:
                    self.previous_temperature = temp.copy()
                    self.previous_stress = np.asarray(state["stress_Pa"])
                    self.power = power
                    extra.update(reversible_J=float(dt*power.sum()), heat_trace_W=heat_trace)
                    if self.structure.get("energy_audit"):
                        current = self.energy(state, temp)
                        extra["energy_change"] = {k: v-self.previous_energy[k]
                                                  for k, v in current.items()}
                        self.previous_energy = current
                if seeded:
                    extra["first_trial_K"] = self.first_trial.tolist()
                T[:] = temp
                if self.clip:
                    trial = self.pressure[self.ids].tolist()
                    self.pressure = actual
                    flux = B @ (T-bath)
                    stop = state["stop_resultants"][self.index]
                    return flux, dict(source=self.source, stop=self.index, bath_K=float(bath),
                        compression_N=-stop["normal_force_N"], max_mismatch_Pa=error,
                        active_area_m2=stop["active_area_m2"], nodes=self.ids.tolist(),
                        trial_signed_pressure_Pa=trial,
                        signed_pressure_Pa=actual[self.ids].tolist(),
                        nodal_heat_J=(dt*flux[self.ids]).tolist(),
                        mean_temperature_K=float(np.average(self.L@T, weights=self.weights)),
                        heat_J=float(dt*flux.sum()), conductance_W_K=float(B.sum()),
                        trace_Pa=trace, **extra)
                delta = self.L @ (T-bath)
                flux = conductance*delta
                self.pressure = actual
                return self.L.T @ flux,dict(source=self.source,stop=self.index,bath_K=float(bath),
                    compression_N=float(self.weights@actual),max_mismatch_Pa=error,
                    mean_temperature_K=float(np.average(self.L@T,weights=self.weights)),
                    heat_J=float(dt*flux.sum()),conductance_W_K=float(conductance.sum()),
                    pressure_Pa=actual.tolist(),temperature_K=(bath+delta).tolist(),
                    sample_delta_K=delta.tolist(),
                    sample_conductance_W_K=conductance.tolist(),sample_heat_J=(dt*flux).tolist(),trace_Pa=trace,**extra)
            self.pressure = (1-self.relaxation)*self.pressure+self.relaxation*actual
            if heat_trace:
                power += self.relaxation*(target-power)
        info = f", heat mismatch {heat_trace[-1]:g} W" if heat_trace else ""
        if contact_trace:
            info += f", contact power mismatch {contact_trace[-1]:g} W"
        failure = IterationLimit(
            f"local feedback interval {i}: mismatch {error:g} Pa{info}; check step and relaxation")
        failure.interval = i
        failure.history = dict(trace_Pa=trace, heat_trace_W=heat_trace, contact_trace_W=contact_trace)
        raise failure
