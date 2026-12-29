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


class LocalFeedback:
    """Resolve pressure at the same quadrature points as the mechanical stop."""
    def __init__(self,structure,reference_K,x,patch,count,*,source,stop,bath_K,
                 background_W_m2K,slope_W_m2K_Pa,initial_Pa=0.,relaxation=.5,
                 tolerance_Pa=.01,max_iterations=80):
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
        self.relaxation = relaxation
        self.normal = None

    def advance(self,i,T,H,A,free,cap,dt,applied,factor):
        from ._stops import _samples
        bath = self.bath[i]
        lhs = A + diags(cap[free]/dt)
        rhs = (applied-H@T)[free]
        L = self.L[:,free]
        change = self.L @ (T-bath)
        trace = []
        for _ in range(self.limit):
            conductance = self.weights*(self.base+self.slope*self.pressure)
            temp = T.copy()
            if free.any():
                direct = factor(lhs+L.T @ diags(conductance) @ L,"check local stop time step")
                temp[free] += direct(rhs-L.T @ (conductance*change))
            state = solid.solve(**self.structure,delta_K=temp-self.reference)
            if self.normal is None:
                self.normal,_,_,_ = _samples([self.stop],self.x,self.structure["tetrahedra"],
                                             state.get("mid_edges"),state["dofs"])
            u = np.asarray(state["displacement_m"]+state.get("mid_displacement_m",[])).ravel()
            actual = self.stop["stiffness_N_m3"]*np.maximum(0.,self.normal@u-self.stop["gap_m"])
            error = float(np.max(abs(actual-self.pressure)))
            trace.append(error)
            if error<=self.tol:
                T[:] = temp
                delta = self.L @ (T-bath)
                flux = conductance*delta
                self.pressure = actual
                return self.L.T @ flux,dict(source=self.source,stop=self.index,bath_K=float(bath),
                    compression_N=float(self.weights@actual),max_mismatch_Pa=error,
                    mean_temperature_K=float(np.average(self.L@T,weights=self.weights)),
                    heat_J=float(dt*flux.sum()),conductance_W_K=float(conductance.sum()),
                    pressure_Pa=actual.tolist(),temperature_K=(bath+delta).tolist(),
                    sample_delta_K=delta.tolist(),
                    sample_conductance_W_K=conductance.tolist(),sample_heat_J=(dt*flux).tolist(),trace_Pa=trace)
            self.pressure = (1-self.relaxation)*self.pressure+self.relaxation*actual
        raise RuntimeError(f"local feedback interval {i}: mismatch {error:g} Pa; check step and relaxation")
