"""Fully implicit scalar contact conductance in a linear transient thermal solve."""
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags

from . import solid


class Feedback:
    def __init__(self, structure, reference_K, x, patch, count, *, source, stop,
                 bath_K, background_W_m2K, slope_W_m2K_N, bracket_N, tolerance_N=1e-7):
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
        self.structure,self.reference,self.index = structure,reference_K,stop
        self.source,self.bounds,self.tol = source,bracket_N,tolerance_N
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

        def residual(force):
            return trial(force)[2]-force

        lo,hi = self.bounds
        a,b = residual(lo),residual(hi)
        if a and b and (a>0)==(b>0):
            raise ValueError(f"stop feedback interval {i}: bracket misses a sign change ({a:g}, {b:g} N)")
        root = brentq(residual,lo,hi,xtol=.01*self.tol)
        temp,h,force = trial(root)
        if abs(force-root)>self.tol:
            raise RuntimeError(f"unresolved stop feedback at interval {i}")
        T[:] = temp
        loss = h*(self.B @ (T-bath))
        return loss,dict(source=self.source,stop=self.index,compression_N=force,h_W_m2K=h,
                         mismatch_N=force-root,bath_K=float(bath),heat_J=float(dt*loss.sum()),
                         mean_temperature_K=float(np.average(T,weights=self.area_weights)),trace=trace)
