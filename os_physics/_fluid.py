"""Integrate single-phase specific heat tables for logged mass flow."""
import numpy as np
from scipy.interpolate import PPoly

from .material_table import _columns


class Fluid:
    def __init__(self, source, csv_text):
        data = _columns(source,csv_text)
        if set(data)!={"T_K","cp_J_kgK"}:
            raise ValueError("fluid requires just T_C or T_K and cp_J_kgK")
        t,cp = data["T_K"],data["cp_J_kgK"]
        if (not np.isfinite([t,cp]).all() or min(t)<=0 or min(cp)<=0 or np.any(np.diff(t)<=0)):
            raise ValueError("fluid needs increasing positive T_K and positive specific heat")
        self.t = t
        self.enthalpy = PPoly(np.vstack((np.diff(cp)/np.diff(t),cp[:-1])),t,
                              extrapolate=False).antiderivative()
        self.summary = dict(source=source,temperature_K=t.tolist(),cp_J_kgK=cp.tolist())

    def energy(self, knots, inlet, outlet, mass, lags):
        # Split at every inlet or outlet crossing. The remaining integrand
        # is linear mass rate times a quadratic enthalpy difference.
        out = np.empty(len(knots)-1)
        points = np.array([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)])
        for i,dt in enumerate(np.diff(knots)):
            cuts = [0.,1.]
            lines = []
            for y,tau in zip((inlet,outlet),lags):
                delta = y[i+1]-y[i]
                start = y[i]+tau*delta/dt
                end = start+delta
                if min(start,end)<self.t[0] or max(start,end)>self.t[-1]:
                    raise ValueError("temperature outside fluid table, including probe correction")
                if delta:
                    inside = self.t[(self.t>min(start,end)) & (self.t<max(start,end))]
                    cuts.extend((inside-start)/delta)
                lines.append((start,delta))
            cuts = np.unique(cuts)
            width = np.diff(cuts)
            u = cuts[:-1,None]+width[:,None]*points
            cold,hot = [self.enthalpy(t+d*u) for t,d in lines]
            rate = mass[i]+(mass[i+1]-mass[i])*u
            out[i] = dt/2 * (width @ ((hot-cold)*rate).sum(axis=1))
        return out
