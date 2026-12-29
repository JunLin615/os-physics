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

    def mix(self, feeds, times_s):
        """Adiabatic external mixer, scalar steady or prescribed interval inputs."""
        if not isinstance(feeds,list) or len(feeds)<2:
            raise ValueError("provide at least two feeds")
        count = 1 if times_s is None else len(times_s)-1
        if count < 1:
            raise ValueError("provide at least one interval")

        def column(row, key):
            x = np.asarray(row[key],float)
            if (x.ndim and (times_s is None or x.shape!=(count,))) or not np.isfinite(x).all():
                raise ValueError(f"feed {key} needs a finite scalar or interval history")
            return np.broadcast_to(x,(count,))

        for feed in feeds:
            if (not isinstance(feed,dict) or set(feed)!={"source","inlet_K","mass_rate_kg_s"}
                    or not isinstance(feed["source"],str) or not feed["source"].strip()):
                raise ValueError("provide source, inlet_K and mass_rate_kg_s per feed")
        rate = np.array([column(row,"mass_rate_kg_s") for row in feeds])
        inlet = np.array([column(row,"inlet_K") for row in feeds])
        if np.any(rate<0) or inlet.min()<self.t[0] or inlet.max()>self.t[-1]:
            raise ValueError("feed rates must be nonnegative and temperatures inside table")
        total = rate.sum(axis=0)
        if not np.isfinite(total).all():
            raise ValueError("invalid total mass rate")
        h = self.enthalpy(inlet)
        mean = (h*(rate/np.where(total>0,total,1))).sum(axis=0)
        # Invert H_i + cp_i*x + slope*x²/2 using the rationalized positive root.
        knots = self.enthalpy(self.t)
        mean = np.clip(mean,0,knots[-1])
        i = np.clip(np.searchsorted(knots,mean)-1,0,len(knots)-2)
        cp = np.array(self.summary["cp_J_kgK"])
        slope = np.diff(cp)/np.diff(self.t)
        delta = mean-knots[i]
        end_cp = np.sqrt(np.maximum(0,cp[i]**2+2*slope[i]*delta))
        mixed = np.clip(self.t[i]+2*delta/(cp[i]+end_cp),self.t[i],self.t[i+1])

        def ledger(index, outlet, duration):
            flow = total[index]
            gains = (1 if duration is None else duration)*rate[:,index]*(self.enthalpy(outlet)-h[:,index])
            return dict(inlet_K=float(mixed[index]) if flow else None,
                        mass_rate_kg_s=float(flow),sources=[f["source"] for f in feeds],
                        **{"feed_J" if duration is not None else "feed_W":gains.tolist()})

        if times_s is None:
            return total[0],mixed[0],ledger
        return total,mixed,ledger
