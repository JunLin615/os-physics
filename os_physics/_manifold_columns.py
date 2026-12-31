"""Open-system plug momentum with a flooded entrance stub at either end."""

import numpy as np

from ._manifold_slugs import size


class Columns:
    def __init__(self, network, columns, taps, G, head, seats, dry):
        self.axes = []
        self.rows = {}
        for j,a in enumerate(network.get("motion",[])):
            if not a or "attached" not in a:
                continue
            cfg = a["attached"]
            area = a["area_m2"]
            density = a["density_kg_m3"]
            full = network["full"][j]
            self.rows[j] = []
            for i,v in enumerate(cfg["velocity_m_s"]):
                k = int(taps[j,i].argmax())
                if full:
                    head[k] = density*9.80665*a["rise_m"]
                volume = size(columns[j][i])+cfg["stub_m3"]*(1+int(full))
                self.rows[j].append(len(self.axes))
                # A full line has both intake and discharge, but constant mass.
                self.axes.append((k,area,density/area**2,volume,v*area,int(not full),
                                  int(seats[k] or (full and 1 in dry)),int(i in dry)))
        (idx,self.area,self.r,self.volume,self.q0,self.variable,positive,negative) = (
            np.array(self.axes).reshape(-1,8).T)
        self.idx = idx.astype(int)
        self.g = G[self.idx]
        blocked = (self.g==0)|(positive*self.q0 < 0)|(negative*self.q0 > 0)
        self.mass = self.volume*self.r
        stopped = np.where(blocked,self.q0,0.)
        self.stop_heat = .5*self.mass*stopped**2
        self.stop_impulse = self.area*self.mass*stopped
        self.q0[blocked] = 0.
        self.low = (positive>0) & (self.q0==0)
        self.high = (negative>0) & (self.q0==0)

    def forces(self, x, q, drive):
        # When filling, bring stationary liquid up to bore speed. Outflow
        # carries off its local momentum. Each crossing loses half mv².
        k = self.idx
        u = q[k]
        mass = self.mass+self.variable*self.r*x[k]
        pressure = drive[k]-u/np.where(self.g>0,self.g,1.)
        entry = self.r*np.where(self.variable,np.maximum(u,0.),np.abs(u))*u
        force = pressure-entry
        force[(self.g==0)|(self.low & (u<=0)&(force<0))|
              (self.high & (u>=0)&(force>0))] = 0.
        return mass,force

    def finish(self, network, q, x, impulses, audit):
        final = q[self.idx]
        mass = self.mass+self.variable*self.r*x[self.idx]
        for j,rows in self.rows.items():
            cfg = network["motion"][j]["attached"]
            cfg["velocity_m_s"] = (final[rows]/self.area[rows]).tolist()
        audit.update(column_initial_kg=(self.mass*self.area**2).tolist(),
                     column_final_kg=(mass*self.area**2).tolist(),
                     column_stop_J=self.stop_heat.tolist(),
                     column_stop_N_s=self.stop_impulse.tolist(),
                     column_indices=self.idx.tolist(),column_flow_m3_s=final.tolist(),
                     column_momentum_N_s=(self.area*mass*final).tolist(),
                     column_impulse_error_N_s=(
                         self.area*(mass*final-self.mass*self.q0-impulses)).tolist())
        return .5*(mass@final**2-self.mass@self.q0**2)


def capture(spec, islands, closed, end_volumes, *, groups=None):
    """Conserve momentum in every contiguous group, including the end stubs."""
    cfg = spec["attached"]
    rho = spec["density_kg_m3"]
    mass = [rho*(v+cfg["stub_m3"]) for v in end_volumes]
    mass[1:1] = [rho*size(part) for _,part in islands]
    left,right = cfg["velocity_m_s"]
    speeds = [left,*spec["velocity_m_s"],-right]
    result = []
    lost = 0.
    start = 0
    for i in range(len(mass)):
        if i in closed:
            continue
        block = slice(start,i+1)
        u = np.dot(mass[block],speeds[block])/sum(mass[block])
        heat = .5*sum(m*(v-u)**2 for m,v in zip(mass[block],speeds[block]))
        lost += heat
        if groups is not None and i > start:
            groups.append(dict(first=start, mass_kg=mass[block], speed_m_s=speeds[block],
                               merged_kg=sum(mass[block]), merged_m_s=float(u),
                               heat_J=float(heat)))
        result.append(float(u))
        start = i+1
    cfg["velocity_m_s"] = result if len(result)==1 else [result[0],-result[-1]]
    spec["velocity_m_s"] = result[1:-1]
    return lost
