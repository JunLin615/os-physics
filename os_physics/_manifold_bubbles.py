"""Screened, dilute gas in two stirred liquid layers at tank gas p,T."""
from math import fsum, isfinite

import numpy as np


def initial(network, tanks):
    populations = []
    for i, port in enumerate(network.get("same_port", [])):
        if not port or "bubbles" not in port:
            continue
        cfg = port["bubbles"]
        t = tanks[i]
        if ("overturn_m3_s" not in t or set(cfg) != {"rise_m_s", "initial_kg"}
                or not 0 <= cfg["rise_m_s"] < np.inf or len(cfg["initial_kg"]) != 2
                or not all(0 <= m < np.inf for m in cfg["initial_kg"])):
            raise ValueError("bubbles need overturn_m3_s, nonnegative rise_m_s and two layer masses")
        populations.append(dict(tank=i, layer_kg=list(cfg["initial_kg"])))
    if populations:
        network["bubbles"] = populations


class Suspension:
    def __init__(self, population, tank, port, lanes, gamma):
        self.i = population["tank"]
        self.population = population
        self.start = population["layer_kg"]
        self.mix = tank["overturn_m3_s"] if tank["lower_K"] > tank["upper_K"] else 0.
        self.slip = port["bubbles"]["rise_m_s"]*tank["area_m2"]
        self.lower = tank["lower_m3"]
        self.upper = tank["liquid_m3"] - self.lower
        self.R = port["gas_R_J_kgK"]
        self.cp = gamma/(gamma-1)
        self.lanes = lanes
        self.T = tank["gas_K"]
        self.mass = tank["gas_Pa"]*(tank["capacity_m3"]-tank["liquid_m3"])/(self.R*self.T)
        if fsum(self.start) >= self.mass:
            raise ValueError("bubbles exhaust tank headspace")
        self.y0 = [*self.start]+[0.]*7
        self.scale = [self.mass*1e-4]*6+[self.mass*self.R*self.T*1e-4]*3

    def rhs(self, y, q, displacement, p, T, dp, dT):
        i = self.i
        lo, hi = y[:2]
        withdrawal = capture = 0.
        exchange = self.mix
        for j,b,a,area,spread,gap in self.lanes.items:
            if j != i:
                continue
            rate = b@q
            if rate >= 0:
                withdrawal += rate
                continue
            _, _, gas, pickup, _ = self.lanes.jet(i,b,a,area,spread,gap,-rate,displacement,p,T)
            capture += gas
            exchange += pickup/a["density_kg_m3"]
        # Pure-liquid pickup. Strip its gas and replenish from the top.
        lower = lo/self.lower
        upper = hi/(self.upper-displacement[i])
        down = (exchange+withdrawal)*upper-exchange*lower
        up = self.slip*lower
        screen = withdrawal*lower
        release = self.slip*upper
        dm = capture-screen-release
        # dV_b = R d(m T / p). Treat phase changes of location as open
        # mass fluxes at reservoir enthalpy. Equilibration heat is internal.
        mass = lo+hi
        work = -self.R*(dm*T+mass*(dT-T*dp/p))
        heat = self.R*mass*(self.cp*dT-T*dp/p)
        enthalpy = self.cp*self.R*T*dm
        return [down-up, dm-down+up, down, up, screen, release, work, heat, enthalpy]

    def report(self, y, p, T, volume, gamma):
        lo, hi, down, up, screen, release, work, heat, enthalpy = y
        total = p*volume/(self.R*T)
        if (not all(isfinite(x) for x in y) or min(lo, hi) < -self.mass*1e-13
                or lo+hi >= total):
            raise ValueError("unresolved bubble inventories or exhausted tank headspace")
        self.population["layer_kg"] = layers = [max(0.,lo), max(0.,hi)]
        mass = fsum(layers)
        delta = mass-fsum(self.start)
        stored = self.R*(mass*T-fsum(self.start)*self.T)/(gamma-1)
        return dict(tank=self.i, layer_kg=layers, layer_gas_m3=[m*self.R*T/p for m in layers],
                    headspace_kg=total-mass, net_down_kg=down, slip_up_kg=up,
                    screen_kg=screen, surface_kg=release,
                    mass_error_kg=delta+screen+release-self.lanes.air_mass[self.i],
                    stored_J=stored, compression_J=work, equilibrium_heat_J=heat,
                    enthalpy_J=enthalpy, energy_error_J=stored-work-heat-enthalpy)
