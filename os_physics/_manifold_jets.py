"""Partitioned common port with plunging return and optional gas suspension."""
from math import fsum, sqrt

import numpy as np


def validate(ports, count):
    required = {"area_m2", "density_kg_m3", "seal_flow_m3_s"}
    optional = {"lane_fraction", "mix_area_m2", "air_ratio", "gas_R_J_kgK"}
    if len(ports) != 2:
        raise ValueError("give two same_port nozzles or null")
    for a in ports:
        if a is None:
            continue
        if set(a) not in (required, required | optional, required | optional | {"bubbles"}) or not all(
                0 < a[k] < np.inf for k in required):
            raise ValueError("invalid same_port area, density, sealing flow or plume keys")
        if "lane_fraction" in a:
            lanes = a["lane_fraction"]
            if (len(lanes) != count or not all(f > 0 for f in lanes)
                    or abs(fsum(lanes)-1) > 1e-12 or not 0 <= a["air_ratio"] < np.inf
                    or not 0 < a["gas_R_J_kgK"] < np.inf
                    or not a["area_m2"] <= a["mix_area_m2"] < np.inf):
                raise ValueError("check same_port lane fractions, mixing area and gas properties")


class Lanes:
    def __init__(self, ports, taps, tanks):
        self.items = []
        self.fall = np.zeros(2)
        self.suction = np.zeros(2)
        self.air = np.zeros(2)
        self.air_mass = np.zeros(2)
        self.exchange = np.zeros(2)
        self.inflow = np.zeros(2)
        self.outflow = np.zeros(2)
        self.mixed = np.zeros(2)
        self.launch = np.zeros(2)
        self.heat = np.zeros(2)
        self.gas_impulse = np.zeros(2)
        self.liquid_impulse = np.zeros(2)
        self.gas_kinetic = np.zeros(2)
        self.mixing = np.zeros(2)
        self.impact = np.zeros(2)
        self.coeff = np.zeros(taps.shape[-1])
        self.lift = np.zeros((2,taps.shape[-1]))
        for i,a in ports.items():
            if "lane_fraction" not in a:
                continue
            rho = a["density_kg_m3"]
            t = tanks[i]
            for j,f in enumerate(a["lane_fraction"]):
                b = taps[j,i]
                area = f*a["area_m2"]
                self.coeff += abs(b)*(.5*rho/area**2)
                # Lower lip is at the float reset level. Above the exposure
                # threshold a primed downcomer recovers static head until trip.
                if not t["wet"]:
                    self.lift[i] += b*rho*9.80665/t["area_m2"]
                self.items.append((i,b,a,area,f*a["mix_area_m2"],t["immerse_m3"]-t["liquid_m3"]))

    def offset(self, displacement):
        # Exposed ports are one-way. Their extra head opposes returns.
        return sum(self.lift[i]*max(0., gap+displacement[i])
                   for i,gap in {r[0]:r[-1] for r in self.items}.items())

    def solve(self, q, mobility):
        """Solve q = mobility @ (drive - K |q| q) by Newton iteration."""
        x = q
        tol = 2e-13*max(np.linalg.norm(q,np.inf),1e-18)
        for _ in range(60):
            k = self.coeff*np.abs(x)
            residual = x+mobility@(k*x)-q
            if np.linalg.norm(residual,np.inf) <= tol:
                return x
            x = x-np.linalg.solve(np.eye(len(x))+mobility*(2*k),residual)
        raise ValueError("unresolved common port velocity heads")

    def jet(self, i,b,a,area,spread,gap,volume,displacement,p,T):
        rho = a["density_kg_m3"]
        fall = abs(b@self.lift[i])*max(0.,gap+displacement[i])/rho
        v = sqrt((volume/area)**2+2*fall)
        air = volume*a["air_ratio"]*(2*fall/v**2) if fall else 0.
        gas_mass = air*p/(a["gas_R_J_kgK"]*T)
        incoming = rho*volume*v
        pickup = max(0.,sqrt(incoming*rho*spread)-rho*volume-gas_mass)
        return fall, v, gas_mass, pickup, air

    def accumulate(self, dt, q, displacement, pressure, temperature):
        for i,b,a,area,spread,gap in self.items:
            flow = b@q
            rho = a["density_kg_m3"]
            u = abs(flow)/area
            if flow >= 0:
                self.outflow[i] += flow*dt
                self.suction[i] += .5*rho*flow*u*u*dt
                continue
            volume = -flow*dt
            fall,v,gas,pickup_rate,air_rate = self.jet(
                i,b,a,area,spread,gap,-flow,displacement,pressure[i],temperature[i])
            gas_mass, pickup, air = dt*gas, dt*pickup_rate, dt*air_rate
            incoming = rho*volume*v
            speed = incoming/(rho*volume+gas_mass+pickup)
            self.gas_impulse[i] += gas_mass*speed
            self.liquid_impulse[i] += (rho*volume+pickup)*speed
            self.gas_kinetic[i] += .5*gas_mass*speed**2
            self.mixing[i] += .5*incoming*(v-speed)
            self.inflow[i] += volume
            self.exchange[i] += pickup/rho
            self.air[i] += air
            self.air_mass[i] += gas_mass
            self.launch[i] += rho*volume*u
            self.impact[i] += incoming
            self.mixed[i] += speed*(rho*volume+gas_mass+pickup)
            self.heat[i] += .5*incoming*v
            self.fall[i] += rho*volume*fall

    def report(self):
        return dict(lane_tanks=sorted({r[0] for r in self.items}),
                    fall_work_J=self.fall.tolist(),suction_loss_J=self.suction.tolist(),
                    air_recirculated_m3=self.air.tolist(),air_recirculated_kg=self.air_mass.tolist(),
                    lane_return_m3=self.inflow.tolist(),lane_withdrawal_m3=self.outflow.tolist(),
                    plume_gas_impulse_N_s=self.gas_impulse.tolist(),
                    plume_liquid_impulse_N_s=self.liquid_impulse.tolist(),
                    plume_gas_kinetic_J=self.gas_kinetic.tolist(),
                    plume_mixing_J=self.mixing.tolist(),
                    nozzle_impulse_N_s=self.launch.tolist(),plume_exchange_m3=self.exchange.tolist(),
                    plume_impulse_error_N_s=(self.mixed-self.impact).tolist())
