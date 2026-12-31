"""Implicit pulse heat balance on the same material contact traces."""
import numpy as np
from scipy.sparse import diags

from . import solid, surface_contact


class PulseHeat:
    def __init__(self, case, stage, row, x, links, index, area, params, baths, G, *,
                 friction_heat_to_faces, tolerance_K=1e-9, max_coupling=20):
        if "times_s" not in case.get("thermal", {}):
            raise ValueError("pulse heat needs transient thermal preload")
        if (type(tolerance_K) not in (float, int) or not 0 < tolerance_K < np.inf
                or type(max_coupling) is not int or max_coupling < 1):
            raise ValueError("check positive tolerance_K and max_coupling")
        share = surface_contact._array(friction_heat_to_faces, (len(case["patches"]),),
                                       "friction_heat_to_faces")[index]
        if np.any((share < 0) | (share > 1)):
            raise ValueError("use friction_heat_to_faces fractions in [0,1]")
        self.deposit = G.maximum(0).T @ diags(share) - G.minimum(0).T @ diags(1-share)
        self.tolerance = tolerance_K
        self.limit = max_coupling
        self.area, self.params, self.baths, self.G = area, params, baths, G
        self.initial = np.asarray(row["temperature_K"])
        self.previous = self.initial
        self.extra = np.asarray(case["steps"][stage].get("extra_power_W", np.zeros(len(x))))
        s = case["structure"]
        materials = [dict(m) for m in s["materials"]]
        laws = [solid._expansion(m) for m in materials]
        structure = dict(s, materials=materials, alpha_laws=laws)
        records = solid._assemble(**structure)[4]
        self.expansion = surface_contact._expansion(structure, records, x.size)
        self.elastic = np.stack([r[2] for r in records])
        self.balance = surface_contact._thermal(structure, x, links=links, **case["thermal"])[0]

    def mechanics(self, temperature, links):
        delta = temperature-self.initial
        links.expand(delta, 0.)
        force, strain = self.expansion(delta)
        correction = np.einsum("ijk,ik->ij", self.elastic, strain)
        return force, correction

    def update(self, dt, law, anchors):
        pressure, shear, _, state, updated, _ = law
        slip = np.where(state == "slip", np.linalg.norm(updated-anchors, axis=1), 0.)
        work = self.area*np.linalg.norm(shear, axis=1)*slip
        deposit = self.deposit @ work
        conductance = self.area*(self.params[5]+self.params[6]*pressure)
        target, fields = self.balance(self.G, self.baths, conductance,
                                      self.extra+deposit/dt, self.previous, dt)
        fields.update(friction_J=float(work.sum()), friction_nodal_J=deposit.tolist(),
                      slip_m=slip.tolist(), conductance_W_K=conductance.tolist())
        return target, fields
