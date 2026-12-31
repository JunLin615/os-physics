"""Single Maxwell branch in parallel with the equilibrium spring."""
import numpy as np

from .overlap import _array

KEYS = tuple("viscous_"+k for k in ("xx","yy","zz","xy","yz","zx"))


class Relaxation:
    def __init__(self, laws, names, groups, fields, dt):
        if not laws or set(laws)-set(names):
            raise ValueError("specify relaxation for present materials")
        self.z = np.zeros((len(names),6))
        self.beta = np.zeros(len(names))
        self.r = np.ones(len(names))
        for key,g in groups.items():
            name = key[1]
            if name not in laws:
                continue
            law = laws[name]
            if (set(law)!={"fraction","tau_s"} or not 0<law["fraction"]<=1
                    or not 0<law["tau_s"]<np.inf):
                raise ValueError("use positive relaxation time and fraction up to one")
            internal = fields[key].get("memory",{}).get("internal",{})
            if set(KEYS)-internal.keys():
                raise ValueError("need six viscous strain components in material memory")
            ids = g["cells"]
            self.z[ids] = _array([internal[k] for k in KEYS],(6,len(ids)),"viscous strain").T
            self.beta[ids] = law["fraction"]
            self.r[ids] = 1/(1+dt/law["tau_s"])
        self.scale = 1-self.beta+self.beta*self.r
        if min(self.scale)<=0:
            raise ValueError("unresolved relaxation time")

    def tangent(self, i, material):
        if not self.beta[i]:
            return material
        if "E_Pa" not in material or material.get("elasticity") is not None:
            raise ValueError("use isotropic relaxation")
        return dict(material,E_Pa=material["E_Pa"]*self.scale[i])

    def preload(self, records, size):
        load = np.zeros(size)
        for i,(dofs,B,D,_,V) in enumerate(records):
            load[dofs] += (self.beta[i]*self.r[i]/self.scale[i])*V*B.T @ D @ self.z[i]
        return load

    def trial(self, records, strain, last):
        rows = []
        for i,((_,_,D,_,V),e,e0) in enumerate(zip(records,strain,last)):
            beta,r,z = self.beta[i],self.r[i],self.z[i]
            C = D/self.scale[i]
            dz = (1-r)*(e-z)
            spring = r*(e-z)
            stress = C @ ((1-beta)*e+beta*spring)
            def energy(a,b):
                return float(.5*V*((1-beta)*(a @ C @ a)+beta*(b @ C @ b)))
            rows.append(dict(viscous_strain=(z+dz).tolist(),stress_Pa=stress.tolist(),
                before_J=energy(e0,e0-z),elastic_J=energy(e,spring),
                strain_work_J=float(V*stress @ (e-e0)),
                dissipated_J=float(V*beta*r*(1-r)*((e-z) @ C @ (e-z))),
                backward_euler_J=energy(e-e0,spring-(e0-z))))
        return rows
