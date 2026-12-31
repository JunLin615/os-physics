"""Static thermoelastic response of a clamped rectangular brake track."""

from itertools import product

import numpy as np
from scipy.sparse import coo_matrix

from . import solid, _sparse
from .stage_stack import _numbers, _spec


class TrackElastic:
    def __init__(self, spec, shape, h):
        _spec(spec, {"E_Pa", "nu", "alpha_per_K", "normal_N", "shoe_N_m"}, {"approach_m", "tangential_N_m", "coupled_mu", "plastic"},
              "track elastic")
        E, nu, alpha, self.load, self.spring = _numbers(
            [spec[k] for k in ("E_Pa","nu","alpha_per_K","normal_N","shoe_N_m")],
            (5,), "elastic properties")
        if min(self.load, self.spring) <= 0:
            raise ValueError("give positive normal_N and shoe_N_m")
        self.approach = (float(_numbers(spec["approach_m"], (), "approach_m"))
                         if "approach_m" in spec else None)
        self.tangential = None
        if "tangential_N_m" in spec:
            self.tangential = _numbers(spec["tangential_N_m"], (2,), "tangential_N_m")
            if self.approach is None or min(self.tangential) < 0:
                raise ValueError("tangential_N_m needs approach_m and nonnegative flexure rates")
        self.mu = None
        if "coupled_mu" in spec:
            self.mu = float(_numbers(spec["coupled_mu"], (), "coupled_mu"))
            if self.mu < 0 or self.tangential is None:
                raise ValueError("coupled_mu needs tangential_N_m and a nonnegative cap")
        self.plastic = "plastic" in spec
        if self.plastic:
            law = spec["plastic"]
            _spec(law, {"yield_fraction","viscosity_Ns_m"}, set(), "plastic flexure")
            self.yield_ratio, self.eta = _numbers(
                [law["yield_fraction"],law["viscosity_Ns_m"]], (2,), "plastic law")
            if (self.mu is None or self.mu <= 0 or not 0 <= self.yield_ratio < 1
                    or self.eta <= 0 or self.tangential[0] != self.tangential[1]
                    or self.tangential[0] <= 0):
                raise ValueError("plastic needs positive coupled_mu, equal positive rates, "
                                 "positive viscosity_Ns_m and 0 <= yield_fraction < 1")
        D = solid._constitutive(E, nu, None)
        self.shape = shape[:2]
        self.area = h[0]*h[1]

        # Identical axis-aligned Q1 bricks with constant cell temperature.
        signs = np.array(list(product([-1, 1], repeat=3)))
        K = np.zeros((24, 24))
        r = np.zeros(24)
        for point in signs/np.sqrt(3):
            hats = (1+point*signs)/2
            grad = signs/h*np.roll(hats, 1, axis=1)*np.roll(hats, 2, axis=1)
            B = solid._strain_matrix(grad)
            K += B.T @ D @ B * np.prod(h)/8
            r += B.T @ D @ np.array([alpha]*3+[0.]*3) * np.prod(h)/8

        dims = np.array(shape)+1
        cells = np.indices(shape).reshape(3,-1).T
        ids = np.ravel_multi_index((cells[:, None, :]+(signs+1)//2).transpose(2,0,1), dims)
        dof = (3*ids[:, :, None] + np.arange(3)).reshape(-1,24)
        n = 3*np.prod(dims)
        free = np.flatnonzero(np.arange(n)//3 % dims[2] != shape[2])
        A = _sparse.matrix(dof, np.broadcast_to(K,(len(cells),24,24)), n)
        inverse = _sparse.factor(A[free][:, free], "unresolved track stiffness")

        # Reciprocity avoids a separate solve for each thermal cell.
        # Face average and uniform pressure are work conjugates.
        front = 3*ids[cells[:,2]==0, ::2]+2
        count = len(front)
        H = coo_matrix((np.full(front.size,.25),
                        (np.repeat(np.arange(count),4), front.ravel())), shape=(count,n)).tocsr()
        self.compliance = np.empty((count,count))
        self.thermal = np.empty((count,len(cells)))
        for j in range(count):
            u = np.zeros(n)
            u[free] = inverse(H[j:j+1].toarray().ravel()[free])
            self.compliance[j] = H @ u
            self.thermal[j] = u[dof] @ r

        if self.tangential is not None:
            # Independent shear backing of the same mesh and elastic law.
            # Cell-major local x,y traces. No normal/shear cross-compliance.
            points = (front[:,None,:]-np.array([2,1])[None,:,None]).reshape(-1,4)
            S = coo_matrix((np.full(points.size,.25), (np.repeat(np.arange(len(points)),4),
                            points.ravel())), shape=(len(points),n)).tocsr()
            self.lateral = np.empty((2*count,2*count))
            if self.mu is not None:
                cross = np.empty((2*count,count))
                lateral_heat = np.empty((2*count,len(cells)))
            for j in range(2*count):
                u = np.zeros(n)
                u[free] = inverse(S[j:j+1].toarray().ravel()[free])
                self.lateral[j] = S @ u
                if self.mu is not None:
                    cross[j] = H @ u
                    lateral_heat[j] = u[dof] @ r
            if self.mu is not None:
                self.xyz = np.block([[self.compliance,cross.T],[cross,self.lateral]])
                self.warp = np.vstack((self.thermal,lateral_heat))

    @staticmethod
    def condensed(stiffness, compliance, jacobian):
        root = np.sqrt(stiffness)
        scaled = root[:,None]*jacobian
        block = np.eye(len(root))+root[:,None]*compliance*root
        return root[:,None]*np.linalg.solve(block, scaled)

    def solve(self, temperature_rise, footprint, approach_m=None):
        warp = self.thermal @ temperature_rise.ravel()
        spring = self.spring * footprint.ravel()
        # f = spring * positive(approach - warp - compliance @ f).
        # Solve in square-root stiffness coordinates for very small tail weights.
        root = np.sqrt(spring)
        A = np.eye(len(root)) + root[:,None]*self.compliance*root
        active = spring > 0
        for _ in range(2*len(root)+10):
            a = root[active]
            block = A[np.ix_(active, active)]
            force = np.zeros_like(root)
            if approach_m is None:
                response, offset = np.linalg.solve(block, np.column_stack((a, a*warp[active]))).T
                approach = (self.load+a @ offset)/(a @ response)
                force[active] = a*(response*approach-offset)
            else:
                approach = approach_m
                if len(a):
                    force[active] = a*np.linalg.solve(block, a*(approach-warp)[active])
            surface = warp + self.compliance @ force
            update = (spring > 0) & (surface < approach)
            if np.array_equal(update, active):
                force = np.maximum(force, 0.)
                if approach_m is None and abs(force.sum()-self.load) > 1e-9*self.load:
                    break
                def grid(v):
                    return v.reshape(self.shape).tolist()
                if approach_m is not None:
                    residual = force-spring*np.maximum(approach-surface, 0.)
                    result = dict(free_warp_m=grid(warp), loaded_z_m=grid(surface),
                                  approach_m=grid(approach), pressure_Pa=grid(force/self.area),
                                  normal_N=float(force.sum()), residual_N=float(abs(residual).sum()),
                                  margin_m=float(np.max((approach-warp)[spring > 0])),
                                  elastic_J=float(.5*force @ (approach-warp)))
                    weights = (force/force.sum()).reshape(self.shape) if force.any() else footprint
                    return weights, result
                result = dict(free_warp_m=grid(warp), loaded_z_m=grid(surface),
                              approach_m=float(approach), pressure_Pa=grid(force/self.area),
                              normal_N=float(force.sum()), residual_N=float(force.sum()-self.load))
                return (force/force.sum()).reshape(self.shape), result
            if approach_m is None and not update.any():
                break
            active = update
        raise ValueError("track pressure unresolved, check load, compliance and mesh")

    def coupled(self, rise, footprint, approach, shear):
        """Common Q1 substrate. Radial cap on the deformation-error spring."""
        n = len(footprint)
        rates = np.r_[self.spring*footprint,(footprint[:,None]*self.tangential).ravel()]
        free = self.warp @ rise.ravel()
        target = np.r_[approach,shear]-free
        # Relax the displacement/traction fixed point on stiff shoes.
        bound = np.max(rates*np.abs(self.xyz).sum(axis=1))
        relax = 1/(1+bound)
        forces = np.zeros(3*n)
        for iteration in range(500):
            trial = rates*(target-self.xyz @ forces)
            normal = np.maximum(trial[:n],0.)
            lateral = trial[n:].reshape(n,2)
            length = np.linalg.norm(lateral,axis=1)
            cap = self.mu*normal
            limited = length>cap
            lateral[limited] *= (cap[limited]/length[limited])[:,None]
            updated = np.r_[normal,lateral.ravel()]
            error = np.linalg.norm(updated-forces,np.inf)
            if error <= 1e-11*max(self.load,np.linalg.norm(updated,np.inf)):
                forces = updated
                break
            forces += relax*(updated-forces)
        else:
            raise ValueError("unresolved coupled track, check shoe rates and contact mesh")
        normal = forces[:n]
        loaded = free+self.xyz @ forces
        def grid(v):
            return v.reshape(self.shape).tolist()
        active = normal>0
        # Freeze the capped drag, including direction, in the spectrum.
        rates[:n] *= active
        rates[n:] *= np.repeat(active & ~limited & (self.mu > 0),2)
        result = dict(free_warp_m=grid(free[:n]), loaded_z_m=grid(loaded[:n]),
                      approach_m=grid(approach),pressure_Pa=grid(normal/self.area),
                      normal_N=float(normal.sum()),residual_N=float(error),
                      margin_m=float(np.max(target[:n][footprint>0])),
                      capped=grid(active & limited), iterations=iteration+1,
                      loaded_xy_m=loaded[n:].reshape(*self.shape,2).tolist(),
                      backing_J=float(.5*forces @ self.xyz @ forces))
        weights = normal/normal.sum() if normal.any() else footprint
        return (weights.reshape(self.shape),result), forces[n:], rates
