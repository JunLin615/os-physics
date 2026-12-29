"""Independent synthetic Q2 brick comparison for the steady finite fixture."""
import argparse
from functools import reduce
from itertools import product
import json

import numpy as np
from scipy import sparse as sp
from scipy.optimize import root
from scipy.sparse.linalg import splu


def _line(count, length, order=3):
    """Return Q2 values, physical derivatives and weights in consecutive elements."""
    s, w = np.polynomial.legendre.leggauss(order)
    h = length/count
    shape = np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2]).T
    grad = np.array([s-.5, -2*s, s+.5]).T*2/h

    def assemble(local):
        col = 2*np.arange(count)[:, None] + np.arange(3)
        return sp.csr_matrix((np.tile(local.ravel(), count),
                              np.repeat(col, order, axis=0).ravel(),
                              np.arange(count*order+1)*3),
                             shape=(count*order, 2*count+1))
    return assemble(shape), assemble(grad), np.tile(w*h/2, count)


def _tensor(*matrices):
    return reduce(lambda a, b: sp.kron(a, b, format="csr"), matrices)


def _mass(line, first=0, last=None):
    v, _, w = line
    sel = slice(3*first, None if last is None else 3*last)
    return v[sel].T @ sp.diags(w[sel]) @ v[sel]


def _responses(matrix, fixed, rhs):
    free = np.setdiff1d(np.arange(matrix.shape[0]), fixed)
    out = np.zeros_like(rhs)
    out[free] = splu(matrix[free][:, free].tocsc()).solve(rhs[free])
    return out


def _thermal_basis(shape, orders):
    """Lift linear or quadratic temperature factors onto the brick nodes."""
    if (not isinstance(orders, (tuple, list)) or len(orders) != 3
            or any(type(q) is not int or q not in (1, 2) for q in orders)):
        raise ValueError("supply three thermal orders, 1 or 2")
    factors = []
    for n, order in zip(shape, orders):
        if order == 2:
            factors.append(sp.eye(n))
            continue
        rows = np.arange(n)
        odd = rows[1::2]
        # An edge midpoint receives half the value at each endpoint.
        factors.append(sp.csr_matrix((np.r_[1.-.5*(rows%2), .5*np.ones(len(odd))],
                                      (np.r_[rows, odd], np.r_[rows//2, odd//2+1])),
                                     shape=(n, n//2+1)))
    coarse = tuple(a.shape[1] for a in factors)
    top = np.arange(coarse[2]-1, np.prod(coarse), coarse[2])
    return _tensor(*factors), top


class Fixture:
    """Condense the linear bulk to shoe nodes for repeated boundary solves."""

    def __init__(self, plane=1, layers=1, order=8, *, alpha_slope_per_K2=0., modulus_GPa=70.,
                 _frozen=None, thermal_orders=(2, 2, 2), _prescribed=False):
        if any(type(k) is not int or k < 1 for k in (plane, layers, order)) or order < 3:
            raise ValueError("positive mesh counts and Gauss order >= 3 required")
        if not np.isfinite(alpha_slope_per_K2):
            raise ValueError("finite expansion slope required")
        self.quadratic = None
        p = plane
        x, y, z = lines = [_line(n, h) for n, h in
                           zip((10*p, 2*p, layers), (.020, .008, .004))]
        shape = tuple(a.shape[1] for a, _, _ in lines)
        n = int(np.prod(shape))
        grid = np.arange(n).reshape(shape)
        shoe = grid[18*p:, :, 0].ravel()
        probes = grid[[4*p, 12*p], 2*p, -1]
        self.settings = dict(plane=p, layers=layers, order=order)

        # Gij = integral of test derivative i times trial derivative j.
        # Index 3 denotes an undifferentiated shape function.
        def form(i, j):
            return _tensor(*(line[int(i == a)].T @ sp.diags(line[2]) @ line[int(j == a)]
                             for a, line in enumerate(lines)))

        axes = range(3)
        G = {(i, j): form(i, j) for i, j in product(axes, repeat=2)}
        laplace = sum(G[i, i] for i in axes)
        bottom = sp.diags([1.] + [0.]*(shape[2]-1))
        base = _tensor(_mass(x), _mass(y), bottom)
        pad_parts = [_tensor(_mass(x, a, b), _mass(y, c, d), bottom)
                     for a, b, c, d in ((0,p,0,p), (6*p,7*p,0,p), (0,p,p,2*p))]
        pads = sum(pad_parts)

        # Unit top-minus-bath difference and unit extraction at each shoe node.
        # Temperature offsets are relative to the top. Top increments vanish.
        loads = sp.eye(n, format="csr")[:, shoe].toarray()
        heat = 100.*laplace + 2500.*base
        rhs = np.column_stack((np.zeros(n), -2500.*(base @ np.ones(n)), -loads))
        # Restrict both conduction and the boundary load in the weak form.
        # Retain shoe reactions in Q2 coordinates for the contact iteration.
        lift, top = _thermal_basis(shape, thermal_orders)
        if lift.shape[1] != n:
            self.settings["thermal_orders"] = list(thermal_orders)
        temp = lift @ _responses(lift.T @ heat @ lift, top, lift.T @ rhs)
        temp[:, 0] = 1.  # uniform top-minus-reference temperature
        self.temperature_basis = temp
        self.temp = temp[shoe]
        self.inflow = (100.*lift.T.tocsr()[top] @ laplace @ temp).sum(axis=0)
        self.outflow = 2500.*np.asarray(base.sum(axis=0)).ravel() @ temp

        # At nu=1/4, lambda=mu=0.4 E. Keep the pads unchanged.
        if not 0 < modulus_GPa < np.inf:
            raise ValueError("positive finite modulus required")
        if modulus_GPa != 70.:
            self.settings["modulus_GPa"] = modulus_GPa
        mu = 4e8*modulus_GPa
        if _frozen is not None:
            # Hold E(T) fixed for one coupled solve. The thermal operator and
            # the pad laws above are independent of E. Q2 x Q2 x Q2 products
            # require degree six in transverse directions.
            slope, delta = _frozen
            if alpha_slope_per_K2:
                raise ValueError("frozen stiffness requires constant expansion")
            quad = [_line(k, h, 4) for k, h in zip((10*p, 2*p, layers), (.020, .008, .004))]
            shapes = [_tensor(*(line[int(i == a)] for a, line in enumerate(quad)))
                      for i in range(4)]
            change = shapes[3] @ delta
            if not -1 < slope < 1 or not np.all(abs(change) <= 1.):
                raise ValueError("check modulus slope and 299 to 301 K integration range")
            weight = sp.diags(reduce(np.kron, (line[2] for line in quad))*(1+slope*change))

            def weighted(i, j):
                return shapes[i].T @ weight @ shapes[j]

            form = weighted
            G = {(i, j): form(i, j) for i, j in product(axes, repeat=2)}
            laplace = sum(G[i, i] for i in axes)
        blocks = [[mu*(G[i, j]+G[j, i]) for j in axes] for i in axes]
        for i in axes:
            blocks[i][i] += mu*laplace
        blocks[2][2] += 1e12*pads
        # A prescribed field drives both stiffness and expansion. The first
        # column is its unit amplitude. Do not report a coupled heat balance.
        self.prescribed = _prescribed
        if _prescribed:
            if _frozen is None:
                raise ValueError("prescribed mode requires frozen stiffness and temperature")
            temp = np.zeros_like(temp)
            temp[:, 0] = delta
        force = 5*mu*2e-5*sp.vstack([form(i, 3) for i in axes]) @ temp
        normal = np.vstack((np.zeros((2*n, len(shoe))), loads))
        fixed = [0, n, n+grid[14*p, 0, 0]]
        stiffness = sp.bmat(blocks, format="csr")
        # One nm of stress-free motion along -z on each bilateral pad.
        datum = -1e3*np.column_stack([part @ np.ones(n) for part in pad_parts])
        rhs = np.vstack((np.zeros((2*n,3)), datum))
        motion = _responses(stiffness, fixed, np.column_stack((force, normal, rhs)))
        if _prescribed:
            self.motion = motion.reshape(3, n, -1)
        motion = motion[2*n:]
        uz, offsets = motion[:, :-3], motion[:, -3:]
        self.offsets = np.vstack((offsets[shoe], (offsets[probes[0]]-offsets[probes[1]])/.008,
            datum.sum(axis=0)-1e12*np.asarray(pads.sum(axis=0)).ravel() @ offsets))
        self.vertical = uz[shoe]
        self.tilt = (uz[probes[0]]-uz[probes[1]])/.008
        self.pad_force = -1e12*np.asarray(pads.sum(axis=0)).ravel() @ uz
        if alpha_slope_per_K2:
            self.settings["alpha_slope_per_K2"] = alpha_slope_per_K2
            # Adjoint virtual work for shoe motion, signed tilt and net pad load.
            tilt = np.zeros(n)
            tilt[probes] = [1/.008, -1/.008]
            pad = -1e12*np.asarray(pads.sum(axis=0)).ravel()
            rows = np.column_stack((loads, tilt, pad))
            adjoint = _responses(stiffness, fixed, np.vstack((np.zeros((2*n, rows.shape[1])), rows)))
            # Q2 temperature squared times a Q2 test derivative has degree <= 6 per axis.
            quad = [_line(k, h, 4) for k, h in zip((10*p, 2*p, layers), (.020, .008, .004))]
            values = _tensor(*(line[0] for line in quad)) @ temp
            weights = reduce(np.kron, (line[2] for line in quad))
            div = sum(_tensor(*(line[int(i == j)] for j, line in enumerate(quad)))
                      @ adjoint[i*n:(i+1)*n] for i in axes)
            self.quadratic = 2.5*mu*alpha_slope_per_K2*np.stack(
                [values.T @ ((weights*d)[:, None]*values) for d in div.T])
        a, _, wx = _line(p, .002, order)
        b, _, wy = _line(2*p, .008, order)
        self.B = _tensor(a, b)
        self.w = np.kron(wx, wy)

    def solve(self, gap_nm=17.23, bath_K=299.02, top_K=300.1, slope=.4, *, start_nm=None, tangent=False,
              curve_order=None, rest_nm=(0.,0.,0.), _temperature=False, _samples=False,
              _motion=None):
        if not (0 <= gap_nm < np.inf and 0 < bath_K < np.inf and 0 < top_K < np.inf
                and 0 <= slope < np.inf):
            raise ValueError("finite gap and slope >= 0 and positive finite temperatures required")
        if start_nm is not None and (type(start_nm) not in (float, int) or not np.isfinite(start_nm)):
            raise ValueError("use finite signed initial displacement in nm")
        rest = np.asarray(rest_nm, float)
        if rest.shape != (3,) or not np.isfinite(rest).all():
            raise ValueError("supply three signed finite pad offsets in nm")
        offset = self.offsets @ rest
        drive = np.array([top_K-300., top_K-bath_K])
        if self.prescribed:
            if tangent or _temperature or _samples or slope:
                raise ValueError("prescribed mechanical replay requires zero feedback and no thermal outputs")
            drive = np.array([1., 0.])
        B, weights = self.B, self.w
        if curve_order is not None:
            if type(curve_order) is not int or curve_order < 4 or tangent:
                raise ValueError("curve integration requires order >= 4 and no tangent")
            from .fixture_curves import rule
        size = B.shape[1]

        def evaluate(z_nm):
            # Positive upward displacement opens the stop. For fixed pressure
            # solve the extra Robin heat load q = M(p)(T0 - Tb + Rq).
            pressure = 1e3*np.maximum(-gap_nm-B @ z_nm, 0.)
            load = B.T @ (weights*pressure)
            M = (B.T @ sp.diags(weights*slope*pressure) @ B).toarray()
            q = np.linalg.solve(np.eye(size)-M @ self.temp[:, 2:],
                                M @ (self.temp[:, :2] @ drive+(300.-bath_K)))
            return np.r_[drive, q, load]

        def correction(v):
            if self.quadratic is None:
                return offset
            theta = v[:-size]
            return offset+(self.quadratic @ theta) @ theta

        def residual(z_nm):
            v = evaluate(z_nm)
            return z_nm-1e9*(self.vertical @ v+correction(v)[:size])

        initial = (1e9*(self.vertical[:, :2] @ drive+offset[:size]) if start_nm is None
                   else np.full(size, start_nm, dtype=float))
        result = root(residual, initial, tol=1e-10)
        error = np.max(np.abs(residual(result.x)))
        if not np.isfinite(error) or error > 1e-7:
            raise ArithmeticError(f"unresolved shoe displacement mismatch {error:g} nm")
        if curve_order is not None:
            # Freeze slices during each inner solve. Check the residual
            # again with a fresh partition before accepting a solution.
            for _ in range(10):
                B, weights = rule(-gap_nm-result.x, self.settings["plane"], curve_order)
                error = np.max(np.abs(residual(result.x)))
                if np.isfinite(error) and error <= 1e-8:
                    break
                result = root(residual, result.x, tol=1e-11)
            else:
                raise ArithmeticError(f"unresolved cut mismatch {error:g} nm")
        v = evaluate(result.x)
        thermal = v[:-size]
        temperature = self.temp @ thermal+300.
        compression = sum(v[-size:])
        total = self.outflow @ thermal+.4*(300.-bath_K)+sum(thermal[2:])
        extra = {}
        if _temperature:
            extra["delta_K"] = self.temperature_basis @ thermal
        if _samples:
            p = self.settings["plane"]
            xy = np.stack(np.meshgrid(np.linspace(.018, .020, 2*p+1),
                                      np.linspace(0., .008, 4*p+1), indexing="ij"), -1)
            pressure = 1e3*np.maximum(-gap_nm-B @ result.x, 0.)
            extra["penetration_nm"] = -gap_nm-result.x
            extra["contact_samples"] = (B @ xy.reshape(-1, 2),
                                        weights*slope*pressure*(B @ temperature-bath_K))
        if rest.any():
            extra.update(rest_nm=rest.tolist())
        if tangent:
            # Columns: each shoe displacement (nm), gap (nm), top (K).
            penetration = -gap_nm-B @ result.x
            derivative = np.column_stack((-B.toarray(), -np.ones(len(self.w)), np.zeros(len(self.w))))
            dp = 1e3*(penetration > 0)[:, None]*derivative
            dload = B.T @ (self.w[:, None]*dp)
            M = (B.T @ sp.diags(self.w*slope*1e3*penetration.clip(min=0)) @ B).toarray()
            ddrive = np.zeros((2, size+2))
            ddrive[:, -1] = 1.
            rhs = M @ self.temp[:, :2] @ ddrive
            rhs += B.T @ ((self.w*slope*(B @ temperature-bath_K))[:, None]*dp)
            dq = np.linalg.solve(np.eye(size)-M @ self.temp[:, 2:], rhs)
            dv = np.vstack((ddrive, dq, dload))
            vertical, tilt = self.vertical, self.tilt
            if self.quadratic is not None:
                derivative = (self.quadratic+self.quadratic.transpose(0, 2, 1)) @ thermal
                vertical, tilt = vertical.copy(), tilt.copy()
                vertical[:, :-size] += derivative[:size]
                tilt[:-size] += derivative[-2]
            motion = 1e9*vertical @ dv
            J = np.eye(size)-motion[:, :size]
            dz = np.linalg.solve(J, motion[:, size:])
            response = dv[:, size:]+dv[:, :size] @ dz
            gap, top = 1e9*tilt @ response
            extra.update(gap_nrad_per_nm=float(gap), top_nrad_per_K=float(top),
                         nearest_switch_nm=float(np.min(abs(penetration))),
                         jacobian_condition=float(np.linalg.cond(J)))
        delta = correction(v)
        if self.prescribed:
            if _motion is not None:
                _motion.update(displacement_m=(self.motion @ np.r_[v, rest]).T)
            return dict(tilt_rad=self.tilt @ v+delta[-2], compression_N=compression,
                        mismatch_nm=error, net_N=self.pad_force @ v+delta[-1]+compression)
        return dict(**self.settings, **extra, gap_nm=gap_nm, bath_K=bath_K, top_K=top_K,
                    slope_W_m2K_Pa=slope, mismatch_nm=error, tilt_rad=self.tilt @ v+delta[-2],
                    compression_N=compression, net_N=self.pad_force @ v+delta[-1]+compression,
                    shoe_W=2500.*(self.w @ (self.B @ temperature-bath_K))+sum(thermal[2:]),
                    total_W=total, balance_W=self.inflow @ thermal-total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--corners", action="store_true")
    args = vars(parser.parse_args())
    corners = args.pop("corners")
    model = Fixture(**args)
    cases = product((17.21, 17.25), (298.98, 299.02)) if corners else [(17.23, 299.02)]
    print(json.dumps([model.solve(g, t) for g, t in cases], allow_nan=False))
