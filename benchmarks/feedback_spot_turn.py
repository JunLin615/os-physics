"""Follow a clipped laboratory square while searching for a thermal turn."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from os_physics import solid
from os_physics.feedback import iterate
from .feedback_roots import problem
from .feedback_spot import footprint, curved_edge, L
from .feedback_walk import nodes

K = np.array([[3., -1., -1.], [-1., 1., 0.], [-1., 0., 1.]])/60
C = (np.eye(3)+np.ones((3, 3)))/120000


def kernel():
    case, _, _ = problem()
    structure = dict(case["structure"], midpoint_axes=[])
    return np.stack([nodes(solid.solve(**structure, delta_K=d.tolist())) for d in np.eye(4)[:3]])


def deposit(t, n, basis, *, curved=False):
    """Return nodal absorbed watts for 1 W before clipping, s polarization."""
    u = np.einsum("i,ijk->jk", t-300, basis)
    if curved:
        from .feedback_curved import bundle
        rays, record = bundle(n, u, 0., None)
        report = dict(intercepted_W=record["intercepted_W"], missed_W=record["missed_W"],
                      rays=len(rays), max_projection_defect_m=record["max_error_m"])
    else:
        report, rays = footprint(n, u, 0.)
    if not rays:
        raise ValueError("beam missed")
    xy = np.array([r["point_m"][:2] for r in rays])/L
    b = np.column_stack((1-xy.sum(axis=1), xy))
    temperature = b @ t
    if min(temperature) < 300 or max(temperature) > 360:
        raise ValueError("ray outside temperature law")
    angle = np.radians([r["angle_deg"] for r in rays])
    a = np.cos(angle)
    film = 3.5+.005*(temperature-300)+.002j
    m = np.sqrt(film**2-np.sin(angle)**2)
    e = np.sqrt(1.5**2-np.sin(angle)**2)
    r, s = (a-m)/(a+m), (m-e)/(m+e)
    z = np.exp(2j*np.pi*m*5000/532)
    den = 1+r*s*z*z
    heat = 1-abs((r+s*z*z)/den)**2-e/a*abs((1+r)*(1+s)*z/den)**2
    return (heat*np.array([v["power_W"] for v in rays])) @ b, report, rays, temperature


def jacobian(t, watts, n, basis, h, *, curved=False):
    def q(v):
        return deposit(v, n, basis, curved=curved)[0]
    return watts*np.column_stack([(q(t+d)-q(t-d))/(2*h) for d in h*np.eye(3)])-K


def turn(n, seed, h=.0001, *, moving=True, optical=None, curved=False):
    basis = kernel()
    if not moving:
        basis *= 0.
    if not 0 < h < 1:
        raise ValueError("check derivative step")

    def residual(v):
        t, watts = v[:3], v[3]
        J = jacobian(t, watts, n, basis, h, curved=curved)
        return np.r_[60*(watts*deposit(t, n, basis, curved=curved)[0]-K @ (t-300)), np.linalg.det(60*J)]

    fit = root(residual, seed, tol=1e-10)
    attempts = []

    def record(eps):
        attempts.append(dict(eps=eps, success=bool(fit.success), message=str(fit.message),
                             candidate=fit.x.tolist(), scaled_residual=fit.fun.tolist()))

    record(None)
    # The outer Jacobian differences a determinant already formed from
    # differenced optical loads. Retry a stalled near-root with a wider
    # outer stencil. Keep the physical derivative h and acceptance fixed.
    if (not fit.success and fit.status in (4, 5) and fit.x[3] > 0
            and np.max(abs(fit.fun)) <= 1e-6):
        fit = root(residual, seed, tol=1e-10, options={"eps": 1e-10})
        record(1e-10)
    t, watts = fit.x[:3], float(fit.x[3])
    if not (fit.success and np.isfinite(fit.x).all() and np.max(abs(fit.fun)) <= 1e-6 and watts > 0):
        raise RuntimeError(f"unresolved candidate: {fit.message}, attempts={attempts}")
    load, report, rays, temperatures = deposit(t, n, basis, curved=curved)
    report["intercepted_W"] *= watts
    report["missed_W"] *= watts
    report.update(solver_attempts=attempts, n=n, curved=curved, moving=moving, h_K=h, candidate_K=t.tolist(), incident_W=watts,
                  curved_fraction=curved_edge(np.einsum("i,ijk->jk", t-300, basis), 0.),
                  residual_W=(watts*load-K @ (t-300)).tolist())
    J = jacobian(t, watts, n, basis, h, curved=curved)
    rates = np.linalg.eigvals(np.linalg.solve(C, J))
    # At a simple turn the power derivative and second temperature
    # derivative both have a component along the left null direction.
    U, singular, V = np.linalg.svd(J)
    direction = V[-1]
    normal = U[:, -1]
    report["singular_W_K"] = singular.tolist()
    report["power_projection"] = float(normal @ load)
    report["curvature_W_K2"] = []
    for dx in (.01, .005):
        sides = [deposit(t+s*dx*direction, n, basis, curved=curved)[0] for s in (-1, 1)]
        report["curvature_W_K2"].append(float(watts*normal @ (sum(sides)-2*load)/dx**2))
    report["growth_per_s"] = [[float(v.real), float(v.imag)] for v in rates]
    if optical is not None:
        case, beam, law = problem()
        case["structure"]["midpoint_axes"] = []
        beam["rays"] = [dict(r, power_W=r["power_W"]*watts) for r in rays]
        result = iterate(case, beam, optical, initial_temperature_K=temperatures,
                         tolerance_K=1e-7, max_iterations=1, **law)
        report["live_delta_K"] = (np.array(result["assembly"]["temperature_K"][:3])-t).tolist()
    return report


def compare_facets(row, counts):
    """Freeze the curved candidate and compare geometry and thermal loads."""
    if not row["curved"]:
        raise ValueError("need a curved reference state")
    basis = kernel()
    if not row["moving"]:
        basis *= 0.
    t = np.array(row["candidate_K"])
    watts = row["incident_W"]
    reference = deposit(t, row["n"], basis, curved=True)[0]
    for n in counts:
        try:
            load, report, _, _ = deposit(t, n, basis)
            yield dict(n=n, intercepted_delta_W=watts*(report["intercepted_W"]-row["curved_fraction"]),
                       absorbed_delta_W=(watts*(load-reference)).tolist(),
                       max_projection_defect_m=report["max_projection_defect_m"])
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            yield dict(n=n, unresolved=str(exc))


def perturb(row, seconds=.001, increment=.001):
    """Resolve the spot and quasistatic elasticity at each thermal stage."""
    from scipy.integrate import solve_ivp
    basis = kernel()
    if not row["moving"]:
        basis *= 0.
    if not 0 < seconds < np.inf or not 0 < increment < np.inf:
        raise ValueError("use positive duration and increment")
    t = np.array(row["candidate_K"])
    def rhs(_, state):
        q = row["incident_W"]*deposit(state[:3], row["n"], basis, curved=row.get("curved", False))[0]
        flux = q-K @ (state[:3]-300)
        return np.r_[np.linalg.solve(C, flux), flux.sum()]
    for sign in (-1, 1):
        initial = t+sign*increment
        sol = solve_ivp(rhs, (0., seconds), np.r_[initial, 0.], method="DOP853",
                        rtol=1e-11, atol=1e-14, max_step=seconds/8)
        if not sol.success:
            raise RuntimeError(sol.message)
        final = sol.y[:3, -1]
        yield dict(initial_offset_K=sign*increment, duration_s=seconds,
                   final_offset_K=(final-t).tolist(),
                   free_row_residual_J=float(sol.y[-1, -1]-sum(C @ (final-initial))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", nargs="+", type=int, default=[1, 2, 4])
    parser.add_argument("--curved", action="store_true", help="n is the Gauss order (>=2)")
    parser.add_argument("--facets", nargs="+", type=int)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--perturb", action="store_true")
    parser.add_argument("--h", type=float, default=.0001)
    args = parser.parse_args()
    if args.facets and not args.curved:
        parser.error("--facets needs --curved")
    optical = None
    if args.live:
        from os_photonics import solve as optical
    for n in args.n:
        for moving in (False, True):
            for seed in ([306., 309., 309., 1.6], [308.6, 312.65, 312.65, 1.2]):
                row = dict(seed=seed, curved=args.curved, n=n, moving=moving)
                try:
                    row.update(turn(n, seed, args.h, moving=moving, optical=optical, curved=args.curved))
                    if args.facets:
                        row["facets"] = list(compare_facets(row, args.facets))
                    if args.perturb:
                        row["paths"] = list(perturb(row))
                except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
                    row["unresolved"] = str(exc)
                print(json.dumps(row, allow_nan=False), flush=True)
