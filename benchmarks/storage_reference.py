"""Independent 1D finite-volume check for the warm nonlinear coupon."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags


def reference(n):
    """Cell-centre temperatures, SI. Positive flux points toward x=0."""
    dx = .01/n
    x = (np.arange(2*n)+.5)*dx
    pattern = diags([1., 1., 1.], [-1, 0, 1], shape=(2*n, 2*n))

    def surface(t, power):
        # Kirchhoff integral across the final half-cell equals net input.
        wall = t
        for _ in range(8):
            flux = power*1e4-50*(wall-301)-.8*5.670374419e-8*(wall**4-295**4)
            mismatch = (wall-t)*(5-.01*(wall+t-600))*2/dx-flux
            derivative = (5-.02*(wall-300))*2/dx+50+3.2*5.670374419e-8*wall**3
            if abs(mismatch) < 1e-7:
                return wall, flux
            wall -= mismatch/derivative
        raise RuntimeError("wall heat flux unresolved")

    def advance(initial, power):
        def rhs(time, t):
            k = np.r_[10+.1*(t[:n]-300), 5-.02*(t[n:]-300)]
            cv = np.r_[1e6+1e4*(t[:n]-300), 2e6-2e4*(t[n:]-310)]
            flux = 2*np.diff(t)/(dx*(1/k[:-1]+1/k[1:]))
            left = 2*(t[0]-300)*(10+.05*(t[0]-300))/dx
            right = surface(t[-1], power)[1]
            return np.diff(np.r_[left, flux, right])/(dx*cv)

        r = solve_ivp(rhs, (0, 10), initial, method="BDF", rtol=2e-11, atol=1e-10,
                      jac_sparsity=pattern)
        if not r.success:
            raise RuntimeError(r.message)
        return r.y[:, -1], surface(r.y[-1, -1], power)[0]

    hot, switch = advance(300+200*x, 1.)
    return np.array([switch, advance(hot, 0.)[1]])


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from benchmarks.enthalpy import combined
    from os_physics import solve

    for cells in (40, 80, 160):
        control = reference(cells)
        print(json.dumps(dict(cells_per_part=cells, temperatures_K=control.tolist())))
    for n, width, steps in [(2, 2, 4), (2, 2, 16), (4, 2, 4), (4, 2, 16),
                            (4, 2, 64), (4, 4, 64)]:
        model = combined()
        for part in model["parts"].values():
            part["shape"] = [n, width, width]
        model["thermal"].update(times_s=np.linspace(0, 20, 2*steps+1).tolist(),
                                power_scale=[1]*steps+[0]*steps, pose_indices=[])
        r = solve(model)["fields"]
        t = np.asarray(r["thermometers"]["offset"]["history_K"])
        print(json.dumps(dict(n=n, width=width, steps=steps, error_K=(t[[steps, -1]]-control).tolist())))
