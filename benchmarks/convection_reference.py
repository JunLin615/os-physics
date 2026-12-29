"""Rebuild a public NAFEMS convection problem as a thin 3D solid."""
import argparse
import json
from math import cos, exp, fsum, pi, sin
import numpy as np
from scipy.optimize import brentq
from os_physics import solve


SOURCE = ("https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_convection_2d/"
          "heat_convection_2d.html")


def series(terms):
    """Separate Laplace's equation with Robin conditions at x=L and y=H."""
    width, height, ratio = .6, 1., 750/52
    x, y = .6, .2

    def contribution(n):
        # Dimensionless root in the positive tangent half-period.
        root = brentq(lambda z: z*sin(z)-ratio*width*cos(z), n*pi, (n+.5)*pi)
        w = root/width
        coefficient = 100*sin(root)/(root/2+sin(2*root)/4)
        reflection = (w-ratio)/(w+ratio)
        response = (exp(-w*y)+reflection*exp(-w*(2*height-y)))/(1+reflection*exp(-2*w*height))
        return coefficient*cos(w*x)*response

    return fsum(contribution(i) for i in range(terms))


def case(n):
    if n < 1:
        raise ValueError("use a positive grid multiplier")
    mesh = solve(dict(kind="mesh", frame="slab", shape=[3*n,5*n,1], size_m=[.6,1.,.025]))
    sets = mesh["node_sets"]
    structure = {k: mesh[k] for k in ("frame", "nodes_m", "tetrahedra")}
    structure.update(materials=[dict(E_Pa=1e9, nu=.25)], material_ids=[0]*len(mesh["tetrahedra"]),
                     fixed=[3*i+j for i in sets["y-"] for j in range(3)])
    probe = [i for i in sets["x+"] if abs(mesh["nodes_m"][i][1]-.2) < 1e-12]
    return dict(kind="assembly", structure=structure, conductivity_W_mK=[52],
                fixed_K={str(i):373.15 for i in sets["y-"]}, reference_K=273.15,
                triangles=[], absorption=None, observe=sets["x+"],
                thermal_baths=[dict(faces=mesh["faces"][key], h_W_m2K=750., bath_K=273.15)
                               for key in ("x+", "y+")],
                metadata=dict(source=SOURCE, probe=probe, published_C=18.25))


def report(n):
    fields = solve(case(n))
    readings = np.array(fields["temperature_K"])[fields["metadata"]["probe"]]-273.15
    return dict(n=n, mean_C=float(readings.mean()), spread_K=float(np.ptp(readings)),
                balance_W=fields["balance_W"], minus_series_K=float(readings.mean()-series(40)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=int)
    n = parser.parse_args().emit
    if n is not None:
        print(json.dumps(case(n)))
    else:
        print(dict(published_C=18.25, series20_C=series(20), series40_C=series(40)))
        for n in (1, 2, 4, 8):
            print(report(n))
