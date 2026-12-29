"""One synthetic volume, two steady heat receivers and a depth-moment control."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from os_physics import solve

PHOTONICS = "a394e97acf22dfeeba2ad99f03f19027f211c042"
PHYSICS_BASE = "7cb750a386c1fb2f2cf0ebe138829f61b5db1885"
SAVED = Path(__file__).with_name("volume_compare.jsonl")
ORIGIN = [-1.e-8]*3
SIZE = [2.e-8, 2.e-8, 4.e-8]
AREA = SIZE[0]*SIZE[1]
K = 1.
BATH = 300.


def grid(n):
    return dict(frame="bench", origin_m=ORIGIN, shape=[1, 1, n],
                spacing_m=[*SIZE[:2], SIZE[2]/n])


def generate(path):
    def git(*args):
        return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()

    if git("rev-parse", "HEAD") != PHOTONICS or git("status", "--porcelain"):
        raise ValueError(f"use a clean Photonics checkout at {PHOTONICS}")

    def run(request):
        return json.loads(subprocess.check_output(["node", str(path/"os_photonics/cli.cjs")],
                                                 input=json.dumps(request), text=True))

    example = run(dict(task="examples"))["volumegrid"]
    source = dict(example["optical"], task="voxelheat")
    return run([source] + [dict(example, grid=grid(n), weights=True) for n in (1, 2, 3, 4)])


def thermal_case(calculation, n):
    mesh = solve(dict(kind="mesh", frame="bench", origin_m=ORIGIN, size_m=SIZE, shape=[1, 1, n]))
    bottom = mesh["node_sets"]["z-"]
    cells = mesh["tetrahedra"]
    solid = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=cells,
                 materials=[dict(E_Pa=70.e9, nu=.25)], material_ids=[0]*len(cells),
                 fixed=[3*i+j for i in bottom for j in range(3)])
    case = dict(kind="assembly", structure=solid, absorption=dict(calculation=calculation),
                triangles=[], conductivity_W_mK=[K], fixed_K={str(i): BATH for i in bottom},
                reference_K=BATH, observe=mesh["node_sets"]["z+"])
    return case, mesh["faces"]["z+"]


def compare(calculation, cartesian):
    source = calculation["result"]["volume"]
    request, mapped = cartesian["input"], cartesian["result"]
    n = request["grid"]["shape"][2]
    if (request["grid"] != grid(n) or mapped["status"] != "mapped" or mapped["uncovered"]
            or any(mapped["grid"][key] != value for key, value in grid(n).items())):
        raise ValueError("require identical fully covered bench domains")
    if (dict(request["optical"], task="voxelheat") != calculation["input"]
            or mapped["source_power_W"] != source["power_W"]
            or mapped["centroid_m"] != source["centroid_m"]):
        raise ValueError("different optical source or per-cell powers")
    watts = np.array(source["power_W"])
    total = float(watts.sum())
    depth = np.asarray(source["points_m"])[:, 2]-ORIGIN[2]
    moment = float(watts @ depth)
    exact = moment/(K*AREA)
    receiver = mapped["grid"]
    bins = np.array(receiver["generation_W_m3"])*np.prod(receiver["spacing_m"])
    weights = np.zeros((len(watts), n))
    for i, row in enumerate(mapped["transfer"]):
        for index, fraction in row:
            weights[i, index] += fraction
    if (not np.allclose(weights.sum(axis=1), 1, rtol=1e-10, atol=0)
            or not np.allclose(watts @ weights, bins, rtol=1e-10, atol=0)):
        raise ValueError("check Cartesian transfer weights and cell powers")
    centers = (np.arange(n)+.5)*receiver["spacing_m"][2]
    network = solve(dict(kind="thermal", grid=dict(receiver, k_W_mK=K,
                                                   faces={"z-": {"temperature_K": BATH}})))
    problem, faces = thermal_case(calculation, n)
    assembly = solve(problem)
    nodes = np.array(problem["structure"]["nodes_m"])
    edges = nodes[faces][:, 1:] - nodes[faces][:, :1]
    areas = .5*np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
    top = np.array(assembly["temperature_K"])[faces]
    mean = np.average(top.mean(axis=1), weights=areas)
    projection = assembly["projection"]
    loads = np.array(projection["nodal_power_W"])

    def metrics(power, z, sink, temperature, coverage):
        received = float(power.sum())
        first = float(power @ z)
        error = float(temperature-BATH-exact)
        residual = float(temperature-BATH-first/(K*AREA))
        if (max(abs(received-total), abs(sink-total)) > total*1e-9 or abs(residual) > 1e-9
                or not np.allclose(coverage, 1, rtol=1e-9, atol=0)):
            raise ValueError("check coverage, watt balance and discrete depth identity")
        return dict(coverage=list(map(float, coverage)), power_W=received, sink_W=float(sink),
                    moment_W_m=first, top_mean_K=float(temperature), bias_K=error,
                    discrete_residual_K=residual)

    cart = metrics(bins, centers, sum(network["environment_W"]), network["temperature_K"][-1],
                   weights.sum(axis=1))
    tet = metrics(loads, nodes[:, 2]-ORIGIN[2], sum(assembly["sink_W"]), mean,
                  projection["coverage"])
    tet["max_top_error_K"] = float(abs(top-BATH-exact).max())
    return dict(photonics=PHOTONICS, physics_baseline=PHYSICS_BASE, depth_cells=n,
                power_W=total, moment_W_m=moment, reference_top_K=BATH+exact,
                cartesian=cart, tetrahedral=tet, cart_minus_tet_K=cart["top_mean_K"]-tet["top_mean_K"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photonics", type=Path)
    parser.add_argument("--packets", action="store_true")
    args = parser.parse_args()
    data = generate(args.photonics) if args.photonics else list(map(json.loads, SAVED.read_text().splitlines()))
    for row in data if args.packets else (compare(data[0], item) for item in data[1:]):
        print(json.dumps(row, allow_nan=False, separators=(",", ":")))
