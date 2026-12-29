"""Hold the tabulated curve fixed while varying the stress-free mounting temperature."""
import argparse
import json

from os_physics import solve

if __package__:
    from .aluminum_motion import case as bar, properties, table
else:
    from aluminum_motion import case as bar, properties, table


def case(mount=93., temperature=117.):
    structure = bar()
    del structure["kind"], structure["delta_K"]
    end = structure.pop("metadata")["end"]
    structure["materials"] = [solve(table())["mechanics"]["assembly_material"]]
    return dict(kind="assembly", structure=structure, reference_K=mount, observe=end,
                conductivity_W_mK=[1.], fixed_K={str(i):temperature for i in range(len(structure["nodes_m"]))},
                absorption=None, triangles=[], metadata=table())


def compare(mount, temperature):
    model = case(mount, temperature)
    result = solve(model)["structure"]
    actual = sum(result["reaction_N"][i][0] for i in model["observe"])
    modulus, length = properties(temperature)
    direct = -1e-4*modulus*(length/properties(mount)[1]-1)
    return dict(mount_K=mount, final_K=temperature, direct_N=direct, fitted_N=actual, error_N=actual-direct)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float, nargs=2, metavar=("MOUNT_K", "FINAL_K"))
    values = parser.parse_args().emit
    if values:
        print(json.dumps(case(*values)))
    else:
        for t0, t in [(93.,117.),(107.,83.),(93.,93.)]:
            print(compare(t0, t))
