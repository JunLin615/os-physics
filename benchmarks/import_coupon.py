"""Resolve support and pressure from named MSH regions."""
import json
from pathlib import Path
from os_physics.gmsh import read


def case():
    path = Path(__file__).parents[1]/"examples/coupon.msh"
    mesh = read(path.read_text(encoding="utf8"), frame="bench", length_m=.001)
    library = {"glass": dict(E_Pa=7e10, nu=.22)}
    return dict(kind="solid", frame=mesh["frame"], nodes_m=mesh["nodes_m"],
                tetrahedra=mesh["tetrahedra"], materials=list(library.values()),
                material_ids=[list(library).index(name) for name in mesh["cell_regions"]],
                fixed=[3*i+j for i in mesh["node_sets"]["clamp"] for j in range(3)],
                tractions=[[face, dict(pressure_Pa=1e5)] for face in mesh["faces"]["loaded face"]],
                metadata=dict(source="synthetic coupon.msh", node_tags=mesh["node_tags"],
                              cell_tags=mesh["cell_tags"], length_m=mesh["length_m"]))


if __name__ == "__main__":
    print(json.dumps(case()))
