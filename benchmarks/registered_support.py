"""Place pressure and resolve local guide directions on the synthetic coupon."""
import json
from pathlib import Path

from os_physics.gmsh import read, solid_case


def case(order=2):
    root = Path(__file__).parents[1]
    spec = json.loads((root/"studies/coupon_registration.json").read_text())
    mesh = read((root/"examples/coupon.msh").read_text(),"bench",.001,**spec)
    supports = [dict(patch="clamp",normal=axis,frame="coupon")
                for axis in ([1,0,0],[0,1,0],[0,0,1])]
    return solid_case(mesh,{"glass":dict(E_Pa=7e10,nu=.22)},supports,
                      {"loaded face":1e5},"synthetic coupon.msh",order)


if __name__ == "__main__":
    print(json.dumps(case()))
