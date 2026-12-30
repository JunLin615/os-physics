"""Reintegrate a 1 mm sliding strip on the prescribed tilted shoe."""
import json

import numpy as np
from scipy.integrate import quad

from os_physics.contact_front import integrate


def reference():
    # y,z normalized by 10 mm. The trial is 1 MPa times (-(2+z),y)
    # and the cap is 0.1 MPa times (1-10y). Integrate z analytically.
    def component(y, axis):
        if axis == 0:
            projection = np.hypot(2., y)-np.hypot(3., y)
        else:
            projection = y*(np.arcsinh(3./y)-np.arcsinh(2./y)) if y else 0.
        return 10*(1-10*y)*projection

    return [quad(component, 0., .1, args=(i,), epsabs=1e-14)[0] for i in range(2)]


def compare(level):
    yz = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    y, z = yz.T
    row = integrate(.01*yz, [[0, 1, 2], [0, 2, 3]], 5e5*(1-10*y),
                    1.e6*np.column_stack((-(2+z), y)), .2, 1.e12, level)
    ref = reference()
    return dict(level=level, **row, reference_N=ref,
                error_N=float(np.linalg.norm(np.subtract(row["force_N"], ref))))


if __name__ == "__main__":
    for k in range(5):
        print(json.dumps(compare(k), allow_nan=False))
