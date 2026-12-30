"""Independent pixel offsets and a shared zero on an analytic axial trace."""
from fractions import Fraction as Q
import json

from os_physics.guide_face import face, probe_range


def check():
    width, stiffness = Q(1,128), 2**42
    extension = Q(1,2**29)
    radius = Q(1,2**82)
    results = {}
    for name, shift in (("tangent",0),("tilt",4*radius)):
        means = face(width,stiffness,16,[[extension]*2]*2,nx=1,ny=0,
                     free_m=-extension,axial_shift_m=[shift,0])[0]
        results[name] = {key:probe_range(width,stiffness,means,radius,shared=common)
                         for key,common in (("independent",False),("shared",True))}
    return results


if __name__ == "__main__":
    print(json.dumps(check(),default=float,allow_nan=False))
