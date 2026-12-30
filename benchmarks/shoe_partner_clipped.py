"""Resolve normal equilibrium on the moving overlap and audit the shear cap."""
import json

from .shoe_strip_partner import compare
from .shoe_strip_partner_heat import compare as warm


if __name__ == "__main__":
    for options in ({}, dict(level=1), dict(diagonal=True, shifts_m=(0., 20e-6, 0.))):
        print(json.dumps(compare(**options, clip_partner=True), allow_nan=False), flush=True)
    print(json.dumps(warm(clip_partner=True), allow_nan=False), flush=True)
