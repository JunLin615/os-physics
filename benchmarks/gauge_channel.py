"""Emit a single synthetic displacement channel with strain compensation."""
import json

from .solid_gauge import case


def request():
    return dict(case(), pose=True, frequencies_Hz=[.5, 1.],
                clock_pairs_s=[[0,0],[.5,.75],[1,1]],
                channel=dict(axis=[0,1,0], arm_m=[0,0,0], strain_gain_m=-.005))


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))
