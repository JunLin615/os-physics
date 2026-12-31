"""Linux peak process RSS of one synthetic vacuum hop. Run each mode separately."""
import resource
import sys
from tempfile import TemporaryDirectory

import numpy as np

from os_physics import relay_blocks, thermal_relay


def frame(z):
    return dict(origin_nm=[0,0,z],u=[1,0,0],v=[0,1,0])


def run(rows):
    plane = dict(dx_nm=250,dy_nm=250,wavelength_nm=500,field_unit_v_m=1e6)
    target = dict(frame=frame(500000),shape=[2,2],dx_nm=500,dy_nm=500,subcells=3)
    block = np.ones((1,128,2),complex)
    block[...,1] = 1j
    with TemporaryDirectory() as root:
        if rows:
            key = relay_blocks.store(root,[128,128],(block for _ in range(128)))
            drive = dict(plane=dict(plane,rows_key=key),frame=frame(0))
            field,_ = relay_blocks.propagate(root,source="synthetic",target=target,
                drives=[drive],source_rows=rows,block_rows=2,revision="bench",
                kernel_id=relay_blocks.kernel())
        else:
            plane.update(ex=[[[1,0]]*128]*128,ey=[[[0,1]]*128]*128)
            field = thermal_relay._hop("synthetic",plane,frame(0),target,normal=True)
        return dict(W=float(thermal_relay._watts(field,target).sum()),
                    peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    print(run(int(sys.argv[1])))
