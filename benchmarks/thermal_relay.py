"""Independent finite sources and two heated sheets in an unfolded optical frame."""
import json
from pupil_train import example


def job():
    j = example(4)
    def frame(z, x=-500, tilt=0.):
        return dict(origin_nm=[x,-500,z],u=[(1-tilt**2)**.5,0,tilt],v=[0,1,0])
    def sheet(station,z):
        return dict(grid=dict(frame=frame(z),shape=[2,2],dx_nm=1000,dy_nm=1000,subcells=4),
                    reflectance=.36,station=dict(station,finite=True,coherent_cells=True))
    second = dict(j["plane"],ex=[[[.6,0],[.1,0]]],ey=[[[0,.3],[.4,0]]],dx_nm=800)
    return dict(packet=j["packet"],source="synthetic optical relay",
        drives=[dict(frame=frame(0),plane=j["plane"]),
                dict(frame=frame(-2000,-350,.03),plane=second,phase_rad=.5)],
        sheets=[sheet(j["first"],20000),sheet(j["following"][0]["station"],40000)],
        iterations=18,tolerance_V_m=.01,tolerance_W=1e-11)


if __name__=="__main__":
    print(json.dumps(job()))
