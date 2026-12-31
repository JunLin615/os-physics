"""Export a synthetic archive-backed likelihood update across three registered levels."""
import json
from pathlib import Path
import sys


def build(study):
    study = dict(study,trajectory="bounds")
    path = dict(name="held",experiment="mount",design="post",factors_rad={},dwell_s=5e-6,
                continuous=dict(archive_factors_rad={"nominal":{}}))
    return dict(source="synthetic fixed beam",experiments=dict(mount=dict(study=study)),
                scenarios=[dict(id="nominal",probability=1,choices=dict(mount=["coarse",0]))],
                observations=[dict(experiment="mount",design="direct",window=1,delta_rad=[-1.1e-8,0])],
                targets=[dict(experiment="mount",design="post",window=1)],
                paths=dict(count=2,seed=0,series=[path]),
                noise_rad2=[[9e-18,1e-18],[1e-18,9e-18]],
                replay={k:dict(levels=dict(mount=k)) for k in ("mesh","time")})


if __name__=="__main__":
    print(json.dumps(build(json.loads(Path(sys.argv[1]).read_text())),allow_nan=False))
