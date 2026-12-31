"""Compare both cut faces and retained material on two triangulations."""
from pathlib import Path
from tempfile import TemporaryDirectory

from os_physics import examples, segment_store as store, history_compare as hc


def compare(root):
    for i in range(2):
        j=examples.load("analysis/follower_wear")
        j["coupons"]["pad"]["rail"]["target_removed_m3"]=1e-6
        j.update(retain_uncut=True,directions=dict(shoe="local",left="local"))
        if i:
            for name in ("left","shoe"):
                j["geometry"]["bodies"][name]["mesh"]["placement"]=dict(
                    axes=[[0,1,0],[-1,0,0],[0,0,1]],origin_m=[.01,0,0],local_frame="block")
        store.create(str(Path(root)/f"wear{i}.db"),j,analysis="follower_wear",source="synthetic",revision="demo")
        store.advance(str(Path(root)/f"wear{i}.db"),revision="demo")
    for body,material,depth in [('shoe','pad',.015),('shoe','pad',.01),('left','rail',.01),('left','rail',.005)]:
        probe=dict(site=body,unit="K",field="temperature_K",body=body,wear_material=material,
                   location="nodes",point_m=[.003,.006,depth])
        r=hc.compare(dict(probe,path=str(Path(root)/"wear0.db")),dict(probe,path=str(Path(root)/"wear1.db")))
        print(body,depth,r["compared_s"],r["peak"])
        if r["compared_s"] != (1. if depth==.01 else 2.):
            raise ValueError("check material lifetime")


if __name__ == "__main__":
    with TemporaryDirectory() as root:
        compare(root)
