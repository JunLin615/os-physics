"""Write a synthetic paired mounting study to a fresh local directory."""
import json
from pathlib import Path
import sys
from os_physics import bench, field_store


def build(root):
    root = Path(root)
    root.mkdir()
    def channel(key,unit,times,offset):
        path = root/(key+".jsonl")
        header = dict(frame="mount",source="synthetic",revision="demo",
                      fields={key:dict(site="foot",unit=unit)})
        with path.open("x") as out:
            print(json.dumps(header),file=out)
            for t,v in times:
                print(json.dumps(dict(time_s=t-offset,**{key:v})),file=out)
        return dict(path=str(path),field=key,unit=unit,site="foot",offset_s=offset)

    base = dict(translation=channel("shift","m",[(0,[0,0,0]),(45,[0,5e-6,0]),(601,[0,0,0])],3),
                rotation=channel("spin","rad",[(0,[0,0,0]),(90,[0,0,5e-6]),(601,[0,0,0])],-7))
    draws = []
    for p,h in ((.25,250),(.75,2000)):
        designs = {}
        for name in ("post","direct"):
            job = bench.example(name=="post",h)
            path = root/f"{name}-{h}"
            field_store.stream(path,job["assembly"],analysis="import_contact",
                               source="synthetic",revision="demo")
            designs[name] = dict(path=str(path))
        draws.append(dict(probability=p,base=base,designs=designs))
    spec = dict(draws=draws,windows_s=[[1,21],[41,121],[501,601]],detector=job["detector"],
                near=job["near"],far=job["far"],reference_index=0,limit_rad=6e-6)
    (root/"study.json").write_text(json.dumps(spec))
    return spec


if __name__ == "__main__":
    build(sys.argv[1])
