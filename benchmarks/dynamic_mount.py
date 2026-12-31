"""Synthetic base acceleration applied to two independently seated mounts."""
import json
from pathlib import Path
import sys
from os_physics import bench, examples, project, segment_store


def build(root, subdivisions=1):
    root = Path(root)
    root.mkdir()
    designs = {}
    export = examples.load("workflow/hot_readout")["inputs"]["mount"]["pulse_export"]
    export["segments"] = [dict(s,dt_s=s["dt_s"]/subdivisions)
                          for s in export["segments"] for _ in range(subdivisions)]
    for name in ("post","direct"):
        job = bench.example(name=="post")
        pulse = project.run(dict(job["assembly"],pulse_export=export),"import_contact")["pulse"]
        path = root/name
        segment_store.create(path,pulse,source="synthetic",revision="demo",analysis="solid_pulse")
        segment_store.advance(path,revision="demo")
        designs[name] = dict(pulse=str(path))
    spec = dict(draws=[dict(probability=1,designs=designs)],windows_s=[[0,5e-6],[5e-6,15e-6]],
                detector=job["detector"],near=job["near"],far=job["far"],reference_index=0,limit_rad=6e-6)
    (root/"study.json").write_text(json.dumps(spec))
    return spec


if __name__=="__main__":
    build(sys.argv[1])
