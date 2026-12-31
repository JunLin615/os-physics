"""Synthetic base acceleration applied to two independently seated mounts."""
import argparse
import json
from pathlib import Path
from os_physics import bench, examples, project, segment_store, gmsh


def build(root, subdivisions=1, refinements=0):
    root = Path(root)
    root.mkdir()
    designs = {}
    export = examples.load("workflow/hot_readout")["inputs"]["mount"]["pulse_export"]
    export["segments"] = [dict(s,dt_s=s["dt_s"]/subdivisions)
                          for s in export["segments"] for _ in range(subdivisions)]
    for name in ("post","direct"):
        job = bench.example(name=="post")
        for body in job["assembly"]["bodies"].values():
            for _ in range(refinements):
                mesh = body["mesh"]
                mesh["text"] = gmsh.refine(frame=job["assembly"]["frame"],**mesh)["text"]
        pulse = project.run(dict(job["assembly"],pulse_export=export),"import_contact")["pulse"]
        path = root/name
        segment_store.create(path,pulse,source="synthetic",revision="demo",analysis="solid_pulse")
        segment_store.advance(path,revision="demo")
        designs[name] = dict(pulse=str(path))
    spec = dict(draws=[dict(probability=1,designs=designs)],windows_s=[[0,5e-6],[5e-6,15e-6]],
                detector=job["detector"],near=job["near"],far=job["far"],reference_index=0,limit_rad=6e-6)
    (root/"study.json").write_text(json.dumps(spec))
    return spec


def study(root, *, crossed=False):
    root = Path(root)
    root.mkdir()
    spec = build(root/"coarse")
    spec["levels"] = dict(coarse=spec.pop("draws"),
                          mesh=build(root/"mesh",refinements=1)["draws"],
                          time=build(root/"time",subdivisions=2,refinements=1)["draws"])
    if crossed:
        spec["levels"]["clock"] = build(root/"clock",subdivisions=2)["draws"]
    (root/"study.json").write_text(json.dumps(spec))
    return spec


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root")
    parser.add_argument("--levels",action="store_true")
    parser.add_argument("--crossed",action="store_true")
    args = parser.parse_args()
    if args.crossed:
        study(args.root,crossed=True)
    else:
        (study if args.levels else build)(args.root)
