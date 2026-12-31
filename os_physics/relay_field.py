"""Stream coherent illumination onto a finite receiver, one row block at a time."""
import argparse
import hashlib
import tempfile
import json
from pathlib import Path

import numpy as np

from . import field_store, project
from .thermal_relay import _digest, _hop, _watts


def write(directory, *, source, drives, target, revision, block_rows=32, reverse=False):
    """Store Ex,Ey,Hx,Hy as real/imaginary pairs. Signed power is normal to target."""
    if not drives or type(block_rows) is not int or block_rows < 1:
        raise ValueError("require drives and positive integer block_rows")
    ny, nx = target["shape"]
    wavelength = drives[0]["plane"]["wavelength_nm"]
    for drive in drives:
        plane = drive["plane"]
        if (plane["wavelength_nm"] != wavelength or plane.get("n",1) != 1
                or not np.isfinite(drive.get("phase_rad", 0))):
            raise ValueError("match coherent vacuum sources")
    specs = {k:dict(dtype="float64", path=k, shape=[ny,nx,2], unit=unit)
             for k, unit in zip(("Ex","Ey","Hx","Hy"), ("V/m","V/m","A/m","A/m"))}
    specs["normal_W"] = dict(dtype="float64", path="normal_W", shape=[ny,nx], unit="W")

    branch = np.zeros(len(drives))

    def chunks():
        for first in range(0, ny, block_rows):
            n = min(block_rows, ny-first)
            field = np.zeros((n,nx,4), complex)
            for i, drive in enumerate(drives):
                wave = _hop(source, drive["plane"], drive["frame"], target,
                            normal=True, **({"reverse":True} if reverse else {}), window=([first,0],[n,nx]))
                wave = wave*np.exp(1j*drive.get("phase_rad", 0))
                branch[i] += _watts(wave,target).sum()
                field += wave
            yield "normal_W", first, _watts(field, target)
            field[...,2:] /= -376.730313 if reverse else 376.730313
            for j, key in enumerate(("Ex","Ey","Hx","Hy")):
                z = field[...,j]
                yield key, first, np.stack((z.real,z.imag), axis=-1)

    info = field_store.write_blocks(directory, specs, chunks(), source=source,
                                    frame="target", revision=revision)
    geometry = dict(target=target, wavelength_nm=wavelength, drives_sha256=_digest(drives),
                    reverse=reverse, relay_format="os-physics/relay-2", branch_W=branch.tolist())
    geometry["digest"] = _integrity(directory, geometry)
    with (Path(directory)/"receiver.json").open("x") as stream:
        json.dump(geometry, stream, allow_nan=False)
    return dict(**info, **geometry)


def _integrity(directory, geometry):
    checksum = hashlib.sha256(_digest([geometry,field_store.catalog(directory)]).encode())
    for name in ("Ex","Ey","Hx","Hy","normal_W"):
        data = field_store.array(directory,name)
        checksum.update(memoryview(data).cast("B"))
    return checksum.hexdigest()


def read(directory, *, source, drives, target, revision, reverse=False, block_rows=32):
    """Verify the whole trusted store before importing receiver rows."""
    info = field_store.catalog(directory)
    meta = project.loads((Path(directory)/"receiver.json").read_text())
    digest = meta.pop("digest", None)
    if (info["source"] != source or info["revision"] != revision or
            meta.get("relay_format") != "os-physics/relay-2" or meta["reverse"] != reverse or
            _digest(meta["target"]) != _digest(target) or meta["drives_sha256"] != _digest(drives)
            or digest != _integrity(directory, meta)):
        raise ValueError("relay field geometry, source, revision, direction or data changed")
    if type(block_rows) is not int or block_rows < 1:
        raise ValueError("give positive block_rows")
    field = np.empty((*target["shape"],4),complex)
    for j,name in enumerate(("Ex","Ey","Hx","Hy")):
        data = field_store.array(directory,name)
        for start in range(0,len(field),block_rows):
            sl = slice(start,start+block_rows)
            field[sl,:,j] = data[sl,:,0]+1j*data[sl,:,1]
    field[...,2:] *= -376.730313 if reverse else 376.730313
    return field, meta["branch_W"]


def cached(root, *, source, drives, target, revision, reverse=False, block_rows=32):
    """Use a separate immutable receiver per optical path and input revision."""
    key = _digest(["relay-2", source, drives, target, revision, reverse])
    dest = Path(root)/key
    options = dict(source=source, drives=drives, target=target, revision=revision,
                   reverse=reverse, block_rows=block_rows)
    if not dest.exists():
        Path(root).mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            path = Path(tmp)/"field"
            write(path, **options)
            path.rename(dest)
    return read(dest, **options)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("directory")
    parser.add_argument("--revision", required=True)
    parser.add_argument("--block-rows", type=int, default=32)
    args = parser.parse_args()
    case = project.loads(args.job.read_text())
    print(json.dumps(write(args.directory, source=case["source"], drives=case["drives"],
                           target=case["sheets"][0]["grid"], revision=args.revision,
                           block_rows=args.block_rows), allow_nan=False))
