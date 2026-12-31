"""Stream coherent illumination onto a finite receiver, one row block at a time."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import field_store, project
from .thermal_relay import _digest, _hop, _watts


def write(directory, *, source, drives, target, revision, block_rows=32):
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

    def chunks():
        for first in range(0, ny, block_rows):
            n = min(block_rows, ny-first)
            field = np.zeros((n,nx,4), complex)
            for drive in drives:
                wave = _hop(source, drive["plane"], drive["frame"], target,
                            normal=True, window=([first,0],[n,nx]))
                field += wave*np.exp(1j*drive.get("phase_rad", 0))
            yield "normal_W", first, _watts(field, target)
            field[...,2:] /= 376.730313
            for j, key in enumerate(("Ex","Ey","Hx","Hy")):
                z = field[...,j]
                yield key, first, np.stack((z.real,z.imag), axis=-1)

    info = field_store.write_blocks(directory, specs, chunks(), source=source,
                                    frame="target", revision=revision)
    geometry = dict(target=target, wavelength_nm=wavelength, drives_sha256=_digest(drives))
    with (Path(directory)/"receiver.json").open("x") as stream:
        json.dump(geometry, stream, allow_nan=False)
    return dict(**info, **geometry)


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
