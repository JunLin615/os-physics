"""Content-addressed optical planes for a trusted, single-writer relay directory."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import project
from .thermal_relay import _digest, _hop, _pairs, _watts


def _hash(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(262144), b""):
            h.update(block)
    return h.hexdigest()


def kernel():
    from os_photonics import aperture_path, finite_aperture
    from . import thermal_relay, relay_receiver, relay_bulk, pupil_heat
    return _digest([_hash(Path(path)) for path in (
        __file__, thermal_relay.__file__, relay_bulk.__file__, relay_receiver.__file__, pupil_heat.__file__, aperture_path.__file__, finite_aperture.__file__)])


def _dtype(components):
    if components in (1,5):
        return np.float64
    if components in (2,4):
        return np.complex128
    raise ValueError("use 1 or 5 real channels or 2 or 4 complex channels")


def load(root, key, components=2):
    """Open verified [row,column,component] data, read only."""
    if not isinstance(key, str) or len(key) != 64 or set(key)-set("0123456789abcdef"):
        raise ValueError("invalid relay plane digest")
    path = Path(root)/(key+".npy")
    if path.is_symlink() or _hash(path) != key:
        raise ValueError("relay plane changed")
    value = np.load(path, mmap_mode="r", allow_pickle=False)
    if (value.dtype != _dtype(components) or value.ndim != 3 or
            value.shape[-1] != components or min(value.shape) < 1):
        raise ValueError("invalid relay plane shape or type")
    return value


def store(root, shape, chunks, components=2):
    """Store consecutive row blocks. Default channels are Ex,Ey."""
    if (len(shape) != 2 or any(type(x) is not int or x < 1 for x in shape)):
        raise ValueError("give positive [height,width]")
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root) as tmp:
        path = Path(tmp)/"plane.npy"
        out = np.lib.format.open_memmap(path, mode="w+", dtype=_dtype(components),
                                         shape=(*shape,components))
        start = 0
        for piece in chunks:
            rows = np.asarray(piece, dtype=_dtype(components))
            if (rows.shape[1:] != out.shape[1:] or not len(rows)
                    or start+len(rows)>len(out) or not np.isfinite(rows).all()):
                raise ValueError("invalid relay rows")
            out[start:start+len(rows)] = rows
            start += len(rows)
        if start != len(out):
            raise ValueError("incomplete relay plane")
        out.flush()
        del out
        key = _hash(path)
        destination = root/(key+".npy")
        if destination.exists():
            load(root,key,components)
        else:
            path.rename(destination)
        return key


def _parts(drive, data, count):
    plane, frame = drive["plane"], drive["frame"]
    rows = plane.get("ex") if data is None else data
    if data is None and (not rows or len(plane["ey"]) != len(rows)
                         or any(len(row) != len(rows[0]) for row in rows)):
        raise ValueError("give matching rectangular source rows")
    for start in range(0,len(rows),count):
        sl = slice(start,start+count)
        if data is None:
            block = dict(plane,ex=plane["ex"][sl],ey=plane["ey"][sl])
        else:
            block = dict(plane,ex=_pairs(data[sl,:,0]),ey=_pairs(data[sl,:,1]))
            del block["rows_key"]
        origin = frame["origin_nm"] + start*plane["dy_nm"]*np.asarray(frame["v"])
        yield block,dict(frame,origin_nm=origin.tolist())


def propagate(root, *, source, drives, target, revision, source_rows, block_rows,
              kernel_id, reverse=False):
    """Accumulate coherent amplitudes across source strips before computing flux."""
    if any(type(n) is not int or n < 1 for n in (source_rows,block_rows)):
        raise ValueError("give positive integer source_rows and block_rows")
    root = Path(root)
    arrays = []
    for d in drives:
        p = d["plane"]
        if (p.get("n",1) != 1 or p["wavelength_nm"] != drives[0]["plane"]["wavelength_nm"]
                or not np.isfinite(d.get("phase_rad",0))
                or ("rows_key" in p and ("ex" in p or "ey" in p))):
            raise ValueError("match coherent vacuum sources and specify each plane once")
        arrays.append(load(root,p["rows_key"]) if "rows_key" in p else None)
    job = _digest(["relay-blocks-1",source,drives,target,revision,reverse,source_rows,kernel_id])
    record = root/(job+".json")
    ny,nx = target["shape"]
    branch = np.zeros(len(drives))

    def chunks():
        for first in range(0,ny,block_rows):
            count = min(ny-first,block_rows)
            field = np.zeros((count,nx,4),complex)
            for i,(drive,data) in enumerate(zip(drives,arrays)):
                wave = np.zeros_like(field)
                for plane,frame in _parts(drive,data,source_rows):
                    wave += _hop(source,plane,frame,target,reverse,True,([first,0],[count,nx]))
                branch[i] += _watts(wave,target).sum()
                field += wave*np.exp(1j*drive.get("phase_rad",0))
            yield field

    if not record.exists():
        key = store(root,target["shape"],chunks(),4)
        meta = dict(job=job,key=key,branch_W=branch.tolist())
        with TemporaryDirectory(dir=root) as tmp:
            path = Path(tmp)/"record"
            path.write_text(json.dumps(dict(meta,digest=_digest(meta)),allow_nan=False))
            path.rename(record)
    meta = project.loads(record.read_text())
    digest = meta.pop("digest")
    if digest != _digest(meta) or meta["job"] != job:
        raise ValueError("relay propagation record changed")
    return load(root,meta["key"],4),meta["branch_W"]


def flux(wave, grid, rows):
    """Keep scalar heat inputs, limiting complex scratch space to a strip."""
    power = np.empty(grid["shape"])
    for i in range(0,len(wave),rows):
        power[i:i+rows] = _watts(wave[i:i+rows],grid)
    return power


def scatter(root, rows, front, back, a, r, phase, coverage, rear_phase, rear_area, grid, wavelength):
    """Write outgoing tangential electric fields, reducing Poynting flux by strip."""
    from .thermal_relay import _scatter
    powers = np.zeros(2)

    def pieces(direction):
        for start in range(0,len(front),rows):
            sl = slice(start,start+rows)
            if rear_phase is None:
                wave = _scatter(front[sl],back[sl],a,r,phase[sl],coverage[sl])[direction]
            else:
                wave = _scatter(front[sl],0,a,r,phase[sl],coverage[sl])[direction]
                wave += _scatter(0,back[sl],a,r,rear_phase[sl],rear_area[sl])[direction]
            powers[direction] += _watts(wave,grid).sum()
            yield wave[...,:2]

    planes = [dict(rows_key=store(root,grid["shape"],pieces(i)),field_unit_v_m=1,
                   wavelength_nm=wavelength,dx_nm=grid["dx_nm"],dy_nm=grid["dy_nm"])
              for i in range(2)]
    return planes[0], planes[1], powers
